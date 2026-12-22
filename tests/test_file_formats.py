"""Genome and annotation formats: .2bit, bgzip / gzip FASTA, tabix GFF3 / BED,
bigBed / bigGenePred / bigNarrowPeak, GenBank (as genome and as track), BED12, and
curating GenBank / bigBed gene models through a GFF3 copy."""

from __future__ import annotations

import gzip
import random
import shutil
import struct
import zlib
from pathlib import Path

import pytest

from editbrowser.backends import bigbed as bb
from editbrowser.backends import bigwig_io as bw
from editbrowser.backends import genbank as gbk
from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import seq_files as sf

# ---------------------------------------------------------------- helpers


def _genome(seed: int = 1) -> dict[str, str]:
    rnd = random.Random(seed)
    recs = {f"chr{i}": "".join(rnd.choice("ACGT") for _ in range(rnd.randint(500, 140000)))
            for i in range(1, 4)}
    recs["chr2"] = "N" * 300 + recs["chr2"][:2000] + "N" * 50 + recs["chr2"][2000:] + "NN"
    return recs


def _write_fasta(path: Path, recs: dict[str, str]) -> Path:
    with open(path, "w") as fh:
        for n, s in recs.items():
            fh.write(f">{n} test\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    return path


def write_2bit(path: Path, recs: dict[str, str]) -> Path:
    names = list(recs)
    head_len = 16 + sum(1 + len(n) + 4 for n in names)
    code = {"T": 0, "C": 1, "A": 2, "G": 3, "N": 0}
    body = b""
    offs = []
    for n in names:
        s = recs[n].upper()
        offs.append(head_len + len(body))
        nb, i = [], 0
        while i < len(s):
            if s[i] == "N":
                j = i
                while j < len(s) and s[j] == "N":
                    j += 1
                nb.append((i, j - i))
                i = j
            else:
                i += 1
        packed = bytearray()
        for k in range(0, len(s), 4):
            b = 0
            for c in s[k:k + 4].ljust(4, "T"):
                b = (b << 2) | code[c]
            packed.append(b)
        body += (struct.pack("<II", len(s), len(nb))
                 + b"".join(struct.pack("<I", a) for a, _ in nb)
                 + b"".join(struct.pack("<I", z) for _, z in nb)
                 + struct.pack("<II", 0, 0) + bytes(packed))
    out = struct.pack("<IIII", 0x1A412743, 0, len(names), 0)
    for n, o in zip(names, offs):
        out += bytes([len(n)]) + n.encode() + struct.pack("<I", o)
    path.write_bytes(out + body)
    return path


def write_bigbed(path: Path, chroms, rows, autosql: str, field_count: int,
                 per_block: int = 64) -> Path:
    """A small bigBed (no zoom levels), with the same tree writers as bigWig."""
    names = [c.encode() for c, _n in chroms]
    ids = {c: i for i, (c, _n) in enumerate(chroms)}
    rows = sorted(rows, key=lambda r: (ids[r[0]], int(r[1]), int(r[2])))
    asb = autosql.encode() + b"\0"
    as_off = 64
    sum_off = as_off + len(asb)
    ctree_off = sum_off + 40
    ctree = bw._bpt_bytes(names, list(range(len(chroms))), [n for _c, n in chroms], ctree_off)
    data_off = ctree_off + len(ctree)
    data = bytearray(struct.pack("<Q", len(rows)))
    items = []
    biggest = 1
    for g in range(0, len(rows), per_block):
        runs: list[list] = []
        for r in rows[g:g + per_block]:
            if not runs or runs[-1][-1][0] != r[0]:
                runs.append([])
            runs[-1].append(r)
        for cur in runs:
            raw = b"".join(struct.pack("<III", ids[r[0]], int(r[1]), int(r[2]))
                           + "\t".join(r[3:]).encode() + b"\0" for r in cur)
            biggest = max(biggest, len(raw))
            comp = zlib.compress(raw)
            items.append((ids[cur[0][0]], int(cur[0][1]), ids[cur[-1][0]],
                          max(int(r[2]) for r in cur), data_off + len(data), len(comp)))
            data.extend(comp)
    index_off = data_off + len(data)
    cir = bw._cir_bytes(items, index_off)
    head = struct.pack("<IHHQQQHHQQIQ", bb.BIGBED_MAGIC, 4, 0, ctree_off, data_off,
                       index_off, field_count, min(field_count, 12), as_off, sum_off,
                       biggest, 0)
    path.write_bytes(head + asb + struct.pack("<Qdddd", 0, 0, 0, 0, 0) + ctree
                     + bytes(data) + cir)
    return path


GENEPRED_AS = """table bigGenePred
"bigGenePred gene models"
   (
   string chrom;       "Reference sequence chromosome or scaffold"
   uint   chromStart;  "Start position in chromosome"
   uint   chromEnd;    "End position in chromosome"
   string name;        "Name or ID of item"
   uint score;         "Score (0-1000)"
   char[1] strand;     "+ or - for strand"
   uint thickStart;    "Start of where display should be thick (start codon)"
   uint thickEnd;      "End of where display should be thick (stop codon)"
   uint reserved;      "RGB value"
   int blockCount;     "Number of blocks"
   int[blockCount] blockSizes; "Comma separated list of block sizes"
   int[blockCount] chromStarts; "Start positions relative to chromStart"
   string name2;       "Alternative/human readable name"
   string cdsStartStat; "Status of CDS start annotation"
   string cdsEndStat;   "Status of CDS end annotation"
   int[blockCount] exonFrames; "Exon frame {0,1,2}, or -1 if no frame for exon"
   string type;        "Transcript type"
   string geneName;    "Primary identifier for gene"
   string geneName2;   "Alternative/human readable gene name"
   string geneType;    "Gene type"
   )
"""

NARROWPEAK_AS = """table narrowPeak
"BED6+4 Peaks of signal enrichment based on pooled, normalized (interpreted) data."
(
    string chrom;        "Reference sequence chromosome or scaffold"
    uint   chromStart;   "Start position in chromosome"
    uint   chromEnd;     "End position in chromosome"
    string name;         "Name given to a region (preferably unique). Use . if no name is assigned"
    uint   score;        "Indicates how dark the peak will be displayed in the browser (0-1000) "
    char[1]  strand;     "+ or - or . for unknown"
    float  signalValue;  "Measurement of average enrichment for the region"
    float  pValue;       "Statistical significance of signal value (-log10). Set to -1 if not used."
    float  qValue;       "Statistical significance with multiple-test correction applied (FDR -log10). Set to -1 if not used."
    int   peak;          "Point-source called for this peak; 0-based offset from chromStart. Set to -1 if no point-source called."
)
"""

GP_ROWS = [
    ["chr1", "100", "1000", "tx1", "0", "+", "150", "900", "0", "3", "100,200,100,",
     "0,400,800,", "GENEA", "cmpl", "cmpl", "0,1,2,", "coding", "ENSG1", "GENEA",
     "protein_coding"],
    ["chr1", "100", "1000", "tx2", "0", "+", "150", "900", "0", "2", "100,100,", "0,800,",
     "GENEA", "cmpl", "cmpl", "0,1,", "coding", "ENSG1", "GENEA", "protein_coding"],
    ["chr1", "5000", "6000", "tx3", "0", "-", "5000", "5000", "0", "1", "1000,", "0,",
     "LNC1", "none", "none", "-1,", "nc", "ENSG2", "LNC1", "lncRNA"],
] + [["chr2", str(1000 + i * 100), str(1060 + i * 100), f"t{i}", "0", "+",
      str(1000 + i * 100), str(1060 + i * 100), "0", "1", "60,", "0,", f"g{i}", "cmpl",
      "cmpl", "0,", "coding", f"E{i}", f"g{i}", "protein_coding"] for i in range(300)]

GENBANK = """LOCUS       SCAF1                    120 bp    DNA     linear   PLN 01-JAN-2026
DEFINITION  Test scaffold one.
ACCESSION   SCAF1
VERSION     SCAF1.2
FEATURES             Location/Qualifiers
     source          1..120
                     /organism="Testus"
     gene            10..100
                     /gene="abcA"
                     /locus_tag="T_0001"
     mRNA            join(10..30,50..70,80..100)
                     /gene="abcA"
                     /locus_tag="T_0001"
                     /product="ABC transporter"
                     /transcript_id="XM_1.1"
     CDS             join(15..30,50..70,80..92)
                     /gene="abcA"
                     /locus_tag="T_0001"
                     /codon_start=1
                     /product="ABC transporter
                     subunit A"
                     /protein_id="XP_1.1"
                     /translation="MKKKLLLL
                     GGGG"
     gene            complement(101..118)
                     /locus_tag="T_0002"
     CDS             complement(101..118)
                     /locus_tag="T_0002"
                     /product="hypothetical protein"
     repeat_region   1..9
                     /rpt_family="Gypsy"
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
       61 ttttaaaacc ccggggacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
//
LOCUS       SCAF2                     60 bp    DNA     linear   PLN 01-JAN-2026
DEFINITION  Second.
FEATURES             Location/Qualifiers
     CDS             1..60
                     /locus_tag="T_0003"
ORIGIN
        1 aaaaaccccc gggggttttt aaaaaccccc gggggttttt aaaaaccccc gggggttttt
//
"""


# ---------------------------------------------------------------- genomes


def test_2bit_genome_reads_by_position_with_unknown_bases(tmp_path):
    recs = _genome()
    p = write_2bit(tmp_path / "g.2bit", recs)
    assert gt.fai_is_current(p)
    ix = gt.fasta_index(p)
    assert list(ix) == list(recs)
    for n, s in recs.items():
        e = ix[n]
        assert e.length == len(s)
        for a, b in [(0, len(s)), (3, 17), (len(s) - 9, len(s)), (280, 320)]:
            assert gt.fetch_sequence(p, e, a, b) == s[a:b]
    assert gt.fetch_sequence(p, ix["chr2"], 0, 5) == "NNNNN"


def test_plain_gzip_fasta_is_refused_with_a_clear_error(tmp_path):
    fa = _write_fasta(tmp_path / "g.fa", _genome())
    gz = tmp_path / "g.fa.gz"
    gz.write_bytes(gzip.compress(fa.read_bytes()))
    assert sf.is_plain_gzip(gz)
    with pytest.raises(gt.PlainGzipFasta):
        gt.fasta_index(gz)


def test_bgzip_copy_of_gzip_fasta_reads_by_position(tmp_path):
    recs = _genome(2)
    fa = _write_fasta(tmp_path / "g.fa", recs)
    gz = tmp_path / "g.fa.gz"
    gz.write_bytes(gzip.compress(fa.read_bytes()))
    copy = sf.make_bgzip_copy(gz)
    assert copy.name == "g.bgzip.fa.gz"
    assert sf.is_bgzf(copy) and sf.gzi_path(copy).is_file()
    ix = gt.fasta_index(copy)
    assert gt.fai_path(copy).is_file()
    for n, s in recs.items():
        for a, b in [(0, len(s)), (10, 11), (65270, 65400)]:
            assert gt.fetch_sequence(copy, ix[n], a, b) == s[a:b]
    # the copy decompresses to the same text
    assert gzip.decompress(copy.read_bytes()) == fa.read_bytes()
    plain = sf.make_plain_copy(gz)
    assert plain.read_bytes() == fa.read_bytes()


def test_bgzip_fasta_index_matches_samtools(tmp_path):
    pysam = pytest.importorskip("pysam")
    recs = _genome(3)
    fa = _write_fasta(tmp_path / "g.fa", recs)
    ours = sf.make_bgzip_copy(fa, tmp_path / "ours.fa.gz")
    gt.fasta_index(ours)
    theirs = tmp_path / "theirs.fa.gz"
    shutil.copy(ours, theirs)
    pysam.faidx(str(theirs))
    assert sf.read_gzi(ours) == sf.read_gzi(theirs)
    assert gt.fai_path(ours).read_text() == gt.fai_path(theirs).read_text()
    # a .gzi missing: rebuilt from the block headers
    sf.gzi_path(theirs).unlink()
    ix = gt.fasta_index(theirs)
    assert gt.fetch_sequence(theirs, ix["chr3"], 5, 50) == recs["chr3"][5:50]


def test_gzip_fasta_opens_as_its_bgzip_copy(qapp, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    from editbrowser.widgets import genome_files as gf

    recs = _genome(4)
    fa = _write_fasta(tmp_path / "x.fa", recs)
    gz = tmp_path / "genome.fa.gz"
    gz.write_bytes(gzip.compress(fa.read_bytes()))
    asked = []

    def pick(box):
        asked.append(box.text())
        box_buttons = [b for b in box.buttons() if b.text() == "Make a bgzip copy"]
        monkeypatch.setattr(box, "clickedButton", lambda: box_buttons[0])
        return 0

    monkeypatch.setattr(QMessageBox, "exec", pick)
    got, tracks = gf.prepare_genome(gz)
    assert got.name == "genome.bgzip.fa.gz" and tracks == []
    assert asked and "gzip" in asked[0]
    # made once: the next open uses it without asking
    asked.clear()
    assert gf.prepare_genome(gz)[0] == got and not asked


# ---------------------------------------------------------------- GenBank


def test_genbank_features_become_gene_models(tmp_path):
    p = tmp_path / "t.gbk"
    p.write_text(GENBANK)
    assert gt.track_kind_for(p) == "genbank"
    feats = gbk.parse_genbank(p)
    by = {(f.feature_type, f.attributes.get("ID")): f for f in feats}
    assert by[("gene", "T_0001")].seqid == "SCAF1.2"           # VERSION names it
    mrna = by[("mRNA", "XM_1.1")]
    assert mrna.attributes["Parent"] == "T_0001"
    cds = [f for f in feats if f.feature_type == "CDS"
           and f.attributes["Parent"] == "XM_1.1"]
    assert [(f.start, f.end, f.phase) for f in cds] == [(15, 30, "0"), (50, 70, "2"),
                                                       (80, 92, "2")]
    # a CDS with no mRNA gets one, on its strand
    t2 = by[("mRNA", "T_0002.t1")]
    assert t2.strand == "-" and t2.attributes["Parent"] == "T_0002"
    assert any(f.feature_type == "repeat_region" for f in feats)
    track = gt.open_track(p)
    items = {it.name: it for _c, it in [(c, i) for c in track.chrom_names()
                                       for i, _r in track.fetch(c, 0, 1000)]}
    assert items["XM_1.1"].blocks == [(9, 30, 0), (49, 70, 0), (79, 100, 0)]
    assert items["XM_1.1"].thick == [(14, 30), (49, 70), (79, 92)]
    assert "_gid" in items["abcA"].info


def test_genbank_location_forms():
    assert gbk.parse_location("complement(join(1..5,10..20))") == ([(9, 20), (0, 5)], "-")
    assert gbk.parse_location("join(complement(10..20),complement(1..5))") == \
        ([(9, 20), (0, 5)], "-")
    assert gbk.parse_location("<1..>50") == ([(0, 50)], "+")
    assert gbk.parse_location("join(AB1.1:1..5,10..12)") == ([(9, 12)], "+")
    assert gbk.parse_location("7") == ([(6, 7)], "+")


def test_genbank_opens_as_genome_with_its_annotation_track(qapp, tmp_path):
    from editbrowser.widgets.genome_browser_window import session_for

    p = tmp_path / "t.gbk"
    p.write_text(GENBANK)
    session, ref = session_for(p)
    assert ref.name == "t.gbk.fa"
    ix = gt.fasta_index(ref)
    assert ix["SCAF1.2"].length == 120 and ix["SCAF2"].length == 60
    assert gt.fetch_sequence(ref, ix["SCAF1.2"], 60, 68) == "TTTTAAAA"
    data = gt.read_session(session)
    assert [Path(t["path"]).name for t in data["tracks"]] == ["t.gbk"]


def test_genbank_without_sequence_cannot_be_a_genome(tmp_path):
    p = tmp_path / "noseq.gb"
    p.write_text(GENBANK.split("ORIGIN")[0] + "//\n")
    with pytest.raises(gt.TrackError):
        gbk.genome_fasta(p)


def test_genbank_and_biggenepred_curate_through_a_gff3_copy(tmp_path):
    from editbrowser.backends import gene_models as gm

    p = tmp_path / "t.gbk"
    p.write_text(GENBANK)
    assert gm.can_edit(p) and gm.has_gene_models(p)
    target = gm.start_curation(p)
    assert target.name == "t.eb_curated.gff3"
    doc = gm.GeneDocument(target, journal=False)
    assert {"T_0001", "T_0002", "T_0003"} <= set(doc.genes)
    bbp = write_bigbed(tmp_path / "genes.bb", [("chr1", 10000), ("chr2", 40000)],
                       GP_ROWS, GENEPRED_AS, 20)
    assert gm.can_edit(bbp) and gm.has_gene_models(bbp)
    doc = gm.GeneDocument(gm.start_curation(bbp), journal=False)
    assert "GENEA" in doc.genes and len(doc.genes["GENEA"].transcripts) == 2


# ---------------------------------------------------------------- bigBed


def test_biggenepred_track_reads_one_sequence_at_a_time(tmp_path):
    p = write_bigbed(tmp_path / "genes.bb", [("chr1", 10000), ("chr2", 40000)], GP_ROWS,
                     GENEPRED_AS, 20)
    assert gt.track_kind_for(p) == "bigbed"
    track = gt.open_track(p)
    assert isinstance(track, bb.BigBedTrack) and track.bed_kind == "genepred"
    assert track.chrom_names() == ["chr1", "chr2"]
    assert track._chroms.loaded() == {}
    got = {it.name: it for it, _r in track.fetch("chr1", 0, 10000)}
    assert list(track._chroms.loaded()) == ["chr1"]
    assert got["GENEA"].kind == "gene" and "_gid" in got["GENEA"].info
    tx1 = got["tx1"]
    assert tx1.info["Parent"] == "GENEA"
    assert tx1.blocks == [(100, 200, 0), (500, 700, 0), (900, 1000, 0)]
    assert tx1.thick == [(150, 200), (500, 700)]
    assert got["LNC1"].strand == "-" and got["tx3"].thick == []
    # gene + its transcripts packed as one block: tx1 and tx2 on different rows
    rows = {it.name: r for it, r in track.fetch("chr1", 0, 10000)}
    assert rows["tx1"] != rows["tx2"]
    assert track.count("chr2") == 600


def test_bigbed_bed12_and_bed6(tmp_path):
    rows12 = [["c", "10", "100", "a", "0", "+", "20", "90", "0", "2", "30,30,", "0,60,"]]
    p = write_bigbed(tmp_path / "x.bb", [("c", 1000)], rows12, "", 12)
    it = next(i for i, _r in gt.open_track(p).fetch("c", 0, 1000))
    assert it.blocks == [(10, 40, 0), (70, 100, 0)] and it.thick == [(20, 40), (70, 90)]
    p6 = write_bigbed(tmp_path / "y.bigBed", [("c", 1000)],
                      [["c", "5", "50", "r1", "0", "-"]], "", 6)
    it = next(i for i, _r in gt.open_track(p6).fetch("c", 0, 1000))
    assert (it.start, it.end, it.strand, it.name, it.blocks) == (5, 50, "-", "r1", [])


def test_bignarrowpeak_is_a_peak_track(tmp_path):
    from editbrowser.backends.peaks import PeakTrack

    rows = [["chr1", "100", "400", "p1", "50", ".", "5.5", "12.3", "9.1", "150"],
            ["chr1", "1000", "1300", "p2", "900", ".", "40", "80", "75.5", "100"]]
    p = write_bigbed(tmp_path / "x.bb", [("chr1", 5000)], rows, NARROWPEAK_AS, 10)
    track = gt.open_track(p)
    assert isinstance(track, PeakTrack) and track.peak_format == "narrowPeak"
    peaks = {it.name: it for it, _r in track.fetch("chr1", 0, 5000)}
    assert peaks["p1"].info["_summit"] == 250
    assert peaks["p2"].info["_shade"] > peaks["p1"].info["_shade"]


def test_bigbed_reader_matches_pybigtools_file(tmp_path):
    pbt = pytest.importorskip("pybigtools")
    p = tmp_path / "pbt.bb"
    w = pbt.open(str(p), "w")
    w.write({"chr1": 10000, "chr2": 40000},
            [(r[0], int(r[1]), int(r[2]), "\t".join(r[3:]))
             for r in sorted(GP_ROWS, key=lambda r: (r[0], int(r[1])))],
            autosql=GENEPRED_AS)
    r = bb.BigBedReader(p)
    assert r.kind == "genepred" and r.item_count == len(GP_ROWS)
    assert r.records("chr1", 4000, 5500)[0][3] == "tx3"


# ---------------------------------------------------------------- tabix, BED12


GFF = """##gff-version 3
chr1\tt\tgene\t100\t900\t.\t+\t.\tID=g1;Name=G1
chr1\tt\tmRNA\t100\t900\t.\t+\t.\tID=g1.t1;Parent=g1
chr1\tt\texon\t100\t300\t.\t+\t.\tParent=g1.t1
chr1\tt\texon\t500\t900\t.\t+\t.\tParent=g1.t1
chr1\tt\tCDS\t150\t300\t.\t+\t0\tParent=g1.t1
chr2\tt\tgene\t10\t90\t.\t-\t.\tID=g2;Name=G2
chr2\tt\tmRNA\t10\t90\t.\t-\t.\tID=g2.t1;Parent=g2
chr2\tt\texon\t10\t90\t.\t-\t.\tParent=g2.t1
"""


def test_tabix_gff3_reads_one_sequence_at_a_time(tmp_path):
    pysam = pytest.importorskip("pysam")
    from editbrowser.backends.tabix_tracks import TabixAnnotationTrack

    plain = tmp_path / "genes.gff3"
    head, *lines = GFF.splitlines()
    lines.sort(key=lambda ln: (ln.split("\t")[0], int(ln.split("\t")[3])))
    plain.write_text("\n".join([head] + lines) + "\n")      # tabix needs sorted lines
    out = pysam.tabix_index(str(plain), preset="gff", force=True)
    p = Path(out)
    track = gt.open_track(p)
    assert isinstance(track, TabixAnnotationTrack)
    assert set(track.chrom_names()) == {"chr1", "chr2"} and track._chroms.loaded() == {}
    got = {it.name: it for it, _r in track.fetch("chr1", 0, 1000)}
    assert got["g1.t1"].blocks == [(99, 300, 0), (499, 900, 0)]
    assert got["g1.t1"].thick == [(149, 300)]
    assert list(track._chroms.loaded()) == ["chr1"]
    hits, n = track.search("G2")
    assert n >= 1 and {c for c, _it in hits} == {"chr2"}


def test_gzip_gff_without_index_is_read_whole(tmp_path):
    p = tmp_path / "genes.gff3.gz"
    p.write_bytes(gzip.compress(GFF.encode()))
    track = gt.open_track(p)
    assert type(track) is gt.AnnotationTrack
    assert track.count("chr1") > 0


def test_bed12_draws_exons_and_cds(tmp_path):
    p = tmp_path / "tx.bed"
    p.write_text("c\t10\t100\ta\t0\t+\t20\t90\t0\t2\t30,30,\t0,60,\n"
                 "c\t200\t300\tplain\t0\t-\n")
    track = gt.open_track(p)
    got = {it.name: it for it, _r in track.fetch("c", 0, 1000)}
    assert got["a"].blocks == [(10, 40, 0), (70, 100, 0)]
    assert got["a"].thick == [(20, 40), (70, 90)]
    assert got["plain"].kind == "gene" and got["plain"].strand == "-"


def test_manual_lists_the_formats():
    from editbrowser.widgets.help_dialogs import MANUAL

    # the simple manual (qian 2026-12-14): formats are answered in the Q&A
    text = " ".join(a + b for t in MANUAL for a, b in t[2])
    for word in (".2bit", "bgzip", "GenBank", "tabix", "bigGenePred"):
        assert word in text
