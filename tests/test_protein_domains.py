"""What is left of protein_domains after InterProScan was removed (2026-12-14):
Export proteins, protein parts on the genome (for BUSCO), and an old InterProScan
.domains.gff3 opening as a plain track."""
from __future__ import annotations

import time

from editbrowser.backends import gene_models as gm
from editbrowser.backends import genome_tracks as gt
from editbrowser.backends import protein_domains as pd

# a protein "MKT…": ATG AAA ACG then GGC repeats, a stop; CDS 101-160 on +
_CODONS = "ATG" + "AAA" + "ACG" + "TGG" * 3 + "GAA" * 4 + "CAT" * 6 + "GGC" * 4 + "TAA"


def _genome():
    seq = "C" * 100 + _CODONS + "C" * (1000 - 100 - len(_CODONS))
    return seq, (lambda s, e: seq[s:e])


def _tx(seq_len=len(_CODONS)):
    return gm.Transcript("t1", "+", exons=[(50, 300)], cds=[(100, 100 + seq_len)])


def test_proteins_fasta_names_each_protein_by_its_transcript(tmp_path):
    seq, fetch = _genome()
    ann = tmp_path / "a.gff3"
    ann.write_text("chr1\t.\tgene\t51\t300\t.\t+\t.\tID=g1\n"
                   "chr1\t.\tmRNA\t51\t300\t.\t+\t.\tID=t1;Parent=g1\n"
                   "chr1\t.\texon\t51\t300\t.\t+\t.\tParent=t1\n"
                   f"chr1\t.\tCDS\t101\t{100 + len(_CODONS)}\t.\t+\t0\tParent=t1\n")
    doc = gm.GeneDocument(ann, journal=False)
    text, n = pd.proteins_fasta(doc, fetch)
    assert n == 1 and text.startswith(">t1\nMKTWWW") and "*" not in text


def test_an_old_interproscan_track_opens_as_a_plain_track(tmp_path):
    old = tmp_path / ("ips" + pd.DOMAINS_SUFFIX)
    old.write_text("##gff-version 3\n##domains\tt1\tPF1|Kinase|4|10\n"
                   "chr1\tPfam\tprotein_domain\t110\t130\t.\t+\t.\tID=d1;Name=Kinase\n")
    track = gt.open_track(old)
    items = [it for ix in track._chroms.values() for it in ix.items]
    assert [(it.start, it.end, it.name) for it in items] == [(109, 130, "Kinase")]
    assert not pd.is_domain_track(track)
    assert pd.notes([track]) is None
    for gone in ("read_interproscan", "load", "encode", "decode", "Domain"):
        assert not hasattr(pd, gone), gone


def test_domain_parts_follow_the_cds_across_an_intron_and_on_minus():
    t = gm.Transcript("t", "+", exons=[(0, 100), (200, 300)], cds=[(90, 100), (200, 260)])
    # aa 3-5 = CDS bases 6-15: 96-100 then 200-205
    assert pd.domain_parts(t, 3, 5) == [(96, 100), (200, 205)]
    m = gm.Transcript("t", "-", exons=[(0, 100), (200, 300)], cds=[(90, 100), (200, 260)])
    # on minus the CDS starts at 260: aa 1-2 = 254-260
    assert pd.domain_parts(m, 1, 2) == [(254, 260)]


def _wait_tracks(qapp, panel, n, timeout=10.0):
    t0 = time.time()
    while (len(panel.canvas.tracks) < n or not panel._tracks_btn.isEnabled()) \
            and time.time() - t0 < timeout:
        qapp.processEvents()
    qapp.processEvents()


def test_export_proteins_still_works_and_the_menu_has_no_interproscan(qapp, tmp_path):
    from PySide6.QtWidgets import QMenu

    from editbrowser.widgets import contig_view as cv

    seq, fetch = _genome()
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    ann = tmp_path / "ann.gff3"
    ann.write_text("chr1\t.\tgene\t51\t300\t.\t+\t.\tID=g1;Name=GeneA\n"
                   "chr1\t.\tmRNA\t51\t300\t.\t+\t.\tID=t1;Parent=g1\n"
                   "chr1\t.\texon\t51\t300\t.\t+\t.\tParent=t1\n"
                   f"chr1\t.\tCDS\t101\t{100 + len(_CODONS)}\t.\t+\t0\tParent=t1\n")
    session = tmp_path / "g.fa_browser.ebsession"
    gt.write_session(session, fa, [{"path": str(ann), "name": "ann.gff3", "settings": {}}])
    panel = cv.ContigViewPanel(session)
    panel.resize(1200, 700)
    panel.show()
    try:
        _wait_tracks(qapp, panel, 1)
        panel.genes.start_editing(0)
        _wait_tracks(qapp, panel, 2)
        e = panel.genes
        e._quiet = True
        assert not hasattr(e, "load_domains")
        faa = e.export_proteins(tmp_path / "p.fa")
        assert faa.read_text().startswith(">t1\nMKTWWW")
        menu = QMenu()
        e.panel.fill_menu_entries(menu)
        e.panel.fill_export_entries(menu)
        texts = [a.text() + " " + a.toolTip() for a in menu.actions()]
        assert "Export proteins…" in [a.text() for a in menu.actions()]
        assert not [x for x in texts if "InterPro" in x], texts
    finally:
        panel.close()
