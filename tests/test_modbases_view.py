"""Base modifications of a modBAM drawn on the reads."""

import random
import time

import numpy as np
import pytest

pysam = pytest.importorskip("pysam")
pytest.importorskip("PySide6")

from editbrowser.backends import genome_tracks as gt  # noqa: E402
from editbrowser.backends import modbases as mb  # noqa: E402
from editbrowser.widgets import contig_view as cv  # noqa: E402
from editbrowser.widgets import genome_tracks_view as gv  # noqa: E402

COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
RNG = random.Random(21)
REF = "".join(RNG.choice("ACGT") for _ in range(3000))


def _mm_for(original: str, rng, p_mod: float):
    """MM/ML for every C of a read as sequenced: probability high or low."""
    occ = [i for i, b in enumerate(original) if b == "C"]
    ml = [rng.randint(200, 255) if rng.random() < p_mod else rng.randint(0, 40)
          for _ in occ]
    return "C+m?," + ",".join("0" for _ in occ) + ";", ml, occ


def _write_bam(path, reads):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": len(REF)}]}
    truth = {}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, (start, end, reverse, p_mod) in enumerate(sorted(reads)):
            stored = REF[start:end]
            original = "".join(COMP[c] for c in reversed(stored)) if reverse else stored
            mm, ml, occ = _mm_for(original, random.Random(k), p_mod)
            seg = pysam.AlignedSegment(out.header)
            seg.query_name = f"read{k}"
            seg.query_sequence = stored
            seg.flag = 16 if reverse else 0
            seg.reference_id = 0
            seg.reference_start = start
            seg.mapping_quality = 60
            seg.cigartuples = [(0, end - start)]
            seg.query_qualities = pysam.qualitystring_to_array("I" * (end - start))
            seg.set_tag("MM", mm, "Z")
            seg.set_tag("ML", ml)
            out.write(seg)
            n = end - start
            truth[f"read{k}"] = {start + ((n - 1 - i) if reverse else i): p
                                 for i, p in zip(occ, ml)}
    pysam.index(str(path))
    return truth


@pytest.fixture
def panel(qapp, tmp_path):
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "\n".join(REF[i:i + 60] for i in range(0, len(REF), 60)) + "\n")
    bam = tmp_path / "mods.bam"
    truth = _write_bam(bam, [(100, 900, False, 0.9), (150, 950, True, 0.9),
                             (300, 1200, False, 0.1), (400, 1300, True, 0.1)])
    session = gt.session_path_for(fa)
    gt.write_session(session, fa, [{"path": str(bam)}])
    p = cv.ContigViewPanel(session)
    p.resize(1400, 500)
    p.show()
    qapp.processEvents()
    for _ in range(400):
        if p.canvas.tracks:
            break
        qapp.processEvents()
        time.sleep(0.01)
    yield p, truth
    p.close()


def _reads(qapp, panel, a, b):
    t = panel.canvas.tracks[0]
    for _ in range(200):
        got = t.fetch("chr1", a, b)
        if got:
            return [it for it, _row in got]
        qapp.processEvents()
        time.sleep(0.02)
    return []


def test_every_read_gets_its_calls_on_the_reference(qapp, panel):
    p, truth = panel
    p.canvas.show_range(0, 1500)
    qapp.processEvents()
    items = _reads(qapp, p, 0, 1500)
    assert len(items) == 4
    for it in items:
        arr = gv._mod_arrays(it)
        assert arr is not None and arr[3] == ["m"]
        got = dict(zip(arr[0].tolist(), arr[2].tolist()))
        assert got == truth[it.name]
        # each call is on a C of the read as sequenced: C forward, G on the reverse
        want = "G" if it.strand == "-" else "C"
        assert {REF[x] for x in arr[0].tolist()} == {want}
        assert gv._mod_arrays(it) is arr                  # kept on the read


def test_modified_bases_are_red_unmodified_blue_and_the_menu_turns_them_off(qapp, panel):
    p, truth = panel
    c = p.canvas
    c.show_range(500, 620)                 # a few pixels per base
    for _ in range(40):
        qapp.processEvents()
        time.sleep(0.01)
    assert c.ppb >= 2

    def colours():
        img = c.viewport().grab().toImage()
        seen = {}
        for y in range(0, img.height(), 1):
            for x in range(int(c.label_w) + 2, img.width(), 2):
                col = img.pixelColor(x, y)
                k = (col.red() // 16, col.green() // 16, col.blue() // 16)
                seen[k] = seen.get(k, 0) + 1
        return seen

    red = tuple(v // 16 for v in (0xc0, 0x39, 0x2b))
    blue = tuple(v // 16 for v in (0x2e, 0x6f, 0xb7))

    def count(seen, want):
        return sum(n for s, n in seen.items() if sum(abs(a - b) for a, b in zip(s, want)) <= 2)

    seen = colours()
    reds = count(seen, red)
    assert reds and count(seen, blue)
    t = c.tracks[0]
    t.settings["show_mods"] = False
    c._tracks_changed()
    # the red marks go (a few reddish pixels of other things may stay: on the CI
    # machine some did, so the test counts instead of asking for none at all)
    end = time.monotonic() + 10                 # redrawn in the background: on a busy
    off = count(colours(), red)                 # machine that takes longer
    while off * 5 > reds and time.monotonic() < end:
        qapp.processEvents()
        time.sleep(0.05)
        off = count(colours(), red)
    assert off * 5 <= reds, (off, reds)
    assert len(mb.MOD_COLORS) >= 3
