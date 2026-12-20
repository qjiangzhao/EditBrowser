"""Tracks opened from a web address (see ``web_files`` for the local mirrors).

``open_web_track`` is called first by ``genome_tracks.open_track``: for a web
address, or a file in the web cache, it returns the track (None: an ordinary local
file, opened as usual).

- BAM, bigWig and bgzipped VCF / BCF with an index are read in pieces through their
  mirror: ``WebBamTrack``, ``WebBigWigTrack``, ``WebVariantTrack`` fetch the pieces a
  view needs (and its neighbours) before the usual readers run on the local file.
- Every other kind (GFF, BED, bedGraph, PAF, peaks, CRAM, …) is downloaded whole
  into the cache (at most ``web_files.WHOLE_LIMIT``) and opened like a local file.

The window thread never waits on the network: a bigWig or VCF view whose pieces are
not here yet draws empty and draws again when they land (``web_files.add_listener``).
BAM tiles are decoded by worker threads already, which wait for their pieces.
"""

from __future__ import annotations

import struct
import threading
import time
import zlib
from pathlib import Path

import numpy as np

from . import genome_tracks as gt
from . import web_files as wf
from .bigwig_io import BigWigReader

RANGE_KINDS = ("bam", "bigwig", "vcf", "bigbed", "tabix")
NO_INDEX_FILE = ("bigwig", "bigbed")         # their index is inside the file


def web_kind(name: str) -> str | None:
    """'bam' / 'bigwig' / 'vcf' / 'bigbed' / 'tabix' for a file read in pieces, else
    None (read whole). 'tabix' (bgzipped GFF / GTF / BED) falls back to reading
    whole when the server has no .tbi / .csi for it."""
    low = name.lower()
    if low.endswith(".bam"):
        return "bam"
    if low.endswith(gt.BIGWIG_SUFFIXES):
        return "bigwig"
    if low.endswith((".vcf.gz", ".vcf.bgz", ".bcf")):
        return "vcf"
    try:
        from .bigbed import BIGBED_SUFFIXES

        if low.endswith(BIGBED_SUFFIXES):
            return "bigbed"
    except ImportError:
        pass
    try:
        from .tabix_tracks import TABIX_TEXT_SUFFIXES, can_read_by_region  # noqa: F401
        from .genome_tracks import pysam_available

        if low.endswith(TABIX_TEXT_SUFFIXES) and pysam_available():
            return "tabix"
    except ImportError:
        pass
    return None


_inner = threading.local()


def _open_local(local, settings, **kw):
    """A downloaded web file, opened as a local file (with the hub's track name)."""
    _inner.on = True
    try:
        track = gt.open_track(local, settings=settings, **kw)
    finally:
        _inner.on = False
    if (settings or {}).get("label"):
        track.name = str(settings["label"])
    note = wf.take_change_note(Path(local))
    if note:
        track.warnings.append(note)
    return track


def prefetch(url: str, settings: dict | None = None, cancel=None) -> None:
    """Get a web track ready (its mirror: size, index, header; or the whole file),
    so opening it later reads only this computer's copy. Runs on a worker; several
    run side by side. Errors are left for the real open to report."""
    try:
        url = wf.as_url(url)
        from .ucsc_api_tracks import is_api_url

        if is_api_url(url):
            return                  # a UCSC table: read one sequence at a time
        kind = web_kind(wf.local_name(url))
        if kind is None:
            wf.open_whole(url, cancel=cancel)
            return
        m = wf.mirror_for(wf.mirror_path(url))
        if m is not None and m.path.is_file() and (m.index_path() or kind in NO_INDEX_FILE):
            return
        try:
            wf.open_mirror(url, kind, index_url=(settings or {}).get("index_url") or None,
                           cancel=cancel)
        except wf.WebError as exc:
            if kind == "tabix" and str(exc).startswith("No index found"):
                wf.open_whole(url, cancel=cancel)
            else:
                raise
    except Exception:  # noqa: BLE001 - the track's own open says what went wrong
        pass


def prefetch_all(tracks, progress=None, cancel=None, start=0.0) -> None:
    """``prefetch`` every (url, settings) side by side; progress from ``start`` to 1."""
    from concurrent.futures import ThreadPoolExecutor, as_completed

    tracks = [(u, st) for u, st in tracks if wf.is_url(u)]
    if not tracks:
        return
    with ThreadPoolExecutor(max_workers=min(6, len(tracks))) as pool:
        futs = [pool.submit(prefetch, u, st, cancel) for u, st in tracks]
        for n, _f in enumerate(as_completed(futs), 1):
            if progress is not None:
                progress(f"Getting the tracks ready ({n} of {len(tracks)})",
                         start + (1 - start) * n / len(tracks))


def open_web_track(path, *, reference_names=(), reference_fasta=None, settings=None,
                   progress=None, cancel=None):
    """The track for a web address or a cached web file; None for any other path."""
    if getattr(_inner, "on", False):
        return None
    if wf.is_url(path):
        url = wf.as_url(path)
    elif wf.is_web_path(path):
        url = wf.url_of(path)
        if url is None:
            return None
        from . import ucsc_api_tracks as ua

        if ua.is_api_url(url):
            return ua.open_api_track(url, reference_names=reference_names,
                                     settings=settings)
        m = wf.mirror_for(path)
        if m is None and Path(path).is_file():
            # downloaded whole: an ordinary file now
            return _open_local(Path(path), settings, reference_names=reference_names,
                               reference_fasta=reference_fasta, progress=progress,
                               cancel=cancel)
    else:
        return None
    from . import ucsc_api_tracks as ua

    if ua.is_api_url(url):
        return ua.open_api_track(url, reference_names=reference_names, settings=settings)
    kind = web_kind(wf.local_name(url))
    try:
        if kind is None:
            local = wf.open_whole(url, progress=progress, cancel=cancel)
            return _open_local(local, settings, reference_names=reference_names,
                               reference_fasta=reference_fasta, progress=progress,
                               cancel=cancel)
        m = wf.mirror_for(wf.mirror_path(url))
        if m is None or not m.path.is_file() or not m.index_path() \
                and kind not in NO_INDEX_FILE:
            try:
                m = wf.open_mirror(url, kind,
                                   index_url=(settings or {}).get("index_url") or None,
                                   progress=progress, cancel=cancel)
            except wf.WebError as exc:
                if kind != "tabix" or not str(exc).startswith("No index found"):
                    raise
                # a bgzipped GFF / BED without its index on the server: read whole
                local = wf.open_whole(url, progress=progress, cancel=cancel)
                return _open_local(local, settings, reference_names=reference_names,
                                   reference_fasta=reference_fasta, progress=progress,
                                   cancel=cancel)
        else:
            # header and end-of-file marker (kept when data was dropped; cheap check)
            m.ensure([(0, min(m.size, wf.HEADER_BYTES)), (max(0, m.size - wf.BLOCK), m.size)],
                     wait=True)
    except wf.WebError as exc:
        raise gt.TrackError(str(exc)) from exc
    if progress is not None:
        progress("Opening…", 0.9)
    view = (settings or {}).get("view")
    if kind == "bam" and view in ("junctions", "coverage"):
        # the BAM's junction or coverage track: its reads come through the mirror
        cls = gt.JunctionTrack if view == "junctions" else gt.CoverageTrack
        track = cls(m.path, reference_fasta=reference_fasta)
    elif kind == "bam":
        track = WebBamTrack(m.path, m, reference_fasta=reference_fasta)
    elif kind == "bigwig":
        track = WebBigWigTrack(m.path, m)
    elif kind == "bigbed":
        track = open_web_bigbed(m, progress)
    elif kind == "tabix":
        track = WebTabixTrack(m.path, m)
    else:
        track = WebVariantTrack(m.path, m)
    if settings:
        track.settings.update(settings)
        if settings.get("label"):
            track.name = str(settings["label"])      # a hub track's own name
    note = wf.take_change_note(m.path)
    if note:
        track.warnings.append(note)
    if progress is not None:
        progress("Done", 1.0)
    return track


def track_url(track) -> str | None:
    """The web address a track was opened from (None for a local file)."""
    return wf.url_of(getattr(track, "path", None)) if wf.is_web_path(
        getattr(track, "path", "")) else None


# --------------------------------------------------------------------------- BAM


class WebBamTrack(gt.IndexedBamTrack):
    """An indexed BAM on a web server, read through its local mirror by the compiled
    reader: each tile's pieces (and ``READ_AHEAD_BP`` on each side) are fetched
    before the tile is decoded, in the decoding worker."""

    def __init__(self, path: Path, mirror: wf.Mirror, *, reference_fasta=None) -> None:
        self.web = mirror
        super().__init__(path, reference_fasta=reference_fasta)

    def offline_note(self) -> str:
        """For the view, in place of "Loading reads…": the track's server is not
        connected (pieces loaded before still show). "" when that is not the case."""
        if not wf._sftp(self.web.url):
            return ""
        from . import sftp_files as sf

        state, _why = sf.server_state(self.web.url)
        host = sf.split(self.web.url).host
        if state == "down":
            return (f"No reads: online track, the server {host} is not connected. "
                    "Places loaded before still show.")
        if state == "connecting":
            return f"Loading reads… (connecting to the server {host})"
        return ""

    def _needs_server(self, key: str, s: int, e: int) -> bool:
        """The tile's pieces are not all here and its server is not connected: the
        connection opens in a thread of its own, never in a shared read worker
        (local tracks waited behind it, qian 2026-12-20)."""
        if not wf._sftp(self.web.url):
            return False
        from . import sftp_files as sf

        if sf.is_connected(self.web.url):
            return False
        ranges = self.web.region_ranges(key, s, e)
        if ranges is not None and all(self.web.have(a, b) for a, b in ranges):
            return False
        if sf.server_state(self.web.url)[0] != "down":
            sf.connect_in_background(self.web.url, self._connected)
        return True

    def _prefetch(self, key: str, t: int) -> None:
        # no read worker is given a tile that would wait on an unconnected server
        if t >= 0 and self._needs_server(key, t * self.TILE, (t + 1) * self.TILE):
            return
        super()._prefetch(key, t)

    def _connected(self) -> None:
        cb = self.on_tile_ready
        if cb is not None:
            cb()

    def _decode_tile(self, bam, key: str, t: int):
        s, e = t * self.TILE, (t + 1) * self.TILE
        if self._needs_server(key, s, e):
            raise wf.WebNotReady(f"{self.path.name}: the server is not connected")
        self.web.ensure_region(key, s, e, wait=True)
        try:
            return super()._decode_tile(bam, key, t)
        except gt.TrackError:
            raise
        except (KeyboardInterrupt, SystemExit):
            raise
        except BaseException:  # noqa: BLE001 - also a Rust panic (not an Exception):
            pass               # a piece the index did not name, so a wider net
        self.web.ensure_region(key, s, e, wait=True, strict=False, ahead=0)
        try:
            return super()._decode_tile(bam, key, t)
        except (gt.TrackError, KeyboardInterrupt, SystemExit):
            raise
        except BaseException as exc:  # noqa: BLE001 - never a panic out of here
            raise gt.TrackError(f"Cannot read {self.path.name} at {key}: {exc}") from None

    def _tile(self, key: str, t: int, deadline: float | None = None):
        # The view drawing: a tile whose pieces are not here is decoded by a worker
        # only (the usual fallback decodes a failed tile in the window thread, which
        # would wait on the network); None means "not yet", as for a slow tile.
        if deadline is None or not wf._on_main_thread():
            return super()._tile(key, t, deadline)
        ranges = self.web.region_ranges(key, t * self.TILE, (t + 1) * self.TILE)
        if ranges is None or all(self.web.have(a, b) for a, b in ranges):
            return super()._tile(key, t, deadline)
        with self._lock:
            hit = self._cache.get((key, t))
            fut = self._pending.get((key, t))
        if hit is not None:
            return hit
        if fut is None:
            self._prefetch(key, t)
            with self._lock:
                fut = self._pending.get((key, t))
        if fut is None:
            return None
        try:
            return fut.result(timeout=max(0.0, deadline - time.monotonic()))
        except Exception:  # noqa: BLE001 - not here yet, or the fetch failed: next frame
            return None

    def _fixed_params(self, key: str):
        # fixed rows read every read of the sequence: only once it is all here
        return super()._fixed_params(key) if self.web.complete else None

    def _insert_sample(self, ref_id: str):
        key = self.resolve(ref_id)
        if key is None:
            return []
        mid = self._lengths.get(key, 0) // 2
        try:
            self.web.ensure_region(key, mid, mid + 1_000_000, wait=True, ahead=0)
            self.web.ensure_region(key, 0, 1_000_000, wait=True, ahead=0)
            return super()._insert_sample(ref_id)
        except (OSError, ValueError):
            return []

    def count(self, ref_id: str) -> int:
        return super().count(ref_id)      # from the index (local)


# --------------------------------------------------------------------------- bigWig


class _WebBigWigReader(BigWigReader):
    """``BigWigReader`` reading through a mirror: missing pieces are fetched; on the
    window thread they raise ``WebNotReady`` (fetched meanwhile)."""

    def __init__(self, path: Path, mirror: wf.Mirror) -> None:
        self._web = mirror
        super().__init__(path)

    def _read(self, off: int, size: int) -> bytes:
        return self._web.read(off, size)


class WebBigWigTrack(gt.BigWigTrack):
    """A bigWig on a web server. A view whose pieces are not here yet is worked out
    in the background (one query, its reads in a row) and drawn when it lands; the
    view's neighbours on both sides are read ahead the same way."""

    def __init__(self, path: Path, mirror: wf.Mirror, name: str | None = None) -> None:
        self.web = mirror
        gt.Track.__init__(self, path, name)
        try:
            self._bw = _WebBigWigReader(self.path, mirror)
        except (OSError, ValueError, struct.error, zlib.error) as exc:
            raise gt.TrackError(f"Cannot open {self.path.name} as a bigWig file: {exc}") from exc
        self._lengths = self._bw.chroms()
        self._jobs: set = set()
        self._jobs_lock = threading.Lock()

    def _later(self, key: str, start: int, end: int, n: int, tell: bool) -> None:
        job = (key, int(start), int(end), int(n))
        with self._jobs_lock:
            if job in self._jobs or len(self._jobs) > 16:
                return
            self._jobs.add(job)

        def run() -> None:
            try:
                self._bw.profile(key, int(start), int(end), int(n), empty=np.nan,
                                 how=self.summary())
            except Exception:  # noqa: BLE001 - asked again on the next draw
                pass
            finally:
                with self._jobs_lock:
                    self._jobs.discard(job)
            if tell:
                wf._tell()

        wf._background().submit(run)

    def signal(self, ref_id: str, start: int, end: int, n: int):
        key = self.resolve(ref_id)
        if key is None or n <= 0:
            return None
        try:
            out = self._bw.profile(key, int(start), int(end), int(n), empty=np.nan,
                                   how=self.summary())
        except wf.WebNotReady:
            self._later(key, start, end, n, tell=True)
            return None
        except (OSError, ValueError, struct.error, zlib.error):
            return None
        span = int(end) - int(start)
        if span > 0 and wf._on_main_thread() and not getattr(self, "tiles_read_ahead", False):
            for a in (int(start) - span, int(end)):
                if a >= 0:
                    self._later(key, a, a + span, n, tell=False)
        return out


# --------------------------------------------------------------------------- VCF


class WebVariantTrack(gt.VariantTrack):
    """A bgzipped VCF / BCF with an index on a web server: each window's pieces are
    fetched first (in the background when asked on the window thread, which draws
    the window when they land)."""

    def __init__(self, path: Path, mirror: wf.Mirror, name: str | None = None) -> None:
        self.web = mirror
        super().__init__(path, name)

    def _window(self, key: str, start: int, end: int):
        w = self._win
        if not (w is not None and w[0] == key and w[1] <= start and end <= w[2]):
            span = max(1, end - start)
            lo, hi = max(0, start - span), end + span
            if not self.web.ensure_region(key, lo, hi):
                return gt.ChromIndex([]), np.zeros((0, len(self.samples)), dtype=np.uint8)
        return super()._window(key, start, end)


def web_summary(track) -> str:
    """'Web file, 12.3 MB of 15.6 GB here' for a track's hover (empty for local)."""
    m = getattr(track, "web", None)
    if m is None:
        return ""
    have = m.fetched_bytes()
    return (f"Web file ({wf.url_name(m.url)}), {wf._mb(have)} of {wf._mb(m.size)} "
            "fetched so far")



# --------------------------------------------------------------------------- bigBed, tabix


class _MirrorSource:
    """``read(offset, size)`` through a mirror: waits for missing pieces, except on
    the window thread, where they raise ``WebNotReady`` (and are fetched meanwhile)."""

    def __init__(self, mirror: wf.Mirror) -> None:
        self.m = mirror

    def read(self, off: int, size: int) -> bytes:
        return self.m.read(off, size)


_WEB_CHROMS = None
_READ_SLOTS = threading.BoundedSemaphore(3)   # web annotation sequences read at once


def _web_chroms_class():
    global _WEB_CHROMS
    if _WEB_CHROMS is not None:
        return _WEB_CHROMS
    from .bigbed import LazyChroms

    class _WebChroms(LazyChroms):
        """The sequences of a web annotation track, read when first shown. The
        window thread never reads one itself (a whole sequence of a big bigBed is
        seconds of parsing, and the window could not draw meanwhile, not even its
        progress bar): it gets an empty sequence while a worker reads it, and the
        tiles are drawn again when it is in (``layout_version``). Going through all
        sequences on the window thread sees the ones read so far."""

        def __init__(self, names, load, later, now=None) -> None:
            super().__init__(names, load)
            self._later = later
            self._now = now

        def has(self, key) -> bool:
            return key in self._got

        def __getitem__(self, key):
            got = self._got.get(key)
            if got is not None:
                return got
            if key in self._known and wf._on_main_thread():  # noqa: SLF001
                # a small file already here is read at once (no empty moment)
                got = self._now(key) if self._now is not None else None
                if got is not None:
                    with self._lock:
                        return self._got.setdefault(key, got)
                self._later(key)
                return gt.ChromIndex([])
            return super().__getitem__(key)

        def items(self):
            if wf._on_main_thread():  # noqa: SLF001
                return self.loaded().items()
            return super().items()

        def values(self):
            if wf._on_main_thread():  # noqa: SLF001
                return self.loaded().values()
            return super().values()

    _WEB_CHROMS = _WebChroms
    return _WebChroms


class _WebLazyMixin:
    """For annotation tracks read one sequence at a time (``_LazyAnnotation``): a
    sequence whose pieces are not here yet is empty on the window thread while a
    worker reads it; then its tiles are drawn again (``layout_version``)."""

    def _web_init(self, mirror: wf.Mirror) -> None:
        self.web = mirror
        self._web_pending: set = set()
        self._web_ver: dict = {}
        self._web_lock = threading.Lock()
        self._web_failed: set = set()

    def _setup(self, names) -> None:
        super()._setup(names)
        self._chroms = _web_chroms_class()(names, self._index_for, self._web_later,
                                            self._read_now)

    SMALL_BYTES = 1 << 20      # files up to this size are read on the window thread

    def _read_now(self, chrom: str):
        """``chrom`` read on the window thread when the file is small and its pieces
        are here (a fraction of a second at most), else None."""
        try:
            if int(getattr(self.web, "size", 0) or 0) > self.SMALL_BYTES \
                    or not self._local_ready(chrom):
                return None
            return self._web_index(chrom)
        except Exception:  # noqa: BLE001 - not here yet (WebNotReady) or unreadable: a worker reads it
            return None

    def reading(self, ref_id: str) -> bool:
        """Is ``ref_id`` still being read (or not asked for yet)? Starts the read."""
        key = self.resolve(ref_id)
        if key is None or key not in self._chroms:
            return False
        if key in self._web_pending:
            return True
        if self._chroms.has(key) or key in self._web_failed:
            return False
        self._web_later(key)
        return True

    def _local_ready(self, chrom: str) -> bool:
        """Can ``chrom`` be read without the network? (Default: try and see.)"""
        return True

    def _web_index(self, chrom: str):
        from .bigbed import _annotation_items_for_display, fold_gene_models

        feats = self._features(chrom)
        items = [it for _c, it in fold_gene_models(feats)]
        return gt.ChromIndex(_annotation_items_for_display(items))

    def _index_for(self, chrom: str):
        if not wf._on_main_thread():  # noqa: SLF001
            return super()._index_for(chrom)
        try:
            if not self._local_ready(chrom):
                raise wf.WebNotReady(chrom)
            return self._web_index(chrom)
        except wf.WebNotReady:
            self._web_later(chrom)
            return gt.ChromIndex([])
        except (OSError, ValueError, struct.error) as exc:
            self.warnings.append(f"{chrom}: {exc}")
            return gt.ChromIndex([])

    def _web_later(self, chrom: str) -> None:
        with self._web_lock:
            if chrom in self._web_pending:
                return
            self._web_pending.add(chrom)

        def job() -> None:
            try:
                # a few at a time: each read is Python work, and a dozen at once
                # left the window thread waiting for its turn to draw
                with _READ_SLOTS:
                    # through the sequence cache: a tile worker reading the same
                    # sequence is waited for, not repeated
                    ix = self._chroms[chrom]
                    self._te_kinds_ahead(ix)
                self._web_ver[chrom] = self._web_ver.get(chrom, 0) + 1
            except Exception as exc:  # noqa: BLE001 - shown in the track's notes
                self.warnings.append(f"{chrom}: {exc}")
                self._web_failed.add(chrom)
            finally:
                with self._web_lock:
                    self._web_pending.discard(chrom)
            wf._tell()  # noqa: SLF001

        # its own thread: the web pool's workers fetch the pieces it waits for
        threading.Thread(target=job, name="web-annotation", daemon=True).start()

    def _te_kinds_ahead(self, ix) -> None:
        """A track denoted as TEs: the TE class of each feature, worked out here and
        not by the colour key on the window thread (half a second for 130,000)."""
        try:
            from .te_classes import is_te_track, te_kinds

            if is_te_track(self):
                te_kinds(ix)
        except Exception:  # noqa: BLE001 - the key works it out itself then
            pass

    def layout_version(self, ref_id: str, start: int, end: int):
        key = self.resolve(ref_id)
        return self._web_ver.get(key, 0)

    def tile_complete(self, ref_id: str, start: int, end: int) -> bool:
        # a sequence not read yet is not complete either (and starts reading), so
        # a picture is not taken before its features are in
        return not self.reading(ref_id)


def open_web_bigbed(m: wf.Mirror, progress=None):
    """A bigBed / bigGenePred / bigNarrowPeak on the web: genes and other bigBeds
    are read one sequence at a time through the mirror; peak files (small, shaded
    against all their peaks) are fetched whole first, in parallel pieces."""
    from .bigbed import BigBedReader, BigPeakTrack

    try:
        reader = BigBedReader(m.path, source=_MirrorSource(m))
    except (OSError, ValueError, struct.error) as exc:
        raise gt.TrackError(f"Cannot read {m.path.name}: {exc}") from exc
    if reader.kind in ("narrowpeak", "broadpeak"):
        m.ensure_all()
        return BigPeakTrack(m.path, reader=reader)
    return WebBigBedTrack(m.path, m, reader=reader, progress=progress)


def _bigbed_track_class():
    from .bigbed import BigBedTrack

    return BigBedTrack


class WebBigBedTrack(_WebLazyMixin, _bigbed_track_class()):
    def __init__(self, path: Path, mirror: wf.Mirror, *, reader, progress=None) -> None:
        self._web_init(mirror)
        super().__init__(path, reader=reader, progress=progress)


def _tabix_track_class():
    from .tabix_tracks import TabixAnnotationTrack

    return TabixAnnotationTrack


class WebTabixTrack(_WebLazyMixin, _tabix_track_class()):
    """A bgzipped GFF / GTF / BED with its .tbi / .csi on a web server: one sequence's
    pieces (from the index) are fetched when it is first shown."""

    WHOLE = (1 << 29) - 1          # past the end of any sequence a .tbi can hold

    def __init__(self, path: Path, mirror: wf.Mirror) -> None:
        self._web_init(mirror)
        super().__init__(path)

    def _local_ready(self, chrom: str) -> bool:
        got = self.web.region_ranges(chrom, 0, self.WHOLE, strict=False)
        if got is None:
            return True
        return self.web.ensure(got, wait=False) if got else True

    def _lines(self, chrom: str) -> list[str]:
        if not wf._on_main_thread():  # noqa: SLF001
            self.web.ensure_region(chrom, 0, self.WHOLE, wait=True, ahead=0, strict=False)
        return super()._lines(chrom)
