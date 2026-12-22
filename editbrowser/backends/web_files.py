"""Files opened from a web address (https://, http://, ftp://).

Every web file gets a *mirror*: a local file in the web cache folder, the same size
as the file on the server but sparse, so only the pieces that were fetched take disk
space. Beside it, ``<name>.ebweb`` (JSON: the address, size, ETag, Last-Modified)
and ``<name>.ebweb.parts`` (one bit per 64 KB block that is on disk). Caches made
before 2026-12-21 used ``.gbweb``; those are renamed when met (meta_path).

Why a mirror and not reading over the network as IGV does: every reader of the app
(the compiled BAM reader, pysam, the bigWig reader) then reads a local file at local
disk speed, and a place seen once is never fetched again, even after a restart.
The pieces a view needs are worked out from the file's index (``.bai``, ``.csi``,
``.tbi``, downloaded once and kept beside the mirror) and fetched in a few large
range requests (at least ``FETCH_MIN`` each, gaps under ``MERGE_GAP`` fetched with
them), over kept-alive connections, several at a time.

Files the app reads whole (GFF, BED, bedGraph, PAF, peaks, …) are fetched whole into
their mirror before they are opened. A genome (FASTA, gzipped FASTA, 2bit) is
downloaded whole into ``genomes/`` (gzipped FASTA unpacked on the way), since
sequence search, the overview and the genes read all of it.

The cache has a size limit (``set_cache_limit``): when the fetched pieces of track
mirrors pass it, the least recently used mirrors drop their data (the mirror, its
index and its header stay; the pieces come back when needed). Genomes are never
dropped automatically.

The window thread never waits on the network: ``ensure`` called on the main thread
for pieces that are missing starts them in the background and answers False (or
``WebNotReady`` from ``read``); ``add_listener`` callbacks run when they arrive, so
the view draws again.
"""

from __future__ import annotations

import gzip
import hashlib
import http.client
import json
import os
import re
import shutil
import ssl
import struct
import sys
import threading
import time
import urllib.parse
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable, Iterable

BLOCK = 1 << 16                 # a bit of the parts map: 64 KB
FETCH_MIN = 1 << 19             # a fetch is at least 512 KB (aligned)
FETCH_SPLIT = 1 << 23           # longer runs are fetched in 8 MB pieces, in parallel
MERGE_GAP = 1 << 18             # missing runs closer than 256 KB are fetched as one
HEADER_BYTES = 1 << 20          # fetched when a mirror is made (file header)
BGZF_MAX = 1 << 16              # the largest BGZF block
READ_AHEAD_BP = 100_000         # BAM / VCF bases fetched ahead on each side
TIMEOUT = 30.0                  # seconds without an answer: the fetch fails
WORKERS = 6                     # parallel connections for one file
USER_AGENT = "EditBrowser"
DEFAULT_LIMIT = 20 * 1024 ** 3  # web cache limit (track pieces), bytes
WHOLE_LIMIT = 4 * 1024 ** 3     # a track read whole may be at most this big

# what the app reads through an index (fetched in pieces); the rest is read whole
_INDEXES = {
    "bam": ((".bai", ".csi"), True),         # (index suffixes, also <name>.bai)
    "vcf": ((".tbi", ".csi"), False),
    "tabix": ((".tbi", ".csi"), False),      # bgzipped GFF / GTF / BED
}
_URL_RE = re.compile(r"^(https?|ftp|sftp):[/\\]+", re.I)   # \: a Path on Windows


class WebError(OSError):
    """A web file could not be fetched (no network, not found, refused…). Its text
    is plain words for people; ``kind`` says which ("offline", "no_server",
    "slow", "unreachable", "missing", "refused", "server", "" for others) and
    ``detail`` keeps the system's own words (for the errors log)."""

    def __init__(self, text: str = "", *, kind: str = "", detail: str = "") -> None:
        super().__init__(text)
        self.kind = kind
        self.detail = detail

    def __str__(self) -> str:
        return str(self.args[0]) if self.args else ""

    @property
    def offline(self) -> bool:
        return self.kind == "offline"


CONNECTION_KINDS = ("offline", "no_server", "slow", "unreachable")
OFFLINE_TEXT = ("No internet connection. Check your connection and try again. "
                "Genomes and tracks already kept on this computer still open.")


def _name_lookup_failed(exc: BaseException) -> bool:
    import socket

    seen = 0
    while exc is not None and seen < 5:
        seen += 1
        if isinstance(exc, socket.gaierror):
            return True
        text = str(exc).lower()
        if any(w in text for w in ("nodename nor servname", "name or service not known",
                                   "temporary failure in name resolution",
                                   "getaddrinfo failed", "no address associated")):
            return True
        reason = getattr(exc, "reason", None)          # urllib's URLError
        exc = reason if isinstance(reason, BaseException) else exc.__cause__
    return False


_online_check: list = [0.0, None]


def internet_up() -> bool:
    """Can this computer look up well-known web names? (Kept for 20 seconds.)"""
    import socket

    now = time.monotonic()
    if _online_check[1] is not None and now - _online_check[0] < 20:
        return _online_check[1]
    up = False
    for host in ("s3.amazonaws.com", "www.ncbi.nlm.nih.gov", "github.com"):
        try:
            socket.getaddrinfo(host, 443)
            up = True
            break
        except OSError:
            continue
    _online_check[:] = [now, up]
    return up


def connection_error(host: str, exc: BaseException) -> WebError:
    """Plain words for a request that never got an answer (qian 2026-12-09: the raw
    "[Errno 8] nodename nor servname provided" meant nothing)."""
    import errno
    import socket

    host = host or "the server"
    detail = f"{host}: {exc}"
    no_net = (errno.ENETUNREACH, errno.ENETDOWN, getattr(errno, "EHOSTUNREACH", -1))
    if getattr(exc, "errno", None) in no_net or "network is unreachable" in str(exc).lower():
        return WebError(OFFLINE_TEXT, kind="offline", detail=detail)
    if _name_lookup_failed(exc):
        if not internet_up():
            return WebError(OFFLINE_TEXT, kind="offline", detail=detail)
        return WebError(f"The server {host} could not be found. Check the address, or "
                        "try again later.", kind="no_server", detail=detail)
    if isinstance(exc, (TimeoutError, socket.timeout)) or "timed out" in str(exc).lower():
        return WebError(f"The server {host} did not answer in time. Your connection "
                        "may be slow, or the server busy; try again later.",
                        kind="slow", detail=detail)
    if isinstance(exc, ssl.SSLError) or "certificate" in str(exc).lower():
        return WebError(f"A secure connection to {host} could not be made (its "
                        "certificate could not be checked).", kind="unreachable",
                        detail=detail)
    return WebError(f"Could not connect to {host}. Check your connection and try "
                    "again.", kind="unreachable", detail=detail)


def as_web_error(exc: BaseException, url: str = "") -> BaseException:
    """``exc`` in plain words when it is a connection problem (else ``exc``)."""
    if isinstance(exc, WebError):
        return exc
    if isinstance(exc, (OSError, http.client.HTTPException)):
        host = urllib.parse.urlsplit(as_url(url)).hostname if url else ""
        return connection_error(host or "", exc)
    return exc


class WebNotReady(OSError):
    """Pieces asked for on the window thread are not here yet (they are on the way)."""


# --------------------------------------------------------------------------- addresses


def _sftp(url: str):
    """The sftp module when ``url`` is a file on a server over ssh (sftp://), else
    None: those addresses are read by ``sftp_files`` with the same answers."""
    if not url[:5].lower() == "sftp:":
        return None
    from editbrowser.backends import sftp_files

    return sftp_files


def is_url(text) -> bool:
    """True for an http(s) / ftp / sftp address (also one that went through ``Path``, which
    folds ``https://`` to ``https:/``)."""
    return bool(_URL_RE.match(str(text).strip()))


def as_url(text) -> str:
    """The address back from a string or a ``Path`` that folded its ``//``."""
    t = str(text).strip()
    m = _URL_RE.match(t)
    if not m:
        return t
    return f"{m.group(1).lower()}://{t[m.end():].replace(chr(92), '/')}"


def url_name(url: str) -> str:
    """The file name of an address (query and fragment left out, %xx decoded)."""
    path = urllib.parse.urlsplit(as_url(url)).path
    name = urllib.parse.unquote(path.rstrip("/").rsplit("/", 1)[-1])
    return name or "index"


def local_name(url: str) -> str:
    """The name the cached copy gets: ``.bgz`` (Ensembl's bgzip files) is kept as
    ``.gz``, the ending every reader here knows (bgzip is gzip)."""
    name = url_name(url)
    if name.lower().endswith(".bgz"):
        name = name[:-4] + ".gz"
    return name


def join_url(base: str, rel: str) -> str:
    return urllib.parse.urljoin(as_url(base), rel.strip())


def _key(url: str) -> str:
    return hashlib.sha1(as_url(url).encode("utf-8")).hexdigest()[:16]


# --------------------------------------------------------------------------- cache folder

_root_override: Path | None = None
_limit = DEFAULT_LIMIT


def cache_root() -> Path:
    """The web cache folder (``EDITBROWSER_WEB_CACHE`` overrides it)."""
    if _root_override is not None:
        return _root_override
    env = os.environ.get("EDITBROWSER_WEB_CACHE")
    if env:
        return Path(env).expanduser()
    if sys.platform == "darwin":
        base = Path.home() / "Library" / "Caches"
    elif sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA") or Path.home() / "AppData" / "Local")
    else:
        base = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache")
    old = base / "GenomeBrowser" / "web"                      # filled before the rename
    return old if old.is_dir() and not (base / "EditBrowser").exists() \
        else base / "EditBrowser" / "web"


def set_cache_root(path: Path | None) -> None:
    """Tests: put the cache somewhere else (None: back to the default)."""
    global _root_override
    _root_override = Path(path) if path is not None else None
    with _MIRRORS_LOCK:
        _MIRRORS.clear()


def set_cache_limit(nbytes: int) -> None:
    global _limit
    _limit = max(256 * 1024 ** 2, int(nbytes))


def cache_limit() -> int:
    return _limit


def tracks_dir() -> Path:
    return cache_root() / "tracks"


def genomes_dir() -> Path:
    return cache_root() / "genomes"


def mirror_path(url: str) -> Path:
    """Where the mirror of ``url`` is (made or not): ``tracks/<key>/<name>``."""
    return tracks_dir() / _key(url) / local_name(url)


def genome_path(url: str) -> Path:
    """Where a downloaded genome goes: ``genomes/<key>/<name>`` (``.gz`` dropped)."""
    name = local_name(url)
    if name.lower().endswith(".gz"):
        name = name[:-3]
    return genomes_dir() / _key(url) / name


_RESOLVED: dict = {}


def _resolved(path) -> Path:
    """``Path(path).resolve()``, remembered: the sequence of a FASTA is fetched many
    times a second (gene checks, drawing) and each resolve stats every folder on the
    way (about half of a background gene check was spent here, 2026-12-15)."""
    key = str(path)
    got = _RESOLVED.get(key)
    if got is None:
        got = Path(path).resolve()
        if len(_RESOLVED) > 4096:
            _RESOLVED.clear()
        _RESOLVED[key] = got
    return got


def _under(path: Path, folder: Path) -> bool:
    try:
        _resolved(path).relative_to(_resolved(folder))
        return True
    except (ValueError, OSError):
        return False


_WEB_MEMO: dict = {}


def is_web_path(path) -> bool:
    """True for a file in the web cache (a track mirror or a downloaded genome).

    Remembered per path and cache folder: the background gene check reads the
    genome's bases gene after gene, and working out the cache folder each time was
    85% of every read (2026-12-16)."""
    if is_url(path):
        return True
    key = (str(path), _root_override, os.environ.get("EDITBROWSER_WEB_CACHE"),
           os.environ.get("XDG_CACHE_HOME"), os.environ.get("LOCALAPPDATA"))
    got = _WEB_MEMO.get(key)
    if got is None:
        p = Path(path)
        got = _under(p, tracks_dir()) or _under(p, genomes_dir())
        if len(_WEB_MEMO) > 4096:
            _WEB_MEMO.clear()
        _WEB_MEMO[key] = got
    return got


META_SUFFIX = ".ebweb"        # the index beside a mirror (qian 2026-12-21: gb -> eb)
OLD_META_SUFFIX = ".gbweb"    # its name before; renamed to the new one when met
PARTS_END = ".parts"


def meta_path(path: Path) -> Path:
    path = Path(path)
    new = path.with_name(path.name + META_SUFFIX)
    if not new.exists():
        old = path.with_name(path.name + OLD_META_SUFFIX)
        if old.exists():
            try:
                os.replace(old, new)
                old_parts = old.with_name(old.name + PARTS_END)
                if old_parts.exists():
                    os.replace(old_parts, new.with_name(new.name + PARTS_END))
            except OSError:
                pass
    return new


def parts_path(path: Path) -> Path:
    """``<name>.ebweb.parts``: which blocks of the mirror are on disk."""
    meta = meta_path(path)                     # renames an old .gbweb pair first
    return meta.with_name(meta.name + PARTS_END)


def cached_files(folder: Path) -> list[Path]:
    """The mirrors under ``folder`` (one level down) that have an index beside them,
    new ``.ebweb`` or old ``.gbweb`` (renamed on the way)."""
    seen: dict[str, Path] = {}
    for end in (META_SUFFIX, OLD_META_SUFFIX):
        for meta in folder.glob("*/*" + end):
            data = meta.with_name(meta.name[: -len(end)])
            if str(data) not in seen:
                meta_path(data)
                seen[str(data)] = data
    return list(seen.values())


def url_of(path) -> str | None:
    """The web address a cached file came from (None for a local file)."""
    if is_url(path):
        return as_url(path)
    try:
        return json.loads(meta_path(Path(path)).read_text(encoding="utf-8")).get("url")
    except (OSError, ValueError, AttributeError):
        return None


# --------------------------------------------------------------------------- HTTP

_local = threading.local()
_proxies_cache: dict | None = None


def _ca_files() -> list[str]:
    """Certificate files to trust on top of Python's own: SSL_CERT_FILE, certifi,
    the system's bundle file, and on macOS the certificates of the keychains. A
    Python from python.org or conda on macOS does not read the keychain, so a site
    whose issuer is only there (or a network that inspects https with its own
    certificate, as many institutes do) failed with CERTIFICATE_VERIFY_FAILED."""
    out: list[str] = []
    env = os.environ.get("SSL_CERT_FILE")
    if env and Path(env).is_file():
        out.append(env)
    try:
        import certifi

        out.append(certifi.where())
    except Exception:  # noqa: BLE001 - optional
        pass
    for cand in ("/etc/ssl/cert.pem", "/etc/ssl/certs/ca-certificates.crt",
                 "/etc/pki/tls/certs/ca-bundle.crt"):
        if Path(cand).is_file():
            out.append(cand)
            break
    kc = _keychain_pem()
    if kc is not None:
        out.append(str(kc))
    return list(dict.fromkeys(out))


_KEYCHAINS = ("/System/Library/Keychains/SystemRootCertificates.keychain",
              "/Library/Keychains/System.keychain",
              "~/Library/Keychains/login.keychain-db")


def _keychain_pem() -> Path | None:
    """macOS: the keychains' certificates as one PEM file in the cache folder
    (made again once a day)."""
    if sys.platform != "darwin":
        return None
    dest = cache_root() / "keychain-certificates.pem"
    try:
        if dest.is_file() and time.time() - dest.stat().st_mtime < 86400:
            return dest
        import subprocess

        chains = [str(Path(k).expanduser()) for k in _KEYCHAINS
                  if Path(k).expanduser().exists()]
        got = subprocess.run(["/usr/bin/security", "find-certificate", "-a", "-p", *chains],
                             capture_output=True, timeout=20, check=False)
        pem = got.stdout or b""
        if b"BEGIN CERTIFICATE" not in pem:
            return dest if dest.is_file() else None
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_name(dest.name + ".tmp")
        tmp.write_bytes(pem)
        os.replace(tmp, dest)
        return dest
    except Exception:  # noqa: BLE001 - then the other certificate files only
        return dest if dest.is_file() else None


def _load_some(ctx: ssl.SSLContext, path: str) -> None:
    """Load a PEM bundle; a keychain export can hold a certificate OpenSSL rejects,
    which would stop the whole file, so then load it one certificate at a time."""
    try:
        ctx.load_verify_locations(cafile=path)
        return
    except (ssl.SSLError, OSError, ValueError):
        pass
    try:
        text = Path(path).read_text(encoding="ascii", errors="ignore")
    except OSError:
        return
    for block in re.findall(r"-----BEGIN CERTIFICATE-----.+?-----END CERTIFICATE-----",
                            text, re.S):
        try:
            ctx.load_verify_locations(cadata=block)
        except (ssl.SSLError, ValueError):
            continue


def _ssl_context() -> ssl.SSLContext:
    """Certificates are always checked: Python's own, plus ``_ca_files`` (the
    system's trust store through truststore when it is installed)."""
    ctx = getattr(_local, "ssl", None)
    if ctx is None:
        try:
            import truststore

            ctx = truststore.SSLContext(ssl.PROTOCOL_TLS_CLIENT)
        except Exception:  # noqa: BLE001 - optional
            ctx = ssl.create_default_context()
            for f in _ca_files():
                _load_some(ctx, f)
        _local.ssl = ctx
    return ctx


def _proxies() -> dict:
    global _proxies_cache
    if _proxies_cache is None:
        try:
            _proxies_cache = urllib.request.getproxies()
        except Exception:  # noqa: BLE001
            _proxies_cache = {}
    return _proxies_cache


def _connection(scheme: str, host: str, port: int | None) -> http.client.HTTPConnection:
    """This thread's kept-alive connection to ``host``."""
    pool = getattr(_local, "conns", None)
    if pool is None:
        pool = _local.conns = {}
    key = (scheme, host, port)
    conn = pool.get(key)
    if conn is not None:
        return conn
    proxy = _proxies().get(scheme)
    if proxy and urllib.request.proxy_bypass(host):
        proxy = None
    if proxy:
        pu = urllib.parse.urlsplit(proxy if "://" in proxy else "http://" + proxy)
        if scheme == "https":
            conn = http.client.HTTPSConnection(pu.hostname, pu.port or 80, timeout=TIMEOUT,
                                               context=_ssl_context())
            conn.set_tunnel(host, port or 443)
        else:
            conn = http.client.HTTPConnection(pu.hostname, pu.port or 80, timeout=TIMEOUT)
            conn._gb_absolute = True  # noqa: SLF001 - the proxy needs the whole address
    elif scheme == "https":
        conn = http.client.HTTPSConnection(host, port, timeout=TIMEOUT,
                                           context=_ssl_context())
    else:
        conn = http.client.HTTPConnection(host, port, timeout=TIMEOUT)
    pool[key] = conn
    return conn


def _drop_connection(conn) -> None:
    pool = getattr(_local, "conns", {}) or {}
    for k, v in list(pool.items()):
        if v is conn:
            pool.pop(k, None)
    try:
        conn.close()
    except Exception:  # noqa: BLE001
        pass


_redirects: dict[str, tuple[str, float]] = {}

# UCSC's download server (California) is slow from many places; UCSC keeps the same
# files on Amazon S3 (https://s3.amazonaws.com/genome-browser/...), which is much
# faster and sends pieces of files. Their addresses are asked there first; a file
# S3 does not have comes from UCSC itself. Saved addresses stay UCSC's.
UCSC_HOSTS = {"hgdownload.soe.ucsc.edu", "hgdownload.cse.ucsc.edu",
              "hgdownload.gi.ucsc.edu", "hgdownload.ucsc.edu"}
UCSC_FAST = "https://s3.amazonaws.com/genome-browser"
_FAST_PREFIXES = ("/goldenPath/", "/gbdb/", "/hubs/")
_fast_missing: set[str] = set()      # UCSC addresses S3 does not have
_fast_down: list[float | None] = [None]  # S3 unreachable: when it was last tried


def fast_copy(url: str) -> str | None:
    """The faster copy of a UCSC download address, or None."""
    if os.environ.get("EDITBROWSER_NO_FAST_COPY"):
        return None
    u = urllib.parse.urlsplit(url)
    if (u.hostname or "").lower() not in UCSC_HOSTS or u.query:
        return None
    if not u.path.startswith(_FAST_PREFIXES):
        return None
    return UCSC_FAST + u.path


def _request(url: str, headers: dict | None = None, method: str = "GET"):
    """(response, final address). A UCSC download address is asked at its faster
    copy first (``fast_copy``); falls back to UCSC when that copy is missing."""
    url = as_url(url)
    fast = fast_copy(url)
    down = _fast_down[0]
    if fast and url not in _fast_missing and (down is None or time.monotonic() - down > 300):
        try:
            resp, final = _request_direct(fast, headers, method)
        except WebError:
            _fast_down[0] = time.monotonic()
        else:
            if resp.status not in (403, 404):
                return resp, final
            resp.read()
            _fast_missing.add(url)
    return _request_direct(url, headers, method)


BUSY_WAITS = (2.0, 5.0, 10.0)      # seconds before asking a busy server again


def _request_direct(url: str, headers: dict | None = None, method: str = "GET"):
    """(response, final address). Follows redirects (remembered for 10 minutes);
    retries once at once on a dropped connection, then (a busy server refusing or
    dropping connections, or answering 502-504) after waits of ``BUSY_WAITS``."""
    url = as_url(url)
    first = url
    hit = _redirects.get(url)
    if hit is not None and time.monotonic() - hit[1] < 600:
        url = hit[0]
    for _hop in range(8):
        u = urllib.parse.urlsplit(url)
        if u.scheme not in ("http", "https"):
            raise WebError(f"Only http and https addresses can be read in pieces: {url}")
        target = u.path or "/"
        if u.query:
            target += "?" + u.query
        h = {"User-Agent": USER_AGENT, "Accept-Encoding": "identity"}
        h.update(headers or {})
        resp = None
        for attempt in range(len(BUSY_WAITS) + 2):
            conn = _connection(u.scheme, u.hostname or "", u.port)
            try:
                path = url if getattr(conn, "_gb_absolute", False) else target
                conn.request(method, path, headers=h)
                resp = conn.getresponse()
                if resp.status in (502, 503, 504) and attempt < len(BUSY_WAITS):
                    resp.read()                   # busy: wait, then ask again
                    time.sleep(BUSY_WAITS[attempt])
                    continue
                break
            except (http.client.HTTPException, OSError) as exc:
                _drop_connection(conn)
                # a dropped kept-alive connection: once at once; a busy server that
                # refuses connections (EBI's FTP does, ~1 in 5): again after a wait
                busy = isinstance(exc, (ConnectionRefusedError, ConnectionResetError,
                                        http.client.RemoteDisconnected))
                if attempt == 0:
                    continue                      # a new connection, at once
                if not busy or attempt > len(BUSY_WAITS):
                    raise connection_error(u.hostname or "", exc) from exc
                time.sleep(BUSY_WAITS[attempt - 1])
        assert resp is not None
        if resp.status in (301, 302, 303, 307, 308):
            loc = resp.getheader("Location") or ""
            resp.read()
            if not loc:
                raise WebError(f"{url}: redirected nowhere")
            url = urllib.parse.urljoin(url, loc)
            continue
        if url != first:
            _redirects[first] = (url, time.monotonic())
        if resp.status in (401, 403) and hit is not None:
            # a signed redirect that ran out: ask the first address again
            resp.read()
            _redirects.pop(first, None)
            return _request_direct(first, headers, method)
        return resp, url
    raise WebError(f"{first}: too many redirects")


def _status_error(resp, url: str) -> WebError:
    try:
        resp.read()
    except Exception:  # noqa: BLE001
        pass
    name = url_name(url)
    host = urllib.parse.urlsplit(as_url(url)).hostname or "the server"
    detail = f"HTTP {resp.status} {resp.reason}: {url}"
    if resp.status in (404, 410):
        return WebError(f"{name} is not on the server (it may have moved or been "
                        "removed).", kind="missing", detail=detail)
    if resp.status in (401, 403):
        return WebError(f"The server refused access to {name}.", kind="refused",
                        detail=detail)
    if resp.status == 429:
        return WebError(f"The server {host} asks to slow down; try again in a minute.",
                        kind="server", detail=detail)
    return WebError(f"The server {host} had a problem sending {name} (error "
                    f"{resp.status}); try again later.", kind="server", detail=detail)


def probe(url: str) -> dict:
    """Size, ETag, Last-Modified and whether the server sends pieces of ``url``
    (one request for its first byte)."""
    url = as_url(url)
    if _sftp(url):
        cached = _sftp_cached_info(url)
        if cached is not None:
            return cached
        return _sftp(url).probe(url)
    if url.lower().startswith("ftp:"):
        return {"size": None, "ranges": False, "etag": "", "modified": "", "url": url}
    resp, final = _request(url, {"Range": "bytes=0-0"})
    if resp.status not in (200, 206):
        raise _status_error(resp, url)
    size = None
    ranges = resp.status == 206
    cr = resp.getheader("Content-Range") or ""
    m = re.search(r"/(\d+)\s*$", cr)
    if m:
        size = int(m.group(1))
    elif resp.status == 200:
        cl = resp.getheader("Content-Length")
        size = int(cl) if cl and cl.isdigit() else None
    info = {"size": size, "ranges": ranges, "url": final, "via": _host_of(final),
            "etag": resp.getheader("ETag") or "",
            "modified": resp.getheader("Last-Modified") or "",
            "type": resp.getheader("Content-Type") or ""}
    if resp.status == 200:
        _drop_response(resp, final)     # the whole file is coming: do not read it
    else:
        resp.read()
    return info


def _host_of(url: str) -> str:
    return "s3" if url.startswith(UCSC_FAST + "/") else ""


def _same_file(old: dict, info: dict) -> bool:
    """The cached copy is of the server's file now. A copy made from the other of
    UCSC and its S3 copy has another ETag and date: then the size decides."""
    if int(old.get("size", -1)) != info["size"]:
        return False
    if (old.get("via") or "") != (info.get("via") or ""):
        return True
    return ((old.get("etag") or "") == info["etag"]
            and (old.get("modified") or "") == info["modified"])


def _changed_online(old: dict, info: dict) -> bool:
    """The server's file is another one than the copy kept (not only another
    address of the same file)."""
    if info.get("size") is not None and int(old.get("size", -1)) != info["size"]:
        return True
    if (old.get("via") or "") != (info.get("via") or ""):
        return False
    return bool(old.get("modified") and info.get("modified")
                and old["modified"] != info["modified"])


def set_label(path: Path, label: str) -> None:
    """A readable name for a web genome whose file name says little (Ensembl's
    "unmasked.fa.bgz"): shown on its tab instead of the file name."""
    meta = _load_meta(Path(path))
    if meta is None or not label:
        return
    meta["label"] = label
    try:
        _write_meta(Path(path), meta)
    except OSError:
        pass


def shown_name(path) -> str:
    """The name to show for a genome file: its label when it has one."""
    try:
        meta = _load_meta(Path(path)) if is_web_path(path) else None
    except Exception:  # noqa: BLE001
        meta = None
    return str((meta or {}).get("label") or Path(path).name)


def take_change_note(path: Path) -> str:
    """A plain note when the web file behind ``path`` changed online since it was
    last opened ("" else); said once: the note is then cleared."""
    meta = _load_meta(Path(path))
    if not meta or not meta.get("was"):
        return ""
    when = meta.get("modified") or ""
    meta.pop("was", None)
    try:
        _write_meta(Path(path), meta)
    except OSError:
        pass
    return ("This file changed online since you last opened it; the new version is "
            "shown" + (f" (dated {when})." if when else "."))


# server (sftp) files taken from the cache without asking the server: checked
# once, the first time a piece of them really has to be read
_UNCHECKED: set[str] = set()
_SFTP_INDEX_ENDINGS = (".fai", ".gzi", ".bai", ".csi", ".tbi", ".crai")


def _sftp_cached_info(url: str) -> dict | None:
    """For a server file kept in the cache while no connection to its server is
    open: its size and date as they were, so reopening a session does not ask for
    a sign-in (qian 2026-12-17: only when the server's content is needed). The
    first piece read from the server checks it is still the same file."""
    try:
        if _sftp(url).is_connected(url):
            return None
    except Exception:  # noqa: BLE001
        return None
    for path in (mirror_path(url), genome_path(url)):
        meta = _load_meta(path)
        if meta is not None and path.is_file() and meta.get("url") == url:
            _UNCHECKED.add(url)
            return {"size": int(meta["size"]), "ranges": True, "url": url, "via": "",
                    "etag": meta.get("etag") or "", "modified": meta.get("modified") or "",
                    "type": "", "cached": True}
    # an index beside a kept file (genome.fa.fai next to genome.fa)
    low = url.lower()
    for end in _SFTP_INDEX_ENDINGS:
        if low.endswith(end):
            base = url[:-len(end)]
            for path in (mirror_path(base), genome_path(base)):
                beside = path.with_name(path.name + url[-len(end):])
                if beside.is_file() and _load_meta(path) is not None:
                    return {"size": beside.stat().st_size, "ranges": True, "url": url,
                            "via": "", "etag": "", "modified": "", "type": "",
                            "cached": True}
    return None


def _check_sftp_once(url: str) -> None:
    """The first piece read of a server file taken from the cache: is the
    server's file still the one kept?"""
    if url not in _UNCHECKED:
        return
    _UNCHECKED.discard(url)
    info = _sftp(url).probe(url)
    for path in (mirror_path(url), genome_path(url)):
        old = _load_meta(path)
        if old is not None and old.get("url") == url:
            if not _same_file(old, info):
                raise WebError(f"{url_name(url)} was changed on the server since it was "
                               "last read. Close it and open it again to read the new "
                               "version.", kind="changed")
            return


def get_range(url: str, start: int, end: int, size: int | None = None) -> bytes:
    """Bytes [start, end) of ``url``. With ``size``, a file of another size (the
    server's copy changed, or UCSC and its S3 copy differ) is an error."""
    if _sftp(as_url(url)):
        _check_sftp_once(as_url(url))
        return _sftp(as_url(url)).get_range(as_url(url), start, end, size)
    resp, final = _request(url, {"Range": f"bytes={start}-{end - 1}"})
    if resp.status == 206 and size is not None:
        m = re.search(r"/(\d+)\s*$", resp.getheader("Content-Range") or "")
        if m and int(m.group(1)) != size:
            resp.read()
            raise WebError(f"{url_name(url)} was replaced online while it was open. "
                           "Close it and open it again to read the new version.",
                           kind="changed")
    if resp.status == 206:
        try:
            data = resp.read()
        except (http.client.HTTPException, OSError) as exc:
            raise WebError(f"Connection lost while reading {url_name(url)}: {exc}") from exc
        if len(data) != end - start:
            raise WebError(f"{url_name(url)}: got {len(data)} bytes, wanted {end - start}")
        return data
    if resp.status == 200:
        _drop_response(resp, final)
        raise WebError(f"The server of {url_name(url)} does not send parts of files.")
    raise _status_error(resp, final)


def fetch_text(url: str, limit: int = 32 * 1024 ** 2) -> str:
    """A small text file (hub.txt, trackDb.txt…), whole."""
    url = as_url(url)
    if _sftp(url):
        data = _sftp(url).read_whole(url, limit)
    elif url.lower().startswith("ftp:"):
        try:
            with urllib.request.urlopen(url, timeout=TIMEOUT,  # noqa: S310
                                        context=_ssl_context()) as fh:
                data = fh.read(limit + 1)
        except OSError as exc:
            raise as_web_error(exc, url) from exc
    else:
        resp, final = _request(url)
        if resp.status != 200:
            raise _status_error(resp, final)
        data = resp.read(limit + 1)
        if len(data) > limit:
            resp.close()
            _drop_all()
            raise WebError(f"{url_name(url)} is too large to be a text listing.")
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return data.decode("utf-8", errors="replace")


def _drop_response(resp, url: str) -> None:
    """Close a response without reading its body (and its connection with it)."""
    try:
        resp.close()
    except Exception:  # noqa: BLE001
        pass
    u = urllib.parse.urlsplit(url)
    pool = getattr(_local, "conns", {}) or {}
    for k, c in list(pool.items()):
        if k[1] == (u.hostname or ""):
            _drop_connection(c)


def _drop_all() -> None:
    for c in list((getattr(_local, "conns", {}) or {}).values()):
        _drop_connection(c)


def download(url: str, dest: Path, *, progress: Callable[[int, int], None] | None = None,
             cancel: Callable[[], bool] | None = None, gunzip: bool = False) -> Path:
    """The whole of ``url`` to ``dest`` (written to ``dest.part`` first). ``gunzip``
    unpacks a gzip (or BGZF) file on the way."""
    url = as_url(url)
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    if _sftp(url):
        fh, total = _sftp(url).open_stream(url)
        close = fh.close
    elif url.lower().startswith("ftp:"):
        try:
            fh = urllib.request.urlopen(url, timeout=TIMEOUT,  # noqa: S310
                                        context=_ssl_context())
        except OSError as exc:
            raise as_web_error(exc, url) from exc
        total = int(fh.headers.get("Content-Length") or 0)
        close = fh.close
    else:
        resp, final = _request(url)
        if resp.status != 200:
            raise _status_error(resp, final)
        fh = resp
        total = int(resp.getheader("Content-Length") or 0)

        def close() -> None:
            resp.close()
            _drop_all()
    unz = zlib.decompressobj(16 + zlib.MAX_WBITS) if gunzip else None
    done = 0
    try:
        with open(part, "wb") as out:
            while True:
                if cancel is not None and cancel():
                    raise WebError("Cancelled.")
                chunk = fh.read(1 << 20)
                if not chunk:
                    break
                done += len(chunk)
                if unz is not None:
                    data = chunk
                    while data:
                        out.write(unz.decompress(data))
                        if unz.eof:      # BGZF / concatenated gzip: next member
                            data = unz.unused_data
                            unz = zlib.decompressobj(16 + zlib.MAX_WBITS)
                        else:
                            data = b""
                else:
                    out.write(chunk)
                if progress is not None:
                    progress(done, total)
            if unz is not None:
                out.write(unz.flush())
    except BaseException as exc:
        close()
        try:
            part.unlink()
        except OSError:
            pass
        if isinstance(exc, (TimeoutError, ConnectionError, http.client.HTTPException)):
            raise as_web_error(exc, url) from exc       # cut off on the way
        raise
    close()
    os.replace(part, dest)
    return dest


# --------------------------------------------------------------------------- mirrors

_MIRRORS: dict[str, "Mirror"] = {}
_MIRRORS_LOCK = threading.Lock()
_listeners: list[Callable[[], None]] = []
_pool: ThreadPoolExecutor | None = None
_pool_lock = threading.Lock()


def add_listener(fn: Callable[[], None]) -> None:
    """``fn()`` is called (from a worker) when pieces fetched in the background land."""
    if fn not in _listeners:
        _listeners.append(fn)


def remove_listener(fn) -> None:
    if fn in _listeners:
        _listeners.remove(fn)


def _tell() -> None:
    for fn in list(_listeners):
        try:
            fn()
        except Exception:  # noqa: BLE001 - a listener must not stop the others
            pass


def _background() -> ThreadPoolExecutor:
    global _pool
    with _pool_lock:
        if _pool is None:
            _pool = ThreadPoolExecutor(max_workers=WORKERS, thread_name_prefix="web")
        return _pool


def _on_main_thread() -> bool:
    return threading.current_thread() is threading.main_thread()


def _make_sparse(path: Path) -> None:
    """Windows: mark the file sparse, so its size takes no disk space."""
    if sys.platform != "win32":
        return
    try:
        import subprocess

        subprocess.run(["fsutil", "sparse", "setflag", str(path)], check=False,  # noqa: S603,S607
                       capture_output=True, timeout=10)
    except Exception:  # noqa: BLE001
        pass


class Mirror:
    """The local sparse copy of one web file (see the module notes)."""

    def __init__(self, path: Path, meta: dict) -> None:
        self.path = Path(path)
        self.url = meta["url"]
        self.size = int(meta["size"])
        self.meta = meta
        self.nblocks = -(-self.size // BLOCK) if self.size else 0
        self._parts_path = parts_path(self.path)
        self._have = bytearray((self.nblocks + 7) // 8)
        try:
            raw = self._parts_path.read_bytes()
            if len(raw) == len(self._have) and self.path.is_file():
                self._have[:] = raw
        except OSError:
            pass
        self._cond = threading.Condition()
        self._save_lock = threading.Lock()
        self._busy: set[int] = set()          # blocks being fetched
        self._dirty = False
        self._saved = 0.0
        self._used = 0.0
        self._index = None                    # parsed .bai / .csi / .tbi
        self._index_failed = False
        self._names: list[str] | None = None  # BAM reference names
        self.failed: str = ""                 # last background error

    # ---- blocks

    def _has(self, b: int) -> bool:
        return bool(self._have[b >> 3] & (1 << (b & 7)))

    def _set(self, b: int) -> None:
        self._have[b >> 3] |= 1 << (b & 7)

    @property
    def complete(self) -> bool:
        full, rest = divmod(self.nblocks, 8)
        if any(x != 0xFF for x in self._have[:full]):
            return False
        return not rest or self._have[full] == (1 << rest) - 1

    def fetched_bytes(self) -> int:
        n = sum(bin(x).count("1") for x in self._have)
        return min(self.size, n * BLOCK)

    def missing(self, start: int, end: int) -> list[tuple[int, int]]:
        """Missing block runs [b0, b1) over bytes [start, end)."""
        start, end = max(0, start), min(self.size, end)
        if end <= start:
            return []
        out: list[tuple[int, int]] = []
        b, last = start // BLOCK, (end - 1) // BLOCK
        while b <= last:
            if self._has(b):
                b += 1
                continue
            a = b
            while b <= last and not self._has(b):
                b += 1
            out.append((a, b))
        return out

    def have(self, start: int, end: int) -> bool:
        return not self.missing(start, end)

    # ---- fetching

    def _plan(self, ranges: Iterable[tuple[int, int]],
              min_fetch: int | None = None) -> list[tuple[int, int]]:
        """Missing block runs for byte ranges: each at least FETCH_MIN (or
        ``min_fetch``), runs closer than MERGE_GAP joined, long runs cut in
        FETCH_SPLIT pieces."""
        runs: list[tuple[int, int]] = []
        grow = max(1, (FETCH_MIN if min_fetch is None else min_fetch) // BLOCK)
        for s, e in sorted(ranges):
            for a, b in self.missing(s, e):
                if b - a < grow:
                    b = min(self.nblocks, a + grow)
                runs.append((a, b))
        runs.sort()
        merged: list[list[int]] = []
        gap = MERGE_GAP // BLOCK
        for a, b in runs:
            if merged and a <= merged[-1][1] + gap:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        out: list[tuple[int, int]] = []
        step = FETCH_SPLIT // BLOCK
        for a, b in merged:
            for x in range(a, b, step):
                out.append((x, min(b, x + step)))
        return out

    def _fetch_run(self, a: int, b: int) -> None:
        """Make blocks [a, b) local: fetch the ones nobody else is fetching, one
        stretch at a time, and wait for the ones others are fetching."""
        while True:
            with self._cond:
                while True:
                    mine = [k for k in range(a, b)
                            if not self._has(k) and k not in self._busy]
                    if mine:
                        break
                    if all(self._has(k) for k in range(a, b)):
                        return
                    if not self._cond.wait(timeout=TIMEOUT * 2):
                        raise WebError(f"{url_name(self.url)}: timed out waiting for data")
                lo = mine[0]
                # only the first stretch of blocks that are mine in a row
                hi = lo
                while hi < b and not self._has(hi) and hi not in self._busy:
                    hi += 1
                self._busy.update(range(lo, hi))
            try:
                s, e = lo * BLOCK, min(self.size, hi * BLOCK)
                data = get_range(self.url, s, e, self.size)
                with open(self.path, "r+b") as fh:
                    fh.seek(s)
                    fh.write(data)
                self._keep_mtime()
                with self._cond:
                    for k in range(lo, hi):
                        self._set(k)
                    self._dirty = True
            finally:
                with self._cond:
                    self._busy.difference_update(range(lo, hi))
                    self._cond.notify_all()
            self._save_parts()
            # then the rest of the run: blocks before and after that others had

    def ensure(self, ranges: Iterable[tuple[int, int]], *, wait: bool | None = None,
               min_fetch: int | None = None) -> bool:
        """Make bytes in ``ranges`` [(start, end), …] local. True when they are.
        ``wait`` None: wait unless on the window thread; when not waiting, missing
        pieces are fetched in the background (listeners told when they land).
        ``min_fetch``: smallest piece asked for (default FETCH_MIN)."""
        ranges = [(max(0, int(s)), min(self.size, int(e))) for s, e in ranges]
        ranges = [(s, e) for s, e in ranges if e > s]
        self._touch()
        if all(self.have(s, e) for s, e in ranges):
            return True
        plan = self._plan(ranges, min_fetch)
        if wait is None:
            wait = not _on_main_thread()
        if not wait:
            self._fetch_later(plan)
            return False
        if len(plan) == 1:
            self._fetch_run(*plan[0])
        else:
            futs = [_background().submit(self._fetch_run, a, b) for a, b in plan[1:]]
            self._fetch_run(*plan[0])
            for f in futs:
                f.result()
        return True

    def _fetch_later(self, plan) -> None:
        def job(a=None, b=None) -> None:
            try:
                self._fetch_run(a, b)
                self.failed = ""
            except Exception as exc:  # noqa: BLE001 - shown as the track's note
                self.failed = str(exc)
                return
            _tell()

        with self._cond:
            plan = [(a, b) for a, b in plan if any(k not in self._busy for k in range(a, b))]
        for a, b in plan:
            _background().submit(job, a, b)

    def prefetch(self, ranges) -> None:
        """Fetch ``ranges`` in the background (read-ahead); never waits."""
        ranges = [(max(0, int(s)), min(self.size, int(e))) for s, e in ranges]
        if all(self.have(s, e) for s, e in ranges if e > s):
            return
        plan = self._plan([(s, e) for s, e in ranges if e > s])
        with self._cond:
            plan = [(a, b) for a, b in plan
                    if any(k not in self._busy for k in range(a, b))]

        def job(a, b) -> None:
            try:
                self._fetch_run(a, b)
            except Exception:  # noqa: BLE001 - fetched again when needed
                pass

        for a, b in plan:
            _background().submit(job, a, b)

    def ensure_all(self, progress: Callable[[int, int], None] | None = None,
                   cancel: Callable[[], bool] | None = None) -> None:
        """The whole file (a track read whole, or a BAM's coverage)."""
        plan = self._plan([(0, self.size)])
        total = max(1, self.size)
        futs = []
        pool = _background()
        for a, b in plan:
            futs.append(pool.submit(self._fetch_run, a, b))
        try:
            for f in futs:
                while True:
                    if cancel is not None and cancel():
                        for g in futs:
                            g.cancel()
                        raise WebError("Cancelled.")
                    if progress is not None:
                        progress(self.fetched_bytes(), total)
                    try:
                        f.result(timeout=0.25)
                        break
                    except TimeoutError:
                        continue
        finally:
            self._save_parts(force=True)
        if progress is not None:
            progress(total, total)

    def read(self, offset: int, size: int, *, wait: bool | None = None) -> bytes:
        """Bytes [offset, offset + size), fetched first when needed. On the window
        thread (unless ``wait``), missing bytes raise ``WebNotReady`` (they are
        fetched meanwhile)."""
        end = min(self.size, offset + size)
        if end <= offset:
            return b""
        if not self.ensure([(offset, end)], wait=wait):
            raise WebNotReady(f"{url_name(self.url)}: loading")
        with open(self.path, "rb") as fh:
            fh.seek(offset)
            return fh.read(end - offset)

    # ---- book-keeping

    def _keep_mtime(self) -> None:
        """The mirror keeps the time it was made: its index, and coverage files built
        from it later, must not look older than the data file."""
        made = float(self.meta.get("made") or 0)
        if made:
            try:
                os.utime(self.path, (time.time(), made))
            except OSError:
                pass

    def _touch(self) -> None:
        now = time.time()
        if now - self._used > 60:
            self._used = now
            try:
                os.utime(meta_path(self.path), None)
            except OSError:
                pass

    def _save_parts(self, force: bool = False) -> None:
        # one save at a time: two fetch threads saving together shared the .tmp
        # file, the second os.replace failed and its blocks were marked saved but
        # never written, so a reopened mirror fetched them again (a sign-in for
        # a server file, CI run #23/#24)
        with self._save_lock:
            now = time.monotonic()
            if not self._dirty or (not force and now - self._saved < 2.0):
                return
            with self._cond:
                data = bytes(self._have)
                self._dirty = False
            self._saved = now
            tmp = self._parts_path.with_name(self._parts_path.name + ".tmp")
            try:
                tmp.write_bytes(data)
                os.replace(tmp, self._parts_path)
            except OSError:
                with self._cond:
                    self._dirty = True       # try again next time

    def flush(self) -> None:
        self._save_parts(force=True)

    def drop_data(self) -> None:
        """Give back the disk space of the fetched pieces (all but the header)."""
        with self._cond:
            keep = min(self.nblocks, -(-HEADER_BYTES // BLOCK))
            try:
                with open(self.path, "r+b") as fh:
                    head = fh.read(min(self.size, keep * BLOCK)) if self.have(
                        0, keep * BLOCK) else b""
                    fh.truncate(0)
                    fh.truncate(self.size)
                    if head:
                        fh.seek(0)
                        fh.write(head)
            except OSError:
                return
            self._have = bytearray(len(self._have))
            if head:
                for k in range(keep):
                    self._set(k)
            self._dirty = True
        self._save_parts(force=True)

    # ---- index: which bytes hold a region

    def index_path(self) -> Path | None:
        p = self.meta.get("index")
        return Path(p) if p else None

    def _load_index(self):
        if self._index is not None or self._index_failed:
            return self._index
        ip = self.index_path()
        try:
            self._index = read_index(ip) if ip is not None else None
        except (OSError, ValueError, struct.error, zlib.error, EOFError):
            self._index = None
        if self._index is None:
            self._index_failed = True
        return self._index

    def _ref_id(self, chrom: str) -> int | None:
        ix = self._load_index()
        if ix is None:
            return None
        names = ix.get("names") or self._bam_names()
        if not names:
            return None
        try:
            return names.index(chrom)
        except ValueError:
            return None

    def _bam_names(self) -> list[str]:
        if self._names is None:
            try:
                self._names = bam_reference_names(self)
            except (OSError, ValueError, struct.error, zlib.error):
                self._names = []
        return self._names

    def region_ranges(self, chrom: str, start: int, end: int, *,
                      strict: bool = True) -> list[tuple[int, int]] | None:
        """File byte ranges that may hold records over [start, end) of ``chrom``
        (None: no index to tell, [] nothing there)."""
        ix = self._load_index()
        tid = self._ref_id(chrom)
        if ix is None or tid is None:
            return None
        return index_ranges(ix, tid, max(0, int(start)), max(int(start) + 1, int(end)),
                            self.size, strict=strict)

    def ensure_region(self, chrom: str, start: int, end: int, *,
                      wait: bool | None = None, ahead: int = READ_AHEAD_BP,
                      strict: bool = True) -> bool:
        """The bytes of a region (see ``region_ranges``); neighbours ``ahead`` bases on
        each side are fetched in the background. True when the region is local."""
        got = self.region_ranges(chrom, start, end, strict=strict)
        if got is None:
            return True                      # nothing to go by: readers see an error
        if ahead > 0:
            more = (self.region_ranges(chrom, max(0, start - ahead), start) or []) + \
                (self.region_ranges(chrom, end, end + ahead) or [])
            if more:
                self.prefetch(more)
        return self.ensure(got, wait=wait) if got else True


def _load_meta(path: Path) -> dict | None:
    try:
        meta = json.loads(meta_path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(meta, dict) or "url" not in meta or "size" not in meta:
        return None
    return meta


def mirror_for(path) -> Mirror | None:
    """The mirror a cached path belongs to (None for any other file)."""
    if path is None:
        return None
    p = Path(path)
    key = str(p)
    with _MIRRORS_LOCK:
        got = _MIRRORS.get(key)
    if got is not None:
        return got
    if not _under(p, tracks_dir()):
        return None
    meta = _load_meta(p)
    if meta is None or meta.get("whole"):
        return None
    m = Mirror(p, meta)
    with _MIRRORS_LOCK:
        return _MIRRORS.setdefault(key, m)


def flush_all() -> None:
    with _MIRRORS_LOCK:
        ms = list(_MIRRORS.values())
    for m in ms:
        m.flush()


def _write_meta(path: Path, meta: dict) -> None:
    tmp = meta_path(path).with_name(meta_path(path).name + ".tmp")
    tmp.write_text(json.dumps(meta, indent=1), encoding="utf-8")
    os.replace(tmp, meta_path(path))


def _index_candidates(url: str, kind: str) -> list[tuple[str, str]]:
    """(index address, local suffix) to try, most likely first."""
    u = as_url(url)
    parts = urllib.parse.urlsplit(u)
    base, q = parts._replace(query="", fragment="").geturl(), parts.query

    def with_q(x: str) -> str:
        return x + ("?" + q if q else "")

    out = []
    if kind == "bam":
        out += [(with_q(base + ".bai"), ".bai"), (with_q(base + ".csi"), ".csi")]
        if base.lower().endswith(".bam"):
            out.append((with_q(base[:-4] + ".bai"), ".bai"))
        if base.lower().endswith(".cram"):
            out = [(with_q(base + ".crai"), ".crai")]
    elif kind in ("vcf", "tabix"):
        out += [(with_q(base + ".tbi"), ".tbi"), (with_q(base + ".csi"), ".csi")]
    return out


def open_mirror(url: str, kind: str, *, index_url: str | None = None,
                progress: Callable[[str, float], None] | None = None,
                cancel: Callable[[], bool] | None = None) -> Mirror:
    """Make (or reuse) the mirror of ``url``: size from the server, the index
    downloaded beside it, the first ``HEADER_BYTES`` fetched. A mirror whose file
    changed on the server (size, ETag or Last-Modified) starts again."""
    url = as_url(url)
    path = mirror_path(url)
    path.parent.mkdir(parents=True, exist_ok=True)
    if progress is not None:
        progress("Asking the server…", 0.05)
    info = probe(url)
    if info["size"] is None:
        raise WebError(f"The server does not say how large {url_name(url)} is.")
    if not info["ranges"]:
        raise WebError(f"The server of {url_name(url)} does not send parts of files, "
                       "so it can only be downloaded whole.")
    old = _load_meta(path)
    same = old is not None and _same_file(old, info) and path.is_file()
    meta = old if same else {"url": url, "size": info["size"], "etag": info["etag"],
                             "modified": info["modified"], "kind": kind,
                             "made": time.time(), "via": info.get("via", "")}
    if not same and old is not None and _changed_online(old, info):
        meta["was"] = old.get("modified") or "an earlier version"   # told once
    if not same:
        with _MIRRORS_LOCK:
            _MIRRORS.pop(str(path), None)
        parts_path(path).unlink(missing_ok=True)
        with open(path, "wb") as fh:
            _make_sparse(path)
            fh.truncate(info["size"])
        os.utime(path, (meta["made"], meta["made"]))
    # the index, beside the mirror under the name the readers look for
    if kind in _INDEXES and not (same and meta.get("index") and Path(meta["index"]).is_file()):
        if progress is not None:
            progress("Downloading the index…", 0.2)
        cands = [(index_url, Path(urllib.parse.urlsplit(index_url).path).suffix or ".bai")] \
            if index_url else _index_candidates(url, kind)
        got = None
        errors = []
        for iu, suffix in cands:
            if cancel is not None and cancel():
                raise WebError("Cancelled.")
            dest = path.with_name(path.name + suffix)
            try:
                download(iu, dest, cancel=cancel)
                got = dest
                break
            except WebError as exc:
                if str(exc) == "Cancelled." or exc.kind in CONNECTION_KINDS:
                    raise                # no network: not a missing index
                errors.append(str(exc))
        if got is None:
            raise WebError(f"No index found for {url_name(url)} (looked for "
                           + ", ".join(url_name(c[0]) for c in cands)
                           + "). Web files of this kind need one on the server.")
        meta["index"] = str(got)
    _write_meta(path, meta)
    m = mirror_for(path)
    assert m is not None
    if progress is not None:
        progress("Reading the header…", 0.6)
    # the header, and the end (readers check the end-of-file marker)
    m.ensure([(0, min(m.size, HEADER_BYTES)), (max(0, m.size - BLOCK), m.size)], wait=True)
    if kind == "bam":
        # a long header (many sequences) can run past the first megabyte
        names = bam_reference_names(m)
        m._names = names
    m.flush()
    enforce_limit(keep={path})
    return m


def open_whole(url: str, *, progress: Callable[[str, float], None] | None = None,
               cancel: Callable[[], bool] | None = None, limit: int = WHOLE_LIMIT) -> Path:
    """A web file the app reads whole, downloaded into the cache (reused while the
    server's copy is the same)."""
    url = as_url(url)
    path = mirror_path(url)
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        info = probe(url)
    except WebError:
        old = _load_meta(path)
        if old is not None and old.get("whole") and path.is_file():
            return path                    # offline: the copy from last time
        raise
    old = _load_meta(path)
    if (old is not None and old.get("whole") and path.is_file()
            and _same_file(old, dict(info, size=info["size"] or -2))):
        return path
    if info["size"] is not None and info["size"] > limit:
        raise WebError(f"{url_name(url)} is {info['size'] / 1e9:.1f} GB. Files of this kind "
                       "are read whole, so download it and open the local copy instead.")

    def tick(done: int, total: int) -> None:
        if progress is not None:
            progress(f"Downloading {_mb(done)} of {_mb(total)}" if total
                     else f"Downloading {_mb(done)}", done / total if total else 0.0)

    download(url, path, progress=tick, cancel=cancel)
    meta = {"url": url, "size": path.stat().st_size, "etag": info["etag"],
            "modified": info["modified"], "whole": True, "made": time.time(),
            "via": info.get("via", "")}
    if old is not None and old.get("whole") and _changed_online(old, info):
        meta["was"] = old.get("modified") or "an earlier version"   # told once
    _write_meta(path, meta)
    enforce_limit(keep={path})
    return path


def download_genome(url: str, *, progress: Callable[[str, float], None] | None = None,
                    cancel: Callable[[], bool] | None = None) -> Path:
    """A genome (FASTA, gzipped FASTA, 2bit) into ``genomes/``; reused when there."""
    url = as_url(url)
    dest = genome_path(url)
    meta = _load_meta(dest)
    if meta is not None and dest.is_file():
        return dest
    gz = url_name(url).lower().endswith(".gz")

    def tick(done: int, total: int) -> None:
        if progress is not None:
            progress(f"Downloading {_mb(done)} of {_mb(total)}" if total
                     else f"Downloading {_mb(done)}", done / total if total else 0.0)

    download(url, dest, progress=tick, cancel=cancel, gunzip=gz)
    _write_meta(dest, {"url": url, "size": dest.stat().st_size, "genome": True,
                       "made": time.time()})
    return dest


def _mb(n: int) -> str:
    if n >= 1e9:
        return f"{n / 1e9:.2f} GB"
    return f"{n / 1e6:.1f} MB"


# --------------------------------------------------------------------------- cache size


def cache_usage() -> dict:
    """Bytes on disk: {"tracks": …, "genomes": …, "files": n}."""
    out = {"tracks": 0, "genomes": 0, "files": 0}
    for key, folder in (("tracks", tracks_dir()), ("genomes", genomes_dir())):
        if not folder.is_dir():
            continue
        for f in folder.rglob("*"):
            if f.is_file():
                out[key] += _disk_bytes(f)
                out["files"] += 1
    return out


def _disk_bytes(f: Path) -> int:
    try:
        st = f.stat()
    except OSError:
        return 0
    blocks = getattr(st, "st_blocks", None)
    return min(st.st_size, blocks * 512) if blocks is not None else st.st_size


def enforce_limit(keep: Iterable[Path] = ()) -> int:
    """Drop the data of the least recently used track mirrors until the cache is
    under its limit. Returns bytes given back."""
    keep_s = {str(Path(k)) for k in keep}
    folder = tracks_dir()
    if not folder.is_dir():
        return 0
    items = []
    total = 0
    for data in cached_files(folder):
        meta_file = meta_path(data)
        used = _disk_bytes(data)
        total += used
        try:
            when = meta_file.stat().st_mtime
        except OSError:
            when = 0
        items.append((when, data, used))
    if total <= _limit:
        return 0
    freed = 0
    for _when, data, used in sorted(items):
        if total - freed <= _limit * 0.8:
            break
        if str(data) in keep_s or used <= HEADER_BYTES:
            continue
        with _MIRRORS_LOCK:
            if str(data) in _MIRRORS:
                continue                 # open in this run: a reader may be on it
        meta = _load_meta(data)
        if meta is None:
            continue
        if meta.get("whole"):
            try:
                data.unlink()
                meta_path(data).unlink()
            except OSError:
                continue
        else:
            m = mirror_for(data)
            if m is None:
                continue
            m.drop_data()
        freed += used
    return freed


def clear_cache(genomes: bool = False) -> None:
    """Remove every track mirror (and the downloaded genomes when asked)."""
    with _MIRRORS_LOCK:
        _MIRRORS.clear()
    for folder in [tracks_dir()] + ([genomes_dir()] if genomes else []):
        if folder.is_dir():
            shutil.rmtree(folder, ignore_errors=True)


# --------------------------------------------------------------------------- indexes


def _bgzf_inflate(raw: bytes) -> bytes:
    """A whole BGZF / gzip file in memory."""
    out = []
    data = raw
    while data:
        d = zlib.decompressobj(16 + zlib.MAX_WBITS)
        out.append(d.decompress(data))
        data = d.unused_data
        if not d.eof:
            break
    return b"".join(out)


def read_index(path: Path) -> dict:
    """A BAI, CSI or TBI index: {"refs": [(bins {bin: [(beg, end)]}, linear [..])],
    "min_shift", "depth", "names" (TBI / CSI with names, else None), "kind"}."""
    raw = Path(path).read_bytes()
    if raw[:2] == b"\x1f\x8b":
        raw = _bgzf_inflate(raw)
    magic = raw[:4]
    p = 4
    names = None
    if magic == b"BAI\1":
        min_shift, depth, kind = 14, 5, "bai"
    elif magic == b"TBI\1":
        min_shift, depth, kind = 14, 5, "tbi"
        n_ref, = struct.unpack_from("<i", raw, p)
        p += 4 + 24
        l_nm, = struct.unpack_from("<i", raw, p)
        p += 4
        names = [x.decode(errors="replace") for x in raw[p:p + l_nm].split(b"\0") if x]
        p += l_nm
        p -= 0
        refs, _ = _read_bins(raw, p, n_ref, linear=True)
        return {"refs": refs, "min_shift": min_shift, "depth": depth, "names": names,
                "kind": kind}
    elif magic == b"CSI\1":
        min_shift, depth, l_aux = struct.unpack_from("<iii", raw, p)
        p += 12
        aux = raw[p:p + l_aux]
        p += l_aux
        if len(aux) >= 28:
            l_nm, = struct.unpack_from("<i", aux, 24)
            names = [x.decode(errors="replace") for x in aux[28:28 + l_nm].split(b"\0") if x]
        kind = "csi"
        n_ref, = struct.unpack_from("<i", raw, p)
        p += 4
        refs, _ = _read_bins(raw, p, n_ref, linear=False)
        return {"refs": refs, "min_shift": min_shift, "depth": depth,
                "names": names or None, "kind": kind}
    else:
        raise ValueError("not a BAI, CSI or TBI index")
    n_ref, = struct.unpack_from("<i", raw, p)
    p += 4
    refs, _ = _read_bins(raw, p, n_ref, linear=True)
    return {"refs": refs, "min_shift": min_shift, "depth": depth, "names": names,
            "kind": kind}


def _read_bins(raw: bytes, p: int, n_ref: int, *, linear: bool):
    refs = []
    for _r in range(n_ref):
        n_bin, = struct.unpack_from("<i", raw, p)
        p += 4
        bins: dict[int, list[tuple[int, int]]] = {}
        for _b in range(n_bin):
            if linear:
                bin_id, n_chunk = struct.unpack_from("<Ii", raw, p)
                p += 8
            else:
                bin_id, _loff, n_chunk = struct.unpack_from("<IQi", raw, p)
                p += 16
            ch = struct.unpack_from(f"<{2 * n_chunk}Q", raw, p)
            p += 16 * n_chunk
            bins[bin_id] = list(zip(ch[0::2], ch[1::2]))
        lin: list[int] = []
        if linear:
            n_intv, = struct.unpack_from("<i", raw, p)
            p += 4
            lin = list(struct.unpack_from(f"<{n_intv}Q", raw, p))
            p += 8 * n_intv
        refs.append((bins, lin))
    return refs, p


def reg2bins(beg: int, end: int, min_shift: int = 14, depth: int = 5) -> list[int]:
    """Bins that may hold records overlapping [beg, end) (SAM spec, any depth)."""
    out = []
    end -= 1
    s = min_shift + depth * 3
    t = 0
    for lvl in range(depth + 1):
        b = t + (beg >> s)
        e = t + (end >> s)
        out.extend(range(b, e + 1))
        s -= 3
        t += 1 << (lvl * 3)
    return out


def index_ranges(ix: dict, tid: int, beg: int, end: int, size: int, *,
                 strict: bool = True) -> list[tuple[int, int]]:
    """File byte ranges of the chunks for [beg, end) on reference ``tid``: from the
    first compressed block of a chunk to the end of the block its last record is in.
    ``strict`` False keeps chunks the linear index would skip (a wider net)."""
    if tid < 0 or tid >= len(ix["refs"]):
        return []
    bins, lin = ix["refs"][tid]
    min_off = 0
    if lin and strict:
        k = min(len(lin) - 1, beg >> 14)
        min_off = lin[k] if k >= 0 else 0
    max_bin = ((1 << ((ix["depth"] + 1) * 3)) - 1) // 7
    out = []
    for b in reg2bins(beg, end, ix["min_shift"], ix["depth"]):
        if b >= max_bin:
            continue
        for cb, ce in bins.get(b, ()):
            if ce <= min_off:
                continue
            out.append((cb >> 16, min(size, (ce >> 16) + BGZF_MAX)))
    out.sort()
    merged: list[list[int]] = []
    for s, e in out:
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]


def _bgzf_stream(m: Mirror, start: int = 0):
    """Decompressed BGZF blocks of a mirror from ``start`` (fetching as it goes)."""
    off = start
    while off < m.size:
        head = m.read(off, 18)
        if len(head) < 18 or head[:4] != b"\x1f\x8b\x08\x04":
            raise ValueError("not a BGZF file")
        xlen, = struct.unpack_from("<H", head, 10)
        bsize = None
        extra = m.read(off + 12, xlen)
        q = 0
        while q + 4 <= len(extra):
            si1, si2, slen = extra[q], extra[q + 1], struct.unpack_from("<H", extra, q + 2)[0]
            if si1 == 66 and si2 == 67 and slen == 2:
                bsize = struct.unpack_from("<H", extra, q + 4)[0] + 1
            q += 4 + slen
        if bsize is None:
            raise ValueError("not a BGZF file")
        block = m.read(off, bsize)
        yield zlib.decompress(block[12 + xlen:-8], -15)
        off += bsize


def bam_reference_names(m: Mirror) -> list[str]:
    """The sequence names of a BAM mirror's header (fetching all of the header)."""
    buf = bytearray()
    it = _bgzf_stream(m)

    def need(n: int) -> None:
        while len(buf) < n:
            buf.extend(next(it))

    need(8)
    if bytes(buf[:4]) != b"BAM\1":
        raise ValueError("not a BAM file")
    l_text, = struct.unpack_from("<i", buf, 4)
    p = 8 + l_text
    need(p + 4)
    n_ref, = struct.unpack_from("<i", buf, p)
    p += 4
    names = []
    for _ in range(n_ref):
        need(p + 4)
        l_name, = struct.unpack_from("<i", buf, p)
        need(p + 4 + l_name + 4)
        names.append(bytes(buf[p + 4:p + 4 + l_name - 1]).decode(errors="replace"))
        p += 4 + l_name + 4
    # the reads start in the next block: the header bytes are all local now
    return names


# --------------------------------------------------------------------------- hooks


def coverage_needs_all(path, progress=None, cancel=None) -> None:
    """Before a BAM's coverage is built: a web BAM is fetched whole first (refused
    above ``WHOLE_LIMIT``). Nothing for a local BAM."""
    m = mirror_for(path) if is_web_path(path) else None
    if m is None or m.complete:
        return
    if m.size > WHOLE_LIMIT:
        raise WebError(
            f"{url_name(m.url)} is {_mb(m.size)} on the server, and its coverage needs "
            "all of it. Download the BAM and open the local copy, or add a coverage "
            "bigWig of it (track hubs often have one).")

    def tick(done: int, total: int) -> None:
        if progress is not None:
            progress(f"Downloading {_mb(done)} of {_mb(total)}", 0.5 * done / max(1, total))

    m.ensure_all(progress=tick, cancel=cancel)


def session_add_urls(data: dict) -> None:
    """Session tracks (and the genome) from the web also keep their address, so the
    session opens on another computer."""
    for t in data.get("tracks", []) or []:
        p = t.get("path") or ""
        if p and is_web_path(p):
            u = url_of(p)
            if u:
                t["url"] = u
    ref = data.get("reference") or ""
    if ref and is_web_path(ref):
        u = url_of(ref)
        if u:
            data["reference_url"] = u


def session_use_urls(data: dict) -> None:
    """A session track whose cached copy is not on this computer: open it from its
    address again."""
    for t in data.get("tracks", []) or []:
        u = t.get("url")
        p = t.get("path") or ""
        if u and (not p or not Path(p).is_file()):
            t["path"] = u
