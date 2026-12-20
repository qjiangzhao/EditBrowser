"""Files on a server, read over ssh: ``sftp://[user@]host[:port]/path``.

``host`` may be a ``Host`` name from ``~/.ssh/config`` ("claix"): the address is
handed to the computer's own ``ssh`` program, so everything set up for ssh works
as in a terminal: config aliases, keys, the ssh agent, ProxyJump, Kerberos and a
connection already open (ControlMaster). ``sftp://host/~/data/x.bam`` is a path in
the home folder on the server.

This module is a second way of fetching bytes for ``web_files``: ``probe``,
``get_range``, ``read_whole`` and ``open_stream`` answer as the https functions
there do, so a file on a server gets the same sparse local mirror as a web file
(only the pieces a view needs are fetched, BAM / bigWig / VCF / tabix files read
through their index, other files downloaded whole) and is read only.

How it talks to the server: one ``ssh … -s host sftp`` program per server is kept
running while the app runs, and this module speaks the SFTP protocol (version 3)
to it over its input and output. Many reads are sent at once on that one
connection, so one sign-in serves every track.

Sign-in: keys and the agent need nothing. A password or a one-time code (MFA) is
asked by ssh through ``sftp_askpass``, which hands the question to the app; the
app asks the person in its own window (``set_prompt_handler``). Answers go
straight to ssh; a password is kept only when the person ticks Remember
password (``saved_passwords``: the system's protected store), a code never. On
macOS and Linux the connection is also offered for reuse (ControlMaster) unless the person's ssh config already sets
``ControlPath``, so a dropped connection comes back without a new code. It ends
when the app quits (``quit_all``): macOS counted it as part of the app and kept a
blank Dock icon. Windows' ssh has no ControlMaster: there the one connection
lives as long as the app.
"""

from __future__ import annotations

import json
import os
import queue
import re
import secrets
import shlex
import shutil
import socket
import struct
import subprocess
import sys
import tempfile
import threading
import time
import urllib.parse
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

SCHEME = "sftp"
CONNECT_TIMEOUT = 20.0          # seconds for ssh to connect (time spent typing excluded)
REQUEST_TIMEOUT = 60.0          # seconds a request may wait for its answer
CHUNK_DEFAULT = 32768           # read size every SFTP server takes
CHUNK_MAX = 1 << 18             # never ask for more than 256 KB in one read
WINDOW = 64                     # reads in flight for one range
PERSIST = "10m"                 # ControlPersist of the app's own shared connection

# SFTP v3 packet types
_INIT, _VERSION, _OPEN, _CLOSE, _READ = 1, 2, 3, 4, 5
_OPENDIR, _READDIR, _REALPATH, _STAT = 11, 12, 16, 17
_STATUS, _HANDLE, _DATA, _NAME, _ATTRS = 101, 102, 103, 104, 105
_EXTENDED, _EXTENDED_REPLY = 200, 201
_FX_OK, _FX_EOF, _FX_NO_SUCH_FILE, _FX_PERMISSION_DENIED = 0, 1, 2, 3
_ATTR_SIZE, _ATTR_UIDGID, _ATTR_PERM, _ATTR_TIME, _ATTR_EXT = 1, 2, 4, 8, 0x80000000
_S_IFMT, _S_IFDIR, _S_IFLNK = 0o170000, 0o040000, 0o120000

_ADDR_RE = re.compile(r"^sftp:[/\\]+", re.I)


def _wf():
    from editbrowser.backends import web_files

    return web_files


def _error(text: str, kind: str = "", detail: str = ""):
    return _wf().WebError(text, kind=kind, detail=detail)


# --------------------------------------------------------------------------- addresses


def is_sftp(text) -> bool:
    """True for an ``sftp://`` address (also one a ``Path`` folded to ``sftp:/``)."""
    return bool(_ADDR_RE.match(str(text).strip()))


@dataclass(frozen=True)
class Target:
    user: str
    host: str
    port: int | None
    path: str                    # as written; "/~/x" is in the home folder

    @property
    def key(self) -> tuple:
        return (self.user, self.host.lower(), self.port)

    @property
    def label(self) -> str:
        """``user@host`` as typed (the name shown in sign-in windows)."""
        return (f"{self.user}@" if self.user else "") + self.host


def split(url: str) -> Target:
    """The parts of an ``sftp://`` address. A host may not start with "-" (it would
    be read as an ssh option)."""
    u = urllib.parse.urlsplit(_wf().as_url(url))
    if u.scheme.lower() != SCHEME:
        raise ValueError(f"Not an sftp address: {url}")
    host = u.hostname or ""
    if not host or host.startswith("-") or any(c.isspace() for c in host):
        raise _error(f"The address names no server: {url}", kind="missing")
    try:
        port = u.port
    except ValueError:
        raise _error(f"The port in {url} is not a number.", kind="missing") from None
    user = urllib.parse.unquote(u.username or "")
    if user.startswith("-"):
        raise _error(f"The user name in {url} is not valid.", kind="missing")
    path = urllib.parse.unquote(u.path or "/")
    return Target(user, host, port, path or "/")


def make_url(user: str, host: str, port: int | None, path: str) -> str:
    """The address of ``path`` on a server (spaces and the like %-encoded)."""
    who = (urllib.parse.quote(user, safe="") + "@") if user else ""
    where = host + (f":{port}" if port else "")
    if not path.startswith("/"):
        path = "/" + path
    return f"sftp://{who}{where}{urllib.parse.quote(path, safe='/~')}"


# --------------------------------------------------------------------------- ssh program


def ssh_program() -> str | None:
    """The ssh program: ``EDITBROWSER_SSH``, else ``ssh`` on the PATH, else
    Windows' own (``System32\\OpenSSH\\ssh.exe``)."""
    env = os.environ.get("EDITBROWSER_SSH")
    if env:
        return env
    found = shutil.which("ssh")
    if found:
        return found
    if sys.platform == "win32":
        root = os.environ.get("SystemRoot", r"C:\Windows")
        for sub in ("System32", "Sysnative"):
            p = Path(root) / sub / "OpenSSH" / "ssh.exe"
            if p.is_file():
                return str(p)
    return None


def ssh_hosts() -> list[str]:
    """The ``Host`` names in the person's ``~/.ssh/config`` (and files it
    includes), without patterns: the servers they already set up."""
    seen: list[str] = []
    base = Path.home() / ".ssh"

    def read(path: Path, depth: int) -> None:
        if depth > 4:
            return
        try:
            lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
        except OSError:
            return
        for line in lines:
            words = line.strip().split(None, 1)
            if len(words) < 2 or words[0].startswith("#"):
                continue
            key, rest = words[0].lower(), words[1]
            key = key.rstrip("=")
            if key == "include":
                for pat in shlex.split(rest, posix=sys.platform != "win32"):
                    p = Path(os.path.expanduser(pat))
                    if not p.is_absolute():
                        p = base / p
                    for f in sorted(p.parent.glob(p.name)):
                        read(f, depth + 1)
            elif key == "host":
                for name in rest.split():
                    if not any(ch in name for ch in "*?!") and name not in seen:
                        seen.append(name)

    read(base / "config", 0)
    return seen


_dest_cache: dict = {}


def destination(user: str, host: str, port: int | None = None) -> dict | None:
    """What ssh connects to for a server name, from the person's ssh config
    (``ssh -G``): {"user", "hostname", "port", "jump", "alias"}; ``alias`` True when
    the name is a short name set up in ~/.ssh/config. None when unknown."""
    key = (user, host, port)
    if key in _dest_cache:
        return _dest_cache[key]
    ssh = ssh_program()
    got = None
    if ssh and host and not host.startswith("-"):
        t = Target(user, host, port, "/")
        try:
            out = subprocess.run([ssh, "-G", *_base_args(t), "--", host],
                                 capture_output=True, text=True, timeout=5,
                                 stdin=subprocess.DEVNULL, **_no_window())
            conf = {}
            for line in out.stdout.splitlines():
                k, _, v = line.partition(" ")
                conf.setdefault(k.lower(), v.strip())
            if out.returncode == 0 and conf.get("hostname"):
                jump = conf.get("proxyjump", "")
                got = {"user": conf.get("user", ""), "hostname": conf["hostname"],
                       "port": int(conf.get("port", "22") or 22),
                       "jump": "" if jump.lower() == "none" else jump,
                       "alias": conf["hostname"].lower() != host.lower()
                       or host in ssh_hosts()}
        except (OSError, subprocess.SubprocessError, ValueError):
            got = None
    _dest_cache[key] = got
    return got


def describe(user: str, host: str, port: int | None = None) -> str:
    """Plain words for where a server name leads: "ubuntu@134.130.1.2"
    (", port 2222", ", through gate")."""
    d = destination(user, host, port)
    if d is None:
        return ""
    text = (f"{d['user']}@" if d["user"] else "") + d["hostname"]
    if d["port"] != 22:
        text += f", port {d['port']}"
    if d["jump"]:
        text += f", through {d['jump']}"
    return text


def _control_dir() -> Path | None:
    """Where the app keeps its shared-connection sockets: short (a socket path may
    be at most ~100 characters), private to this user."""
    if sys.platform == "win32":
        return None
    root = Path("/tmp") if Path("/tmp").is_dir() else Path(tempfile.gettempdir())
    d = root / f"eb-ssh-{os.getuid()}"
    try:
        d.mkdir(mode=0o700, exist_ok=True)
        if d.stat().st_uid != os.getuid():
            return None
        os.chmod(d, 0o700)
    except OSError:
        return None
    return d


def _base_args(t: Target) -> list[str]:
    args = []
    if t.user:
        args += ["-l", t.user]
    if t.port:
        args += ["-p", str(t.port)]
    return args


def _own_control(ssh: str, t: Target) -> bool:
    """True when the person's ssh config already shares connections for this host
    (``ControlPath`` set): then theirs is used, never replaced."""
    try:
        out = subprocess.run([ssh, "-G", *_base_args(t), "--", t.host],
                             capture_output=True, text=True, timeout=10,
                             stdin=subprocess.DEVNULL, **_no_window())
    except (OSError, subprocess.SubprocessError):
        return False
    conf = {}
    for line in out.stdout.splitlines():
        k, _, v = line.partition(" ")
        conf[k.lower()] = v.strip()
    return conf.get("controlpath", "none").lower() not in ("", "none")


def _no_window() -> dict:
    if sys.platform == "win32":
        return {"creationflags": getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)}
    return {"start_new_session": True}       # no terminal: ssh asks through askpass


def ssh_command(t: Target) -> list[str]:
    """The command that opens the SFTP channel to ``t``'s server.
    ``EDITBROWSER_SFTP_COMMAND`` (a command line) replaces it, for tests."""
    test = os.environ.get("EDITBROWSER_SFTP_COMMAND")
    if test:
        return shlex.split(test, posix=sys.platform != "win32")
    ssh = ssh_program()
    if not ssh:
        raise _error("This computer has no ssh program, which is needed to open files "
                     "on a server. Install OpenSSH (on Windows: Settings › Apps › "
                     "Optional features › OpenSSH Client).", kind="unreachable")
    cmd = [ssh, "-x", "-T",
           "-o", "ServerAliveInterval=30", "-o", "ServerAliveCountMax=4",
           "-o", f"ConnectTimeout={int(CONNECT_TIMEOUT)}",
           "-o", "LogLevel=ERROR"]
    d = _control_dir()
    if d is not None and not _own_control(ssh, t):
        cmd += ["-o", "ControlMaster=auto", "-o", f"ControlPath={d}/%C",
                "-o", f"ControlPersist={PERSIST}"]
        with _CONNS_LOCK:
            _SHARED[t.key] = (ssh, d, t)
    return cmd + _base_args(t) + ["-s", "--", t.host, "sftp"]


# shared ssh connections this app started: ended when the app quits, since macOS
# counts them as part of the app and kept its Dock icon for 10 minutes (qian
# 2026-12-17)
_SHARED: dict[tuple, tuple] = {}


def end_shared() -> None:
    """Stop the shared ssh connections this app started (``ssh -O exit``)."""
    with _CONNS_LOCK:
        shared = list(_SHARED.values())
        _SHARED.clear()
    procs = []
    for ssh, d, t in shared:
        try:
            procs.append(subprocess.Popen(
                [ssh, "-o", f"ControlPath={d}/%C", "-O", "exit", *_base_args(t),
                 "--", t.host],
                stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL, **_no_window()))
        except OSError:
            pass
    for p in procs:
        try:
            p.wait(timeout=3)
        except subprocess.TimeoutExpired:
            p.kill()


# --------------------------------------------------------------------------- sign-in questions


@dataclass(eq=False)
class Question:
    """A question ssh asks (password, code, new host key), waiting for an answer."""
    host: str
    prompt: str
    confirm: bool                # a yes/no question (a new server's key)
    answer: str | None = None
    done: threading.Event = None  # type: ignore[assignment]

    def __post_init__(self) -> None:
        self.done = threading.Event()

    @property
    def secret(self) -> bool:
        """Typed answers hidden (passwords; codes are shown)."""
        p = self.prompt.lower()
        return "password" in p and not any(w in p for w in ("one-time", "otp", "oath"))


_inbox: "queue.Queue[Question]" = queue.Queue()
_pending: set = set()           # questions not answered yet (in the inbox or on screen)
_ask_fn: list = [None]          # (question) -> answer or None, on the window thread
_notify_fn: list = [None]       # () -> None: arrange service_questions on the window thread


def set_prompt_handler(ask: Callable[[Question], str | None] | None,
                       notify: Callable[[], None] | None = None) -> None:
    """``ask(question)`` shows a sign-in window and returns the answer (None when
    cancelled); it is called on the window thread. ``notify()`` may be called from
    any thread and must make the window thread call ``service_questions`` soon."""
    _ask_fn[0] = ask
    _notify_fn[0] = notify


def _on_main_thread() -> bool:
    return threading.current_thread() is threading.main_thread()


def service_questions() -> None:
    """Answer the waiting questions (window thread only)."""
    while True:
        try:
            q = _inbox.get_nowait()
        except queue.Empty:
            return
        fn = _ask_fn[0]
        try:
            q.answer = fn(q) if fn is not None else None
        except Exception:  # noqa: BLE001 - a failed window is a cancel
            q.answer = None
        q.done.set()


def _put_question(q: Question) -> None:
    if _ask_fn[0] is None:
        q.answer = None
        q.done.set()
        return
    _pending.add(q)
    _inbox.put(q)
    fn = _notify_fn[0]
    if fn is not None:
        try:
            fn()
        except Exception:  # noqa: BLE001
            pass


class _AskServer:
    """Local socket the askpass helper (``sftp_askpass``) brings questions to."""

    def __init__(self) -> None:
        self.sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        self.sock.bind(("127.0.0.1", 0))
        self.sock.listen(8)
        self.port = self.sock.getsockname()[1]
        self.tokens: dict[str, str] = {}       # token -> host label
        threading.Thread(target=self._loop, name="sftp-askpass", daemon=True).start()

    def token_for(self, host: str) -> str:
        tok = secrets.token_hex(16)
        self.tokens[tok] = host
        return tok

    def _loop(self) -> None:
        while True:
            try:
                conn, _ = self.sock.accept()
            except OSError:
                return
            threading.Thread(target=self._one, args=(conn,), daemon=True).start()

    def _one(self, conn: socket.socket) -> None:
        with conn:
            try:
                conn.settimeout(10)
                buf = b""
                while not buf.endswith(b"\n") and len(buf) < 65536:
                    got = conn.recv(65536)
                    if not got:
                        break
                    buf += got
                msg = json.loads(buf.decode("utf-8") or "{}")
                host = self.tokens.get(str(msg.get("token", "")))
                if host is None:
                    return
                prompt = str(msg.get("prompt", "")).strip()
                confirm = (msg.get("confirm") == "confirm"
                           or bool(re.search(r"\(yes/no", prompt)))
                q = Question(host, prompt, confirm)
                _put_question(q)
                q.done.wait(15 * 60)
                _pending.discard(q)
                reply = {"ok": q.answer is not None, "answer": q.answer or ""}
                conn.settimeout(10)
                conn.sendall(json.dumps(reply).encode("utf-8") + b"\n")
            except (OSError, ValueError):
                pass


_ask_server: list = [None]
_ask_lock = threading.Lock()


def _askpass_env(host: str) -> dict:
    """Environment for ssh: questions go to the app's sign-in window."""
    with _ask_lock:
        if _ask_server[0] is None:
            _ask_server[0] = _AskServer()
        srv = _ask_server[0]
    from editbrowser.backends import sftp_askpass as ap

    env = dict(os.environ)
    env[ap.ADDR_ENV] = f"127.0.0.1:{srv.port}"
    env[ap.TOKEN_ENV] = srv.token_for(host)
    env["SSH_ASKPASS"] = _askpass_program()
    env["SSH_ASKPASS_REQUIRE"] = "force"
    env.setdefault("DISPLAY", ":0")           # ssh before 8.4 asks only with DISPLAY
    return env


def _askpass_program() -> str:
    """A program ssh can run with the question as its only argument."""
    if getattr(sys, "frozen", False):
        return sys.executable                 # the packed app answers (editbrowser_main)
    from editbrowser.backends import sftp_askpass as ap

    script = Path(ap.__file__).resolve()
    if sys.platform == "win32":
        d = Path(tempfile.gettempdir()) / "editbrowser-ssh"
        d.mkdir(exist_ok=True)
        p = d / "askpass.cmd"
        text = f'@"{sys.executable}" "{script}" %*\r\n'
    else:
        d = _control_dir() or Path(tempfile.mkdtemp(prefix="eb-ssh-"))
        p = d / "askpass"
        q = lambda s: "'" + str(s).replace("'", "'\\''") + "'"  # noqa: E731
        text = f"#!/bin/sh\nexec {q(sys.executable)} {q(script)} \"$@\"\n"
    try:
        if not p.is_file() or p.read_text() != text:
            p.write_text(text)
        if sys.platform != "win32":
            os.chmod(p, 0o700)
    except OSError:
        pass
    return str(p)


# --------------------------------------------------------------------------- SFTP connection


def _u32(n: int) -> bytes:
    return struct.pack(">I", n)


def _string(b: bytes | str) -> bytes:
    if isinstance(b, str):
        b = b.encode("utf-8")
    return _u32(len(b)) + b


class _Reader:
    def __init__(self, data: bytes) -> None:
        self.d = data
        self.p = 0

    def u32(self) -> int:
        v = struct.unpack_from(">I", self.d, self.p)[0]
        self.p += 4
        return v

    def u64(self) -> int:
        v = struct.unpack_from(">Q", self.d, self.p)[0]
        self.p += 8
        return v

    def string(self) -> bytes:
        n = self.u32()
        v = self.d[self.p:self.p + n]
        self.p += n
        return v

    def attrs(self) -> dict:
        flags = self.u32()
        a: dict = {}
        if flags & _ATTR_SIZE:
            a["size"] = self.u64()
        if flags & _ATTR_UIDGID:
            self.u32()
            self.u32()
        if flags & _ATTR_PERM:
            a["perm"] = self.u32()
        if flags & _ATTR_TIME:
            self.u32()
            a["mtime"] = self.u32()
        if flags & _ATTR_EXT:
            for _ in range(self.u32()):
                self.string()
                self.string()
        return a


class SftpStatus(OSError):
    def __init__(self, code: int, text: str) -> None:
        super().__init__(text or f"SFTP status {code}")
        self.code = code


class _Slot:
    __slots__ = ("event", "kind", "body")

    def __init__(self) -> None:
        self.event = threading.Event()
        self.kind = 0
        self.body = b""


class Connection:
    """One running ``ssh -s host sftp`` and the SFTP talk over it (thread safe:
    many requests may be in flight from many threads)."""

    def __init__(self, t: Target) -> None:
        self.target = t
        self.proc: subprocess.Popen | None = None
        self._send_lock = threading.Lock()
        self._slots: dict[int, _Slot] = {}
        self._slots_lock = threading.Lock()
        self._next = 1
        self._version = _Slot()
        self.dead = ""
        self.chunk = CHUNK_DEFAULT
        self.extensions: dict[str, bytes] = {}
        self._handles: dict[str, bytes] = {}
        self._handle_lock = threading.Lock()
        self._home: str | None = None
        self._err = None

    # ---- start

    def start(self) -> None:
        if _quitting.is_set():
            raise _error("EditBrowser is closing.", kind="unreachable")
        with _CONNS_LOCK:
            _STARTING.add(self)
        try:
            self._start()
        finally:
            with _CONNS_LOCK:
                _STARTING.discard(self)

    def _start(self) -> None:
        t = self.target
        cmd = ssh_command(t)
        test = bool(os.environ.get("EDITBROWSER_SFTP_COMMAND"))
        env = os.environ.copy() if test else _askpass_env(t.label)
        self._err = tempfile.TemporaryFile()
        try:
            self.proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                         stderr=self._err, env=env, bufsize=0,
                                         **_no_window())
        except OSError as exc:
            raise _error(f"Could not start ssh: {exc}", kind="unreachable",
                         detail=" ".join(cmd)) from exc
        threading.Thread(target=self._read_loop, name=f"sftp-{t.host}",
                         daemon=True).start()
        self._write(bytes([_INIT]) + _u32(3))
        start = time.monotonic()
        while not self._version.event.wait(0.1):
            if _on_main_thread():
                service_questions()           # the window thread asks itself
            if _quitting.is_set():
                self.close(quick=True)
                raise _error("EditBrowser is closing.", kind="unreachable")
            if self.dead:
                raise self._start_error()
            if self._asking():
                start = time.monotonic()      # a person is typing: no time limit
            elif time.monotonic() - start > CONNECT_TIMEOUT + 5:  # ssh tries each address
                self.close()
                raise _error(f"The server {t.host} did not answer in time. Check your "
                             "connection (or VPN), or try again later.", kind="slow")
        if self.dead:
            raise self._start_error()
        r = _Reader(self._version.body)
        r.u32()                              # version
        while r.p < len(r.d):
            name = r.string().decode("utf-8", "replace")
            self.extensions[name] = r.string()
        if "limits@openssh.com" in self.extensions:
            try:
                kind, body = self.request(_EXTENDED, _string("limits@openssh.com"))
                if kind == _EXTENDED_REPLY:
                    rr = _Reader(body)
                    rr.u64()
                    max_read = rr.u64()
                    if max_read:
                        self.chunk = max(CHUNK_DEFAULT, min(CHUNK_MAX, max_read))
            except OSError:
                pass

    def _asking(self) -> bool:
        return any(q.host == self.target.label for q in list(_pending))

    def _stderr_text(self) -> str:
        if self._err is None:
            return ""
        try:
            self._err.seek(0)
            return self._err.read().decode("utf-8", "replace").strip()
        except (OSError, ValueError):
            return ""

    def _start_error(self):
        if self.proc is not None:
            try:
                self.proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                pass
        return ssh_error(self.target, self._stderr_text())

    # ---- packets

    def _write(self, payload: bytes) -> None:
        if self.proc is None or self.proc.stdin is None:
            raise _error("Not connected.", kind="unreachable")
        with self._send_lock:
            try:
                self.proc.stdin.write(_u32(len(payload)) + payload)
                self.proc.stdin.flush()
            except (OSError, ValueError) as exc:
                self._die(f"connection closed ({exc})")
                raise _error(f"The connection to {self.target.host} was lost.",
                             kind="unreachable") from exc

    def _read_exact(self, n: int) -> bytes:
        out = bytearray()
        f = self.proc.stdout
        while len(out) < n:
            got = f.read(n - len(out))
            if not got:
                raise EOFError
            out += got
        return bytes(out)

    def _read_loop(self) -> None:
        try:
            while True:
                n = struct.unpack(">I", self._read_exact(4))[0]
                body = self._read_exact(n)
                kind = body[0]
                if kind == _VERSION:
                    self._version.body = body[1:]
                    self._version.event.set()
                    continue
                rid = struct.unpack_from(">I", body, 1)[0]
                with self._slots_lock:
                    slot = self._slots.pop(rid, None)
                if slot is not None:
                    slot.kind = kind
                    slot.body = body[5:]
                    slot.event.set()
        except (EOFError, OSError, ValueError, struct.error) as exc:
            self._die(str(exc) or "closed")

    def _die(self, why: str) -> None:
        if not self.dead:
            self.dead = why or "closed"
        self._version.event.set()
        with self._slots_lock:
            slots, self._slots = list(self._slots.values()), {}
        for s in slots:
            s.event.set()

    def send(self, kind: int, payload: bytes) -> _Slot:
        if self.dead:
            raise _error(f"The connection to {self.target.host} was lost.",
                         kind="unreachable")
        slot = _Slot()
        with self._slots_lock:
            rid = self._next
            self._next = (self._next + 1) & 0xFFFFFFFF or 1
            self._slots[rid] = slot
        self._write(bytes([kind]) + _u32(rid) + payload)
        return slot

    def wait(self, slot: _Slot) -> tuple[int, bytes]:
        if not slot.event.wait(REQUEST_TIMEOUT):
            self._die("timed out")
            self.close()
            raise _error(f"The server {self.target.host} stopped answering.", kind="slow")
        if not slot.kind:
            raise _error(f"The connection to {self.target.host} was lost.",
                         kind="unreachable", detail=self.dead)
        return slot.kind, slot.body

    def request(self, kind: int, payload: bytes) -> tuple[int, bytes]:
        return self.wait(self.send(kind, payload))

    @staticmethod
    def _status(body: bytes) -> SftpStatus:
        r = _Reader(body)
        code = r.u32()
        try:
            text = r.string().decode("utf-8", "replace")
        except struct.error:
            text = ""
        return SftpStatus(code, text)

    # ---- files

    def home(self) -> str:
        if self._home is None:
            self._home = self.realpath(".")
        return self._home

    def realpath(self, path: str) -> str:
        kind, body = self.request(_REALPATH, _string(path))
        if kind == _STATUS:
            raise self._status(body)
        r = _Reader(body)
        r.u32()
        return r.string().decode("utf-8", "replace")

    def full(self, path: str) -> str:
        """``/~/x`` and ``~/x`` in the home folder; others as they are."""
        if path in ("/~", "~", "/~/", "~/"):
            return self.home()
        if path.startswith(("/~/", "~/")):
            return self.home().rstrip("/") + "/" + path.split("/", 2)[-1]
        return path or "/"

    def stat(self, path: str) -> dict:
        kind, body = self.request(_STAT, _string(self.full(path)))
        if kind == _STATUS:
            raise self._status(body)
        return _Reader(body).attrs()

    def handle(self, path: str) -> bytes:
        full = self.full(path)
        with self._handle_lock:
            h = self._handles.get(full)
            if h is not None:
                return h
            kind, body = self.request(_OPEN, _string(full) + _u32(1) + _u32(0))
            if kind == _STATUS:
                raise self._status(body)
            h = _Reader(body).string()
            self._handles[full] = h
            return h

    def read(self, path: str, start: int, end: int) -> bytes:
        """Bytes [start, end) (fewer at the end of the file), many reads in flight."""
        h = self.handle(path)
        out = bytearray(end - start)
        got_to = end
        todo = [(a, min(end, a + self.chunk)) for a in range(start, end, self.chunk)]
        flying: list[tuple[int, int, _Slot]] = []
        while todo or flying:
            while todo and len(flying) < WINDOW:
                a, b = todo.pop(0)
                flying.append((a, b, self.send(_READ, _string(h) + struct.pack(">QI", a, b - a))))
            a, b, slot = flying.pop(0)
            kind, body = self.wait(slot)
            if kind == _STATUS:
                st = self._status(body)
                if st.code == _FX_EOF:
                    got_to = min(got_to, a)
                    continue
                raise st
            data = _Reader(body).string()
            out[a - start:a - start + len(data)] = data
            if 0 < len(data) < b - a:
                todo.insert(0, (a + len(data), b))      # a short read: ask the rest
            elif not data:
                got_to = min(got_to, a)
        return bytes(out[:max(0, got_to - start)])

    def listdir(self, path: str) -> list[dict]:
        full = self.full(path)
        kind, body = self.request(_OPENDIR, _string(full))
        if kind == _STATUS:
            raise self._status(body)
        h = _Reader(body).string()
        out = []
        try:
            while True:
                kind, body = self.request(_READDIR, _string(h))
                if kind == _STATUS:
                    st = self._status(body)
                    if st.code == _FX_EOF:
                        break
                    raise st
                r = _Reader(body)
                for _ in range(r.u32()):
                    name = r.string().decode("utf-8", "replace")
                    r.string()                               # long name
                    a = r.attrs()
                    if name in (".", ".."):
                        continue
                    out.append(dict(a, name=name))
        finally:
            try:
                self.send(_CLOSE, _string(h))
            except OSError:
                pass
        for e in out:
            mode = e.get("perm", 0) & _S_IFMT
            e["link"] = mode == _S_IFLNK
            e["dir"] = mode == _S_IFDIR
        links = [e for e in out if e["link"]]
        for e in links:                       # a link to a folder opens as a folder
            try:
                a = self.stat(full.rstrip("/") + "/" + e["name"])
                e["dir"] = (a.get("perm", 0) & _S_IFMT) == _S_IFDIR
                e["size"] = a.get("size", e.get("size"))
            except OSError:
                pass
        return out

    def close(self, quick: bool = False) -> None:
        p = self.proc
        self._die("closed")
        if p is None:
            return
        try:
            if p.stdin:
                p.stdin.close()
        except OSError:
            pass
        try:
            p.wait(timeout=0.2 if quick else 2)
        except subprocess.TimeoutExpired:
            p.kill()
            try:
                p.wait(timeout=2)
            except subprocess.TimeoutExpired:
                pass
        if self._err is not None:
            try:
                self._err.close()
            except OSError:
                pass


def ssh_error(t: Target, text: str):
    """Plain words for ssh's own error text."""
    low = text.lower()
    host = t.host
    last = text.strip().splitlines()[-1] if text.strip() else "ssh stopped"
    if "could not resolve hostname" in low or "name or service not known" in low \
            or "nodename nor servname" in low:
        return _error(f"The server {host} could not be found. Check the name, or add it "
                      "as a Host in ~/.ssh/config.", kind="no_server", detail=text)
    if "permission denied" in low or "too many authentication failures" in low:
        return _error(f"The server {host} refused the sign-in. Check the user name, the "
                      "password and the code, or that your ssh key is set up.",
                      kind="refused", detail=text)
    if "host key verification failed" in low:
        return _error(f"The key of the server {host} was not accepted. If the server is "
                      "new to this computer, accept its key when asked; if its key "
                      "changed, check with the server's admins.", kind="refused",
                      detail=text)
    if "subsystem request failed" in low or "subsystem" in low and "fail" in low:
        return _error(f"The server {host} does not offer sftp, so files cannot be read "
                      "from it. Ask its admins, or copy the files to another server.",
                      kind="refused", detail=text)
    if "timed out" in low:
        return _error(f"The server {host} did not answer in time. Check your connection "
                      "(or VPN), or try again later.", kind="slow", detail=text)
    if "connection refused" in low or "no route to host" in low \
            or "network is unreachable" in low:
        return _error(f"Could not connect to {host}. Check your connection (or VPN) and "
                      "the address.", kind="unreachable", detail=text)
    return _error(f"Could not connect to {host} over ssh: {last}", kind="unreachable",
                  detail=text)


_CONNS: dict[tuple, Connection] = {}
# connections still starting (connecting or signing in), and the app closing:
# quitting must end those too, or ssh and the window thread waiting on it kept
# the app running and Qt aborted on a running QThread (qian 2026-12-17)
_STARTING: set = set()
_quitting = threading.Event()
_CONNS_LOCK = threading.Lock()
_START_LOCKS: dict[tuple, threading.Lock] = {}


# servers that could not be reached lately: tracks do not try again for a while
# (each try held a shared read worker up to 25 s, so local BAMs waited too and new
# places stayed on "Loading reads…", qian 2026-12-20)
DOWN_FOR = 60.0
_DOWN: dict[tuple, tuple[float, str]] = {}
_BACKGROUND: set = set()                 # servers being connected in the background


def _down_error(t: Target):
    hit = _DOWN.get(t.key)
    if hit is None:
        return None
    until, text = hit
    if time.monotonic() >= until:
        _DOWN.pop(t.key, None)
        return None
    return _error(text, kind="unreachable")


def forget_down(url: str) -> None:
    """Try the server again at once (the person asked, e.g. listing its folders)."""
    _DOWN.pop(split(url).key, None)


def server_state(url: str) -> tuple[str, str]:
    """("connected" | "connecting" | "down" | "", reason) for ``url``'s server."""
    t = split(url)
    c = _CONNS.get(t.key)
    if c is not None and not c.dead:
        return "connected", ""
    err = _down_error(t)
    if err is not None:
        return "down", str(err)
    if t.key in _BACKGROUND:
        return "connecting", ""
    return "", ""


def connect_in_background(url: str, done=None) -> None:
    """Open ``url``'s server in a thread of its own (once at a time), so no shared
    worker waits on the network; ``done()`` is called when it ends either way."""
    t = split(url)
    with _CONNS_LOCK:
        if t.key in _BACKGROUND:
            return
        _BACKGROUND.add(t.key)

    def run() -> None:
        try:
            connection(t)
        except Exception:  # noqa: BLE001 - kept in _DOWN, shown by the tracks
            pass
        finally:
            with _CONNS_LOCK:
                _BACKGROUND.discard(t.key)
            if done is not None:
                try:
                    done()
                except Exception:  # noqa: BLE001
                    pass

    threading.Thread(target=run, name=f"sftp-connect-{t.host}", daemon=True).start()


def connection(t: Target) -> Connection:
    """The live connection to ``t``'s server, opened (and signed in) when needed.
    One sign-in at a time per server; others wait for it. A server that could not
    be reached in the last ``DOWN_FOR`` seconds fails at once."""
    with _CONNS_LOCK:
        c = _CONNS.get(t.key)
        if c is not None and not c.dead:
            return c
        lock = _START_LOCKS.setdefault(t.key, threading.Lock())
    err = _down_error(t)
    if err is not None:
        raise err
    while not lock.acquire(timeout=0.1):
        if _quitting.is_set():
            raise _error("EditBrowser is closing.", kind="unreachable")
        if _on_main_thread():
            service_questions()
    try:
        with _CONNS_LOCK:
            c = _CONNS.get(t.key)
            if c is not None and not c.dead:
                return c
        err = _down_error(t)              # the one before us just failed
        if err is not None:
            raise err
        c = Connection(t)
        try:
            c.start()
        except Exception as exc:
            if not _quitting.is_set():
                _DOWN[t.key] = (time.monotonic() + DOWN_FOR, str(exc))
            raise
        _DOWN.pop(t.key, None)
        with _CONNS_LOCK:
            _CONNS[t.key] = c
        return c
    finally:
        lock.release()


def is_connected(url: str) -> bool:
    """A live connection to ``url``'s server is open (no sign-in needed)."""
    c = _CONNS.get(split(url).key)
    return c is not None and not c.dead


def close_all() -> None:
    with _CONNS_LOCK:
        conns = list(_CONNS.values())
        _CONNS.clear()
    for c in conns:
        c.close()


def quit_all() -> None:
    """At quit: stop connections still connecting or waiting for a sign-in, close
    the open ones and end the shared ones too, so nothing the app started keeps
    running."""
    _quitting.set()
    for q in list(_pending):                  # sign-in questions: cancelled
        q.answer = None
        q.done.set()
    with _CONNS_LOCK:
        starting = list(_STARTING)
    for c in starting:
        c.close(quick=True)
    close_all()
    end_shared()


def _run(url: str, fn):
    """``fn(connection, path)`` once, and again on a fresh connection when the old
    one dropped (servers close idle connections)."""
    t = split(url)
    for attempt in (0, 1):
        c = connection(t)
        try:
            return fn(c, t.path)
        except SftpStatus as st:
            raise _status_error(t, st) from st
        except _wf().WebError:
            if c.dead and attempt == 0:
                continue
            raise
    raise AssertionError("unreachable")


def _status_error(t: Target, st: SftpStatus):
    name = t.path.rstrip("/").rsplit("/", 1)[-1] or t.path
    if st.code == _FX_NO_SUCH_FILE:
        return _error(f"{name} is not on the server {t.host} (check the path).",
                      kind="missing", detail=f"{t.path}: {st}")
    if st.code == _FX_PERMISSION_DENIED:
        return _error(f"The server {t.host} does not let you read {name}.",
                      kind="refused", detail=f"{t.path}: {st}")
    return _error(f"The server {t.host} could not read {name}: {st}", kind="server",
                  detail=f"{t.path}: {st}")


# --------------------------------------------------------------------------- web_files' four


def probe(url: str) -> dict:
    """As ``web_files.probe``: size and date of the file; pieces can always be read."""
    url = _wf().as_url(url)

    def go(c: Connection, path: str) -> dict:
        a = c.stat(path)
        if (a.get("perm", 0) & _S_IFMT) == _S_IFDIR:
            raise _error(f"{path} is a folder, not a file.", kind="missing")
        return a

    a = _run(url, go)
    mtime = a.get("mtime")
    return {"size": a.get("size"), "ranges": True, "url": url, "via": "",
            "etag": "", "modified": str(mtime) if mtime is not None else "", "type": ""}


def get_range(url: str, start: int, end: int, size: int | None = None) -> bytes:
    """Bytes [start, end) of the file."""
    data = _run(url, lambda c, p: c.read(p, start, end))
    if len(data) != end - start:
        name = _wf().url_name(url)
        if size is not None:
            raise _error(f"{name} was changed on the server while it was open. Close it "
                         "and open it again to read the new version.", kind="changed")
        raise _error(f"{name}: got {len(data)} bytes, wanted {end - start}")
    return data


def read_whole(url: str, limit: int) -> bytes:
    """The whole file (at most ``limit`` bytes, else an error)."""
    info = probe(url)
    size = info["size"] or 0
    if size > limit:
        raise _error(f"{_wf().url_name(url)} is too large to be a text listing.")
    return _run(url, lambda c, p: c.read(p, 0, size))


class _Stream:
    """A file on a server read from the start, piece by piece (``download``)."""

    PIECE = 8 << 20

    def __init__(self, url: str) -> None:
        self.url = url
        self.size = probe(url)["size"] or 0
        self.pos = 0

    def read(self, n: int) -> bytes:
        if self.pos >= self.size:
            return b""
        end = min(self.size, self.pos + max(n, self.PIECE))
        data = _run(self.url, lambda c, p: c.read(p, self.pos, end))
        self.pos += len(data)
        if not data:
            self.pos = self.size
        return data

    def close(self) -> None:
        pass


def open_stream(url: str) -> tuple[_Stream, int]:
    s = _Stream(_wf().as_url(url))
    return s, s.size


# --------------------------------------------------------------------------- browsing


def listdir(url: str) -> list[dict]:
    """The entries of a folder on the server: dicts with name, dir, size, mtime."""
    return _run(url, lambda c, p: c.listdir(p))


def home_url(url: str) -> str:
    """The address of the home folder on ``url``'s server."""
    t = split(url)
    home = _run(url, lambda c, p: c.home())
    return make_url(t.user, t.host, t.port, home)


# folders people keep data in on clusters, besides home (<u> is the user name)
PLACE_GUESSES = (("Work", "/work/<u>"), ("HPC work", "/hpcwork/<u>"),
                 ("Scratch", "/scratch/<u>"), ("Scratch", "/scratch/users/<u>"),
                 ("Data", "/data/<u>"), ("Projects", "/projects"),
                 ("Group", "/groups"))


def places(url: str) -> list[tuple[str, str]]:
    """(label, folder) of the usual places on ``url``'s server that exist: Home,
    then the work and scratch folders clusters keep (/work/<user>, /hpcwork/<user>,
    …). One request each on the open connection."""
    t = split(url)
    user = t.user or (destination(t.user, t.host, t.port) or {}).get("user", "")

    def go(c: Connection, _p: str) -> list[tuple[str, str]]:
        out = [("Home", c.home())]
        for label, pat in PLACE_GUESSES:
            if "<u>" in pat and not user:
                continue
            path = pat.replace("<u>", user)
            try:
                a = c.stat(path)
            except (OSError, _wf().WebError):
                continue
            if (a.get("perm", 0) & _S_IFMT) == _S_IFDIR and \
                    all(path != p for _l, p in out):
                out.append((label, path))
        return out

    return _run(url, go)


def real_url(url: str) -> str:
    """``url`` with ``~`` and ``..`` worked out by the server."""
    t = split(url)
    full = _run(url, lambda c, p: c.realpath(c.full(p)))
    return make_url(t.user, t.host, t.port, full)
