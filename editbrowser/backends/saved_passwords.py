"""Server passwords kept in the system's own protected store, only when the person
ticks "Remember password" (qian 2026-12-17): the macOS Keychain through the
system's own ``security`` program (no extra package, works in any Python), the
Windows Credential Manager or the Linux secret service through the ``keyring``
package when it is installed. Never in settings, session files or logs; the
password never goes on a command line. One-time codes (MFA) are never kept.
Without a working store the window says so instead of offering the box."""

from __future__ import annotations

import logging
import re
import shutil
import subprocess
import sys

log = logging.getLogger(__name__)

SERVICE = "EditBrowser-ssh"          # no space: safe in security -i

# a question for a one-time code, not a password (CLAIX: "One-time password
# (OATH) for `ab123456':")
_CODE_RE = re.compile(r"one[- ]?time|\botp\b|oath|totp|token|code|verification|"
                      r"second factor|2fa|authenticator|passcode", re.IGNORECASE)


def is_password_question(prompt: str) -> bool:
    """A question for the account's password (keepable), not for a code."""
    low = prompt.lower()
    return "password" in low and not _CODE_RE.search(prompt)


def store_name() -> str:
    if sys.platform == "darwin":
        return "Keychain"
    if sys.platform == "win32":
        return "Windows Credential Manager"
    return "system keyring"


_SAFE_ACCOUNT = re.compile(r"^[\w.@:+-]+$")


class _MacKeychain:
    """The login Keychain through /usr/bin/security. The password goes in on
    stdin (``security -i``, as hex), never as a program argument."""
    priority = 10

    def __init__(self, exe: str) -> None:
        self.exe = exe

    def _run(self, args, stdin=None):
        return subprocess.run([self.exe, *args], input=stdin, capture_output=True,
                              text=True, timeout=20)

    def get_password(self, service, account):
        if not _SAFE_ACCOUNT.match(account):
            return None
        # -w prints a password with non-ASCII letters as bare hex, which a plain
        # password could look like too; -g tells them apart ("password: 0x...")
        g = self._run(["find-generic-password", "-s", service, "-a", account, "-g"])
        if g.returncode != 0:
            return None
        m = re.search(r"^password: 0x([0-9A-Fa-f]+)", g.stderr, re.MULTILINE)
        if m:
            try:
                return bytes.fromhex(m.group(1)).decode("utf-8")
            except ValueError:
                return None
        r = self._run(["find-generic-password", "-s", service, "-a", account, "-w"])
        if r.returncode != 0:
            return None
        return r.stdout[:-1] if r.stdout.endswith("\n") else r.stdout

    def set_password(self, service, account, password):
        if not _SAFE_ACCOUNT.match(account):
            raise ValueError("account name not supported")
        hexpw = password.encode("utf-8").hex()
        self._run(["-i"], stdin=f"add-generic-password -U -s {service} -a {account} "
                                f"-l {service} -X {hexpw}\n")
        if self.get_password(service, account) != password:
            raise OSError("not saved in the Keychain")

    def delete_password(self, service, account):
        if _SAFE_ACCOUNT.match(account):
            self._run(["delete-generic-password", "-s", service, "-a", account])


def _ring():
    if sys.platform == "darwin":
        exe = shutil.which("security") or "/usr/bin/security"
        import os

        return _MacKeychain(exe) if os.access(exe, os.X_OK) else None
    try:
        import keyring
        from keyring.backends import fail
    except Exception:  # noqa: BLE001 - optional package
        return None
    try:
        k = keyring.get_keyring()
    except Exception:  # noqa: BLE001
        return None
    if isinstance(k, fail.Keyring) or getattr(k, "priority", 0) <= 0:
        return None
    return k


def available() -> bool:
    """A protected store this app can use."""
    return _ring() is not None


def why_not() -> str:
    """Why no password can be kept here (for the sign-in window)."""
    return ("Passwords cannot be saved on this computer: no password store was "
            "found (install the keyring package to use one).")


def get(account: str) -> str | None:
    k = _ring()
    if k is None:
        return None
    try:
        return k.get_password(SERVICE, account)
    except Exception as exc:  # noqa: BLE001 - a locked or refused store
        log.info("saved password not read: %s", type(exc).__name__)
        return None


def save(account: str, password: str) -> bool:
    k = _ring()
    if k is None or not password:
        return False
    try:
        k.set_password(SERVICE, account, password)
        return True
    except Exception as exc:  # noqa: BLE001
        log.info("password not saved: %s", type(exc).__name__)
        return False


def forget(account: str) -> None:
    k = _ring()
    if k is None:
        return
    try:
        k.delete_password(SERVICE, account)
    except Exception:  # noqa: BLE001 - nothing saved
        pass


def has(account: str) -> bool:
    return get(account) is not None
