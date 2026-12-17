"""The sign-in helper ssh runs to ask for a password or a code (``SSH_ASKPASS``).

ssh starts this program with the question as its argument ("Password:",
"One-time password (OATH) for `ab123456':", "Are you sure you want to continue
connecting (yes/no/[fingerprint])?"). It passes the question to the running
EditBrowser over a local connection; EditBrowser shows its own sign-in window and
sends the answer back, which this program prints for ssh. Nothing is written to
disk. Exit status 1 (no answer) when the person cancels.

Standard library only: it runs as its own small program, often before the app's
packages could be imported.
"""

from __future__ import annotations

import json
import os
import socket
import sys

ADDR_ENV = "EDITBROWSER_ASKPASS_ADDR"
TOKEN_ENV = "EDITBROWSER_ASKPASS_TOKEN"
WAIT = 15 * 60                  # seconds a person may take to answer


def ask(prompt: str) -> str | None:
    addr = os.environ.get(ADDR_ENV, "")
    token = os.environ.get(TOKEN_ENV, "")
    host, _, port = addr.rpartition(":")
    if not host or not port.isdigit() or not token:
        return None
    with socket.create_connection((host, int(port)), timeout=WAIT) as s:
        s.settimeout(WAIT)
        msg = {"token": token, "prompt": prompt,
               "confirm": os.environ.get("SSH_ASKPASS_PROMPT", "")}
        s.sendall(json.dumps(msg).encode("utf-8") + b"\n")
        buf = b""
        while not buf.endswith(b"\n"):
            got = s.recv(65536)
            if not got:
                break
            buf += got
    try:
        reply = json.loads(buf.decode("utf-8") or "{}")
    except ValueError:
        return None
    if not reply.get("ok"):
        return None
    return str(reply.get("answer", ""))


def main(argv: list[str]) -> int:
    prompt = " ".join(argv[1:]) if len(argv) > 1 else "Password:"
    try:
        answer = ask(prompt)
    except OSError:
        answer = None
    if answer is None:
        return 1
    sys.stdout.write(answer + "\n")
    sys.stdout.flush()
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
