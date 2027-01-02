# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""``unfinished.json`` in the folder of a sweep that ``simcase run`` solves: which simcase solves it, and that it is at work.

The file is there from the start of the sweep until no point is left, so a folder that was ended, in whatever way, says by
which version its points were solved. The process that works there and its workers hold locks on the file, which end with
them: a worker whose sweep was killed can still write for a moment, and until it has ended nobody goes on in the folder. A
sweep that ends with every point solved or refused for good leaves no such file.
"""
from __future__ import annotations

import errno
import json
import os
from pathlib import Path

import simcase.open_files as open_files     # as in multiphysics_sweep: a worker of a sweep starts there

NAME = "unfinished.json"
#: Windows locks bytes, here far behind the text, as a locked byte cannot be read: the first is the sweep's, each of the others a
#: worker's. Elsewhere all of them share one lock of the file, which the sweep first takes for itself alone.
_BYTE, _BYTES = 1 << 20, 256
#: what a lock that another process holds raises; anything else is a file system without locks
_HELD = (errno.EACCES, errno.EAGAIN, errno.EWOULDBLOCK, errno.EDEADLK)


class Running(ValueError):
    """Another process solves the sweep of the folder."""


def _lock_bytes(handle, first: int, count: int, free: bool = False) -> None:
    import msvcrt
    handle.seek(_BYTE + first)
    msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK if free else msvcrt.LK_NBLCK, count)


def _lock_sweep(handle) -> None:
    """Hold the file for the sweep where nobody holds it; OSError otherwise."""
    if os.name == "nt":
        _lock_bytes(handle, 0, 1)
        _lock_bytes(handle, 1, _BYTES - 1)             # no worker of an earlier sweep is left
        _lock_bytes(handle, 1, _BYTES - 1, free=True)
    else:
        import fcntl
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)


def join(outdir):
    """Hold the file of ``outdir``, if it has one, for a worker of its sweep: what is to be kept as long as it works."""
    try:
        handle = open(Path(outdir) / NAME, "r+b")
    except OSError:
        return None
    if os.name == "nt":
        for k in range(1, _BYTES):
            try:
                _lock_bytes(handle, k, 1)
                break
            except OSError:
                pass
    else:
        import fcntl
        try:
            fcntl.flock(handle, fcntl.LOCK_SH | fcntl.LOCK_NB)
        except OSError:
            pass
    return handle


class Claim:
    """The sweep's hold on a folder's ``unfinished.json``, from ``begin`` or ``take`` to ``end``."""

    def __init__(self):
        self.path = self._handle = None

    def begin(self, outdir) -> None:
        """Write the file into a new sweep's folder and hold it."""
        from . import __version__
        self.path = Path(outdir) / NAME
        self.path.write_text(json.dumps({"simcase": __version__}) + "\n", encoding="utf-8")
        self._hold()

    def take(self, outdir) -> str | None:
        """Hold the file of an ended sweep: the version that it names, None when there is no such file or it names none.
        ``Running`` when another process holds it."""
        self.path = Path(outdir) / NAME
        if not self.path.is_file():
            return None
        self._hold()
        try:
            found = json.loads(self.path.read_text(encoding="utf-8"))
        except ValueError:                             # ended while it was written
            return None
        return found.get("simcase") if isinstance(found, dict) else None

    def _hold(self) -> None:
        handle = open(self.path, "r+b")
        try:
            _lock_sweep(handle)
        except OSError as exc:
            if exc.errno in _HELD:
                handle.close()
                raise Running(f"{self.path.parent} is being solved by another process, or its last one has not ended yet; wait for "
                              "it, or end it first") from None
        self._handle = handle

    def end(self, left: bool) -> None:
        """Let go; without a point ``left`` the file goes too."""
        handle, self._handle = self._handle, None
        if handle is None:
            return
        if os.name == "nt":                            # Windows may take its time to do so after the file is closed
            try:
                _lock_bytes(handle, 0, 1, free=True)
            except OSError:
                pass
        handle.close()
        if not left:
            open_files.patiently(self.path.unlink)
