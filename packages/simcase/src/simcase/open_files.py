# Copyright 2027 Yongha Kim (FieldAlgo)
# SPDX-License-Identifier: Apache-2.0
"""Replace, rename, read and remove files that another program may have open.

Windows refuses to replace or remove a file, and to rename a folder, while a program has the file or one in the folder open:
a page that reads it, a spreadsheet, a virus scanner that looks at what was just written. Most let go within a moment, so
each call here is tried again for about 1.5 s and then raises the ``PermissionError``. Linux and macOS do not refuse; a folder
without write permission fails there as before, that much later.
"""
from __future__ import annotations

import os
import shutil
import time
from pathlib import Path

#: seconds to wait before each further try
WAITS = (0.02, 0.05, 0.1, 0.2, 0.4, 0.8)


def patiently(call, *arguments, waits=WAITS):
    """``call(*arguments)``, again after each of ``waits`` while it raises ``PermissionError``."""
    for wait in waits:
        try:
            return call(*arguments)
        except PermissionError:
            time.sleep(wait)
    return call(*arguments)


def replace(new, path, waits=WAITS) -> None:
    """``os.replace``: ``path`` has its old content or the whole new one."""
    patiently(os.replace, new, path, waits=waits)


def rename(old, new) -> None:
    patiently(os.rename, old, new)


def clear(folder: Path) -> bool:
    """Remove what can be removed of ``folder``; whether nothing of it is left."""
    for wait in (*WAITS, None):
        shutil.rmtree(folder, ignore_errors=True)
        if not folder.exists():
            return True
        if wait is not None:
            time.sleep(wait)
    return False


def remove_tree(folder: Path, aside: Path) -> bool:
    """Remove ``folder`` whole, or leave it as it is and answer False while a program has a file of it open.

    It is first renamed to ``aside``, beside it, which takes every file at once or none; what an earlier call left there is
    removed before. What cannot be removed after that stays under ``aside`` for the caller to remove later."""
    if not clear(aside):
        return False
    try:
        rename(folder, aside)
    except PermissionError:
        return False
    except FileNotFoundError:
        return True
    clear(aside)
    return True
