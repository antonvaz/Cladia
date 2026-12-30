"""Changing files so that nothing is ever half written or lost to a passing lock."""

import os
import time
from pathlib import Path


def when_free(action):
    """Runs a file action, retrying for ~2 s while Windows says the file is in use
    (another request still reading it, e.g. a list being opened while deleted)."""
    for attempt in range(40):
        try:
            return action()
        except PermissionError:
            if attempt == 39:
                raise
            time.sleep(0.05)


def replace_file(new, target):
    when_free(lambda: Path(new).replace(target))


def write_whole(path, data, private=False):
    """Text or bytes into a file, whole or not at all: written beside it, on the disk
    (a power cut can otherwise leave the new name with nothing in it), then swapped in.
    private: readable by this user only (Linux)."""
    path = Path(path)
    staging = path.with_name(path.name + ".saving")
    try:
        with open(staging, "wb") as f:
            f.write(data.encode("utf-8") if isinstance(data, str) else data)
            f.flush()
            os.fsync(f.fileno())
        if private and os.name != "nt":
            staging.chmod(0o600)
        replace_file(staging, path)
    finally:
        staging.unlink(missing_ok=True)
