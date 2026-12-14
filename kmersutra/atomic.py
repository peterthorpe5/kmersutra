"""Publish complete local files after a successful stream copy."""

from __future__ import annotations

import shutil
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import BinaryIO


def copy_complete_file(*, source: BinaryIO, destination: Path) -> None:
    """Copy a non-empty stream before atomically replacing the destination.

    Args:
        source: Open binary stream owned by the caller.
        destination: Target file on the same volume as its temporary copy.

    Returns:
        None. The destination is replaced only after the complete copy closes.

    Raises:
        OSError: If copying fails or the stream is empty.
    """
    destination.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=destination.parent, delete=False) as handle:
        temporary = Path(handle.name)
        try:
            shutil.copyfileobj(source, handle, length=1024 * 1024)
            if not handle.tell():
                raise OSError(f"Empty input for {destination.name}")
            handle.close()
            temporary.replace(destination)
        finally:
            handle.close()
            temporary.unlink(missing_ok=True)
