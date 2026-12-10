"""The tag directory of an ABIF file, read leniently.

ABIF is Applied Biosystems' published chromatogram format: a 128-byte header whose
first directory entry points at the directory of the file, and one 28-byte entry per
tag (name, number, element type, element size, element count, data size, data offset).
Data of four bytes or less sit in the entry itself, in place of the offset.

Biopython's ABI parser reads files from one kind of instrument and gives up on the
whole file for what other instruments or editors leave behind: a missing ``PBAS2``,
quality values above 127, a run date that is no date. Only the tags Klados uses are read
here, each on its own, so a damaged tag costs that tag and nothing else; what was left
out is reported in the second result.

Values are ``bytes`` for characters and unsigned bytes, a tuple of numbers for 16- and
32-bit integers and floats, and ``bytes`` for Pascal and C strings too (without the
length byte or the terminating NUL); ``core/io/abif.py`` decodes them.
"""

from __future__ import annotations

import struct

from core.io.formats import SequenceFileError
from core.messages import Message

_HEADER_SIZE = 128
_ENTRY_SIZE = 28
_INLINE = 4

# element type -> struct code of one element (">" is added); None for raw bytes
_NUMBER_CODES = {3: "H", 4: "h", 5: "i", 7: "f", 8: "d"}
_BYTE_TYPES = (1, 2)
_PASCAL_STRING = 18
_C_STRING = 19

# The tags Klados interprets (core/io/abif.py); the numbers are the copies.
WANTED = frozenset(
    {f"{name}{copy}" for name in ("PBAS", "PLOC", "PCON") for copy in (1, 2)}
    | {f"DATA{number}" for number in (1, 2, 3, 4, 9, 10, 11, 12)}
    | {"FWO_1", "SMPL1"}
)


def read_directory(data: bytes) -> tuple[dict[str, object], list[str]]:
    """The wanted tags of an ABIF file, and messages on the tags that could not be read.

    Raises:
        SequenceFileError: if the data are no ABIF file or their directory is unreadable.
    """
    if not data:
        raise SequenceFileError("the file is empty.")
    if data[:4] != b"ABIF":
        raise SequenceFileError("not an ABIF chromatogram (it does not start with ABIF).")
    try:
        count, entry_size, offset = _directory_position(data)
    except struct.error as exc:
        raise SequenceFileError("the header of the ABIF file is cut off.") from exc
    if count <= 0 or entry_size < _ENTRY_SIZE or not 0 < offset < len(data):
        raise SequenceFileError("the directory of the ABIF file is missing or damaged.")

    tags: dict[str, object] = {}
    damaged: list[str] = []
    for index in range(count):
        start = offset + index * entry_size
        if start + _ENTRY_SIZE > len(data):
            damaged.append(Message("abif.directory_cut_off"))
            break
        name, number, kind, _, _, data_size, data_offset = struct.unpack_from(
            ">4sIhhiii", data, start
        )
        key = f"{name.decode('latin-1')}{number}"
        if key not in WANTED:
            continue
        if data_size <= _INLINE:
            data_offset = start + 20
        if data_size < 0 or data_offset < 0 or data_offset + data_size > len(data):
            damaged.append(Message("abif.tag_unreadable", tag=key))
            continue
        value = _value(kind, data[data_offset : data_offset + data_size])
        if value is None:
            damaged.append(Message("abif.tag_unreadable", tag=key))
            continue
        tags[key] = value
    return tags, damaged


def _directory_position(data: bytes) -> tuple[int, int, int]:
    # The header holds the entry of the directory itself, "tdir", after the version.
    _, _, _, _, size, count, _, offset = struct.unpack_from(">h4sIhhiiii", data, 4)[:8]
    return count, size, offset


def _value(kind: int, raw: bytes) -> object | None:
    if kind in _BYTE_TYPES:
        return bytes(raw)
    if kind == _PASCAL_STRING:
        return bytes(raw[1 : 1 + raw[0]]) if raw else b""
    if kind == _C_STRING:
        return bytes(raw).split(b"\0", 1)[0]
    code = _NUMBER_CODES.get(kind)
    if code is None:
        return None
    width = struct.calcsize(code)
    # Whole elements only: a data size that is no multiple of the element size is
    # a damaged tag, but its whole elements are still what the file says.
    elements = len(raw) // width
    if not elements:
        return None
    return struct.unpack(f">{elements}{code}", raw[: elements * width])
