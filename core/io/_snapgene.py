"""Putting right what Biopython gets wrong in SnapGene files.

SnapGene writes a segment that runs across the origin as one range with start > end.
Biopython (checked with 1.88) turns it into the stretch up to the end of the sequence
followed by the stretch from position 0. That is the 5'->3' order on the forward strand,
but a reverse-strand feature starts at the low end: there the halves come out swapped and
the feature reads the wrong sequence. Primer binding sites have the same problem.

Biopython's result cannot tell such a feature from one with two separate segments at the
ends of the sequence, but the file can. So the features and primers packets are read
again here. Biopython adds the features in the order of the file, so walking both lists
side by side pairs each reverse-strand feature with the place it was written; where the
file has a range across the origin, the halves are put in the right order.
"""

from __future__ import annotations

import dataclasses
import struct
import xml.etree.ElementTree as ElementTree

from core.model import Location, Segment, SequenceRecord, Strand

_FEATURES_PACKET = 0x0A
_PRIMERS_PACKET = 0x05


def repair_reverse_origin_segments(record: SequenceRecord, data: bytes) -> SequenceRecord:
    """The record with reverse-strand segments across the origin in the right order.

    Args:
        record: the record Biopython read from the SnapGene file ``data``.
        data: the content of the file.
    """
    written = _reverse_features(data, len(record))
    if all(as_read == right for _, as_read, right in written):
        return record
    features = list(record.features)
    position = 0
    for feature_type, as_read, right in written:
        # Features the reader skipped are missing here, so look ahead for the next match.
        for index in range(position, len(features)):
            feature = features[index]
            if feature.type == feature_type and feature.location == as_read:
                if right != as_read:
                    features[index] = dataclasses.replace(feature, location=right)
                position = index + 1
                break
    return dataclasses.replace(record, features=tuple(features))


def _reverse_features(data: bytes, length: int) -> list[tuple[str, Location, Location]]:
    """Reverse-strand features and primer sites in file order.

    Each as (feature type, location as Biopython reads it, right location).
    """
    written: list[tuple[str, Location, Location]] = []
    for kind, payload in _packets(data):
        if kind not in (_FEATURES_PACKET, _PRIMERS_PACKET):
            continue
        try:
            root = ElementTree.fromstring(payload.decode("utf-8"))
        except (UnicodeDecodeError, ElementTree.ParseError):
            continue  # Biopython read it; nothing to put right that we can see
        if kind == _FEATURES_PACKET:
            for feature in root.iter("Feature"):
                if feature.get("directionality") != "2":
                    continue
                ranges = [
                    segment.get("range", "")
                    for segment in feature.iter("Segment")
                    if segment.get("type", "standard") != "gap"
                ]
                _add(written, feature.get("type", "misc_feature"), ranges, length, primer=False)
        else:
            for site in root.iter("BindingSite"):
                if site.get("boundStrand") == "1":
                    _add(written, "primer_bind", [site.get("location", "")], length, primer=True)
    return written


def _add(
    written: list[tuple[str, Location, Location]],
    feature_type: str,
    ranges: list[str],
    length: int,
    *,
    primer: bool,
) -> None:
    """Note one reverse-strand feature with its location as read and as it should be.

    Biopython lists the segments of a reverse-strand feature last to first, and each
    range across the origin as (start, length), (0, end); the right order of the two is
    the other way round.
    """
    as_read: list[Segment] = []
    right: list[Segment] = []
    for text in reversed(ranges):
        try:
            first, last = (int(value) for value in text.split("-"))
        except ValueError:
            return
        # Features are 1-based inclusive; primer sites 0-based inclusive.
        start, end = (first, last + 1) if primer else (first - 1, last)
        if not (0 <= start <= length and 0 <= end <= length):
            return  # beyond the sequence: the reader skips the feature with a warning
        if start >= end:
            halves = [Segment(start, length, Strand.REVERSE), Segment(0, end, Strand.REVERSE)]
            as_read += halves
            right += reversed(halves)
        else:
            segment = Segment(start, end, Strand.REVERSE)
            as_read.append(segment)
            right.append(segment)
    written.append((feature_type, Location(tuple(as_read)), Location(tuple(right))))


def _packets(data: bytes):
    """Yield (type, payload) for each packet: one type byte, a 4-byte length, the data."""
    position = 0
    while position + 5 <= len(data):
        kind, size = struct.unpack_from(">BI", data, position)
        position += 5
        yield kind, data[position : position + size]
        position += size
