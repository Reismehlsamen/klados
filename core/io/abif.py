"""Reading Sanger reads with their chromatograms.

An ``.ab1`` file is in Applied Biosystems' published ABIF format: a directory of tags,
each a name and a number. ``core/io/_abif_directory`` reads the tags, leniently; this
module decides what they mean. Files from other instruments, or edited by hand, often
lack parts; each case below gives a warning and a read with less, never an error (except
a file with no base calls at all):

- **Bases** are ``PBAS1``, the calls as last edited, or else ``PBAS2``, the calls of the
  basecaller (also if ``PBAS1`` is empty). Padding (NUL, blanks) is dropped. If the edited
  copy differs from the basecaller's, that is reported. Peak positions (``PLOC``) and
  qualities (``PCON``) are taken from the same copy; if that is missing or of the wrong
  length they come from the other copy, but only where both copies hold the same bases.
- **Qualities** missing, or not one per base: the read has none, is not trimmed, and the
  window shows no quality bars.
- **Curves** are the analysed data ``DATA9`` to ``DATA12``. Which base each belongs to
  says ``FWO_1`` (usually ``GATC``); they are stored in the order A, C, G, T. If ``FWO_1``
  is missing or does not name each base once, the order is read from the peaks (at a
  clearly called base its own curve is the highest) and reported; if that is not clear
  either, no curves are shown. Raw data only (``DATA1`` to ``DATA4``) gives no curves: raw
  signals are not yet separated into bases and would look like a chromatogram without
  being one. Without peak positions, with positions of the wrong number, outside the curves
  or out of order, no curves are shown either: nothing is placed by guess.
- Characters that are no nucleotide codes are read as N, with a warning. A tag that cannot
  be read is left out and named. Run parameters, raw data and the other tags are not read.

Reads from text files (``.seq``, FASTA) have neither curves nor qualities; each record
of such a file is one read. FASTQ files give reads with qualities, no curves
(``core/io/fastq.py``).
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from itertools import pairwise
from pathlib import Path

from core.io._abif_directory import read_directory
from core.io.fastq import looks_like_fastq, parse_fastq
from core.io.formats import FileFormat, SequenceFileError, detect_format
from core.io.reader import read_file
from core.messages import Message
from core.model import IUPAC_DNA, TRACE_BASES, Trace


@dataclass(frozen=True, slots=True)
class TraceImport:
    """The reads of one file, and what could not be carried over."""

    path: Path
    traces: tuple[Trace, ...]
    warnings: tuple[str, ...] = ()


def read_traces(path: Path | str) -> TraceImport:
    """Read the Sanger reads of a file: one from an ``.ab1`` file, one per record from a
    FASTQ or text file. Each read names the whole path of the file as its ``source``, so
    that it can be read again (``core/align/companion.py``).

    Raises:
        SequenceFileError: if the file cannot be read or holds no read.
    """
    path = Path(path)
    result = _read_traces(path)
    source = str(path.absolute())
    traces = tuple(replace(trace, source=source) for trace in result.traces)
    return TraceImport(result.path, traces, result.warnings)


def _read_traces(path: Path) -> TraceImport:
    try:
        with path.open("rb") as handle:
            head = handle.read(4096)
        fastq = looks_like_fastq(path, head)
        fmt = None if fastq else detect_format(path, head)
    except OSError as exc:
        raise SequenceFileError(f"Cannot read {path.name}: {exc.strerror or exc}.") from exc
    messages: list[str] = []
    if fastq:
        try:
            traces = parse_fastq(path.read_bytes(), path, messages.append)
        except OSError as exc:
            raise SequenceFileError(f"Cannot read {path.name}: {exc.strerror or exc}.") from exc
        return TraceImport(path, traces, tuple(dict.fromkeys(messages)))
    if fmt is not FileFormat.ABI:
        result = read_file(path, fmt)
        traces = tuple(
            Trace(record.name, record.sequence.upper().replace("U", "T"), source=path.name)
            for record in result.records
        )
        return TraceImport(
            path,
            traces,
            (
                *result.warnings,
                f"{path.name}: no chromatogram and no quality values; the read is aligned "
                "as it is, without trimming its ends.",
            ),
        )
    try:
        data = path.read_bytes()
    except OSError as exc:
        raise SequenceFileError(f"Cannot read {path.name}: {exc.strerror or exc}.") from exc
    try:
        tags, damaged = read_directory(data)
    except SequenceFileError as exc:
        raise SequenceFileError(f"{path.name}: {exc}") from exc
    messages.extend(Message("io.in_file", file=path.name, message=problem) for problem in damaged)
    trace = trace_from_tags(tags, path.stem, path.name, messages.append)
    return TraceImport(path, (trace,), tuple(dict.fromkeys(messages)))


def trace_from_tags(tags: dict[str, object], fallback_name: str, source: str, warn) -> Trace:
    """Interpret the tags of an ABIF file, see the head of this module.

    Raises:
        SequenceFileError: if the file has no base calls.
    """
    copy, bases = _base_calls(tags, source, warn)
    called = _clean(tags.get("PBAS2")).upper().replace("U", "T")
    if copy == 1 and called and called != bases:
        warn(Message("abif.edited_calls", source=source))
    # The basecaller's copy of a per-base list can stand in for a missing or broken edited
    # one only where the bases are the same, so that index i is the same base in both.
    spare = 2 if copy == 1 and called == bases else None

    qualities = _per_base(tags, "PCON", copy, spare, len(bases), source, warn)
    if not qualities:
        warn(Message("abif.no_qualities", source=source))

    peaks, curves = _peaks_and_curves(tags, copy, spare, bases, qualities, source, warn)
    name = _clean(tags.get("SMPL1")).strip() or fallback_name
    return Trace(name, bases, qualities, peaks, curves, source)


def _base_calls(tags: dict[str, object], source: str, warn) -> tuple[int, str]:
    """The copy of the base calls to use and the calls: the edited ``PBAS1``, or else the
    basecaller's ``PBAS2``."""
    texts = {copy: _clean(tags.get(f"PBAS{copy}")) for copy in (1, 2)}
    if not texts[1] and not texts[2]:
        raw = any(tags.get(f"DATA{number}") for number in (1, 2, 3, 4, 9, 10, 11, 12))
        raise SequenceFileError(
            f"{source} holds no base calls"
            + (" (only signal data, which has not been base called)." if raw else ".")
        )
    copy = 1 if texts[1] else 2
    if copy == 2 and "PBAS1" in tags:
        warn(Message("abif.edited_calls_empty", source=source))
    return copy, _bases(texts[copy], source, warn)


def _per_base(
    tags: dict[str, object],
    name: str,
    copy: int,
    spare: int | None,
    count: int,
    source: str,
    warn,
) -> tuple[int, ...]:
    """A list with one number per base (``PCON``, ``PLOC``), from the copy of the bases
    in use or, if that is missing or of the wrong length, from ``spare``; empty if neither
    fits. A list of the wrong length is reported; one that is missing is left to the
    caller."""
    values = _numbers(tags.get(f"{name}{copy}"))
    if len(values) == count:
        return values
    backup = _numbers(tags.get(f"{name}{spare}")) if spare else ()
    if values:
        found, qualities = len(values), name == "PCON"
        if len(backup) == count:
            warn(
                Message("abif.qualities_replaced", source=source, found=found, count=count)
                if qualities
                else Message("abif.peaks_replaced", source=source, found=found, count=count)
            )
            return backup
        warn(
            Message("abif.qualities_dropped", source=source, found=found, count=count)
            if qualities
            else Message("abif.peaks_dropped", source=source, found=found, count=count)
        )
        return ()
    return backup if len(backup) == count else ()


def _peaks_and_curves(
    tags: dict[str, object],
    copy: int,
    spare: int | None,
    bases: str,
    qualities: tuple[int, ...],
    source: str,
    warn,
) -> tuple[tuple[int, ...], tuple[tuple[int, ...], ...]]:
    analysed = [_numbers(tags.get(f"DATA{number}")) for number in range(9, 13)]
    if not any(analysed):
        if any(tags.get(f"DATA{number}") for number in range(1, 5)):
            warn(Message("abif.raw_data_only", source=source))
        else:
            warn(Message("abif.no_curves", source=source))
        return (), ()
    if not all(analysed):
        present = sum(1 for curve in analysed if curve)
        warn(Message("abif.curves_missing", source=source, present=present))
        return (), ()
    if len({len(curve) for curve in analysed}) != 1:
        warn(Message("abif.curve_lengths_differ", source=source))
        return (), ()
    scans = len(analysed[0])

    if not (_numbers(tags.get(f"PLOC{copy}")) or (spare and _numbers(tags.get(f"PLOC{spare}")))):
        warn(Message("abif.no_peaks", source=source))
        return (), ()
    peaks = _per_base(tags, "PLOC", copy, spare, len(bases), source, warn)
    if not peaks:
        warn(Message("abif.curves_unplaced", source=source))
        return (), ()
    if any(not 0 <= peak < scans for peak in peaks):
        warn(Message("abif.peaks_outside", source=source))
        return (), ()
    if any(later < earlier for earlier, later in pairwise(peaks)):
        warn(Message("abif.peaks_unordered", source=source))
        return (), ()

    order = _curve_order(tags.get("FWO_1"))
    if order is None:
        order = infer_curve_order(analysed, peaks, bases, qualities)
        if order is None:
            warn(Message("abif.curve_order_unknown", source=source))
            return (), ()
        warn(Message("abif.curve_order_from_peaks", source=source, order=order))
    by_base = dict(zip(order, analysed, strict=True))
    curves = tuple(by_base[base] for base in TRACE_BASES)
    return peaks, curves


def _curve_order(value: object) -> str | None:
    """The bases in the order of the stored curves (``FWO_1``), or ``None`` if the tag is
    missing or does not name each of A, C, G, T once."""
    order = "".join(character for character in _clean(value).upper() if not character.isspace())
    return order if sorted(order) == sorted(TRACE_BASES) else None


_MIN_VOTES = 20
_MIN_CHANNEL_VOTES = 5  # each curve on its own, so that no curve is placed on one or two bases
_MIN_SHARE = 0.7


def infer_curve_order(
    curves: list[tuple[int, ...]],
    peaks: tuple[int, ...],
    bases: str,
    qualities: tuple[int, ...],
) -> str | None:
    """Which base each stored curve belongs to, from where the called bases peak: at a
    clearly called base its own curve is the highest. Needs at least 20 such bases, at
    least 5 votes for each curve, and each curve must belong to one base in at least 70 % of
    its votes and to a base no other curve has; otherwise ``None``."""
    votes = [dict.fromkeys(TRACE_BASES, 0) for _ in curves]
    for index, (base, peak) in enumerate(zip(bases, peaks, strict=True)):
        if base not in TRACE_BASES or (qualities and qualities[index] < 20):
            continue
        heights = [max(curve[max(peak - 1, 0) : peak + 2]) for curve in curves]
        top = max(heights)
        if top > 0 and heights.count(top) == 1:
            votes[heights.index(top)][base] += 1
    if sum(sum(channel.values()) for channel in votes) < _MIN_VOTES:
        return None
    order = ""
    for channel in votes:
        total = sum(channel.values())
        best = max(channel, key=lambda base: channel[base])
        if total < _MIN_CHANNEL_VOTES or channel[best] / total < _MIN_SHARE:
            return None
        order += best
    return order if len(set(order)) == len(TRACE_BASES) else None


def _bases(text: str, source: str, warn) -> str:
    bases = text.upper().replace("U", "T")
    unknown = sum(1 for base in bases if base not in IUPAC_DNA)
    if unknown:
        bases = "".join(base if base in IUPAC_DNA else "N" for base in bases)
        warn(Message("reads.unknown_bases", source=source, count=unknown))
    return bases


def _clean(value: object) -> str:
    """A text tag as text, without the padding some instruments leave (NUL, blanks)."""
    if value is None:
        return ""
    if isinstance(value, bytes | bytearray):
        return bytes(value).decode("latin-1").replace("\0", "").strip()
    return str(value).strip()


def _numbers(value: object) -> tuple[int, ...]:
    if value is None:
        return ()
    if isinstance(value, bytes | bytearray):
        return tuple(value)
    if isinstance(value, int):
        return (value,)
    return tuple(int(item) for item in value)  # type: ignore[union-attr]
