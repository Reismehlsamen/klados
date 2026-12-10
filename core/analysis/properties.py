"""Guessing what a file format does not say: whether a molecule is a ring, DNA or RNA.

GenBank, EMBL and SnapGene files state the topology and the molecule type, and a Sanger
chromatogram is a linear DNA read. FASTA and bare sequence text state neither, so a
record read from them is linear DNA, or RNA if it has a ``U``, unless the user says
otherwise. :func:`guess_properties` says what such a record most likely is, why, and
whether it is sure enough to go without asking. These are rules of thumb; nothing in the
record is changed here.

Topology, in this order (the first rule that applies decides):

1. A record that ``core.analysis.classify`` takes for a primer or a sequencing read is
   linear, sure.
2. The word ``circular`` in the name or description means a ring, ``linear``,
   ``linearized`` or ``linearised`` a line; sure. Both at once: unsure.
3. Shorter than :data:`MIN_PLASMID_LENGTH`: linear, sure. Rings this small are rare.
4. Hints for a ring are the words ``plasmid``, ``vector``, ``cosmid``, ``fosmid``,
   ``bac`` and a plasmid name, which is one of these:

   - a word that starts with ``p``, perhaps one more lower case letter, then a capital
     and at least one more character (pUC19, pET-28a, pcDNA3.1, pGEX-4T-1; not p53);
   - a lower case ``p`` and a common plasmid family in any case: ``uc``, ``br``,
     ``et``, ``acyc``, ``gem``, ``jet``, ``gl``, ``sb``, ``rs``, ``yes``, ``qe``,
     ``tz``, ``md``, ``bbr``, ``x``, ``lko`` or ``cdna`` followed by a number, perhaps
     after ``-`` or ``_`` (puc19, pet-28a, pacyc184), or ``bluescript``, ``egfp``,
     ``mcherry``, ``gex``, ``lenti``, ``aav``, ``donr``, ``entr``, ``bad``, ``mal`` or
     ``cmv`` (pbluescript, pegfp-n1). Gene symbols are upper case (PRS1, PET100) and do
     not count;
   - ``p``, one to three digits and one capital, as a word (p15A).

   Hints for a line are the words ``pcr``,
   ``amplicon``, ``fragment``, ``gene``, ``cds``, ``mrna``, ``cdna``, ``contig``,
   ``oligo``, ``primer`` and ``insert``. Hints of one kind only decide, sure; hints of
   both kinds leave it unsure.
5. Without any hint: longer than :data:`MAX_PLASMID_LENGTH`, linear, sure; in between,
   the size of a plasmid, unsure (linear is the guess).

Words are looked for in the name, the description and the file name, regardless of
case unless said otherwise, set off by anything that is not a letter or a digit.

Molecule type: a ``U`` means RNA, a ``T`` DNA, sure. A sequence with neither (or both,
which the readers reject) is unsure, guessed DNA. An empty sequence is DNA, sure.

The kind of record (sequence, primer, read; ``core.analysis.classify``) never makes a
guess unsure: the user can change it at any time, and a guess about it comes with a
reason already.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from core.analysis.classify import RecordKind, classify
from core.model.record import SequenceRecord, Topology

MIN_PLASMID_LENGTH = 1_000
MAX_PLASMID_LENGTH = 25_000

_WORD = re.compile(r"[A-Za-z0-9]+")
_RING_WORDS = frozenset({"plasmid", "vector", "cosmid", "fosmid", "bac"})
_LINE_WORDS = frozenset(
    {
        "pcr",
        "amplicon",
        "fragment",
        "gene",
        "cds",
        "mrna",
        "cdna",
        "contig",
        "oligo",
        "primer",
        "insert",
    }
)
_LINEAR_WORDS = frozenset({"linear", "linearized", "linearised"})
_PLASMID_NAME = re.compile(r"p[a-z]?[A-Z][A-Za-z0-9]+")
_PLASMID_FAMILY = re.compile(
    r"(?<![A-Za-z0-9])p(?i:(?:uc|br|et|acyc|gem|jet|gl|sb|rs|yes|qe|tz|md|bbr|x|lko|cdna)"
    r"[-_]?[0-9]|bluescript|egfp|mcherry|gex|lenti|aav|donr|entr|bad|mal|cmv)[A-Za-z0-9.]*"
)
_PLASMID_NUMBER = re.compile(r"(?<![A-Za-z0-9])p[0-9]{1,3}[A-Z](?![A-Za-z0-9])")


@dataclass(frozen=True, slots=True)
class PropertyGuess:
    """What a record from a file without topology most likely is.

    The reasons are short English texts fit to show to users.
    """

    topology: Topology
    topology_reason: str
    topology_sure: bool
    molecule_type: str  # "DNA" or "RNA"
    molecule_reason: str
    molecule_sure: bool

    @property
    def sure(self) -> bool:
        """Whether the guess can stand without asking the user."""
        return self.topology_sure and self.molecule_sure


def guess_properties(record: SequenceRecord, file_name: str = "") -> PropertyGuess:
    """Guess topology and molecule type of a record read from FASTA or bare text.

    Args:
        record: the record as read, linear.
        file_name: name of the file it came from; its words count as hints.
    """
    topology, topology_reason, topology_sure = _guess_topology(record, file_name)
    molecule_type, molecule_reason, molecule_sure = _guess_molecule(record.sequence)
    return PropertyGuess(
        topology, topology_reason, topology_sure, molecule_type, molecule_reason, molecule_sure
    )


def _guess_topology(record: SequenceRecord, file_name: str) -> tuple[Topology, str, bool]:
    linear, circular = Topology.LINEAR, Topology.CIRCULAR
    kind = classify(record, file_name).kind
    if kind is RecordKind.PRIMER:
        return linear, "a primer", True
    if kind is RecordKind.SEQUENCING_READ:
        return linear, "a sequencing read", True

    words = _words(record.name, record.description, _stem(file_name))
    lowered = {word.lower() for word in words}
    says_circular = "circular" in lowered
    says_linear = bool(lowered & _LINEAR_WORDS)
    if says_circular and says_linear:
        return linear, "the name says both circular and linear", False
    if says_circular:
        return circular, "the name says circular", True
    if says_linear:
        return linear, "the name says linear", True

    length = len(record)
    if length < MIN_PLASMID_LENGTH:
        return linear, f"shorter than {MIN_PLASMID_LENGTH:,} bp", True

    ring = sorted({word for word in words if word.lower() in _RING_WORDS})
    ring += sorted(_plasmid_names(words, record.name, record.description, _stem(file_name)))
    line = sorted({word for word in words if word.lower() in _LINE_WORDS})
    if ring and line:
        return (
            linear,
            f"the name hints at a plasmid ({', '.join(ring)}) and at a linear piece "
            f"({', '.join(line)})",
            False,
        )
    if ring:
        return circular, f"the name hints at a plasmid ({', '.join(ring)})", True
    if line:
        return linear, f"the name hints at a linear piece ({', '.join(line)})", True
    if length > MAX_PLASMID_LENGTH:
        return linear, f"longer than {MAX_PLASMID_LENGTH:,} bp, no hint in the name", True
    return linear, "the size of a plasmid, no hint in the name", False


def _guess_molecule(sequence: str) -> tuple[str, str, bool]:
    if not sequence:
        return "DNA", "empty", True
    upper = sequence.upper()
    has_t, has_u = "T" in upper, "U" in upper
    if has_u and not has_t:
        return "RNA", "contains U", True
    if has_t and not has_u:
        return "DNA", "contains T", True
    return "DNA", "contains neither T nor U", False


def _plasmid_names(words: list[str], *texts: str) -> set[str]:
    names = {word for word in words if _PLASMID_NAME.fullmatch(word)}
    for text in texts:
        for pattern in (_PLASMID_FAMILY, _PLASMID_NUMBER):
            names.update(match.group().rstrip(".") for match in pattern.finditer(text))
    # A name found both ways is named once, the longer way (pET and pET-28a).
    return {name for name in names if not any(o != name and o.startswith(name) for o in names)}


def _words(*texts: str) -> list[str]:
    words: list[str] = []
    for text in texts:
        words.extend(_WORD.findall(text))
    return words


def _stem(file_name: str) -> str:
    return file_name[: file_name.rfind(".")] if "." in file_name else file_name
