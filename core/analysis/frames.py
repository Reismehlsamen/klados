"""Whether the CDS features of a record still read in frame.

A junction that is one base off shifts the reading frame of a gene in the product, which
no view shows: the bases look right, the protein is gone. :func:`check_frames` says so at
once, for a record just put together and for every record that is open.

What is wrong comes from :func:`core.analysis.translation.translate_feature`, which reads
a feature as GenBank describes it (``/codon_start``, ``/transl_table``, joined segments,
the origin, the reverse strand); only the missing start codon is added here, which it uses
internally to read the first residue as M.

Where the three findings are what a correct annotation looks like, nothing is said: a
feature that is only part of a gene (``<`` or ``>`` at an end), a pseudogene (``/pseudo``
or ``/pseudogene``), whose reading frame is broken by nature, parts listed with
``order()``, which need not join up, a ``/codon_start`` of 2 or 3, which already says the
start lies outside, a span of less than one codon, and anything that is not a CDS. A list
that cries wolf on ordinary files is worth nothing.
"""

from __future__ import annotations

from dataclasses import dataclass

from Bio.Data import CodonTable

from core.analysis.translation import translate_feature
from core.messages import Message
from core.model import Feature, SequenceRecord
from core.model.location import JoinOperator, Location


@dataclass(frozen=True, slots=True)
class FrameProblem:
    """One thing that is wrong with the reading frame of one CDS, and where it sits."""

    feature: Feature
    message: Message

    @property
    def location(self) -> Location:
        return self.feature.location


def check_frames(record: SequenceRecord) -> tuple[FrameProblem, ...]:
    """What is wrong with the reading frame of the CDS features of ``record``.

    Raises:
        ValueError: if a location lies outside the record.
    """
    return tuple(problem for feature in record.features for problem in _problems(record, feature))


def _problems(record: SequenceRecord, feature: Feature) -> list[FrameProblem]:
    if feature.type != "CDS" or feature.location.operator is JoinOperator.ORDER:
        return []
    # A flag without a value is the empty string, so ask whether the key is there at all.
    if any(feature.qualifier(key) is not None for key in ("pseudo", "pseudogene")):
        return []
    # Any open coordinate, whichever end it belongs to: a part of a gene breaks all three
    # rules as a matter of course.
    if any(s.fuzzy_start or s.fuzzy_end for s in feature.location.segments):
        return []
    translation = translate_feature(record, feature)
    if translation.codon_start != 1:
        return []
    coding = record.extract(feature.location).replace("U", "T")
    if len(coding) < 3:
        return []  # not one whole codon: a marker between bases, not a gene to judge
    found = []
    if len(coding) % 3:
        found.append(Message("frame.length", extra=len(coding) % 3))
    if "*" in translation.protein[:-1]:
        found.append(Message("frame.inner_stop"))
    if coding[:3] not in CodonTable.unambiguous_dna_by_id[translation.table].start_codons:
        found.append(Message("frame.no_start", codon=coding[:3]))
    return [FrameProblem(feature, message) for message in found]
