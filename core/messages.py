"""Messages users see from ``core/``: a stable code, parameters and an English template.

A :class:`Message` is a ``str`` holding the English text, so code and tests that compare,
search or join messages work as with plain text. ``gui/`` turns code and parameters into
the language of the window (``message_text`` in ``gui/i18n.py``); a parameter that is a
``Message`` itself is translated there too. Exceptions carry a ``Message`` as their only
argument, so ``str(exc)`` stays the English text.

Codes are given to what reaches users: warnings of reading and writing files, and errors
and problems of designing primers and cloning that a dialog shows. Other texts of
``core/`` stay plain English, as does text from other libraries (Biopython, primer3),
which is passed on as a parameter.

Parameters are values (names, numbers), never finished sentences. Every template is
marked with ``QT_TRANSLATE_NOOP`` so that ``tools/update_translations.py`` collects it
into ``gui/translations/klados_de.ts``; ``tests/test_messages.py`` checks that every
``Message(...)`` in ``core/`` names a known code with the fields of its template.
"""

from __future__ import annotations

from collections.abc import Mapping
from functools import partial
from types import MappingProxyType


def QT_TRANSLATE_NOOP(context: str, text: str) -> str:
    """The text as it is; the name is what pyside6-lupdate looks for (core imports no Qt)."""
    return text


TEMPLATES: dict[str, str] = {
    # Reading and writing sequence files (core/io/reader.py, writer.py, _biopython.py)
    "io.in_file": QT_TRANSLATE_NOOP("Message", "{file}: {message}"),
    "io.not_utf8": QT_TRANSLATE_NOOP(
        "Message",
        "{file} is not UTF-8 encoded; it was read as Windows-1252. "
        "Check special characters in names and notes.",
    ),
    "io.history_unreadable": QT_TRANSLATE_NOOP(
        "Message",
        "{file}: the history of {record} could not be read ({reason}); "
        "it starts again with this import.",
    ),
    "io.history_sequence_changed": QT_TRANSLATE_NOOP(
        "Message",
        "{file}: the sequence of {record} was changed by another program after Klados saved "
        "its history; the history is kept and this import added to it.",
    ),
    "io.abif_as_sequence": QT_TRANSLATE_NOOP(
        "Message",
        "{file}: opened as a sequence of base calls; the chromatogram and the quality values "
        "are not part of the record. Sequencing Alignment shows them.",
    ),
    "io.fasta_sequence_only": QT_TRANSLATE_NOOP(
        "Message",
        "{record}: FASTA stores the sequence only; features and the circular topology are "
        "not saved.",
    ),
    "io.fasta_drops_history": QT_TRANSLATE_NOOP(
        "Message",
        "{record}: FASTA cannot store the history of the construct; {steps} step(s) after the "
        "import are not saved. Save as GenBank to keep them.",
    ),
    "io.name_changed": QT_TRANSLATE_NOOP(
        "Message",
        "{record}: written as {identifier!r}, because {format} names cannot be empty or "
        "contain spaces.",
    ),
    "io.position_numbers_removed": QT_TRANSLATE_NOOP(
        "Message", "Record {record!r}: position numbers were removed from the sequence."
    ),
    "io.alignment_gaps_removed": QT_TRANSLATE_NOOP(
        "Message",
        "Record {record!r}: {gaps} alignment gaps (- and .) were removed; positions no longer "
        "match the alignment.",
    ),
    "io.feature_skipped": QT_TRANSLATE_NOOP("Message", "{record}: skipped {feature}: {reason}."),
    "io.location_unreadable": QT_TRANSLATE_NOOP("Message", "its location could not be read"),
    "io.location_outside": QT_TRANSLATE_NOOP(
        "Message", "its location {location} lies outside the sequence ({length} bases)"
    ),
    "io.position_simplified": QT_TRANSLATE_NOOP(
        "Message",
        "{record}: {feature} has an approximate position that was simplified to {location}.",
    ),
    "io.date_dropped": QT_TRANSLATE_NOOP(
        "Message", "{record}: the date {value!r} could not be read and was dropped."
    ),
    # Clone Manager (core/io/_clonemanager.py)
    "clonemanager.alignment_settings": QT_TRANSLATE_NOOP(
        "Message",
        "Clone Manager display settings and the files the rows came from are not imported.",
    ),
    "clonemanager.name_changed": QT_TRANSLATE_NOOP(
        "Message",
        "{name}: written as {written!r}, because Clone Manager files cannot hold all its "
        "characters.",
    ),
    "clonemanager.enzymes": QT_TRANSLATE_NOOP(
        "Message", "{file}: the enzymes chosen for display in Clone Manager are not imported."
    ),
    "clonemanager.length_differs": QT_TRANSLATE_NOOP(
        "Message",
        "{file}: the file states a length of {stated} bases, but the sequence has {found}.",
    ),
    "clonemanager.feature_types": QT_TRANSLATE_NOOP(
        "Message",
        "{file}: Clone Manager feature types are not read; {count} features were imported as "
        "misc_feature.",
    ),
    "clonemanager.unknown_fields": QT_TRANSLATE_NOOP(
        "Message", "{file}: fields Klados does not know were left out ({tags})."
    ),
    "clonemanager.feature_without_position": QT_TRANSLATE_NOOP(
        "Message", "{file}: feature {label!r} has no position and was left out."
    ),
    "clonemanager.feature_outside": QT_TRANSLATE_NOOP(
        "Message", "{file}: feature {label!r} lies outside the sequence and was left out."
    ),
    # Chromatograms and reads (core/io/_abif_directory.py, abif.py, fastq.py)
    "abif.directory_cut_off": QT_TRANSLATE_NOOP(
        "Message", "the directory is cut off; the tags after this point are missing."
    ),
    "abif.tag_unreadable": QT_TRANSLATE_NOOP(
        "Message", "the tag {tag} could not be read and is left out."
    ),
    "abif.edited_calls": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: the base calls were edited after the basecaller; the edited calls are shown.",
    ),
    "abif.no_qualities": QT_TRANSLATE_NOOP(
        "Message", "{source}: no quality values; the ends of the read are not trimmed."
    ),
    "abif.edited_calls_empty": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: the edited base calls are empty; the basecaller's calls are shown.",
    ),
    "abif.qualities_replaced": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: {found} quality values for {count} bases; those of the basecaller are used.",
    ),
    "abif.peaks_replaced": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: {found} peak positions for {count} bases; those of the basecaller are used.",
    ),
    "abif.qualities_dropped": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: {found} quality values for {count} bases; the quality values are left out "
        "and the ends of the read are not trimmed.",
    ),
    "abif.peaks_dropped": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: {found} peak positions for {count} bases; the peak positions are left out.",
    ),
    "abif.raw_data_only": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: the file holds raw data only, no analysed curves; none are shown.",
    ),
    "abif.no_curves": QT_TRANSLATE_NOOP("Message", "{source}: the file holds no curves."),
    "abif.curves_missing": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: only {present} of the four analysed curves are present; none are shown.",
    ),
    "abif.curve_lengths_differ": QT_TRANSLATE_NOOP(
        "Message", "{source}: the four curves differ in length; none are shown."
    ),
    "abif.no_peaks": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: no peak positions; the curves cannot be placed under the bases and are not "
        "shown.",
    ),
    "abif.curves_unplaced": QT_TRANSLATE_NOOP(
        "Message", "{source}: the curves cannot be placed under the bases and are not shown."
    ),
    "abif.peaks_outside": QT_TRANSLATE_NOOP(
        "Message", "{source}: peak positions lie outside the curves; the curves are not shown."
    ),
    "abif.peaks_unordered": QT_TRANSLATE_NOOP(
        "Message", "{source}: the peak positions are not in order; the curves are not shown."
    ),
    "abif.curve_order_unknown": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: the order of the curves is not given and cannot be read from the peaks; "
        "the curves are not shown.",
    ),
    "abif.curve_order_from_peaks": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: the order of the curves is not given; it is {order}, as the peaks show.",
    ),
    "reads.unknown_bases": QT_TRANSLATE_NOOP(
        "Message", "{source}: {count} base calls are no nucleotide codes; they are read as N."
    ),
    "fastq.no_chromatogram": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: no chromatogram; the quality values are used to trim the ends of each read "
        "and are shown as bars.",
    ),
    "fastq.record_broken": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: record {number} {problem}; it and everything after it are not read "
        "({kept} reads kept).",
    ),
    "fastq.cut_off": QT_TRANSLATE_NOOP("Message", "is cut off: the file ends inside it"),
    "fastq.not_four_lines": QT_TRANSLATE_NOOP(
        "Message",
        "does not have the four lines of FASTQ (a record over several lines is not read)",
    ),
    "fastq.length_mismatch": QT_TRANSLATE_NOOP(
        "Message", "has {bases} bases but {qualities} quality values"
    ),
    "fastq.bad_quality_characters": QT_TRANSLATE_NOOP(
        "Message", "has characters in its quality line that are no quality values"
    ),
    "fastq.empty_reads": QT_TRANSLATE_NOOP(
        "Message", "{source}: {count} reads without bases are left out."
    ),
    # Alignment files and their companion file (core/io/alignment.py, core/align/companion.py)
    "alignment.name_changed": QT_TRANSLATE_NOOP(
        "Message",
        "{name}: written as {identifier!r}, because names in an alignment file must be unique, "
        "not empty and without blanks.",
    ),
    "alignment.gaps_read": QT_TRANSLATE_NOOP(
        "Message", "{count} characters . and ~ were read as gaps."
    ),
    "alignment.only_gaps": QT_TRANSLATE_NOOP(
        "Message", "{name}: left out, because the row holds nothing but gaps."
    ),
    "companion.alignment_unreadable": QT_TRANSLATE_NOOP(
        "Message", "{file}: alignment {number} could not be read ({reason})."
    ),
    "companion.read_missing": QT_TRANSLATE_NOOP(
        "Message",
        "The read {read} was not found in {path}; it is left out of its alignment.",
    ),
    "companion.read_missing_no_path": QT_TRANSLATE_NOOP(
        "Message",
        "The read {read} was not found in its file; it is left out of its alignment.",
    ),
    # The primer list (core/io/primers.py) and feature libraries (core/annotation/library.py)
    "primers.entry_left_out": QT_TRANSLATE_NOOP(
        "Message", "{source}, entry {name!r} left out: {reason}."
    ),
    "primers.text_before_first_entry": QT_TRANSLATE_NOOP(
        "Message", "{source}, line {line}: text before the first '>' ignored."
    ),
    "primers.csv_no_header": QT_TRANSLATE_NOOP(
        "Message",
        "{source}: the first row must name the columns, among them 'name' and 'sequence'; "
        "nothing was read.",
    ),
    "primers.csv_row_left_out": QT_TRANSLATE_NOOP(
        "Message", "{source}, row {row} left out: {reason}."
    ),
    "library.skipped": QT_TRANSLATE_NOOP("Message", "Skipped {reason}"),
    "library.skipped_in_record": QT_TRANSLATE_NOOP("Message", "Skipped in {record}: {reason}"),
    "library.partial_feature": QT_TRANSLATE_NOOP(
        "Message",
        "{feature} in {record} is marked as partial (< or >); its entry holds only the part "
        "that is there.",
    ),
    # Designing primers (core/analysis/primer.py, sequencing_primers.py)
    "primer.oligo_concentration": QT_TRANSLATE_NOOP(
        "Message", "the oligo concentration must be above 0"
    ),
    "primer.no_free_cations": QT_TRANSLATE_NOOP(
        "Message", "no free cations: the duplex would not form"
    ),
    "primer.empty_sequence": QT_TRANSLATE_NOOP("Message", "empty sequence"),
    "primer.degenerate": QT_TRANSLATE_NOOP(
        "Message", "degenerate sequence: no single value, only for A, C, G and T"
    ),
    "primer.structure_too_long": QT_TRANSLATE_NOOP(
        "Message", "structures are computed with at least one oligo of at most {longest} bases"
    ),
    "primer.three_prime_must_pair": QT_TRANSLATE_NOOP(
        "Message", "at least one base at the 3' end must pair"
    ),
    "primer.annealed_shorter_than_end": QT_TRANSLATE_NOOP(
        "Message", "the annealed part cannot be shorter than the paired 3' end"
    ),
    "primer.negative_mismatches": QT_TRANSLATE_NOOP(
        "Message", "the number of mismatches cannot be negative"
    ),
    "primer.length_limits": QT_TRANSLATE_NOOP(
        "Message", "primer lengths must satisfy 1 <= min <= opt <= max <= 35"
    ),
    "primer.tm_limits": QT_TRANSLATE_NOOP("Message", "Tm limits must satisfy min <= opt <= max"),
    "primer.gc_limits": QT_TRANSLATE_NOOP(
        "Message", "GC limits must satisfy 0 <= min <= max <= 100"
    ),
    "primer.negative_flank": QT_TRANSLATE_NOOP("Message", "the flank cannot be negative"),
    "primer.pair_count": QT_TRANSLATE_NOOP(
        "Message", "between 1 and {most} pairs can be asked for"
    ),
    "primer.region_outside": QT_TRANSLATE_NOOP("Message", "the region lies outside the template"),
    "primer.region_empty": QT_TRANSLATE_NOOP("Message", "the region is empty"),
    "primer.region_too_short": QT_TRANSLATE_NOOP("Message", "the region is shorter than a primer"),
    "primer.region_and_flanks_too_short": QT_TRANSLATE_NOOP(
        "Message", "the region and its flanks are shorter than a primer"
    ),
    "primer.window_empty": QT_TRANSLATE_NOOP("Message", "the window is empty"),
    "primer.none_asked_for": QT_TRANSLATE_NOOP("Message", "at least one primer must be asked for"),
    "walk.spacing": QT_TRANSLATE_NOOP("Message", "the spacing must satisfy 1 <= min <= max"),
    "walk.spacing_beyond_read": QT_TRANSLATE_NOOP(
        "Message", "primers further apart than a read is long leave gaps"
    ),
    "walk.negative_skip": QT_TRANSLATE_NOOP(
        "Message", "the unread start of a read cannot be negative"
    ),
    "walk.no_strand": QT_TRANSLATE_NOOP("Message", "choose at least one strand"),
    "walk.negative_overlap": QT_TRANSLATE_NOOP(
        "Message", "the overlap of the reads cannot be negative"
    ),
    # PCR simulation (core/cloning/pcr.py)
    "pcr.single_stranded": QT_TRANSLATE_NOOP(
        "Message", "{record}: PCR needs double-stranded DNA as the template"
    ),
    "pcr.no_binding_site": QT_TRANSLATE_NOOP("Message", "{primer} does not bind {record}"),
    "pcr.same_direction": QT_TRANSLATE_NOOP(
        "Message",
        "{first} and {second} read in the same direction on {record}, so there is nothing "
        "between them to amplify",
    ),
    "pcr.facing_away": QT_TRANSLATE_NOOP(
        "Message",
        "{first} and {second} point away from each other on {record}; "
        "only a ring would give a product, across its origin",
    ),
    "pcr.too_far_apart": QT_TRANSLATE_NOOP(
        "Message",
        "{first} and {second} are too far apart on {record}: the shortest product would be "
        "{size} bp, and products up to {limit} bp are simulated",
    ),
    # The reading frame of a CDS (core/analysis/frames.py)
    "frame.length": QT_TRANSLATE_NOOP(
        "Message", "its length is not a multiple of three, {extra} base(s) left over"
    ),
    "frame.inner_stop": QT_TRANSLATE_NOOP("Message", "there is a stop codon inside it"),
    "frame.no_start": QT_TRANSLATE_NOOP(
        "Message", "it does not begin with a start codon, but with {codon}"
    ),
    # Joining parts by their ends (core/cloning/construct.py, ligation.py)
    "construct.single_stranded": QT_TRANSLATE_NOOP(
        "Message", "{record}: only double-stranded DNA can be digested"
    ),
    "construct.not_cut": QT_TRANSLATE_NOOP(
        "Message", "{record} is not cut: a ring has no ends to join"
    ),
    "construct.nick": QT_TRANSLATE_NOOP(
        "Message", "{left} | {right}: only one strand has a 5' phosphate, one nick stays open"
    ),
    "construct.frame_broken": QT_TRANSLATE_NOOP(
        "Message", "the reading frame of {feature} ({location}) is broken: {problem}"
    ),
    "construct.frame_junction": QT_TRANSLATE_NOOP(
        "Message",
        "the reading frame of {feature} ({location}) is broken: {problem}; "
        "the junction {junction} lies inside it",
    ),
    "construct.too_many_parts": QT_TRANSLATE_NOOP(
        "Message", "at most {most} parts can be joined at once"
    ),
    "construct.too_many_ways": QT_TRANSLATE_NOOP(
        "Message",
        "too many ways to join these parts (more than {most} molecules): "
        "blunt or identical ends fit everywhere; join fewer parts",
    ),
    "construct.no_phosphate": QT_TRANSLATE_NOOP(
        "Message",
        "no 5' phosphate on either side of the junction {junctions}: "
        "one side must be phosphorylated",
    ),
    "construct.incompatible_ends": QT_TRANSLATE_NOOP(
        "Message", "incompatible ends, these fit no end of the other parts: {ends}"
    ),
    "construct.ends_in_pairs": QT_TRANSLATE_NOOP(
        "Message", "the ends fit in pairs, but no arrangement joins every part once"
    ),
    "construct.lonely_left": QT_TRANSLATE_NOOP("Message", "{part}: its left end ({end})"),
    "construct.lonely_right": QT_TRANSLATE_NOOP("Message", "{part}: its right end ({end})"),
    "construct.end_blunt": QT_TRANSLATE_NOOP("Message", "blunt"),
    "construct.end_overhang": QT_TRANSLATE_NOOP("Message", "{kind} overhang {bases}"),
    "construct.list": QT_TRANSLATE_NOOP("Message", "{first}; {rest}"),
    "construct.mismatch_blunt": QT_TRANSLATE_NOOP(
        "Message", "a blunt end does not fit an overhang"
    ),
    "construct.mismatch_kind": QT_TRANSLATE_NOOP(
        "Message", "a {first} overhang does not fit a {second} overhang"
    ),
    "construct.mismatch_size": QT_TRANSLATE_NOOP(
        "Message", "the overhangs are {first} and {second} bases long; they must be equally long"
    ),
    "construct.mismatch_bases": QT_TRANSLATE_NOOP(
        "Message", "the overhangs {first} and {second} are not complementary"
    ),
    "ligation.needs_parts": QT_TRANSLATE_NOOP(
        "Message", "a ligation needs a vector and inserts, every part with its own name"
    ),
    "ligation.no_molecule": QT_TRANSLATE_NOOP("Message", "no molecule forms: {reason}"),
    "ligation.linear_only": QT_TRANSLATE_NOOP(
        "Message", "no ring forms, only a linear molecule: one end of the vector fits nothing"
    ),
    "ligation.one_base_overhang": QT_TRANSLATE_NOOP(
        "Message",
        "a one-base overhang (TA cloning) ligates poorly with T4 DNA ligase; "
        "a Blunt/TA ligase mix is the usual remedy",
    ),
    "ligation.insert_must_bring_phosphate": QT_TRANSLATE_NOOP(
        "Message",
        "without a 5' phosphate on the vector the insert must bring one "
        "(phosphorylate the insert, e.g. a PCR product, before ligation)",
    ),
    # Cloning primers (core/cloning/primers.py, restriction_cloning.py, assembly.py,
    # mutagenesis.py)
    "cloning.part_outside": QT_TRANSLATE_NOOP("Message", "the part lies outside the template"),
    "cloning.part_too_long": QT_TRANSLATE_NOOP("Message", "the part is longer than the molecule"),
    "cloning.primer_off_end": QT_TRANSLATE_NOOP(
        "Message", "the primer would run off the end of the template"
    ),
    "cloning.no_primer_fits": QT_TRANSLATE_NOOP(
        "Message", "no primer of the allowed lengths fits here"
    ),
    "cloning.tm_below": QT_TRANSLATE_NOOP(
        "Message", "Tm of the annealed part is below {tm:.0f} °C"
    ),
    "cloning.tm_above": QT_TRANSLATE_NOOP(
        "Message", "Tm of the annealed part is above {tm:.0f} °C"
    ),
    "cloning.structures_not_computed": QT_TRANSLATE_NOOP(
        "Message", "hairpins and dimers not computed: longer than {longest} nt"
    ),
    "cloning.stable_structure": QT_TRANSLATE_NOOP("Message", "stable {kind} ({tm:.0f} °C)"),
    "cloning.tm_difference": QT_TRANSLATE_NOOP(
        "Message", "the two Tm values differ by {difference:.1f} °C"
    ),
    "structure.hairpin": QT_TRANSLATE_NOOP("Message", "hairpin"),
    "structure.self_dimer": QT_TRANSLATE_NOOP("Message", "self dimer"),
    "structure.self_dimer_3_prime": QT_TRANSLATE_NOOP("Message", "self dimer 3 prime"),
    "structure.heterodimer": QT_TRANSLATE_NOOP("Message", "heterodimer"),
    "structure.heterodimer_3_prime": QT_TRANSLATE_NOOP("Message", "heterodimer 3 prime"),
    "restriction.site_not_single": QT_TRANSLATE_NOOP(
        "Message", "the recognition site is not a single sequence"
    ),
    "restriction.cuts_both_sides": QT_TRANSLATE_NOOP(
        "Message", "the enzyme cuts on both sides of its site"
    ),
    "restriction.cuts_outside_site": QT_TRANSLATE_NOOP(
        "Message", "the enzyme cuts outside its site (for Golden Gate, not for this)"
    ),
    "restriction.cuts_insert": QT_TRANSLATE_NOOP("Message", "cuts the insert {count} time(s)"),
    "restriction.cuts_vector": QT_TRANSLATE_NOOP(
        "Message", "cuts the vector {count} time(s), not once"
    ),
    "assembly.stretch_outside": QT_TRANSLATE_NOOP("Message", "the stretch lies outside the vector"),
    "assembly.across_origin": QT_TRANSLATE_NOOP(
        "Message", "on a linear vector the stretch must not run across the origin"
    ),
    "assembly.linear_cut_in_middle": QT_TRANSLATE_NOOP(
        "Message",
        "a linear vector that is cut in the middle falls into two pieces; "
        "give the stretch from one end",
    ),
    "assembly.nothing_left": QT_TRANSLATE_NOOP("Message", "nothing would be left of the vector"),
    "assembly.vector_empty": QT_TRANSLATE_NOOP("Message", "the vector is empty"),
    "assembly.overlap_range": QT_TRANSLATE_NOOP(
        "Message", "the overlap must be between {least} and {most} bases"
    ),
    "assembly.backbone_shorter": QT_TRANSLATE_NOOP(
        "Message", "the vector backbone is shorter than the overlap"
    ),
    # Golden Gate (core/cloning/golden_gate.py)
    "golden_gate.overhang_empty": QT_TRANSLATE_NOOP("Message", "an overhang has no bases"),
    "golden_gate.overhang_degenerate": QT_TRANSLATE_NOOP(
        "Message", "{site}: an overhang must be a single sequence"
    ),
    "golden_gate.overhang_bad_shape": QT_TRANSLATE_NOOP(
        "Message", "{site}: overhangs of this shape (T...A) ligate very badly"
    ),
    "golden_gate.overhang_palindrome": QT_TRANSLATE_NOOP(
        "Message",
        "{site}: this overhang is its own reverse complement and ligates to another copy of itself",
    ),
    "golden_gate.overhang_near_palindrome": QT_TRANSLATE_NOOP(
        "Message", "{site}: this overhang is one base from its own reverse complement"
    ),
    "golden_gate.overhang_same": QT_TRANSLATE_NOOP(
        "Message", "{site} and {other} are the same overhang"
    ),
    "golden_gate.overhang_one_apart": QT_TRANSLATE_NOOP(
        "Message",
        "{site} and {other} differ in one base: ends that agree in all but one base ligate wrongly",
    ),
    "golden_gate.overhang_mirror": QT_TRANSLATE_NOOP(
        "Message", "{site} and {other} are reverse complements and ligate to each other"
    ),
    "golden_gate.overhang_near_mirror": QT_TRANSLATE_NOOP(
        "Message",
        "{site} and {other} are one base from being reverse complements: they ligate to each other",
    ),
    "golden_gate.left_end_wrong": QT_TRANSLATE_NOOP(
        "Message",
        "{part}: its left end is not a {size}-base 5' overhang, which is what {enzyme} leaves",
    ),
    "golden_gate.right_end_wrong": QT_TRANSLATE_NOOP(
        "Message",
        "{part}: its right end is not a {size}-base 5' overhang, which is what {enzyme} leaves",
    ),
    "golden_gate.site_inside": QT_TRANSLATE_NOOP(
        "Message",
        "{part}: {count} site(s) of {enzyme} inside it; the part would be cut to pieces "
        "(use another enzyme or remove the site)",
    ),
    "golden_gate.site_blocked": QT_TRANSLATE_NOOP(
        "Message",
        "{part}: {count} site(s) of {enzyme} that methylation blocks; unmethylated DNA "
        "(a PCR product) would be cut there",
    ),
    "golden_gate.site_uncertain": QT_TRANSLATE_NOOP(
        "Message",
        "{part}: methylation may stop {enzyme} at {count} of its site(s), so whether the "
        "part survives depends on how the DNA was grown",
    ),
    "golden_gate.no_part_follows": QT_TRANSLATE_NOOP(
        "Message", "{part}: no part begins with its right overhang {overhang}"
    ),
    "golden_gate.several_parts_follow": QT_TRANSLATE_NOOP(
        "Message", "{part}: more than one part begins with its right overhang {overhang}"
    ),
    "golden_gate.not_a_ring": QT_TRANSLATE_NOOP(
        "Message",
        "the chain does not close into a ring: {last} ends in {right}, {first} begins with {left}",
    ),
    "golden_gate.site_in_product": QT_TRANSLATE_NOOP(
        "Message",
        "the product still holds {count} site(s) of {enzyme}: it would be cut again "
        "(the tails must leave no site behind)",
    ),
    "golden_gate.vector_linear": QT_TRANSLATE_NOOP(
        "Message", "{vector}: a destination vector must be a ring"
    ),
    "golden_gate.vector_pieces": QT_TRANSLATE_NOOP(
        "Message",
        "{vector}: cut with {enzyme}, exactly one piece should be free of its sites, "
        "but {count} are",
    ),
    "golden_gate.protocol": QT_TRANSLATE_NOOP(
        "Message",
        "NEB E1601: 0.05 pmol of every fragment (insert to vector 1:1) in 20 µl, "
        "cycling between 37 °C and 16 °C and 5 min at 60 °C at the end; "
        "BsmBI-v2 assemblies run at 42 °C instead of 37 °C",
    ),
    "mutagenesis.stretch_outside": QT_TRANSLATE_NOOP(
        "Message", "the stretch lies outside the template"
    ),
    "mutagenesis.stretch_reversed": QT_TRANSLATE_NOOP(
        "Message", "the stretch ends before it starts"
    ),
    "mutagenesis.template_empty": QT_TRANSLATE_NOOP("Message", "the template is empty"),
    "mutagenesis.not_acgt": QT_TRANSLATE_NOOP("Message", "the new bases must be A, C, G or T"),
    "mutagenesis.removes_all": QT_TRANSLATE_NOOP("Message", "the whole molecule would be removed"),
    "mutagenesis.no_change": QT_TRANSLATE_NOOP("Message", "nothing would change"),
    # Silent mutagenesis (core/cloning/mutagenesis.py)
    "silent.no_cds": QT_TRANSLATE_NOOP(
        "Message", "the stretch is not inside a CDS, so its reading frame is not known"
    ),
    "silent.cds_edge": QT_TRANSLATE_NOOP(
        "Message", "the codons of the stretch reach past the coding sequence"
    ),
    "silent.several_cds": QT_TRANSLATE_NOOP(
        "Message",
        "the codons of the stretch lie in more than one CDS, "
        "so there is more than one protein to keep",
    ),
    "silent.already_there": QT_TRANSLATE_NOOP("Message", "{enzyme} already cuts in this stretch"),
    "silent.not_there": QT_TRANSLATE_NOOP("Message", "{enzyme} does not cut in this stretch"),
    "silent.cannot_add": QT_TRANSLATE_NOOP(
        "Message", "no silent change makes a site for {enzyme} here"
    ),
    "silent.cannot_remove": QT_TRANSLATE_NOOP(
        "Message", "no silent change removes every site of {enzyme} here"
    ),
    "silent.too_far_apart": QT_TRANSLATE_NOOP(
        "Message",
        "the sites of {enzyme} lie too far apart for one pair of primers; "
        "take them out one stretch at a time",
    ),
    # Gateway BP and LR (core/cloning/gateway.py)
    "gateway.single_stranded": QT_TRANSLATE_NOOP(
        "Message", "{record}: only double-stranded DNA recombines"
    ),
    "gateway.wrong_kind": QT_TRANSLATE_NOOP(
        "Message", "{record} carries no {wanted} site; found: {found}"
    ),
    "gateway.site_missing": QT_TRANSLATE_NOOP("Message", "{record}: {site} is missing"),
    "gateway.site_twice": QT_TRANSLATE_NOOP(
        "Message", "{record}: {site} is there {count} times; the reaction needs it once"
    ),
    "gateway.same_direction": QT_TRANSLATE_NOOP(
        "Message",
        "{record}: {first} and {second} read in the same direction; in a Gateway vector one "
        "of the two lies on the other strand",
    ),
    "gateway.sites_point_apart": QT_TRANSLATE_NOOP(
        "Message",
        "{record}: {first} and {second} point away from each other, so on a linear molecule "
        "nothing lies between them",
    ),
    "gateway.sites_too_close": QT_TRANSLATE_NOOP(
        "Message", "{record}: {first} and {second} leave no bases on one of their sides"
    ),
    # Annotating and converting a folder (core/batch.py)
    "batch.name_taken": QT_TRANSLATE_NOOP(
        "Message",
        "{file}: another file of this folder would be written as {name} as well; "
        "neither of them was written.",
    ),
    "gateway.carries_ccdb": QT_TRANSLATE_NOOP(
        "Message",
        "carries ccdB: this molecule does not grow in ordinary E. coli, only in a "
        "ccdB-resistant strain",
    ),
    # The folder index (core/index.py)
    "index.folder_missing": QT_TRANSLATE_NOOP(
        "Message", "The folder {folder} is not there; the index is left as it is."
    ),
    "index.file_unreadable": QT_TRANSLATE_NOOP(
        "Message", "{file} could not be read and is not in the index ({reason})"
    ),
    "index.no_database": QT_TRANSLATE_NOOP(
        "Message", "The index {file} cannot be opened ({reason})."
    ),
    "index.no_full_text": QT_TRANSLATE_NOOP(
        "Message",
        "This copy of SQLite cannot search text (FTS5 is missing), so a folder cannot be "
        "indexed ({reason}).",
    ),
    # Codon optimisation (core/analysis/codon.py)
    "codon.not_a_cds": QT_TRANSLATE_NOOP(
        "Message", "{feature} is not a CDS, so it has no codons to rewrite."
    ),
    "codon.cds_in_pieces": QT_TRANSLATE_NOOP(
        "Message",
        "{feature} lies in more than one piece; only a coding sequence in one piece can be "
        "rewritten.",
    ),
    "codon.cds_incomplete": QT_TRANSLATE_NOOP(
        "Message",
        "{feature} has an open end (< or >), so its protein is only a part; it cannot be "
        "rewritten.",
    ),
    "codon.cds_offset": QT_TRANSLATE_NOOP(
        "Message",
        "{feature} starts at base {start} of its own span (/codon_start), not at the first; "
        "only a coding sequence that begins with its first codon can be rewritten.",
    ),
    "codon.cds_not_in_threes": QT_TRANSLATE_NOOP(
        "Message", "{feature} is {length} bases long, which is not a whole number of codons."
    ),
    "codon.cds_ambiguous": QT_TRANSLATE_NOOP(
        "Message",
        "{feature} holds bases other than A, C, G and T ({bases}); a codon cannot be chosen "
        "for them.",
    ),
    "codon.code_differs": QT_TRANSLATE_NOOP(
        "Message",
        "{feature} reads with genetic code {code}, {host} with code {host_code}; the two do "
        "not share the same synonymous codons.",
    ),
    "codon.sites_already_there": QT_TRANSLATE_NOOP(
        "Message",
        "{sites} already cut in this coding sequence and still do; rewriting codons does not "
        "take a site away.",
    ),
    "codon.site_introduced": QT_TRANSLATE_NOOP(
        "Message",
        "{enzyme} would cut at {position} in the rewritten {feature} and did not before; "
        "nothing was changed. Please report this.",
    ),
    "codon.protein_changed": QT_TRANSLATE_NOOP(
        "Message",
        "The rewritten {feature} would code for another protein than the original "
        "(first difference at residue {residue}); nothing was changed. Please report this.",
    ),
}


class Message(str):
    """A message for users: the English text, with ``code`` and ``params`` to build it in
    another language. Cannot be changed."""

    code: str
    params: Mapping[str, object]

    def __new__(cls, code: str, /, **params: object) -> Message:
        message = super().__new__(cls, TEMPLATES[code].format(**params))
        object.__setattr__(message, "code", code)
        object.__setattr__(message, "params", MappingProxyType(params))
        return message

    def __setattr__(self, name: str, value: object) -> None:
        raise AttributeError("a Message cannot be changed")

    def __delattr__(self, name: str) -> None:
        raise AttributeError("a Message cannot be changed")

    def __reduce__(self) -> tuple[partial[Message], tuple[()]]:
        # copy and pickle would rebuild a str subclass from its text, which is no code.
        return partial(Message, self.code, **self.params), ()
