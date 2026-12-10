"""Reading and writing sequence files.

Reads GenBank, FASTA, EMBL, SnapGene and ABI chromatograms; writes GenBank and FASTA.
Sanger reads with their chromatograms (or, from FASTQ, their qualities) come from
``read_traces``; alignments are read
and written as FASTA or Clustal by ``read_alignment`` and ``write_alignment``;
``read_alignment`` also reads Clone Manager alignments.
"""

from core.io._biopython import parse_location
from core.io.abif import TraceImport, read_traces
from core.io.alignment import (
    CLONE_MANAGER_ALIGNMENT_SUFFIX,
    AlignmentFormat,
    ReadAlignmentResult,
    alignment_format_for_suffix,
    clustal_text,
    fasta_alignment_text,
    is_alignment_file,
    is_clustal,
    parse_alignment,
    read_alignment,
    readable_alignment_suffixes,
    write_alignment,
)
from core.io.fastq import FASTQ_SUFFIXES
from core.io.formats import (
    FileFormat,
    SequenceFileError,
    UnsupportedFormatError,
    detect_format,
    format_for_suffix,
    readable_formats,
    writable_formats,
)
from core.io.reader import ImportResult, read_file
from core.io.writer import ExportResult, write_file

__all__ = [
    "CLONE_MANAGER_ALIGNMENT_SUFFIX",
    "FASTQ_SUFFIXES",
    "AlignmentFormat",
    "ExportResult",
    "FileFormat",
    "ImportResult",
    "ReadAlignmentResult",
    "SequenceFileError",
    "TraceImport",
    "UnsupportedFormatError",
    "alignment_format_for_suffix",
    "clustal_text",
    "detect_format",
    "fasta_alignment_text",
    "format_for_suffix",
    "is_alignment_file",
    "is_clustal",
    "parse_alignment",
    "parse_location",
    "read_alignment",
    "read_file",
    "read_traces",
    "readable_alignment_suffixes",
    "readable_formats",
    "writable_formats",
    "write_alignment",
    "write_file",
]
