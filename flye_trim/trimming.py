"""Put an aligned assembly into the frame of its reference."""

from __future__ import annotations

from .aligner import Alignment


def in_reference_frame(alignment: Alignment, reference_length: int) -> str:
    """The assembly on the reference's strand, starting at the reference's first base.

    ``alignment.oriented_query`` is already on the reference's strand but starts
    wherever Flye started; the alignment says which query base sits opposite the
    reference's first base, and the sequence is rotated to begin there.  The
    alignment covers the whole query and one full turn of the reference, so the
    rotation loses nothing.
    """
    query = alignment.oriented_query
    target = (-alignment.ref_start) % reference_length
    if target == 0:
        return query
    i = j = 0
    for length, op in alignment.cigar:
        if op in "M=X":
            if j <= target < j + length:
                cut = i + target - j
                return query[cut:] + query[:cut]
            i += length
            j += length
        elif op in "IS":
            i += length
        elif op in "DN":
            if j <= target < j + length:  # the first base is itself missing
                return query[i:] + query[:i]
            j += length
    return query
