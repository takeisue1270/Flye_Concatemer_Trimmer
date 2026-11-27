"""Align a Flye assembly against a reference map, end to end.

The alignment is a *global* one: it consumes the whole query and exactly one
full turn of the reference, starting at an arbitrary offset.  For a circular
reference the alignment may therefore run past the end of the sequence and wrap
around.  The module picks the strand and a few candidate rotations by k-mer
seeding, runs a banded affine-gap (Gotoh) global alignment for each, and keeps
the best-scoring one.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass

import numpy as np

MATCH = 1
MISMATCH = -2
GAP_OPEN = -8
GAP_EXTEND = -1

SEED_K = 21
SEED_STRIDE = 7
SEED_MAX_REPEAT = 8  # ignore k-mers that occur more often than this
SEED_CANDIDATES = 3  # rotations to score before picking one

DEFAULT_BAND = 128

_NEG = -(10**8)
_COMPLEMENT = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")

_FROM_M, _FROM_IX, _FROM_IY = 0, 1, 2
_IX_EXTEND_BIT = 1 << 2
_IY_EXTEND_BIT = 1 << 3


class AlignmentError(ValueError):
    pass


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


@dataclass
class Alignment:
    reverse: bool
    ref_start: int  # 0-based offset into the reference where the alignment starts
    cigar: list[tuple[int, str]]
    oriented_query: str  # the query in reference orientation
    score: int
    matches: int
    mismatches: int
    inserted: int  # query bases absent from the reference
    deleted: int  # reference bases absent from the query
    seed_hits: int

    @property
    def identity(self) -> float:
        aligned = self.matches + self.mismatches + self.inserted + self.deleted
        return self.matches / aligned if aligned else 0.0


@dataclass(frozen=True)
class Difference:
    """One place where the query departs from the reference.

    Coordinates are 0-based and in the *map's own* frame, not the rotated one
    the alignment was computed in, so they can be compared with the feature
    ranges of the map.  ``ref_end`` is exclusive and equals ``ref_start`` for
    an insertion, which sits between two reference bases.
    """

    kind: str  # "mismatch", "deletion" (missing from the query) or "insertion"
    ref_start: int
    ref_end: int
    length: int  # bases changed; query bases for an insertion
    query_start: int  # 0-based into Alignment.oriented_query


def _walk_cigar(reference: str, query: str, cigar: list[tuple[int, str]]):
    """Differences in the coordinates of the (rotated) reference given."""
    diffs: list[Difference] = []
    i = j = 0
    for length, op in cigar:
        if op in "M=X":
            run = 0
            for offset in range(length):
                if reference[j + offset] == query[i + offset]:
                    if run:
                        diffs.append(
                            Difference(
                                "mismatch",
                                j + offset - run,
                                j + offset,
                                run,
                                i + offset - run,
                            )
                        )
                        run = 0
                else:
                    run += 1
            if run:
                diffs.append(
                    Difference(
                        "mismatch", j + length - run, j + length, run, i + length - run
                    )
                )
            i += length
            j += length
        elif op in "IS":
            diffs.append(Difference("insertion", j, j, length, i))
            i += length
        elif op in "DN":
            diffs.append(Difference("deletion", j, j + length, length, i))
            j += length
    return diffs


def differences(reference: str, alignment: Alignment) -> list[Difference]:
    """Every mismatch, insertion and deletion of ``alignment``, unrotated.

    The alignment is computed against the reference rotated to
    ``alignment.ref_start``, so a difference near the end of the alignment can
    sit before the origin of the map, and one long deletion can straddle it.
    Such a difference is split into the pieces on either side of the origin.
    """
    reference = reference.upper()
    n = len(reference)
    if not n:
        return []
    offset = alignment.ref_start % n
    rotated = reference[offset:] + reference[:offset] if offset else reference
    out: list[Difference] = []
    for diff in _walk_cigar(rotated, alignment.oriented_query, alignment.cigar):
        start = (diff.ref_start + offset) % n
        if diff.kind == "insertion":
            out.append(
                Difference("insertion", start, start, diff.length, diff.query_start)
            )
            continue
        remaining = diff.ref_end - diff.ref_start
        query_at = diff.query_start
        while remaining > 0:
            take = min(remaining, n - start)
            out.append(Difference(diff.kind, start, start + take, take, query_at))
            if diff.kind == "mismatch":
                query_at += take
            remaining -= take
            start = 0
    out.sort(key=lambda item: (item.ref_start, item.kind))
    return out


def _seed_offsets(
    reference: str, query: str, circular: bool
) -> list[tuple[int, int]]:
    """Candidate rotations for one strand, most strongly supported first."""
    n = len(reference)
    if n < SEED_K or len(query) < SEED_K:
        return []
    scan = reference + reference[: SEED_K - 1] if circular else reference
    index: dict[str, list[int]] = {}
    for pos in range(len(scan) - SEED_K + 1):
        index.setdefault(scan[pos : pos + SEED_K], []).append(pos)

    votes: Counter[int] = Counter()
    for qpos in range(0, len(query) - SEED_K + 1, SEED_STRIDE):
        hits = index.get(query[qpos : qpos + SEED_K])
        if not hits or len(hits) > SEED_MAX_REPEAT:
            continue
        for refpos in hits:
            offset = (refpos - qpos) % n if circular else max(0, refpos - qpos)
            votes[offset] += 1
    return votes.most_common(SEED_CANDIDATES)


def _banded_global(
    reference: str, query: str, base_band: int
) -> tuple[list[tuple[int, str]], int, bool]:
    """Global affine alignment of ``query`` against ``reference``.

    Returns (cigar, score, band_was_hit).  Both sequences are consumed in
    full, so the CIGAR always spans ``len(reference)`` reference bases.
    """
    n, m = len(reference), len(query)
    ref_arr = np.frombuffer(reference.encode("ascii"), dtype=np.uint8)
    query_arr = np.frombuffer(query.encode("ascii"), dtype=np.uint8)

    left = base_band + max(0, m - n)
    right = base_band + max(0, n - m)
    width = min(left + right + 1, n + 1)
    columns = np.arange(n + 1, dtype=np.int32)

    def band(i: int) -> tuple[int, int]:
        return max(0, i - left), min(n, i + right)

    traceback = np.zeros((m + 1, width), dtype=np.uint8)

    lo, hi = band(0)
    prev_m = np.full(n + 1, _NEG, dtype=np.int32)
    prev_ix = np.full(n + 1, _NEG, dtype=np.int32)
    prev_iy = np.full(n + 1, _NEG, dtype=np.int32)
    prev_m[0] = 0
    prev_iy[1 : hi + 1] = GAP_OPEN + GAP_EXTEND * columns[1 : hi + 1]

    for i in range(1, m + 1):
        lo, hi = band(i)
        base = query_arr[i - 1]

        cur_m = np.full(n + 1, _NEG, dtype=np.int32)
        flags = np.zeros(hi - lo + 1, dtype=np.uint8)
        start = max(lo, 1)
        if start <= hi:
            diag_m = prev_m[start - 1 : hi]
            diag_ix = prev_ix[start - 1 : hi]
            diag_iy = prev_iy[start - 1 : hi]
            diagonal = np.maximum(np.maximum(diag_m, diag_ix), diag_iy)
            scores = np.where(ref_arr[start - 1 : hi] == base, MATCH, MISMATCH)
            cur_m[start : hi + 1] = diagonal + scores
            source = np.where(
                diag_ix == diagonal,
                _FROM_IX,
                np.where(diag_iy == diagonal, _FROM_IY, _FROM_M),
            )
            source = np.where(diag_m == diagonal, _FROM_M, source)
            flags[start - lo :] = source.astype(np.uint8)

        cur_ix = np.full(n + 1, _NEG, dtype=np.int32)
        opened = prev_m[lo : hi + 1] + (GAP_OPEN + GAP_EXTEND)
        extended = prev_ix[lo : hi + 1] + GAP_EXTEND
        cur_ix[lo : hi + 1] = np.maximum(opened, extended)
        flags |= np.where(extended >= opened, _IX_EXTEND_BIT, 0).astype(np.uint8)

        best = np.maximum(cur_m[lo : hi + 1], cur_ix[lo : hi + 1])
        running = np.maximum.accumulate(best - GAP_EXTEND * columns[lo : hi + 1])
        cur_iy = np.full(n + 1, _NEG, dtype=np.int32)
        if hi > lo:
            cur_iy[lo + 1 : hi + 1] = (
                GAP_OPEN + GAP_EXTEND * columns[lo + 1 : hi + 1] + running[:-1]
            )
            extends = cur_iy[lo + 1 : hi + 1] == (cur_iy[lo:hi] + GAP_EXTEND)
            flags[1:] |= np.where(extends, _IY_EXTEND_BIT, 0).astype(np.uint8)

        traceback[i, : hi - lo + 1] = flags
        prev_m, prev_ix, prev_iy = cur_m, cur_ix, cur_iy

    finals = (int(prev_m[n]), int(prev_ix[n]), int(prev_iy[n]))
    state = max(range(3), key=lambda s: finals[s])
    score = finals[state]
    if score <= _NEG // 2:
        raise AlignmentError("no alignment path inside the band")

    cigar, band_hit = _traceback(traceback, band, m, n, state)
    return cigar, score, band_hit


def _traceback(
    traceback: np.ndarray, band, m: int, n: int, state: int
) -> tuple[list[tuple[int, str]], bool]:
    ops: list[str] = []
    i, j = m, n
    band_hit = False
    while i > 0 or j > 0:
        if i == 0:
            ops.append("D")
            j -= 1
            continue
        if j == 0:
            ops.append("I")
            i -= 1
            continue
        lo, hi = band(i)
        if (j == lo and lo > 0) or (j == hi and hi < n):
            band_hit = True
        flags = int(traceback[i, j - lo])
        if state == _FROM_M:
            ops.append("M")
            state = flags & 0x3
            i -= 1
            j -= 1
        elif state == _FROM_IX:
            ops.append("I")
            state = _FROM_IX if flags & _IX_EXTEND_BIT else _FROM_M
            i -= 1
        else:
            ops.append("D")
            state = _FROM_IY if flags & _IY_EXTEND_BIT else _FROM_M
            j -= 1
    ops.reverse()

    cigar: list[tuple[int, str]] = []
    for op in ops:
        if cigar and cigar[-1][1] == op:
            cigar[-1] = (cigar[-1][0] + 1, op)
        else:
            cigar.append((1, op))
    return cigar, band_hit


def _count_cigar(
    reference: str, query: str, cigar: list[tuple[int, str]]
) -> tuple[int, int, int, int]:
    matches = mismatches = inserted = deleted = 0
    i = j = 0
    for length, op in cigar:
        if op == "M":
            for offset in range(length):
                if reference[j + offset] == query[i + offset]:
                    matches += 1
                else:
                    mismatches += 1
            i += length
            j += length
        elif op == "I":
            inserted += length
            i += length
        elif op == "D":
            deleted += length
            j += length
    return matches, mismatches, inserted, deleted


def _align_at(
    reference: str, oriented: str, offset: int, base_band: int
) -> tuple[list[tuple[int, str]], int]:
    rotated = reference[offset:] + reference[:offset] if offset else reference
    band = base_band
    limit = max(len(reference), len(oriented)) * 2
    while True:
        cigar, score, band_hit = _banded_global(rotated, oriented, band)
        if not band_hit or band >= limit:
            return cigar, score
        band *= 4


def align(
    reference: str,
    query: str,
    circular: bool = True,
    base_band: int = DEFAULT_BAND,
) -> Alignment:
    """Align ``query`` to ``reference`` over one full turn of the reference."""
    reference = reference.upper()
    query = query.upper()
    if not reference or not query:
        raise AlignmentError("empty reference or query")

    forward = _seed_offsets(reference, query, circular)
    rc_query = reverse_complement(query)
    backward = _seed_offsets(reference, rc_query, circular)
    forward_hits = forward[0][1] if forward else 0
    backward_hits = backward[0][1] if backward else 0

    reverse = backward_hits > forward_hits
    oriented = rc_query if reverse else query
    candidates = [offset for offset, _ in (backward if reverse else forward)]
    if not circular:
        candidates = [0]
    if not candidates:
        candidates = [0]

    best = None
    for offset in candidates:
        cigar, score = _align_at(reference, oriented, offset, base_band)
        if best is None or score > best[0]:
            best = (score, offset, cigar)

    score, offset, cigar = best
    rotated = reference[offset:] + reference[:offset] if offset else reference
    matches, mismatches, inserted, deleted = _count_cigar(rotated, oriented, cigar)
    return Alignment(
        reverse=reverse,
        ref_start=offset,
        cigar=cigar,
        oriented_query=oriented,
        score=score,
        matches=matches,
        mismatches=mismatches,
        inserted=inserted,
        deleted=deleted,
        seed_hits=max(forward_hits, backward_hits),
    )


REPEAT_PROBE = 32
REPEAT_TOLERANCE = 0.10
REPEAT_SEARCH_FLOOR = 0.90
REPEAT_PROBES = 32
REPEAT_MIN_VOTES = 5
REPEAT_MIN_VOTE_FRACTION = 0.25
REPEAT_MAX_SPREAD = 32


def detect_repeat_unit(query: str, reference_length: int) -> int | None:
    """Return the repeat period of a Flye concatemer, or ``None``.

    Flye closes a circular plasmid as a contig whose end repeats its start --
    sometimes by a few hundred bases, often by a whole second copy of the
    plasmid.  Short probes taken from the head of the contig are looked for
    again further along; the distance between the two is the period.

    Sequencing errors shift that distance by a base or two from probe to
    probe, so the probes are not expected to agree exactly.  What marks a real
    concatemer is that nearly all of them agree *closely*: on this lab's runs
    a tandem contig gets 30-32 votes out of 32 spanning at most 3 bases, while
    a contig that merely failed to assemble gets none at all.  A period is
    accepted when enough probes vote, they all fall within a narrow band, and
    the period is within 10% of the length of the map.
    """
    overlap = len(query) - reference_length
    if reference_length <= REPEAT_PROBE or overlap <= 0:
        return None

    query = query.upper()
    span = min(overlap, 4096)
    step = max(1, span // REPEAT_PROBES)
    floor = max(1, int(reference_length * REPEAT_SEARCH_FLOOR))
    lowest = reference_length * (1 - REPEAT_TOLERANCE)
    highest = reference_length * (1 + REPEAT_TOLERANCE)

    votes: Counter[int] = Counter()
    attempted = 0
    for offset in range(0, span, step):
        probe = query[offset : offset + REPEAT_PROBE]
        if len(probe) < REPEAT_PROBE:
            break
        attempted += 1
        found = query.find(probe, offset + floor)
        if found < 0:
            continue
        period = found - offset
        if lowest <= period <= highest and period < len(query):
            votes[period] += 1

    total = sum(votes.values())
    if total < REPEAT_MIN_VOTES or total < REPEAT_MIN_VOTE_FRACTION * attempted:
        return None
    if max(votes) - min(votes) > REPEAT_MAX_SPREAD:
        return None
    return votes.most_common(1)[0][0]


def format_cigar(cigar: list[tuple[int, str]]) -> str:
    """``[(10, "M"), (2, "D")]`` -> ``"10M2D"``."""
    return "".join(f"{length}{op}" for length, op in cigar)
