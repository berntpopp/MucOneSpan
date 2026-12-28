"""Exact Exon-2 MUC1-fs reading-frame translation and exploratory length metrics.

Translates the spliced Exon-2 coding sequence (``vntr_seq + right_flank[:324]``)
from codon frame 0 at the start of VNTR Repeat 1, stopping strictly before the
Intron-2 splice donor (``GTGAGT`` at ``right_flank[324:330]``).

Reading-frame regimes (100% aligned with ``MucOneUp/analysis/frameshift.py``):
  - ``in_frame`` (``0 mod 3``): wild-type or benign in-frame indel (never MUC1-fs)
  - ``+1_mod3`` (``1 mod 3``): canonical MUC1-fs frame terminating at the Exon-2
    PTC (``TGA`` at ``right_flank[92:95]``) with the 31-aa neopeptide tail
    ``SFYSGAQRHLCQGYHNPSQQEHSILNSQPPL`` (unless truncated earlier by a premature
    stop codon such as Repeat 1 pos 45..47 or a downstream ``+1`` nonsense SNP)
  - ``+2_mod3`` (``2 mod 3``, equivalently ``-1``): non-MUC1-fs frameshift with
    no Exon-2 canonical PTC (``produces_muc1_fs = False``)

Note:
    MUC1-fs amino-acid length and allele repeat-count metrics (Ouahmane et al.
    2026; Vrbacka et al. 2025/2026) are strictly exploratory / research-use only
    and are never used as diagnostic clinical risk cutoffs.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, replace
from itertools import accumulate
from typing import TYPE_CHECKING, Any

from muc_one_span.muc1_fs_summary import (
    EXPLORATORY_PROGNOSIS_NOTE as EXPLORATORY_PROGNOSIS_NOTE,
)
from muc_one_span.muc1_fs_summary import (
    OUAHMANE_EXPLORATORY_CUTOFF_AA as OUAHMANE_EXPLORATORY_CUTOFF_AA,
)
from muc_one_span.muc1_fs_summary import (
    exploratory_stratum_780 as exploratory_stratum_780,
)
from muc_one_span.muc1_fs_summary import (
    ptc_status_from_flags,
    reconcile_cis_indels,
)
from muc_one_span.muc1_fs_summary import (
    reading_frame_shift_label as reading_frame_shift_label,
)
from muc_one_span.muc1_fs_summary import (
    summarize_diploid_frameshift as summarize_diploid_frameshift,
)
from muc_one_span.muc1_fs_summary import (
    summarize_summary_muc1_fs as summarize_summary_muc1_fs,
)

if TYPE_CHECKING:
    from muc_one_span.config import RepeatDictionary

EXON1_EXON2_5P_AA_SHORT = 34  # NM_001204285.2 / ENST00000620103.4 (58 + 44 = 102 bp)
EXON2_3P_LEN_BP = 324  # right_flank[:324], strictly before Intron 2 GTGAGT
EXON2_SPLICE_DONOR = "GTGAGT"
MUC1FS_PTC_OFFSET_BP = 92  # 0-based start of canonical TGA in right_flank
MUC1FS_MIN_RIGHT_FLANK_BP = MUC1FS_PTC_OFFSET_BP + 3  # 95 bp required to reach canonical TGA
MUC1FS_TAIL_AA = "SFYSGAQRHLCQGYHNPSQQEHSILNSQPPL"  # 31 aa (junction + right[2:92])
MUC1FS_TAIL_CORE_AA = "FYSGAQRHLCQGYHNPSQQEHSILNSQPPL"  # 30 aa in right[2:92]
MUC1FS_MOTIF_16AA = "RCHLGPGHQAGPGLHR"

# Standard genetic code (NCBI Table 1; stop = '_' to match MucOneUp.translate).
_TCAG = "TCAG"
_TABLE1 = "FFLLSSSSYY__CC_WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODON_TABLE: dict[str, str] = {
    a + b + c: aa
    for aa, (a, b, c) in zip(
        _TABLE1, ((x, y, z) for x in _TCAG for y in _TCAG for z in _TCAG), strict=True
    )
}


def dna_to_protein(dna: str, *, include_stop: bool = False) -> str:
    """Translate *dna* in frame 0 using the standard genetic code ('_' = stop, 'X' = unknown)."""
    seq = dna.upper()
    out: list[str] = []
    limit = len(seq) - (len(seq) % 3)
    for i in range(0, limit, 3):
        aa = _CODON_TABLE.get(seq[i : i + 3], "X")
        if aa == "_" and not include_stop:
            break
        out.append(aa)
    return "".join(out)


def segment_vntr_unit_bounds(vntr_seq: str, repeat_seqs: set[str], unit_len: int = 60) -> list[int]:
    """Segment a VNTR DNA sequence into repeat-unit boundaries ``[0, ..., len(vntr_seq)]``.

    Uses an exact O(n) backward dynamic program over canonical repeat anchors
    maximizing ``(canonical_units, -gap_count, -total_gap_dev, terminal_ins_bonus)``
    subject to every non-canonical unit having length ``>= unit_len // 2``.
    """
    from bisect import bisect_left

    vntr = vntr_seq.upper()
    n = len(vntr)
    if n == 0:
        return [0]
    if unit_len <= 0 or n < unit_len or not repeat_seqs:
        return [0, n]

    half_unit = max(1, unit_len // 2)
    canon_starts = [i for i in range(n - unit_len + 1) if vntr[i : i + unit_len] in repeat_seqs]
    if not canon_starts:
        return [0, n]
    canon_set = set(canon_starts)

    nodes_set = {0, n}
    for s in canon_starts:
        nodes_set.add(s)
        nodes_set.add(s + unit_len)
    nodes = sorted(nodes_set)

    dp: dict[int, tuple[int, int, int, int]] = {n: (0, 0, 0, 0)}
    choice: dict[int, int] = {}

    for pos in reversed(nodes[:-1]):
        best_score: tuple[int, int, int, int] | None = None
        best_next = -1

        if pos in canon_set and (nxt := pos + unit_len) in dp:
            c_units, c_gaps, c_dev, c_bonus = dp[nxt]
            best_score, best_next = (c_units + 1, c_gaps, c_dev, c_bonus), nxt

        ins_bonus = 1 if pos in canon_set else 0
        idx = bisect_left(canon_starts, pos + half_unit)
        stop_pos: int | None = None
        while idx < len(canon_starts):
            j = canon_starts[idx]
            if stop_pos is not None and j >= stop_pos:
                break
            if j in dp and (j + unit_len) in dp:
                if stop_pos is None:
                    stop_pos = j + unit_len + half_unit
                gap_len = j - pos
                dev = abs(gap_len - max(1, round(gap_len / unit_len)) * unit_len)
                c_units, c_gaps, c_dev, c_bonus = dp[j]
                cand = (c_units, c_gaps - 1, c_dev - dev, c_bonus + ins_bonus)
                if best_score is None or cand > best_score:
                    best_score, best_next = cand, j
            idx += 1

        if n - pos >= half_unit and stop_pos is None:
            gap_len = n - pos
            dev = abs(gap_len - max(1, round(gap_len / unit_len)) * unit_len)
            cand = (0, -1, -dev, ins_bonus)
            if best_score is None or cand > best_score:
                best_score, best_next = cand, n

        if best_score is not None:
            dp[pos], choice[pos] = best_score, best_next

    if 0 not in choice:
        return [0, n]
    bounds = [0]
    pos = 0
    while pos < n:
        pos = choice[pos]
        bounds.append(pos)
    return bounds


def _closest_canonical_repeat(mut_unit: str, repeats_dict: Mapping[str, str]) -> str:
    """Infer the closest canonical repeat to ``mut_unit`` by split-match + LCP/LCS."""
    best_key = (-1, -1, -1)
    best_seq = ""
    m_len = len(mut_unit)
    for sym in sorted(repeats_dict):
        cand = repeats_dict[sym].upper()
        c_len = len(cand)
        limit = min(m_len, c_len)
        lcp = 0
        while lcp < limit and mut_unit[lcp] == cand[lcp]:
            lcp += 1
        lcs = 0
        rem = limit - lcp
        while lcs < rem and mut_unit[m_len - 1 - lcs] == cand[c_len - 1 - lcs]:
            lcs += 1
        pfx_eq = [0] * (limit + 1)
        for k in range(limit):
            pfx_eq[k + 1] = pfx_eq[k] + (mut_unit[k] == cand[k])
        sfx_eq = 0
        best_split = pfx_eq[limit]
        for k in range(limit - 1, -1, -1):
            sfx_eq += mut_unit[m_len - (limit - k)] == cand[c_len - (limit - k)]
            if (total := pfx_eq[k] + sfx_eq) > best_split:
                best_split = total
        score = (best_split, lcp + lcs, lcp)
        if score > best_key:
            best_key, best_seq = score, cand
    return best_seq


def _count_motif_matches(
    seq: str, motif: str = MUC1FS_MOTIF_16AA, threshold: float = 0.8
) -> tuple[int, int | None]:
    """Return ``(match_count, first_match_index)`` for sliding-window motif hits."""
    m_len = len(motif)
    if len(seq) < m_len:
        return 0, None
    count = 0
    first_idx: int | None = None
    min_matches = int(threshold * m_len + 1e-9)
    if min_matches / m_len < threshold:
        min_matches += 1
    for i in range(len(seq) - m_len + 1):
        sub = seq[i : i + m_len]
        if sum(1 for a, b in zip(sub, motif, strict=True) if a == b) >= min_matches:
            if first_idx is None:
                first_idx = i
            count += 1
    return count, first_idx


def _resolve_frameshift_origin(
    vntr: str,
    repeat_symbols: Sequence[str] | None,
    repeat_lengths: Sequence[int] | None,
    repeats_dict: Mapping[str, str] | None,
    mutated_repeat_index: int | None,
    prot_to_stop: str,
    produces_muc1_fs: bool,
    reading_frame_shift: str,
) -> tuple[int, int | None, int | None]:
    """Determine ``(total_vntr_units, frameshift_repeat_index, frameshift_start_aa)``."""
    unit_bounds: list[int] | None = None
    symbols: list[str] | None = list(repeat_symbols) if repeat_symbols is not None else None

    if repeat_lengths is not None and sum(repeat_lengths) == len(vntr):
        total_units = len(repeat_lengths)
        unit_bounds = [0, *accumulate(int(ln) for ln in repeat_lengths)]
        if symbols is not None and len(symbols) != total_units:
            symbols = None
    else:
        repeat_seqs = {s.upper() for s in repeats_dict.values()} if repeats_dict else set()
        unit_lens = {len(s) for s in repeat_seqs}
        if repeats_dict and len(unit_lens) == 1:
            unit_bounds = segment_vntr_unit_bounds(vntr, repeat_seqs, unit_len=unit_lens.pop())
            seq_to_sym = {s.upper(): k for k, s in repeats_dict.items()}
            symbols = [
                seq_to_sym.get(vntr[unit_bounds[i] : unit_bounds[i + 1]], "")
                for i in range(len(unit_bounds) - 1)
            ]
            total_units = len(symbols)
        else:
            total_units = round(len(vntr) / 60) if len(vntr) >= 60 else (1 if vntr else 0)

    if reading_frame_shift == "in_frame":
        return total_units, None, None

    fs_rep_idx: int | None = mutated_repeat_index
    fs_bp_start: int | None = None
    fs_unit_len: int | None = None
    fs_symbol = ""

    if unit_bounds is not None and len(unit_bounds) - 1 == total_units:
        if fs_rep_idx is not None and 1 <= fs_rep_idx <= total_units:
            fs_bp_start = unit_bounds[fs_rep_idx - 1]
            fs_unit_len = unit_bounds[fs_rep_idx] - fs_bp_start
            fs_symbol = symbols[fs_rep_idx - 1] if symbols else ""
        else:
            # Track the last entry into target_frame (without breaking early) so
            # compound alleles that transiently shift, return to frame 0, and
            # re-enter target_frame anchor downstream_frameshifted_repeats and
            # muc1_fs_vntr_aa on the continuous terminal segment reaching Exon 2.
            target_frame = 1 if reading_frame_shift == "+1_mod3" else 2
            cum_frame = 0
            for idx in range(total_units):
                start_bp = unit_bounds[idx]
                u_len = unit_bounds[idx + 1] - start_bp
                next_frame = (cum_frame + u_len) % 3
                if cum_frame != target_frame and next_frame == target_frame:
                    fs_rep_idx = idx + 1
                    fs_bp_start = start_bp
                    fs_unit_len = u_len
                    fs_symbol = symbols[idx] if symbols else ""
                cum_frame = next_frame

    fs_start_aa: int | None = None
    if fs_bp_start is not None and fs_unit_len is not None:
        phase_shift = (3 - (fs_bp_start % 3)) % 3
        base_aa = (fs_bp_start + phase_shift) // 3
        wt_unit = repeats_dict.get(fs_symbol, "").upper() if (repeats_dict and fs_symbol) else ""
        if not wt_unit and repeats_dict:
            wt_unit = _closest_canonical_repeat(
                vntr[fs_bp_start : fs_bp_start + fs_unit_len], repeats_dict
            )
        if wt_unit:
            wt_aa = dna_to_protein(wt_unit[phase_shift:], include_stop=True)
            mut_end = min(len(vntr), fs_bp_start + max(fs_unit_len, len(wt_unit)) + 2)
            mut_aa = dna_to_protein(vntr[fs_bp_start + phase_shift : mut_end], include_stop=True)
            div = 0
            limit_aa = min(len(wt_aa), len(mut_aa), max(0, fs_unit_len - phase_shift) // 3)
            while div < limit_aa and wt_aa[div] == mut_aa[div]:
                div += 1
            fs_start_aa = base_aa + div
        else:
            fs_start_aa = base_aa + (fs_unit_len // 3) if fs_unit_len > 60 else base_aa
    elif fs_rep_idx is not None:
        fs_start_aa = min(len(vntr) // 3, fs_rep_idx * 20)
    elif produces_muc1_fs:
        _, first_motif = _count_motif_matches(prot_to_stop)
        if first_motif is not None:
            fs_start_aa = max(0, first_motif - 2)
            fs_rep_idx = max(1, min(total_units, fs_start_aa // 20))
        else:
            fs_start_aa = len(vntr) // 3
            fs_rep_idx = total_units if total_units > 0 else None

    return total_units, fs_rep_idx, fs_start_aa


@dataclass(frozen=True)
class Exon2FrameshiftResult:
    """Deterministic Exon-2 MUC1-fs translation analysis for a single haplotype."""

    reading_frame_shift: str  # "in_frame", "+1_mod3", or "+2_mod3"
    produces_muc1_fs: bool
    ptc_in_exon2: bool
    ptc_offset_post_vntr_bp: int | None
    premature_stop_before_canonical_ptc: bool
    has_canonical_muc1_fs_tail: bool
    frameshift_repeat_index: int | None
    downstream_frameshifted_repeats: int
    total_vntr_units: int
    total_vntr_aa: int
    muc1_fs_vntr_aa: int
    post_vntr_fs_tail_aa: int
    muc1_fs_translated_aa: int
    total_mutant_protein_aa: int | None
    fs_peptide_tail: str
    muc1_fs_repeat_count: int
    ptc_status: str = "no_ptc_in_exon2"
    compound_muc1_fs: bool = False
    compound_frameshift_review: bool = False
    cis_indel_count: int = 0
    cis_net_indel_bp: int = 0
    cis_frame_concordant: bool = True
    exploratory_research_use_only: bool = True
    exploratory_note: str = EXPLORATORY_PROGNOSIS_NOTE

    def to_dict(self) -> dict[str, Any]:
        """Serialize to a JSON-compatible dictionary."""
        return asdict(self)


def analyze_exon2_frameshift(
    vntr_seq: str,
    right_flank: str,
    *,
    repeat_symbols: Sequence[str] | None = None,
    repeat_lengths: Sequence[int] | None = None,
    repeats_dict: Mapping[str, str] | None = None,
    mutated_repeat_index: int | None = None,
) -> Exon2FrameshiftResult:
    """Analyze spliced Exon-2 translation (``vntr_seq + right_flank[:324]``) from frame 0."""
    vntr = vntr_seq.upper()
    right = right_flank.upper()
    reading_frame_shift = reading_frame_shift_label(len(vntr))

    stop_idx = -1
    ptc_in_exon2 = False
    prot_to_stop = ""
    ptc_offset_post_vntr_bp: int | None = None
    premature_stop_before_canonical_ptc = False
    has_canonical_muc1_fs_tail = False
    ptc_status = "unassessable_short_right_flank"
    if len(right) >= MUC1FS_MIN_RIGHT_FLANK_BP:
        prot_full = dna_to_protein(vntr + right[:EXON2_3P_LEN_BP], include_stop=True)
        stop_idx = prot_full.find("_")
        ptc_in_exon2 = stop_idx != -1
        prot_to_stop = prot_full[:stop_idx] if ptc_in_exon2 else prot_full
        ptc_offset_post_vntr_bp = (stop_idx * 3) - len(vntr) if ptc_in_exon2 else None
        premature_stop_before_canonical_ptc = (
            ptc_offset_post_vntr_bp is not None and ptc_offset_post_vntr_bp < MUC1FS_PTC_OFFSET_BP
        )
        has_canonical_muc1_fs_tail = (
            reading_frame_shift == "+1_mod3"
            and ptc_offset_post_vntr_bp == MUC1FS_PTC_OFFSET_BP
            and prot_to_stop.endswith(MUC1FS_TAIL_CORE_AA)
        )
        ptc_status = ptc_status_from_flags(
            has_tail=has_canonical_muc1_fs_tail,
            premature=premature_stop_before_canonical_ptc,
            ptc_in_exon2=ptc_in_exon2,
        )
    produces_muc1_fs = has_canonical_muc1_fs_tail

    total_vntr_units, fs_rep_idx, fs_start_aa = _resolve_frameshift_origin(
        vntr,
        repeat_symbols,
        repeat_lengths,
        repeats_dict,
        mutated_repeat_index,
        prot_to_stop,
        produces_muc1_fs,
        reading_frame_shift,
    )

    total_vntr_aa = len(vntr) // 3
    downstream_repeats = (
        max(0, total_vntr_units - fs_rep_idx)
        if (fs_rep_idx is not None and reading_frame_shift != "in_frame")
        else 0
    )
    if produces_muc1_fs and stop_idx != -1:
        start_aa = fs_start_aa if fs_start_aa is not None else total_vntr_aa
        muc1_fs_vntr_aa = max(0, total_vntr_aa - start_aa)
        post_vntr_fs_tail_aa = max(0, stop_idx - total_vntr_aa)
        muc1_fs_translated_aa = max(0, stop_idx - start_aa)
        total_mutant_protein_aa: int | None = EXON1_EXON2_5P_AA_SHORT + len(prot_to_stop)
        fs_peptide_tail = prot_to_stop[-len(MUC1FS_TAIL_AA) :]
        muc1_fs_repeat_count, _ = _count_motif_matches(prot_to_stop)
    else:
        muc1_fs_vntr_aa = 0
        post_vntr_fs_tail_aa = 0
        muc1_fs_translated_aa = 0
        total_mutant_protein_aa = None
        fs_peptide_tail = ""
        muc1_fs_repeat_count = 0

    return Exon2FrameshiftResult(
        reading_frame_shift=reading_frame_shift,
        produces_muc1_fs=produces_muc1_fs,
        ptc_in_exon2=ptc_in_exon2,
        ptc_offset_post_vntr_bp=ptc_offset_post_vntr_bp,
        premature_stop_before_canonical_ptc=premature_stop_before_canonical_ptc,
        has_canonical_muc1_fs_tail=has_canonical_muc1_fs_tail,
        frameshift_repeat_index=fs_rep_idx,
        downstream_frameshifted_repeats=downstream_repeats,
        total_vntr_units=total_vntr_units,
        total_vntr_aa=total_vntr_aa,
        muc1_fs_vntr_aa=muc1_fs_vntr_aa,
        post_vntr_fs_tail_aa=post_vntr_fs_tail_aa,
        muc1_fs_translated_aa=muc1_fs_translated_aa,
        total_mutant_protein_aa=total_mutant_protein_aa,
        fs_peptide_tail=fs_peptide_tail,
        muc1_fs_repeat_count=muc1_fs_repeat_count,
        ptc_status=ptc_status,
    )


def analyze_classified_allele(
    sequence: str,
    classification: Mapping[str, Any],
    repeat_dict: RepeatDictionary,
) -> Exon2FrameshiftResult:
    """Run Exon-2 MUC1-fs translation and cis-indel reconciliation on a classified VNTR."""
    repeats = classification.get("repeats") or []
    repeat_lengths: list[int] | None = None
    repeat_symbols: list[str] | None = None
    if repeats and all("start" in r and "end" in r for r in repeats):
        lengths = [int(r["end"]) - int(r["start"]) for r in repeats]
        if sum(lengths) == len(sequence):
            repeat_lengths = lengths
            repeat_symbols = [
                str(r.get("parent_repeat") or r.get("closest_match") or r.get("type") or "")
                for r in repeats
            ]

    mutations = [m for m in classification.get("mutations_detected", []) if isinstance(m, Mapping)]
    fs_muts = [m for m in mutations if m.get("frameshift")]
    mutated_idx = (
        int(fs_muts[0]["repeat_index"])
        if len(fs_muts) == 1 and isinstance(fs_muts[0].get("repeat_index"), int)
        else None
    )
    base = analyze_exon2_frameshift(
        sequence,
        repeat_dict.flanking_right,
        repeat_symbols=repeat_symbols,
        repeat_lengths=repeat_lengths,
        repeats_dict=repeat_dict.repeats,
        mutated_repeat_index=mutated_idx,
    )
    cis = reconcile_cis_indels(
        mutations,
        reading_frame_shift=base.reading_frame_shift,
        produces_muc1_fs=base.produces_muc1_fs,
    )
    return replace(base, **cis)
