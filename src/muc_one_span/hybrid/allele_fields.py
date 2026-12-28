"""Per-allele output contract and sample-level selection status of the hybrid engine.

Every allele record keeps the ladder's allele contract (``length``, ``reads``,
``depth_status`` ...) so the shared gates in ``clinical_gates``/``report`` apply
unchanged, and adds hybrid provenance fields. Any status other than ``resolved``
starts with ``unresolved`` and therefore blocks a negative call
(``clinical_gates.allele_gate_reasons``).
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from typing import Any

import edlib

from muc_one_span.config import RepeatDictionary
from muc_one_span.hybrid.align import cigar_ops
from muc_one_span.hybrid.lengths import LengthModel
from muc_one_span.hybrid.spans import SpanRead
from muc_one_span.settings import HybridSettings

# A sample carries at most two MUC1 alleles (diploid autosomal locus): a structural
# domain constant, not a tunable.
PLOIDY = 2
# Split basis -> phase_status. "length" and "linked_sites" are independent haplotype
# evidence; an unconfirmed split leaves the peak unsplit and its status unresolved.
PHASE_STATUS = {
    "length": "phased",
    "linked_sites": "phased",
    "none": "no_informative_heterozygosity",
    "unconfirmed_single_site": "unresolved_single_site",
    "unconfirmed_group_size": "unresolved_group_size",
    "single_event": "phased_single_event",
    "unconfirmed_run_site": "unresolved_run_site",
    "unconfirmed_strand_biased_site": "unresolved_strand_biased_site",
    "unconfirmed_run_minor": "unresolved_run_minor",
}
# A single-event split (Task 15e) separates the reads by their allele at the only
# heterozygous event, so it is read-level haplotype evidence like a linked-site split.
INDEPENDENT_BASES = frozenset({"length", "linked_sites", "single_event"})
# Sample-level selection statuses of the hybrid engine (all but RESOLVED gate).
RESOLVED = "resolved"
MAX_ALLELES = "unresolved_max_alleles"
SINGLE_SITE = "unresolved_single_site"
GROUP_SIZE = "unresolved_group_size"
# Task 15g: an unsplit equal-length peak with a run above the lower safety floor.
RUN_SITE = "unresolved_run_site"
# Task 15i: an unsplit equal-length peak with a column/insertion site refused only for
# strand bias.
BIASED_SITE = "unresolved_strand_biased_site"
# Task 15l: an unsplit peak (any peak count) with a run whose minority length is
# significantly above its expected stutter.
RUN_MINOR = "unresolved_run_minor"
REJECTED_PEAK = "unresolved_rejected_peak"
UNASSIGNED_SPANNING = "unresolved_unassigned_spanning"
# Length-model rejection reason that means "a third allele-like peak" (lengths.py).
MAX_ALLELES_REASON = "max_alleles"
UNCONFIRMED_SPLIT_STATUS = {
    "unconfirmed_single_site": SINGLE_SITE,
    "unconfirmed_group_size": GROUP_SIZE,
    "unconfirmed_run_site": RUN_SITE,
    "unconfirmed_strand_biased_site": BIASED_SITE,
    "unconfirmed_run_minor": RUN_MINOR,
}
# Every selection status other than RESOLVED; each blocks a negative call.
UNRESOLVED_SELECTION_STATUSES = frozenset(
    {MAX_ALLELES, *UNCONFIRMED_SPLIT_STATUS.values(), REJECTED_PEAK, UNASSIGNED_SPANNING}
)
RS4072037_OFFSET_BP = 37
RS4072037_REF_BASE = "G"
RS4072037_ALT_BASE = "A"
RS4072037_ISOFORMS = {"G": "34_aa", "A": "43_aa"}
_RS4072037_MIN_DEPTH = 5
_RS4072037_MIN_SUPPORT_FRAC = 0.7
_FLANK_HP_MAX = 4
_FLANK_MAX_DIVERGENCE = 0.25
_FLANK_MAX_EDITS_FLOOR = 4
_FLANK_CONSENSUS_MAX_READS = 40
_FLANK_PARALLEL_MIN_READS = 32
_PHRED_OFFSET = 33
_GAP = "-"
_PRESERVED_SITE_KEYS = (
    "site",
    "major",
    "minor",
    "af",
    "n",
    "minor_reads",
    "plus_reads",
    "minus_reads",
    "source",
    "share",
    "share_lower_bound",
    "observation",
    "basis",
    "allele",
)


def _flank_str(read: Any, attr: str) -> str:
    val = getattr(read, attr, "")
    return val if isinstance(val, str) else ""


def _flank_int(read: Any, attr: str, default: int = 0) -> int:
    val = getattr(read, attr, default)
    return val if isinstance(val, int) and not isinstance(val, bool) else default


def _hp_len_at(seq: str, pos: int) -> int:
    base, n = seq[pos], len(seq)
    lo, hi = pos, pos + 1
    while lo > 0 and seq[lo - 1] == base:
        lo -= 1
    while hi < n and seq[hi] == base:
        hi += 1
    return hi - lo


def _flank_consensus(span_reads: Sequence[Any], attr: str, *, reverse: bool) -> str:
    items = [
        (str(getattr(r, "name", "")), str(getattr(r, "seq", "")), s.upper())
        for r in span_reads
        if (s := _flank_str(r, attr))
    ]
    if not items:
        return ""
    max_len = max(len(s) for _, _, s in items)
    len_counts = Counter(len(s) for _, _, s in items if len(s) >= 0.8 * max_len)
    modal_len = min(len_counts.items(), key=lambda kv: (-kv[1], -kv[0]))[0]
    items.sort(key=lambda it: (abs(len(it[2]) - modal_len), it[0], it[1], it[2]))
    oriented = [s[::-1] if reverse else s for _, _, s in items[:_FLANK_CONSENSUS_MAX_READS]]
    seed = oriented[0]
    n_seed = len(seed)
    cols: list[Counter[str]] = [Counter() for _ in range(n_seed)]
    ins: dict[int, Counter[str]] = {}
    for q in oriented:
        if len(q) <= n_seed and q == seed[: len(q)]:
            for ti, ch in enumerate(q):
                cols[ti][ch] += 1
            continue
        res = edlib.align(q, seed, mode="SHW", task="path")
        if res["editDistance"] < 0 or not res.get("cigar"):
            continue
        ti = qi = 0
        for length, op in cigar_ops(res["cigar"]):
            if op in ("=", "X"):
                for k in range(length):
                    if ti + k < n_seed:
                        cols[ti + k][q[qi + k]] += 1
                ti, qi = ti + length, qi + length
            elif op == "I":
                ins.setdefault(ti, Counter())[q[qi : qi + length]] += 1
                qi += length
            else:
                for k in range(length):
                    if ti + k < n_seed:
                        cols[ti + k][_GAP] += 1
                ti += length
    out: list[str] = []
    for ti in range(n_seed + 1):
        ic = ins.get(ti)
        if ic:
            seq_ins, cnt_ins = ic.most_common(1)[0]
            cov = sum(cols[ti].values()) if ti < n_seed else len(oriented)
            if cnt_ins > cov / 2:
                out.append(seq_ins)
        if ti < n_seed:
            base = cols[ti].most_common(1)[0][0] if cols[ti] else seed[ti]
            if base != _GAP:
                out.append(base)
    ref = "".join(out)
    return ref[::-1] if reverse else ref


def flank_references(
    span_reads: Sequence[Any], ref_left: str = "", ref_right: str = ""
) -> tuple[str, str]:
    """Reference flank sequences (left 5'->3' ending at motif 1, right starting at motif 9)."""
    left = (
        ref_left.upper() if ref_left else _flank_consensus(span_reads, "left_flank", reverse=True)
    )
    right = (
        ref_right.upper()
        if ref_right
        else _flank_consensus(span_reads, "right_flank", reverse=False)
    )
    return left, right


def project_flank_side(
    seq: str, qual: str, ref_oriented: str, kind: str, allowed: set[int], *, reverse: bool
) -> tuple[dict[tuple[str, int], str], dict[tuple[str, int], int]]:
    """Align one read's flank slice onto ``ref_oriented`` from the VNTR boundary outward."""
    if not seq or not ref_oriented or not allowed:
        return {}, {}
    oriented = seq[::-1] if reverse else seq
    q_oriented = (qual[::-1] if reverse else qual) if len(qual) == len(seq) else ""
    row: dict[tuple[str, int], str] = {}
    qrow: dict[tuple[str, int], int] = {}
    if len(oriented) <= len(ref_oriented) and oriented == ref_oriented[: len(oriented)]:
        for pos in range(1, len(oriented) + 1):
            if pos in allowed:
                row[(kind, pos)] = oriented[pos - 1]
                if q_oriented and (ph := ord(q_oriented[pos - 1]) - _PHRED_OFFSET) >= 0:
                    qrow[(kind, pos)] = ph
        return row, qrow
    res = edlib.align(oriented, ref_oriented, mode="SHW", task="path")
    max_edits = max(_FLANK_MAX_EDITS_FLOOR, round(_FLANK_MAX_DIVERGENCE * len(oriented)))
    if res["editDistance"] < 0 or res["editDistance"] > max_edits or not res.get("cigar"):
        return {}, {}
    ti = qi = 0
    for length, op in cigar_ops(res["cigar"]):
        if op in ("=", "X"):
            for k in range(length):
                if (pos := ti + k + 1) in allowed:
                    row[(kind, pos)] = oriented[qi + k]
                    if q_oriented and (ph := ord(q_oriented[qi + k]) - _PHRED_OFFSET) >= 0:
                        qrow[(kind, pos)] = ph
            ti, qi = ti + length, qi + length
        elif op == "I":
            qi += length
        else:
            for k in range(length):
                if (pos := ti + k + 1) in allowed:
                    row[(kind, pos)] = _GAP
            ti += length
    return row, qrow


def _project_flank_pair(
    args: tuple[str, str, str, str, str, str, set[int], set[int]],
) -> tuple[dict[tuple[str, int], str], dict[tuple[str, int], int]]:
    lf, lfq, rf, rfq, ref_l_rev, ref_r, allow_l, allow_r = args
    rl, ql = project_flank_side(lf, lfq, ref_l_rev, "flank_left", allow_l, reverse=True)
    rr, qr = project_flank_side(rf, rfq, ref_r, "flank_right", allow_r, reverse=False)
    if rr:
        rl.update(rr)
    if qr:
        ql.update(qr)
    return rl, ql


def project_flank_features(
    span_reads: Sequence[Any],
    *,
    wanted: set[tuple[str, int]] | None = None,
    flank_refs: tuple[str, str] | None = None,
    threads: int = 1,
) -> tuple[list[dict[tuple[str, int], str]], list[dict[tuple[str, int], int]]]:
    """Per-read non-homopolymer flanking column alleles and Phred scores."""
    if not span_reads:
        return [], []
    if not any(_flank_str(r, "left_flank") or _flank_str(r, "right_flank") for r in span_reads):
        return [{} for _ in span_reads], [{} for _ in span_reads]
    ref_l, ref_r = flank_refs if flank_refs is not None else flank_references(span_reads)
    ref_l_rev = ref_l[::-1]
    allow_l = {i + 1 for i in range(len(ref_l_rev)) if _hp_len_at(ref_l_rev, i) < _FLANK_HP_MAX}
    allow_r = {i + 1 for i in range(len(ref_r)) if _hp_len_at(ref_r, i) < _FLANK_HP_MAX}
    if wanted is not None:
        allow_l &= {pos for kind, pos in wanted if kind == "flank_left"}
        allow_r &= {pos for kind, pos in wanted if kind == "flank_right"}
    tasks = [
        (
            _flank_str(r, "left_flank").upper(),
            _flank_str(r, "left_flank_qual"),
            _flank_str(r, "right_flank").upper(),
            _flank_str(r, "right_flank_qual"),
            ref_l_rev,
            ref_r,
            allow_l,
            allow_r,
        )
        for r in span_reads
    ]
    if threads > 1 and len(tasks) >= _FLANK_PARALLEL_MIN_READS:
        chunk = max(1, min(32, len(tasks) // (threads * 2) or 1))
        with ThreadPoolExecutor(max_workers=threads) as pool:
            res = list(pool.map(_project_flank_pair, tasks, chunksize=chunk))
    else:
        res = [_project_flank_pair(t) for t in tasks]
    return [r[0] for r in res], [r[1] for r in res]


def extract_rs4072037_info(
    members: Sequence[Any],
    rd: RepeatDictionary,
    *,
    assay: str,
    primer_guard_bp: int,
) -> dict[str, Any]:
    """Call phased rs4072037 (-37 bp upstream of motif 1) and exploratory N-terminal isoform.

    Never fabricates a call when ``-37 bp`` falls inside an amplicon primer guard: if
    reads physically covered ``-37 bp`` (``raw_left_flank_len >= 37``) only inside the
    masked primer zone (``len(left_flank) < 37``), returns ``unassessable_primer_overlap``.
    """
    if (
        len(rd.flanking_left) < RS4072037_OFFSET_BP
        or rd.flanking_left[-RS4072037_OFFSET_BP].upper() != RS4072037_REF_BASE
    ):
        return {
            "rs4072037_allele": None,
            "predicted_n_terminal_isoform": None,
            "status": "unassessable_not_covered",
            "depth": 0,
            "alt_support": 0,
            "exploratory_research_use_only": True,
        }
    covered_reads = [m for m in members if len(_flank_str(m, "left_flank")) >= RS4072037_OFFSET_BP]
    primer_overlapped = (
        assay == "amplicon"
        and primer_guard_bp > 0
        and any(
            _flank_int(m, "raw_left_flank_len") >= RS4072037_OFFSET_BP
            and len(_flank_str(m, "left_flank")) < RS4072037_OFFSET_BP
            for m in members
        )
    )
    calls: list[str] = []
    if covered_reads:
        max_lf = max(len(_flank_str(m, "left_flank")) for m in covered_reads)
        ref_len = min(len(rd.flanking_left), max(80, max_lf + 16))
        ref_rev = rd.flanking_left[-ref_len:].upper()[::-1]
        allowed = {RS4072037_OFFSET_BP}
        key = ("flank_left", RS4072037_OFFSET_BP)
        for m in covered_reads:
            lf = _flank_str(m, "left_flank").upper()
            lf_q = _flank_str(m, "left_flank_qual")
            row, _ = project_flank_side(lf, lf_q, ref_rev, "flank_left", allowed, reverse=True)
            base = row.get(key)
            if base:
                calls.append(base)
    depth = len(calls)
    a_count = sum(1 for b in calls if b == RS4072037_ALT_BASE)
    g_count = sum(1 for b in calls if b == RS4072037_REF_BASE)
    if depth < _RS4072037_MIN_DEPTH:
        return {
            "rs4072037_allele": None,
            "predicted_n_terminal_isoform": None,
            "status": (
                "unassessable_primer_overlap" if primer_overlapped else "unassessable_not_covered"
            ),
            "depth": depth,
            "alt_support": a_count,
            "exploratory_research_use_only": True,
        }
    allele: str | None = None
    if g_count / depth >= _RS4072037_MIN_SUPPORT_FRAC and g_count > a_count:
        allele = RS4072037_REF_BASE
    elif a_count / depth >= _RS4072037_MIN_SUPPORT_FRAC and a_count > g_count:
        allele = RS4072037_ALT_BASE
    return {
        "rs4072037_allele": allele,
        "predicted_n_terminal_isoform": RS4072037_ISOFORMS[allele] if allele else None,
        "status": "assessed" if allele is not None else "unassessable_not_covered",
        "depth": depth,
        "alt_support": a_count,
        "exploratory_research_use_only": True,
    }


def located_site(candidate: dict[str, Any], unit_bp: int) -> dict[str, Any]:
    """Structured record of an unresolved heterozygous site, preserving strand counts."""
    site = candidate.get("site")
    if isinstance(site, tuple) and len(site) == 2:
        kind: Any = str(site[0])
        pos: Any = int(site[1])
        if kind in ("flank_left", "flank_right"):
            repeat = candidate.get("repeat")
        else:
            idx = pos - 1 if kind == "ins" and pos > 0 else pos
            repeat = idx // unit_bp + 1
    else:
        kind = candidate.get("kind")
        pos = candidate.get("pos")
        repeat = candidate.get("repeat")
    record: dict[str, Any] = {"repeat": repeat}
    if kind is not None:
        record["kind"] = kind
    if pos is not None:
        record["pos"] = pos
    for key in _PRESERVED_SITE_KEYS:
        if key in candidate:
            record[key] = candidate[key]
    return record


def depth_status(spanning: int, h: HybridSettings) -> str:
    """adequate / low / insufficient from the allele's spanning-read count."""
    if spanning >= h.depth_adequate_spanning:
        return "adequate"
    return "low" if spanning >= h.depth_low_spanning else "insufficient"


def selection_status(
    model: LengthModel,
    split_bases: list[str],
    n_groups: int,
    unassigned_fraction: float,
    h: HybridSettings,
) -> str:
    """Sample-level selection status; any unresolved state blocks a negative call.

    Precedence: more than two allele groups (or a rejected third peak), an unconfirmed
    linked-site split, an unsplit peak with a run above the safety floor
    (``unconfirmed_run_site``), a strand-biased heterozygous-level site
    (``unconfirmed_strand_biased_site``) or a run minority above its expected stutter
    (``unconfirmed_run_minor``), any other gate-relevant rejected length peak
    (including ``smear_ambiguous``), then too many spanning reads assigned to no allele.
    """
    reasons = {r["reason"] for r in model.gate_relevant_rejections}
    if n_groups > PLOIDY or MAX_ALLELES_REASON in reasons:
        return MAX_ALLELES
    for basis, status in UNCONFIRMED_SPLIT_STATUS.items():
        if basis in split_bases:
            return status
    if reasons:
        return REJECTED_PEAK
    if unassigned_fraction > h.max_unassigned_spanning_fraction:
        return UNASSIGNED_SPANNING
    return RESOLVED


def selection_detail(
    model: LengthModel,
    n_groups: int,
    unassigned: int,
    unassigned_fraction: float,
    *,
    unresolved_sites: list[str],
) -> str:
    """Human-readable reason for the selection status (shown next to the gate reason).

    ``unresolved_sites`` locates each heterozygous site that left a peak unsplit
    (``engine.located_site``), so the gate reason names the repeat to inspect.
    """
    rejected = ", ".join(
        f"{r['units']} units ({r['reason']}, {r['support']} reads)"
        for r in model.gate_relevant_rejections
    )
    return (
        f"{n_groups} allele group(s); gate-relevant rejected length peaks: "
        f"{rejected or 'none'}; {unassigned} spanning read(s) assigned to no allele "
        f"({unassigned_fraction:.1%})."
        + (f" Unresolved: {'; '.join(unresolved_sites)}." if unresolved_sites else "")
    )


def allele_info(
    name: str,
    seq: str,
    members: list[SpanRead],
    assigned: int,
    basis: str,
    residual: list[dict[str, Any]],
    status: tuple[str, str],
    unit_bp: int,
    fixed_repeat_count: int,
    h: HybridSettings,
    *,
    concordance: float,
) -> dict[str, Any]:
    """One allele's record; ``status`` is the sample (selection_status, selection_detail).

    ``length`` counts every repeat unit of the motif 1..9 consensus (as the ladder's
    ``length``); ``canonical_repeats`` excludes the reference layout's fixed repeats.

    ``concordance`` (``hybrid.polish.consensus_concordance`` on the final polished
    consensus and the reads that built it) is the hybrid engine's own read-support
    evidence and is reported as ``consensus_concordance_fraction``, alongside a
    ``classification_confidence_status`` marker: the ladder's ``classify.py``
    ``confidence``/``allele_confidence`` (``repeats.json``, the CLI's printed
    ``confidence:`` line, and the report's "Allele confidence" tile) is a
    dictionary-fit heuristic computed identically for both engines and carries no
    hybrid reconstruction evidence, so it does not apply here.
    """
    units = round(len(seq) / unit_bp)
    depth = depth_status(len(members), h)
    selection, detail = status
    return {
        "engine": "hybrid",
        "length": units,
        "canonical_repeats": units - fixed_repeat_count,
        "fixed_repeat_count": fixed_repeat_count,
        "reference_length": units,
        "length_status": "consistent_with_consensus_contig",
        "length_basis": "spanning_peak",
        "consensus_basis": "poa",
        "reads": len(members),
        "spanning_reads": len(members),
        "assigned_reads": assigned,
        "depth_status": depth,
        "depth_basis": "spanning_reads",
        "depth_threshold": h.depth_adequate_spanning,
        "selection_status": selection,
        "secondary_mode_fraction": None,
        "selection_detail": detail,
        "split_basis": basis,
        "phase_status": PHASE_STATUS[basis],
        "independent_haplotype_evidence": basis in INDEPENDENT_BASES,
        "residual_sites": residual,
        "heterozygous_sites": residual,
        "variant_filter": None,
        "allele_genotype_status": (
            "residual_heterogeneity" if residual else "not_applicable_read_consensus"
        ),
        "reconstruction_status": (
            "complete_segmentation" if depth == "adequate" else "read_consensus_low_depth"
        ),
        "sequence_source": f"hybrid:{name}",
        "contig_name": f"hybrid_{name}",
        "vcf_path": None,
        "consensus_concordance_fraction": concordance,
        "classification_confidence_status": "not_applicable_dictionary_fit_heuristic",
    }


def single_group_fields(
    allele_1: dict[str, Any], selection: str, residual_any: bool
) -> dict[str, Any]:
    """Allele-level fields of a sample whose reads formed one allele group.

    The group is a resolved homozygote only when the selection is ``resolved`` and no
    allele has residual heterogeneity. ``allele_2`` is then reported as a duplicate of
    ``allele_1`` with independent haplotype evidence; otherwise the duplicate carries
    none and identity and multiplicity stay ``unresolved``, so the reconstruction gate
    blocks a negative call even if the selection status were resolved.
    """
    homozygous = selection == RESOLVED and not residual_any
    status = "resolved" if homozygous else "unresolved"
    return {
        "allele_1": allele_1,
        "allele_2": {
            **allele_1,
            "candidate_duplicate_of": "allele_1",
            "reconstruction_status": "not_separately_resolved",
            "independent_haplotype_evidence": homozygous,
        },
        "sequence_identity_status": status,
        "homozygous": homozygous,
        "same_length": True,
        "allele_multiplicity_status": status,
    }
