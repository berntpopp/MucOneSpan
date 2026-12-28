"""Read-centric hybrid-engine settings, split out of ``muc_one_span.settings``.

Kept separate so the hybrid engine's large, fast-growing tunable set does not
push ``settings.py`` past the repository's file-size gate. Imports only the
shared validation helpers from ``muc_one_span.settings_validation``; nothing
here imports back from ``muc_one_span.settings``.
"""

from __future__ import annotations

from dataclasses import dataclass

from muc_one_span.settings_validation import (
    _boolean,
    _choice,
    _integer,
    _number,
    _open_unit_interval,
    _string,
)

# Multiple-candidate corrections for the smear significance test (hybrid.lengths):
# "bonferroni" multiplies each p value by the number of below-top candidates tested.
SMEAR_CORRECTIONS = ("bonferroni", "none")
# Which single heterozygous events may split a length peak (hybrid.single_event):
# "off" never, "indel" only length-changing events (every frameshift), "all" any event.
SINGLE_EVENT_SPLIT_MODES = ("off", "indel", "all")
STUTTER_MODELS = ("length", "shift")
# Which runs the within-peak run-minority tier tests (hybrid.run_minor, Task 15l): none,
# only a run whose major -> minor change is the site-table signature of a dictionary
# template (hybrid.known_events), or every run.
RUN_MINOR_SCOPES = ("off", "known_events", "all")
# Structural: a "linked" split needs at least two events that agree. A single event goes
# through the single-event split and its share-bound gate (hybrid.single_event), never
# through the linked-site path, so min_linked_sites may not go below this.
MIN_LINKED_EVENTS = 2


@dataclass(frozen=True)
class HybridSettings:
    """Read-centric engine thresholds (spec 2026-09-23 §5).

    Every default is provisional (prototype-derived) and is tuned on the benchmark
    dev/validation splits only; the sealed test split never informs a default.
    """

    anchor_max_edits: int = 12
    min_span_units: int = 15
    max_span_units: int = 160
    peak_window_base_bp: float = 30.0
    peak_window_per_unit_bp: float = 0.6
    min_peak_reads: int = 8
    far_peak_min_frac: float = 0.03
    near_peak_min_frac: float = 0.20
    rejected_peak_noise_reads: int = 2
    n_poa: int = 40
    poa_backend: str = "pyabpoa"
    polish_rounds: int = 2
    hp_vote: bool = True
    # S3/S7 (Task 6) POA sampling window and pileup/homopolymer-vote polishing tunables.
    poa_sample_window_floor_bp: float = 15.0
    poa_sample_window_frac: float = 0.006
    polish_insertion_majority_frac: float = 0.5
    hp_vote_min_run: int = 4
    het_af_min: float = 0.2
    het_min_group: float = 0.15
    link_phi_min: float = 0.5
    min_linked_sites: int = 2
    min_fragment_bp: int = 1000
    assign_margin: int = 3
    assign_max_error_rate: float = 0.15
    # S5/S6 (Task 7): ladder-flank width wrapped around each allele draft to build the
    # references that reads are assigned against.
    assign_flank_bp: int = 500
    # IGV report only (--report-igv): minimap2 -x preset aligning the reads to the
    # flanked polished consensus for display. It never feeds a call. lr:hq suits
    # accurate long reads (HiFi, ONT Q20+), so the hybrid engine stays platform-free.
    igv_minimap2_preset: str = "lr:hq"
    # IGV report only: a navigation row opens on its locus with igv_context_units repeat
    # units shown on each side (the whole display contig is embedded, so the view can be
    # panned and zoomed out freely). The display flanks hold the bundled MUC1 gene model
    # (igv_gene_annotation, null = bundled) plus igv_gene_margin_bp on each side. At most
    # igv_max_reads_per_allele assigned reads per allele are shown (seeded subsample),
    # which bounds the report size for deep amplicon data.
    igv_context_units: int = 1
    igv_gene_annotation: str | None = None
    igv_gene_margin_bp: int = 500
    igv_max_reads_per_allele: int = 300
    qc_residual_af: float = 0.25
    max_unassigned_spanning_fraction: float = 0.2
    depth_adequate_spanning: int = 30
    depth_low_spanning: int = 10
    hp_llr_min: float = 10.0
    hp_min_reads: int = 20
    hp_min_alt_frac: float = 0.30
    hp_min_strand_reads: int = 5
    # S8/S10 (Task 9) read-level event evidence. A dictionary template that is a
    # single-base indel inside a consensus run >= hp_event_min_run is typed a
    # homopolymer event; runs are modelled up to hp_max_run_len (an event whose run
    # would reach that cap falls back to parent-vs-template competition), and the
    # per-strand background length profile adds hp_background_pseudocount per length.
    # Residual QC skips consensus runs >= qc_residual_min_run (column-ambiguous indels).
    hp_event_min_run: int = 4
    hp_max_run_len: int = 16
    hp_background_pseudocount: float = 0.5
    # Task 15f (hybrid.stutter): "length" convolves each allele of a homopolymer event's
    # event/no-event mixture with the stutter profile of its own run length. A length is
    # measured at >= hp_stutter_min_class_runs peer runs of its base with
    # >= hp_stutter_min_class_reads clean observations on the strand; otherwise it is
    # extrapolated from the two nearest measured lengths, each error share growing by at
    # most hp_stutter_max_growth per base (or shrinking by at most its inverse). "shift"
    # is the pre-15f model (the no-event profile shifted by the event). Defaults: one run
    # is one sequence context, which cannot separate length from context, so a class
    # needs 2; 200 observations; growth cap 3.0 above the largest per-base growth seen
    # between adjacent measured lengths in the development panels (about 2.7).
    hp_stutter_model: str = "length"
    hp_stutter_min_class_runs: int = 2
    hp_stutter_min_class_reads: int = 200
    hp_stutter_max_growth: float = 3.0
    # Fix round 1 (identifiability guard): an event-allele profile that is not measured
    # (extrapolated or moved from another length) may put at most
    # hp_stutter_max_event_confusion of its mass on the no-event run length; above it,
    # the event allele would be read as the no-event allele so often that a mixture
    # could pass as the pure event, and that strand falls back to the shift model.
    # Extrapolated shares at the no-event length in the development data: 0.03-0.19 on
    # every identifiable strand (simulated HiFi D1/HD4 0.17-0.19, real ONT "-" 0.10-0.11)
    # and 0.42-0.55 where ONT "+" stutter saturates (real PRJEB92208 MP1-4 0.46-0.55;
    # synthetic 0.42-0.46). 0.3 lies between the groups. 1 disables the guard.
    hp_stutter_max_event_confusion: float = 0.3
    qc_residual_min_run: int = 3
    # Task 13b: an event must beat the read-derived alternative at its site. Reads are
    # compared over the event unit extended by event_context_units repeat units on each
    # side (unit length from the repeat dictionary) against the event allele, the
    # no-event allele (unit reverted to its parent) and the most frequent read-derived
    # alternative; a tie is not support. An event is not ``supported`` when its
    # estimated alternative share exceeds event_max_alternative_frac: the share of reads
    # favouring an alternative (competition events) or 1 - the maximum-likelihood event
    # weight of the event/no-event stutter mixture (homopolymer events).
    event_context_units: float = 1.0
    event_max_alternative_frac: float = 0.25
    # Competition (non-homopolymer) events: minimum reads before a status other than
    # insufficient_depth, and minimum share of reads favouring the event. Separate from
    # hp_min_reads / hp_min_alt_frac (the homopolymer caller) so each can be tuned on
    # its own; the defaults are the values both shared before 0.17.0.
    event_min_reads: int = 20
    event_min_alt_frac: float = 0.30
    seed: int = 1
    # S1 anchor-search tunables (flank-anchor fallback when a motif is mutated).
    flank_anchor_bp: int = 30
    flank_anchor_edit_divisor: int = 4
    flank_anchor_edit_floor: int = 2
    # S2 length-model tunables: KDE shape, peak spacing, and the smear/rejection rules.
    kde_bandwidth_base_bp: float = 8.0
    kde_bandwidth_per_bp: float = 0.004
    kde_kernel_truncation_bw: float = 4.0
    kde_grid_step_bp: float = 2.0
    kde_grid_margin_bp: float = 100.0
    smear_short_product_units: float = 1.5
    peak_far_near_boundary_units: float = 2.0
    peak_min_separation_units: float = 0.7
    # C4.2 fix round 4: a below-top candidate is smear unless its read count in a core
    # window (smear_test_window_frac x its assignment half-window) significantly exceeds
    # the local smear background on BOTH sides (exact conditional Poisson rate test, one
    # sided, at smear_test_alpha after smear_test_correction over the candidates tested).
    # Adjusted p in [alpha / factor, alpha * factor) is the borderline band
    # (smear_ambiguous). Each background side starts at the assignment-window edge, spans
    # at least smear_background_flank_units repeat units and widens until it holds
    # smear_background_min_reads reads (or reaches the below-top region's edge).
    smear_test_alpha: float = 0.001
    smear_test_borderline_factor: float = 3.0
    smear_test_correction: str = "bonferroni"
    smear_test_window_frac: float = 0.25
    smear_background_flank_units: float = 2.0
    smear_background_min_reads: int = 5
    # Task 15h length artefacts. smear_test_inter_allele runs the same smear test on the
    # candidates between two accepted peaks when the shorter one is the top peak (smear
    # below the longer allele; the below-top region already covers the other case); a
    # candidate that is significant keeps its gate-relevant reason. dimer_recognition
    # removes PCR dimer products: spanning reads with an internal motif-9 -> motif-1
    # amplicon junction (anchor_max_edits) whose two parts each fall in an accepted
    # peak's assignment window. They are recorded as a 'dimer' rejected peak and never
    # join an allele, when a parent pair has at most dimer_max_parent_frac x the smaller
    # parent's support in dimer reads (dev max 0.016); more is not a minority artefact
    # and stays unexplained (gate-relevant).
    smear_test_inter_allele: bool = True
    dimer_recognition: bool = True
    dimer_max_parent_frac: float = 0.05
    # Whole-unit PCR slippage shadows (-2u, -1u, +1u of an accepted parent peak):
    # minority peaks verified structurally and sequence-wise as whole-unit in-frame
    # copies of an accepted parent allele with no novel frameshift are relabelled
    # 'pcr_slippage' (outside GATE_RELEVANT_REJECTIONS) and kept out of parent
    # consensus/support. Caps calibrated against PRJEB92208 amplicon controls
    # (median -1u ~14.2% on-peak, -2u ~2-3%, +1u ~1.1%). Fail-closed otherwise.
    slippage_recognition: bool = True
    slippage_max_parent_frac_minus1: float = 0.25
    slippage_max_parent_frac_minus2: float = 0.08
    slippage_max_parent_frac_plus1: float = 0.05
    slippage_verify_max_reads: int = 40
    slippage_min_concordance: float = 0.90
    # Task 15i read-support guard: a below-top or inter-allele candidate holding at least
    # smear_guard_top_frac x the top peak's reads is never smear-tested (it faces the
    # allele support rules instead: accepted, or gate-relevant). A real 93-unit allele
    # with 0.99 x the top's reads, 2.9 units below it, was relabelled smear (its
    # background side next to the top was clipped to a 0.36 bp sliver). Smear clusters
    # on the v4 dev/val panels reached at most 0.085 x the top; on the synthetic
    # homozygous-smear grid (Task 5 criterion (b)) 0.2 made low-depth debris
    # gate-relevant (30% at D=60, smear 0.54) and 0.3 passed; 0.5 keeps a margin, and a
    # near-length allele (little PCR length bias) is near the top's support. In (0, 1].
    smear_guard_top_frac: float = 0.5
    # S4 (Task 8) linked-site phase split: site-table read cap, homopolymer-run site
    # length and background window, minor-allele read floor, run background multiplier
    # (D6), gap-allele AF factor and pairwise-linkage read floor. Strand consistency is
    # a strand-bias test: a site is rejected when the minor is absent from a strand with
    # >= hp_min_strand_reads reads, or when a test at phase_strand_bias_alpha finds it
    # strand-biased (column/insertion sites: one-sided Fisher exact test; run sites:
    # a stutter-aware likelihood-ratio test, Task 15e, see phase_single_event_split).
    # phase_run_min_len (3) < hp_vote_min_run (4) on purpose (prototype values): the
    # split must treat a 3-run as one run-length site, since a run indel is ambiguous
    # per column; the polish median vote only needs to rewrite runs >= 4, where the
    # column-wise pileup vote is unreliable, and leaves shorter runs to that vote.
    phase_max_site_reads: int = 300
    phase_run_min_len: int = 3
    phase_run_bg_window: int = 3
    phase_min_minor_reads: int = 5
    phase_run_bg_multiplier: float = 4.0
    # Task 15g (safety tier): when the length model finds a single peak and the peak
    # stays unsplit with no candidate site, any homopolymer run whose minor length
    # reaches max(het_af_min, phase_run_safety_multiplier x its leave-one-out peer
    # background) keeps the sample from a negative call (phase basis
    # unconfirmed_run_site, INCONCLUSIVE with the located site); it never splits the
    # peak or creates an event. A heterozygous run can sit below the split floor
    # (phase_run_bg_multiplier x background): simulated HiFi reads of an equal-length
    # heterozygous dupC showed 42% C8 against 13.7% C8 at the peer C7 runs, a ratio of
    # 3.1 under the x4 floor. Default 2.0, from the development panels (v4 dev,
    # wild-type length peaks left unsplit, any peak count): the floor is reached at
    # 11/26 HiFi peaks at 1.5, 4/26 at 2.0 and 3/26 at 2.5-3.0, and at none of 61 ONT
    # peaks. 2.0 is the lowest value on that plateau, so the floor stays as far as
    # possible below a heterozygous share; the wild-type runs that still reach it show
    # 0.21-0.30 of reads at one length, at or above het_af_min. Minimum 1: below 1 the
    # floor would sit under the background itself.
    phase_run_safety_multiplier: float = 2.0
    # NEGATIVE-blocking run-minority tier (hybrid.run_minor): in any unsplit peak (one or
    # two length peaks), a run whose stutter-deconvolved minority share (each length
    # convolved with the Task 15f stutter profile of its own length, from the peak's
    # peer runs of the same base, clean observations only) has a one-sided lower
    # confidence bound at phase_run_minor_alpha of at least phase_run_minor_min_share
    # keeps the sample from a negative call (phase basis unconfirmed_run_minor,
    # INCONCLUSIVE with the located site); it never splits a peak or creates an event.
    # The bound uses at most phase_run_minor_max_reads members (a fresh seeded sample).
    # phase_run_minor_scope picks the runs tested (RUN_MINOR_SCOPES); "off" disables.
    # alpha 0.001 is a per-test level: with about 10^2 (run, length) tests per peak it
    # alone would allow roughly 10% of wild-type peaks to be flagged by chance
    # (Bonferroni); the low wild-type rate comes from the floor, since a bound
    # >= 0.09 needs a share well above it (no synthetic wild-type NEGATIVE was lost; dev
    # flags are real run artefacts, not chance). min_share 0.09: the lowest floor of
    # the v4 dev grid (0.06-0.12, step 0.015) that kept the pooled INCONCLUSIVE rates
    # within decision rule v6 (dev clean 9/90); it flags 2 dev clean and 1 dev standard
    # HiFi normal (position-specific simulated HiFi run errors, share 0.13-0.39) and
    # keeps every two-peak all-low-quality dupC minority shape (15% of one allele)
    # blocked: 0/130 seeds NEGATIVE; where the tier fires its smallest bound is 0.093,
    # and the 10/130 seeds where it does not fire are held back by a candidate site of
    # the minority. It is not retuned to the development split under rule v7.
    # max_reads 2000: the largest depth of the synthetic detection sweep; above it the
    # detection floor stays that of 2000 reads (docs/reference/limitations.md).
    phase_run_minor_scope: str = "all"
    phase_run_minor_alpha: float = 0.001
    phase_run_minor_min_share: float = 0.09
    phase_run_minor_max_reads: int = 2000
    # The same tier also tests each run's bounded but impure observations (both bounding
    # bases kept, another base inside the run): insG, insG_pos58 and delinsAT split an X
    # unit's C7 run, so a carrier read never observes it cleanly. The share of reads
    # whose longest stretch is a known-event run signature (hybrid.known_events) is
    # deconvolved against the peer runs' rate, with the Task 15f stutter probability of
    # the signature length, and its bound must reach phase_run_minor_min_share too.
    phase_run_minor_in_run: bool = True
    phase_gap_af_factor: float = 1.5
    phase_min_pair_reads: int = 10
    phase_strand_bias_alpha: float = 0.001
    # Task 15e: when the length model finds a single peak (an equal-length genotype),
    # a peak whose candidate sites form one heterozygous event (fewer linked events than
    # min_linked_sites) is split on that event when phase_single_event_split allows it
    # ("indel": the event changes the sequence length; "all": any event; "off": never).
    # An unsplit peak stays unconfirmed_single_site, which blocks a negative call and
    # names the site's repeat. Run sites use a stutter-aware strand-bias test
    # (per-strand length-error profiles from the other runs of the same base; the
    # stutter-deconvolved minor weight must reach het_af_min; likelihood ratio at
    # phase_strand_bias_alpha).
    phase_single_event_split: str = "indel"
    # The reads of a single-event split are selected by the event, so the event's read
    # support is conditional on the split. The split is made only when the one-sided
    # lower confidence bound (at phase_single_event_alpha; profile likelihood of the
    # stutter-deconvolved minor share over a fresh seeded sample of at most
    # phase_single_event_bound_reads reads) reaches phase_single_event_min_share;
    # otherwise the peak stays unconfirmed_single_site. Task 15l (FP margin): a
    # site-specific wild-type run artefact is indistinguishable from a real minor allele
    # of the same share (a C inserted into a C unit's C6 run reads exactly like an X
    # unit carrying dupA; the simulated HiFi homozygous normal simpanel H1_hifi carries
    # one at 0.327, and synthetic normals with such an artefact at 0.30-0.40 were
    # PATHOGENIC at the former floor het_af_min). A spec-derived safety margin, not a
    # calibrated optimum (dev grid 0.35/0.40/0.45: 0.35 let 4/40 artefacts at 0.40
    # through, 0.45 cost 9 dev carriers). The floor 0.4 (>= het_af_min) makes
    # a split need a share significantly above 0.40 at any depth; a run site's bound
    # must also reach it with Task 15f length-aware profiles (hybrid.run_minor),
    # because the pooled error profiles under-estimate the stutter of a run length
    # without peers (one C unit's C6 run) and inflate its share. The sample size is
    # its own setting, so raising the phase_max_site_reads compute cap cannot change
    # this gate; 1000 (formerly 300): with the 0.4 floor, 300 reads cost 3 v4 dev
    # clean equal-length carriers (bounds 0.36-0.39), 1000, 2000 and 5000 gave the
    # same dev result and 1000 is the smallest (least power for an artefact above
    # 0.40). One dev standard carrier (ONT genomic, 189 reads, bound 0.375) becomes
    # INCONCLUSIVE at every sample size.
    phase_single_event_alpha: float = 0.001
    phase_single_event_bound_reads: int = 1000
    phase_single_event_min_share: float = 0.4
    # Run-length error profiles (hybrid.run_strand) pool errors beyond
    # +/- phase_run_error_cap bases into their edge bins. 16 (= hp_max_run_len) keeps
    # every modelled run's full range of errors distinct, so no observation of a run
    # up to hp_max_run_len is merged with a larger error.
    phase_run_error_cap: int = 16
    # Task 15j: in a peak of a two-peak model (each allele has its own length peak, so a
    # within-peak minor is not a further allele), a candidate site is dropped from site
    # detection when a low-accuracy read subset explains it: its minor carriers have
    # lower mean base quality than its major carriers (one-sided rank-sum test at
    # phase_quality_alpha) and, among the phase_quality_keep_frac of the site's reads
    # with the highest mean base quality, the minor allele fraction is significantly
    # below het_af_min (exact binomial lower tail at het_af_min below
    # phase_quality_af_alpha, i.e. the one-sided upper confidence bound lies below it).
    # The site is kept (fail closed) when that high-quality subset has fewer than
    # ceil(phase_min_minor_reads / het_af_min) reads or any read lacks base qualities.
    # The rule never changes group membership (peak support, allele consensus, event
    # evidence) and never applies to a single-peak (equal-length) genotype.
    # phase_quality_alpha 0 turns it off. The rule is opt-in and experimental, default
    # 0 (off): it gained 1 v4 dev and 0 val cases against a demonstrated synthetic
    # NEGATIVE path (an all-low-quality dupC minority); 0.001 is the v4 dev-calibrated
    # level to opt in with. phase_quality_alpha is also the rank-sum level of both rules
    # below (one knob: opting in to either needs it > 0). The other two levels keep
    # their dev-calibrated defaults (docs/guides/configuration.md). Ranges [0, 1),
    # (0, 1), (0, 1].
    phase_quality_alpha: float = 0.0
    phase_quality_af_alpha: float = 0.001
    phase_quality_keep_frac: float = 0.5
    # phase_quality_single_event: in a single-peak (equal-length) genotype
    # whose unsplit peak has more than one candidate event, the same low-accuracy test
    # is applied to its sites; when the sites it keeps form exactly one event, the peak
    # is split on that event under every single-event gate (share bound, group size,
    # differing drafts), and the selection stays unresolved_single_site, so the rule
    # can turn INCONCLUSIVE into PATHOGENIC but never into NEGATIVE; it needs
    # phase_single_event_split other than "off". Off by default: it recovers one v4 dev
    # HiFi dupA carrier, but a wild-type
    # site-specific +1 C excess of 0.35-0.40 at one C7 run, which the single-event
    # split already cannot tell from a real minor, then becomes PATHOGENIC where the
    # second (low-accuracy) site kept it INCONCLUSIVE.
    # phase_quality_group_exclusion: in a peak of a two-peak model, a linked-site group
    # is excluded from the allele count (it never joins an allele consensus: its reads
    # count as spanning reads assigned to no allele) when it is the smaller group, its
    # reads have lower mean base quality (rank-sum test, phase_quality_alpha), its share
    # of the phase_quality_keep_frac highest-quality reads is significantly below
    # het_af_min (phase_quality_af_alpha), its median length is within
    # peak_min_separation_units of the other group's, and its draft differs from the
    # other group's by substitutions only (no insertion or deletion, so no frameshift
    # event). Off by default: no v4 dev evidence, and defaults are calibrated on dev
    # only. Both need phase_quality_alpha > 0 (opt-in, experimental).
    # See docs/guides/configuration.md.
    phase_quality_single_event: bool = False
    phase_quality_group_exclusion: bool = False
    # Engine orchestration (Task 11). Polishing and residual QC use at most
    # polish_max_reads / qc_residual_max_reads spanning members per allele (sampled with
    # the seeded RNG when a group is larger); an assigned non-spanning fragment joins the
    # polishing pileup only when its trimmed length reaches polish_partial_min_units
    # repeat units (unit length from the repeat dictionary). polish_max_reads also caps
    # the pileup that builds an event's read-derived alternative (hybrid.evidence).
    polish_max_reads: int = 120
    polish_partial_min_units: float = 1.0
    qc_residual_max_reads: int = 200
    # Wave-2 streaming reservoir cap, primer-guarded flank slices, and genomic skew guard.
    max_spanning_reads_cap: int = 12000
    flank_slice_bp: int = 80
    amplicon_primer_guard_bp: int = 25
    genomic_skew_ratio_threshold: float = 3.0

    def __post_init__(self) -> None:
        for name in (
            "anchor_max_edits",
            "min_peak_reads",
            "rejected_peak_noise_reads",
            "polish_rounds",
            "min_fragment_bp",
            "assign_margin",
            "depth_low_spanning",
            "hp_min_strand_reads",
            "seed",
        ):
            _integer(f"hybrid.{name}", getattr(self, name))
        _integer("hybrid.n_poa", self.n_poa, 1)
        _integer("hybrid.min_linked_sites", self.min_linked_sites, MIN_LINKED_EVENTS)
        _integer("hybrid.hp_vote_min_run", self.hp_vote_min_run, 2)
        _integer("hybrid.hp_event_min_run", self.hp_event_min_run, 2)
        _integer("hybrid.hp_max_run_len", self.hp_max_run_len, self.hp_event_min_run + 1)
        _number("hybrid.hp_background_pseudocount", self.hp_background_pseudocount, 0)
        if self.hp_background_pseudocount == 0:
            raise ValueError("hybrid.hp_background_pseudocount must be > 0")
        _integer("hybrid.qc_residual_min_run", self.qc_residual_min_run, 2)
        _integer("hybrid.min_span_units", self.min_span_units, 1)
        _integer("hybrid.max_span_units", self.max_span_units, self.min_span_units + 1)
        _integer(
            "hybrid.depth_adequate_spanning", self.depth_adequate_spanning, self.depth_low_spanning
        )
        _integer("hybrid.flank_anchor_bp", self.flank_anchor_bp, 1)
        _integer("hybrid.flank_anchor_edit_divisor", self.flank_anchor_edit_divisor, 1)
        _integer("hybrid.flank_anchor_edit_floor", self.flank_anchor_edit_floor, 0)
        _integer("hybrid.assign_flank_bp", self.assign_flank_bp, 1)
        _number("hybrid.peak_window_base_bp", self.peak_window_base_bp, 1)
        _number("hybrid.peak_window_per_unit_bp", self.peak_window_per_unit_bp)
        _number("hybrid.poa_sample_window_floor_bp", self.poa_sample_window_floor_bp, 0)
        _number("hybrid.poa_sample_window_frac", self.poa_sample_window_frac, 0)
        for name in (
            "far_peak_min_frac",
            "near_peak_min_frac",
            "het_min_group",
            "qc_residual_af",
            "hp_min_alt_frac",
            "link_phi_min",
            "assign_max_error_rate",
            "max_unassigned_spanning_fraction",
            "polish_insertion_majority_frac",
        ):
            _number(f"hybrid.{name}", getattr(self, name), 0, 1)
        _number("hybrid.het_af_min", self.het_af_min, 0.01, 0.5)
        _integer("hybrid.hp_min_reads", self.hp_min_reads, 1)
        _number("hybrid.hp_llr_min", self.hp_llr_min)
        if self.hp_llr_min == 0:
            raise ValueError("hybrid.hp_llr_min must be > 0")
        _boolean("hybrid.hp_vote", self.hp_vote)
        _choice("hybrid.poa_backend", self.poa_backend, ("pyabpoa", "pyspoa"))
        _string("hybrid.igv_minimap2_preset", self.igv_minimap2_preset)
        _integer("hybrid.igv_context_units", self.igv_context_units, 0)
        _string("hybrid.igv_gene_annotation", self.igv_gene_annotation, optional=True)
        _integer("hybrid.igv_gene_margin_bp", self.igv_gene_margin_bp, 0)
        _integer("hybrid.igv_max_reads_per_allele", self.igv_max_reads_per_allele, 1)
        _number("hybrid.kde_bandwidth_base_bp", self.kde_bandwidth_base_bp, 1.0)
        _number("hybrid.kde_bandwidth_per_bp", self.kde_bandwidth_per_bp, 0)
        _number("hybrid.kde_kernel_truncation_bw", self.kde_kernel_truncation_bw, 1.0)
        _number("hybrid.kde_grid_step_bp", self.kde_grid_step_bp, 0.1)
        _number("hybrid.kde_grid_margin_bp", self.kde_grid_margin_bp, 0)
        _number("hybrid.smear_short_product_units", self.smear_short_product_units, 0.01)
        _number("hybrid.peak_far_near_boundary_units", self.peak_far_near_boundary_units, 0)
        _number("hybrid.peak_min_separation_units", self.peak_min_separation_units, 0)
        _open_unit_interval("hybrid.smear_test_alpha", self.smear_test_alpha)
        _number("hybrid.smear_test_borderline_factor", self.smear_test_borderline_factor, 1)
        _choice("hybrid.smear_test_correction", self.smear_test_correction, SMEAR_CORRECTIONS)
        _number("hybrid.smear_test_window_frac", self.smear_test_window_frac, 0, 1)
        if self.smear_test_window_frac == 0:
            raise ValueError("hybrid.smear_test_window_frac must be > 0")
        _number("hybrid.smear_background_flank_units", self.smear_background_flank_units, 0)
        if self.smear_background_flank_units == 0:
            raise ValueError("hybrid.smear_background_flank_units must be > 0")
        _integer("hybrid.smear_background_min_reads", self.smear_background_min_reads, 1)
        _boolean("hybrid.smear_test_inter_allele", self.smear_test_inter_allele)
        _boolean("hybrid.dimer_recognition", self.dimer_recognition)
        _number("hybrid.dimer_max_parent_frac", self.dimer_max_parent_frac, 0, 1)
        _boolean("hybrid.slippage_recognition", self.slippage_recognition)
        for name in (
            "slippage_max_parent_frac_minus1",
            "slippage_max_parent_frac_minus2",
            "slippage_max_parent_frac_plus1",
            "slippage_min_concordance",
        ):
            _number(f"hybrid.{name}", getattr(self, name), 0, 1)
        if self.slippage_max_parent_frac_minus2 > self.slippage_max_parent_frac_minus1:
            raise ValueError(
                "hybrid.slippage_max_parent_frac_minus2 must be <= "
                "hybrid.slippage_max_parent_frac_minus1"
            )
        _integer("hybrid.slippage_verify_max_reads", self.slippage_verify_max_reads, 1)
        _number("hybrid.smear_guard_top_frac", self.smear_guard_top_frac, 0, 1)
        if self.smear_guard_top_frac == 0:
            raise ValueError("hybrid.smear_guard_top_frac must be > 0")
        for name, minimum in (
            ("phase_max_site_reads", 1),
            ("phase_run_min_len", 2),
            ("phase_run_bg_window", 1),
            ("phase_min_minor_reads", 1),
            ("phase_min_pair_reads", 2),
            ("phase_single_event_bound_reads", 1),
        ):
            _integer(f"hybrid.{name}", getattr(self, name), minimum)
        _number("hybrid.phase_run_bg_multiplier", self.phase_run_bg_multiplier, 0)
        _number("hybrid.phase_run_safety_multiplier", self.phase_run_safety_multiplier, 1)
        _number("hybrid.phase_gap_af_factor", self.phase_gap_af_factor, 1)
        _open_unit_interval("hybrid.phase_strand_bias_alpha", self.phase_strand_bias_alpha)
        _choice(
            "hybrid.phase_single_event_split",
            self.phase_single_event_split,
            SINGLE_EVENT_SPLIT_MODES,
        )
        _open_unit_interval("hybrid.phase_single_event_alpha", self.phase_single_event_alpha)
        if self.phase_single_event_alpha > 0.5:
            raise ValueError("hybrid.phase_single_event_alpha must be <= 0.5")
        _number("hybrid.phase_single_event_min_share", self.phase_single_event_min_share, 0, 1)
        if self.phase_single_event_min_share == 1:
            raise ValueError("hybrid.phase_single_event_min_share must be < 1")
        if self.phase_single_event_min_share < self.het_af_min:
            # Since Task 15l (0.4 default); a config raising het_af_min above it must
            # raise the single-event floor too, or a split could need less than a site.
            raise ValueError(
                f"hybrid.phase_single_event_min_share ({self.phase_single_event_min_share}) "
                f"must be >= hybrid.het_af_min ({self.het_af_min}); raise "
                "phase_single_event_min_share together with het_af_min"
            )
        _integer("hybrid.phase_run_error_cap", self.phase_run_error_cap, 1)
        _choice("hybrid.phase_run_minor_scope", self.phase_run_minor_scope, RUN_MINOR_SCOPES)
        _open_unit_interval("hybrid.phase_run_minor_alpha", self.phase_run_minor_alpha)
        if self.phase_run_minor_alpha > 0.5:
            raise ValueError("hybrid.phase_run_minor_alpha must be <= 0.5")
        _open_unit_interval("hybrid.phase_run_minor_min_share", self.phase_run_minor_min_share)
        _integer("hybrid.phase_run_minor_max_reads", self.phase_run_minor_max_reads, 1)
        _boolean("hybrid.phase_run_minor_in_run", self.phase_run_minor_in_run)
        _number("hybrid.phase_quality_alpha", self.phase_quality_alpha, 0, 1)
        if self.phase_quality_alpha == 1:
            raise ValueError("hybrid.phase_quality_alpha must be < 1")
        _open_unit_interval("hybrid.phase_quality_af_alpha", self.phase_quality_af_alpha)
        _number("hybrid.phase_quality_keep_frac", self.phase_quality_keep_frac, 0, 1)
        if self.phase_quality_keep_frac == 0:
            raise ValueError("hybrid.phase_quality_keep_frac must be > 0")
        _boolean("hybrid.phase_quality_single_event", self.phase_quality_single_event)
        _boolean("hybrid.phase_quality_group_exclusion", self.phase_quality_group_exclusion)
        for name in ("phase_quality_single_event", "phase_quality_group_exclusion"):
            if getattr(self, name) and self.phase_quality_alpha == 0:
                # Both rules reuse the low-accuracy test; with it off they do nothing.
                raise ValueError(
                    f"hybrid.{name} needs hybrid.phase_quality_alpha > 0 "
                    "(it applies the low-accuracy test, which 0 turns off)"
                )
        if self.phase_quality_single_event and self.phase_single_event_split == "off":
            # The rule only offers a peak to the single-event split; off, it does nothing.
            raise ValueError(
                "hybrid.phase_quality_single_event needs hybrid.phase_single_event_split "
                "other than 'off' (the rule offers a peak to that split)"
            )
        _choice("hybrid.hp_stutter_model", self.hp_stutter_model, STUTTER_MODELS)
        _integer("hybrid.hp_stutter_min_class_runs", self.hp_stutter_min_class_runs, 1)
        _integer("hybrid.hp_stutter_min_class_reads", self.hp_stutter_min_class_reads, 1)
        _number("hybrid.hp_stutter_max_growth", self.hp_stutter_max_growth, 1)
        _number("hybrid.hp_stutter_max_event_confusion", self.hp_stutter_max_event_confusion, 0, 1)
        _integer("hybrid.polish_max_reads", self.polish_max_reads, 1)
        _integer("hybrid.qc_residual_max_reads", self.qc_residual_max_reads, 1)
        _number("hybrid.polish_partial_min_units", self.polish_partial_min_units, 0)
        _number("hybrid.event_context_units", self.event_context_units, 0)
        _number("hybrid.event_max_alternative_frac", self.event_max_alternative_frac, 0, 1)
        _integer("hybrid.event_min_reads", self.event_min_reads, 1)
        _number("hybrid.event_min_alt_frac", self.event_min_alt_frac, 0, 1)
        _integer("hybrid.max_spanning_reads_cap", self.max_spanning_reads_cap, 1)
        _integer("hybrid.flank_slice_bp", self.flank_slice_bp, 0)
        _integer("hybrid.amplicon_primer_guard_bp", self.amplicon_primer_guard_bp, 0)
        _number("hybrid.genomic_skew_ratio_threshold", self.genomic_skew_ratio_threshold, 1.0)
        if self.genomic_skew_ratio_threshold <= 1.0:
            raise ValueError("hybrid.genomic_skew_ratio_threshold must be > 1.0")
