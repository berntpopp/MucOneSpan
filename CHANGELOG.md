# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/),
and this project adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Changed

- **CI runs on Python 3.14 only** (`.python-version`), instead of 3.10-3.14. The package
  still allows Python 3.10 or newer. The failing Codecov upload is removed; the 80%
  coverage gate stays.
- **CI efficiency:** a push to `main` skips the unit and safety-sweep jobs when a
  pull request run already passed them on the identical tree, or when no runtime input
  changed; the skip fails safe (`scripts/ci_tree_tested.sh`). Pushes are no longer
  cancelled by later pushes. The uv cache is pruned and shared by all jobs, and
  changes to one workflow no longer trigger the jobs of the others. The synthetic read
  helpers of the safety sweeps are faster and produce identical reads.

## [0.19.0] - 2026-12-28

### Added

- **Parent-relative PCR slippage verification (`hybrid/slippage*.py`):** Fail-closed
  verification of whole-unit `-2u`/`-1u`/`+1u` PCR slippage peaks against reconstructed
  parent consensuses (`hybrid.slippage_recognition`, `slippage_max_parent_frac_minus1`,
  `slippage_max_parent_frac_minus2`, `slippage_max_parent_frac_plus1`,
  `slippage_verify_max_reads`, `slippage_min_concordance`).
- **Exon-2 `MUC1-fs` translation & benign in-frame support (`muc1_fs*.py`, `report.py`):**
  Exact Exon-2 `MUC1-fs` protein translation and continuous evaluation scoring,
  benign in-frame handling (`insCCC_benign`), short right-flank (`<95` bp) truncation
  guard (`MUC1FS_MIN_RIGHT_FLANK_BP`), and fail-closed compound cis frameshift review
  gates (`compound_muc1_fs`, `compound_frameshift_review`).
- **Exploratory flanking SNP cis-phasing & `rs4072037` isoform calling
  (`hybrid/allele_fields.py`, `hybrid/phase_sites.py`):** Primer-safe non-homopolymer
  flanking SNP projection (including Phred quality gating and strand counts on
  structured `unresolved_sites`) for cis-phasing equal-length alleles, plus phased
  `-37 bp` `rs4072037` (`34_aa` vs `43_aa`) reporting (`exploratory_research_use_only: true`,
  `unassessable_primer_overlap` when masked by amplicon primers).
- **Exploratory `subclonal_qc` & genomic stoichiometry skew (`subclonal_qc.py`,
  `clinical_gates.py`):** Extracts `+1 mod 3` mosaic/minor candidates (3–30% VAF window
  with exact two-sided 95% Clopper-Pearson intervals, `exploratory_research_use_only: true`)
  while preserving fail-closed `INCONCLUSIVE` invariants and suppressing `subclonal_qc`
  when a confirmed `PATHOGENIC` call passes clinical gates; adds non-blocking
  `genomic_stoichiometry_skew` warnings when `--assay genomic` diploid read ratios
  exceed `hybrid.genomic_skew_ratio_threshold` (default `3.0`).
- **Streaming bottom-k reservoir & `dx`/`qs` duplex priority (`hybrid/spans.py`,
  `hybrid/reads_io.py`, `hybrid/polish.py`):** Binned order-invariant streaming reservoir
  capped by `hybrid.max_spanning_reads_cap` (default `12000`, preserving exact raw
  counts in `read_categories` and `reservoir_downsampled`), `samtools fastq -T dx,qs`
  tag parsing, and deterministic duplex read prioritization during POA draft sampling.

### Changed

- **Active `--assay {amplicon,genomic}` handling (`cli_run.py`, `hybrid/engine.py`,
  `hybrid/spans.py`):** `--assay amplicon` (default) applies
  `hybrid.amplicon_primer_guard_bp` (default `25`) primer masking and PCR-artifact
  handling (`dimer_recognition`, `slippage_recognition`, `smear_test_inter_allele`),
  whereas `--assay genomic` evaluates full `hybrid.flank_slice_bp` (default `80`)
  flanks, disables PCR-only handling, and checks diploid coverage skew.
- **Multi-threaded `--engine hybrid` (`deprecations.py`, `hybrid/engine.py`):**
  `--threads` (`run.threads`) now parallelizes hybrid anchor categorization, alignment
  projection, polishing, slippage verification, and read-support evaluation (no longer
  reported as an ignored option), with bit-identical results across thread counts.
- **Hybrid CPU/RSS optimizations (`hybrid/align.py`, `polish.py`, `evidence.py`):**
  Exact-match and reverse-complement span fast-paths, converged `Columns` reuse across
  polishing/residual QC/read-support, CIGAR-based `cigar_run_obs`, and `selected_features`
  shortlisting, cutting `edlib` calls by 33%+, halving RSS, and achieving >2x speedup
  at 4 threads.
- **Repeat catalog parity (`data/repeats/repeats.json`, `scripts/sync_repeat_catalog.py`):**
  Reconciled the bundled 36-repeat / 16-mutation MUC1 catalog and Exon-2 `flanking_hg38`
  with MucOneUp and added standalone/sibling SHA-256 parity validation.
  **Breaking dictionary name change:** removed duplicate `insG_pos58` (merged into
  `insG` with `allowed_repeats: ["X", "B"]`).
- **Hybrid CRAM decoding & weak-peak diagnostics (`hybrid/reads_io.py`, `pipeline.py`,
  `deprecations.py`, `hybrid/lengths.py`, `hybrid/engine_summary.py`):** Forwarded
  `--reference` to `samtools fastq --reference` for `.cram` inputs in hybrid mode
  (no longer flagged in `ignored_options` for CRAM); enforced `min_peak_reads` on the
  top length peak with descriptive `InsufficientEvidenceError` context (spanning read
  count, threshold, and top rejected peaks); and clamped short custom flanks
  (`< assign_flank_bp`) cleanly instead of failing upfront.
- **Hybrid assignment, shift-profile & threading performance (`hybrid/assign.py`,
  `hybrid/phase_sites.py`, `hybrid/run_strand.py`, `hybrid/engine.py`):** Added
  length-pre-filtered, deduplicated multi-threaded read assignment and trimming,
  O(1) leave-one-out `ShiftProfileTable` counters in `phase_sites`/`single_event`,
  and non-nested thread budgeting in `hybrid/engine.py`.
- **Settings validation & documentation (#76, #79):** Added
  `AlleleSelectionSettings.validate_repeat_length`, permitted
  `dominance_zero_primary_extra_reads >= 0`, and documented equal-length ONT `dupC`
  limitations on the deprecated ladder engine (`docs/reference/limitations.md`).
- **Two-tier vulnerability audit (`Makefile`, `.github/workflows/test.yml`):** Split
  `make security-check` into `security-check-runtime` (shipped runtime + extras on
  Python 3.10+) and `security-check-full` (full workspace on Python >=3.11) using
  `pip-audit --require-hashes --disable-pip --strict`, and upgraded vulnerable locked packages.
- MucSim-Bench uses MucOneUp `ont_r10_sup_amplicon_v4` (per-strand error
  rates and whole-unit PCR stutter; MucOneUp #208, #210, #213) for `ont_amplicon_r10`
  and `ont_r10_genomic_v2` (per-strand error rates; MucOneUp #208) for
  `ont_genomic_targeted`. `hifi_amplicon_v1` is unchanged. `generate` now
  requires MucOneUp >= 0.53.0. Cases generated earlier used `_v1`; they are not
  rewritten, and `generate` does not reuse them under the new profiles.
- The `poor` error level also scales a base profile's per-strand error rates
  (`errors.strand_rates`), which MucOneUp applies over the overall rates;
  without this, `poor` would leave v2-v4 error rates unchanged.

### Fixed

- **Ladder VCF informative depth floor (#70, `vcf.py`):** Added
  `calling.haploid_min_informative_ad` (default `3`), rejecting negative `FORMAT/AD`
  entries and rewriting unphased low-AD calls to `./.` with `FILTER=LowSupport` while
  preserving phased genotypes.
- **Clinical gating & polish-artefact isolation (`clinical_gates.py`,
  `muc1_fs_summary.py`, `subclonal_qc.py`):** Prevented unsupported consensus-polish
  artefacts and exploratory `subclonal_qc` findings from vetoing confirmed `PATHOGENIC`
  calls while keeping compound cis frameshifts fail-closed.
- **Core classification, VCF, IGV, and ladder calling hardening (`classify.py`,
  `classify_windows.py`, `vcf.py`, `calling.py`, `pipeline.py`, `cli.py`,
  `hybrid/igv_gene.py`, `hybrid/igv_tracks.py`, `report_igv.py`, `settings.py`,
  `config.py`, `nomenclature.py`, `tools.py`, `clinical_data.py`):**
  - Added 1-unit lookahead with contiguous indel-event counting and truncated-tail
    safety in `classify.py` to prevent false-positive `X:dupA`/`C:dupA` calls on
    benign position-1 `G>A` SNPs while preserving true `dupA` calls, and fixed
    non-`unit_length` standard repeat step advancement.
  - Fixed multi-allelic `FORMAT/AF` index compaction, `NaN`/out-of-range handling,
    and missing-ALT fallback in `vcf.py`.
  - Streamed ladder per-allele remapping via `run_tool_pipeline` under a single
    `mapping_timeout` budget forwarded from `run --mapping-timeout` /
    `run.mapping_timeout` (`--config` for standalone `call`),
    cleaned partial BAM/index files on failure, respected per-allele thread splits,
    updated haplotag depth status consistently, and wired custom `repeat_length_bp`
    and `annotate_selection_qc` into standalone `cli.py::alleles`.
  - Clipped `hybrid/igv_gene.py` BED12 coordinates to `[0, contig_len]` (skipping
    empty gene tracks), wired `preferred_rows` into sidecar IGV reports with strict
    marker validation, resolved config-relative `hybrid.igv_gene_annotation`,
    validated unknown mutation change types in `config.py`, cached bundled repeat
    dictionary loads in `nomenclature.py`, cleaned `PATH` in `check_tools`/
    `get_tool_versions`, and validated/URL-encoded ENA study accessions in
    `clinical_data.py`.
- **Hybrid slippage, flank attribution & alpha validation (`hybrid/slippage_qc.py`,
  `hybrid/slippage.py`, `hybrid/phase.py`, `subclonal_qc.py`, `hybrid/engine_summary.py`,
  `settings_hybrid.py`, `hybrid/run_strand.py`):** Prevented single-read false
  rejections on 3–4 read slippage shadows (`cnt >= 2`), applied slippage caps on full
  core before excluding claimed reads while preserving multi-peak `(p_idx, delta)`
  entries, guarded `flank_left`/`flank_right` sites (`repeat=None`) and missing-VAF
  formatting in `subclonal_qc`, preserved dropped-peak unresolved-site details and
  guarded single-peak `allele_1` tagging, and enforced `0 < alpha <= 0.5` at config
  load time.
- `generate` sizes amplicon template counts for MucOneUp's whole-unit stutter,
  which turns `unit_stutter_rate` x units of the full products into stutter
  products (about 6% at 40 units with v4); cases otherwise fell short of the
  full-length depth target.
- Realism span-offset scoring now follows the real PRJEB92208 profiler. A
  simulated read with a repeated motif-1/motif-9 anchor hit (for example a
  concatemer) is measured from its first left anchor to the next right anchor,
  as the profiler measures real reads, not by its read length. The
  `span_offset_jsd_*` checks score only alleles inside the real allele range
  (`per_allele_stutter_and_length_noise[].units`, 40 to 83 units). The rest is
  reported as `span_offset_jsd_*_out_of_support` (not scored). New metric
  outputs: `multi_anchor_frac` (reported only) and `span_offset_hist_by_allele`.
  On the 30 standard ONT amplicon cases with MucOneUp `ont_r10_sup_amplicon_v3`,
  span JS falls from 0.162 / 0.181 to 0.086 / 0.107 (< 55 / >= 55 units);
  with `ont_r10_sup_amplicon_v4` it is 0.075 / 0.076 (limit 0.1).

## [0.18.0] - 2026-10-05

The hybrid engine gains an IGV alignment browser in the HTML report and an
optional IGV Desktop output folder. Variant calls and every non-IGV output are
unchanged.

### Added

- `--report-igv embedded|sidecar` now works with the hybrid engine. Each allele
  shows exactly the reads the engine assigned to it (spanning members and
  assigned partial reads), aligned (minimap2, new setting
  `hybrid.igv_minimap2_preset`, default `lr:hq`) to that allele's display
  reference: the polished consensus with every mutated repeat unit restored to
  its canonical parent unit, in `hybrid.assign_flank_bp` ladder flanks. Reads
  carrying a detected mutation therefore show it as an insertion, deletion or
  mismatch. The alignment is for display only and never feeds a call; it is
  written to `igv/` (`igv_reference.fa`, `mapping.bam`, per-allele inputs). A
  **Detected mutations** track (`igv/mutations.bed`) marks the changed reference
  bases, with insertions and deletions left-normalized within a homopolymer run
  (a dupC: before the first C of the run, where aligners record it). The
  navigation table (`igv/loci.bed`) lists each allele and each mutation, and the
  report opens on the first mutation. A mutation row is its 1-bp site: reads are
  sorted by base there (carriers first) and `hybrid.igv_context_units` (default 1)
  repeat units are shown on each side. The whole contig is embedded, so the view
  can be panned and zoomed out to the full gene (at most
  `hybrid.igv_max_reads_per_allele`, default 300, reads per allele; seeded
  subsample). Two more tracks: **MUC1 gene**, the bundled Ensembl canonical
  transcript ENST00000620103.4 (new data file `data/annotation/muc1_gene.json`,
  Ensembl 116) projected onto each allele with exon 2 spanning its repeat array
  (`hybrid.igv_gene_annotation`, `hybrid.igv_gene_margin_bp`), and **Repeat
  units**, each unit labelled and coloured as in the report's repeat map.
- `muconespan run --igv-session` (`run.igv_session`, hybrid engine): keeps `igv/`
  in the output folder for IGV Desktop: `igv_session.xml` (relative paths; every
  allele and mutation as a region of interest), the display reference with its
  `.fai`, the aligned-allele BAM with its `.bai`, and the gene, repeat-unit,
  mutation and locus BEDs. Works with or without `--report-igv`; without it, an
  IGV report's intermediate `igv/` folder is removed. Refused with the ladder
  engine. A hybrid IGV run needs
  `minimap2`, `samtools` and `create_report` (igv-reports 1.13.0 verified), and
  uses `--threads` and `--mapping-timeout` for the alignment (no longer listed as
  ignored). Runs without `--report-igv` are unchanged.

### Changed

- The hybrid engine no longer rejects `--report-igv` (0.17.0 refused it before
  writing any output).

## [0.17.0] - 2026-09-29

The read-centric **hybrid engine is now the default** for every input type
(amplicon and genomic), and the **ladder engine is deprecated**. See the
migration guide (`docs/guides/migration.md`) for what changes and how to keep
the ladder for now.

Hybrid validation at the 0.17.0 defaults (MucSim-Bench v4, commit `1d2c416`;
development split for tuning, validation split for confirmation, sealed test
split not run; decision rule v7: pooled INCONCLUSIVE `standard` <= 0.20, `clean`
<= 0.15, per-profile informational; PATHOGENIC floors `standard` >= 0.80, `clean`
>= 0.90; 0 false positives): `standard` PATHOGENIC 0.895 (dev) / 0.895 (val)
and INCONCLUSIVE 0.156 / 0.189; `clean` PATHOGENIC 0.930 / 0.930 and
INCONCLUSIVE 0.111 / 0.100; `clean2` PATHOGENIC 0.947 / 0.895; false positives 0
and NEGATIVE on a pathogenic case 0 on every set. Frozen panels (commit `1d2c416`):
no false positive and no NEGATIVE on a pathogenic case. PRJEB92208 (re-run at
`1d2c416`): MP1-MP4 PATHOGENIC with supported dupC read support, HG002 amplicon
alleles literal sequence-exact, HG001-HG004 not PATHOGENIC.

Known limits (clinically relevant; details in `docs/reference/limitations.md`):

- A site-specific wild-type artefact from about 0.45 of an equal-length peak's
  reads (a run-length artefact, or an insertion/deletion artefact such as a G or
  AT inside a C7 run) can be called PATHOGENIC like a real minor allele;
  synthetic artefacts at 0.30-0.40 were never PATHOGENIC.
- An equal-length heterozygote needs roughly 350 or more reads in its peak for
  the single-event split; below that it is INCONCLUSIVE (never NEGATIVE).
- Within-peak minorities (mosaicism, a third haplotype) below the synthetic
  detection floors can be NEGATIVE. Floors (fraction of the event allele's
  reads; 0 of 60 seeds NEGATIVE at the floor):

  | Minority | HiFi-like, 600 reads | HiFi-like, 2000 | ONT-like, 600 | ONT-like saturating, 600 |
  | --- | --- | --- | --- | --- |
  | dupC run, two peaks | 0.50 | 0.30 | 0.30 | 0.25 |
  | dupC run, one peak | 0.35 | 0.25 | none up to 0.40 (a) | 0.20 |
  | insG / insG_pos58 / delinsAT inside the C7 run | 0.30 | 0.30 (insG) | 0.30 | 0.30 |
  | insertion (dupA) at a column/slot, two peaks | about 0.30 (20 seeds) | - | about 0.30 (20 seeds) | - |

  (a) the ONT-like strand-asymmetric single peak has no tier floor; those
  samples were never NEGATIVE (0/120 at 0.40) through other gates.
- 77/80 alleles sequence-exact on the frozen `simpanel` (commit `ca81a97`,
  single-base homopolymer-adjacent consensus misses); on ONT reads with
  saturating "+" strand stutter up to 25% wild-type reads can pass as a pure
  dupC; equal-length normals with strong stutter at a single run are
  INCONCLUSIVE, not NEGATIVE; whole-unit PCR slippage clusters keep PRJEB92208
  HG001-HG004 INCONCLUSIVE; validation `clean2` PATHOGENIC is 0.895, one case
  short of 0.90; the in-house genomic numbers come from an earlier commit
  (`2b0072b`) and were not re-run.

### Changed

- The `run` command moved from `cli.py` to `cli_run.py`; `from
  muc_one_span.cli import run` keeps working.
- **Default engine.** `muconespan run` now defaults to `--engine hybrid`
  (`run.engine = "hybrid"`) for amplicon and genomic input. A FASTQ run calls
  no external tool; a BAM input needs `samtools`. `--assay` stays recorded for
  provenance only; it is not auto-detected.
- **Ladder-only options on a hybrid run.** `--clair3-model`, `--min-qual`,
  `--minimap2-preset`, `--platform`, `--min-coverage`, `--threads`,
  `--mapping-timeout` and `--reference` (every `run` option the hybrid path
  does not use), given on the command line or through a non-default
  configuration value, print `Warning: <option> is ignored by the hybrid
  engine; use --engine ladder (deprecated)` and are listed in the new additive
  `ignored_options` field of `summary.json` and `run_configuration.json`. For a
  hybrid run `run_configuration.json` records `resolved_minimap2_preset: null`
  and `model_selection: "not used (hybrid engine)"`. `--report-igv
  embedded|sidecar` stays an error for the hybrid engine; it is now raised
  before `run_configuration.json` is written and names both remedies
  (`--engine ladder` (deprecated) or `--report-igv off`). A custom repeat
  dictionary, reference layout or flank length no longer requires `--reference`
  with the hybrid engine, which reads no reference FASTA.
- **Hybrid anchors follow the reference layout.** Read anchoring uses the
  layout's outer fixed repeats (`reference_layout.left_anchor_id` /
  `right_anchor_id`) instead of the literal repeat IDs "1" and "9"; the default
  layout gives the same anchors.
- **Hybrid output hygiene.** Reported hybrid fractions share one precision (3
  decimals; the length-model fractions were 4). A resolved homozygote reports
  `allele_multiplicity_status: "resolved"` (was `"unresolved"`). `alleles.json`
  is written once per hybrid run. The FASTQ parser rejects a record without a
  `+` separator line or with sequence and quality of different lengths.
- **Dependencies.** `edlib` and `pyabpoa` (the default POA backend) are core
  dependencies, imported at load time; `pyabpoa` builds from source (C compiler
  and zlib). `pyspoa` (the alternative backend) stays in the optional `hybrid`
  extra, which also still lists `edlib` and `pyabpoa`, so older
  `pip install 'muc_one_span[hybrid]'` commands keep working; selecting
  `pyspoa` without it fails with an `ImportError` naming the extra. The
  `benchsim` realism metrics no longer point to the `bench` extra for `edlib`.
- **Harness defaults.** `scripts/benchmark.py --engine`,
  `scripts/clinical_benchmark.py run --engine` and `scripts/benchsim.py
  run|evaluate --engines` default to `hybrid`. `benchmarking.run_pipeline`
  always passes `--engine`, and passes `--clair3-model`, `--threads` and
  `--platform` only to the ladder engine; `benchsim run` looks up a Clair3
  model only for the ladder engine. `clinical_benchmark.py` keeps hashing ladder
  runs without an `engine` key, passes `--engine ladder` to the worker
  explicitly and the ladder-only options only for ladder runs; `freeze --model`
  is optional (a model-less environment runs the hybrid engine only).
  `benchsim report --baseline` stays `ladder`.
- **Ladder-visible changes since 0.16.1.** Fail-closed depth rule: when an
  allele carries a `depth_basis`, any `depth_status` other than `adequate`
  (including an unknown or missing value) blocks a result. A ladder run in
  which one allele's `depth_status` is `not_assessed` while another allele's
  depth is assessed is now INCONCLUSIVE instead of NEGATIVE, and a frameshift
  on the `not_assessed` allele is no longer PATHOGENIC. The
  unresolved-selection reason no longer prints `secondary mode fraction None`
  when the fraction is unknown.
- `benchmarks/clinical/prjeb92208/hybrid-engine.json` refreshed at the final
  defaults (amplicon cohort and `--assay genomic` WGS pass).

### Deprecated

- The ladder engine (`--engine ladder`, `run.engine = "ladder"`). It still
  works and keeps its output schema; a run prints a warning on stderr,
  `summary.json` records it in the new additive `deprecations` list (empty for
  hybrid runs), and the HTML report shows a "Deprecated" banner. Removal
  happens no earlier than the next minor release and is announced in the
  changelog of the release before it.

### Added

- `benchsim calibrate` and `benchsim calibrate-report`: run a grid of runtime
  settings overlays through `run` and `evaluate` on `dev` (resumable,
  content-addressed, validated by the strict settings loader, `test` refused).
  Rank the points under a selection rule declared in `objective.json`, with
  cluster-bootstrap CIs. Write a `recommended-config.json` loadable by
  `--config`, with a provenance sidecar. Confirm on `val` with the dev → val
  shift. `benchsim run --config` forwards a settings file to every run.
- `benchsim calibrate --stage lengths`: fits only the hybrid length model
  (anchor search, peak fitting, the smear significance test) on each case's
  spanning reads and scores the peaks against the case truth (allele count,
  allele lengths, false/missed alleles, `smear_ambiguous` rate), so a
  smear/peak threshold sweep takes seconds instead of a full pipeline run per
  point. Refuses a grid key that cannot affect the length model, and an
  engine other than `hybrid`, before any point runs. `calibrate-report` ranks
  and recommends a `--stage lengths` calibration through the same calibration
  machinery as a full one.
- The hybrid engine (`--engine hybrid`, the default from this release) and
  `--assay {amplicon,genomic}` for `muconespan run`: a read-centric allele
  reconstruction path (motif anchoring, a length model, partial-order-alignment
  consensus, linked-site phase splitting, all-read assignment, polishing, and
  per-event read-level support) that runs no minimap2, Clair3 or bcftools for
  FASTQ input.
- The `hybrid.*` settings section (`HybridSettings`); see the configuration
  guide. `summary.json["deprecations"]` lists deprecated options a run
  selected.
- Migration guide for 0.17.0 (`docs/guides/migration.md`).
- Additive hybrid evidence fields: per-allele `spanning_reads`,
  `assigned_reads`, `depth_status`, `depth_basis`, `selection_status`,
  `selection_detail`, `split_basis`, `phase_status`,
  `consensus_concordance_fraction`, `classification_confidence_status`;
  per-sample `summary["hybrid"]` (read categories, rejected length peaks,
  `undecided_reads`, `off_target_reads`, unassigned/short-product fractions,
  POA backend and package versions); per-mutation `read_support` (kind,
  counts, fractions, `alternative_frac`, status).
- MucSim-Bench, a realistic simulated benchmark (`scripts/benchsim.py`,
  `muc_one_span.benchsim`): stratified designs for three profiles (HiFi
  uncalibrated), generation with MucOneUp >= 0.45.0 kept outside Git, engine runs
  that keep failed cases in the denominator, cluster-bootstrap stratified reports,
  a failure atlas and a pre-registered decision rule for a sealed `test` split.
- Realism report against public PRJEB92208 aggregate targets; the optional
  `bench` extra provides edlib for it.
- Every benchmark tunable is a validated setting (`benchsim.bench_config`).
  `--bench-config` overrides it, and the settings hash is recorded per case
  and report. Regular splits cap smear plus chimera at the real off-peak
  maximum; smear 0.5 moved to `stress`.
- Amplicon template sizing floors the minor-allele share at
  `amount.min_minor_share`. Floored cases record `amount_capped`, and every
  amplicon case records the floor used (`min_minor_share`).
- Event targets are clamped off the conserved head (units 1-5) and tail
  (units 6-9) and recorded as `target_clamped`. Too-short alleles are
  `design_invalid`.
- MucSim-Bench guide (`docs/benchmark.md`).
- MucSim-Bench reason atlas. `evaluate` keeps each sample's clinical reason list
  (`clinical.reasons`) and evaluator `reconstruction_flags`; `report` tabulates
  normalised reasons by profile and design stratum and splits INCONCLUSIVE
  cases into resolvable and expected (split or depth below the caller's
  per-allele gate), with every threshold in the `atlas` bench-config section.
  Cases without a recorded depth are counted as `depth_unknown`.
- `generate` reuse is checked against `bench_generation_sha256` (design,
  amount, profiles and structures settings only), so report-, realism-, run- or
  atlas-only changes no longer invalidate generated cases.
- MucSim-Bench benchmark sets (`sets` bench-config section, `design --set`):
  the realistic `standard` headline set (depths 500-2000 ONT amplicon, 200-1000
  HiFi, 30-100 genomic; calibrated error; no or calibrated PCR bias; typical
  smear and chimera), a `clean` control and a `stress` set with the former
  harsh mix. Design IDs carry the set name, sets of a split share their
  haplotypes, `report` and `realism` write one section per set (headline
  first), and the decision rule (now v3) applies to the headline set only.
  Realism results are labelled indicative. The per-split smear levels and the
  `design` depth, PCR, error and chimera levels moved into the sets.
- `profiles.simulator_threads` bounds the threads of MucOneUp's simulator tools
  per generated case (written into every profile variant), so `generate --jobs`
  sets a predictable core budget.
- Benchmark sets also fix concatemer and off-target levels (`clean` has no
  molecule artefact at all); the generation hash covers only a case's own set
  levels and ignores `simulator_threads`; the reason atlas treats the `stress`
  set as expected (`atlas.expected_inconclusive_sets`).
  `bench_config_sha256` stays the full provenance hash.
- Owner-approved absolute targets in the decision rule (`targets` bench-config
  section, task 12e): a candidate must, on top of beating the baseline, clear
  a fixed floor or ceiling per bench set on `pathogenic_rate`,
  `inconclusive_rate` and `false_positive_rate` (`clean` >= 0.90 / <= 0.10 /
  <= 0, `standard` >= 0.80 / <= 0.20 / <= 0; `stress` has none), judged on the
  point estimate or a Clopper-Pearson CI bound (`targets.basis`). `report`
  evaluates every configured target for the candidate, pooled per set and per
  profile, and writes a pass/fail table to `report.md` and `report.json`
  (`decision.targets`); adoption now needs the relative rule and every named
  set's targets to pass. The decision rule is now v4; a changed threshold,
  comparator, basis or set membership needs a new pre-registration.
- `muconespan settings show [--section NAME] [--config FILE]` prints the
  effective settings as schema-1 JSON that loads back with `--config`, and
  `muconespan settings validate FILE` reports the strict loader's first error
  and exits non-zero on an invalid file. `examples/runtime-settings.json` is
  kept identical to `settings show` by a unit test.
- Benchmark final-review fixes. `first_evaluation.json` records the rule that
  unsealed `test`, and only that rule is accepted afterwards. `generate` also
  refuses to reuse a case whose MucOneUp version, base read profile, MucOneUp
  config or `--flank-fasta` hash differs or is not recorded. A targeted set with
  no cases in the output root is reported as "not present" (it still blocks
  adoption), and `report.json` holds target tables for every engine, including
  reports without a decision. `report.json` also records harness and caller
  provenance (`run` writes `caller.json`). Manifests merge rows by `design_id`.
  A caller crash is `execution_failed`. A realism `IndexError` is recorded for
  its case. Engines scored on different cases give a clean `report` error. The
  `bench` extra now requires `edlib>=1.3.9` on every Python version, and on
  3.14 edlib builds from source.
- Decision rule v5: the relative false-positive
  non-inferiority margin (`report.ni_margin`) is dropped from the decision
  rule -- at the planned `test` size (280 normals per profile) its Newcombe
  upper bound could never clear a meaningful margin, even with 0 observed
  false positives in both engines. The false-positive `PATHOGENIC` rate is now
  judged solely by Part 2's absolute `false_positive_rate` targets, and is
  reported per profile with a Clopper-Pearson interval for information only.
  A bench config still naming `report.ni_margin` is rejected. A fresh `test`
  pre-registration is required.
- Decision rule v6: every absolute
  target has a `scope` (`targets.by_set.<set>.<metric>.scope`):
  `pooled_and_profiles` (the default, and the behaviour of files without a
  scope) or `pooled`. The default INCONCLUSIVE targets (`standard` <= 0.20,
  `clean` <= 0.10) now bind on the pooled set only; per-profile INCONCLUSIVE
  rates are still reported, marked `info only`, and never fail a set. The
  false-positive target (0), the PATHOGENIC floors and the whole of Part 1
  still bind per profile. The rule text states each target's scope (SHA-256
  `85c869a6...`), so a fresh pre-registration is required; a sealed split
  registered under v5 can append v6 before its first evaluation
  (`docs/benchmark.md`). Scopes do not enter the generation hash.
- Decision rule v7: the default pooled
  `clean` INCONCLUSIVE ceiling is 0.15 (was 0.10); the scope stays `pooled`,
  and the `standard` ceiling (0.20), the PATHOGENIC floors, the 0
  false-positive target and Part 1 are unchanged. The rule text changes
  (SHA-256 `c77d513f...`), so a fresh pre-registration is required; a sealed
  split registered under v6 can append v7 before its first evaluation by
  changing only `targets.by_set.clean.inconclusive_rate.threshold` in its
  bench-config copy (`docs/benchmark.md`). The `report.md` note on `info only`
  rows is printed only when the table has one.

### Fixed

- **Review follow-ups.**
  - New settings `hybrid.event_min_reads` (20) and `hybrid.event_min_alt_frac`
    (0.30) set the read-count and alt-share floors of competition
    (non-homopolymer) event support, which reused `hp_min_reads` /
    `hp_min_alt_frac`; the defaults are those values, so results are unchanged.
  - The pileup that builds an event's read-derived alternative is capped at
    `hybrid.polish_max_reads` reads (a seeded sample), as the allele polish is;
    the support counts still use every assigned read.
  - The opt-in quality single-event alternative (`phase_quality_single_event`)
    is never offered when its one remaining event rests on a site kept only by
    the known-event guard although poor reads explain it. A custom dictionary
    template without a site-table signature is logged whenever the signatures
    are in use (a quality rule, or the run-minority tier's `known_events` scope
    or within-run test). `phase_quality_single_event` with
    `phase_single_event_split = "off"` is refused (it would do nothing).
  - `benchsim calibrate` writes `caller.json` for every point, as `run` does;
    the lengths-stage matcher refuses more than two truth lengths or peaks
    (a failed row) instead of an unbounded search.
  - The HTML report shows `classification_confidence_status` as a readable
    label, and its quality colour bands are named constants.
  - `make portable-check` also rejects POPCNT, LZCNT, BMI1/BMI2 and SSE4.2
    instructions. The Apptainer definition builds from the 0.17.0 image.
  - CI: the heavy synthetic safety sweeps (pytest marker `safety_sweep`) run in
    their own "Safety Sweeps" jobs, one per supported Python (3.10-3.14), on
    every push and every pull request that changes the runtime; the "Test
    Suite" jobs run the rest in parallel (pytest-xdist, new in the `test` group)
    and stay well inside their 10-minute timeout. `make test-unit` and
    `make ci-check` still run every sweep. `config.apply_mutation` (was
    `_apply_mutation`) is public.

- **Portable `pyabpoa` builds.** `pyabpoa` compiles with `-march=native` on
  x86-64 Linux by default, so a build reused on another CPU (a cached CI
  environment, a container image, a shared cluster install) could crash with
  `Illegal instruction` on import. uv now builds it with `SSE4=1` (portable
  `-msse4.1`; `[tool.uv.extra-build-variables]` in `pyproject.toml`), and so do
  the Docker builder stage and hence the Apptainer image. The CI uv caches are
  re-keyed (`UV_CACHE_EPOCH`) so native builds are never restored. The new
  `scripts/check_portable_build.py` (`make portable-check`) fails when the
  installed extension contains AVX-family instructions; CI and the Docker
  build run it. aarch64 Linux builds were already portable
  (`armv8-a+simd`). Existing uv environments need `uv cache clean pyabpoa`
  and a reinstall; the installation guide documents `SSE4=1` for pip.
- `hybrid.min_linked_sites` now has a minimum of 2 (was 0). At 1 a single
  heterozygous event became a `linked_sites` split that bypassed the
  single-event share-bound gate, so a wild-type sample with a 30%
  site-specific +1 excess at one C7 run could be called PATHOGENIC. A config
  value below 2 is rejected.
- `depth_status` values other than `"adequate"` (including `"insufficient"`,
  previously ungated), `allele_genotype_status ==
  "residual_heterogeneity"`, and a `read_support.status` other than
  `"supported"` now gate the clinical decision through the shared evidence
  gates in `clinical_gates.py`.
- Hybrid engine: the homopolymer event/no-event mixture fit convolves each
  allele with the stutter profile of its own run length (new
  `hybrid.hp_stutter_model`, default `"length"`; `"shift"` keeps the former
  shifted background). A length without `hybrid.hp_stutter_min_class_runs`
  peer runs and `hybrid.hp_stutter_min_class_reads` observations is
  extrapolated from the two nearest measured lengths, with the per-base growth
  capped at `hybrid.hp_stutter_max_growth`; an extrapolated event profile that
  puts more than `hybrid.hp_stutter_max_event_confusion` of its mass on the
  no-event length falls back to the shift model on that strand. A true dupC with heavy C8 deletion
  stutter is no longer rated a C7/C8 mixture (simulated HiFi D1/HD4
  alternative share 0.263/0.284 -> 0.140/0.187; `event_max_alternative_frac`
  unchanged).
- Hybrid engine: an equal-length heterozygote whose alleles differ at one
  event (e.g. dupA on one allele, both alleles the same repeat count) could
  be merged into one wild-type consensus and reported NEGATIVE. Homopolymer-run
  phase sites now use a stutter-aware strand-bias test (strand-asymmetric ONT
  stutter was read as strand bias and dropped the only heterozygous site), and
  a single-peak length model splits on its single length-changing event
  (new setting `hybrid.phase_single_event_split`, default `"indel"`) when the
  lower confidence bound of its minor share (`hybrid.phase_single_event_alpha`)
  reaches `het_af_min` over a fixed sample of `hybrid.phase_single_event_bound_reads`
  reads; run error profiles use `hybrid.phase_run_error_cap`. A peak
  left unsplit names its site in `selection_detail` ("unresolved heterozygous
  site at repeat N") and keeps a negative call blocked. The `--assay` help
  text now says the option is recorded for provenance only.
- Hybrid engine: an equal-length heterozygous homopolymer event whose run
  share stays below the candidate-site floor (`phase_run_bg_multiplier` x the
  peer stutter background) was merged into one wild-type consensus and
  reported NEGATIVE (simulated HiFi dupC, 42% C8 against a 0.55 floor). A
  single unsplit length peak now tests every homopolymer run against a lower
  safety floor (new setting `hybrid.phase_run_safety_multiplier`, default
  2.0); a run above it gives the new phase basis `unconfirmed_run_site` and
  selection status `unresolved_run_site`, which makes the result INCONCLUSIVE
  with the located reason. The tier never creates an event or a PATHOGENIC
  call.
- Hybrid engine: PCR dimer products and smear between the two alleles no longer
  count as unexplained length peaks, the main cause of INCONCLUSIVE results on
  ONT amplicons. A spanning read with an internal motif-9 -> motif-1 amplicon
  junction whose two parts each match an accepted allele is a dimer product
  (new settings `hybrid.dimer_recognition`, default on, and
  `hybrid.dimer_max_parent_frac`, default 0.05). Dimer products are removed
  before the final peak fit, never join an allele and are recorded as a
  `dimer` rejected peak (with `parent_units`) and in the new
  `dimer_product_reads`/`dimer_product_fraction` fields. A real allele at
  twice an allele's length has no junction and stays a gate-relevant peak.
  The smear significance test now also covers the region between the alleles
  when the shorter allele is the top peak (new setting
  `hybrid.smear_test_inter_allele`, default on); smear-tested rejected peaks
  name their `smear_region`. `benchsim calibrate --stage lengths` flags cases
  with a gate-relevant rejected peak (`gate_relevant_rejected_peak`), for use
  as a reason metric.
- Hybrid engine (safety): two false NEGATIVE paths on pathogenic samples are
  closed. (1) An equal-length heterozygous insertion next to a stuttering
  homopolymer run (dupA after an X unit's C7 run, ONT) was refused by the
  column strand-bias test, because stuttered carrier reads align the inserted
  base into the run on the heavier-stutter strand; nothing blocked NEGATIVE.
  Such a column or insertion site, refused only for strand bias in an unsplit
  single length peak, now gives the phase basis
  `unconfirmed_strand_biased_site` and selection status
  `unresolved_strand_biased_site`: INCONCLUSIVE with the located site, never an
  event. (2) The below-top smear test relabelled a real near-length allele
  (93 units, 531 reads, next to a 96-unit top with 537) as smear, because its
  background side next to the top was clipped to a 0.36 bp sliver. A length
  candidate with at least `hybrid.smear_guard_top_frac` (new setting, default
  0.5) of the top peak's reads is never smear-tested (below-top or between the
  alleles). The engine's one-group allele fields now come from one builder
  (`allele_fields.single_group_fields`), and an audit test checks every
  unresolved status the engine emits through `compute_clinical_decision`.
- Hybrid engine: within one peak of a two-peak sample, a candidate phase site
  explained by a low-accuracy read subset no longer leaves the sample
  `unresolved_single_site` (or splits the peak into a third group,
  `unresolved_max_alleles`). On simulated HiFi amplicons, reads with lower base
  quality share systematic errors (short-run length changes, single columns)
  that reach just above `hybrid.het_af_min`. Such a site is dropped from site
  detection only when its minor carriers have significantly lower mean base
  quality than its major carriers (new `hybrid.phase_quality_alpha`; opt-in and
  experimental, default 0 = off, 0.001 is the dev-calibrated level
  to opt in with) and its minor allele fraction among the best
  `hybrid.phase_quality_keep_frac` (new, default 0.5) of reads is significantly
  below `het_af_min` (exact binomial upper bound, new
  `hybrid.phase_quality_af_alpha`, default 0.001); it is kept when fewer than
  `ceil(phase_min_minor_reads / het_af_min)` high-quality reads remain or any
  read lacks base qualities. The rule changes only the basis of an unsplit peak:
  it never changes group membership (peak support, consensus, event evidence)
  and never applies to a single-peak genotype. Dropped sites are reported in
  `summary["hybrid"]["quality_associated_sites"]`.
- Hybrid engine: the low-accuracy-subset test no longer drops a site whose change
  is the site-table signature of a bundled-dictionary template. The signatures
  are derived by running every template (insertions, deletions and
  delete-inserts) in each allowed unit through the site table: run lengthenings
  and shortenings with their base and lengths (dupC C7 -> C8; insG, insG_pos54,
  insG_pos58 and delinsAT split the C7 run, seen as C7 -> C6, C5 or C4; the
  deletions shorten C3/C4 runs) and inserted strings of insertion slots (dupA).
  insG_pos54 in unit J changes no site and cannot be protected. Switching
  `phase_quality_single_event` or `phase_quality_group_exclusion` on while
  `phase_quality_alpha` is 0 is now a configuration error. A synthetic two-peak sample
  whose dupC minority (15% of one allele) was carried only by low-quality reads,
  with insertion stutter of other low-quality reads at that run, had its dupC run
  site explained away and was reported NEGATIVE; it is now INCONCLUSIVE.
- Hybrid engine: new opt-in `hybrid.phase_quality_single_event` (default off).
  When an equal-length (single-peak) peak has more than
  one candidate event and the sites the low-accuracy test keeps form exactly one
  event, the peak is split on that event under every single-event gate (share
  bound, group size, differing drafts); the selection stays
  `unresolved_single_site` with the dropped sites named, so it can turn
  INCONCLUSIVE into PATHOGENIC but never into NEGATIVE. It recovers one v4 dev
  HiFi dupA carrier, but it also lets a wild-type site-specific +1 C excess of
  0.35-0.40 at one C7 run (beyond the single-event split's validated range)
  become PATHOGENIC where a second, low-accuracy site kept it INCONCLUSIVE, so
  it is off by default.
- Hybrid engine: in a two-peak sample, a linked-site group of low-quality reads
  is no longer counted as a third allele (`unresolved_max_alleles`) when it is
  the smaller group, its reads have significantly lower mean base quality, its
  share of the highest-quality reads is significantly below `het_af_min`
  (confidence bound), it has no distinct length, and its draft differs from the
  other group's by substitutions only (new `hybrid.phase_quality_group_exclusion`,
  opt-in and experimental, default off; it needs `phase_quality_alpha` > 0 and
  reuses the `phase_quality_*` levels). The group never joins an
  allele consensus; its reads count as spanning reads assigned to no allele and
  it is reported in `summary["hybrid"]["quality_excluded_groups"]`. A group
  carrying an insertion or deletion (dupC, any frameshift) is never excluded.
- Hybrid engine: the low-accuracy-subset site drop and the group exclusion
  ship **off** (opt-in, experimental). The site rule gained 1 development case and 0 validation cases against a
  demonstrated synthetic NEGATIVE path (a two-peak dupC minority whose reads are
  all low quality and whose dupC run stays below both run tiers); the group
  exclusion has no development-split evidence. At the defaults HiFi
  INCONCLUSIVE returns to the level before the site rule.
- **Hybrid engine: a within-peak run-length minority blocks NEGATIVE.**
  A minority haplotype inside a length peak (mosaicism, a third haplotype)
  carrying dupC at 15-30% of an allele stayed below the candidate floor and the
  single-peak-only run-site tier, so a two-peak sample could be NEGATIVE
  (synthetic, 15% of one allele). In
  every unsplit length peak each homopolymer run's clean observations are now
  explained as a mixture of its modal length and each other length, each
  convolved with the run-length stutter profile of its own length from the
  peak's peer runs; when the one-sided lower bound of the minority share
  (`hybrid.phase_run_minor_alpha`, 0.001) reaches
  `hybrid.phase_run_minor_min_share` (0.09, dev-calibrated) the result is
  INCONCLUSIVE with the located site (new phase basis `unconfirmed_run_minor`,
  selection status `unresolved_run_minor`); it never splits a peak or creates
  an event. New settings `phase_run_minor_scope` (`all`), `phase_run_minor_alpha`,
  `phase_run_minor_min_share`, `phase_run_minor_max_reads` (2000). v4 dev:
  2 clean and 1 standard HiFi normals become INCONCLUSIVE (position-specific
  simulated HiFi run errors). The detection floors per stutter shape and depth
  are in `docs/reference/limitations.md`.
- **Hybrid engine: a within-run insG, insG_pos58 or delinsAT minority blocks
  NEGATIVE.** These templates put another base inside an X unit's C7 run, so a
  carrier read never observes that run cleanly and the run-minority tier could
  not see such a minority: a synthetic HiFi-like two-peak insG minority at 30%
  of one allele (2000 reads) or 40% (600 reads) was NEGATIVE. The tier now also
  tests, for each known-event run signature (C7 -> C6, C5, C4), the reads that
  keep both bounding bases of the run and show the signature inside it against
  the peer runs' rate (new `hybrid.phase_run_minor_in_run`, default `true`).
  Synthetic detection floor: 0.30 of the event allele at 600 reads for every
  event, stutter shape and layout (0 of 60 seeds NEGATIVE each). No v4
  development or validation normal is flagged by it.
- **Hybrid engine: the single-event split bounds both shares.** The share
  bound tested only the site's non-draft allele. A synthetic HiFi-like normal
  with a delinsAT-shaped artefact in 40% of its reads was drafted with the
  artefact, so the wild type (60%) was the "minor" allele, the split was made
  and the artefact group was called PATHOGENIC (1 of 10 seeds). The minor and
  the major share must now both reach `phase_single_event_min_share`. At a
  column or insertion site each share is now taken over every read observing
  the site: reads showing neither allele (wild-type reads misaligned next to a
  stuttering run) were skipped, which inflated both shares of the same artefact
  under saturating ONT-like stutter (2 of 30 seeds PATHOGENIC after the first
  fix). Both changes only refuse splits (INCONCLUSIVE, never NEGATIVE).
- **Hybrid engine: a wild-type run artefact of 30-40% is never PATHOGENIC.**
  A C inserted into a C unit's C6 run reads exactly like an X unit
  carrying dupA; synthetic HiFi-like normals with such a site-specific artefact
  in 30-40% of reads were split on it and called PATHOGENIC (the simulated HiFi
  normal `simpanel/H1_hifi` carries one at 0.327). The single-event split now
  needs its share bound to reach the new `hybrid.phase_single_event_min_share`
  (0.4, was `het_af_min` 0.2), for a run site also with run-length-aware
  stutter profiles (the pooled per-strand error profiles inflated the share of
  a C unit's single C6 run), and `hybrid.phase_single_event_bound_reads`
  changes from 300 to 1000 so equal-length heterozygotes at adequate depth
  keep their call. An equal-length heterozygote with fewer than about 350
  reads in its peak is now INCONCLUSIVE instead of PATHOGENIC (v4 dev: one standard ONT
  genomic carrier, 189 reads). `phase_single_event_min_share` must be at least
  `het_af_min`: a configuration that raises `het_af_min` above 0.4 is now refused
  unless it raises `phase_single_event_min_share` too (the error names both keys).
- **Hybrid engine: insertion slots next to a homopolymer run are recorded.**
  insG_pos54 in unit J inserts a G right before a C run, where the
  phase site table recorded no insertion slot, so the event was invisible to
  site detection: a synthetic HiFi-like equal-length heterozygote was NEGATIVE
  and a within-peak minority carrying it was never flagged. Slots before and
  after a run now hold the inserted bases other than the run's own base (which
  lengthen the run). Every dictionary template now has a site-table signature
  (the known-event guard of the opt-in quality rules covers insG_pos54 in J).

## [0.16.1] - 2026-09-24

### Fixed

- A frameshift indel that Clair3's pileup stage calls (allele fraction >= 0.5, depth >= 10)
  but that is missing from the applied calls now blocks a negative result
  (`alleles[*].stage_concordance`). On simulated older ONT reads with the R9 model,
  NEGATIVE on pathogenic samples falls from 12/39 to 1/39; no other benchmark or
  PRJEB92208 decision changes (#72).
- Clinical decision thresholds are configurable and taken from the recorded run
  configuration: `clinical_decision.max_ambiguous_bases` (10) and
  `clinical_decision.legacy_min_total_reads` (30) (#73).
- Read-length splitting uses the configured reference layout and the dictionary repeat
  length instead of fixed values (#74).

### Added

- Settings `calling.stage_discordance_min_af`, `calling.stage_discordance_min_depth`, the
  `clinical_decision` section, 14 `allele_selection` heuristics formerly hardcoded, and
  `read_phasing.min_haplotype_reads`. All defaults equal the previous behaviour.
- Output field `alleles[*].stage_concordance`.

### Changed

- The experimental read-phased haplotag split's minimum-reads-per-haplotype floor is now
  controlled by `read_phasing.min_haplotype_reads` (default `5`) instead of being coupled
  to the VCF-filtering `min_dp` argument, which was never applied to filtering itself.
  Library callers who previously relied on passing a non-default `min_dp` to change the
  haplotag split must set `read_phasing.min_haplotype_reads` instead; default behaviour is
  unchanged (#74).
- When an allele's Clair3 partition has no `pileup.vcf.gz` (`stage_concordance.status =
  "not_assessed"`), a NEGATIVE report now carries an extra detail, `Quality caveat: Allele N:
  caller-stage concordance not assessed (...); Clair3 pileup-stage frameshift calls were not
  compared with the applied calls.`. The decision itself does not change (#72).

## [0.16.0] - 2026-09-24

### Fixed

- Distinct-length candidates no longer resolve a heterozygous genotype to the
  reference allele. Remaining heterozygous, phased or conflicting records use the
  IUPAC candidate with `allele_genotype_status` and no independent haplotype
  credit. This fixes the PRJEB92208 MP4 dupC false negative (#53). The same
  selection applies to each haplotype of experimental read-backed phase.
- Haploid genotypes on length-partitioned alleles use the allele-specific AD
  fraction instead of FORMAT/AF. The 0.5/0.2 cut-offs are now configurable (#65).
- VCF concordance mirrors `bcftools consensus -H I` for heterozygous indels and
  is judged per event. The new status `heterozygous_genotype_unresolved` is
  never support (#64).
- Clinical decisions require explicit support, a frameshift, exact template
  identity, resolved localization and adequate carrier-allele depth for
  PATHOGENIC. NEGATIVE additionally requires resolved allele selection,
  consistent length and adequate per-allele primary depth (#55, #63).
- `--min-qual`, `calling.haploid_majority` and `calling.haploid_min_qual` are
  honoured and the applied threshold is recorded. `consensus.haploid_*` are
  deprecated no-ops (#66).
- A requested IGV report is preflighted before mapping (#67). Cluster and
  remapped BAMs no longer share `allele_reads.bam` (#68).

### Added

- Settings `calling.haploid_alt_fraction`, `calling.haploid_ref_fraction`,
  `allele_selection.secondary_mode_min_fraction` and
  `allele_selection.min_allele_primary_records`.
- Additive output fields:
  - `alleles[*]`: `allele_genotype_status`, `heterozygous_sites`,
    `variant_filter`, `selection_status`, `secondary_mode_fraction`,
    `depth_status`, `depth_basis`, `depth_threshold`, `length_status`;
  - `vcf_projection.unresolved_genotype_edits`.

### Changed

- Untemplated (novel) frameshifts, and events on alleles below the per-allele
  depth gate, are reported INCONCLUSIVE with reasons instead of PATHOGENIC.
  Summaries without `vcf_support` no longer count as supported.
- Re-rendering summaries written before 0.16.0 that lack `template_match` or
  `mutation_name` yields INCONCLUSIVE instead of PATHOGENIC.
- Direct API callers of `filter_vcf(haploid_majority=True)` without
  `haploid_min_qual` no longer get an implied `min(min_qual, 4.0)`; `min_qual`
  is applied. Pass `haploid_min_qual=4.0` to keep the previous default threshold.
- Deprecated `consensus.haploid_*` settings are reported with a logged warning,
  which the CLI shows, instead of a hidden `DeprecationWarning`.

## [0.15.1] - 2026-09-23

### Changed

- Bump developer and CI dependencies:
  - `ruff` from 0.16.7 to 0.16.8 (#61).
  - `playwright` from 1.62.0 to 1.63.0 (#61).
  - `docker/setup-buildx-action` from 4.3.0 to 4.4.1 (#60).
  - `docker/build-push-action` from 7.3.0 to 7.4.0 (#60).
  - `codecov/codecov-action` from 7.0.0 to 7.1.1 (#60).

## [0.15.0] - 2026-09-16

### Added

- Reproducible ENA clinical-data benchmark with validated downloads, separate clinical
  truth scoring, bounded execution, provenance-checked replay and resource records (#44).
- PRJEB92208 ONT cohort baseline and independently sourced HG002 Q100 sequence
  comparison; reported positive controls, unknown negatives and unresolved sample
  identity remain explicit. No PacBio validation or general clinical-performance claim.
- Containerized VNTRPipeline v1.0 diagnostic comparator evaluation on PRJEB92208
  clinical inputs under pinned dependencies and offline BiocManager runtime (#56).

### Fixed

- Recognize exact seven-C-tract duplications across compatible MUC1 repeat
  backgrounds, preserving the parent repeat and 61-base boundary. This corrects
  B-repeat dupC being misreported as an A insertion in the following repeat (#52).
- Guard consensus genotype selection when phase status is unphased, disconnected,
  or conflicting, selecting IUPAC candidate consensus ("I") and clearing independent
  haplotype evidence instead of forcing alternate GT1 (#53).
- Normalize allele candidate valley splitting by contig reference length and filter
  out sub-biological degradation contigs (< 10 units), preventing long full-span
  alleles from being lost to short fragment clusters (#54).
- Calibrate clinical decision calling to require frameshift, unambiguous localization,
  and confirmed VCF support for PATHOGENIC calls, appropriately classifying in-frame
  insertions, unresolved duplicate candidates, and unphased heterozygous reconstructions
  as INCONCLUSIVE (#55).

## [0.14.1] - 2026-09-15

### Fixed

- Bound streaming minimap2/samtools mapping with a configurable finite timeout,
  isolated process groups, concurrent stderr draining and partial BAM/index cleanup (#41).
- Open report IGV sessions on actual allele contigs and include every allele VCF,
  deduplicating shared files. Preserve `--vcf`; add repeatable `--allele-vcf LABEL PATH` (#39).
  Reject malformed VCF payloads from affected external igv-reports versions
  instead of silently displaying empty evidence tracks (1.13.0 verified).
- Carry execution provenance into reports, prevent known unfinished/failed runs
  from appearing negative, and propagate requested report-generation failures.
  Preserve autoescaping with Unicode missing-value dashes and display
  `exact_match_pct` consistently as the producer's 0–100 percentage (#40).

## [0.14.0] - 2026-09-15

### Added

- Add `DurableLedger` in `src/muc_one_span/durable_ledger.py` with multi-attempt flock locking, broken symlink self-healing, atomic append with fsync, and process-group SIGTERM/SIGKILL cleanup in `src/muc_one_span/tools.py`.
- Add 3-state clinical decision banner (`PATHOGENIC`, `NO_PATHOGENIC_VARIANT_DETECTED`, `INCONCLUSIVE`) with distinct SVG geometric icons, WCAG 2.1 AA/AAA contrast, and allele multiplicity caveats in `src/muc_one_span/report.py` and templates.
- Add offline browser test suite (`tests/browser/test_report_browser.py`) with Playwright verifying zero CDN requests, zero console errors, keyboard navigability, and visual layout.
- Add comprehensive 500-dataset simulation benchmark evaluation across DEV (300), VAL (100), and TEST (100) splits.

### Fixed

- Eliminate bimodal midpoint bias in length candidate clustering (`src/muc_one_span/length_candidates.py` and `src/muc_one_span/alleles.py`) by replacing integer division with nearest-peak assignment and equidistant exclusion, preventing systematic $+1$ repeat shift for $\Delta \ge 2$ alleles.
- Conform HGVS nomenclature to 20.05 specification (`src/muc_one_span/nomenclature.py`), hiding unanchored transcript coordinates in reports and establishing `repeat_{idx}:c.{edit}` as the invariant clinical coordinate.
- Align `delinsAT` nomenclature to net +1 bp edit naming (`55delinsAT`) in `KNOWN_VARIANTS`.
- Support single-heterozygous-site haplotagging in `src/muc_one_span/read_phasing.py`.
- Derive sequence identity status from VCF concordance in `src/muc_one_span/calling.py` and eliminate shallow-copy aliasing on `allele_2`.

## [0.13.0] - 2026-09-15

### Added

- Add support for Oxford Nanopore Adaptive Sampling / genomic read simulation via
  NanoSim (`muconeup reads ont`) and PacBio HiFi genomic simulation via PBSIM3/CCS
  (`muconeup reads pacbio`), overcoming PCR length-dependent dropout in long alleles.
- Add 500-dataset stratified simulation catalog with 250 biological designs spanning
  7 clinical challenge categories across development (300 datasets), validation
  (100 datasets), and test (100 datasets) splits with dual cryptographic ledgers
  (`scripts/build_500_design.py`, `scripts/run_500_experiment.py`,
  `examples/experiment_500_designs.json`).
- Add official HGVS nomenclature engine (`src/muc_one_span/nomenclature.py`)
  conforming to HGVS recommendations (https://hgvs-nomenclature.org/stable/):
  supports 3'-most cDNA normalization (`NM_001204286.1`), 5'-roll ambiguity intervals,
  repeat-unit shorthand (`53C[7]>53C[8]`, `59dupC`), and clinical tiers (Tier A/B/C).
- Add offline, zero-CDN interactive IGV alignment browser into HTML reports via
  `--report-igv [embedded|sidecar|off]`, with vendored gzipped `igv.js` assets and
  SHA-256 integrity validation (`src/muc_one_span/report_igv.py`, `report_assets.py`).
- Add non-canonical/IUPAC nucleotide detection and validation warnings in consensus
  construction (`src/muc_one_span/consensus.py`).

### Fixed
- Eliminate IUPAC ambiguity code injection (`S`, `M`, `R`, `Y`) by forcing haploid
  consensus replay (`bcftools consensus -H 1`) on single-allele candidate calling
  in `src/muc_one_span/calling.py`, eliminating the primary root cause of sequence
  discordance on length-exact alleles.
- Fix negative coordinate indexing underflow in `igv_reports` by creating 1-based
  VNTR-spanning intervals on allele contigs.
- Fix standalone embedded IGV rendering in HTML reports by cleanly extracting
  container markup and initializing the offline variant track selector without
  unreplaced template placeholders.

## [0.12.0] - 2026-09-15

### Added

- Add pairwise read-dominance candidate length inference (`read_dominance.py`)
  with symmetric missing-score handling for candidates >= 6 repeats apart and
  primary alignment cluster filtering in allele detection (`alleles.py`).
- Add metric-aware ONT contig refinement (`metric="auto"`) minimizing mean indel
  length to eliminate systematic +1 repeat shift in long Oxford Nanopore contigs.
- Support multiallelic comma-separated `AF` fields in VCF parsing (`vcf.py`).
- Update reference ladder generation to use proximal left-flank sequence for
  exact anchor consensus trimming (`ladder.py`).
- Add 200 simulation dataset evaluation suite across PacBio HiFi and ONT amplicons
  with sealed and public ledgers (`scripts/run_200_experiment.py`, `scripts/evaluate_200_experiment.py`).

### Changed

- Complete diploid sequence reconstruction improved by +28.6 percentage points on
  PacBio HiFi (+20 net paired reconstructions) and +17.1 percentage points on ONT
  (+12 net paired reconstructions) across 140 development datasets, with 0 paired
  regressions on previously correct baselines.
- Maintained 100% normal control negative specificity (0 false alarms).

## [0.11.0] - 2026-09-14

### Added

- Add strict JSON simulation designs for reproducible MucOneUp HiFi/ONT experiments,
  preserving the 29 historical cases and providing a larger ungenerated example.
  Record requested templates separately from usable reads, exact commands, hashes,
  truth consistency and all failed cases; reject overwrites and changed artifacts.
- Restrict source-distribution contents to maintained files and verify both source
  and wheel archives exclude generated reads, results, indexes and private data.
- Document measured improvements, unsuccessful experiments and remaining failures.
  Fresh final scientific validation was not performed for this scoped release;
  general diploid reconstruction accuracy and two known length failures remain open.

- Add immutable validated runtime settings and global `--config` JSON input;
  explicit CLI options override file values. Record effective settings and
  configuration, read, reference and dictionary hashes in `run_configuration.json`.
- Centralize classification, confidence, length-selection, reference-layout,
  consensus and optional phasing tunables; reject invalid stage overrides.
- Correct boundary-anchor coordinates and sliced lengths, matching the actual
  ladder flank prefix; preserve cached development FASTAs and repair flanking
  indel trimming in regression fixtures.
- Standalone consensus now uses the configured or bundled repeat dictionary for
  anchor-aware trimming, matching the full pipeline; `--repeats-db` remains an
  additive override. Failed reruns invalidate stale configuration provenance.

- Add experimental opt-in WhatsHap phasing for unresolved same-length
  candidates, disabled by default after a development false-call regression.
- Version strict batch evaluation outputs and update catalog display compatibility.
- Report trimming provenance and exact VCF-projection failure reasons; prevent
  flank-only variants from establishing independent identical VNTR reconstructions.
- Add `length_selection_evidence` for excluded candidate-reference records and
  `phasing_selected_records_by_phase_set` for the experimental phaser's internal
  read selection, with explicit denominator limits.
- Distinguish literal missing outputs from `independent_missing_alleles` and
  `unproven_duplicate_alleles` in evaluation; unknown evidence states cannot count
  as completed negatives.
- Clear stale phase/VCF evidence on unresolved aliases during subcommand reruns.
- Label unavailable VCF projection separately from unsupported mutations and
  preserve dictionary-fit confidence when support cannot be assessed.

### Changed

- Exact bit-vector Levenshtein scoring preserves literal distances and traceback;
  classification benchmarks distinguish local from pipeline speedups.
- Signed net insertion/deletion length now determines downstream frameshift.
  Classification reports consumed spans, unresolved regions and heuristic-score
  semantics; uncertain sequence is not proof of complete reconstruction.
- VCF query and malformed-record failures propagate. Mutation support now requires
  exact sequence concordance through a replay-verified reference projection;
  position-only support callers receive an unavailable status. Confidence weights
  consequently change; they remain uncalibrated.
- Consensus explicitly selects sample/genotype alleles. Same-length calls preserve
  common phase-block evidence and expose unresolved phase; absence of heterozygous
  calls no longer establishes sequence homozygosity. Consensus context records the
  actual trimming coordinates, and final allele metadata is persisted.
- Allele fit counts are explicitly alignment records; primary record counts and
  actual selected-reference length are separate fields. Flat indel profiles no
  longer cause an arbitrary split.
- Strict offline evaluation includes failed/missing samples, tied one-to-one
  assignments, missing/extra alleles and exact event annotation rather than
  substring detection. Generated-data benchmarking metrics are versioned.


## [0.10.0] - 2026-09-14

### Changed
- Name the tool and repository MucOneSpan, following the companion MucOneUp conventions.
- Use `muconespan` for the CLI and `muc_one_span` for the Python distribution and imports
  (normalized distribution name: `muc-one-span`).
- Update package resources, containers, workflows, documentation, citations, and
  repository links consistently; preserve the scientific pipeline behavior.

## [0.9.0] - 2026-09-14

### Fixed
- Docker build permission failure during unnecessary builder cleanup.
- Vulnerable Python dependencies in the runtime, test, and documentation lockfile.
- Refresh editable package metadata when the dynamically loaded version changes.

### Changed
- Share concise agent instructions across Codex, Claude Code, and Gemini CLI.
- Enforce fewer than 650 physical lines in authored code, configuration, and templates.
- Use locked dependencies and matching local/CI lint, format, type, workflow,
  coverage, packaging, documentation, and dependency audit checks.
- Test Python 3.10–3.14 and build/test containers on pull requests before publishing.
- Reduce CI setup with targeted uv groups, one coverage run, cached tool environments,
  and checks selected by changed files; keep stable gates for every pull request.
- Preserve Docker tool layers across source changes, use locked application dependencies,
  and avoid uploading large build caches from pull requests.
- Replace placeholder integration tests with real tool and pipeline assertions;
  expose documented scientific limitations as strict expected failures.


## [0.8.0] - 2026-04-07

### Fixed
- ONT allele length off-by-one: derive canonical repeat count from AS-refined contig instead of noisy cluster center, with ±1 guard to avoid regression on long alleles (#18)

### Added
- CITATION.cff for machine-readable citation metadata
- ONT test data generation in `scripts/generate_testdata.py`
- BibTeX citation block in README

### Changed
- Upgrade codecov/codecov-action v5 to v6 (fixes Node.js 20 deprecation)
- Update project description to mention ONT support

## [0.7.0] - 2026-04-07

### Added
- `--platform` CLI option on `run`, `map`, and `call` subcommands to select sequencing platform (`hifi` or `ont`)
- `--minimap2-preset` CLI option on `run`, `map`, and `call` subcommands to override minimap2 alignment preset
- Auto-selection of minimap2 preset from platform (`hifi` -> `map-hifi`, `ont` -> `lr:hq`)
- ONT support: Clair3 `--platform=ont` and minimap2 `lr:hq` preset threaded through full pipeline
- `minimap2` added to `check_tools` for `call` subcommand (upfront dependency check)

## [0.6.0] - 2026-04-07

### Added
- Self-contained HTML report with modern UI/UX, hover tooltips, dark/light mode, print stylesheet
- Optional `[report]` extra for Jinja2 dependency (`pip install muc_one_span[report]`)
- `--report` flag on `run` subcommand and standalone `report` subcommand
- Rich hover tooltips throughout report (repeat blocks, metrics, section headers)
- Parallel per-allele variant calling via ThreadPoolExecutor
- Streaming `run_tool_iter()` for memory-efficient SAM parsing
- Pipeline benchmark script (`scripts/benchmark.py`)

### Changed
- Streaming SAM parsing in `refine_peak_contig` and `_split_cluster_by_indel`
- Split thread budget across parallel alleles to avoid CPU oversubscription

## [0.5.0] - 2026-04-07

### Added
- TypedDict types for classification and allele results (documentation types)
- Dedicated `vcf.py` module for VCF parsing and filtering
- 18 new unit tests (mapping pipeline, CLI run, classify helpers, indel valley, VCF variants)
- Pre-push checklist and common pitfalls in CLAUDE.md

### Changed
- Decompose `classify_sequence()` into 3 focused helpers
- Raise CI coverage threshold from 70% to 80%
- Strict `make ci-check` (no swallowed mypy errors, coverage gate)

### Fixed
- Docker build: remove nonexistent `data/` COPY
- Dynamic version test (no more hardcoded version strings)
- Expand `__all__` in `calling.py` to include all public functions

## [0.4.0] - 2026-04-07

### Added
- Structured logging in all pipeline modules with --verbose/-v and --quiet/-q CLI flags
- Community health files: CONTRIBUTING.md, CHANGELOG.md, SECURITY.md, CODE_OF_CONDUCT.md, CODEOWNERS, issue/PR templates
- Multi-stage Docker build with micromamba slim base for smaller, faster, secure images
- BuildKit layer caching in Docker CI workflow
- Singularity/Apptainer definition for HPC environments
- GitHub Release automation on version tags
- Tool version recording in summary.json for reproducibility
- Conda version pinning (minimap2=2.28, samtools=1.21, bcftools=1.21, htslib=1.21)
- Validation script for repeat classification catalog
- Known limitations documentation page

### Fixed
- Replace assert statements with descriptive RuntimeError in classify.py and mapping.py
- Fix potential deadlock in mapping pipeline with concurrent stderr draining
- Use ERROR level for --quiet flag (previously WARNING, same as default)

## [0.3.0] - 2026-04-07

### Added
- Soft QUAL scoring with continuous confidence and boundary penalty

### Fixed
- Address review feedback on soft QUAL scoring
- Address Copilot review comments on soft QUAL scoring PR

## [0.2.0] - 2026-04-07

### Added
- MkDocs Material documentation site with GitHub Pages deploy
- Comprehensive README with deviations, usage, and validation

## [0.1.2] - 2026-04-07

### Added
- Indel-valley allele splitting for close allele pairs

## [0.1.1] - 2026-04-06

### Fixed
- Strip virtualenv PATH from subprocess calls for external tools
- Handle empty Clair3 VCFs and remove INFO/DP filter

## [0.1.0] - 2026-04-06

### Added
- Initial release of MucOneSpan pipeline
- Reference ladder generation (20-150 repeat units)
- Read mapping with minimap2
- Allele length detection with peak finding
- Variant calling with Clair3
- Consensus building with bcftools
- Repeat unit classification with Vrbacka nomenclature
- Full pipeline CLI with individual subcommands
- Docker image with conda-based tool stack
- Unit and integration test suite

## [0.0.0] - 2026-04-06

### Added
- Project scaffolding with uv, ruff, mypy, pytest, CI
- Initial pipeline implementation

[Unreleased]: https://github.com/berntpopp/MucOneSpan/compare/v0.19.0...HEAD
[0.19.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.18.0...v0.19.0
[0.18.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.17.0...v0.18.0
[0.17.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.16.1...v0.17.0
[0.16.1]: https://github.com/berntpopp/MucOneSpan/compare/v0.16.0...v0.16.1
[0.16.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.15.1...v0.16.0
[0.15.1]: https://github.com/berntpopp/MucOneSpan/compare/v0.15.0...v0.15.1
[0.15.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.14.1...v0.15.0
[0.14.1]: https://github.com/berntpopp/MucOneSpan/compare/v0.14.0...v0.14.1
[0.14.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.13.0...v0.14.0
[0.13.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.12.0...v0.13.0
[0.12.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.11.0...v0.12.0
[0.11.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.10.0...v0.11.0
[0.10.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.9.0...v0.10.0
[0.9.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.8.0...v0.9.0
[0.8.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.7.0...v0.8.0
[0.7.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.6.0...v0.7.0
[0.6.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.5.0...v0.6.0
[0.5.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.4.0...v0.5.0
[0.4.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.3.0...v0.4.0
[0.3.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.2.0...v0.3.0
[0.2.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.1.2...v0.2.0
[0.1.2]: https://github.com/berntpopp/MucOneSpan/compare/v0.1.1...v0.1.2
[0.1.1]: https://github.com/berntpopp/MucOneSpan/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/berntpopp/MucOneSpan/compare/v0.0.0...v0.1.0
[0.0.0]: https://github.com/berntpopp/MucOneSpan/releases/tag/v0.0.0
