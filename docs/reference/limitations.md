# Known Limitations

!!! note "Engines"
    Since 0.17.0 the [hybrid engine](#hybrid-engine) is the default. The
    sections from "Allele Length Detection" to "Variant support and
    confidence" describe the **deprecated ladder engine** (`--engine ladder`,
    minimap2 + Clair3 + bcftools), which stays available until a later release
    removes it (see the [migration guide](../guides/migration.md)). Its
    measured behaviour is unchanged by 0.17.0 except for two gates: a ladder
    run where one allele's depth is `not_assessed` while another's is assessed
    is now INCONCLUSIVE (0.16.1: NEGATIVE) and a frameshift on the
    `not_assessed` allele is no longer PATHOGENIC; any unknown depth status
    fails closed when a `depth_basis` is present; and the unresolved-selection
    reason no longer prints `secondary mode fraction None`.

## Allele Length Detection

### Discrete Repeat-Unit Length Errors

When length detection fails on called alleles, the error is almost exclusively in discrete integer multiples of 1 VNTR unit ($\pm 1$ repeat = $\pm 60$ bp, rarely $\pm 2$ to $3$ repeats). Because the reference ladder contigs are generated in discrete 60 bp steps, alignment peak finding and contig assignment naturally snap to repeat unit boundaries.

### Homozygous Same-Length Alleles and Read-Dominance Testing

When both alleles share the same repeat count (e.g. 60/60) or differ by a narrow gap (1–3 repeats), naive peak splitting or valley thresholding can over-split reads. In v0.12.0, pairwise read-dominance scoring (`read_dominance.py`) requires a calibrated affine-gap score margin ($\delta = 43$ HiFi, $42$ ONT) and a minimum count of dominant spanning reads ($\ge 3$ HiFi, $\ge 4$ ONT) before accepting a second allele. If the margin or support floor is not met, the pipeline conservatively reports a single candidate with multiplicity unresolved rather than forcing a false split.

### Extreme PCR Bias (Asymmetric Alleles and Amplicon Dropout)

In PCR amplicon mode with highly asymmetric allele pairs (e.g., 25/140, 20/90, 30/120), PCR exponential amplification heavily favors the shorter fragment. At typical template depths (e.g. 60 templates), the longer allele frequently yields only 0–1 usable reads. Because the pipeline enforces strict evidence floors to protect normal homozygous controls from false splitting, it correctly withholds calling the longer allele. In benchmark evaluations, an uncalled second allele appears as a missing prediction, producing an apparent error equal to the full allele gap (e.g. $\Delta = 115$ repeats / $6,900$ bp).

### Non-Spanning Read Limitations in Whole-Genome ONT Sequencing

In whole-genome sequencing (without targeted PCR amplicons), sequencing reads are randomly sheared across the genome with read-length distributions typically capped below 8–10 kb (e.g., 7.5 kb in standard NanoSim simulation profiles). Because real-world *MUC1* VNTR alleles span 3,000–7,000 bp and require several hundred base pairs of unique flank sequence on both sides to anchor assembly, the vast majority of whole-genome ONT reads start or terminate inside the VNTR array. Consequently, while whole-genome ONT demonstrates 100% normal control specificity (zero false alarms), its sensitivity to detect pathogenic variants in long alleles is constrained (~12–23% event recall) unless ultra-long reads (>20 kb) or targeted amplicon enrichment are employed.

On non-spanning whole-genome ONT reads, allele detection collapses reads across
the whole reference ladder into one cluster in 23/30 and 26/30 simulated
designs, and the reported length is more than 20 repeat units too long in
25/30 and 29/30 designs (0 false positives, 0 false negatives; every affected
case is reported INCONCLUSIVE, never a false PATHOGENIC or NEGATIVE). The
ladder caller is built and validated as a targeted amplicon caller. On
non-spanning genomic reads, its INCONCLUSIVE result on these designs is the
expected, correct outcome, not a defect: interpreting a genomic MUC1 VNTR
result requires either an amplicon assay or a purpose-built genomic mode,
neither of which this release provides.

## Variant Calling

### Long VNTR Alleles (>100 repeats)

Clair3 has reduced sensitivity for detecting 1bp insertions within very long tandem repeat regions (>6kb). For alleles with >100 repeat units, single-nucleotide frameshifts (e.g., dupC) may not be detected by Clair3, leading to false negatives.

**Affected test samples:**
- `sample_dupc_100_120`: dupC mutation in 100-repeat allele not detected
- `sample_long_120_140`: mutations in 120+ repeat alleles not detected

### Haploid allele-fraction rule minimum informative depth (#70)

The AD-fraction haploid rule (`calling.haploid_alt_fraction`/`haploid_ref_fraction`) now enforces `calling.haploid_min_informative_ad` (default `3`, integer >=1) and rejects negative `FORMAT/AD` entries as uninformative. When an unphased single-allele call has total informative `AD < haploid_min_informative_ad`, `filter_vcf` rewrites `GT` to `./.` and sets `FILTER=LowSupport` instead of emitting a `PASS` haploid call on very few reads.

### Boundary Repeat Mutations

Mutations detected in the last 3 repeat units of an allele receive a boundary penalty (0.5x confidence multiplier) because these positions are prone to alignment artifacts at the VNTR boundary.

## Classification

### Novel Repeat Types

Repeat sequences with >2 base substitutions from any known type are classified as `novel_repeat`. These may represent true biological variation or alignment/sequencing errors. The edit distance and identity percentage are reported for manual review.

### Unresolved segmentation

Poor-fitting windows and trailing sequence are reported explicitly. After an
uncertain window, repeat localization can be ambiguous even when the classifier
consumes the sequence. The previous gap-as-repeat recovery is not a reliable
biological reconstruction. An opt-in strict segmentation experiment retains
exact suffix evidence without inventing a repeat index, but is disabled by default
because it lost known events in development replay.

### Sequence vs. Length Discordance in Consensus Reconstruction

In diploid benchmarking, called alleles frequently achieve 100% exact repeat count (`count_exact: true`, $\Delta = 0$ bp) while failing strict nucleotide sequence identity (`sequence_exact: false`). The sequence edit distance is typically small (1 to 3 base pairs across the entire 3,000–6,000 bp array).

Empirical root-cause analysis across the simulation and validation cohorts reveals:

1. **IUPAC Ambiguity Codes from Clair3 `0/1` Calls (95.3% of mismatches):**
   The reference ladder contigs are composed of canonical `X` repeat units. Real alleles contain variant repeat units (`A`, `B`, `C`, `D`, etc.) that differ from `X` by 1–2 SNPs. When reads partitioned for an allele are aligned to the contig, repetitive cross-talk or sequencing errors lead to non-100% allele frequencies (e.g. 75–85% ALT). Clair3 frequently classifies these sites as heterozygous `0/1` rather than homozygous `1/1`. `bcftools consensus` then inserts IUPAC ambiguity codes (`S` for C/G, `M` for A/C, `R` for A/G, `Y` for C/T). While the overall length is 100% exact, IUPAC symbols count as mismatches in strict ACGT sequence comparisons, and prevent `classify.py` from matching any known pure ACGT repeat in the dictionary (rendering them as `?`).
2. **Catalogue Completeness (Zero Missing Units):**
   The repeat dictionary contains all 34 known biological units (fixed 1–9, canonical X, and variants A through W). Mismatches are not caused by missing units in the catalogue or random background SNPs from simulator tools.
3. **Clair3 False Negatives (Reference Fill):**
   In low-coverage regions, Clair3 occasionally misses a variant SNP entirely, leaving that repeat unit with the reference ladder's canonical `X` sequence instead of the true variant unit, resulting in a 1–2 bp substitution.
4. **Homopolymer Indels (ONT):**
   Nanopore reads occasionally suffer 1-bp indel compression within the 7-C homopolymer tract of unit `X`.


## ONT-Specific Limitations

### Higher Error Rate

Oxford Nanopore reads have a higher per-base error rate than PacBio HiFi, even with Q20+ chemistry. This can lead to:

- Lower variant calling confidence (QUAL scores)
- Increased false-positive frameshift calls near homopolymer runs
- Reduced sensitivity for small (1bp) insertions/deletions

### Minimap2 Preset

ONT data uses the `lr:hq` minimap2 preset (requires minimap2 >= 2.26). This preset is optimized for high-quality long reads but may produce different alignment characteristics than `map-hifi`, particularly at VNTR boundaries.

### Clair3 Model Selection

Clair3 automatically selects the appropriate model when `--platform=ont` is specified. ONT models may have different sensitivity/specificity trade-offs compared to HiFi models, especially for frameshift mutations in repetitive regions.

### Platform-specific validation

ONT development evidence includes three original simulated samples. That small
panel cannot establish general sensitivity or specificity. Report ONT separately
from HiFi, including normal controls, failures, ambiguity and uncalled alleles;
do not transfer HiFi accuracy estimates to ONT.

### NEGATIVE from R9-model ONT runs is not validated

The v0.16.1 caller-stage discordance gate (`calling.stage_discordance_min_af`,
`calling.stage_discordance_min_depth`) turns most Clair3 pileup-vs-applied
disagreements into INCONCLUSIVE instead of NEGATIVE, but it only covers
frameshifts that at least the pileup stage called. On older simulated ONT
amplicon reads called with the R9 Clair3 model (benchmark set `ms_ont_sub`),
one simulated pathogenic sample (`pair_5178`) still reports
NO_PATHOGENIC_VARIANT_DETECTED: its delGCCCA event is missed by every Clair3
stage, including the pileup stage, so there is no pileup-only call for the
gate to compare against. This residual false negative is a known, accepted
limitation of this release, not a regression; a caller-side remedy for events
that no Clair3 stage reports is deferred to a later engine change.

Two further pre-existing false negatives are unchanged by v0.16.1 and remain
open: `ms_pacbio_sub pair_5190` and the same simulated design reproduced on
both `leg_ont` and `leg200_ont` (`dev-clean-ont_amplicon_r10-0016`). In all
three cases both alleles are stage-concordant, so the v0.16.1 gate has no
discordant pileup evidence to act on; these are not caller-stage discordance
failures and are listed here as open, unresolved false negatives.

### Equal-length ONT `dupC` on the deprecated ladder engine (#79)

When both alleles share the same repeat count (`same_length`), the deprecated
`--engine ladder` path aligns all reads onto one merged ladder contig and runs
Clair3 in diploid mode (`haploid_majority` does not apply to the unphased
cluster). Because ONT reads carry elevated homopolymer deletion and stutter noise
across the `C7` tract where `dupC` (`C7 -> C8`) arises, Clair3 often assigns low
allele fraction or low QUAL to a heterozygous `dupC` insertion or misses it
altogether; even when called as `0/1`, a single heterozygous `dupC` locus has no
second linked heterozygous site for experimental read phasing (`calling.read_phase`)
and stays unresolved (`heterozygous_genotype_unresolved`), yielding a missed call
or `INCONCLUSIVE` instead of `PATHOGENIC`. In accordance with the v0.18
deprecation contract, `--engine ladder` retains its existing calling behavior
unchanged; use the default `--engine hybrid`, which splits equal-length `dupC`
heterozygotes directly from spanning reads using its stutter-aware single-event
gate and read-level support.

## Evidence status and reference fill

Equal lengths are not evidence of identical sequences. Unphased multiple variants,
missing genotypes and disconnected phase sets remain unresolved. An empty VCF
means no retained variants, not a confidently normal complete genotype. A single
observed length may still represent one or two biological alleles. Candidate
aliases in legacy allele fields are labeled and are not independent observations.

Consensus retains reference sequence at uncalled sites. Whole-VNTR read coverage
and uncovered-base masking are not yet validated; `reference_confidence` remains
`unverified`. Exact agreement with simulated truth does not prove that every base
had independent read support. Low-depth and partial reads require particular
caution when interpreting candidate sequences.

In v0.12.0, reference ladder generation and consensus trimming use the proximal
left flank (`flanking_left[-flank_length:]`) matching the primer-adjacent sequence
present in actual amplicon reads. Trimming derives its anchor from this proximal
sequence and records `exact_anchor` or fixed fallback status, ensuring exact anchor
alignment across contigs.

Length candidates still use secondary alignments for reference fit. `reads` is
retained as a legacy alias for `alignment_records`, not independent molecules.
`primary_alignment_records` counts records without QNAME deduplication, since
simulated distinct reads can share names. `molecule_count` remains unknown without
source/UMI evidence. Error-tolerant anchor diagnostics do not replace inference:
adjacent lengths, minority alleles and ONT anchor failures remain limitations.

## Experimental read-backed phase

For a single observed length with unresolved multiple heterozygous variants,
the Python `read_phase=True` option or JSON `calling.read_phase: true` can use
installed WhatsHap to link retained variants using remapped
primary records. Each record receives a temporary unique name; the source map
preserves original identities and does not deduplicate colliding names. Linked
biallelic SNPs and indels are tested with WhatsHap 1.7. Missing optional WhatsHap
is reported as unavailable; a present tool's failure propagates. No whole-sequence
reference confidence or molecule independence is inferred from a phase set.

Disconnected evidence, incomplete genotypes and unsupported linked multiallelic
sites remain unresolved. A false upstream length split bypasses same-length
phasing. Identical trimmed VNTR sequences do not inherit independent haplotype
credit from heterozygous flanking sites. This method cannot establish homozygosity
from absence of variants or repair unobserved reference-filled sequence.

This option is disabled by default and has no dedicated CLI flag: cached development
validation gained individual exact sequences but introduced an extra supported
mutation on a collapsed length cluster. A targeted remedy is under investigation.

The phasing read list is internally selected and may contain zero records for
one genotype haplotype. That haplotype is a genotype complement, not a sequence
observed on a selected read. A phase set does not establish two observed biological
alleles. `phasing_selected_records_by_phase_set` exposes these counts separately
from all primary input records; no validated minimum-support policy is applied.

`length_selection_evidence` lists subthreshold contigs and passing clusters not
selected by the current inference. Its counts measure alignment records, not
molecules. Null primary counts mean the BAM was not queried (including a missing
path); zero means no excluded mapped primary records. The summed subthreshold
count mixes distribution tails with possible separate length groups and must
not be interpreted as evidence for an additional allele without the per-contig
distribution and original-read assignment.

## Variant support and confidence

`vcf_support_status=projection_unavailable` means selected VCF alleles could not
be projected with a verified replay, including mixed IUPAC heterozygous indels.
It does not mean the variant was absent. The legacy boolean remains false until
exact concordance is proven; the HTML report labels this support unavailable.
Unavailable or ambiguous projection adds no support penalty to dictionary-fit
confidence, whereas actually absent support receives that penalty.
`vcf_support_status=heterozygous_genotype_unresolved` marks an event whose VCF
record is heterozygous and was replayed under `-H I`; it is never support and
receives no absence penalty. The separate
existing heuristic penalty near allele boundaries still applies.
These scores remain heuristic weights, not probabilities or empirical base support.


Custom reference layouts control constructed fixed repeats and trimming anchors.
Backward classifier recovery still uses dictionary category order before its
regular matching loop; arbitrary noncanonical layout reconstruction is not
scientifically validated. An explicit FASTA must match its generating dictionary
and flank configuration; the pipeline does not yet prove complete reference
compatibility from the FASTA alone.

## Hybrid Engine

Since 0.17.0 the hybrid engine is the **default** engine for amplicon and
genomic input. Every `hybrid.*` default (see the
[configuration guide](../guides/configuration.md#hybrid-engine)) was tuned on
the benchmark development split and confirmed on the validation split; the
sealed test split never informed a default. The numbers below come from
internal regression runs (the MucSim-Bench v4 splits, frozen simulated panels,
PRJEB92208, and in-house genomic data whose outputs stay outside the
repository); each states the commit it was measured at. They are not part of
the automated test suite.

### Detection limits

- **Equal-length heterozygotes near the `het_af_min` floor.** A minor allele
  fraction below `hybrid.het_af_min` (default 0.2, valid range [0.01, 0.5];
  at most `phase_single_event_min_share`) never forms a phase-split candidate
  site. At the default, a minor allele at roughly 15-20% of an equal-length
  pair produces a silent `none` split (no flag), because `het_af_min` is set
  above `het_min_group` (0.15) by design; a run-length minority, or an insG,
  insG_pos58 or delinsAT minority inside a run, above the run-minority detection
  floors (below) is flagged.
  Detecting or at least flagging that edge needs either a lower `het_af_min`
  (calibration) or an explicit low-AF flag rule.
- **Equal-length heterozygotes with a single differing event.** When both
  alleles have the same repeat count and differ at one event only, the
  length model finds one peak and the linked-site split needs
  `min_linked_sites` (2) events. With the default
  `hybrid.phase_single_event_split = "indel"` a length-changing event (every
  frameshift, e.g. dupA/dupC) splits the peak into two alleles and the event
  is scored as usual. The reads of each allele are selected by the event
  itself, so the event's read support is conditional on that split; the
  independent evidence is the candidate-site test (run background, strand
  bias, `het_min_group`) and the peak-level share gate: the one-sided lower
  confidence bounds (`phase_single_event_alpha`) of the stutter-deconvolved
  minor share and of the major share, over a fresh seeded sample of at most
  `phase_single_event_bound_reads` (1000) reads, must reach
  `phase_single_event_min_share` (0.4; `het_af_min` in earlier versions), both of
  them. A
  site-specific wild-type run artefact cannot be told apart from a real minor
  allele of the same share: a C inserted into a C unit's C6 run reads exactly
  like an X unit carrying dupA. At the former floor (0.2) synthetic HiFi-like
  normals with such an artefact in 30-40% of reads were PATHOGENIC (the
  simulated HiFi normal `simpanel/H1_hifi` carries one at 0.327). At 0.4, and
  with a run site's bounds also computed with each length's own run-length
  stutter profile (the site table's error profiles pool every run of the base
  when the major length has no peer run and then under-estimate that run's
  stutter), synthetic artefacts
  at 0.30/0.35/0.40 (HiFi-like, ONT-like and ONT-like saturating stutter,
  600-2000 reads, 5 seeds) are never PATHOGENIC. **An artefact from about 0.45
  of the reads (1000-read bound) can be called like a real minor allele**, an
  insertion or deletion artefact as much as a run artefact (a C in a C6 run, a
  G or AT inside a C7 run, i.e. the insG or delinsAT shape), and the guarantee
  rests on the stutter model's share estimate being unbiased. Both shares are
  bounded because the gate's minor allele is the non-draft one: when the draft
  took the artefact (a HiFi-like normal with a delinsAT-shaped artefact in 40%
  of 1000 reads, 1 of 10 seeds), only the wild type's 60% was bounded and the
  artefact group was called PATHOGENIC; bounding the major share too refuses
  that split. At a column or insertion site each share is taken over every
  read observing the site; skipping reads with neither allele (wild-type reads
  misaligned next to a stuttering run) inflated both shares of the same
  artefact under saturating ONT-like stutter (2 of 30 seeds PATHOGENIC).
  With both fixes, synthetic homozygous normals carrying an insG- or
  delinsAT-shaped artefact inside one C7 run (1000 reads; HiFi-like, ONT-like
  and saturating stutter) are never PATHOGENIC: 0 of 180 at 0.40 (30 seeds per
  shape and event; one-sided 95% upper bound 1.7%) and 0 of 120 at 0.30-0.35. The cost: an
  equal-length heterozygote (share about 0.5) needs roughly 350 or more reads
  in its peak for the bound to reach 0.4; with fewer it stays INCONCLUSIVE
  (located), never NEGATIVE (v4 dev: one standard ONT genomic carrier with 189
  reads). A
  single substitution-only event (not split at the default) and any split
  that yields identical alleles keep the phase basis `unconfirmed_single_site`
  (selection status `unresolved_single_site`) with the
  located reason `unresolved heterozygous site at repeat N`, which makes the
  result INCONCLUSIVE instead of NEGATIVE.
- **Heterozygous homopolymer runs below the split floor.** A run-length site
  becomes a candidate only above `max(het_af_min, phase_run_bg_multiplier x
  background)`. Under heavy stutter a real heterozygous run can stay below it:
  a simulated HiFi equal-length heterozygous dupC (1000x) showed 42% C8 reads
  against 13.7% C8 at the peer C7 runs, under the x4 floor of 0.55, and was
  merged into one wild-type consensus and reported NEGATIVE. This was found on
  the benchmark validation split, not the development split. A single
  unsplit length peak is now tested against a lower safety floor
  (`hybrid.phase_run_safety_multiplier`, default 2.0); a run above it makes the
  result INCONCLUSIVE (`unresolved_run_site`, located), never PATHOGENIC, so such
  a carrier is not called. Costs and limits:
  - Wild-type runs with site-specific stutter at or above `het_af_min` are
    flagged the same way. In the v4 development panels the tier flags 3 of the
    4 equal-length (single-peak) wild-type HiFi samples (runs at 21-30% of reads
    at one length) and none of the 3 ONT ones; 2 of the 77 development normals
    moved from NEGATIVE to INCONCLUSIVE when the tier was added (a flagged sample
    can already be INCONCLUSIVE for another reason).
  - The tier keeps `het_af_min` as its share floor, so a heterozygous run whose
    minor length is seen in fewer than `het_af_min` of the reads (strong
    allele imbalance combined with heavy stutter) is still not flagged.
  - With two length peaks the tier does not apply: each peak is one allele. The
    run-minority tier below covers both peak counts.
- **Within-peak run-length minorities.** A minority haplotype inside
  a length peak (mosaicism, a third haplotype, a chimera) that carries a
  run-length frameshift (dupC: an X unit's C7 run read as C8) at 15-30% of one
  allele stays below the candidate floor (`max(het_af_min,
  phase_run_bg_multiplier x peer background)`) and the run-site tier above (single
  peak only, `max(het_af_min, phase_run_safety_multiplier x background)`): both
  compare the raw share of one length with a multiple of the peers' raw share,
  and part of the minority's own reads stutter back to the major length. Such a
  sample was NEGATIVE. The run-minority tier (`hybrid.phase_run_minor_*`)
  explains each run's clean observations as a mixture of its modal length and
  another length, each convolved with the run-length stutter profile of its own
  length from the peak's peer runs, and makes the result INCONCLUSIVE (located,
  `unresolved_run_minor`) when the one-sided lower bound (alpha 0.001) of the
  minority share reaches `phase_run_minor_min_share` (0.09). It never splits a peak or creates an event, so a
  minority is never called PATHOGENIC through it. **Detection floor** (the
  tier's own: the smallest minority AF of the event allele at which no sample
  was NEGATIVE in 60 seeds and the tier itself fired, i.e. the largest lower
  bound over the sample's peaks reached 0.09, in every sample except where
  note (b) says otherwise; the one-sided 95% upper bound of the NEGATIVE rate
  there is 4.9%; a monotone envelope, i.e. the worst floor at that depth or
  any higher one; synthetic dupC in one X
  unit; stutter: HiFi-like C7 +1 14% / -1 8%, C8 -1 20%, shorter runs less;
  ONT-like "+" -1 35% / +1 10%, "-" 3% / 3%; ONT-like saturating: "+" -1 at
  C6 10%, C7 26%, C8 21%, +1 10%, "-" 3% / 3%; 40% of reads low quality with
  twice the stutter and error; "two peaks" = two alleles of 20 and 30 units,
  depth split evenly; "one peak" = one 30-unit allele):

  | stutter shape | layout | 150 reads | 300 | 600 | 2000 |
  | --- | --- | --- | --- | --- | --- |
  | HiFi-like | two peaks | >=0.50 (a) | >=0.50 (a) | 0.50 | 0.30 |
  | HiFi-like | one peak | >=0.35 (a) | >=0.35 (a) | 0.35 | 0.25 |
  | ONT-like | two peaks | >0.30 | >0.30 | 0.30 | 0.20 (b) |
  | ONT-like | one peak | >0.40 | >0.40 | >0.40 | >0.40 |
  | ONT-like saturating | two peaks | >=0.35 (a) | 0.35 (b) | 0.25 | 0.20 |
  | ONT-like saturating | one peak | 0.35 (b) | 0.30 | 0.20 | 0.20 |

  ">0.30" rests on the 5-seed grid (AF 0.10-0.30); every other value on 60
  seeds at that AF. (a) Not measured above AF 0.30 at this depth (the 5-seed
  grid found no floor up to 0.30); the envelope takes the floor of a higher
  depth, so the floor here is at least that value. (b) No sample was NEGATIVE,
  but the tier fired in 59 of 60 (ONT-like two peaks, 2000 reads), 57 of 60
  (saturating two peaks, 300) and 56 of 60 (saturating one peak, 150) samples;
  the others were INCONCLUSIVE through other gates. Just below a floor the tier misses part of the samples,
  e.g. HiFi-like two peaks at 600 reads: 21/60 NEGATIVE at AF 0.30, 3/60 at
  0.40, 0/60 at 0.50; ONT-like saturating two peaks at 2000 reads: 25/60 at
  0.15. At 60 reads nothing is detected up to 0.30. The ONT-like
  strand-asymmetric single peak is usually split or rejected by other gates
  (length peaks by strand), so the tier rarely runs there (fired in 10/60 and
  5/60 samples at AF 0.40); those samples were never NEGATIVE (0/120 at AF
  0.40), but that relies on those incidental gates, not on this tier. Lower
  ONT values in earlier 5-seed tables came from such
  incidental INCONCLUSIVE results. Below a floor a minority can be NEGATIVE.
  The bound uses at most `phase_run_minor_max_reads` (2000) reads, so the
  floor does not improve beyond that depth. Costs: on v4 dev the tier flags 2 clean and 1 standard HiFi
  normal (position-specific simulated HiFi run errors of share 0.13-0.39 at a C3,
  G3 or C7 run), none on ONT or genomic reads; on the frozen `heldout` panel one
  HiFi normal (C4 -> C3 at 0.15). A wild-type run with site-specific stutter of
  similar share is flagged the same way. On synthetic wild-type samples (150;
  the three shapes, both layouts, 60-2000 reads) it never turned a NEGATIVE into
  an INCONCLUSIVE; it fired on 7 ONT-like strand-asymmetric samples that were
  INCONCLUSIVE anyway (the draft run was a base short under 35-50% "+" strand
  deletion stutter).
- **Within-run event minorities (insG, insG_pos58, delinsAT).** These templates
  put another base inside an X unit's C7 run (`CCCCCCGC`, `CCCCCGCC`,
  `CCATCCCC`), so a carrier read never observes that run cleanly and the clean
  test above cannot see such a minority: a HiFi-like two-peak insG minority at
  30% of one allele with 2000 reads, or 40% with 600 reads, was NEGATIVE. The
  tier's within-run test (`hybrid.phase_run_minor_in_run`) counts, for each
  known-event run signature (C7 -> C6, C5, C4), the reads that keep both
  bounding bases of the run and show the signature's longest stretch inside it,
  against the rate at the peer runs of the same base and length; the one-sided
  bound of the carrier share must reach the same floor. **Detection floor**
  (same definition and stutter shapes as above; the minority in one X unit of
  the event allele; the within-run test itself or, at higher AF, a candidate
  site blocks the negative call):

  | stutter shape | layout | 600 reads | 2000 reads |
  | --- | --- | --- | --- |
  | HiFi-like | two peaks | 0.30 | 0.30 (a) |
  | HiFi-like | one peak | 0.30 | 0.30 (a) |
  | ONT-like | two peaks | 0.30 | not measured |
  | ONT-like | one peak | 0.30 (b) | not measured |
  | ONT-like saturating | two peaks | 0.30 | not measured |
  | ONT-like saturating | one peak | 0.30 | not measured |

  Each 600-read value holds for insG, insG_pos58 and delinsAT: 0 of 60 seeds
  NEGATIVE per event (seeds 100-159; one-sided 95% upper bound of the NEGATIVE
  rate 4.9%), and 0 of 5 seeds at every AF from 0.30 to 0.50 measured (HiFi-like
  two peaks, insG). (a) 60 seeds for insG (the shape found in review: HiFi-like two
  peaks, insG at 30% with 2000 reads, formerly NEGATIVE); insG_pos58 and
  delinsAT 0 of 5 at AF 0.20 and 0.30. (b) The ONT-like strand-asymmetric single
  peak was never NEGATIVE down to AF 0.10 (5 seeds), mostly through other gates;
  the floor quoted is the one measured with 60 seeds. insG is found by the
  within-run test itself (56-60 of 60 samples per cell); insG_pos58 and
  delinsAT at 0.30 mostly by a candidate site at the shortened run (the
  within-run test finds them from about 0.20 in the 5-seed grid). Below the
  floor a within-run minority can be NEGATIVE: at AF 0.20 with 600 reads 1 of 5
  (HiFi-like two peaks, insG; saturating two peaks, insG) and 2 of 5
  (saturating two peaks, insG_pos58); at AF 0.10 5 of 5 with HiFi-like and
  saturating stutter. The table was measured before the two-sided single-event gate, which only
  refuses splits (INCONCLUSIVE), so it cannot add a NEGATIVE. Costs:
  it changed no v4 development or validation decision (commit `1d2c416`); it flags no normal of the frozen panels (at a floor of
  0.075 it would flag one simulated ONT `simpanel` normal, a G3 run read as G2
  with another base inside it in 16% of the peak's reads); on synthetic
  wild-type samples
  (the three shapes, both layouts, 600 reads, 5 seeds each, with and without G
  or AT noise inside a random C run in 30% of the reads) it never fired. A
  site-specific G or AT artefact inside one C7 run is read for read an insG or
  delinsAT minority and is flagged INCONCLUSIVE the same way.
- **Minorities at columns and insertion slots (detection limit of v0.17.0).** A
  substitution, gap or insertion carried by a within-peak minority has no
  stutter model and no bound-based tier; it becomes a candidate site only at
  `het_af_min` (0.2 of the peak's reads; gap alleles 0.3). Synthetic dupA
  minority inside one allele of a two-peak sample (600 reads, 20 seeds per
  AF, NEGATIVE count): HiFi-like 20/20 at AF 0.10, 0.15 and 0.20, 8/20 at 0.25,
  0/20 at 0.30; ONT-like strand-asymmetric 3/20, 3/20, 3/20, 2/20 at 0.10-0.25,
  0/20 at 0.30 (the others INCONCLUSIVE through other gates). So an insertion
  minority below about 0.30 of an allele can be NEGATIVE; 0/20 at 0.30 bounds
  the NEGATIVE rate there at 14% (one-sided 95%).
- **Insertions next to a homopolymer run.** The site table recorded no
  insertion slot right before or after a homopolymer run, so an insertion the
  aligner places there was invisible: insG_pos54 in unit J (`GCG|CCC` read as
  `GCGG|CCC`). A synthetic HiFi-like equal-length heterozygote carrying it was
  NEGATIVE and a two-peak minority carrying it (25% of one allele) NEGATIVE.
  These slots are now recorded with the inserted bases other than the run's own
  base (a run base lengthens the run, which its run site counts); the shapes
  are INCONCLUSIVE or PATHOGENIC.
- **True dupC with high deletion stutter.** `hybrid.event_max_alternative_frac`
  (default 0.25) rejects a homopolymer event whose no-event mixture weight
  exceeds it. The mixture convolves each allele with the stutter profile of its
  own run length (`hybrid.hp_stutter_model = "length"`), so the heavier deletion
  stutter of a longer run is not taken for a no-event allele. MUC1 has no C8 run
  besides a dupC run, so the C8 profile is always extrapolated from the sample's
  shorter C runs (per-base growth capped at `hp_stutter_max_growth`). Where the
  sample's stutter saturates (real ONT "+" reads) the extrapolated C8 allele
  would be read as C7 about as often as C8; such a strand falls back to the
  shifted background (`hp_stutter_max_event_confusion`). On
  simulated HiFi reads with about 31-32% C7 reads at the true C8 run against
  7-8% deletion stutter at the C7 runs (a steeper step than the trend below C7),
  the estimated alternative share of the true dupC fell from 0.263/0.284 (the
  former shifted background) to 0.140/0.187: supported at the default, but
  closer to the limit than on real ONT amplicon reads (PRJEB92208 dupC
  positives, 0.07-0.12). The one consensus-error dupC in the simulated panels
  (a spurious C8 over a 52:47 C8/C7 read split) stayed `discordant` at 0.379
  (0.439 before), so the margin between true events and that error is 0.19
  (0.155 before). Tolerated wild-type share at the default limit (synthetic,
  three seeds, share of seeds still `supported`): log-linear HiFi-like stutter
  1/3 at 20% and none from 25%; the D1-shaped step none from 20%; the
  saturating ONT "+" shape (shift background after the guard) 3/3 up to 25%
  and none at 30%. A wild-type share of 25% or less on such ONT data can
  therefore pass as a pure dupC, with either background. A stutter step at
  the event length that is steeper than any trend in the sample's shorter
  runs cannot be predicted from those runs, and run length alone cannot tell it apart from a C7/C8 mixture;
  `event_max_alternative_frac` stays a calibration trade-off.
- **Residual single-base HiFi consensus misses.** On a 40-case frozen
  simulated panel (`simpanel`), 77/80 alleles were sequence-exact at commit
  `ca81a97` (see "Validation numbers" below); every mutation event and every
  allele count was still correct, and each inexact allele carried its own
  `residual_sites` flag. The misses are single-base indels in
  homopolymer-adjacent contexts
  (`GCG CCC G CA`, `GCG C5 A`) where the simulated reads' own majority differs
  from the simulator's ground truth by one base (a data property, not a
  decision error), plus one case where a substituted base and its neighbouring
  insertion slot are split across two separate pileup-vote columns. Neither
  failure mode changed a clinical call.
- **PCR dimers and smear between the alleles.** A head-to-tail PCR dimer is
  read as `allele_a + junction + allele_b`, a length peak near `L_a + L_b`
  (`2 x L` when both copies come from one allele). It is recognised only on
  structural evidence: each read must carry an internal motif-9 -> motif-1
  amplicon junction, and both of its parts must fall in an accepted allele's
  window. Length alone never makes a peak a dimer, so a real allele at twice
  another allele's length stays a gate-relevant rejected peak. Limits:
  - A dimer whose junction motifs carry more than `anchor_max_edits` edits,
    a trimer, or a dimer of an allele that was not accepted is not
    recognised and keeps the sample INCONCLUSIVE.
  - More dimer reads than `dimer_max_parent_frac` x the smaller parent's
    support are not treated as a minority artefact.
  - Head-to-head (inverted) dimers produce no extra length peak and are not
    counted.
  - The smear test between the alleles runs only when the shorter allele is
    the top peak and only re-judges `support_below_threshold` candidates. A
    real minor allele between the alleles (contamination, mosaicism) that is
    not a significant excess over the local smear is called smear, the same
    detection floor as the below-top smear test.
  - Measured at commit `e324fa3` on the v4 benchmark (INCONCLUSIVE share of
    all cases, before -> after): development `standard` 0.233 -> 0.122 and
    `clean` 0.189 -> 0.078; validation `standard` 0.233 -> 0.178, `clean`
    0.089 unchanged. Every changed case was a normal going from INCONCLUSIVE
    to NEGATIVE with its allele lengths correct; no false positive and no
    NEGATIVE on a pathogenic case. A simulated long allele with PCR dropout
    (102 units, 1% of reads) stays a gate-relevant peak.
- **Strand-biased heterozygous sites.** A column or insertion site
  whose minor allele clears `het_af_min` but fails the strand-bias test is not
  a split candidate (strand-specific systematic errors look the same), so an
  equal-length heterozygote whose only difference is such a site is not split
  and its event is not called. In an unsplit single length peak the site now
  blocks a negative call (`unresolved_strand_biased_site`, INCONCLUSIVE with
  the located site), so such a carrier is INCONCLUSIVE, not PATHOGENIC. The
  known shape is dupA (one A appended to an X unit before the next unit's G):
  on ONT reads with heavy C7 deletion stutter on one strand, a stuttered carrier
  read aligns the extra A into the run, so the insertion is seen in ~50% of
  "+" but ~90% of "-" carrier reads. With two length peaks each peak is one
  allele and the tier does not apply. A wild-type strand-specific systematic
  error at or above `het_af_min` (gap alleles `phase_gap_af_factor` x
  `het_af_min`) makes an equal-length normal INCONCLUSIVE the same way.
- **Low-accuracy read subsets (opt-in and experimental, off by
  default).** With `hybrid.phase_quality_alpha` > 0 (off by
  default: a gain of 1 development case and 0 validation cases against the
  synthetic NEGATIVE path below), inside one peak of a two-peak
  sample, a candidate site whose minor carriers have significantly lower mean
  base quality than its major carriers, and whose minor allele fraction among
  the best `hybrid.phase_quality_keep_frac` of reads is significantly below
  `het_af_min` (upper confidence bound, `hybrid.phase_quality_af_alpha`), is
  dropped from site detection (`quality_associated_sites`). Consequences:
  - A real within-peak minor (mosaicism, contamination, a third haplotype)
    carried mainly by lower-quality reads is not flagged. On real data base
    quality does not depend on the haplotype; on simulated reads it can
    (MucOneUp simulates each haplotype separately, and on the v4 dev HiFi
    equal-length heterozygotes the minor haplotype's reads had significantly
    lower mean quality in 2 of 10 samples). This is why the rule never drops a
    site of a single-peak genotype, where the second allele sits inside the
    peak, except to enable a single-event split that keeps the selection
    unresolved (below).
  - A site whose change is the site-table signature of a dictionary template
    is never dropped. The signatures come from running every
    template (insertions, deletions, delete-inserts) in each allowed unit
    through the site table: dupC lengthens the C7 run (C7 -> C8); insG
    (covering both X and B contexts, formerly also listed as insG_pos58),
    insG_pos54 and delinsAT place a non-C base inside it, which
    the table sees only as a shorter run (C7 -> C6, C5, C4); the deletions
    shorten C3/C4 runs; dupA adds an insertion slot. A synthetic dupC minority
    carried only by low-quality reads was otherwise explained away and
    reported NEGATIVE. Column changes are not signatures. insG_pos54 in unit bJ
    changed no site of the table in earlier versions (its G lands in the insertion
    slot right before a C run, which was not recorded; see "Insertions next to
    a homopolymer run" below). The signatures do not depend on position or
    flanking sequence: a run or insertion site anywhere in the peak with a
    template's signature is kept, which keeps more sites, never fewer. A custom
    dictionary template that changes no run or insertion slot cannot be
    protected; a run that uses the signatures (a quality rule, or the
    run-minority tier's `known_events` scope or within-run test) logs a warning
    naming it.
  - Fixed in this release: a within-peak dupC minority whose run stayed below both
    run tiers could show a substitution site as its only marker; with the
    opt-in rule on and every carrier a low-quality read, that site was
    explained away and the sample could be NEGATIVE. The run-minority tier
    ("Within-peak run-length minorities" below) now flags the dupC run itself,
    and the known-event guard keeps it; the synthetic shapes (15-25% of
    one allele, HiFi- and ONT-like, 4 seeds, rule on and off) are never
    NEGATIVE.
  - The rule changes only the basis of a peak left unsplit. A linked split is
    never undone and no split is created, so every allele consensus is built
    from the same reads as without it. Where low-quality reads form a third
    group (`unresolved_max_alleles`), the group stays out of every consensus;
    the group exclusion may stop counting it as an allele (below).
  - Input without informative base qualities (all equal, or any read with
    mean Phred 0) never triggers it.
  - The confidence bound makes the rule act only on clear cases: after the
    safety fix it resolved one development HiFi normal (versus three with the
    earlier point estimate). The gain on the development split is small.
- **Low-accuracy artefacts in equal-length peaks and third groups.**
  - Equal-length genotypes (`hybrid.phase_quality_single_event`, **off by
    default**): when a single peak has more than one candidate event and the
    sites the low-accuracy test keeps form exactly one event, the peak is split on that
    event under the unchanged single-event gates. The selection stays
    `unresolved_single_site`, so the sample is PATHOGENIC (the event's read
    support must pass as usual) or INCONCLUSIVE, never NEGATIVE. It is off
    because the split inherits the single-event limit below (a wild-type +1 C
    excess of about 0.35 or more at one C7 run is called like a real minor):
    a second, low-accuracy site used to keep such a peak INCONCLUSIVE, and with
    the rule on the synthetic stress shape at 0.35-0.40 plus an artefact subset
    is PATHOGENIC. On the frozen `simpanel` the homozygous normal `H1_hifi` was
    split on a 0.327 HiFi run artefact at a C unit's C6 run (it stayed
    INCONCLUSIVE; no event in either allele). The same artefact alone, without
    a second site, passed the same gates of the existing single-event path, and
    a C-insertion form of it at that run (C6AA -> C7AA) reads as dupA: the
    single-event share floor (`phase_single_event_min_share` 0.4)
    keeps such an artefact up to 0.40 from a split.
  - Two-peak samples (`hybrid.phase_quality_group_exclusion`, **opt-in,
    experimental**, off by default: no development-split evidence): a linked-site
    group that is the smaller group, has significantly lower base quality, has
    a share of the highest-quality reads significantly below `het_af_min`, has
    no distinct length and differs from the other group's draft by
    substitutions only is not counted as an allele
    (`quality_excluded_groups`). A real third haplotype without an insertion
    or deletion that is carried only by lower-quality reads is excluded the
    same way and can then be NEGATIVE (synthetic ONT-like shapes, 22-30% of
    one allele, disjoint quality ranges); a group carrying dupC or any other
    insertion or deletion is never excluded. The development split holds no
    such case, so this rule rests on the low-accuracy levels and the synthetic tests;
    it acts on one validation HiFi normal.
- **Remaining HiFi INCONCLUSIVE.** On the v4 simulated
  HiFi amplicons most remaining INCONCLUSIVE results trace to systematic,
  position-specific read errors of the simulated reads rather than to the
  sample: a base next to a C run read as C (A>C, G>C) in 20-57% of reads at
  some positions (enough to enter the consensus at a few), and C3/G3 run
  errors (3>2, 3>4) at 20-24% in a few sequence contexts, while the
  leave-one-out background of all runs of the same base and length stays at
  about 0.01. They surface as residual heterogeneity on a called allele
  (`qc_residual_af`; the high-quality allele fraction is still 0.15-0.29, so no
  confidence-bound rule can discount them), as within-peak single sites, and on
  two dev pathogenic carriers as an insG read-support alternative share of
  0.262-0.267 against `event_max_alternative_frac` 0.25 (the read-support gate
  is not relaxed). The remaining equal-length dupC carrier (validation) and the
  equal-length normals flagged by the run-site tier depend on the run floors;
  the run-minority tier left both unchanged (it adds flags, it removes none). HiFi INCONCLUSIVE therefore stays above the pooled targets
  at the defaults (both quality rules off; commit `1d2c416`): dev `clean` 8/30
  and `standard` 9/30; val `clean` 6/30 and `standard` 7/30 (per-profile rates
  are informational under decision rule v7; validation numbers).
- **Smear test next to the top peak.** A below-top candidate just
  past its own assignment window from the top has its background side towards
  the top clipped by the region edge, sometimes to a sliver with no reads that
  still sets the p value above alpha. A candidate with at least
  `hybrid.smear_guard_top_frac` (0.5) of the top peak's reads is therefore
  never smear-tested; a real near-length allele with less support than that
  still depends on the smear test and can be relabelled smear in this
  geometry. Skipping such an uninformative side was evaluated and not adopted
  (it made low-depth smear debris near the top gate-relevant in 30% of
  synthetic homozygous seeds at D=60, smear 0.54). A guard at the allele
  threshold was not adopted either: at low depth that threshold is a handful of
  reads, which smear debris reaches. The synthetic evidence for the 0.5 guard
  covers depths of 60 spanning reads and more; below that it is untested.
- **Equal-length normals with strong single-run stutter.** The
  `unresolved_run_site` safety tier above cannot tell a wild-type run with
  strong site-specific stutter from a heterozygous run, so such normals are
  INCONCLUSIVE, not NEGATIVE (v4 normals of all three sets moved NEGATIVE ->
  INCONCLUSIVE when the tier was added: 2 of 77 on the development split and 1
  of 77 on the validation split). The ratio is fixed and has
  no depth term, so a low-depth ONT normal can be flagged too (one validation
  ONT genomic normal with 57 phase reads). Where the background falls back to
  shorter same-base runs it is under-estimated, which flags more, never less.
- **Whole-unit PCR slippage.** Clusters one or two repeat units below an
  accepted allele (PCR slippage, a few percent of that allele's reads) are a
  significant excess over the smear and stay gate-relevant rejected peaks,
  so the sample is INCONCLUSIVE. This is the remaining cause on PRJEB92208
  HG001-HG004 and on three v4 validation cases (clusters one unit below an
  allele).
- **Inter-allele smear near long alleles.** The background of the smear test
  between the alleles can be inflated next to long alleles (above about 100
  units), which lowers the chance that a real minor allele there is flagged.
- **A minor allele hidden in heavy smear.** In a synthetic probe at low depth
  (60 spanning reads) with heavy PCR smear, a real minor length peak carrying
  10-23% of the reads (6 reads at 10%) was called `smear` (not a significant
  excess over the local background) and rejected without flagging the sample.
  If such a peak is a real allele it is dropped silently, and a pathogenic event
  on it could be missed: a possible false NEGATIVE.
- **BAM input is streamed whole.** A BAM is read through `samtools fastq` with no
  region, so a WGS BAM means a scan of every read in Python. Subset a WGS BAM to
  the MUC1 locus before running.
- **Event read support at very high depth.** Per-event read support counts every
  read assigned to the allele, so its alignment step grows with depth. The polish
  of the read-derived alternative is capped at `hybrid.polish_max_reads` reads (a
  seeded sample); the counts themselves are never sampled, because the status
  thresholds are defined on every assigned read.
- **PRJEB92208 ONT amplicon runs.** Most amplicon runs carry clusters of
  PCR-product reads below or above the alleles, so `selection_status` is often
  `unresolved_rejected_peak`. That blocks a NEGATIVE result (no false
  reassurance) but leaves the non-dupC runs INCONCLUSIVE. The PRJEB92208 runs
  hold no dimer peak (at most one dimer read per run), and their smear between
  the alleles is recognised. HG001-HG004 stay INCONCLUSIVE: their remaining
  gate-relevant peaks lie below the top allele and are a significant excess over
  the smear (HG001 and HG004: a cluster two units below the top allele with
  2.1% and 2.7% of its reads; HG002 and HG003: clusters far below it, some
  `smear_ambiguous`), or are clusters of 3-11 reads a few units above the longer
  allele. No pathogenic call was produced on a known-negative sample.

### Validation numbers

**MucSim-Bench v4** (simulated; development split used for tuning, validation
split for confirmation only; measured at commit `1d2c416`, the 0.17.0 hybrid
defaults). PATHOGENIC is the share of pathogenic cases called PATHOGENIC;
INCONCLUSIVE is the share of all cases. Decision rule v7: pooled INCONCLUSIVE
`standard` <= 0.20 and `clean` <= 0.15, per-profile informational; PATHOGENIC
floors `standard` >= 0.80 and `clean` >= 0.90; 0 false positives.

| Split | Set | PATHOGENIC | INCONCLUSIVE | False positives | NEGATIVE on a pathogenic case |
| --- | --- | --- | --- | --- | --- |
| dev | standard | 51/57 = 0.895 | 14/90 = 0.156 | 0/33 | 0 |
| dev | clean | 53/57 = 0.930 | 10/90 = 0.111 | 0/33 | 0 |
| dev | clean2 | 18/19 = 0.947 | 1/30 = 0.033 | 0/11 | 0 |
| val | standard | 51/57 = 0.895 | 17/90 = 0.189 | 0/33 | 0 |
| val | clean | 53/57 = 0.930 | 9/90 = 0.100 | 0/33 | 0 |
| val | clean2 | 17/19 = 0.895 | 2/30 = 0.067 | 0/11 | 0 |

INCONCLUSIVE per profile (informational under rule v7; HiFi / ONT amplicon /
ONT genomic, of 30 each): dev `standard` 9/2/3, `clean` 8/1/1; val `standard`
7/3/7, `clean` 6/2/1. Against the preceding commit `32f732e` two development
equal-length ONT carriers go from PATHOGENIC to INCONCLUSIVE (never NEGATIVE):
`standard` ONT amplicon (run 6>7, share 0.43) and `clean` ONT genomic, because
the single-event split now bounds both shares; every validation decision is
unchanged, and the within-run test changes no development or validation
decision. Val `clean2` is one case short of the 0.90 PATHOGENIC target. The
sealed test split has not been run.

With the low-accuracy-subset rule opted in (`hybrid.phase_quality_alpha`
0.001, with the confidence-bound safety fix), one development HiFi normal
(`clean`) went from INCONCLUSIVE to NEGATIVE with both alleles sequence-exact
(measured before the run-minority tier; not re-measured at `1d2c416`). The rule
and the other quality rules are opt-in and off by default. Opted in with the
group exclusion, one validation HiFi normal (`standard`,
`unresolved_max_alleles`) became NEGATIVE with both alleles sequence-exact.

**Frozen simulated panels** (commit `1d2c416`, same hybrid defaults;
PATHOGENIC/INCONCLUSIVE/NEGATIVE counts; identical to commit `32f732e`):

| Panel | Normals | Pathogenic |
| --- | --- | --- |
| `simpanel` (40 cases) | 0/2/14 | 24/0/0 |
| `heldout` (40 cases) | 0/5/7 | 26/2/0 |
| `ms_ont_sub` (ONT, 78 cases) | 0/1/38 | 38/1/0 |

No false positive and no NEGATIVE on a pathogenic case. Sequence exactness on
`simpanel` was last measured at commit `ca81a97`: 77/80 alleles sequence-exact
(the residual single-base misses described above); it was not re-measured at
the 0.17.0 defaults.

**PRJEB92208** (public ONT data; `benchmarks/clinical/prjeb92208/hybrid-engine.json`,
re-run at commit `1d2c416`, 2 threads; every decision, score and read-support
count equals the earlier `a185ecc` record):

| Check | Result |
| --- | --- |
| Amplicon dupC-positive controls MP1-MP4 | PATHOGENIC, dupC `read_support` `supported` on all four (242/336, 396/652, 3899/6551, 304/512) |
| Amplicon HG001-HG004 | none PATHOGENIC (all INCONCLUSIVE, `unresolved_rejected_peak`) |
| Amplicon MP5 | INCONCLUSIVE (`unresolved_max_alleles`) |
| HG002 amplicon vs. an independent full-sequence assembly | both alleles literal sequence-exact |
| Callability (amplicon invocation, 11 runs incl. the 2 WGS runs) | 7/11 |
| Genomic/WGS invocations (`--assay genomic`, 2 runs) | both INCONCLUSIVE on spanning depth (HG002 28/15 spanning reads, `low`; the identity-unresolved MP1 WGS run 8/8, `insufficient`); HG002 alleles literal sequence-exact |

**In-house ONT genomic samples** (5 libraries, local only; measured once at
commit `2b0072b`, **not re-run** at the 0.17.0 defaults): no phantom fragment
alleles; a low-spanning-depth dupC sample was reported INCONCLUSIVE
(insufficient depth), not PATHOGENIC or NEGATIVE.

These are internal regression runs, not a release validation on an
independent cohort: reported-control labels do not establish independent
positive truth, healthy-sample labels do not establish endpoint-specific
negative truth, and the genomic numbers above cover few libraries.
