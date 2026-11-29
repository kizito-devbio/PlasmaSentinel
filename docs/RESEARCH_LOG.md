# PlasmaSentinel Research Log

## Project identity

- Researcher: Kizito Ibeojo Sylvester-Ali
- Institution assessing the assignment: University of Inland Norway
- Recruitment Job ID: 308859
- Position: PhD in Bioinformatics and Machine Learning for
  Infection and Antimicrobial Resistance Diagnostics
- Project: PlasmaSentinel
- Version: 1.0.0
- Submission deadline: 30 November 2026
- Workflow framework: Nextflow DSL2
- Primary random seed: 308859

## Research objective

Develop and independently evaluate a reproducible computational
framework for pathogen detection in simulated low-biomass,
long-read plasma metagenomic sequencing data.

## Primary scientific question

Can competitive taxonomic alignment, genomic evidence
distribution and extraction-blank-informed statistical inference
distinguish genuine infection-associated pathogen signals from
background contamination and closely related organisms?

## Prespecified methodological principles

1. Use public, versioned RefSeq reference genomes.
2. Separate biological design from stochastic simulation outcomes.
3. Model pathogen concentration through molecular sampling.
4. Represent host background and shared reagent contamination.
5. Include closely related taxonomic confounders.
6. Model heterogeneous sequencing errors, including indels.
7. Maintain paired error-free and error-containing reads.
8. Prevent ground-truth leakage into diagnostic inference.
9. Freeze detector settings before held-out evaluation.
10. Compare the primary detector with simpler baselines.
11. Report actual measured results without selective omission.
12. Distinguish simulation-specific findings from clinical validity.
13. Record software versions, reference checksums and runtime.
14. Demonstrate deterministic data regeneration.

## Initial scope decision

The primary implementation will use an interpretable statistical
detector. Supervised machine learning is not required for the
assignment and will not be introduced using the evaluation
ground truth.

## Clinical interpretation boundary

This is a synthetic computational benchmark, not a clinically
validated diagnostic assay.

## Execution history


### 2026-11-29T17:52:49+01:00

Project directory initialised.
Computational environment captured in logs/environment.txt.

## Reference discovery experiment

### Observed results

- Database: NCBI RefSeq
- Assembly selection: Latest RefSeq, complete genome
- Bacterial species queried: 7
- Candidate assemblies retrieved: 172
- Discovery wall-clock runtime: 40.812 seconds

| Organism | Retrieved candidates |
|---|---:|
| Staphylococcus aureus | 30 |
| Klebsiella pneumoniae | 30 |
| Pseudomonas aeruginosa | 30 |
| Staphylococcus epidermidis | 30 |
| Staphylococcus argenteus | 20 |
| Klebsiella variicola | 30 |
| Ralstonia pickettii | 2 |

### Reference selection rationale

Ten bacterial assemblies were selected from the
retrieved candidate manifest.

Separate simulation and detection assemblies were
selected for the three target pathogens to reduce
exact-reference matching bias.

The selected target-pathogen assembly pairs have
distinct BioSample accessions. This establishes
sample-level separation but does not independently
establish genetic divergence.

Closely related organisms are included to challenge
species-level discrimination. Ralstonia pickettii
represents a plausible reagent-associated contaminant.

### Reproducibility records

- bin/discover_references.py
- bin/select_references.py
- bin/download_references.py
- references/discovery/candidate_assemblies.tsv
- references/discovery/*.json
- logs/reference_discovery.log

### Methodological limitations

Candidate discovery retrieved a bounded subset of
available assemblies rather than an exhaustive
species-level genome collection.

Reference selection was performed before simulation
and diagnostic evaluation.


## Docker environment construction

### Initial build attempt

The initial Docker build failed because the legacy
Docker builder did not support --progress=plain.

The unsupported argument was removed without changing
the scientific software specifications.

### Dependency resolution experiment

The corrected Docker build successfully resolved
169 packages with a total expected download of 403 MB.

All requested scientific package versions were resolved,
including minimap2 2.28, samtools 1.20 and
scikit-learn 1.5.2.

### Observed installation failure

The package download transaction failed following
network timeouts involving:

- libclang-cpp23.1
- sysroot_linux-64

Observed wall-clock runtime: 11 minutes 53.457 seconds.

The Docker image was not successfully created.

### Corrective intervention

The full matplotlib dependency was replaced with
matplotlib-base to reduce unnecessary graphical
dependencies in the headless execution environment.

Network timeout tolerance and retry settings were
increased, and download concurrency was reduced.

All core scientific and evaluation dependencies
were retained.

The optimised build requires successful execution
and runtime validation before it can be considered
a reproducible software environment.


## Reference database and benchmark design

Separate simulation and detection reference databases
are constructed using distinct RefSeq assemblies and
BioSamples for the three target pathogens.

Background organisms and the human chromosome reference
are shared between the two databases.

This design reduces exact-source-strain matching bias,
but does not establish generalisation across all strains.

## Prespecified simulation assumptions

Primary seed: 308859.

Seven samples:
- Three infection-positive samples
- Three healthy negative samples
- One extraction blank

Infection concentrations:
- P01: Staphylococcus aureus, 10000 copies/mL
- P02: Klebsiella pneumoniae, 1000 copies/mL
- P03: Pseudomonas aeruginosa, 10 copies/mL

The simulation assumes 1 mL plasma volume, 20 percent
effective molecular recovery and 0.5 sequenced fragments
per recovered genome equivalent.

These parameters are modelling assumptions rather than
empirically measured clinical extraction efficiencies.

The nominal sequencing error rate is 8 percent, with
heterogeneous read-level error probabilities and an
indel-enriched error composition.

Reagent contamination includes Ralstonia pickettii
and low-level Staphylococcus aureus contamination.

Sample N03 has increased contamination exposure to
challenge the diagnostic inference procedure.

## Ground truth and class imbalance

Presimulation ground truth contains 56 sample-organism
combinations across seven samples and eight organisms.

The primary diagnostic evaluation contains 21
sample-pathogen decisions: three positive and eighteen
negative decisions, including the extraction blank.

Clinical samples will additionally be evaluated
separately from extraction-blank quality control.

An all-negative classifier would achieve 85.71 percent
accuracy while detecting none of the true infections.

Ground truth and read-level provenance are reserved
for evaluation and error analysis, not detector training
or retrospective threshold selection.

The primary random seed and simulation parameters
must not be changed to obtain favourable results.


## Verified reference preparation results

Date: 2026-11-29
Reference preparation completed at approximately 18:34 WAT.

Observed results:

Simulation database:
- 20 FASTA records
- 82,388,241 nucleotide bases
- SHA256:
  f4d9fb0324bf91337c2e5b470e0137e632b2fe68d695c9e0c29e804bab1feb9a

Detection database:
- 15 FASTA records
- 81,519,986 nucleotide bases
- SHA256:
  becaec1b3dc1c62f685cfa80e5a3953481dfc685e53f1dd7bf30c23eaad23203

Reference separation validation: PASS
Internal preparation runtime: 1.648 seconds
Shell wall-clock runtime: 1.674 seconds
Combined processed reference storage: approximately 159 MB.

Presimulation ground truth:
- Seven samples
- Eight organism categories
- 56 sample-organism records
- 21 diagnostic decisions
- Three positive labels
- Eighteen negative labels

SHA256 integrity checks passed for:
- assets/benchmark_design.tsv
- assets/simulation_parameters.json
- assets/ground_truth.tsv

No sequencing reads or diagnostic performance results
had been generated at this stage.


## Simulation engine implementation

Implemented bin/simulate_reads.py.

The mathematical specification is preserved in
docs/SIMULATION_MODEL.md.

The implementation includes reference-derived fragment
sampling, stochastic molecular recovery, Gamma-Poisson
reagent contamination, context-weighted indels, separate
random-number streams and paired clean/noisy FASTQ output.

Ground truth was enhanced with expected template read
abundance and source reference accessions.

Original ground truth and original checksums were retained.

Execution, runtime validation and deterministic
regeneration testing remain to be performed.


## Successful Docker environment construction

Image: kizitodevbio/plasmasentinel:1.0.0
Short image ID: b989be5d43c2

All 11 Docker build steps completed successfully.

Optimised build wall-clock runtime:
20 minutes 18.873 seconds.

The original network-related installation failure
was resolved.

Runtime dependency and scientific functionality
validation are separate verification stages.

## Primary simulation execution

Date: 2026-11-29
Start: 18:52:35 WAT

Execution environment:
- Python 3.13.13
- NumPy 2.5.3

Random seed: 308859

Presimulation input integrity: PASS
Process exit status: 0

Observed outputs:
- Seven primary FASTQ files
- Seven paired counterfactual FASTQ files
- 89,025 reads per dataset
- 178,050 total paired read records
- 212,835,686 clean nucleotide bases
- 210,279,990 noisy nucleotide bases
- 423,115,676 combined nucleotide bases

Computational performance:
- Internal runtime: 23.783 seconds
- Wall-clock runtime: 23.96 seconds
- User CPU time: 25.08 seconds
- System CPU time: 0.40 seconds
- CPU utilisation: 106 percent
- Maximum RSS: 253996 KiB
- Swap usage: zero

Storage:
- Primary FASTQ files: approximately 72 MiB
- Counterfactual FASTQ files: approximately 71 MiB
- Simulation audit artifacts: approximately 3 MiB

The initial execution satisfied the assignment's
ten-minute runtime constraint.

Exact deterministic regeneration remains a
separate verification requirement.

## Realised infection abundance

P01:
- Staphylococcus aureus
- 10000 copies/mL
- 1953 recovered genome equivalents
- 996 infection-derived reads

P02:
- Klebsiella pneumoniae
- 1000 copies/mL
- 202 recovered genome equivalents
- 100 infection-derived reads

P03:
- Pseudomonas aeruginosa
- 10 copies/mL
- Zero recovered genome equivalents
- Zero infection-derived reads

P03 remains a biological positive in ground truth.

The zero-read outcome represents stochastic
molecular recovery failure, not sequencing-error
failure.

No seed adjustment, concentration modification
or artificial read addition was performed.

## Realised sequencing errors

The six nonblank samples produced approximately
8 percent sequencing errors and 65 percent indels.

Clean fragment lengths ranged from 500 to 9999 bp.
Noisy read lengths ranged from 477 to 9952 bp.

The observed distributions are consistent with
the prespecified simulation model.

## Realised contamination

Ralstonia pickettii was present in all seven samples.

Observed reagent-associated Ralstonia read counts:
P01: 15
P02: 13
P03: 18
N01: 17
N02: 23
N03: 40
B01: 9

The extraction blank contained nine Ralstonia reads
and no host or infection-derived reads.

N01 and N03 each contained one reagent-associated
Staphylococcus aureus read.

No Staphylococcus aureus reads were realised
in the extraction blank.

This illustrates the limitation of assuming that
all contaminants must be observed in a single blank.

N02 contained closely related background organisms:
- 12 Staphylococcus argenteus reads
- 27 Klebsiella variicola reads

P02 contained 23 Klebsiella variicola reads.

## Interpretation and leakage prevention

Realised simulation composition is evaluation-only
information.

The detector must not consume ground truth,
read provenance, realised composition or hidden
sample contamination exposure.

Diagnostic thresholds must not be adjusted to
optimise performance on these observed outcomes.

No diagnostic performance metrics have yet
been measured.

## Environment reproducibility consideration

The initial simulation used Python 3.13.13
and NumPy 2.5.3.

The Docker environment specifies different versions.

Exact reproducibility must be verified within
the fixed container environment before final release.


## Docker runtime validation

Date: 2026-11-29

Image:
kizitodevbio/plasmasentinel:1.0.0

Full image ID:
sha256:b989be5d43c24c978431c4758410d4601973ade477af876c3c14fe6e1f8415bb

Image size: 446381840 bytes.

Verified software versions:

- Python 3.11.18
- Minimap2 2.28-r1209
- Samtools 1.20
- HTSlib 1.24
- NumPy 1.26.4
- SciPy 1.13.1
- Pandas 2.2.2
- Biopython 1.84
- Matplotlib 3.9.2
- Scikit-learn 1.5.2
- Pytest 8.3.3

All dependency import tests passed.

Scientific functionality tests passed:

- NumPy stochastic sampling
- SciPy probability calculations
- Scikit-learn logistic regression fitting
- Diagnostic evaluation metrics
- Pandas tabular processing
- Headless scientific figure generation

The logistic regression smoke test verifies software
functionality only. It is not a trained diagnostic
classifier and is not included in benchmark results.

## Local deterministic regeneration

Two independent simulation executions were performed
using Python 3.13.13 and NumPy 2.5.3.

Original execution wall-clock runtime: 23.96 seconds.
Independent regeneration runtime: 25.28 seconds.

Both executions completed successfully.

The output checksum manifests were identical.

Exact deterministic regeneration: PASS.

Both executions satisfied the assignment's
ten-minute simulation runtime requirement.

The original benchmark was retained unchanged.

Cross-environment reproducibility remains to be
verified because the container uses different
Python and NumPy versions.


## Containerised simulation reproducibility

Date: 2026-11-29

Two independent simulations were executed inside
kizitodevbio/plasmasentinel:1.0.0.

Container environment:
- Python 3.11.18
- NumPy 1.26.4

Within-container deterministic regeneration: PASS.

Second container execution:
- Internal runtime: 40.173 seconds
- External wall-clock runtime: 41.24 seconds
- Exit status: 0
- Reads per dataset: 89025
- Clean bases: 212835686
- Noisy bases: 210276784

Cross-environment exact regeneration: NOT IDENTICAL.

The original local environment produced
210279990 noisy nucleotide bases.

The difference in aggregate noisy sequence length
was 3206 bases.

The different Python and NumPy versions are plausible
contributors, but the precise cause was not isolated.

The original local benchmark was retained unchanged.

The Docker-generated benchmark was selected as the
canonical submission dataset to standardise execution
with the final containerised workflow.

No biological design parameters or random seeds
were changed.

The external time command measured the Docker client.
Its CPU and RSS statistics must not be interpreted as
the actual simulation process resource consumption.

## Competitive reference index construction

Minimap2 version: 2.28-r1209

Preset: map-ont
Threads: 4
Reference sequences: 15
Total reference length: 81519986 bp
Minimizer k-mer size: 15
Minimizer window size: 10
Distinct minimizers: 9420165
Singleton minimizer proportion: 83.36 percent
Average minimizer occurrences: 1.392
Average minimizer spacing: 6.216 bp

Minimap2 internal runtime: 3.095 seconds
Minimap2 CPU time: 3.862 seconds
Minimap2 reported peak RSS: 0.616 GB
External wall-clock runtime: 4.07 seconds

Index storage: approximately 223 MiB.

Detection FASTA SHA256:
becaec1b3dc1c62f685cfa80e5a3953481dfc685e53f1dd7bf30c23eaad23203

Index SHA256:
92e8884fc8d79a9debe4989f3baf0d608db6af2e4c066104060ec3bd3d81436b

Index construction exit status: 0.

## Software dependency lock

The initial micromamba explicit export contained
resolved package URLs but lacked the @EXPLICIT header.

The original export was retained.

A format correction was implemented to preserve
the resolved package URLs in an explicit lock file.

Reconstruction from the corrected lock file has
not yet been tested.

## Detector methodology specification

Three diagnostic approaches were specified:

M1: Naive primary pathogen-alignment baseline.
M2: Species-specific genomic evidence filtering.
M3: Contamination-aware posterior predictive inference.

Configuration:
conf/detector_parameters.json

Thresholds were specified before inspecting
competitive alignment outputs.

They are heuristic thresholds and are not
clinically validated.

Simulation composition had already been inspected.
Consequently, the development process was not
fully blinded.

No diagnostic model will be trained using the
seven-sample benchmark ground truth.

The contamination model uses a Gamma-Poisson
framework with a weakly informative Gamma prior.

Equal extraction exposure is assumed because
sample-specific contamination exposure is not
available to the detector.

The hidden simulation exposure values must not
be supplied to the diagnostic algorithm.

## Competitive alignment implementation

Implemented:
- bin/align_reads.sh
- bin/run_alignment_batch.sh

Primary and secondary alignments are retained
to support species-level competitive evidence.

The primary noisy dataset and the paired clean
counterfactual dataset will be aligned separately.

Alignment execution and quantitative validation
must be confirmed before reporting results.


## Completed canonical benchmark and alignment validation

Date: 2026-11-29
Audit completed at 19:07 WAT.

### Software dependency lock

Resolved packages: 103.
Explicit lock format verification: PASS.

Corrected lock SHA256:
ec627dd7b5d3f906c62e3dda5018928cd63baab51934cbaa3621ddb85fb66ac0

### Canonical benchmark

Random seed: 308859.
NumPy version: 1.26.4.
Samples: 7.
Reads per dataset: 89025.
Primary FASTQ files: 7.
Clean counterfactual FASTQ files: 7.
Clean nucleotide bases: 212835686.
Noisy nucleotide bases: 210276784.
Internal simulation runtime: 39.868 seconds.

All 15 canonical data artifacts passed SHA256
and file-size verification.

### Frozen detector configuration

Configuration SHA256:
a649ed0d37213ceb4b53f6a784318eb5cf1e36f0b73f0ef87e0873e93fb7e49a

The configuration was frozen before competitive
alignment execution.

### Competitive alignment execution

Start: 2026-11-29 19:04:15 WAT.
Completion: 2026-11-29 19:05:13 WAT.

External wall-clock runtime: 58.44 seconds.
Successful alignments: 14 of 14.
Exit status: 0.

Two concurrent alignment batches were executed,
with four Minimap2 threads per alignment.

Alignment records:

Sample    Noisy    Clean
B01       9        9
N01       18407    18524
N02       21622    21495
N03       16856    17003
P01       16910    16711
P02       19903    19715
P03       23930    23833

Total noisy alignment records: 117637.
Total clean alignment records: 117290.
Combined alignment records: 234927.

Maximum individual Minimap2 peak RSS: 0.583 GB.

Alignment records are not equivalent to unique
sequenced reads because secondary and supplementary
alignments may produce multiple records per read.

Diagnostic accuracy cannot be inferred from
alignment record counts.


## Species-specific feature engineering

Implemented:
- bin/extract_features.py
- bin/run_feature_batch.sh

The feature extractor consumes competitive PAF
alignments, detection reference metadata and the
previously frozen detector configuration.

It does not consume ground truth, pathogen
concentrations or read simulation provenance.

Read-level features include:

- Alignment identity
- Query coverage
- Aligned query length
- Mapping quality
- Primary alignment score
- Best reported competing species alignment score
- Relative species score margin
- Reference alignment coordinates

Each read contributes to at most one primary
species assignment.

Sample-level features include:

- Raw primary pathogen read count
- Qualified pathogen read count
- Distinct 10 kb reference-start windows
- Union of covered reference intervals
- Reference genome breadth
- Mean alignment identity
- Median mapping quality
- Mean query coverage

Overlapping reference intervals are merged before
calculating genomic breadth.

Distinct start windows provide a spatial evidence
proxy but do not prove molecular independence.

Missing summary statistics for zero qualifying
reads are represented as empty values, not
artificial numerical measurements.

The number of reported competing alignments is
bounded by Minimap2 settings. Consequently, the
absence of a reported competitor does not establish
absolute species uniqueness.

Feature extraction execution and structural
validation must be confirmed from runtime outputs.


## Completed feature extraction experiment

Date: 2026-11-29

Execution environment:
kizitodevbio/plasmasentinel:1.0.0

External wall-clock runtime: 7.97 seconds.
Exit status: 0.

Successful feature extraction tasks: 14/14.
Feature tables: 14.
Read evidence tables: 14.
Audit JSON files: 14.
Combined diagnostic feature rows: 42.
Primary benchmark rows: 21.
Clean counterfactual rows: 21.

Alignment records accounted for: 234927.
Structural integrity validation: PASS.

### Primary benchmark observations

P01 SAUR:
Raw primary reads: 948.
Qualified reads: 903.
Retention: 95.25 percent.
Distinct genomic windows: 275.
Reference breadth: 49.0010 percent.

P02 KPNE:
Raw primary reads: 83.
Qualified reads: 74.
Retention: 89.16 percent.
Distinct genomic windows: 65.
Reference breadth: 2.9910 percent.

P03 PAER:
Raw primary reads: 0.
Qualified reads: 0.
Distinct genomic windows: 0.
Reference breadth: 0 percent.

N01 SAUR:
Raw primary reads: 1.
Qualified reads: 1.
Distinct genomic windows: 1.
Reference breadth: 0.0469 percent.

N03 SAUR:
Raw primary reads: 1.
Qualified reads: 0.
Rejection reason: ambiguous_species.

N02:
No primary diagnostic target assignments.

B01:
Nine RPIC primary assignments.
No primary diagnostic target assignments.

### Paired clean counterfactual observations

Sample   Target   Noisy_qualified   Clean_qualified
P01      SAUR     903               899
P02      KPNE     74                74
P03      PAER     0                 0

The noisy dataset retained four more qualified
SAUR assignments in P01 than the clean dataset.

This observation does not demonstrate that
sequencing errors improve diagnostic accuracy.

Paired read-level analysis is required to
identify gains and losses in qualification.

P03 had no primary PAER assignments in either
dataset. Simulation provenance must be inspected
after predictions are frozen to distinguish
fragment sampling failure from alignment failure.

### Contamination model limitation

The extraction blank contained nine RPIC primary
assignments but no diagnostic target assignments.

A zero observed target count does not establish
a zero underlying contamination rate.

Only one extraction blank is available.
Between-batch contamination variability cannot
be estimated reliably from this benchmark.

### Artifact integrity

Feature extractor SHA256:
8f101f207cfd6e0d6bd1c6fa97074d233dbc15a5f9fd7537553b66994bbc992a

Frozen detector configuration SHA256:
a649ed0d37213ceb4b53f6a784318eb5cf1e36f0b73f0ef87e0873e93fb7e49a

Combined feature table SHA256:
2001474ef55173f854d3ca552fbfbe0b518427734895b7f2bae2065295729e2e

No diagnostic thresholds were modified during
feature extraction.


## Final experimental scope decision

The recruitment assignment specifies a minimum
seven-sample benchmark comprising three confirmed
infections, three healthy donors and one extraction
blank.

The implemented benchmark satisfies this requirement.

The extraction blank B01 contains nine primary
Ralstonia pickettii assignments and no primary
diagnostic target assignments.

This is a valid reagent contamination profile
and does not constitute a simulation failure.

A supplementary contamination stress experiment
was considered but will not be pursued within
the scope of this recruitment assignment.

The original seven-sample benchmark remains
the sole primary diagnostic evaluation dataset.

The paired clean counterfactual will be retained
for investigating sequencing-error effects using
the same underlying biological fragments.

The original simulation design, random seed,
ground truth, reference genomes and frozen
detector thresholds remain unchanged.

The three diagnostic methods will be evaluated
without requiring the proposed Bayesian method
to outperform the simpler alternatives.

Any absence of incremental performance benefit
will be reported transparently.

Future evaluation across additional reagent
batches may be discussed as a research priority
rather than presented as completed work.


## Statistical diagnostic detector implementation

Implemented:
- bin/call_pathogens.py
- tests/test_detector.py

Three diagnostic methods are compared.

M1:
At least one primary pathogen-aligned read.

M2:
At least three qualifying pathogen reads across
at least two distinct 10 kb genomic start windows.

M3:
M2 genomic evidence requirements combined with
Gamma-Poisson posterior predictive inference.

The frozen Gamma prior has shape 0.5 and rate 0.5.

Blank and patient extraction exposures are both
assumed to equal one.

The posterior predictive distribution is negative
binomial, obtained by integrating the Poisson
contamination likelihood over the Gamma posterior.

The predictive upper-tail probability is calculated
using scipy.stats.nbinom.sf.

The logarithmic survival probability is also
retained for numerical stability.

Bonferroni correction is applied across three
diagnostic targets per patient sample.

The adjusted significance threshold is 0.05/3.

The predictive tail probability is not the
posterior probability of clinical infection.

The extraction blank is used for calibration
and is not tested against itself by M3.

All three methods will be compared using the
same 18 patient-pathogen diagnostic pairs.

The three extraction blank pairs will be
reported separately as quality-control evidence.

The seven-sample biological benchmark remains
unchanged.

The clean counterfactual is analysed separately
using its corresponding extraction blank.

Ground truth, simulated pathogen concentration,
read provenance and hidden contamination exposure
are not inputs to the diagnostic inference script.

Predictions and their configuration will be
frozen using SHA256 checksums before formal
ground-truth evaluation.

Eight mathematical software unit tests were
implemented. Runtime test results must be
confirmed before reporting successful validation.

No additional biological simulation experiments
were introduced.


## Completed diagnostic inference experiment

Date: 2026-11-29

Container:
kizitodevbio/plasmasentinel:1.0.0

Mathematical unit tests: 8/8 passed.
Unit test runtime: 1.24 seconds.

Diagnostic inference wall-clock runtime:
1.06 seconds.

Exit status: 0.

Prediction records: 42.

Primary benchmark:
M1 positive calls: 4.
M2 positive calls: 2.
M3 positive calls: 2.

Clean counterfactual:
M1 positive calls: 4.
M2 positive calls: 2.
M3 positive calls: 2.

Primary benchmark positive calls:

M1:
P01 SAUR
P02 KPNE
N01 SAUR
N03 SAUR

M2:
P01 SAUR
P02 KPNE

M3:
P01 SAUR
P02 KPNE

Prediction freeze timestamp:
2026-11-29T19:20:20+01:00

Detector script SHA256:
b1b0a8e4daa0343467fe2f21719e7311f685ee031a0e91baed6e497ac9472247

Prediction table SHA256:
dd3f4aae06d6787de87f544fd93ccafa4527f47b11cbac6b00973e4b8ea95789

Detector audit SHA256:
ed0f4d4a5476be0d7c28461cf5ac9afd930f658f3c833ca6a0a6ec50029f94ec

All five frozen prediction artifacts passed
SHA256 integrity verification.

The detector did not consume ground truth.

The extraction blank was used for calibration
and was not tested against itself by M3.

### Predictive probability observations

N01 SAUR:
Qualified reads: 1.
Predictive tail probability: 0.2254033.
M3 call: negative.

P02 KPNE:
Qualified reads: 74.
Predictive tail probability: 3.002824e-31.
M3 call: positive.

P01 SAUR:
Qualified reads: 903.
Predictive probability underflowed to zero
at the available numerical precision.

The mathematical probability is not exactly zero.
This numerical limitation does not affect the
classification at the frozen decision threshold.

No diagnostic thresholds were modified.

Formal evaluation against ground truth follows
the prediction freeze.


## Completed formal diagnostic evaluation

Date: 2026-11-29
Completion time: 19:22:45 WAT.

Evaluation wall-clock runtime: 2.42 seconds.
Exit status: 0.

All presimulation and frozen prediction
checksums passed integrity verification.

Evaluation population:
- Seven biological samples.
- Six diagnostic patient samples.
- One extraction blank.
- Three diagnostic pathogen targets.
- 18 patient-pathogen pairs per read condition.
- Three positive and 15 negative diagnostic pairs.
- 108 evaluated method-pair records.

Primary benchmark results:

Metric                 M1       M2       M3
True positives          2        2        2
True negatives         13       15       15
False positives         2        0        0
False negatives         1        1        1
Sensitivity         66.67    66.67    66.67
Specificity         86.67   100.00   100.00
PPV                 50.00   100.00   100.00
NPV                 92.86    93.75    93.75
F1                  57.14    80.00    80.00
Accuracy            83.33    94.44    94.44
Balanced accuracy   76.67    83.33    83.33
MCC                0.4781   0.7906   0.7906

M3 descriptive 95 percent confidence intervals:

Sensitivity: 9.43 to 99.16 percent.
Specificity: 78.20 to 100.00 percent.
PPV: 15.81 to 100.00 percent.
NPV: 69.77 to 99.84 percent.

M2 and M3 eliminated both false-positive calls
observed under M1 without introducing additional
false negatives.

M2 and M3 produced identical diagnostic calls.
An incremental classification benefit from
Bayesian contamination modelling was therefore
not demonstrated in this benchmark.

P03 PAER was missed by all three methods.

The paired clean counterfactual produced
identical aggregate diagnostic performance.

This does not establish that sequencing errors
had no effect on individual read assignments.

Read-level provenance analysis is required
to characterise the underlying failure mechanisms.

Confidence intervals are descriptive because
within-sample and shared-batch dependencies
are not modelled.

No diagnostic thresholds were modified.
No additional biological samples were introduced.

Ground truth SHA256:
2b023fe94d02ff6f5070ade279da4cd8bc49adab39aa89dcf5b08e8ee57bfc87

Performance metrics SHA256:
fb543d4d620fb95ea68c7ec10bdb661b1766031e242428f4adf30f742d125aca

Formal diagnostic evaluation: COMPLETE.


## Completed mechanistic error analysis

Date: 2026-11-29
Completion time: 19:28:44 WAT.

Implementation:
bin/analyse_errors.py

Execution environment:
kizitodevbio/plasmasentinel:1.0.0

External wall-clock runtime: 1.19 seconds.
Exit status: 0.

Canonical provenance:
data/canonical/simulation_audit/read_provenance.tsv.gz

Canonical provenance SHA256:
7eb9ad4d7072005f39fe7e7fa3bfc97b5697285a02fff178beae22e132a975d8

Provenance reads: 89025.
Joined target evidence records: 2071.
Paired diagnostic-organism source reads: 1098.
Positive infection samples: 3.

Composition validation: PASS.
Read-length validation: PASS.
Feature count reconciliation: PASS.

All frozen prediction checksums remained intact.

### Infection-specific molecular recovery

P01 - Staphylococcus aureus

Pathogen concentration: 10000 copies/mL.
Expected recovered genome equivalents: 2000.
Realised recovered genome equivalents: 1953.
Expected infection reads: 1000.
Realised infection reads: 996.
Clean qualified infection reads: 899.
Noisy qualified infection reads: 903.

P02 - Klebsiella pneumoniae

Pathogen concentration: 1000 copies/mL.
Expected recovered genome equivalents: 200.
Realised recovered genome equivalents: 202.
Expected infection reads: 100.
Realised infection reads: 100.
Clean qualified infection reads: 74.
Noisy qualified infection reads: 74.

P03 - Pseudomonas aeruginosa

Pathogen concentration: 10 copies/mL.
Expected recovered genome equivalents: 2.
Realised recovered genome equivalents: 0.
Expected infection reads: 1.
Realised infection reads: 0.
Clean qualified infection reads: 0.
Noisy qualified infection reads: 0.

P03 represents the deliberately designed
near-detection-limit infection.

Its observed diagnostic failure resulted from
stochastic molecular recovery dropout rather
than sequencing error or alignment failure.

The model-derived probability of zero recovery
was 0.1353352832366127.

The model-derived probability of generating
zero infection reads was 0.4552362879853127.

These probabilities are properties of the
simulation assumptions and do not establish
a clinically validated detection limit.

### Paired sequencing-error analysis

P01 infection-derived reads:

Generated: 996.
Qualified in both conditions: 895.
Gained qualification in noisy condition: 8.
Lost qualification in noisy condition: 4.
Qualified in neither condition: 89.

Clean retention: 90.2610 percent.
Noisy retention: 90.6627 percent.

P02 infection-derived reads:

Generated: 100.
Qualified in both conditions: 73.
Gained qualification in noisy condition: 1.
Lost qualification in noisy condition: 1.
Qualified in neither condition: 25.

Clean retention: 74 percent.
Noisy retention: 74 percent.

Sequencing errors changed individual read
qualification outcomes but did not alter
sample-level diagnostic calls in this benchmark.

The observed qualification gains do not establish
that sequencing errors improve detection.

Changes in competitive alignment scoring and
reference ambiguity may explain these transitions,
but their precise mechanism was not established.

### Contamination-associated false positives

N01:

Read identifier: N01_00011629.
Source organism: Staphylococcus aureus.
Source origin: reagent contamination.
Assigned organism: Staphylococcus aureus.

The read qualified in both clean and noisy
conditions but was insufficient to satisfy
sample-level genomic evidence requirements.

N03:

Read identifier: N03_00000737.
Source organism: Staphylococcus aureus.
Source origin: reagent contamination.
Assigned organism: Staphylococcus aureus.

The read was rejected in both conditions
because of ambiguous species evidence.

Both naive false-positive diagnostic calls
originated from genuine reagent-derived
pathogen sequences rather than incorrect
species assignments.

### Scientific interpretation

The experiment distinguishes:

1. Load-driven molecular recovery failure.
2. Contamination-driven false-positive diagnosis.
3. Sequencing-error-associated changes in
   individual read qualification.

No sequencing-error-driven change in final
diagnostic classification was observed.

The clean counterfactual shares biological
fragments with the primary benchmark and is
not an independent validation cohort.

The original seven biological samples, fixed
random seed, ground truth and detector thresholds
remain unchanged.

### Generated error-analysis artifacts

results/error_analysis/target_read_provenance.tsv
results/error_analysis/evidence_origin_summary.tsv
results/error_analysis/paired_read_transitions.tsv
results/error_analysis/paired_transition_summary.tsv
results/error_analysis/infection_failure_analysis.tsv
results/error_analysis/error_analysis_audit.json

Artifact checksums:
logs/error_analysis_checksums.sha256

Mechanistic error analysis: COMPLETE.


## Modular Nextflow DSL2 implementation

Date: 2026-11-29

The existing scientific implementations were retained and wrapped
as independent Nextflow DSL2 processes.

Feature aggregation was independently tested using 14 input tables.
The resulting 42-record feature table was byte-identical to the
canonical feature table.

The scientific benchmark figure was generated inside the existing
PlasmaSentinel 1.0.0 Docker container in PDF, PNG and SVG formats.

Canonical scientific output checksums remained unchanged.

Regression verification is separate from scientific inference.
Expected benchmark outputs are not used to generate reads,
extract diagnostic features or call pathogens.

Integrated Nextflow execution and remote Docker publication
remain to be validated.

## Phase 86–88: End-to-end execution and reproducibility verification

Date: 29 November 2026

### Container compatibility correction

The initial integrated Nextflow execution failed because the
Docker image lacked the ps command required for task monitoring.

Docker image version 1.0.1 introduced procps-ng 4.0.2.
All scientific software versions remained unchanged.

Container build duration: 2 minutes 7.25 seconds.
Container dependency validation: PASS.

### Successful integrated execution

Command:
nextflow run main.nf -profile docker

Nextflow version: 26.04.3
Container: kizitodevbio/plasmasentinel:1.0.1
Workflow launch name: small_ptolemy

Start: 2026-11-29 20:51:29 WAT
Completion: 2026-11-29 20:54:04 WAT

Nextflow-reported duration: 2 minutes 31 seconds.
External wall-clock duration: 2 minutes 36.14 seconds.
Successful computational tasks: 39.
Exit status: 0.

### Reproducibility verification

All ten frozen scientific output checksums matched.

The regenerated simulation checksum manifest was identical
to the canonical manifest, covering fourteen FASTQ files
and the read provenance file.

The seven-sample primary benchmark remains unchanged:
- Three confirmed infections.
- Three healthy donor samples.
- One extraction blank.

The seven paired error-free FASTQ files are counterfactual
sequencing conditions, not independent biological samples.

Scientific predictions, performance metrics and mechanistic
error-analysis results were reproduced without changing
the simulation seed or diagnostic thresholds.

### Publication

Docker image version 1.0.0 upload completed successfully
on the second attempt, with exit status 0.

Version 1.0.1 is the corrected image used for the successful
integrated Nextflow execution. Its remote publication and
anonymous public accessibility require separate confirmation.

### Scientific limitations

Computational reproducibility does not establish clinical validity.
Pathogen simulation and detection strains were separated, but
independent sample-level held-out validation was not performed.
The benchmark composition was known before threshold freezing.

No additional scientific experiments or threshold adjustments
were performed during this integration and verification phase.


## Phase 91: Final scientific figure refinement

Date: 29 November 2026
Completion time: 22:40 WAT

The scientific figure-generation script was updated to improve
presentation without changing the underlying analysis.

Changes:
- Corrected PPV terminology.
- Introduced italicised bacterial species names.
- Added numerical annotations to all bars.
- Explicitly displayed zero-read outcomes.
- Improved typography, axis labels and panel layout.
- Documented the symmetrical logarithmic scale.
- Generated PDF, PNG and SVG figure formats.

The revised figure was generated successfully using Docker
image kizitodevbio/plasmasentinel:1.0.1.

All ten canonical scientific output checksums passed.

Updated figure-generation script SHA256:
01d82f059a2403cdc382ee983cdf8bc938305291a67c64b0477ff97f7f0f335d

No simulation parameters, diagnostic thresholds, predictions
or performance metrics were modified.

The figure was visually inspected and accepted for inclusion
in the recruitment assignment.


## Phase 97: Repository and container publication

Date: 29 November 2026

GitHub repository:
https://github.com/kizito-devbio/PlasmaSentinel

Initial Git commit:
87e63ecfd434b5d62d644271490d7ab5a5867aa7

Initial repository contents:
- 67 files
- 8001 insertions
- Main branch synchronised with origin/main

Docker image:
kizitodevbio/plasmasentinel:1.0.1

Remote manifest digest:
sha256:684c09117cf48856a89e2f459e4a0441683973bc57120b7dfd64a211a96d1fde

Docker push duration: 19 minutes 39.33 seconds.
Docker push exit status: 0.
Remote image manifest verification: PASS.

Repository and container publication completed successfully.
Unauthenticated public accessibility has not been verified.

No scientific parameters or results were modified.


## Phase 98 — Independent stochastic validation

Date: 2026-11-29
Completion: 23:24:07 WAT
Prespecified protocol commit: a5ddfaf

The original seven-sample benchmark was preserved.
A separate seven-sample dataset was generated using seed
308860, with all other simulation parameters unchanged.

The frozen detector and its thresholds were reused without
modification. Ground truth was used for evaluation only.

### Execution

- Simulation: 26.584 seconds
- Alignment: 55.70 seconds
- Feature extraction: 5.72 seconds
- Classification, evaluation and error analysis: 2.17 seconds
- Reads per sequencing condition: 89,686
- Primary FASTQ files: 7
- Matched error-free FASTQ files: 7

### Independent ONT-like performance

M1: TP=2, TN=11, FP=4, FN=1
M2: TP=2, TN=14, FP=1, FN=1
M3: TP=2, TN=15, FP=0, FN=1

M3 sensitivity: 66.67%
M3 specificity: 100%
M3 PPV: 100%
M3 NPV: 93.75%
M3 F1: 0.8000
M3 MCC: 0.7906
M3 accuracy: 94.44%

### Incremental contamination-model benefit

The validation extraction blank contained three qualified
S. aureus reads. Healthy donor N03 contained four qualified
S. aureus reads across four genomic windows.

M2 incorrectly classified N03 as positive.

M3 correctly withheld the infection call because the
posterior predictive tail probability (0.2330377555)
exceeded the prespecified adjusted threshold (0.05/3).

Post-evaluation provenance confirmed that all four
qualified N03 reads originated from reagent contamination.

### Low-biomass failure analysis

Original P03:
Zero recovered genome equivalents and zero infection reads.

Validation P03:
One recovered genome equivalent and zero infection reads.

The two experiments demonstrate molecular recovery dropout
and fragment generation dropout, respectively.

Neither failure was caused by sequencing errors.

### Paired sequencing-error analysis

S. aureus:
1000 generated infection reads, 912 clean qualified,
911 noisy qualified.

K. pneumoniae:
100 generated infection reads, 82 clean qualified,
81 noisy qualified.

No final diagnostic decisions changed between the matched
clean and noisy sequencing conditions.

### Integrity and limitations

All ten original scientific checksums passed.
All five original frozen prediction checksums passed.
All five validation prediction checksums passed.

No thresholds or seeds were changed after evaluation.

The validation experiment assesses an independent stochastic
realisation of the same simulator. It does not establish
external clinical generalisation or an empirical limit of
detection.


## Phase 100 — Final computational reproducibility

Date: 2026-11-29

Primary benchmark:
- Simulation seed: 308859
- Fresh-clone Nextflow tasks: 39/39
- Nextflow runtime: 2m 50s
- External wall-clock runtime: 2m 54.59s
- Scientific checksum verification: 10/10 PASS
- Simulation checksum manifest: 15/15 matching entries

Independent validation:
- Simulation seed: 308860
- Initial Nextflow execution: exit status 1
- Initial wall-clock runtime: 2m 39.32s
- Failure: canonical verification incorrectly enabled
  when the command-line parameter was supplied as false.
- Correction: explicit Boolean conversion in main.nf.
- Corrected execution: 38/38 successful tasks
- Cached tasks: 37
- Newly executed tasks: 1
- Resumed wall-clock runtime: 11.61s
- Final exit status: 0

Published Docker image:
kizitodevbio/plasmasentinel:1.0.1

Registry digest:
sha256:684c09117cf48856a89e2f459e4a0441683973bc57120b7dfd64a211a96d1fde

Independent performance metrics, diagnostic predictions
and simulation checksum manifests matched the previously
generated independent validation outputs exactly.

All five frozen detector checksums and all ten original
scientific checksums remained unchanged.

No scientific thresholds, algorithms or simulation seeds
were modified during the workflow correction.

The fresh-clone test was performed on the development
computer. The independent validation uses the same
simulation model with a separate stochastic seed.
Neither experiment constitutes external clinical validation.


## Phase 101–102: Input-derived validation and final regression

### Objective

Remove unnecessary benchmark-specific numerical assertions
while preserving the scientific design, detector thresholds,
reference accessions, simulation seed and original results.

### Implementation

Five scripts were updated:

- bin/simulate_reads.py
- bin/prepare_references.py
- bin/create_ground_truth.py
- bin/evaluate_detector.py
- bin/analyse_errors.py

Validation dimensions are now derived from the supplied
sample design, reference manifests, ground truth and
simulation summaries.

Undefined evaluation metrics are handled explicitly.

No changes were made to the pathogen detector, statistical
contamination model, evidence thresholds or simulation
random-number generation.

### Evaluator regression

All six evaluation outputs were byte-for-byte identical
to the original validated outputs.

### Final Nextflow execution

- Execution name: soggy_laplace
- Nextflow version: 26.04.3
- Workflow revision: be64133089
- Completed: 2026-11-29 23:55:49 WAT
- Duration: 3 minutes 8 seconds
- CPU hours: 0.3
- Successful tasks: 39/39
- Execution mode: fresh run without resume
- Container: published Docker image pinned by digest

Container digest:
sha256:684c09117cf48856a89e2f459e4a0441683973bc57120b7dfd64a211a96d1fde

### Verification

- Canonical scientific checksums: 10/10 passed.
- Simulation checksum manifests: identical.
- Frozen detector checksums: 5/5 passed.
- Original scientific checksums: 10/10 passed.
- Detector unit tests: 8/8 passed in 1.16 seconds.
- Git diff whitespace validation: passed.

Final verification performed on 2026-11-30.

### Interpretation

The refactoring preserved the original benchmark results
and improved input-derived validation.

These checks establish reproducibility for the defined
benchmark. They do not establish clinical validity or
unrestricted scalability to arbitrary organism panels.

The standalone batch scripts retain their original
benchmark-specific sample identifiers. The primary
execution interface is the Nextflow workflow.

Computational development is complete.
