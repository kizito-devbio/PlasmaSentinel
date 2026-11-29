# PlasmaSentinel

**A reproducible benchmark for contamination-aware pathogen detection
in simulated long-read plasma metagenomic sequencing data.**

Developed by Kizito Ibeojo Sylvester-Ali

## Background

Detecting pathogens from plasma cell-free DNA (cfDNA) is not simply
a question of identifying microbial sequences. In low-biomass samples,
the distinction between infection, background microbial DNA and reagent
contamination can be difficult to establish. Sequencing errors and
incomplete reference databases introduce further uncertainty.

I developed PlasmaSentinel to investigate these challenges within a
controlled computational experiment. The central question is whether
a pathogen detection method can distinguish genuine infection from
background signals while remaining sensitive to low pathogen loads
under simulated Oxford Nanopore-like sequencing conditions.

The project combines stochastic biological simulation, competitive
genomic alignment, feature-based classification and Bayesian
contamination modelling in a reproducible Nextflow DSL2 workflow.

Rather than training a supervised machine learning classifier on a
very small dataset, I use interpretable diagnostic rules and an explicit
statistical model of background contamination.

## Workflow

PlasmaSentinel consists of three scientific subworkflows and a final
reproducibility verification process.

```mermaid
flowchart TD

    INPUT["Public NCBI RefSeq genomes"]
    DESIGN["Benchmark design and simulation parameters"]
    CONFIG["Detector configuration"]

    subgraph SIM["1. Simulation"]
        direction TB
        ACQ["ACQUIRE_REFERENCES"]
        PREP["PREPARE_REFERENCES"]
        TRUTH["GENERATE_GROUND_TRUTH"]
        SIMREAD["SIMULATE_READS"]

        ACQ --> PREP
        ACQ --> TRUTH
        PREP --> SIMREAD
    end

    INPUT --> ACQ
    DESIGN --> TRUTH
    DESIGN --> SIMREAD

    SIMREAD --> NOISY["7 ONT-like FASTQ files"]
    SIMREAD --> CLEAN["7 matched error-free FASTQ files"]
    SIMREAD --> PROV["Simulation provenance"]
    TRUTH --> GT["ground_truth.tsv"]

    subgraph DET["2. Pathogen detection"]
        direction TB
        INDEX["BUILD_INDEX"]
        ALIGN["ALIGN_READS"]
        FEATURES["EXTRACT_FEATURES"]
        MERGE["MERGE_FEATURES"]
        CALL["CALL_PATHOGENS"]

        INDEX --> ALIGN
        ALIGN --> FEATURES
        FEATURES --> MERGE
        MERGE --> CALL
    end

    PREP --> INDEX
    PREP --> FEATURES
    NOISY --> ALIGN
    CLEAN --> ALIGN

    CONFIG --> INDEX
    CONFIG --> ALIGN
    CONFIG --> FEATURES
    CONFIG --> CALL

    CALL --> PRED["M1, M2 and M3 diagnostic calls"]

    subgraph EVAL["3. Evaluation and error analysis"]
        direction TB
        EVALUATE["EVALUATE_DETECTOR"]
        ERRORS["ANALYSE_ERRORS"]
        FIGURE["GENERATE_FIGURE"]

        EVALUATE --> ERRORS
        EVALUATE --> FIGURE
        ERRORS --> FIGURE
    end

    GT --> EVALUATE
    PRED --> EVALUATE
    PROV --> ERRORS
    DESIGN --> ERRORS
    CONFIG --> ERRORS
    FEATURES --> ERRORS
    MERGE --> ERRORS

    EVALUATE --> METRICS["Diagnostic performance"]
    ERRORS --> ATTRIB["Mechanistic failure attribution"]
    FIGURE --> PLOT["Benchmark figure"]

    PREP --> VERIFY["VERIFY_OUTPUTS"]
    GT --> VERIFY
    MERGE --> VERIFY
    PRED --> VERIFY
    METRICS --> VERIFY
    ATTRIB --> VERIFY

    VERIFY --> REPORT["Reproducibility verification"]

    classDef input fill:#E8EEF5,stroke:#52769A,color:#20364D
    classDef simulation fill:#E3F2ED,stroke:#398675,color:#194B40
    classDef detection fill:#E4EDF7,stroke:#356FA3,color:#20364D
    classDef evaluation fill:#FFF1DC,stroke:#C68A32,color:#694715
    classDef output fill:#F1F3F5,stroke:#89939E,color:#303B45

    class INPUT,DESIGN,CONFIG input
    class ACQ,PREP,TRUTH,SIMREAD simulation
    class INDEX,ALIGN,FEATURES,MERGE,CALL detection
    class EVALUATE,ERRORS,FIGURE evaluation
    class NOISY,CLEAN,PROV,GT,PRED,METRICS,ATTRIB,PLOT,VERIFY,REPORT output
```

Ground truth and simulation provenance are kept outside the diagnostic
inference stage. Ground truth is used to evaluate predictions, while
read provenance supports retrospective investigation of diagnostic
failures.

## Benchmark design

The benchmark represents six patient samples and one extraction blank.

| Sample | Category | Infection target | Load (copies/mL) |
|---|---|---|---:|
| P01 | Confirmed infection | *Staphylococcus aureus* | 10,000 |
| P02 | Confirmed infection | *Klebsiella pneumoniae* | 1,000 |
| P03 | Confirmed infection | *Pseudomonas aeruginosa* | 10 |
| N01 | Healthy donor | None | 0 |
| N02 | Healthy donor | None | 0 |
| N03 | Healthy donor | None | 0 |
| B01 | Extraction blank | None | 0 |

The three positive samples span three orders of magnitude in pathogen
concentration. The lowest concentration was deliberately selected to
investigate detection under limited molecular recovery.

Each sample is generated under two matched sequencing conditions:

- ONT-like sequencing errors, forming the primary benchmark.
- Error-free sequencing, used to isolate the contribution of
  sequencing errors to diagnostic failure.

Both conditions contain the same underlying sampled DNA fragments.
The fourteen FASTQ files therefore represent seven independent
simulated samples, not fourteen independent biological samples.

## Reference genomes

The simulation uses real genomic sequences obtained from public
NCBI RefSeq records rather than randomly generated nucleotide
sequences.

For the three diagnostic pathogens, different assemblies are used
for simulation and detection. This avoids evaluating the detector
against the exact pathogen genomes from which the reads originated.

| Organism | RefSeq assembly | Usage |
|---|---|---|
| *S. aureus* | GCF_057127025.1 | Simulation |
| *S. aureus* | GCF_057077345.1 | Detection |
| *K. pneumoniae* | GCF_061393035.1 | Simulation |
| *K. pneumoniae* | GCF_004311565.2 | Detection |
| *P. aeruginosa* | GCF_059737275.1 | Simulation |
| *P. aeruginosa* | GCF_059135445.1 | Detection |
| *S. epidermidis* | GCF_052063235.1 | Both |
| *S. argenteus* | GCF_000236925.1 | Both |
| *K. variicola* | GCF_988244305.1 | Both |
| *R. pickettii* | GCF_016466415.2 | Both |

Human chromosome 22 (NC_000022.11, GRCh38.p14) is used as a
computationally manageable representation of human genomic background.

Reference selection, accession versions, download provenance and
integrity information are available in:

- [Reference selection](assets/reference_selection.tsv)
- [Bacterial reference manifest](assets/reference_manifest.tsv)
- [Human reference manifest](assets/host_reference_manifest.tsv)

## Simulation

### Molecular recovery and pathogen abundance

A pathogen's concentration in plasma does not directly determine
the number of sequencing reads recovered from it. DNA can be lost
during extraction and library preparation, particularly when the
starting concentration is low.

To represent this uncertainty, molecular recovery and subsequent
fragment generation are modelled as two stochastic processes.

For a pathogen concentration C, plasma volume V and molecular
recovery efficiency eta:

$$
M \sim \operatorname{Poisson}(CV\eta)
$$

The number of infection-derived sequencing fragments is then:

$$
R \mid M \sim \operatorname{Poisson}(M\lambda)
$$

The simulation assumes a plasma volume of 1 mL, molecular recovery
efficiency of 20%, and an expected yield of 0.5 sequenced fragments
per recovered genome equivalent.

These are experimental modelling assumptions, not empirically
measured clinical recovery parameters.

The expected infection-derived read counts are consequently
1,000, 100 and 1 for P01, P02 and P03, respectively.

### Fragment lengths and sequencing errors

Fragments are sampled from real reference genomes using a truncated
lognormal length distribution between 500 and 10,000 bp, with a
median distribution parameter of 1,900 bp.

Individual read error probabilities are drawn from:

$$
p_i \sim \operatorname{Beta}(6.4,73.6)
$$

This gives a nominal mean error probability of 8%, while allowing
error rates to vary between reads.

| Error type | Proportion of error events |
|---|---:|
| Substitution | 35% |
| Insertion | 25% |
| Deletion | 40% |

Insertions and deletions together account for 65% of modelled error
events. Indel positions within homopolymer runs of at least four
identical nucleotides receive twice the relative sampling weight.

This is a simplified ONT-like error model. It is not intended to
reproduce the complete error characteristics of a particular
Nanopore chemistry or basecalling model.

### Host background and contamination

Human DNA forms the dominant component of the patient samples.

The benchmark also includes *S. epidermidis*, *S. argenteus* and
*K. variicola* as background or closely related organisms that
could complicate species-level identification.

Reagent contamination is represented using *Ralstonia pickettii*
and *Staphylococcus aureus*. A shared batch contamination intensity
is sampled from a Gamma distribution, followed by sample-specific
Poisson sampling of contaminant reads.

All seven samples are exposed to the shared contamination process.
Sample N03 receives threefold contamination exposure to investigate
the consequences of unequal background contamination.

The extraction blank contains no original biological template.
Any reads recovered from it originate from simulated reagent
contamination.

### Ground truth

The [ground truth](assets/ground_truth.tsv) contains 56
sample-organism records describing the biological design before
contamination, molecular recovery and sequencing.

It includes explicit organism absences and distinguishes template
presence from true infection.

The simulation uses a fixed random seed of 308859.

Further details are provided in the
[simulation model documentation](docs/SIMULATION_MODEL.md)
and [simulation configuration](assets/simulation_parameters.json).

## Pathogen detection

Reads are competitively aligned against pathogen, background
organism and human reference sequences using Minimap2 with the
`map-ont` preset.

Competitive alignment is important here because a read aligning
to a pathogen does not necessarily provide sufficient evidence
for species-specific identification.

Three diagnostic approaches are compared.

### M1: Naive alignment baseline

A pathogen is called present if at least one primary alignment
supports that species.

This deliberately permissive baseline illustrates the consequences
of treating sequence detection as evidence of infection without
considering the strength or distribution of that evidence.

### M2: Genomic evidence-filtered detection

M2 evaluates alignment reliability and species specificity before
making a sample-level diagnostic call.

| Read-level feature | Minimum requirement |
|---|---:|
| Mapping quality | 20 |
| Alignment identity | 80% |
| Query coverage | 70% |
| Aligned query bases | 300 |
| Relative competing-species alignment score margin | 5% |

A positive diagnostic call additionally requires at least three
qualified reads distributed across at least two distinct
10 kb genomic windows.

The alignment thresholds accommodate simulated long-read errors
while rejecting weak or ambiguous matches. The sample-level
requirements reduce dependence on isolated reads and evidence
restricted to a single genomic region.

These are heuristic diagnostic thresholds, not clinically
established cut-offs.

### M3: Contamination-aware statistical detection

M3 extends M2 by evaluating whether the observed qualified read
count is compatible with the background contamination estimated
from the extraction blank.

For a target pathogen, the background intensity is assigned a
Gamma prior:

$$
\theta \sim \operatorname{Gamma}(0.5,0.5)
$$

Given B qualified reads in the blank and blank exposure e_b,
the posterior distribution is:

$$
\theta \mid B \sim
\operatorname{Gamma}(0.5+B,\;0.5+e_b)
$$

Integrating over this posterior gives a negative binomial
posterior predictive distribution for the expected background
read count in a patient sample.

M3 requires the M2 genomic evidence criteria to be satisfied
and the posterior predictive upper-tail probability to be no
greater than 0.05/3, accounting nominally for the three
diagnostic targets tested within each sample.

Equal patient and blank exposure is assumed during inference.
The detector does not receive the hidden sample-specific
contamination exposure used by the simulator.

The complete detector configuration is available in
[detector_parameters.json](conf/detector_parameters.json).

## Results

The primary benchmark contains 89,025 reads, approximately
98.51% of which originate from the human reference.

Evaluation is performed across 18 patient-pathogen pairs,
comprising three true infection-positive pairs and fifteen
infection-negative pairs. The extraction blank is assessed
separately as a laboratory control.

Given this class imbalance, sensitivity, specificity, positive
predictive value and balanced accuracy are more informative
than accuracy alone.

| Metric | M1 | M2 | M3 |
|---|---:|---:|---:|
| True positives | 2 | 2 | 2 |
| True negatives | 13 | 15 | 15 |
| False positives | 2 | 0 | 0 |
| False negatives | 1 | 1 | 1 |
| Sensitivity | 66.67% | 66.67% | 66.67% |
| Specificity | 86.67% | 100% | 100% |
| PPV | 50.00% | 100% | 100% |
| F1 score | 57.14% | 80.00% | 80.00% |
| Balanced accuracy | 76.67% | 83.33% | 83.33% |

![PlasmaSentinel benchmark performance](docs/benchmark/benchmark_performance.png)

**Figure 1.** Diagnostic performance across the three detection
methods (A), expected and realised infection-derived read counts
(B), and qualified infection-derived reads under matched error-free
and ONT-like sequencing conditions (C). Panels B and C use a
symmetrical logarithmic scale with a linear region between zero
and one read. Numerical annotations represent untransformed values.

The genomic evidence requirements eliminated both false positives
observed with the naive baseline without introducing additional
false negatives.

M3 produced the same diagnostic classifications as M2.
Consequently, this benchmark does not establish an independent
performance benefit from the Bayesian contamination component.

Full performance estimates, confidence intervals and diagnostic
errors are available in [docs/benchmark](docs/benchmark/).

## Understanding the diagnostic failures

### Low-load molecular dropout

The most informative failure occurred in P03, the deliberately
low-load *P. aeruginosa* infection.

| Pathogen | Expected reads | Realised reads | Qualified error-free | Qualified ONT-like |
|---|---:|---:|---:|---:|
| *S. aureus* | 1,000 | 996 | 899 | 903 |
| *K. pneumoniae* | 100 | 100 | 74 | 74 |
| *P. aeruginosa* | 1 | 0 | 0 | 0 |

Although the original sample contained a simulated infection
at 10 copies/mL, no pathogen genome equivalents were recovered
during stochastic molecular sampling.

Under the specified recovery model, the probability of recovering
zero genome equivalents at this concentration is approximately
13.53%.

The probability of generating zero infection-derived reads,
including both recovery and fragment-generation uncertainty,
is approximately 45.52%.

The resulting false negative therefore arose before sequencing.
Improving alignment or classification alone would not recover
molecules absent from the sequencing library.

This is a model-dependent observation, not an experimentally
established clinical limit of detection.

### Contamination-associated false positives

The naive detector produced false-positive *S. aureus* calls
in healthy samples N01 and N03.

Read-level provenance established that these signals originated
from genuine reagent-derived *S. aureus* sequences rather than
incorrect taxonomic assignments.

The genomic evidence-filtered and contamination-aware detectors
rejected both signals.

The extraction blank contained nine *R. pickettii* reads but
no realised *S. aureus* reads. This illustrates an important
limitation of relying on a single extraction blank: absence of
a contaminant in the control does not guarantee its absence
from patient samples.

### Sequencing-error effects

Comparing matched error-free and noisy reads allowed sequencing
errors to be investigated independently of molecular sampling.

Sequencing errors changed the qualification of individual reads,
but did not change the final diagnostic classifications in this
benchmark.

The slightly higher qualified read count for noisy *S. aureus*
reads should not be interpreted as evidence that sequencing
errors improve diagnostic sensitivity. It reflects alignment
and filtering differences within this particular simulation.

## Running PlasmaSentinel

### Requirements

- Nextflow
- Docker
- Internet access for public reference genome acquisition
- Linux/amd64-compatible execution environment

The workflow was tested with Nextflow 26.04.3 and Docker 29.1.3.

The container includes the following scientific software:

| Software | Tested version |
|---|---|
| Python | 3.11.18 |
| Minimap2 | 2.28-r1209 |
| Samtools | 1.20 |
| NumPy | 1.26.4 |
| SciPy | 1.13.1 |
| Pandas | 2.2.2 |
| Matplotlib | 3.9.2 |
| Biopython | 1.84 |
| scikit-learn | 1.5.2 |
| pytest | 8.3.3 |

The configured container image is
`kizitodevbio/plasmasentinel:1.0.1`.

### Execute the complete benchmark

From the project root:

```bash
nextflow run main.nf -profile docker
```

This command acquires the reference genomes, generates the
ground truth and sequencing datasets, performs pathogen
detection, evaluates the predictions, investigates errors,
generates the figure and verifies the scientific outputs.

If the remote container is unavailable, the image can be
built locally using the supplied Dockerfile:

```bash
docker build -t kizitodevbio/plasmasentinel:1.0.1 .
```

The same Nextflow execution command can then be used.

To resume an interrupted execution:

```bash
nextflow run main.nf -profile docker -resume
```

## Repository structure

```text
PlasmaSentinel/
├── assets/
│   ├── benchmark_design.tsv
│   ├── ground_truth.tsv
│   ├── simulation_parameters.json
│   ├── reference_selection.tsv
│   ├── reference_manifest.tsv
│   ├── host_reference_manifest.tsv
│   ├── conda-linux-64.lock
│   └── validation/
├── bin/
│   ├── create_ground_truth.py
│   ├── simulate_reads.py
│   ├── extract_features.py
│   ├── call_pathogens.py
│   ├── evaluate_detector.py
│   ├── analyse_errors.py
│   ├── generate_figure.py
│   └── verify_outputs.py
├── conf/
│   ├── detector_parameters.json
│   └── modules.config
├── modules/
├── subworkflows/
│   ├── simulation.nf
│   ├── detection.nf
│   └── evaluation.nf
├── docs/
│   ├── SIMULATION_MODEL.md
│   ├── RESEARCH_LOG.md
│   └── benchmark/
├── tests/
│   └── test_detector.py
├── Dockerfile
├── environment.yml
├── main.nf
├── nextflow.config
└── README.md
```

The tree highlights the principal analysis scripts and configuration
files. Additional reference acquisition and execution utilities
are retained in `bin/`.

Generated FASTQ files, reference databases, alignment files and
temporary execution directories are excluded from version control.

## Workflow outputs

Results are written to `results_nextflow/` by default.

| Relative output path | Description |
|---|---|
| `ground_truth/assets/ground_truth.tsv` | Presimulation biological truth |
| `simulation/simulated/benchmark/` | Primary ONT-like FASTQ files |
| `simulation/simulated/counterfactual/` | Matched error-free FASTQ files |
| `simulation/simulated/simulation_audit/` | Read provenance and simulation summaries |
| `alignments/` | Compressed PAF alignments |
| `features/all_features.tsv` | Combined diagnostic evidence |
| `detection/detection/diagnostic_calls.tsv` | Pathogen presence/absence predictions |
| `evaluation/performance_metrics.tsv` | Diagnostic metrics and confidence intervals |
| `evaluation/diagnostic_errors.tsv` | Incorrect diagnostic calls |
| `error_analysis/infection_failure_analysis.tsv` | Mechanistic failure attribution |
| `error_analysis/paired_transition_summary.tsv` | Paired read qualification analysis |
| `figures/benchmark_performance.pdf` | Vector scientific figure |
| `validation/reproducibility_verification.tsv` | Scientific checksum verification |
| `execution/` | Nextflow trace, timeline, report and DAG |

## Computational reproducibility

The integrated workflow was successfully executed on
29 November 2026.

| Execution measure | Observed result |
|---|---|
| Nextflow processes | 13 |
| Successful tasks | 39 |
| Nextflow-reported duration | 2 min 31 s |
| External wall-clock duration | 2 min 36.14 s |
| Integrated simulation runtime | 25.287 s |
| Scientific output checksum checks | 10/10 passed |
| Simulation checksum manifest comparison | Identical |
| Exit status | 0 |

Repeated simulations within the tested Docker environment
produced identical checksums for the fourteen FASTQ files
and read provenance file.

Small differences were observed between local and containerised
noisy-read generation. Deterministic reproducibility is therefore
claimed within the tested container environment rather than
across arbitrary software versions or platforms.

The Dockerfile, environment specification and explicit Conda
package list are retained. Rebuilding directly from the explicit
package list has not been independently tested.

The scientific development history, including implementation
decisions, execution failures, corrections and validation results,
is recorded in the [research log](docs/RESEARCH_LOG.md).

## Limitations and clinical relevance

This experiment was designed to investigate diagnostic behaviour,
not to establish clinical performance.

Separate pathogen assemblies were used for simulation and
detection. Detector thresholds were frozen before alignment,
and predictions were frozen before formal ground-truth evaluation.

However, the simulation composition was known before threshold
freezing. Independent sample-level held-out validation and
cross-validation were not performed.

The small number of positive samples also introduces considerable
uncertainty into the performance estimates. For example, the
observed sensitivity of 66.67% has an exact 95% binomial confidence
interval of approximately 9.43-99.16%. These intervals are
descriptive because diagnostic pairs within a sample are not
necessarily independent.

Other limitations include the use of a single human chromosome,
one reagent batch, one extraction blank and simplified recovery
and sequencing-error models.

The simulated fragment lengths follow the long-read benchmark
design rather than the substantially shorter fragment lengths
typically associated with native plasma cfDNA.

Pathogen species and concentration are also confounded: each
positive concentration is represented by a different species.
The experiment cannot independently estimate species-specific
concentration-response relationships.

Two clinical failure modes are particularly relevant:

**Reagent contamination.** Genuine pathogen DNA may be detected
in an uninfected patient. Multiple extraction blanks, batch-aware
background estimation and orthogonal confirmation would help
reduce this risk.

**Reference database limitations.** Divergent strains or missing
reference genomes may reduce alignment sensitivity or introduce
ambiguous species assignments. Broader reference diversity and
independent validation against unseen strains would help address
this problem.

## Future directions

With a larger dataset and additional computational resources,
I would prioritise two extensions.

First, independent validation across multiple reagent batches,
pathogen strains, concentrations and extraction controls would
allow the diagnostic thresholds and contamination model to be
assessed under more representative conditions.

Second, incorporating empirical plasma fragment-length
distributions, molecular recovery measurements and observed
Nanopore error profiles would reduce dependence on assumed
simulation parameters.

## Author

Kizito Ibeojo Sylvester-Ali

Research interests: computational genomics, pathogen genomic
surveillance, reproducible bioinformatics and statistical
approaches to infectious disease diagnostics.

PlasmaSentinel is intended for research and methodological
evaluation, not clinical diagnosis or patient management.

