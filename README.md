# PlasmaSentinel

A Nextflow DSL2 workflow for simulation, contamination-aware
pathogen detection and evaluation of long-read plasma
metagenomic sequencing data.

PlasmaSentinel generates synthetic sequencing datasets from
public reference genomes, performs competitive genomic alignment,
extracts species-specific evidence and evaluates pathogen detection
under variable microbial abundance, host background, reagent
contamination and ONT-like sequencing errors.

The workflow uses rule-based detection and a Gamma-Poisson
contamination model rather than supervised classifier training.

## Requirements

- Nextflow
- Docker
- Java compatible with the installed Nextflow version
- Linux/amd64-compatible execution environment
- Internet access for reference genome acquisition

The workflow was tested using Nextflow 26.04.3 and Docker 29.1.3.

## Installation and usage

Clone the repository:

```bash
git clone https://github.com/kizito-devbio/PlasmaSentinel.git
cd PlasmaSentinel
```

Run the complete workflow:

```bash
nextflow run main.nf -profile docker
```

The default container is:

```text
kizitodevbio/plasmasentinel:1.0.1
```

The container is available through
[Docker Hub](https://hub.docker.com/r/kizitodevbio/plasmasentinel).

For execution with the exact validated container image:

```bash
nextflow run main.nf \
    -profile docker \
    --container kizitodevbio/plasmasentinel@sha256:684c09117cf48856a89e2f459e4a0441683973bc57120b7dfd64a211a96d1fde
```

To resume an interrupted execution:

```bash
nextflow run main.nf -profile docker -resume
```

Results are written to `results_nextflow/` by default.

## Workflow

The workflow comprises three subworkflows and a final
reproducibility verification process.

```mermaid
flowchart TD
    A[Reference genomes] --> B[Reference preparation]
    C[Benchmark design] --> D[Ground truth generation]
    A --> D
    B --> E[Read simulation]
    C --> E

    E --> F[ONT-like reads]
    E --> G[Matched error-free reads]
    E --> H[Read provenance]

    B --> I[Reference indexing]
    I --> J[Competitive alignment]
    F --> J
    G --> J

    J --> K[Feature extraction]
    K --> L[Feature aggregation]
    L --> M[Pathogen detection]

    M --> N[Performance evaluation]
    D --> N

    H --> O[Error analysis]
    K --> O
    L --> O

    N --> P[Figure generation]
    O --> P

    B --> Q[Reproducibility verification]
    D --> Q
    L --> Q
    M --> Q
    N --> Q
    O --> Q
```

Ground truth is used for evaluation only. Simulation provenance
is used for retrospective error analysis. Neither is supplied
to the pathogen detection stage.

## Benchmark design

The default benchmark contains seven simulated samples:
three infection-positive samples, three healthy donor samples
and one extraction blank.

| Sample | Category | Infection target | Copies/mL |
|---|---|---|---:|
| P01 | Positive | *Staphylococcus aureus* | 10,000 |
| P02 | Positive | *Klebsiella pneumoniae* | 1,000 |
| P03 | Positive | *Pseudomonas aeruginosa* | 10 |
| N01 | Negative | None | 0 |
| N02 | Negative | None | 0 |
| N03 | Negative | None | 0 |
| B01 | Extraction blank | None | 0 |

Each sample is generated under two matched conditions:

- ONT-like sequencing errors.
- Error-free sequencing.

Both conditions originate from the same sampled DNA fragments.
The resulting fourteen FASTQ files represent seven simulated
samples rather than fourteen independent biological samples.

The sample design is defined in
[`assets/benchmark_design.tsv`](assets/benchmark_design.tsv).

## Reference genomes

Reference sequences are obtained from public NCBI RefSeq records.

Separate assemblies are used for simulation and detection of
the three diagnostic pathogens. Background organisms and the
human reference are shared between the two databases.

| Organism | RefSeq accession | Usage |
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
| *Homo sapiens*, chromosome 22 | NC_000022.11 | Both |

Human chromosome 22 is obtained from GRCh38.p14 and serves as
a reduced representation of human genomic background.

Reference acquisition includes accession, sequence integrity
and checksum validation.

Reference metadata:

- [Reference selection](assets/reference_selection.tsv)
- [Bacterial reference manifest](assets/reference_manifest.tsv)
- [Human reference manifest](assets/host_reference_manifest.tsv)

## Simulation model

### Molecular recovery

Molecular recovery and sequencing fragment generation are
modelled as successive Poisson processes.

For pathogen concentration $C$, plasma volume $V$ and
recovery efficiency $\eta$:

$$
M \sim \operatorname{Poisson}(CV\eta)
$$

The number of infection-derived reads is:

$$
R \mid M \sim \operatorname{Poisson}(M\lambda)
$$

where $\lambda$ represents the expected number of sequenced
fragments per recovered genome equivalent.

| Parameter | Default |
|---|---:|
| Plasma volume | 1 mL |
| Molecular recovery efficiency | 0.20 |
| Fragments per recovered genome equivalent | 0.5 |
| Random seed | 308859 |

The expected infection-derived read counts for the three
positive samples are 1,000, 100 and 1, respectively.

### Read lengths and sequencing errors

DNA fragments are sampled from reference genome regions
containing canonical nucleotides.

Fragment lengths follow a truncated lognormal distribution.
Read-specific error probabilities follow a Beta distribution.

| Parameter | Default |
|---|---:|
| Minimum fragment length | 500 bp |
| Maximum fragment length | 10,000 bp |
| Lognormal median parameter | 1,900 bp |
| Lognormal sigma | 0.7 |
| Mean error probability | 0.08 |
| Beta concentration | 80 |
| Substitution fraction | 0.35 |
| Insertion fraction | 0.25 |
| Deletion fraction | 0.40 |
| Minimum homopolymer run | 4 bases |
| Homopolymer indel weight | 2.0 |

The read-specific error probability is sampled from:

$$
p_i \sim \operatorname{Beta}(6.4,73.6)
$$

Insertions and deletions account for 65% of modelled error
events. Indel positions within homopolymer runs receive
increased sampling weight.

Matched error-free and noisy reads retain corresponding read
identifiers for retrospective comparison.

### Host background and contamination

Human DNA forms the dominant component of the patient samples.

*Staphylococcus epidermidis*, *Staphylococcus argenteus*
and *Klebsiella variicola* are included as background or
closely related organisms.

Reagent contamination is represented by *Ralstonia pickettii*
and *Staphylococcus aureus*. Batch-level contamination
intensities are sampled from Gamma distributions, followed
by sample-specific Poisson sampling.

All samples are exposed to the shared contamination process.
N03 receives threefold contamination exposure.

The extraction blank contains no original biological template.

### Ground truth

The ground-truth table records the biological sample design
before molecular recovery, reagent contamination and
sequencing.

It contains one row per sample-organism combination,
including explicit absences and separate indicators for
template presence and true infection.

The default design contains 56 ground-truth records,
including 21 diagnostic target pairs.

See:

- [Ground truth](assets/ground_truth.tsv)
- [Simulation parameters](assets/simulation_parameters.json)
- [Simulation model documentation](docs/SIMULATION_MODEL.md)

## Pathogen detection

Reads are aligned competitively against pathogen, background
organism and human reference sequences using Minimap2 with
the `map-ont` preset.

Primary and secondary alignments are retained for assessment
of alignment quality and competing species evidence.

Three detection methods are evaluated.

### M1: Alignment baseline

A pathogen is called present when at least one primary
alignment supports the target species.

### M2: Genomic evidence filtering

Read-level evidence is filtered using the following
thresholds:

| Feature | Minimum requirement |
|---|---:|
| Mapping quality | 20 |
| Alignment identity | 0.80 |
| Query coverage | 0.70 |
| Aligned query bases | 300 |
| Relative competing-species score margin | 0.05 |

A positive sample-level call requires at least three
qualified reads distributed across at least two distinct
10 kb genomic windows.

### M3: Contamination-aware detection

M3 combines the M2 genomic evidence requirements with a
Gamma-Poisson model of background contamination.

For each diagnostic target, the background intensity
$\theta$ follows a Gamma prior parameterised by shape
and rate:

$$
\theta \sim \operatorname{Gamma}(0.5,0.5)
$$

Given $B$ qualified reads in the extraction blank and
blank exposure $e_b$:

$$
\theta \mid B \sim
\operatorname{Gamma}(0.5+B,\;0.5+e_b)
$$

For patient exposure $e_s$, the posterior predictive
background read count follows a negative binomial
distribution:

$$
R_{\mathrm{bg}} \mid B \sim
\operatorname{NegBin}
\left(
0.5+B,\;
\frac{0.5+e_b}{0.5+e_b+e_s}
\right)
$$

A positive call requires the M2 criteria and a posterior
predictive upper-tail probability no greater than the
configured significance threshold.

The default threshold is $0.05/3$, applying a nominal
Bonferroni adjustment across the three diagnostic targets
within each patient sample.

Patient and blank exposure are assumed equal during
inference. The detector does not receive the simulated
sample-specific contamination exposure.

Detector parameters are defined in
[`conf/detector_parameters.json`](conf/detector_parameters.json).

## Evaluation

Predictions are evaluated against the presimulation
ground truth.

The extraction blank is assessed separately from the
patient samples.

Evaluation outputs include:

- True positives, true negatives, false positives and
  false negatives.
- Sensitivity, specificity, PPV and NPV.
- F1 score, accuracy and balanced accuracy.
- Matthews correlation coefficient.
- Exact Clopper-Pearson confidence intervals.
- Species-level performance and diagnostic errors.

Error analysis uses read provenance and matched sequencing
conditions to distinguish molecular recovery failures,
fragment-generation failures, contamination-associated
signals and sequencing-error effects.

## Independent validation

An independent simulated dataset is generated using
random seed 308860 while retaining the original sample
design and detector configuration.

The detector parameters remain unchanged between the
primary benchmark and independent validation.

Run the validation dataset using:

```bash
nextflow run main.nf \
    -profile docker \
    --simulation_config "$PWD/docs/validation/simulation_parameters.json" \
    --outdir "$PWD/results_nextflow/heldout_validation" \
    --verify false
```

Canonical checksum verification is disabled for this run
because the independent seed produces different sequencing
reads and scientific outputs.

The validation protocol and corresponding results are
available in:

- [Validation protocol](docs/VALIDATION_PROTOCOL.md)
- [Primary benchmark metrics](docs/benchmark/performance_metrics.tsv)
- [Independent validation metrics](docs/validation/performance_metrics.tsv)
- [Independent validation outputs](docs/validation/)

## Configuration

| Parameter | Default or purpose |
|---|---|
| `--outdir` | `results_nextflow` |
| `--container` | `kizitodevbio/plasmasentinel:1.0.1` |
| `--simulation_config` | `assets/simulation_parameters.json` |
| `--detector_config` | `conf/detector_parameters.json` |
| `--alignment_cpus` | 4 |
| `--alignment_forks` | 2 |
| `--verify` | `true` |
| `--expected_checksums` | `assets/validation/canonical_results.sha256` |

Workflow defaults and resource allocations are defined in
[`nextflow.config`](nextflow.config) and
[`conf/modules.config`](conf/modules.config).

## Output files

Paths are relative to the configured output directory.

| Output | Description |
|---|---|
| `references/acquisition/` | Reference acquisition metadata |
| `references/index/` | Minimap2 reference index |
| `ground_truth/assets/ground_truth.tsv` | Presimulation ground truth |
| `simulation/simulated/benchmark/` | ONT-like FASTQ files |
| `simulation/simulated/counterfactual/` | Matched error-free FASTQ files |
| `simulation/simulated/simulation_audit/` | Simulation summaries, provenance and checksums |
| `alignments/` | Compressed PAF alignments |
| `features/all_features.tsv` | Aggregated diagnostic features |
| `features/features/` | Per-sample features and read-level evidence |
| `detection/detection/diagnostic_calls.tsv` | Pathogen predictions |
| `detection/detection/detector_audit.json` | Detector execution metadata |
| `evaluation/performance_metrics.tsv` | Diagnostic performance |
| `evaluation/species_metrics.tsv` | Species-level performance |
| `evaluation/diagnostic_errors.tsv` | Incorrect diagnostic calls |
| `evaluation/blank_quality_control.tsv` | Extraction blank assessment |
| `error_analysis/infection_failure_analysis.tsv` | Infection failure attribution |
| `error_analysis/paired_transition_summary.tsv` | Paired read qualification |
| `error_analysis/evidence_origin_summary.tsv` | Source attribution of diagnostic evidence |
| `figures/` | Benchmark visualisation |
| `validation/reproducibility_verification.tsv` | Canonical checksum verification |
| `execution/` | Nextflow trace, report, timeline and DAG |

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
│   ├── VALIDATION_PROTOCOL.md
│   ├── RESEARCH_LOG.md
│   ├── benchmark/
│   └── validation/
├── tests/
│   └── test_detector.py
├── Dockerfile
├── environment.yml
├── main.nf
├── nextflow.config
└── README.md
```

The `bin/` directory contains reference acquisition,
simulation, feature extraction, detection, evaluation
and verification utilities.

The standalone batch scripts are retained for the original
benchmark design. Nextflow is the primary execution interface.

Generated sequencing data, reference databases, alignments
and temporary execution directories are excluded from
version control.

## Software environment

| Software | Tested version |
|---|---|
| Nextflow | 26.04.3 |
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

The container environment is defined in the
[`Dockerfile`](Dockerfile) and
[`environment.yml`](environment.yml).

To build the container locally:

```bash
docker build -t kizitodevbio/plasmasentinel:1.0.1 .
```

An explicit Conda package list is also retained in
[`assets/conda-linux-64.lock`](assets/conda-linux-64.lock).
Rebuilding directly from this package list has not been
independently tested.

## Testing and reproducibility

Run the detector unit tests:

```bash
docker run --rm \
    --user "$(id -u):$(id -g)" \
    -v "$PWD:/workspace" \
    -w /workspace \
    kizitodevbio/plasmasentinel:1.0.1 \
    python -m pytest tests/test_detector.py -v
```

The default workflow verifies selected scientific outputs
against canonical SHA-256 checksums.

Repeated simulations within the validated container
environment produced identical FASTQ and read provenance
checksum manifests.

Reproducibility evidence is available in:

- [Canonical scientific checksums](assets/validation/canonical_results.sha256)
- [Canonical simulation checksums](assets/validation/canonical_simulation_checksums.tsv)
- [Final regression verification](docs/validation/final_regression/reproducibility_verification.tsv)
- [Final execution trace](docs/validation/final_regression/trace.tsv)

Deterministic reproducibility is established within the
tested container environment. Identical outputs across
arbitrary software versions and platforms are not assumed.

## Limitations

- The benchmark contains a small number of simulated
  samples and a restricted diagnostic organism panel.
- Human chromosome 22 is used instead of the complete
  human genome.
- Fragment lengths follow the long-read benchmark design
  rather than typical native plasma cfDNA distributions.
- Molecular recovery and sequencing errors are represented
  using simplified statistical models.
- Each simulated dataset contains one reagent batch and
  one extraction blank.
- The contamination model assumes equal patient and blank
  exposure during inference.
- Pathogen species and concentration are confounded in the
  positive sample design.
- Detector thresholds are heuristic and are not clinically
  calibrated.
- Independent validation uses the same simulation model
  and reference panel with a different random seed.
- Confidence intervals are descriptive and do not account
  for within-sample or batch dependence.

PlasmaSentinel is intended for computational research and
methodological evaluation. It is not validated for clinical
diagnosis or patient management.

## Author

Kizito Ibeojo Sylvester-Ali
