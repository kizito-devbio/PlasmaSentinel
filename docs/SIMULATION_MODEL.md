
# PlasmaSentinel simulation model

## Purpose

Generate a reproducible seven-sample long-read metagenomic
benchmark for low-biomass pathogen detection.

## Molecular recovery

For infection concentration C, plasma volume V and effective
recovery efficiency eta:

M ~ Poisson(C * V * eta)

R | M ~ Poisson(M * f)

M represents recovered genome equivalents and R represents
the number of infection-derived sequenced fragments.

The parameters eta and f are modelling assumptions rather
than clinically calibrated measurements.

## Host and background DNA

Host and background organism read counts follow Poisson
distributions with sample-specific prespecified means.

Human chromosome 22 is used as a computationally manageable
host reference rather than a complete human genome.

## Reagent contamination

A shared contamination intensity is sampled for each
reagent-associated organism using a Gamma distribution.

Conditional on the batch intensity, each sample receives
a Poisson-distributed number of contaminant reads.

N03 has threefold expected reagent exposure.

This exposure is simulation provenance and must not be
provided to the diagnostic detector.

## Fragment sampling

Fragment lengths follow a truncated log-normal distribution.

The underlying median is 1900 bp, log-scale sigma is 0.7,
and accepted fragment lengths range from 500 to 10000 bp.

Fragments are sampled from contiguous canonical ACGT
regions of public RefSeq sequences.

Sampling is weighted by the number of valid start positions.

Both forward and reverse-complement orientations are used.

## Sequencing errors

Read-specific nominal error probabilities follow a Beta
distribution with mean 0.08 and concentration 80.

The number of error events is sampled from a Binomial
distribution conditional on fragment length and error rate.

Error types follow multinomial probabilities:

- Substitutions: 0.35
- Insertions: 0.25
- Deletions: 0.40

Indel positions are sampled without replacement.

Positions within homopolymer runs of at least four bases
receive twofold sampling weight.

Substitutions always replace the original nucleotide
with a different nucleotide.

Insertions and deletions are single-base events.

The error model is ONT-like but does not reproduce raw
electrical signals, multi-base indel distributions,
basecaller-specific errors or empirical quality calibration.

Observed noisy read lengths may extend slightly beyond
the underlying fragment length limits due to indels.

## FASTQ quality

Noisy reads receive synthetic read-level Phred quality
scores derived from their nominal error probabilities.

Clean counterfactual reads receive synthetic Q40 scores.

These qualities are not empirically calibrated.

## Counterfactual design

Every noisy read has an error-free counterpart derived
from the identical underlying fragment.

Both datasets share molecular recovery, contamination,
fragment coordinates, orientation and read identifiers.

This supports paired analysis of sequencing-error effects.

## Reproducibility

The primary seed is 308859.

Separate random-number streams control molecule counts,
fragment sampling, sequencing errors and read ordering.

Gzip output uses a fixed timestamp and empty embedded
filename to support deterministic compressed output.

Exact regeneration is evaluated within a fixed software
environment.

## Data leakage prevention

Read identifiers do not contain organism or origin labels.

Read-level provenance and realised composition are
evaluation-only artifacts.

Ground truth is generated before read simulation and
must not be used to train or tune the primary detector.

## Limitations

Native plasma cfDNA is typically shorter than the
assignment's requested long-read fragment range.

The benchmark follows the assignment's specified range
rather than claiming to reproduce native cfDNA biology.

The simulator does not model PCR duplication, extraction
bias by species, chimeric reads or all possible sequencing
artifacts.

The seven-sample experiment is a controlled computational
benchmark, not clinical diagnostic validation.

