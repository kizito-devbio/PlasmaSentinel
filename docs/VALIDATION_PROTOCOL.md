# Independent simulated validation protocol

## Objective

Assess the performance of the frozen PlasmaSentinel detector
on an independently generated simulated dataset without
modifying diagnostic thresholds.

## Experimental design

The original seven-sample benchmark remains unchanged.

A separate seven-sample validation dataset will be generated
using random seed 308860, the consecutive integer following
the original seed 308859.

The validation seed is selected before inspecting any
validation reads, alignments, predictions or results.

The original benchmark design, reference genomes and
simulation parameters are retained, except for the random seed.

Molecular recovery, fragment sampling, reagent contamination
and sequencing errors are independently realised.

## Detector freezing

The existing M1, M2 and M3 implementations and detector
configuration will be reused without modification.

No threshold optimisation, seed selection or classifier
adjustment will be performed using validation results.

Ground truth will be used exclusively for evaluation,
not diagnostic inference.

## Evaluation

The primary evaluation will use the ONT-like sequencing
condition across 18 patient-pathogen pairs.

The extraction blank will be assessed separately.

Matched error-free reads will support mechanistic
investigation of sequencing-error effects.

Sensitivity, specificity, PPV, NPV, F1, balanced accuracy
and Matthews correlation coefficient will be reported.

All validation results will be retained, including
unfavourable outcomes.

Original and validation performance will be reported
separately.

## Scope and limitations

This experiment evaluates generalisation to an independent
stochastic realisation of the same simulation framework.

It does not establish generalisation to clinical samples,
unseen pathogen species or alternative simulation models.

The original benchmark remains the primary seven-sample
recruitment assessment dataset.
