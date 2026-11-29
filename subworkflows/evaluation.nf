include { EVALUATE_DETECTOR } from '../modules/evaluate_detector'
include { ANALYSE_ERRORS } from '../modules/analyse_errors'
include { GENERATE_FIGURE } from '../modules/generate_figure'

workflow EVALUATION {

    take:
    ground_truth
    predictions
    simulation_audit
    simulation_config
    features
    evidence
    detector_config
    scripts

    main:

    EVALUATE_DETECTOR(
        ground_truth,
        predictions,
        scripts.evaluate_detector
    )

    ANALYSE_ERRORS(
        simulation_audit,
        simulation_config,
        features,
        evidence,
        detector_config,
        EVALUATE_DETECTOR.out.metrics,
        scripts.analyse_errors
    )

    GENERATE_FIGURE(
        EVALUATE_DETECTOR.out.metrics,
        ANALYSE_ERRORS.out.results,
        scripts.generate_figure
    )

    emit:
    results = EVALUATE_DETECTOR.out.results
    metrics = EVALUATE_DETECTOR.out.metrics
    errors = ANALYSE_ERRORS.out.results
    figures = GENERATE_FIGURE.out.figures
}
