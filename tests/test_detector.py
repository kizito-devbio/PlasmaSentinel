import sys
from pathlib import Path

import pytest
from scipy.stats import nbinom

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[1] / "bin")
)

from call_pathogens import predictive_probability


def calculate(observed, blank=0):
    return predictive_probability(
        observed,
        blank,
        0.5,
        0.5,
        1.0,
        1.0,
    )


def test_zero_observed_reads():
    tail, log_tail, background = calculate(0)

    assert tail == pytest.approx(1.0)
    assert log_tail == pytest.approx(0.0)
    assert background == pytest.approx(1 / 3)


def test_zero_blank_nonzero_background():
    tail, _, background = calculate(1)

    assert 0 < tail < 1
    assert background > 0


def test_increasing_evidence_reduces_tail():
    assert calculate(10)[0] < calculate(3)[0]
    assert calculate(3)[0] < calculate(1)[0]


def test_blank_contamination_increases_tail():
    assert calculate(5, 10)[0] > calculate(5, 0)[0]


def test_posterior_background_mean():
    _, _, background = calculate(5, 10)

    assert background == pytest.approx(7.0)


def test_negative_binomial_parameterisation():
    tail, _, _ = calculate(5, 2)

    expected = nbinom.sf(4, 2.5, 0.6)

    assert tail == pytest.approx(expected)


def test_high_count_is_significant():
    tail, _, _ = calculate(74)

    assert tail < 0.05 / 3


def test_single_read_is_not_significant():
    tail, _, _ = calculate(1)

    assert tail > 0.05 / 3

