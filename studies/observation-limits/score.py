"""Evaluate the weights in score.json with exact rational arithmetic."""

import json
from fractions import Fraction
from pathlib import Path

FORM_BITS = 360
WEIGHT_BITS = 208


def load_data():
    doc = json.loads(Path(__file__).with_name("score.json").read_text(encoding="ascii"))
    assert doc["form_bits"] == FORM_BITS and doc["weight_bits"] == WEIGHT_BITS
    return doc


def evaluate(probabilities):
    """Evaluate the published dyadic score on a mapping from site tuples to probabilities.

    Supply all nonempty tuples in score.json. Decimal strings and Fraction inputs
    avoid input conversion to binary floating point. The empty event has probability 1.
    """
    rows = load_data()["weights"]
    return sum(Fraction(n, 1 << WEIGHT_BITS) *
               (Fraction(probabilities[tuple(t)]) if t else 1) for t, n in rows)


def interval(value, error):
    """Enclose the exact score from the weighted sum and error per input.

    The endpoints include the coefficient error. Pass the exact result from
    evaluate(), without formatting or rounding it. A negative upper endpoint
    is inconsistent with the sampled assumptions and the stated error.
    """
    error = Fraction(error)
    if error < 0:
        raise ValueError("The per-input error must be nonnegative.")
    value = Fraction(value)
    radius = Fraction(1, 1 << 185) + (1 << 15)*error
    return value-radius, value+radius
