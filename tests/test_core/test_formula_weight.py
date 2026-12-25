"""Regression tests for formula weight calculation."""

import warnings

from cobra.core import Metabolite


def test_invalid_formula_weight() -> None:
    """An invalid formula should preserve the parser warning."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        assert Metabolite("a", formula="Fe(OH)3").formula_weight is None
    assert any("invalid formula" in str(item.message) for item in caught)
    assert Metabolite("b").formula_weight == 0
    assert Metabolite("water", formula="H2O").formula_weight == 18.01528
