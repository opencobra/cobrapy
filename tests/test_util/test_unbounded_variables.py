"""Regression tests for missing solver variable bounds."""

from types import SimpleNamespace

import numpy as np

from cobra.util.array import constraint_matrices


def test_unbounded_solver_variables() -> None:
    """Represent absent bounds as infinities and retain fixed variables."""
    variables = [
        SimpleNamespace(lb=lb, ub=ub)
        for lb, ub in [(None, 2), (0, None), (None, None), (3, 3)]
    ]
    matrices = constraint_matrices(SimpleNamespace(variables=variables, constraints=[]))
    np.testing.assert_array_equal(
        matrices.variable_bounds, [[-np.inf, 2], [0, np.inf], [-np.inf, np.inf], [3, 3]]
    )
    np.testing.assert_array_equal(matrices.variable_fixed, [False, False, False, True])
