"""Test functionalities of Geometric FBA."""

from typing import Callable, List

import numpy as np
import pandas as pd
import pytest

from cobra.core import Metabolite, Model, Reaction
from cobra.flux_analysis import geometric_fba


@pytest.fixture(scope="module")
def geometric_fba_model() -> Model:
    """Generate geometric FBA model as described in [1]_ .

    References
    ----------
    .. [1] Smallbone, Kieran & Simeonidis, Vangelis. (2009).
           Flux balance analysis: A geometric perspective.
           Journal of theoretical biology.258. 311-5.
           10.1016/j.jtbi.2009.01.027.

    """
    test_model = Model("geometric_fba_paper_model")

    test_model.add_metabolites(Metabolite("A"))
    test_model.add_metabolites(Metabolite("B"))

    v_1 = Reaction("v1", upper_bound=1.0)
    v_1.add_metabolites({test_model.metabolites.A: 1.0})

    v_2 = Reaction("v2", lower_bound=-1000.0)
    v_2.add_metabolites({test_model.metabolites.A: -1.0, test_model.metabolites.B: 1.0})

    v_3 = Reaction("v3", lower_bound=-1000.0)
    v_3.add_metabolites({test_model.metabolites.A: -1.0, test_model.metabolites.B: 1.0})

    v_4 = Reaction("v4", lower_bound=-1000.0)
    v_4.add_metabolites({test_model.metabolites.A: -1.0, test_model.metabolites.B: 1.0})

    v_5 = Reaction("v5")
    v_5.add_metabolites({test_model.metabolites.A: 0.0, test_model.metabolites.B: -1.0})

    test_model.add_reactions([v_1, v_2, v_3, v_4, v_5])

    test_model.objective = "v5"

    return test_model


def test_geometric_fba_benchmark(
    model: Model, benchmark: Callable, all_solvers: List[str]
) -> None:
    """Benchmark geometric_fba."""
    model.solver = all_solvers
    benchmark(geometric_fba, model, processes=1)


def test_geometric_fba(geometric_fba_model: Model, all_solvers: List[str]) -> None:
    """Test geometric_fba."""
    geometric_fba_model.solver = all_solvers
    geometric_fba_sol = geometric_fba(geometric_fba_model, processes=1)
    expected = pd.Series(
        {"v1": 1.0, "v2": 0.33, "v3": 0.33, "v4": 0.33, "v5": 1.0},
        index=["v1", "v2", "v3", "v4", "v5"],
    )
    assert np.allclose(geometric_fba_sol.fluxes, expected, atol=1e-02)


@pytest.mark.parametrize("raise_error", [True, False])
def test_geometric_fba_forwards_raise_error(
    geometric_fba_model: Model, mocker, raise_error: bool
) -> None:
    """Test that `raise_error` is forwarded to every `optimize` call."""
    optimize = mocker.spy(geometric_fba_model, "optimize")
    solution = geometric_fba(geometric_fba_model, processes=1, raise_error=raise_error)
    assert solution.status == "optimal"
    assert optimize.call_count > 0
    assert all(
        call.kwargs["raise_error"] is raise_error for call in optimize.call_args_list
    )


def test_geometric_fba_negative_fluxes(all_solvers: List[str]) -> None:
    """Test geometric_fba on the paper model with reversed negative-flux pathways."""
    test_model = Model("geometric_fba_reversed")
    met_a = Metabolite("A")
    met_b = Metabolite("B")
    test_model.add_metabolites([met_a, met_b])

    v1 = Reaction("v1", upper_bound=1.0)
    v1.add_metabolites({met_a: 1.0})
    v2 = Reaction("v2", lower_bound=-1000.0)
    v2.add_metabolites({met_a: 1.0, met_b: -1.0})
    v3 = Reaction("v3", lower_bound=-1000.0)
    v3.add_metabolites({met_a: 1.0, met_b: -1.0})
    v4 = Reaction("v4", lower_bound=-1000.0)
    v4.add_metabolites({met_a: 1.0, met_b: -1.0})
    v5 = Reaction("v5")
    v5.add_metabolites({met_b: -1.0})

    test_model.add_reactions([v1, v2, v3, v4, v5])
    test_model.objective = "v5"
    test_model.solver = all_solvers

    sol = geometric_fba(test_model, processes=1, raise_error=True)
    expected = pd.Series(
        {"v1": 1.0, "v2": -1.0 / 3, "v3": -1.0 / 3, "v4": -1.0 / 3, "v5": 1.0},
        index=["v1", "v2", "v3", "v4", "v5"],
    )
    assert np.allclose(sol.fluxes, expected, atol=1e-05)


def test_geometric_fba_mixed_sign_parallel_fluxes(all_solvers: List[str]) -> None:
    """Test geometric_fba centers oppositely oriented parallel reactions."""
    test_model = Model("geometric_fba_mixed_sign")
    met_a = Metabolite("A")
    met_b = Metabolite("B")
    test_model.add_metabolites([met_a, met_b])

    r1 = Reaction("r1", upper_bound=1.0)
    r1.add_metabolites({met_a: 1.0})
    r2 = Reaction("r2", lower_bound=-10.0, upper_bound=10.0)
    r2.add_metabolites({met_a: -1.0, met_b: 1.0})
    r3 = Reaction("r3", lower_bound=-10.0, upper_bound=10.0)
    r3.add_metabolites({met_a: 1.0, met_b: -1.0})
    r4 = Reaction("r4")
    r4.add_metabolites({met_b: -1.0})

    test_model.add_reactions([r1, r2, r3, r4])
    test_model.objective = "r4"
    test_model.solver = all_solvers

    sol = geometric_fba(test_model, processes=1, raise_error=True)
    expected = pd.Series(
        {"r1": 1.0, "r2": 0.5, "r3": -0.5, "r4": 1.0},
        index=["r1", "r2", "r3", "r4"],
    )
    assert np.allclose(sol.fluxes, expected, atol=1e-05)


def test_geometric_fba_four_parallel_reversible(all_solvers: List[str]) -> None:
    """Test geometric_fba converges on four parallel reversible pathways."""
    test_model = Model("geometric_fba_four_parallel")
    met_a = Metabolite("A")
    met_b = Metabolite("B")
    test_model.add_metabolites([met_a, met_b])

    v1 = Reaction("v1", upper_bound=1.0)
    v1.add_metabolites({met_a: 1.0})
    parallel = []
    for idx in range(2, 6):
        rxn = Reaction(f"v{idx}", lower_bound=-1000.0, upper_bound=1000.0)
        rxn.add_metabolites({met_a: -1.0, met_b: 1.0})
        parallel.append(rxn)
    v6 = Reaction("v6")
    v6.add_metabolites({met_b: -1.0})

    test_model.add_reactions([v1, *parallel, v6])
    test_model.objective = "v6"
    test_model.solver = all_solvers

    sol = geometric_fba(test_model, processes=1, raise_error=True)
    expected = pd.Series(
        {"v1": 1.0, "v2": 0.25, "v3": 0.25, "v4": 0.25, "v5": 0.25, "v6": 1.0},
        index=["v1", "v2", "v3", "v4", "v5", "v6"],
    )
    assert np.allclose(sol.fluxes, expected, atol=1e-05)
