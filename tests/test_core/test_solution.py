"""Test functions of solution.py ."""

from math import isnan
from typing import TYPE_CHECKING, Tuple

from cobra.core import Solution


if TYPE_CHECKING:
    from cobra import Model


def test_solution_contains_only_reaction_specific_values(
    solved_model: Tuple[Solution, "Model"],
) -> None:
    """Test solution contains specific reaction values."""
    solution, model = solved_model
    reaction_ids = set([reaction.id for reaction in model.reactions])
    assert set(solution.fluxes.index) == reaction_ids
    # assert set(solution.reduced_costs.index) == reaction_ids


def test_infeasible_solution_has_no_objective_value(model: "Model") -> None:
    """Test an infeasible solve does not report the previous objective value."""
    assert model.optimize().objective_value > 0.8
    model.reactions.Biomass_Ecoli_core.lower_bound = 10
    solution = model.optimize()
    assert solution.status == "infeasible"
    assert isnan(solution.objective_value)
