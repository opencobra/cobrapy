# Release notes for cobrapy 0.33.0

## New features

- `spectra_cc` implements the SPECTRA consistency check, a sibling of `fastcc` for removing the blocked reactions of a model. It alternates a forward and a reverse LP, each driving as many of the still-unexplained reactions as possible towards a flux threshold at once, until that set stops shrinking. Unlike FASTCC it needs no reaction flipping: the forward LP's auxiliary variables are unbounded from below, so reactions that can only carry negative flux are simply picked up by the reverse LP instead. The two agree on the models in the test suite; on Recon3D and random sub-models of it they differ on a small number of reactions, and FVA confirms `spectra_cc`'s answer in every case. `spectra_cc` is also faster, by roughly 4-60x on the models measured, with the spread tracking how often `fastcc` falls back to its per-reaction search rather than tracking model size.
- `pfba` and `geometric_fba` gained a `raise_error` argument that is forwarded to the underlying solver-status check, so all FBA flavours can be invoked like `Model.optimize(raise_error=...)`. As with `Model.optimize`, a non-optimal status now emits a warning by default and only raises when `raise_error=True` (previously `pfba` always raised).
- `flux_variability_analysis` gained an `all_fluxes` argument. FVA solves one optimization per reaction per direction and keeps only the objective value; setting this to `True` also returns the flux distribution found at each optimum, as a dict mapping `"minimum"`/`"maximum"` to data frames indexed by the optimized reaction. This avoids re-running an FVA-sized batch of solves when the distributions themselves are wanted, for example as a starting pool for sampling. With `loopless="fastSNP"` the loop constraints are applied to the whole model when this is set, so every returned distribution is loopless. The default return value is unchanged.
- `Dictlists` (`model.reactions`, `model.genes`, `model.metabolites`) are now generic containers and the types of their contents are now inferable by python type checkers.

## Fixes

- `add_loopless` now handles models and reaction selections without internal cycles, and `find_cyclic_reactions` returns empty results when there are no internal reactions.
- FASTCC now uses the feasible direction of negative-only irreversible reactions when constructing its consistency LP, preserving consistency under supported reaction reversal.
- type-annotations on resetable properties fixed.
- fixed the URL for the BIGG repository
- fixed the URL for the BioModels repository
- `write_sbml_model` no longer fails with a libSBML `TypeError` when reaction bounds or stoichiometries are numpy scalars.
- gene ids containing characters such as `@`, `+`, `*` or `#` are now parsed correctly in GPRs, so reactions using them can be copied (#1448)
- adding a reaction that already belongs to another model copies it, so changing the new reaction no longer changes the source model (#1456)

## Other

- Downloads from BioModels and BIGG now get xfail markers as they are often blocked

## Deprecated features

- Adding or subtracting reactions with `+`, `+=`, `-` and `-=` now emits a `DeprecationWarning`, because these operators ignore the direction of the reactions (#1433). Use `Reaction.add_metabolites` or `Reaction.subtract_metabolites` instead.

## Backwards incompatible changes
