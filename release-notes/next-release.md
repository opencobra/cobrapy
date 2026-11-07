# Release notes for cobrapy x.y.z

## New features

## Fixes

- `Reaction.add_metabolites(..., combine=False)` inside a model context no longer raises a `KeyError` when it adds a metabolite that was not yet in the reaction, so co-factor pairs can be swapped reversibly (#849)

## Other

## Deprecated features

## Backwards incompatible changes
