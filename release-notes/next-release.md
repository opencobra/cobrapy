# Release notes for cobrapy x.y.z

## New features

## Fixes

## Other

## Deprecated features

- Adding or subtracting reactions with `+`, `+=`, `-` and `-=` now emits a `DeprecationWarning`, because these operators ignore the direction of the reactions (#1433). Use `Reaction.add_metabolites` or `Reaction.subtract_metabolites` instead.

## Backwards incompatible changes
