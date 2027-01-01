# Release notes for cobrapy x.y.z

## New features

## Fixes

* Repeated calls to `OptGPSampler.sample` and the batches from `OptGPSampler.batch` no
  longer reuse the same random numbers, which made the batches strongly correlated.
  The first call still returns the same samples for a given seed.

## Other

## Deprecated features

## Backwards incompatible changes
