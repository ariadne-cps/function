# Taylor model multiplication profiling

## 2026-12-04 — Observational instrumentation

Parent bd58c32 passed all 18 functional CI jobs and formatting.
Add caller-owned, opt-in thread-local profiling of TaylorModelDetail::_ifma.
Separate degree scan, dense setup/ranking, nearest accumulation,
roundoff pass, non-raw combined accumulation, dense materialization,
sparse generation/aggregation, sweep, propagated remainder. Dense and
sparse totals are inclusive; do not sum them with nested stages.
Count operand term pairs separately for the dense and sparse paths.
Integral clock durations are collected without floating-point timing
arithmetic inside directed rounding sessions. Null scope disables timing.
Regression compares identical numerical products with profiling on/off
and checks both dense and sparse counters. No arithmetic changes.
Integration currently pins bd58c32. Update its dependency only after
functional CI passes here; then expose the collection in ROBE25, compare
orders 5 and 14, and inspect measured costs before optimizing.
No local build or apply-format performed.
