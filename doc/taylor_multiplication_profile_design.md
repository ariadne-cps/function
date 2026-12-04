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

## 2026-12-04 — Contiguous raw coefficient cache (optimization 1)

Function parent eafb2abb and Integration b20d695 both passed all 18
functional CI jobs before this change. Function formatting is non-blocking.
The repeated ROBE25-3 baseline (three samples per group on b20d695)
measured total profiling-off means 3.906069849 s (degree 5) and
5.095770608 s (degree 14), and local dense roundoff means with profiling
on of 1.490646785 s and 2.246521187 s, respectively.

Store each raw operand's coefficients and exact negatives in contiguous
vectors, in expansion order. Both nearest and upward passes use the
same cached coefficients; upward multiplication uses cached negatives.
Keep collision flags, collision priors, pair traversal order, directed
mul/add/hlf operations, rounding sessions, error accumulation, remainder
propagation and final sweep unchanged. The negation of the collision
prior remains per collision. Cache construction is accounted for in
DenseSetup; no changes to the sparse or non-raw paths.
The extra per-call storage is linear in operand term counts. Copying
MP coefficients and allocation overhead for tiny products may offset
the benefit, so measure total product cost rather than roundoff alone.

Regression: DP and MP128 compare the full model and raw error with a
direct uncached one-variable convolution using the original arithmetic
and order, including seeded collisions, signs, empty operands, errors,
exact cancellation, and DP subnormal/large finite values. Boundary
equivalence does not establish a new proof of overflow/underflow
handling. No local build, apply-format or performance measurement
performed. CI must pass before updating Integration's Function gitlink.
Then repeat the same three-sample on/off ROBE25 configurations, compare
setup, nearest, roundoff, total product and overall time, and verify
enclosure and accepted-step consistency. Next: general small-product
optimization; mathematical roundoff and early validated truncation
remain separate research tasks.
