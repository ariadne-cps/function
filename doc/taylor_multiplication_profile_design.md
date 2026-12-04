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

## 2026-12-04 — Measured cache benefit and direct small products (optimization 2)

Integration 3bc7125, Function 0ca71c9: ROBE25-3, T=1/8, interval,
graded-only degree 3, history growth 4, cap=1/32, defect orders 5/14.
Three independent samples per order/profile combination, same settings
as b20d695. Mean seconds (old -> new):

| Defect order | Profile | Local | Compose | Combined |
|---|---|---|---|---|
| 5 | off | 3.543690126 -> 3.266904613 | 0.362379723 -> 0.372825657 | 3.906069849 -> 3.639730270 |
| 5 | on | 3.492871987 -> 3.187205390 | 0.404457166 -> 0.412278694 | 3.897329153 -> 3.599484084 |
| 14 | off | 4.761789179 -> 4.354144458 | 0.333981430 -> 0.344349082 | 5.095770608 -> 4.698493540 |
| 14 | on | 4.759022530 -> 4.475599455 | 0.377674018 -> 0.400910984 | 5.136696548 -> 4.876510439 |

Local inclusive dense product fell 12.95%/9.87%, nearest 21.26%/18.07%,
roundoff 12.75%/9.49%. Total off fell 6.82%/7.80%; compose off grew
2.88%/3.10%. New local setup 0.033508488/0.047371616 s; compose setup
0.035290533/0.034116106 s. All runs reached T and satisfied the mass
width criterion. Steps, patches and printed widths unchanged:
175/285, 4.1631520592e-9/6.2414898805e-9 (order 5);
139/270, 8.0653764362e-9/1.2125086157e-8 (order 14).
Composition has 1.196/1.198 pairs per dense call. Keep the coefficient
cache for larger products.

For dense products with at most four operand pairs, including empty
products, avoid ranked operand arrays, coefficient/negative caches,
collision flags and collision priors. Keep the existing dense workspace,
seed accumulation, pair ordering, and shared materialization, sweep
and remainder propagation. For raw floats, calculate nearest and upward
operations per pair with the identical mul/add/hlf formula and prior.
For other coefficient types use the existing mul_err/fma_err functions.
The dense/sparse selection and sparse fallback are unchanged. The
threshold of four is an initial empirical choice, not a numerical
requirement. Direct products are timed as DenseCombined, so compare
inclusive DenseProduct across versions, not just DenseNearest/Roundoff.
Regression exercises DP/MP128, 4 versus 5 pairs, both operand orders,
seed collisions, and a non-raw bounds model, with the original uncached
reference retained. Repeat the same twelve runs after updating
Integration. Mathematical error-bound changes and early truncation
remain separate. Remove profiling completely when the campaign is
finished; retain semantic tests and the numerical optimizations.
