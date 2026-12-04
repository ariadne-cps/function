# Taylor model multiplication: design and optimization

This document records the numerical contract, implementation choices and
experimental evidence for native Taylor model multiplication in Function.
It is the successor to `taylor_multiplication_profile_design.md`.
The design is independent of Integration, of a particular vector field,
and of the symbolic remainder policy. Profiling is temporary research
instrumentation, not part of the production design.

## 1. Numerical contract and scope

The shared implementation is
`TaylorModelDetail::_ifma` in `include/function/taylor_model.tpl.hpp`,
which accumulates a product into an existing Taylor model. For scalar
validated models on the normalized domain, write

```text
r = p_r + delta_r,    |delta_r| <= e_r
x = p_x + delta_x,    |delta_x| <= e_x
y = p_y + delta_y,    |delta_y| <= e_y
```

The target is an enclosure of r + x*y. The polynomial contribution is
p_r + p_x*p_y. Besides the incoming accumulator error, the propagated
input-error contribution is bounded by

```text
e_x*e_y + ||p_x||_1*e_y + ||p_y||_1*e_x,
```

where the coefficient magnitude sum bounds the polynomial on the unit
box. The implementation also accounts for coefficient roundoff and
terms removed by the sweeper. For other coefficient types, use their
existing validated or approximate arithmetic semantics rather than
assuming the raw-float representation.

Aggregate the complete polynomial product, including all contributions
to a given multi-index, before one final sweep. This preserves
cancellation before truncation and separates coefficient roundoff,
discarded polynomial terms and propagated input errors. Do not silently
change the sweeping policy or the existing error contract for performance.

The first two optimizations deliberately retain the arithmetic operations
and accumulation order of the existing dense path. They do not establish
a new proof of its roundoff bound. In particular, a future revision of
that bound must address the actual staged multiply/add operations, not
assume a correctly rounded hardware fused multiply-add.

## 2. Baseline accumulation architecture

Reference implementation present at Function `bd58c32`, before
instrumentation and the current optimization campaign.

### Dense indexed workspace

Let d be the maximum of the seed polynomial degree and the sum of the
maximum operand degrees; set b = d + 1. For a multi-index a of dimension n,

```text
rank(a) = sum(a[j] * b^j, j = 0 .. n-1).
```

Within the supported degree range, the base makes the representation
collision-free and rank(a+c) = rank(a)+rank(c). Descending rank order
matches the expansion's reverse lexicographic order. The implementation
only selects this representation if b^n is at most 2^20 slots, checking
the limit before multiplication. This bounds the dense rank-map size,
not the number of coefficient pairs.

The thread-local workspace reuses a dense slot-to-touched map and compact
vectors of occupied slots and coefficients. Reset only used slots after
materialization; do not clear or initialize the entire map for every
product. Seed terms are accumulated first, including duplicate seed
indices. Process product pairs in operand expansion order. Sort occupied
ranks, decode them into multi-indices and materialize the resulting
expansion. Perform one sweep, then propagate the operand errors.

### Sparse fallback

When the rank space would be too large, append seed terms and individual
products, sort the expansion, aggregate equal indices and then sweep.
This avoids allocating an exponentially large rank map for models with
many variables or parameters. The sparse path uses its own existing
roundoff operations and aggregation order; it need not produce a
bit-identical enclosure to the dense path.

### Raw-float dense arithmetic

For larger dense products, the nearest pass builds centre coefficients.
An upward pass replays product pairs in the same order, using a collision
flag per pair and the saved pre-update accumulator coefficient for
collisions. This batches rounding-mode changes across the product.

Using N and U for nearest and upward rounded operations, respectively,
the existing operation sequences are:

| Operation | Centre | Upper expression u | Negated lower expression ml |
|---|---|---|---|
| New coefficient | N(x*y) | U(x*y) | U((-x)*y) |
| Collision with prior z | N(N(x*y)+z) | U(U(x*y)+z) | U(U(x*(-y))+(-z)) |

For each pair the existing code adds hlf(U(ml+u)) to the roundoff
accumulator with upward rounding. The notation describes the implemented
formula, not a new independent correctness proof. Do not replace staged
multiply/add by a fused operation or rearrange the bound without
revisiting its numerical justification. Seed aggregation and the final
error accounting are shared by the dense strategies.

For non-raw coefficients the combined dense loop uses the existing
`mul_err` and `fma_err` operations.

## 3. Optimization decisions

The interventions are intentionally isolated so that numerical and
performance effects can be attributed to each change.

### 3.1 Contiguous operand coefficient cache

Implemented in Function [0ca71c9](https://github.com/ariadne-cps/function/commit/0ca71c9e94084ff088627bba1ba346b874c676b5).

Read raw operand coefficients once into contiguous vectors, in expansion
order, together with their exact negations. Both passes access the
cached values directly. Continue to negate collision priors individually,
since these values depend on the pair history.

The extra storage is linear in the number of operand terms, in addition
to the existing ranks and collision history. Avoid repeated traversal
of expansion iterators and repeated operand negation inside the
quadratic pair loop. The pair order, centre operations, directed
roundoff formula, collision priors, sweep and remainder propagation
remain unchanged. The sparse and non-raw paths were unaffected by this
intervention.

Trade-off: four additional vectors and copies of MP coefficients may
increase fixed setup costs. The measured benefit is for the reported DP
workload, not a general MP or cross-platform speedup claim.

### 3.2 Direct accumulation for very small dense products

Implemented in Function [a6d321f](https://github.com/ariadne-cps/function/commit/a6d321f72249fea88754234edc645a39b9337115).

For at most four operand pairs, including empty products, use direct
accumulation within the same dense workspace. Compute the rank of the
outer term once and rank the inner terms as needed. Do not allocate
operand rank arrays, coefficient/negative caches, collision flags or
collision history. Determine collisions directly from occupied slots.
For raw floats, calculate nearest and upward operations per pair with
the same expressions as the two-pass implementation, using a rounding
session for that pair. For other coefficient types, reuse
`mul_err`/`fma_err`.

Keep the dense/sparse selection, seed accumulation, pair traversal,
materialization, sweep and propagated remainder shared. The threshold
counts the product of the operand term counts, not the number of
distinct output monomials or the degree. The test uses division to
avoid overflow and handles zero counts before division.

The threshold of four is an empirical initial choice, not a numerical
requirement. This path still performs the degree scan, dense workspace
setup and output materialization. Do not describe it as eliminating
all fixed costs. Evaluate the threshold and any further simplification
using representative small products and the end-to-end benchmark.
The cached two-pass strategy remains for larger raw dense products.

### 3.3 Mathematical revision of coefficient roundoff (optional)

Only consider this after measuring the second intervention separately.
A changed bound or arithmetic sequence requires a rigorous numerical
argument covering cancellation, staged rounding, directed rounding
semantics, subnormals, underflow, overflow and the supported DP/MP
implementations. In particular, equivalence with the existing bound
is not itself a proof of that bound. Assess both enclosure quality and
cost; retain the current formula if the alternative does not justify
its complexity. No revised formula is adopted here.

### 3.4 Early validated truncation (optional)

Evaluate separately whether avoiding products destined for the sweep
saves significant work. Bounding each omitted contribution before
aggregation can destroy cancellation between terms of the same
multi-index and increase the remainder. Any early-truncation strategy
must account for all omitted contributions rigorously, respect the
sweeper's semantics, and measure the resulting enclosure and integration
cost, not merely the number of avoided pairs. Full aggregation before
one final sweep remains the reference. No early truncation is adopted.

## 4. Experimental evidence

### Baseline and coefficient-cache experiment

Function `eafb2abb` / Integration `b20d695` (baseline), compared with
Function `0ca71c9` / Integration `3bc7125` (contiguous cache).
ROBE25 instance 3, DP, horizon 1/8, tolerance 1e-10, maximum step 1/32,
interval policy, history step strategy with growth interval 4,
graded-only residual degree 3, defect orders 5 and 14.
Three samples per order/profile combination for each revision.
Times are means in seconds.

| Defect order | Profile | Local: before -> after | Compose: before -> after | Total: before -> after |
|---|---|---|---|---|
| 5 | off | 3.543690126 -> 3.266904613 | 0.362379723 -> 0.372825657 | 3.906069849 -> 3.639730270 |
| 5 | on | 3.492871987 -> 3.187205390 | 0.404457166 -> 0.412278694 | 3.897329153 -> 3.599484084 |
| 14 | off | 4.761789179 -> 4.354144458 | 0.333981430 -> 0.344349082 | 5.095770608 -> 4.698493540 |
| 14 | on | 4.759022530 -> 4.475599455 | 0.377674018 -> 0.400910984 | 5.136696548 -> 4.876510439 |

| Local stage (profile on) | Order 5: before -> after | Order 14: before -> after |
|---|---|---|
| Dense product, inclusive | 2.248514988 -> 1.957439231 | 3.300802448 -> 2.975173461 |
| Nearest | 0.520970901 -> 0.410192669 | 0.783969773 -> 0.642271180 |
| Roundoff | 1.490646785 -> 1.300540502 | 2.246521187 -> 2.033305358 |

Local inclusive dense product fell 12.95%/9.87%, nearest 21.26%/18.07%,
roundoff 12.75%/9.49%. Total time with profiling off fell 6.82%/7.80%;
compose time with profiling off grew 2.88%/3.10%. New local setup took
0.033508488/0.047371616 s, and compose setup took
0.035290533/0.034116106 s. Composition had only 1.196/1.198 pairs per
dense call, motivating the direct small-product path. The local and
composition workloads have different cost regimes.

| Numerical outcome | Order 5 | Order 14 |
|---|---:|---:|
| Accepted steps | 175 | 139 |
| Patches | 285 | 270 |
| Maximum width | 4.1631520592e-9 | 8.0653764362e-9 |
| Mass width | 6.2414898805e-9 | 1.2125086157e-8 |
| Local dense pairs | 85528084 | 129542430 |
| Compose dense pairs | 322674 | 303108 |

All runs reached the horizon and met the mass-width criterion.
The printed enclosure measures and work counts were unchanged;
this does not establish bitwise equality of every internal state.
No sparse fallback occurred in these profiles. Keep the cache for
larger products based on the observed net benefit. The second
intervention requires its own measurements before drawing performance
conclusions. Repeat the same four groups of three samples, comparing
inclusive product cost, setup, composition and total time as well
as numerical outcomes.

## 5. Validation and maintenance

The regression in `tests/test_taylor_model.cpp` uses a direct uncached
one-variable convolution as a reference for the raw dense algorithm.
It compares the full model and raw error for DP and MP128, including
seeded collisions, mixed signs, empty products, input errors, exact
cancellation, and subnormal/large finite DP values. The direct path is
exercised on both sides of the four-pair threshold, with both operand
orders and a bounds-coefficient model. Keep these semantic tests
independently of profiling. Boundary equivalence tests are not a
substitute for a proof of a new rounding algorithm.

For subsequent changes, extend tests to relevant multivariate,
transcendental-field, sparse and precision regimes as needed. Do not
change tolerances or expected outcomes merely to mask regressions.
Measure whole-product and end-to-end costs, preserve validated
enclosures, and isolate each intervention in comparisons. A performance
result for one problem or platform does not establish general speedup.

## 6. Temporary profiling and its removal

Instrumentation introduced at Function `eafb2abb` uses caller-owned,
opt-in thread-local collections. It records integral clock durations
and pair counts for dense and sparse products; floating-point conversion
of durations occurs outside rounding sessions. A null scope disables
timing. Inclusive totals must not be added to nested stages. Cache
construction belongs to DenseSetup; direct small products belong to
DenseCombined rather than DenseNearest/DenseRoundoff. When comparing
versions, those latter stages may no longer cover the same population
of calls. Profile-on/off groups run sequentially and do not alone isolate
instrumentation overhead.

Remove the Function profiling infrastructure entirely at the end of
the optimization campaign, including timers, counters, scopes, public
instrumentation headers and tests that only check instrumentation.
Keep numerical algorithms, semantic tests, native benchmarks and
historical experimental results. Coordinate removal of Integration's
references to Function profiling with its dependency update, and
remove Integration's own instrumentation when no longer needed.
Do not replace it with a permanent build option or a new profiling
abstraction. Simplicity is a production design priority; repeat
benchmarks without instrumentation to assess the final code.

Update this document for every substantive multiplication optimization,
design decision and experimental result. Keep transient CI outcomes
out of the design record. Formatting is deferred until the end of
the campaign.
