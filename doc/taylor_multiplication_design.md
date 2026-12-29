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

### 3.3 Mathematical revision of coefficient roundoff (correctness required)

The second intervention has now been measured. The exact counterexample
in Section 7 makes correction of the staged collision bound a
correctness requirement, not merely an optional performance optimization.
A changed bound or arithmetic sequence requires a rigorous numerical
argument covering cancellation, staged rounding, directed rounding
semantics, subnormals, underflow, overflow and the supported DP/MP
implementations. In particular, equivalence with the existing bound
is not itself a proof of that bound. Assess both enclosure quality and
cost; retain the current formula if the alternative does not justify
its complexity. The corrected implementation is described in Section 8.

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

## 7. Direct-product experiment and roundoff audit (2026-12-04)

### Small-product results

Function 6c961f5 (implementation a6d321f), Integration 31a658d.
Same ROBE25-3 settings as Section 4, three samples in each of four
groups. Times in seconds, means with min/max and median absolute
deviation (MAD) for total time.

| Defect order | Profile | Local mean | Compose mean | Total mean | Total min | Total max | Total MAD |
|---|---|---:|---:|---:|---:|---:|---:|
| 5 | off | 3.232911988 | 0.330892788 | 3.563804776 | 3.529245739 | 3.587527503 | 0.012886417 |
| 5 | on | 3.172188747 | 0.366009586 | 3.538198332 | 3.532138666 | 3.543474129 | 0.004491927 |
| 14 | off | 4.340543671 | 0.306391945 | 4.646935616 | 4.627271040 | 4.664680136 | 0.015824464 |
| 14 | on | 4.387196366 | 0.347407988 | 4.734604353 | 4.680304467 | 4.767867291 | 0.012225989 |

| Profile-on stage | Local 5 | Local 14 | Compose 5 | Compose 14 |
|---|---:|---:|---:|---:|
| Dense product, inclusive | 1.954805286 | 2.936755785 | 0.185093596 | 0.175819012 |
| Degree scan | 0.007773444 | 0.011119558 | 0.005546426 | 0.005296247 |
| Dense setup | 0.032359644 | 0.045452657 | 0.006075723 | 0.005767268 |
| Nearest | 0.422626180 | 0.653433551 | 0.000526725 | 0.000506702 |
| Roundoff | 1.290318265 | 1.998311306 | 0.001040648 | 0.001001088 |
| Combined | 0.000062126 | 0.000063358 | 0.029597333 | 0.028029200 |
| Materialize | 0.084779038 | 0.098424645 | 0.027352211 | 0.026048666 |
| Sweep | 0.054683737 | 0.046481508 | 0.023819150 | 0.022590603 |
| Remainder | 0.054453979 | 0.075169017 | 0.052257957 | 0.049612818 |

| Calls per sample | Local 5 | Local 14 | Compose 5 | Compose 14 |
|---|---:|---:|---:|---:|
| Dense total | 19768 | 19880 | 269880 | 253104 |
| Direct combined | 3883 | 3905 | 264754 | 248248 |
| Two-pass nearest/roundoff | 15885 | 15975 | 5126 | 4856 |
| Operand pairs | 85528084 | 129542430 | 322674 | 303108 |

Relative to Integration 3bc7125, profiling-off compose time decreased
11.25%/11.02%, and total time decreased 2.09%/1.10%. Relative to
the original b20d695 baseline, total time decreased 8.76%/8.81%.
Compose setup decreased 82.78%/83.10%. The direct path captures
98.10%/98.08% of compose calls. Local inclusive dense time decreased
0.13%/1.29%; the isolated timing stages cover different call
populations after this change. Retain the four-pair threshold for
now; no benefit from further threshold tuning has been established.
No sparse fallback was reported. Every run reached T, with identical
printed widths and step/patch counts (175/285 and 139/270), zero extra
retries, and the benchmark's Verified flag set. This is observational
agreement, not a proof of rigorous enclosure, particularly in view of
the following pre-existing arithmetic defect.

### Exact counterexample to the staged collision bound

Let eps = 2^-52 in binary64, x = 1+eps, y = 1+4*eps, z = 1.
All three inputs are exactly representable. The exact result is
2+5*eps+4*eps^2. The nearest rounded product is 1+5*eps; adding z
gives a midpoint that rounds to the even lower neighbour 2+4*eps.
The directed staged endpoints are L = 2+4*eps and U = 2+6*eps.
Their half-width is eps, but the error of the computed centre is
eps+4*eps^2, strictly larger. This follows using exact dyadic
arithmetic and does not rely on extreme exponents or subnormals.
The two performance interventions preserved the pre-existing formula;
they did not introduce this defect.

A centre lying in a directed interval is not necessarily its midpoint.
For a staged expression, the general safe radius is an upward-rounded
max(U-c, c-L) for the actual finite centre c, or the full interval
width as a conservative fallback. The latter can be unnecessarily
large and cannot by itself repair nonfinite centres. For a single
correctly rounded nearest operation with finite adjacent directed
endpoints, the half-width rounded upward is sufficient; subnormal
halving and nonfinite endpoints/centres must be handled explicitly.

### Candidate for the next implementation

Prefer investigating a genuine fused multiply-add for raw-float
collisions: compute RN_fma(x,y,z), RU_fma(x,y,z), and
RU_fma(x,-y,-z), then certify the radius. Unlike the staged
expression, this has only one rounding of the exact result; for
finite adjacent endpoints the upward-rounded half-width is justified.
Fusing may improve both accuracy and cost, but changes the centres
and can change solver steps and enclosure widths, so equality with
the old arithmetic is not a suitable regression oracle.

The pinned Numeric revision 1eae77a provides
`fma(CurrentRoundingMode, FloatDP, FloatDP, FloatDP)` in
`include/numeric/floatdp.hpp` using `fma_rnd` in
`src/double.cpp` (std::fma). The analogous FloatMP operation
dispatches to FloatMP::fma in `src/floatmp.cpp`, which implements a
fused product and addend before rounding. Verify actual rounding-mode
and precision semantics and edge cases; do not assume that every
overload named fma is fused (the legacy tagged helpers in
`float-raw.hpp` include staged expressions).

Audit all raw dense collision paths and shared fma_err overloads,
including callers outside _ifma, to avoid fixing only one fast path.
Add exact dyadic regression tests for the counterexample, DP/MP,
both direct and cached paths, sign variants, near cancellation,
subnormal results and overflow/nonfinite handling. Check single
multiplication and seed addition bounds as well. Use independent
exact references to test enclosure, not merely agreement with the
staged implementation. Do not mask failures by changing tolerances.
Compare performance only after correctness is established. Early
truncation remains a separate intervention. The candidate is implemented in Section 8.

### Historical provenance

The monolithic history was checked against source and commit diffs:

- [826a495](https://github.com/ariadne-cps/ariadne/commit/826a495b73ad1dfb0400cc37fb0b5785d8370c68),
  2015-01-18, Pieter Collins (Git author): introduced the staged
  scalar/interval multiply-add with the half-width rule.
- [86069e7](https://github.com/ariadne-cps/ariadne/commit/86069e7c3bfe5fb6cac8702b0ce616ecdcaa70e3),
  2019-04-24, Pieter Collins: introduced the corresponding three-point
  fma_err overload. Its parent uses mul_err followed by _add for the
  polynomial product.
- [d05df27](https://github.com/ariadne-cps/ariadne/commit/d05df2783def049fd5658bb4483d36bc3f97bc5a),
  2026-09-25, Luca Geretti (Git author): initially used genuinely
  fused operations for the batched dense collisions.
- [c726ca4](https://github.com/ariadne-cps/ariadne/commit/c726ca48e144be70df8bb4967c769599d2482dcc),
  2026-09-25: compared batched and per-pair expansions and error
  bounds without an independent exact oracle.
- [8a57401](https://github.com/ariadne-cps/ariadne/commit/8a5740176e354c30bde16b22b29a76d1dcf018ac),
  2026-09-25: replaced fused collisions by staged mul/add to match
  the historical reference, propagating its defect into the dense
  kernel. The December equivalence test inherited the same limitation.

This establishes the origins of the current rule, not whether analogous
arithmetic existed earlier or which person or tool wrote a given line.

## 8. Corrected coefficient roundoff (optimization 3)

Use the actual raw CurrentRoundingMode fused multiply-add for both the
nearest centre and the directed endpoints of raw point collisions.
Do so in the cached dense path and in the shared fma_err overload.
The direct small-product path now reuses mul_err/fma_err instead of
duplicating their arithmetic. Retain the pair order, cached negatives,
collision priors, sparse fallback, full aggregation and final sweep.

For a finite exact point result q, correctly rounded directed endpoints
L and U either coincide or are adjacent in the target format. A
correctly rounded nearest centre c is a closest representable value,
so |q-c| <= (U-L)/2. Accumulate that half-width under upward rounding
using the current rounding mode, including binary64 subnormal halving.
This is justified for a single correctly rounded operation, not for
staged multiply-add. The MP halving operation shifts the exponent
exactly or reports an exponent-range failure. The point addition used
for duplicate seeds and the standalone point multiplication use the
same single-operation radius helper.

For interval-valued operands, even a fused operation's centre need
not be the midpoint of the resulting directed interval. Use upward
rounded max(U-c,c-L) in the shared add_err, mul_err and fma_err
interval overloads, with sign-dependent endpoints for multiplication.
The Bounds overloads delegate to these helpers. This also fixes the
non-singleton interval case rather than relying on an exact midpoint
assumption. Sparse products retain separately certified multiplication
and aggregation via add_err.

Reject nonfinite centres or coefficient-roundoff accumulations with
std::overflow_error rather than produce a purported finite-centred
validated Taylor model. The cached dense path checks its error and
materialized coefficients outside the hot pair loops; scoped cleanup
restores the reusable workspace on exceptions. This is a conservative
failure policy for coefficient arithmetic, not a redesign of general
model-level remainder overflow handling.

The permanent regression test_exact_coefficient_roundoff uses exact
Dyadic arithmetic on the actual stored raw coefficients, not another
floating-point implementation of the same error formula. It reproduces
the old counterexample in DP and MP128, tests the shared point and
interval kernels including all sign combinations and cancellation,
checks the l1 norm of exact coefficient residuals for one and five
pairs (direct and cached), and checks the sparse fallback. DP tests
also exercise subnormal rounding, overflow rejection, cancellation
that would overflow a staged intermediate product, and reuse of the
dense workspace after an exception. The historical equivalence test
still checks the cache scheduling against an uncached convolution,
now using fused collisions; the new exact oracle establishes a
different property and must be retained after profiling removal.

Because coefficient centres and error bounds now legitimately change,
subsequent integration measurements must check validated enclosures
and work counts without requiring equality to the old invalid bound.
Keep the previous performance results as historical evidence only.
No early truncation is introduced.

### Exact affine domain scaling

The coefficient-roundoff correction exposed an independent issue in
restriction of scaled function patches. The old restriction regression
for [3e-16, 1] used a hard-coded centre 0.50000000000000022, slope
0.49999999999999989 and remainder 0.125000000000000028. With the actual
binary64 domain endpoints, the exact l1 coefficient residual for
those two coefficients is 2^-53, in addition to the incoming 1/8
remainder. The old expected remainder covers only 2^-55; the larger
remainder 0.125000000000000056 still would not cover 2^-53 if the
coefficients remained unchanged. Do not repair this test by merely
increasing its expected error.

Interval::radius() bounds distances from a representable midpoint;
it is not necessarily the exact half-width (upper-lower)/2.
For finite raw validated Taylor models, compute the affine map using
exact Dyadic domain endpoints, round its centre and slope to nearest,
and round the sum of their exact absolute residuals upward once.
The inverse map uses the exact midpoint and exact rational reciprocal
of the half-width, converted to validated scalar bounds. Preserve the
singleton unscaling convention. Other coefficient paradigms and
nonfinite domains retain their existing paths; their affine semantics
are outside this targeted correction.

For the restriction regression, retain the exactly representable
multivariate case unchanged. In the non-exact case require the nearest
affine coefficients, the exact domain and a remainder covering both
the original uncertainty and the exact coefficient residuals. The
test also checks the tightest representable bound for this particular
case. The previously empty test_rescale now checks the forward and
inverse affine maps independently against exact dyadic and rational
references in the existing precision variants.

## 9. Corrected arithmetic experiment and remaining optimization

Function 313e1d5, Integration 7b71a9f; ROBE25-3, DP, tolerance
1e-10, T=1/8, interval, cap=1/32, history growth interval 4,
graded-only residual degree 3, defect orders 5/14. Three samples
for each order/profile combination, same settings as 31a658d.

| Order | Profile | Local mean (s) | Compose mean (s) | Total mean (s) |
|---|---|---|---|---|
| 5 | off | 2.812626113 | 0.323189205 | 3.135815318 |
| 5 | on | 2.844244079 | 0.366484518 | 3.210728597 |
| 14 | off | 3.797138481 | 0.306526751 | 4.103665233 |
| 14 | on | 3.758809233 | 0.340656150 | 4.099465384 |

| Local profile-on mean (s) | Order 5 | Order 14 |
|---|---:|---:|
| Dense product, inclusive | 1.627275901 | 2.343830992 |
| Nearest | 0.353291896 | 0.526426641 |
| Roundoff | 1.025290311 | 1.533893343 |
| Defect field composition (Integration) | 1.527274811 | 2.358701790 |

All twelve samples reached T and satisfied the benchmark's width
criterion. Steps/patches remained 175/285 and 139/270; local dense
pairs remained 85528084 and 129542430. Maximum coordinate widths
4.1631630227e-9 and 8.0657707180e-9; mass widths 6.2415216329e-9
and 1.2125694449e-8. Printed widths increased by at most 0.0051%.
Relative to 31a658d, total profiling-off time decreased 12.01%
and 11.69%; relative to b20d695, 19.72% and 19.47%. These
measure the combined arithmetic and affine corrections, not
an isolated FMA experiment. Keep the three implemented interventions.

### Early truncation tradeoff and sequence

Complete the common multiplication optimization campaign before
targeting exponential-integrator-specific bottlenecks in Integration.
Only a hard degree cutoff permits omitting all pairs above the cutoff
without changing the exact retained polynomial. For degree limit D,
upward bounds A_i and B_j on homogeneous coefficient absolute sums
give a tail bound sum_{i+j>D} A_i B_j, plus the seed tail and
propagated input errors. This loses cancellation: for p=t+t^2,
q=t-t^2 and D=2, the absolute-pair tail is 3, while the aggregated
tail norm is 1. Magnitude and relative thresholds require aggregate
information. Measure eligible pair counts and the candidate tail
bound relative to the fully aggregated tail, initially without
changing the arithmetic. Preserve rigorous accounting and avoid
double-counting omitted terms and their rounding errors. Adopt
early truncation only if the speed/precision tradeoff is acceptable;
do not weaken enclosure quality merely to reduce local runtime.

Remove the temporary Function profiling when the common campaign
concludes, preserving independent exact regression tests and
coordinating Integration callers and dependency updates. The next
Integration milestone is to reduce the exponential solver's specific
runtime overhead relative to GradedTaylorSeriesIntegrator, not to
attribute shared arithmetic gains to the exponential method.

### Diagnostic experiment before changing the algorithm

With the existing optional multiplication profile active, diagnose
dense raw DP products whose result sweeper is GradedSweeper,
GradedThresholdSweeper or AffineSweeper. Record total/eligible pairs,
calls (including those with no tail), calls with a tail, seed and
aggregated tail term counts, and fully cancelled computed tails
with nonzero absolute-pair candidate. Use upward homogeneous
coefficient norms and a suffix sum of the second operand's degree
histogram to evaluate the candidate absolute tail, including seed
terms. The work is linear in the number of input terms, their degree
ranges and the number of computed output terms; no second Cartesian
product loop. Skip histogram construction when no degree can exceed
the cutoff. Read the fully aggregated coefficients before the
unchanged sweep; separately record full coefficient roundoff for
the products with a possible tail. These upward-rounded cumulative
diagnostic sums are comparisons across different local polynomial
products, not bounds on the global flowpipe. The true aggregate tail
norm may differ from the computed one by at most the full product
roundoff; a zero computed tail alone does not establish exact
cancellation. Profile-enabled timings now include diagnostic
overhead and are not comparable to earlier profile-enabled timings
as performance results. Profile-disabled arithmetic is unchanged.
Sparse, MP and other sweeper policies are not measured in this
first experiment. The DP instrumentation regression checks the
four-pair direct and six-pair cached paths with cancellation and a
tail seed, unchanged output with profiling, and exclusion of a
trivial sweeper. Retain the independent numerical tests after
removing the temporary diagnostic. No production early cutoff yet.

### Diagnostic results and experimental early cutoff

Integration 56e9840, Function 4249dc7; ROBE25-3 T=1/8,
interval, cap=1/32, history growth 4, profile on, one sample per case.
The diagnostic produced the following local statistics:

| Method | Dense pairs | Graded pairs | Omitted pairs | Tail calls | Candidate tail | Aggregate tail | Full roundoff |
|---|---:|---:|---:|---:|---:|---:|---:|
| graded-series | 161095 | 0 | 0 | 0 | 0 | 0 | 0 |
| exponential graded, defect 5 | 85528084 | 82608844 | 80709012 | 2824 | 8.4178243460e3 | 7.9524128110e3 | 9.6975512879e-11 |
| exponential graded, defect 14 | 129542430 | 126606630 | 59682856 | 1420 | 5.3307343039e-23 | 5.3307341996e-23 | 9.4367727423e-11 |

The omitted fraction is 94.37%/46.07% of local dense pairs.
Candidate/aggregate ratios are 1.058525 and 1.0000000196.
Composition has only 20/1708/1618 omitted pairs out of
67262/322674/303108, respectively. All observed outputs match
the preceding arithmetic baseline. These sums include products in
failed attempts and are not estimates of endpoint error. In
particular, the large order-5 tail cannot justify a precision claim
from the cumulative ratio alone. The prospective gain is concentrated
in exponential certification rather than conventional Taylor integration.

Implement an opt-in experimental path in the existing dense cached DP
validated convolution, for hard degree cutoff sweepers only. Do not
change sparse, non-DP, other sweepers or direct small-product paths.
Use upward degree-histogram norms and suffix sums to bound the omitted
exact seed and pair contributions. Retain the original dense rank and
pair ordering, constructing original-order eligible second-operand
index lists for each observed first-operand degree. Replay exactly
that subsequence in the nearest and directed roundoff passes; reserve
collision history only for retained pairs. Charge omitted tail once,
retained coefficient roundoff separately, then apply the original
final sweep and propagate the full input remainder formula unchanged.
Fall back to full aggregation for nonfinite coefficients/tail, no
omitted pairs, or an excessive degree-indexed lookup space (one
million entries limit). The optimization is independent of profiling
and disabled by default via a temporary scoped experiment selector.
Count actually optimized calls and omitted pairs separately; the
full-convolution aggregate-tail diagnostic excludes optimized calls.
Test exact retained coefficients, incoming error propagation, cancellation
with an omitted seed, non-exact coefficients against a dyadic oracle,
and exclusion of a trivial sweeper.

Compare on/off with profiling off (three samples) and on (one diagnostic
sample) on the same revision, checking accepted/rejected steps,
patches, enclosure widths and total runtime. Do not promote the early
cutoff until this tradeoff is measured. Remove the selector and
temporary profiling at the end of the shared optimization campaign.


### Controlled early cutoff results (2026-12-04)

Integration dca1287, Function 432684e, ROBE25-3, DP, tolerance
1e-10, T=1/8, interval, cap=1/32, history growth 4, graded-only
residual degree 3, profiling off. Three samples per configuration.

| Defect order | Early cutoff | Local mean (s) | Compose mean (s) | Total mean (s) | Total min (s) | Total max (s) | Total MAD (s) |
|---|---|---:|---:|---:|---:|---:|---:|
| 5 | off | 3.149372180 | 0.324739546 | 3.474111726 | 3.453746379 | 3.499229962 | 0.015612458 |
| 5 | on | 1.431594142 | 0.324423635 | 1.756017777 | 1.753263590 | 1.761129837 | 0.000396313 |
| 14 | off | 4.265129960 | 0.303615225 | 4.568745186 | 4.558747502 | 4.583892091 | 0.004848462 |
| 14 | on | 3.042815235 | 0.304518096 | 3.347333331 | 3.343106460 | 3.351376164 | 0.003858795 |

| Defect order | Early cutoff | Steps | Patches | Extra retries | Max width | Mass width |
|---|---|---:|---:|---:|---:|---:|
| 5 | off | 175 | 285 | 0 | 4.1631630227e-9 | 6.2415216329e-9 |
| 5 | on | 175 | 285 | 0 | 4.1639339476e-9 | 6.2426896985e-9 |
| 14 | off | 139 | 270 | 0 | 8.0657707180e-9 | 1.2125694449e-8 |
| 14 | on | 139 | 270 | 0 | 8.0657707180e-9 | 1.2125694449e-8 |

All cases reached T and passed the benchmark width criterion.
The local time reduction is 54.54/28.66 percent at orders 5/14;
combined speedup is 1.98/1.36. Order 5 coordinate and mass widths
increase by 0.01852 and 0.01871 percent. Order 14 printed widths
are unchanged. Relative to b20d695 the total time reduction is
55.04/34.31 percent. Relative to the earlier corrected arithmetic
baseline 7b71a9f, the new early-off total is 10.79/11.33 percent
slower; the cause is not established by these separate sessions.
Do not attribute that difference to the new traversal without
a matched experiment. The on/off comparison on dca1287 is the
controlled comparison.

This supports adopting early cutoff on this workload, subject to
the remaining profile-enabled comparison and general correctness
review. Measure actual omitted pairs, costs and native rejected
attempts with one profile-on sample for each order and selector
setting. Preserve the independent exact enclosure tests. Review
the common off-path overhead before removing the temporary
selector and Function profiling. Keep the conventional graded
series sweeper unchanged. The next specific integration target
is defect evaluation cost; no additional arithmetic changes in
this documentation revision.


### Profile-enabled confirmation (2026-12-04)

Same revisions and parameters as the controlled early cutoff results,
one measured trajectory per setting, profiling enabled. Times in seconds;
inclusive nested stages must not be added.

| Local stage | Order 5 off | Order 5 on | Order 14 off | Order 14 on |
|---|---:|---:|---:|---:|
| Total local | 3.258179511 | 1.450387920 | 4.335102625 | 3.077949079 |
| Dense product | 2.030753204 | 0.245469030 | 2.910796070 | 1.655317159 |
| Dense setup | 0.033455912 | 0.047421281 | 0.044895275 | 0.063785757 |
| Nearest | 0.513783510 | 0.029317295 | 0.762865079 | 0.417579199 |
| Roundoff | 1.217154209 | 0.065605726 | 1.828301323 | 0.990173568 |
| Materialize | 0.092290915 | 0.028367358 | 0.102357385 | 0.069509793 |
| Sweep | 0.055303609 | 0.002917829 | 0.045642176 | 0.018156264 |
| Remainder | 0.055565782 | 0.054904069 | 0.074796717 | 0.074703178 |
| Defect | 2.182749699 | 0.393019912 | 3.276399290 | 2.017988341 |
| Field composition in defect | 1.920713910 | 0.134966205 | 2.917355500 | 1.658813167 |
| Compose total (global) | 0.380528872 | 0.377327082 | 0.354199498 | 0.354152374 |
| Total | 3.638708383 | 1.827715002 | 4.689302123 | 3.432101453 |

Actual skipped local pairs match the full-product diagnostics exactly:
80709012 out of 85528084 (2824 early calls) at order 5, and
59682856 out of 129542430 (1420 early calls) at order 14.
Global composition skips 1708/1618 pairs in as many early calls.
Native rejected attempts are unchanged (39/32); accepted steps
175/139, patches 285/270, extra retries zero. All four runs verify,
and the widths match the profiling-off results. No remaining
hypothetical omitted pairs in the full-product path of these runs.
Dense setup cost increases but is more than offset by the two passes'
savings. The field-composition cost falls by 93.0/43.1 percent.

The favorable evidence supports adoption after checking the broader
use cases and correctness review. GradedTaylorPicardIntegrator
(GradedThresholdSweeper) and PosteriorTaylorIntegrator (GradedSweeper
in the defect) are additional eligible composition-heavy methods.
Add controlled on/off comparisons, without changing their sweeper
or acceptance policy. Extend exact tests to multivariate products
and graded-threshold/affine sweepers before general adoption.
Keep the temporary experiment selector until these checks are complete.
At order 5 the dominant exponential-specific cost has moved to
reference construction (0.758877292 s) and graded forcing
(0.248067251 s), with rejected attempts (0.272643459 s, overlapping
the stages). Reprioritize the integration-specific investigation
accordingly; at order 14 the defect still dominates. No claim of
general speedup or enclosure equivalence for other workloads yet.


## 2026-12-04 — Extended early cutoff results on ROBE25-1

Integration b6c13e3 / Function 432684e; DP, tolerance 1e-10,
T=1/8, interval, cap 1/32, history growth interval 4. Graded Picard
order 8, posterior spatial/temporal orders 6/6. Three profile-off
samples per setting; times are means in seconds.

| Method | Early cutoff | Local | Compose | Total | Total min | Total max | Total MAD | Steps | Patches | Max width | Mass width |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| graded-series | off | .417441918 | .001463028 | .418904946 | .412167169 | .432323292 | .000057208 | 12 | 12 | 1.7588711737e-9 | 2.3800383886e-9 |
| graded-series | on | .412776375 | .001491611 | .414267986 | .412377834 | .417805209 | .000243082 | 12 | 12 | 1.7588711737e-9 | 2.3800383886e-9 |
| graded-picard-8 | off | 1.772248182 | .100574250 | 1.872822431 | 1.864922873 | 1.883188959 | .005432589 | 132 | 132 | 1.6458584495e-11 | 2.0473844842e-11 |
| graded-picard-8 | on | .210683347 | .026134250 | .236817597 | .235149957 | .239824127 | .000328750 | 34 | 34 | 2.3255199155e-10 | 2.9012581226e-10 |
| posterior-taylor-6-6 | off | 1.162782373 | .063717461 | 1.226499834 | 1.224508917 | 1.227604499 | .000218414 | 37 | 37 | 1.8857589518e-9 | 3.1851959958e-9 |
| posterior-taylor-6-6 | on | .692401905 | .065290960 | .757692864 | .755865504 | .760920456 | .000427129 | 37 | 37 | 1.8857589518e-9 | 3.1851959958e-9 |

All runs reach T and pass the benchmark mass-width criterion; no extra
retries. One profile-on sample per setting reproduced the numerical
results:

| Method | Early cutoff | Total local dense pairs | Actual local skipped pairs | Local dense product (s) | Local nearest (s) | Local roundoff (s) | Total (s) |
|---|---|---:|---:|---:|---:|---:|---:|
| graded-series | off | 28013 | 0 | .005825406 | .000219820 | .000464778 | .430910623 |
| graded-series | on | 28013 | 0 | .006027733 | .000220641 | .000461220 | .420009083 |
| graded-picard-8 | off | 49649163 | 0 | 1.440725527 | .300243142 | .728062754 | 1.995229586 |
| graded-picard-8 | on | 12642017 | 10761866 | .111251098 | .012195947 | .026889377 | .258834791 |
| posterior-taylor-6-6 | off | 35794300 | 0 | .887419257 | .207927093 | .500615186 | 1.280402959 |
| posterior-taylor-6-6 | on | 35794300 | 23468540 | .402960494 | .072343317 | .171011500 | .793102541 |

Profile-on local potential omitted pairs (off) are 0/41934748/23468540
for graded series/Picard/posterior. Actual omitted fractions (on) are
0/85.13/65.57 percent; Picard changes the workload as well as the
arithmetic. Global composition actually skips 64/204/0 pairs on,
versus hypothetical 64/792/0 off. The Picard off cumulative candidate
and aggregate tail norms are 2.7855549088e-4 and 2.7815660745e-4;
posterior 6.3478000859e-21 and 6.3478000853e-21. These diagnostic
norms do not propagate to endpoint errors.

Graded series is a negative control: no local eligible hard cutoff and
unchanged printed quality. Posterior achieves 1.62x speedup at unchanged
steps and printed widths. Picard achieves 7.91x end-to-end speedup
with 3.88x fewer accepted steps and 2.04x lower average total time
per accepted step, including failed-attempt work. Its final mass width
increases by 14.17x and maximum coordinate width by 14.13x, although
both remain smaller than the conventional graded-series widths.
This is not a same-work or equal-final-accuracy speedup. The existing
Picard validator compares component errors after another Picard
iteration (refines(new_errors[i], errors[i])), before further
refinement and the absolute tolerance check. A larger remainder may
make this error-refinement criterion easier to satisfy; this is a
hypothesis, not a proof of the cause or independent evidence of
enclosure correctness. Compare fixed duration/domain and trace
validation/refinement errors and rejection reasons if investigating
the changed step schedule. Do not equate the mass check with a
rigorous independent trajectory oracle.

Next repeat the extended comparison on ROBE25-3 (same settings) with
a bounded step budget if needed, retaining incomplete results. Include
independent exact multivariate and graded-threshold/affine sweeper
regressions before enabling the optimization permanently; keep
temporary selector/profiling until the broader review is complete.
Exponential-specific reference construction/forcing remains the next
performance milestone. No new numerical change in this entry.


## 2026-12-05 — ROBE25-3 extended comparison (partial)

Same numerical sources as b6c13e3 / Function 432684e. DP, tolerance
1e-10, T=1/8, interval, cap 1/32, history growth 4, Picard order 8.
Profiling off. Three samples except Picard on (one sample, progress
enabled and accepted-step limit 10000).

| Method | Early cutoff | Samples | Local mean (s) | Compose mean (s) | Total mean (s) | Steps | Max width | Mass width |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| graded-series | off | 3 | 1.196592365 | .090141917 | 1.286734282 | 992 | 9.9167361295e-8 | 1.0153198382e-7 |
| graded-series | on | 3 | 1.161302417 | .086964040 | 1.248266456 | 992 | 9.9167361295e-8 | 1.0153198382e-7 |
| graded-picard-8 | off | 3 | 93.754285080 | 4.455323821 | 98.209608901 | 5740 | 3.6537439740e-12 | 3.8479219810e-12 |
| graded-picard-8 | on | 1 | 40.101036739 | 4.053084845 | 44.154121584 | 4889 | 3.1132874057e-12 | 3.2956970486e-12 |

All completed with one patch per step, zero extra retries and verified
mass-width criterion. The controlled comparison is limited by the
unequal sample counts; no profile-on ROBE25-3 Picard comparison yet.
Picard total speedup 2.22x, steps down 14.8%, total time per accepted
step down 47.2% (17.11 to 9.03 ms), mass width down 14.4%.
Unlike ROBE25-1, the final width improves with early cutoff.
Series unchanged printed quality; timing difference is small.

Picard ON progress: step 1 T=3.8147e-6 (proposal .03125);
step 512 T=.000434007, h=1.43512e-7; step 2048 T=.000660485;
step 4096 T=.00261716, local 27.0237 s, compose 3.40394 s;
step 4889 reaches .125. 83.8% of steps cover the first 2.09% of
the time horizon. The reported minimum duration 1.2083454388e-20
is the final step (progress explicitly shows h=proposed=1.20835e-20),
consistent with rounding the cap down to DP while maintaining an
exact dyadic clock. Do not interpret that minimum as a pathological
reduction or as evidence of unsoundness. OFF minimum 4.6057416507e-21
has no progress trace to establish its location. The meaningful
issue is the expensive initial transient, not the closing step.
No conclusion about which native rejection condition caused
the initial reductions; zero extra retries excludes only the
benchmark's outer common-tolerance retry loop.

The author's stated Picard design is candidate construction without
an initial validated enclosure, followed by posterior Picard
validation and refinement. Absence of an initial certified bounding
box is therefore not in itself a soundness defect. The current
implementation uses the errors from the candidate-building iterations
as the validation radii and checks componentwise error refinement.
Review whether the polynomial part is identical across the validation
iteration even under rounding and threshold sweeping; otherwise use
a validated bound on the polynomial difference plus the new radius
for a sufficient self-inclusion test. Distinguish such a test from a
mere reduction of radii. An explicitly inflated validation radius
could be explored separately before reducing h, without weakening
the inclusion test. Neither changed step counts nor mass widths
establish unsoundness or prove it absent. Fixed-domain fixed-step
diagnostics and independent analytic trajectory tests are appropriate
for a separate Picard investigation.

Finish the extended experiment with a single sample ON/OFF for
Posterior Taylor on ROBE25-3 with progress, then decide whether more
profiling is useful. Do not require repeating the expensive Picard
trajectory merely for precision of timing estimates. Preserve the
general exact arithmetic tests and correctness review before permanent
adoption. Exponential-specific reference construction/forcing remains
the next performance milestone. No numerical changes in this entry.

## 2026-12-05 — Permanent certified early cutoff and instrumentation cleanup

The final ROBE25-3 posterior Taylor comparison (same numerical
revisions, one sample each, profile off, T=1/8, interval) measured
16.826334295/9.672124338 s local and 0.933675271/0.928626368 s
compose, totals 17.760009566/10.600750706 s off/on. Both runs
accepted 537 steps and 537 patches, zero extra retries, identical
printed endpoint widths (max 1.0314555321e-9, mass 1.5318510904e-9),
and identical printed progress checkpoints. Total speedup 1.675x.
The extended campaign supports adoption, not a universal speedup
claim. Picard's changed adaptive schedule is a separate investigation.

Enable early cutoff unconditionally for the already tested eligible
dense cached validated FloatDP products. Remove the experiment
selector, profiling header, timers, counters, diagnostic-only
histograms and instrumentation-only tests. Preserve numerical
regressions for both workspace paths, both sides of the four-pair
crossover, roundoff, seed and input errors and fallback. Extend the
independent Dyadic coefficient-residual oracle to bivariate
products, graded-threshold and affine sweepers. Check exact
absolute-tail charges, retained coefficients, late magnitude
sweeping and no-cutoff fallback. No change to sparse, interval,
MP, approximate or direct small-product arithmetic.

Correctness rationale on the normalized unit box: every omitted
monomial has absolute value at most one. For hard total degree D,
the absolute sum of omitted seed coefficients plus the upward
degree-histogram/suffix sum of |x_a| |y_b| with |a|+|b|>D
majorizes the entire omitted polynomial even with cancellations.
Retained pairs cannot collide with omitted indices and are visited
in their original order in both nearest and upward roundoff passes.
Retained coefficient roundoff and all three input-error terms are
still accounted for; the latter use full operand norms, not
truncated norms. The ordinary final sweep still charges additional
small coefficients. Nonfinite candidate bounds or oversized lookup
tables select full convolution. Exact tests deliberately distinguish
the conservative early tail from the smaller cancellation-aware
late tail. No change to integrator acceptance criteria or Picard
validation. Integration must remove the corresponding caller-side
instrumentation when updating the Function gitlink; exponential
internal profiling remains useful for the next milestone.

## 2026-12-05 — Size the dense accumulator after certified early cutoff

CVDP (four physical states and a local time coordinate, fixed b=1,
mu=2) exposes a possible dispatch bottleneck. Integration f856b14
records the short interval baseline; the subsequent profile has
13.978034750 s field composition out of 14.302706831 s local and
19.803588830 s total, with 5.500881999 s global composition.
The old dense eligibility test uses the full degree bound before
considering the cutoff: 17^5 exceeds 2^20 slots, while a degree-five
retained space requires only 6^5 slots. Installing a sweeper does
not itself trim the operand expansions. Actual dispatch frequency
in the CVDP trajectory has not been measured.

For eligible cached validated raw DP products, check that the
retained radix fits the existing dense slot cap and construct the
same certified early-tail plan before final workspace dispatch.
If the plan is active, use cutoff+1 as radix, even when the full
product would have selected sparse. Retained pairs cannot carry
between digits: every exponent of their summed index is at most
the total-degree cutoff. Do not rank any operand index above the
cutoff; its placeholder is unreachable in the retained traversal.
The seed is filtered identically. Reverse-lex materialization and
the pair order within each retained collision are unchanged.
If the retained space is too large, the plan is inactive or its
existing guards reject it, retain the original dispatch and
arithmetic. The direct four-pair crossover, non-graded, non-DP,
interval and approximate paths are unchanged. No increase in
the slot cap, no new profiling, no new selector or sparse
early-cutoff implementation.

The old sparse and new dense paths need not produce identical
roundoff or tail bounds. Continue charging the full upward omitted
pair/seed norm, retained roundoff and full input error terms. Final
magnitude sweep remains unchanged. Extend the independent exact
Dyadic oracle to use exponent tuples instead of the production
rank. Test a five-variable degree-16 product that formerly exceeded
the cap, exact cancellation and seed charges, threshold sweeping,
nonzero input errors, inexact products in both operand orders,
radix one, and fallback when even the retained space exceeds
the cap. Re-run CVDP and ROBE25 with unchanged benchmark settings
after propagation; do not assume speedup or identical adaptive
schedules before measuring.


## 2026-12-07 — Targeted symbolic continuation composition diagnosis

The prior campaign (December 2–5) already measured Taylor symbolic
composition and optimized multiplication, including certified early
total-degree cutoff in the dense cached path. Do not repeat that
campaign or reintroduce its selection flags. Integration directional-slabs
at ebcde7e uses Function 5ba50b3, not Function main (diverged).
New LALO20 W01 runs at T=20 spend 43.008 s of 55.999 s (Picard,
unified threshold tolerance/8) and 250.242 s of 265.469 s
(GradedTaylorSeries, unified threshold 1e-9) in composition.
With seven original variables and reach time, a degree-six cap
can require 7^8=5764801 dense slots, beyond the existing 2^20
limit; the endpoint with seven variables can fit 7^7=823543.
Actual dispatch depends on the operand degrees and cutoff plan.
The sparse path still aggregates all pairs before sweeping.
This is a plausible new bottleneck, not yet a measured cause.

Add temporary opt-in composition profiling only, with a single
thread-local collection defined in the Function library. Time
segment certification, unchecked polynomial composition,
gradient evaluation, generator transport, and result assembly;
within assembly distinguish scalar-error absorption and budget
reduction. Count actual direct, dense, dense-cutoff and sparse
products during polynomial composition only, separately for 7,
8 and other argument dimensions. Record possible/visited pairs
and inclusive product time. Sweeping and product times overlap
polynomial time and each other; scalar absorption and reduction
are nested in assembly. Do not sum those nested diagnostics.
No clock reads without the active scope; diagnostic timers and
counters still add overhead when enabled. No arithmetic,
thresholds, generator policies or acceptance tests are changed.
Check profiling-on/off materialized equality and balanced
nesting in the existing analytic DP/MP composition test.
Run a short LALO W01 prefix, not the entire matrix. Optimize
only after identifying the dominant work; remove this temporary
profiling once the investigation closes.


## 2026-12-07 — Compact bounded-degree accumulator

LALO20 W01 T=4 user profile at Integration 77fdc5f: mixed/unified
composition 15.059/71.165 s, polynomial 14.698/70.767 s,
eight-argument sparse products 12.285/68.046 s. The dominant
cost is polynomial convolution, not generator reduction.
The current mixed-radix allocation for 8 arguments and degree
6 requires 7^8=5764801 slots, although only C(14,6)=3003
monomials are admissible.

Retain the existing direct and mixed-radix paths. For validated
raw DP products with a hard degree cap whose original and
retained mixed-radix spaces cannot fit, use a compact reverse-lex
rank. Preserve additive radix keys as arithmetic identifiers
only, and convert the summed key to a compact slot using a
bounded Pascal count table. For each descending axis k, with
remaining degree d and exponent e, skip C(k+d,d)-C(k+d-e,d-e)
slots. This orders the admissible subset exactly as mixed radix.
Materialize by inverse ranking, descending in slot order.
Use the existing certified early-tail plan, original retained
pair traversal, nearest/upward arithmetic, full operand norms
and final magnitude sweep without modification. Also permit
full compact convolution when the complete degree fits the
hard cutoff. Retain sparse fallback if the compact table or
slot limit is exceeded, a packed key would overflow, or the
required early-tail certificate is unavailable. No public
configuration parameter or raised allocation cap.

Add exhaustive 8-variable degree-6 rank/inverse/order checks,
exact Dyadic residual checks of retained collisions, omitted
pairs/seed, magnitude sweeping, input errors, inexact rounding
in both operand orders, full compact products and overflow
fallback. Report compact and compact-cutoff separately in the
existing temporary profiler. Profile-enabled W01 T=4 is the
first diagnostic; compare unprofiled runs before claiming a
speedup. Conservative early-tail bounds and changed rounding
may alter accepted steps relative to sparse aggregation; do not
claim identical enclosure widths. No solver tolerance or
sweeper setting is changed. Build and tests not run here.

## 2026-12-08 — Consolidation after compact total-degree accumulation

The compact accumulator introduced in 7f147ac is retained. The user's
format-only follow-up is 2e26a49. Integration f371a68 pins that revision.
The two subsequent experimental archives
`baseline_compact_20261207_215359.tar.gz` and
`extended_baseline_20261207_222156.tar.gz` establish the new reference;
see Integration's integrator interface design journal for numerical tables.
All nine LALO T=20 symbolic trajectories complete and prove safety.
At W01 the measured Picard unified / Series mixed / Series unified times
are 16.0999 / 29.1935 / 48.7793 seconds, compared with 55.9991 /
61.3591 / 265.469 in the earlier campaign. The earlier timings used
profiling, so these ratios are not an isolated accumulator ablation.
The smaller ROBE and CVDP cases do not show a comparable general speedup.
CVDP graded QR interval is a reproducible open regression (2.424–2.449 s
versus the former 1.925 s; changed remainder). Do not attribute it to a
specific dispatch path without a matched experiment.

Remove the temporary composition phase and dispatch timers, retaining
the compact rank, certified early-tail calculation, retained-pair count
used for allocation, traversal order and all numerical tests. The
Integration-level step timings remain useful and are not part of this
cleanup.

### Next diagnostic: separate sweeping charges from arithmetic error

The scalar Taylor error is a uniform certified enclosure radius, not an
error ledger. The algebra sweeper adds absolute discarded coefficient
magnitudes using upward rounding. The early product cutoff bypasses this
loop and charges its separately certified tail; it must be counted too.
A future diagnostic should record actual discarded magnitudes (or the
certified early-tail bound), counts and degree-vs-magnitude reasons
without changing the original accumulation order or rounding. For a term
satisfying both predicates, classify by degree first, once only. Relative
or custom policies need an explicit other category rather than an
invented threshold. FloatDP and FloatMP should retain their working
precision; diagnostics must not be used as validation bounds merely by
converting to double.

Use a scoped, opt-in measurement at the operation site; retain separate
local-flow, reach-composition and endpoint-composition contexts in
Integration. A sum of charges across intermediate operations, rejected
attempts or reach/endpoint branches is workload telemetry, NOT a bound
on the final error (transport, cancellation and repeated contributions
matter). Do not estimate an arithmetic-error component by subtracting
this sum from the final remainder. Start with semantic tests of known
discarded terms, both degree and threshold, including early cutoff and
disabled diagnostics equivalence; only then design the budget sweeper.
No new public numerical settings or adaptive policy are introduced by
this consolidation.

### Initial sweeping telemetry, 2026-12-08

Algebra 9d5a415 introduces opt-in native-precision charge diagnostics
and Geometry 4f14c7f pins it on directional-slabs. Function pins that
Geometry revision and reports the existing certified early-tail bound
at the site where it is added to the accumulated error. The early
bucket counts omitted seed terms and skipped multiplication pairs
separately. A skipped pair is not an output monomial; do not combine
these counts as if they were the same unit. Ordinary sweeping charges
remain separate. The existing arithmetic and traversal order are
unchanged; no diagnostics are used to select a path or discard a term.
The compact degree-six, eight-variable dyadic oracle test additionally
checks the exact tail charge and counts (one omitted seed, one skipped
pair), and compares enabled and disabled expansions and scalar errors.
No end-to-end inference of rounding error from these telemetry sums is
valid. The collector is scoped per thread and precision type; mixed
working MP precisions are explicitly counted as mismatches.

### Controlled early-cutoff ablation, 2026-12-08

Introduce an internal thread-local RAII switch with the production default
enabled. Disabling early cutoff computes every coefficient pair, including
the seed, before the existing final sweep. It does not change the sweeper,
input errors, roundoff handling or hard degree cap of the returned model.
If the mixed-radix space is too large, the experimental full product
may use the compact rank for its FULL total degree, subject to the same
allocation and overflow guards. Otherwise use the existing sparse path.
The enabled dispatch is unchanged. The ablation measures the trade-off
between avoiding products and preserving cancellation before sweeping;
it is not a pure timing comparison of identical algorithms or bounds.

The exact eight-variable oracle now checks cancellation of the omitted
degree-eight seed against its product, the disappearance of the early
charge when disabled, restoration of the default after scope exit, and
continued magnitude sweeping with input remainder contributions.

### Error-budget sweeping with certified product tails, 2026-12-08

Recognize ErrorBudgetSweeper as a hard-degree policy in validated raw-DP
multiplication. The early cutoff remains enabled by default, including when
its conservative mandatory charge exceeds the budget. This is deliberate:
the recent LALO20 ablation showed that full aggregation costs more with
little improvement in the endpoint enclosure. Exceeding the budget is
recorded, not treated as an invalid enclosure; no optional magnitude
removals then occur. Future step/degree adaptation may respond to overruns.

For an active early tail pass its uncharged upper bound to Algebra's
sweep_after_early_cutoff. The ordinary degree and magnitude charges share
the same budget; the combined bound is charged once. Existing seed error,
product rounding and input-remainder propagation remain separate.
The result keeps its original sweeper and ordinary-sweep diagnostics do
not count the early tail. Existing non-budget policies use the old path.
An independent dyadic oracle tests compact early and full aggregation,
a budget smaller than the early tail, exact budget exhaustion, and
preservation of the configured sweeper. Tests are not yet executed.

### Structural embedding must not sweep, 2026-12-08

The repeated LALO20 W01 budget 1e-9 run with structural affine-remainder
padding still failed during the third reach composition. Its fifth state
coordinate expanded by one DP ulp at each endpoint after lifting, while
the original segment exactly matched the certified outer domain.

TaylorModel::_embed previously used the expansion constructor, which
calls cleanup (sort, unique, sweep). An additional sweep can remove
further coefficients even after an earlier budget-limited sweep.
Embedding merely inserts zero exponents; Algebra's expansion embedding
already preserves the source term order. Copy the embedded expansion and
existing error directly into a model with the same sweeper, without
cleanup. Range evaluation also skips exactly zero linear/quadratic
contributions of unused variables. Do not change the composition domain
check or introduce domain padding. Regression: two terms whose individual
magnitudes fit the budget but whose sum does not; the first sweep leaves
one term, and embedding must leave it untouched, including the error,
range and sweeper diagnostics. The numerical rerun is still pending.

### Composition error boundary telemetry

Scaled composition first unscales the inner polynomial into the outer
domain, then uses scalar Horner evaluation per output followed by addition
of the outer scalar error. Symbolic composition separately transports the
carried affine remainder through the certified physical gradient and adds
an independent outer affine remainder when present. The scalar Horner
error before adding the outer error is therefore an available certified
bound on evaluation error; for a symbolic input with zero scalar errors
it covers unscaling and polynomial evaluation, including sweeping,
roundoff and all their propagation. It is not the final affine remainder.

The opt-in TaylorCompositionDetail collector records separate maxima of
input (normalized in scaled composition), outer, Horner and final scalar
radii. Maxima may come from different outputs or steps; do not subtract
them or add them to infer an attribution. FMA product_roundoff measures
only the existing product-roundoff accumulator (not all roundoff, e.g.
sparse duplicate coalescing). FMA propagated_charge records cross and
linear inherited-error charges at individual operations. These sums,
like existing degree, magnitude and early-cutoff sweeping diagnostics,
are workload counters, not an end-to-end decomposition. All accounting
uses the working native precision and is disabled outside a scope.

A future certified per-composition budget should test the Horner error
before the outer error is added, rather than sum raw sweeping charges
or subtract two rounded total errors. A posteriori acceptance can reuse
the existing sound arithmetic: evaluate from the same immutable
polynomial input with an internal policy, test the actual scalar bound
per output against a physical-unit allocation, and retry with less
optional removal when needed. A mandatory degree tail or normalization
and roundoff floor may still cause failure; this must not become an
unbounded retry loop or a silently relaxed certificate. The carried
affine remainder is propagated once, after polynomial acceptance; a
retry must not reabsorb it. For transformed output coordinates,
certify the mapped error in physical coordinates. No production
budget controller or new public setting is introduced here.


### Pointwise symbolic composition telemetry, 2026-12-08

Before designing an endpoint controller, optionally capture individual
ordinary symbolic compositions. During the existing scaled polynomial
evaluation, retain the outer, Horner and result scalar radii in vector
output order. The validated vector compose loop evaluates one scalar
model per output. The scope restores the previous scalar sample target
on exception. Record the input affine remainder hull (including lifted
arguments), the transported hull before scalar absorption and generator
reduction, and the final remainder hull and term count per output.
Additional bounding-box evaluations follow construction of the numerical
result; no arithmetic or sweeping policy changes. These boxes are not
an additive error decomposition. Mapped output and symbolic outer
compositions are deliberately excluded until their coordinate/error
semantics are specified. The existing DP/MP cancellation example checks
component order, zero transported first coordinate and profile-on/off
remainder bounds. Build and CI verification pending.


### Experimental component-wise physical composition budget, 2026-12-08

First prototype in Function only, based on the post-format tip 3d025df.
The ordinary symbolic composition overloads remain unchanged. The
explicit compose_with_budget experiment accepts a finite nonnegative
physical target, shared across independently certified outputs, and a
report. For now the carried policy must be GradedThresholdSweeper.
Normalize the original polynomial once with its ordinary properties;
run Horner separately per output. If its bound exceeds the target,
retry just that output using the original polynomial normalized under
a GradedSweeper with the same hard degree cap. Lazily cache the retry
normalization for other offending outputs. At most two evaluations per
output. Failure reports the output and attempted certified radii and
throws before affine transport, rather than silently relaxing the target.
No claim that degree-only evaluation necessarily meets the budget.

The existing ordinary compose adds pm(outer.error()) after Horner;
that operation can sweep again (the logged scalar-error can exceed
outer-error + horner-error). In the experimental path instead charge
the independent outer radius directly to the accepted model's scalar
error via validated FloatError addition. This avoids changing the
certified polynomial after testing its budget. Restore the original
carried properties without simplification. Reuse the unchanged symbolic
segment certification, gradient and affine transport exactly once after
all outputs pass, and absorb the resulting scalar errors once. The
ordinary no-controller path remains unchanged. Detailed scalar samples
report the accepted Horner bound; the report records rejected attempts
separately. FMA workload includes retries. The target is not a bound
on the outer scalar remainder, transported affine remainder or global
trajectory error. No QR/mapped-output or symbolic-outer overload.

DP/MP dyadic regression exercises baseline acceptance for one output,
optional removal recovered by a retry for another, a nonzero independent
outer radius, a transported input generator, retained degree and carried
policy, and explicit failure when the mandatory degree tail exceeds the
budget. No dependency gitlinks updated. Integration wiring requires the
new Function revision and is deferred while dependency updates are frozen.
Compilation and CI are pending.


### Calibrated intermediate retry, 2026-12-08

The endpoint-only Integration experiments motivate a less aggressive
retry than the degree-only policy in baa7555. Try one intermediate
positive graded threshold tau1 = tau0 * (B/e0) / 2, using native
precision bounds and the lower endpoint as a proposed threshold,
where B is the physical target and e0 the initial Horner radius.
Skip this candidate if either radius/threshold is unsuitable, or
if the candidate is not finite and strictly between zero and tau0.
This is a cost heuristic, not a certificate or a monotonicity
assumption. Re-normalize a copy of the immutable carried polynomial
under the candidate policy and test the actual Horner radius.
Only if still over budget use the existing lazy degree-only fallback.
At most three evaluations per output. Never change the hard degree
cap, target or independent error transport. Restore the original
properties structurally after acceptance, as before. No cross-step
state or global accuracy setting yet. Parallel report vectors record
actual per-attempt threshold and term count as well as certified
radius. Keep ordinary composition unchanged.

The DP/MP dyadic tests distinguish baseline acceptance, positive
intermediate acceptance, degree-only recovery of a small quadratic
term still removed by the calibrated policy, and mandatory tail
failure after both retries. Verify sampled analytic enclosures and
the accepted term counts. No dependency gitlinks updated in Function;
Integration must pin this revision and extend benchmark telemetry.
Compilation and CI pending; the user performs apply-format.


### Stateless suggested initial threshold, 2026-12-08

Integration's extended campaign motivates an optional per-output starting
threshold. Function remains stateless: compose_with_budget accepts an
optional vector of native precision thresholds, empty or one per output.
Zero selects the ordinary start, positive values are capped at the
carried threshold; invalid size, negative/nonfinite or mismatched
precision is rejected. Normalize the immutable polynomial at the actual
starting threshold; construct ordinary normalization lazily and share it
across ordinary starts. If the suggested start fails, calibrate from its
actual threshold and bound, then use the same degree-only fallback.
At most three evaluations, independent outer error and affine transport
unchanged. Report suggested_start alongside existing attempt records.
No stored history in Function, no dependency updates, and the empty
suggestion path retains the previous algorithm. DP/MP tests cover direct
suggestion success, equality with the same accepted prior threshold,
cap, invalid suggestions and retry from a failed suggestion. CI pending.


### Unified graded policy compatibility, 2026-12-08

Function f02353e pins Geometry 5b71349 and therefore Algebra ea220a6
(the stateless GradedPolicySweeper). Work from the formatted Function
revision bf4c3d4. Recognize the new type's hard degree cap in the
DP multiplication cutoff and share the early-tail charge with the
ordinary budget only in ErrorBudget mode. For degree-only and threshold
modes keep the existing tail-addition and sweep order. The legacy types
and paths remain available. Analytic series order recognizes unified
DegreeOnly as equivalent to GradedSweeper; other unified modes retain
legacy defaults. Do not interpret a per-sweep budget as a tolerance.
Physical compose_with_budget accepts the unified Threshold mode only,
uses the matching type for calibrated and degree-only trials and
restores original properties after certification. No changes to the
prediction heuristic, affine transport or retry bounds. Existing DP/MP
symbolic budget scenarios run for both types; DP product oracle tests
compare both types, early cutoff on/off, and budget exhaustion.
No further gitlink changes. CI pending. Integration has not migrated.


### Coordinated allocation prerequisite: componentwise Horner budgets, 2026-12-08

Integration activity 8 needs independent physical-output composition
allowances after accounting for the certified local outer radii. Extend
compose_with_budget with a vector of native Horner targets, one per output;
validate the whole vector before evaluation. The existing scalar overload
remains and repeats its target for every output. Each output uses its own
target for the same baseline/predicted, calibrated and degree-only trials.
Report ordering, threshold caps, degree caps, error charging, certified
transport and failure semantics are unchanged. Function does not choose
budgets or keep trajectory history; Integration will allocate and certify
local+Horner allowances separately from transported history. The target
still excludes the independent outer error. Extend the existing DP/MP,
legacy/unified tests with repeated and unequal targets and invalid vectors.
No dependency update. CI and user formatting pending.

### Activity 10: consume immutable sweeping capabilities, 2026-12-09

Function 4de6d29 pins Geometry e51de03 and thus formatted Algebra
20787ff. Replace concrete policy recognition in the DP multiplication
cutoff, shared early-tail charging, Taylor model tolerance and analytic
series composition, and symbolic Horner threshold trials. Use the hard
cap, budgeted early-tail operation, distinct legacy series hints, and
immutable same-family trial factories respectively. Preserve early-tail
and ordinary diagnostic ordering, the original properties, baseline
normalization cache, independently certified trial acceptance, and the
three-evaluation limit. Do not equate ordinary threshold or degree cap
with legacy analytic-series hints. Add a tolerance regression for
legacy and unified graded modes, budget modes and affine. Existing DP
product oracle and DP/MP composition-budget tests retain the family and
numerical equivalence checks. No change to numerical defaults or
trajectory policy. No further dependency changes; CI pending.

This completes the migration of the previously identified Taylor
sweeper consumers, not the entire Function work block. Before user
formatting and propagation to Integration, establish the stateless
physical-coordinate composition evidence and reusable parameter-map
transformation primitives specified in the Integration dependency-
ordered roadmap. No Integration controller state belongs here.

### Activity 10: shadowing correction, 2026-12-09

The macOS build of 7cf6df8 rejected the new outer `threshold` local
because the Horner trial lambda parameters and calibrated candidate
use the same name. Rename only the outer optional capability and its
two uses to `threshold_capability`. No changes to proposal arithmetic,
acceptance, tests, or dependency pins. CI to be rechecked.

### Activity 10: stateless affine physical-output composition evidence, 2026-12-09

The existing compose_linear_image operation transports the complete
remainder and reduces in mapped coordinates, but does not retain the
fresh scalar certificate. Integration additionally translates by its
frame centre. Introduce compose_affine_with_budget as an opt-in
certified operation, reusing the existing graded-threshold Horner
trials and validated nonlinear transport. Validate targets, suggestions,
output matrix and offset before evaluation. Local targets are indexed
by local outer rows; physical evidence is indexed by mapped outputs.
Keep the combined outward-rounded local/Horner scalar error box as a
separate correlated mapped remainder. Map the exact stored polynomial
and add the offset using validated Taylor arithmetic. Report separate
mapped local and Horner bounds, the mapped combined scalar enclosure,
physical output arithmetic and its outward sum with the combined
scalar enclosure. These separate diagnostic bounds are not assumed
additive. Report transported history independently, including its
geometric arithmetic. The certificate concerns fresh scalar errors;
assembly and generator reduction are enclosure inflation rather than
a trajectory accuracy claim. Do not box inherited generators before
physical transport. Apply the requested physical generator budget
only to the final result. Physical acceptance and allocation belong
to Integration; Function reports evidence and retains no trajectory
state. Existing compose/compose_linear_image paths and their numerical
behavior are unchanged. DP/MP regression covers exact mapped errors,
cancellation of transported history, translation roundoff missed by
an |A|e-only check, invalid map and output policy. CI pending.

### Activity 10: separate fresh conditioning transport, 2026-12-09

Function e39837e implements common parameter-domain changes. Format
is deliberately deferred at the user's request; Ubuntu, macOS, Coverage
and Sanitizers passed, Windows was still running when inspected.
External conditioning currently pads carried symbolic flow arguments
and combines their scalar errors with the inherited remainder. The
controller will need an explicit distinction: fixed clock/parameter
uncertainty is inherited, whereas new chart arithmetic may be charged
to the current candidate. Function must not infer that provenance.

Generalize the physical composition certificate, retaining the affine
report name as an alias. compose_conditioned_with_budget accepts an
additional independent fresh input remainder, not already included in
the inner model. The same optional contribution is supported by affine
composition. Certify the hull of p, p+h and p+h+f, including the
intermediate point even if opposing offsets cancel. For the old and
fresh increments use the same validated gradient enclosure and point
linear part, bounding the nonlinear residuals separately. Both
increments use the full segment domain, including interactions. Map
the fresh contribution into physical outputs, report its absolute
coordinate radius separately, add it exactly once to the fresh
physical total and retain its correlation in the result. The ordinary
certified path applies no artificial identity matrix or translation.
Inherited uncertainty is not part of this acceptance budget. The
caller must allocate independent errors correctly, and the report is
not a global error guarantee. Existing ordinary and affine composition
without additional input retain their existing mathematical contract.
DP/MP tests cover exact cancellation, independent fresh charge,
nonlinear interaction, intermediate domain failure and mismatched input
dimensions. No dependency changes. CI pending; formatting deferred.

### Activity 10: optional physical offset guard, 2026-12-09

The Sanitizers run on 151aecd detected undefined behavior in
check_conditioned_composition_budget: the ordinary physical certificate
has a null offset, and the compound logical condition evaluated the
Ariadne numeric comparison on that null vector. Use a separate pointer
guard before the numeric comparison, avoiding dependence on overloaded
logical operators for short-circuit evaluation. Keep the nonzero-offset
arithmetic, all existing tests (including the ordinary conditioned
regression that exposed this defect), and dependency pins unchanged.
Functional CI must be checked again; formatting remains deferred.


## 2026-12-28 — Integration G4a: capture a local FMA remainder transfer

Integration's F6a compatibility baseline and its exact Function pin are
functionally green (18/18 checks each). Begin the coordinated G4 evidence
work in Function, without changing its dependencies or advancing the
Integration gitlink. The previous auxiliary preparation experiment is not
activated. Record one local FMA transfer during the existing point-coefficient
Taylor operation, after coefficient rounding, aggregation, early truncation
and sweeping but before propagating the two multiplicand radii. Let the
exact stored seed radius be z, the pre-propagation radius be b, and the
upward coefficient masses be X and Y. The kernel has added nonnegative
coefficient charges to z, so outward subtraction C = up(b-z) bounds the
fixed polynomial discrepancy. For the SAME three operand polynomials and
recorded result polynomial, new radii e_z, e_x, e_y are enclosed by
up(e_z+C), then the existing cross and linear propagation kernel with
charges e_x*e_y and X*e_y+Y*e_x. This is a conservative certificate, not a
claim of bitwise equality with the result of a fresh sweep. No subtraction
of a rounded propagated input-error estimate from the final remainder.

Only capture for the audited absolute/degree built-in sweep policies, at
matching native precision, with finite ordered evidence and nonaliased
operands. A budgeted, relative, foreign or invalid operation is recorded as
unsupported; a future owning trace must refuse to replay such an operation.
No claim that all Horner operations or range-selected analytic approximations
are covered. Retain the opt-in evidence separately from telemetry; no second
polynomial evaluation or sweep. Ordinary propagation and replay use the same
error arithmetic. DP and MP128 tests compare the recorded/nonrecorded result,
unswept and degree-truncated FMA replay with changed seed and input radii,
analytic corner perturbations, budget rejection and MP precision rejection.
No local build, timings, or production integrator activation. Further work:
complete the owning trace and identity/operation guards, integrate with native
composition and physical normalization, and qualify recording overhead and
replay quality before Integration adoption. CI pending.


## 2026-12-29 — Integration G4a: additive remainder transfers

Continue operation-level evidence during the mandatory native Taylor
calculation. Multivariate Horner evaluation uses model sums and products;
FMA evidence alone cannot cover the full evaluation. Sum and difference now
share their existing remainder/sweep completion and optional local capture.
Let S be the actual upward-rounded input-radius sum added by that kernel and
B the radius after coefficient roundoff and sweeping. Under the audited
additive-charge contract, up(B-S) bounds the fixed polynomial discrepancy.
Replay of the same operand and result polynomials adds the new input-radius
sum to that certified charge. Ordinary summation order and sweep unchanged.
Reuse the same fixed-charge extraction and finite native-radius checks for
FMA and the additive operation; reuse the same narrow sweeper guard and
require matching operand precision for FMA too. Unsupported operations leave
explicit null records. No owning trace or claim of replay coverage of all
Horner operations yet. DP/MP128 regression covers both signs, exact and
truncated polynomial fixtures, changed radii, independent point enclosures,
unchanged ordinary result, unsupported budget policy and incompatible or
invalid evidence. No new dependency, workflow, benchmark execution or
Integration activation. At entry the prior increment's corrected tip had
16/18 green functional checks, two Windows Debug checks pending, no known
failures. New increment qualification pending. Temporary measurement
instrumentation will be removed at the end of the campaign; retain only the
certified production evidence and required numerical mechanisms. No separate
instrumentation refactoring phase is introduced.


## 2026-12-29 — Integration G4a: scalar shift and scale remainder transfers

Record the fixed scalar coefficient operation used by native Taylor
normalization and scalar accumulation. For a fixed scalar enclosure the
radius before coefficient arithmetic is the original radius (shift) or
its upward product with the scalar magnitude (scale). The existing
fixed-charge extraction bounds the subsequent coefficient roundoff and
uncertainty of that fixed scalar acting on the polynomial. Reuse applies
the stored native magnitude to the replacement radius and adds this charge.
The ordinary coefficient operations run once, with unchanged rounding
and no extra sweep; zero shifts and identity scales are recorded too.
A changed scalar enclosure or changed polynomial is outside this contract.
Physical singleton axes and the outer remainder still require explicit
handling by the owning composition trace. This local evidence does not
establish operation dependencies or enable full composition replay.
DP/MP128 regressions exercise signed/zero scales, zero shifts, interval
scalar uncertainty, analytic point enclosures, unchanged ordinary output,
precision rejection and the nondegenerate normalization path. No dependency
or workflow change, local compilation or benchmark execution. Prior additive
increment CI at entry: one successful check, seventeen pending, no failure.
Qualification of the new increment pending. Temporary diagnostic cleanup
remains deferred until campaign end.


## 2026-12-29 — Integration G4b: dependency-ordered radius trace

Begin the composition-level evidence infrastructure with one native-precision
ordered tape owning the scalar, additive and FMA transfer records. Independent
input radii and immutable constant seeds have explicit slots. Each operation
references only already-existing slots, allowing repeated uses of one input
and intermediate result without independent arithmetic or a second polynomial
evaluation. Replay invokes the same local certified transfer kernels; it
rejects missing evidence, incompatible precision, invalid input count or
output, and nonfinite results, with no partial result. DP/MP128 regression
links actual recorded shift, product and sum evidence from one native
calculation, compares changed-radius replay against fresh ordinary results
for exact dyadic fixtures, and exercises shared dependencies, invalid slot,
missing record and precision rejection. The test explicitly binds slots to
its known evaluation; automatic dependency capture during the existing Horner
composition, ownership of the fixed polynomials and chart, singleton axes,
outer remainder and complete guarded model replay remain outstanding. This
tape alone is not a public composition certificate. No duplicated Horner
kernel, integrator activation, dependency or workflow changes. No local
compilation or benchmark execution. Additive increment qualified (18/18);
scalar increment at entry 8/18 successful, ten pending, no known failure.
New increment qualification pending. Retain the existing G4 handoff gate
and defer temporary diagnostic removal until campaign end.


## 2026-12-29 — Dependency capture in native normalized Horner evaluation

Use the existing generic multivariate Horner evaluator with temporary
registers pairing each ordinary native Taylor model with its remainder
slot. Copies preserve dependencies and coefficient assignment introduces
a fixed constant slot. Model addition, model multiplication and scalar
multiplication each invoke the original operator once, then bind the
corresponding local certificate to the actual operands. The initial typed
zero is taken from the ordinary input vector. Missing or unexpected local
records produce an unsupported step, not a guessed dependency. No new
Horner algorithm or persistent field in TaylorModel. The internal result
owns the evaluated polynomial and its radius trace, but not yet the fixed
input polynomials or chart. Physical normalization, outer remainder,
compatibility and owning composition replay are still outstanding. The
ordinary composition API is unchanged. DP/MP128 regression compares
ordinary and traced multivariate evaluation, replacement radii, shared
register dependencies, the zero-polynomial branch and unsupported budget
policy. No dependency/workflow changes, local compilation or timings.
This functionality is a general Function capability, not an integration
algorithm. Qualification pending; temporary measurement diagnostics will
be removed at campaign end while retaining required certified evidence.


## 2026-12-29 — Owning normalized composition evidence

Bind the existing traced Horner evaluation to private copies of its fixed
native outer and inner models, normalized unit chart and selected bounding
contract. Capture performs the checked composition once. Replay accepts
replacement native radii only, reconstructs the inner domain certificate
with the common normalized checks, and invokes the recorded radius trace.
The ordinary outer-error addition is shared with the existing composition
path, retaining rounding and representation behavior even if that radius
changes. A failed containment check or missing certificate returns no
replay result; an unsupported trace still has its ordinary captured result.
This initial owning capability deliberately excludes structural zero-arity
composition, physical normalization and symbolic generator transport. Its
input snapshots and repeated range checks must be assessed for overhead in
qualification; no performance claim yet. DP/MP128 regression covers
ownership, changed inner and outer radii, point enclosures, original result,
invalid dimension, containment and precision, and unsupported budget policy.
Rename taylor_composition_diagnostics.hpp to taylor_composition_evidence.hpp,
including the guard, header and current Function includes. Temporary telemetry
remains until campaign end; the Integration profiling include will be migrated
when its pinned Function dependency advances. No downstream changes now.
No local compilation or benchmarks. G4b/G4c remain open for the physical and
symbolic composition boundary and complete guarded replay; CI pending.


## 2026-12-29 — Physical normalization in composition evidence

Extend the existing owning normalized composition evidence rather than
introducing a second composition or replay algorithm. Share bounding-method
selection with the normalized domain check and certify native physical
inner ranges against the exact DP outer chart via dyadic comparisons.
Capture each ordinary affine unscale once, attaching its actual ordered
scalar transfers to a local radius trace. A singleton axis maps to a fixed
zero only after its physical containment has been established. Replay
checks the original physical chart for replacement radii, propagates them
through the normalization traces, then uses the existing Horner trace and
outer remainder completion. Do not reapply the normalized unit-box test
when outward rounding of an already certified physical argument widens its
normalized enclosure. DP/MP128 regressions cover a nonunit chart, a
singleton coordinate, changed radii, analytic corner checks, failure of
physical containment, wrong chart dimension and a non-dyadic inverse
radius at the exact physical boundary. The class name and native ordinary
composition entry points are unchanged. Physical vector composition and
symbolic generator transport integration, supported-operation coverage,
performance qualification and the Function handoff remain outstanding.
No local compilation or measurements, dependency or workflow changes.
At entry previous CI 15/18 green, three pending, no known failure.
Temporary diagnostic removal remains deferred to campaign end.


## 2026-12-29 — Shared vector composition evidence

Generalize the owning composition capability to a native output vector.
The scalar interface delegates to the same implementation; there is one
common domain check and one recorded physical normalization per input,
followed by one ordinary Horner evaluation and remainder trace per output.
Replay validates all native replacement radii, rechecks the common chart,
propagates normalization radii once and returns all output models or no
result. No separate scalar/vector arithmetic or repeated normalization.
Retain ordinary outer-remainder completion and exact DP domain semantics.
DP/MP128 regressions compare each output to native ordinary substitution
for normalized and physical charts, exercise distinct output radii,
wrong radius count, incompatible precision, containment failure and an
unsupported operation in one output preventing a partial vector result.
Structural zero-arity and empty output evidence remain explicitly
unsupported. Symbolic transport adoption and final qualification are
still outstanding; no claim of performance improvement. No changes to
ordinary composition API, dependencies or workflows, no local builds or
benchmark execution. Entry parent CI: eleven successful, seven pending,
no known failures. New increment qualification pending.


## 2026-12-29 — G4d qualification of rounded physical replay

Qualify the existing capture/replay contract on native DP53 and MP128
coefficients from outward enclosures of 1/3 and 1/5, a physical chart with
inverse radius 1/3, and a nonlinear two-input polynomial. Exercise every
admitted sweeper class (including both nonbudget GradedPolicy modes) with
one representative scenario. Check the original ordinary result, fixed
polynomial identity and analytic interior perturbation enclosures with
changed input radii, rather than requiring identical rounded radii to
fresh composition. Reject out-of-chart replacements and verify successful
repeat replay; relative sweeping must retain the ordinary result but
reject replay. Existing dyadic corner, budget rejection, singleton,
zero-polynomial and precision regressions remain intact. No new algorithm
or production API, no workflow or dependency modifications. This completes
the planned Function-side functional qualification additions, subject to
CI on the resulting tip; performance/activation remain downstream.
