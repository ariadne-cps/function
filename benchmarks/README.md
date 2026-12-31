# Taylor/Bernstein model range benchmark (F1)

Build the standalone Function project in Release, then run:

    cmake --build build --target benchmark_taylor_bernstein_range
    build/benchmarks/benchmark_taylor_bernstein_range --warmups 1 --summary median,min,max

Report the commit, host/CPU, compiler and build flags with the output.
The benchmark is DP validated, with 7 samples of 8 operations each.
The four workloads are a synthetic polynomial barrier B (degree 8),
a tanh barrier B, and their independently constructed residual functions
R = Lie + B for the field (y,-x/2). No Taylor value remainder is
differentiated. These are not measurements of the Barr3 fixture.

Sweep grades 2,4,6,8 on a fixed anisotropic physical box and one
asymmetric exact subbox. Model construction on the full box is timed
separately. For the subbox, native/prepared excludes restriction,
whereas native/restrict+range includes it; use the latter for fair
end-to-end comparison to Bernstein (which includes coordinate mapping,
basis conversion and any subdivision, with no precomputed control
coefficients). Depth 0,2,4 counts binary splits per path. The
Taylor+Bernstein/2 row includes both operations and their intersection.
direct/apply is the independent interval baseline on the same box.
No assumption is made that the Bernstein hull is narrower than native.

Report actual polynomial degree, sparse term count and uniform error
for the full and restricted Taylor models separately from interval
endpoints, widths and timing statistics. Display conversion to double
is not part of certification or the timed region. Diagnostic point
intervals must overlap each bound; this is a necessary sanity check,
not a proof of containment. Subdivision nesting is checked using native
Bounds. Timings are microseconds per call, not solver-level performance.

Run performance benchmarks locally in Release; they are not executed
by GitHub Actions. Record host/compiler/build configuration with the
measurements.

# Approximation accuracy versus Bernstein range cost

Build and run the separate DP benchmark:

    cmake --build build --target benchmark_approximation_bernstein_range
    build/benchmarks/benchmark_approximation_bernstein_range --warmups 1 --summary median,min,max

This is a one-variable experiment on tanh (r=1/2 and 1), exp (r=1)
and cos (r=2), with physical x=r*t, t in [-1,1]. It uses the actual
ValidatedBoundsTaylorModelDP and its range(..., BoundingMethod::Bernstein) API; Chebyshev and
Bernstein paths use the existing native Algebra polynomials with an
explicit uniform remainder, NOT yet full Function models. Repeat on the
completed model classes and extend to coupled multivariate workloads.

Five routes: certified Taylor in monomial form; the same Chebyshev-root
interpolant stored in Chebyshev, monomial or Bernstein form; classical
Bernstein sampling as an independent algorithmic baseline (not a claim
of optimal Bernstein approximation). The three fixed-degree-8
interpolant controls isolate representation differences. All five
routes also search independently for absolute accuracy 2^-4, 2^-8,
2^-12. The degree grids are 2,4,6,8,12,16,24,32 for Taylor/interpolation
and 2,4,8,16,32,64,128 for sampling. First success on the grid, not
minimum degree or minimum wall time; report budget misses explicitly.

Accuracy = outward sum of the uniform approximation remainder and a
bound on coefficient uncertainty relative to the midpoint polynomial:
sum of coefficient radii for centered monomial/Chebyshev modes, maximum
radius for Bernstein (partition of unity). Coefficient intervals
are already included in the hull; add the approximation remainder
exactly once, not the accuracy bound. Record native and prepared
accuracy separately: native-only means the native accuracy target is
met but this conversion's conservative midpoint-error certificate
does not meet it. This is not a failure of enclosure validity.
No sample-based uniform-error claim. Chebyshev interpolation uses
outward interval DCT at exact Chebyshev roots and the Lagrange node
product bound 2^-n times the existing derivative/radius certificate.
Classical Bernstein sampling uses the binomial variance bound and the
normalized second derivative. Both use the same validated scalar
function and derivative recurrences.

Seven samples per operation. Search includes all failed degree attempts
and the selected construction; build/selected is independently timed.
Prepare/full includes centered-to-unit composition and basis conversion,
or Chebyshev-to-monomial plus those costs. Native Bernstein needs no
full-domain conversion. Cold/full/0, cold/full/2 and cold/subbox/2
include conversion as necessary; the subbox is t in [-1/2,1/2].
Prepared/full/0 and /2 reuse the control net, adding the remainder once.
Depth is binary midpoint splits, with child hull intersected with
parent. Native Bernstein subbox uses affine restriction.
Report degree, coefficient count, remainder, accuracy, control count
and three range endpoints, with independent scalar overlap and
subdivision nesting diagnostics. Full and subbox results are component
enclosures, not certified extremum-optimal intervals. Do not confuse
uniform representation accuracy with final range width.

The final table projects costs from stage medians (microseconds):
build+one cold query, search+one cold query, search+16 cold queries,
search+prepare+16 prepared queries, all at depth 2. These are arithmetic
projections, not independent end-to-end timings, and only the repeated
same-box scenario can reuse the prepared net. The search cost already
includes selected construction. Misses have no projected successful
query cost. Run this benchmark locally in Release and record the
host/compiler/build configuration. No workflow or commit-message
marker triggers benchmark execution.

## Coupled multivariate model composition

The same executable also compares the explicit Taylor and Chebyshev
dispatch on actual normalized ValidatedBoundsTaylorModelDP objects with
two and four variables. The common input is the sum over adjacent
coordinate pairs of (x+y)/8 + xy/8 on [-1,1]^d, with an added uniform
uncertainty of 1/32. Both methods construct softplus(tanh(input)) with
the same approximation degree and GradedSweeper limit (2,4,6,8) and
certificate depth 4. Input construction is outside the timing; both
nonlinear stages are charged to compose/tanh+softplus. Native range and
Bernstein range at depth 2 are timed separately on the resulting model.
Report actual degree, sparse term count, input/intermediate/final
uniform remainders and the two certified widths. The bounds-valued
coefficient uncertainty is already part of the model, so the uniform
remainder alone is not a bound on error relative to midpoint coefficients.
The deterministic diagonal and alternating-sign point checks compare
with independent interval evaluation including input uncertainty; they
are diagnostic, not a proof on the box. This is a fixed-degree comparison
of algorithms on the same Taylor representation, not a comparison of
native Chebyshev/Bernstein Function model classes or an equal-error search.

# Native Taylor/Chebyshev model child restriction (F4)

Build in Release and run locally, not in GitHub Actions:

    cmake --build build --target benchmark_native_model_restriction
    build/benchmarks/benchmark_native_model_restriction --warmups 1 --summary median,min,max

The fixed-degree campaign crosses actual Bounds-valued Taylor and
Chebyshev Function patches, DP and MP128, with explicit Taylor and
Chebyshev approximation methods. It compares tanh and exp of the same
coupled physical expression, sum of (x+y+xy)/8 over adjacent pairs,
in dimensions 2 and 4, with degrees/graded sweep limits 2, 4 and 6.
The parent alternates [-1,1] and [-1/2,3/2]; the child replaces the first
axis by [-1,0]. Certificate depth is 4. Both construction routes use
the same physical expression, not a rescaled different function.
The selected approximation method and stored basis are independent
of native or Bernstein (depth 2) bounding.

Report parent build, child restriction and child reconstruction
separately, plus native and Bernstein range calls for each result
(96 configurations, 864 timing rows, seven samples per operation).
Restriction and reconstruction can produce different degrees,
remainders, coefficient uncertainties and widths. The midpoint
error is an outward sum of the uniform remainder and the coefficient
radii in the native unit-box representation; it is not added to the
range again. Record actual degree, term count, remainder, midpoint
error and both range widths/endpoints. The independent physical
point diagnostics run outside timing and check overlap, not a proof
of uniform accuracy. Quality and certificate comparisons are needed
before interpreting timings as equivalent-work comparisons.

This is the initial fixed-degree F4 campaign; equal-certified-error
search, Interval coefficient storage and independent derivative-model
benchmarks are separate qualification work. No benchmark execution
step is added to CI. Record SHA, executable hash, host, CPU, compiler
and build flags with the measurements.

# Native model restriction at equal certified accuracy (F4)

    cmake --build build --target benchmark_native_model_accuracy
    build/benchmarks/benchmark_native_model_accuracy --warmups 1 --summary median,min,max

Same physical workloads and backends as the fixed-grade experiment.
Cross four absolute midpoint-error budgets 2^-4, 2^-8, 2^-12, 2^-16
with the same 32 workload/backend/method combinations (128 total).
Select the first successful grade in 2,4,6,8,10, independently for parent
and rebuilt child, with the same graded sweeping and certificate depth.
Budget comparisons use the outward native certificate and native precision,
not formatted doubles. This is a finite grid and not a minimum-degree or
minimum-time search; report misses and last attempted error explicitly.
A restricted child is eligible only if a parent has met its own budget
and the actual child certificate also meets the budget. A parent miss
does not prevent an independent child rebuild search.
Time complete search (including all failed attempts), selected construction,
restriction plus certificate check, and native/Bernstein range queries
for successful routes. Report requested/actual grade, attempts and quality.
For a previously available parent, compare restriction+check to child search;
for a fresh parent include parent search; selected build and search are
alternative costs, not additive. Multiple query costs may be projected
from stage medians, not presented as measured end-to-end timings.
Grade 10 is an initial finite cap to limit high-dimensional Bernstein cost.
No workflow changes; execution and build qualification of this target
are local. Preserve the fixed-grade executable for reproducibility.

# Independent approximation and sweeping degree control (F4)

    cmake --build build --target benchmark_native_model_degree_control
    build/benchmarks/benchmark_native_model_degree_control --warmups 1 --summary median,min,max

Diagnose the tanh/d4 budget misses of the equal-accuracy campaign without
changing the mathematical workload or the exact parent/child boxes.
Use Bounds DP Taylor/Chebyshev storage and both explicit approximation
methods. DP is a targeted diagnostic: the preceding campaign showed
identical first-hit grades and budget outcomes in DP and MP128, not a
general equivalence of precision. Cross the independent outer degree
and model sweep grade on {6,8,10,12,14} (200 configurations, seven samples
each), retaining certificate depth 4 and Native input bounding. Report
the actual stored degree and terms, input range and error, independently
recomputed scalar analytic certificate, final remainder and coefficient
radii, total midpoint certificate, three budget flags and native bounds.
The scalar analytic certificate is not an additive decomposition of the
final error; differences may involve composition, sweeping, interval
coefficient propagation and conservative certificates. Compare rows at
fixed outer degree and varying sweep grade, and vice versa. The timed
stage is the complete public approximation call on the prepared argument
(including input bounding and composition), not argument construction.
Recomputation of the scalar certificate and independent point checks are
outside timing. Do not compute output Bernstein bounds in this targeted
diagnostic; their high-degree cost would obscure the question. Preserve
the prior fixed-grade and equal-budget benchmark routes. Local Release
only; no workflow changes or CI measurements.

# Selectable input bounding before native model approximation (F4)

    cmake --build build --target benchmark_native_model_input_bounding
    build/benchmarks/benchmark_native_model_input_bounding --warmups 1 --summary median,min,max

Extend the independent-degree tanh/d4 diagnostic with seven input
bounding choices: ordinary range (historical label Native), Bernstein
depth 0 and 2, Taylor, Chebyshev, Taylor intersected with Chebyshev, and
all three intersected with Bernstein depth 2. Retain the original three
rows per prepared input for comparison with the earlier campaign.
Retain exactly the same parent/child, Bounds DP bases, approximation
methods, outer/sweep grades {6,8,10,12,14}, and certificate depth 4.
The exact mathematical input ranges [-1/4,1] and [-1/4,11/16] follow
from the nonnegative factors (1+x)(1+y); both extrema are attained.
Check every certified input range contains these exact endpoints.
The analytic oracle is used only for validation and comparison of
scalar certificates, never supplied to replace the certified
input range in model construction. Use the same normalized model
range dispatch as the public approximate call.

Time 140 independent input-bound operations and 1400 complete public
approximation calls (1540 rows, seven samples per row). The latter
already include input bounding: do not add the independent bound
time again. Output quality includes input and exact ranges, scalar
analytic bounds for both, actual degree/terms, final midpoint
certificate, budget flags and Native output range. Do not query
Bernstein on the output. Compare the seven selections at fixed degrees
and base/method, including the cost of cross-basis bounding and the
explicit intersections, and feasibility. This is a targeted input-range
diagnostic, not a complete benchmark of all possible policies or of
high-degree output bounding. Scalar analytic
bounds are separate certificates, not an additive error decomposition.
Local Release measurements only; no new CI execution or upload.

# Native model composition and product kernel profile (F4)

    cmake --build build --target benchmark_native_model_kernel_profile
    build/benchmarks/benchmark_native_model_kernel_profile --warmups 1 --summary median,min,max 2>&1 | tee native_model_kernel_profile.log

Use local Release builds. The coupled parent tanh workload in dimensions
2 and 4, Bounds DP storage in Taylor/Chebyshev, grades 4,8,12,14 and
Bernstein/0 input bounds give 16 configurations. Use the same scalar
Chebyshev interpolation and certified Clenshaw implementation as public
approximation, comparing separate input bound, scalar interpolation,
composition with a prepared source and full approximation. Require
structural equality of separated and full results and independent point
overlap. The full time already includes bounding and scalar construction.

Use the actual resulting dense model and its sparse inner argument to
measure native model products in both operand orders and addition.
These are representative microbenchmarks, not instrumented intermediate
Clenshaw steps; do not infer exact percentages of the complete composition
from them. For the Chebyshev backend also measure raw native polynomial
product, error propagation and sweeping of a prebuilt unswept product.
Prepare a fresh copy outside each timed sweep and verify structural
equality with the normal certified model product. Report raw and swept
degrees and term counts, errors and inner range; Taylor raw entries are
not applicable. The raw stages omit other model lifecycle overhead and
are not asserted to sum to the complete product time. 136 timing rows,
seven samples per row, 16 quality rows. No production changes or CI
execution of benchmarks.

All Function benchmark entry points disable Logger multiline wrapping:
keep full table rows in redirected output irrespective of terminal width.
Logging currently writes to stderr; capture both streams with
`2>&1 | tee <log>` and enable shell pipefail. A terminal may still visually
wrap a wide row, but the file retains its original line boundaries.

# Independent certified physical derivative models (F4)

    cmake --build build --target benchmark_native_model_derivative
    build/benchmarks/benchmark_native_model_derivative --warmups 1 --summary median,min,max 2>&1 | tee native_model_derivative.log

Use the exact coupled physical argument from the preceding campaigns,
dimensions 2/4, parent and child with first coordinate [-1,0].
For exp(u) and sin(u), independently approximate the known outer
derivative exp(u) or cos(u), then multiply by the checked physical
derivative of the exact inner polynomial. In particular the child
uses radius 1/2, not radius 1. The value model is separately constructed
and never differentiated to certify the derivative of an unknown
uniform remainder. This initial benchmark uses supported analytic
outer derivative operators; tanh is not part of this workload.
Cross Bounds Taylor/Chebyshev DP/MP128 and both explicit approximation
methods, with Bernstein/0 input bounding, certificate depth 4.
Use the same finite first-hit grade grid 2,4,6,8,10 and selection
helper as the earlier equal-budget benchmark. Independently search
each value and derivative route for midpoint-error budgets
2^-8, 2^-12, 2^-16 in native precision. The matching numerical
targets are not a requirement that both routes select the same grade.
Report 192 configurations, 384 selection rows and 384 to 768
timing rows, seven samples per row. Include argument construction,
physical derivative factor (for derivative route), approximation,
composition, sweeping and budget check in search time. Time selected
build separately, not as an additional cost to search. Report
misses at the finite cap, requested and actual grade, attempts,
terms, remainder, total midpoint error and native range for hits.
Independent analytic point overlap at three physical points is
diagnostic only; use the existing certified model arithmetic and
midpoint error for uniform budget decisions. No output Bernstein
query, no CI execution or production changes. Local Release only.

# Interval coefficient counterpart of the independent derivative campaign (F4)

    cmake --build build --target benchmark_native_model_derivative benchmark_native_model_derivative_interval
    build/benchmarks/benchmark_native_model_derivative --warmups 1 --summary median,min,max 2>&1 | tee native_model_derivative_bounds.log
    build/benchmarks/benchmark_native_model_derivative_interval --warmups 1 --summary median,min,max 2>&1 | tee native_model_derivative_interval.log

The Interval executable instantiates the very same campaign for
ValidatedIntervalTaylorModelDP/MP and ValidatedIntervalChebyshevModelDP/MP.
Keep the separate executable to limit per-translation-unit template
instantiation and preserve the original Bounds entry point. Identical
workload, box, storage/precision labels, approximation method, budget,
grade grid, stage definitions, diagnostic points and number of samples
allow direct matching; the coefficient family is identified by the
parameter header and the log filename. Use native outward conversion
of interval coefficients and evaluations into Bounds at their own
precision for diagnostics and midpoint certificates only. Model
operations themselves use their selected coefficient representation;
no DP narrowing or Bounds-model substitution. Do not equate exact
input polynomials with an exact final value/derivative model.

Each executable has 192 configurations, 384 selections and 384–768
timing rows. Compare native precision success, grade, error and time
for matching configurations; pair times only when both routes hit.
Use local Release builds and preferably interleave Bounds/Interval/
Interval/Bounds, recording checkout, both binary hashes and wall-clock.
No workflow changes, no CI execution of benchmarks.

# Post-optimization certified accuracy frontier (F4)

    cmake --build build --target benchmark_native_model_accuracy_frontier benchmark_native_model_accuracy_frontier_interval
    build/benchmarks/benchmark_native_model_accuracy_frontier --warmups 1 --summary median,min,max 2>&1 | tee native_model_accuracy_frontier_bounds.log
    build/benchmarks/benchmark_native_model_accuracy_frontier_interval --warmups 1 --summary median,min,max 2>&1 | tee native_model_accuracy_frontier_interval.log

Use the optimized native tensor product and the exact physical
tanh/exp coupled workloads from the earlier equal-budget benchmark,
d2/d4, parent/child, both approximation methods, both stored bases,
Bounds/Interval DP/MP128. Independently cross Native and Bernstein/0
input bounds with 12 outer/sweep pairs: the diagonal 2,4,6,8,10,12,14
and (6,10), (6,12), (8,12), (8,14), (10,12).
The original equal-budget executable remains available without a
change to its first-hit search, restriction or bounding semantics.

Measure complete construction including exact physical argument,
input bounding, approximation and sweeping, once per candidate
(seven samples). Compute midpoint certificates and native-precision
budget hit flags (2^-4, 2^-8, 2^-12, 2^-16) outside timing; record
remainder, coefficient radii, actual degree/terms, native range and
three independent physical-point checks. No output Bernstein query
or timed search in this diagnostic. Use candidate medians and exact
hit flags to derive ex-post minimum measured construction costs for
each budget, and nondominated candidates in time/error/term count.
Term count is a structural proxy, not measured memory. The envelope
is not the cost of an automatic strategy selector, restriction,
or a guarantee of optimality outside the grid. Compare fixed
candidate rows separately from comparisons at equal budget.
Each family has 1536 timing and 1536 quality rows. The coefficient
family is identified by the report header and filename. Compare
within a family first: Interval is required for future differential
inclusion integrators, not an interchangeable slower alternative to
Bounds for all semantics. Do not rank it out of the design on the
basis of these deterministic functions.

Use separate local Release executables, record checkout and binary
hashes, capture both streams and wall-clock. No CI benchmark execution
or workflow changes. No change to production defaults or precision.


# Native Taylor/Chebyshev/Bernstein model accuracy at equal certified error (F5b)

Build the standalone Function project in Release, then run:

    cmake --build build-release --target benchmark_native_model_accuracy --parallel
    set -o pipefail
    ./build-release/benchmarks/benchmark_native_model_accuracy --warmups 1 --summary median,min,max 2>&1 | tee native_model_accuracy.log

This is a local performance benchmark, not a CI measurement. Run all
precision/storage variants on the same host and Release configuration.
Record the checked-out SHA, executable hash, CPU/host, compiler and flags
with the log. Preserve stderr as well as stdout; Function Logging writes
to stderr and the benchmark disables terminal-width wrapping.

The campaign compares Bounds-valued Taylor, Chebyshev and native
Bernstein Function models at DP53, MP53 and MP128. MP53 is intentional:
it isolates the overhead of the multiprecision representation at the
same significand width as DP53. MP128 is a secondary higher-precision
comparison. For each workload and dimension, search independently for
the first successful grade in {2,4,6,8,10} at certified midpoint-error
budgets 2^-4, 2^-8, 2^-12 and 2^-16.

Workloads are tanh and exp of the same coupled physical expression,
in dimensions 2 and 4. The coupled input is a total-degree-two polynomial.
For outer grade n, the benchmark sets the model's graded-sweeper cap to
2*n for sparse Taylor/Chebyshev storage and d*n for dense Bernstein
storage in dimension d. The input has mathematical total degree two,
but the Bernstein tensor has multidegree (1,...,1) and its degree()
reports the sum d, not mathematical total degree. After composition the
tensor can have degree n on every axis. These representation-aware caps
prevent artificial truncation from being charged to approximation error.
The input representation degree is checked at runtime so a future
workload change cannot silently invalidate this budget. Each parent box is anisotropic; the child is
formed by restricting its first coordinate to [-1,0]. Report parent
construction/search, child reconstruction/search, and restriction plus
its certificate check separately. A restricted child is accepted only
when the parent and the restricted child both satisfy the same budget.
Misses remain explicit and are not timed as successful routes.

The midpoint certificate includes the uniform remainder and the
coefficient uncertainty relative to the midpoint polynomial. For
Taylor monomials and Chebyshev modes, the coefficient radii are summed
because each mode has magnitude at most one on the normalized box.
For Bernstein, the basis is a nonnegative partition of unity, so the
maximum control-coefficient radius bounds the complete coefficient
uncertainty; the dense control count includes zero controls. Do not
substitute a sparse nonzero count for Bernstein controls.

Native and Bernstein range calls are timed independently for successful
routes. Point checks are necessary diagnostics, not proofs of uniform
containment. The finite grade grid is not a minimum-degree or
minimum-time search. The benchmark reports misses and the last
certificate explicitly.

Seven samples are taken per operation. This executable reports
stage timings and quality, not a single end-to-end solver speedup.
Run only after the benchmark target has compiled successfully. Do not
add CI execution, result upload, or workflow-based timing: measurements
must be performed locally on the maintainer's stable machine.

For the measured results, limitations and independent method/basis/bounding
selection guidance, see [Choosing a validated polynomial model](../doc/polynomial_model_selection.md).

# Complementary mixed approximation/storage accuracy campaign (F6b)

The original executable defaults to the five already measured pairs.
Use its local `--mixed-only` selector to measure only the four missing
pairs (storage / approximation):

- Taylor / Bernstein
- Chebyshev / Bernstein
- Bernstein / Taylor
- Bernstein / Chebyshev

    cmake --build build-release --target benchmark_native_model_accuracy --parallel
    set -o pipefail
    ./build-release/benchmarks/benchmark_native_model_accuracy --mixed-only --warmups 1 --summary median,min,max 2>&1 | tee native_model_accuracy_mixed.log

The same construction, degree cap, certificate, finite grade grid,
workloads, dimensions, budgets, DP53/MP53/MP128 Bounds backends, native
input bounding defaults, range diagnostics and timing routes are reused.
Expect 192 workload/storage/approximation/precision/budget configurations
and 576 selection rows (parent, rebuild, restrict), regardless of misses.
The maximum number of timing rows is 2112; the actual count depends on
certified hits. The baseline invocation remains unchanged.

This is a complementary performance experiment, not a full timing
matrix of all explicit input bounding choices or the Interval coefficient
family. Those combinations have separate functional tests. Compare
only against a same-host Release baseline with identical settings and
record both source revisions and executable hashes. Dense Bernstein
storage can be expensive even with Taylor or Chebyshev approximation;
a finite-grid miss is not a soundness failure. Run locally only, after
successful compilation. Do not execute or collect benchmark timings in CI.

# F6b targeted regimes: exact polynomial storage and bounding

    cmake --build build-release --target benchmark_polynomial_regime_bounding --parallel
    set -o pipefail
    ./build-release/benchmarks/benchmark_polynomial_regime_bounding --warmups 1 --summary median,min,max 2>&1 | tee polynomial_regime_bounding.log

This complementary campaign is motivated by
[Dang and Salinas (CAV 2009)](https://doi.org/10.1007/978-3-642-02658-4_19),
[Dreossi, Dang and Piazza (FMSD 2017)](https://doi.org/10.1007/s10703-016-0266-3)
and [Ben Sassi, Sankaranarayanan, Chen and Abraham](https://arxiv.org/abs/1407.2952).
It tests a narrower question than their reachability and LP methods:
the cost and tightness of validated polynomial storage and bounding.
It does not implement their set representations or optimization relaxations.

Construct the same exact mathematical polynomials in each basis without
sampling or sweeping: multiaffine pair sums in d2/d4/d8, logistic map
at r=4, a dyadic first Hénon component, SIR incidence on an independent
box, and a strictly positive quartic. Each has independently known
attained extrema; every returned bound must enclose them. Measure
construction separately and then explicit Taylor, Chebyshev and
Bernstein bounds (subdivision depths 0,1,2,4). Report coefficient
cardinality, uniform remainder, midpoint certificate, range width,
excess over the exact width and sign certificate. The zero-remainder
requirement is specific to these exact arithmetic constructions;
coefficient rounding is reported separately. An inconclusive sign
bound is not a soundness failure. Dense control cardinality includes
zero controls; sparse storage uses nonzero terms. Compare the same
workload and attained width, not just fixed subdivision depths.
There are 63 constructed models, 378 range-quality rows and 441
timing rows, across Bounds DP53/MP53/MP128.

The next targeted experiment is direct approximation of nonsmooth
continuous functions (absolute value, ReLU/saturation, roots near
singular endpoints), motivated in part by
[ReachNN](https://arxiv.org/abs/1906.10654) and
[POLAR](https://arxiv.org/abs/2106.13867). Measure actual certified
accuracy and sign/shape properties only where the complete validated
model proves them; the shape of the midpoint polynomial alone is
not a certificate for the underlying function. Discrete map
iteration and end-to-end continuous integration/reachability are
separate experiments. No defaults change; no benchmark timing in CI.

# F6b targeted regimes: nonsmooth and singular approximation

    cmake --build build-release --target benchmark_nonsmooth_model_accuracy --parallel
    set -o pipefail
    ./build-release/benchmarks/benchmark_nonsmooth_model_accuracy --warmups 1 --summary median,min,max 2>&1 | tee nonsmooth_model_accuracy.log

Inspired by Huang et al., ReachNN (2019, DOI 10.1145/3358228)
and POLAR (2021, arXiv:2106.13867), compare scalar Function models
for abs, ReLU, saturation at +/-1/2, sqrt on [0,1], and signed
cube root on [-1,1]. These are elementary-function proxies, not
complete neural controllers. Saturation is the difference of two
shifted absolute values divided by two, using the same two
approximations for every method, with no nested approximation.

Use all three approximation methods and all three stored bases
at Bounds DP53/MP53/MP128, common outer grades 4,8,16 and analytic
or residual certificate depths 2,6, no sweeping. Explicit
Bernstein/0 input bounding and Bernstein/2 output bounding fix
the bounding choices independently of storage and approximation.
Report 810 quality rows and 1620 timing rows (construction and
output bounding, seven samples per operation). Inputs are prepared
outside the timed operation. Compare achieved midpoint error budgets
2^-2, 2^-4, 2^-6, 2^-8 and the time/accuracy frontier of these
finite choices, not just fixed grades. Misses remain visible.
The finite grid is not a minimal-degree or optimal-time search.

Report model remainder, coefficient-aware midpoint certificate,
degree/cardinality, validated range, excess at both exact extrema,
and whether the complete range certifies nonnegativity or confinement
to the exact function range. Five independent exact dyadic point
references and attained range extrema are runtime diagnostics;
the uniform certificate is not established by sampling. Negative
lower bounds on nonnegative functions are inconclusive, not errors.
Do not infer monotonicity or convexity of the underlying function
from the derivative of the midpoint polynomial with a uniform
remainder. No new shape-preserving certificate or production
approximation algorithm is implemented here.

Run both targeted benchmarks locally in Release after compilation;
record host, compiler and flags, source SHA, executable and log
hashes, energy conditions and process memory. No timing in CI.

# F6b focused diagnostic: residual certificate dependency

    cmake --build build-release --target benchmark_residual_certificate --parallel
    set -o pipefail
    ./build-release/benchmarks/benchmark_residual_certificate --warmups 1 --summary median,min,max 2>&1 | tee residual_certificate.log

Compare the unchanged scalar Chebyshev interpolant and sampled Bernstein
approximant for abs, sqrt and signed cube root on the same physical
domains as the nonsmooth campaign. Recompute the interval residual
certificate on a common dyadic unit cover, then compare with the
control hull of the same polynomial subdivided by de Casteljau.
Chebyshev conversion uses the existing outward-rounded chart and
basis transformation; native Bernstein controls need no basis
conversion. All dyadic endpoints are exactly representable at the
tested depths, so a half split of controls matches the cover.
Neither approximation coefficients nor production certificates change.

Report production remainder, recomputed interval bound, hull bound,
the minimum of the two independently sound upper bounds, and a
sampled lower diagnostic from 65 dyadic point residual enclosures.
The latter is not a uniform upper certificate. Time the interval
cover, conversion/copy plus hull cover, and hull cover with already
prepared controls separately. A common residual construction still
subtracts two ranges and can be loose due to dependency between
the function and the approximant; hull subdivision addresses only
polynomial range inflation. A conversion can itself widen
coefficient enclosures, so do not assume improvement in every case.

3 precisions (DP53/MP53/MP128), 3 workloads, 2 approximants, 3 grades
(4,8,16), 3 depths (2,6,8): 162 quality and 486 timing rows. Taylor
absolute value already uses an analytic residual; Taylor singular
branches, piecewise or one-sided refinements, and any production
change remain separate follow-up decisions after the diagnostic.
No full model/precision matrix rerun is necessary at this stage.
Run locally in Release; no CI timing.

After the first production residual refinement, `benchmark_residual_certificate`
uses the common hull kernel rather than a duplicate benchmark implementation.
The production remainder now contains the minimum of the legacy interval and
new hull bounds on the affected branches; the interval-cover column remains
the independently recomputed legacy reference. Taylor singular residuals
remain unchanged in this increment. Smooth derivative certificates and the
sampled/ interpolated polynomial coefficients are unchanged.

# F6b: complete residual-certificate production cost

    cmake --build build-release --target benchmark_residual_certificate_cost --parallel
    set -o pipefail
    /usr/bin/time -l ./build-release/benchmarks/benchmark_residual_certificate_cost --warmups 1 --summary median,min,max 2>&1 | tee residual_certificate_cost.log

This is a focused end-to-end scalar-certificate benchmark for abs,
sqrt and signed cube root, Bounds DP53/MP53/MP128, grades 4/8/16 and
binary cover depths 2/6/8 for all three approximation methods. Taylor
also has diagnostic-only probes at depths 0 and 4, covering the unsplit
case and the default certificate depth. Production Taylor uses the
Bernstein control hull only for square root at depth 0; cube root and all
positive-depth Taylor cases keep the interval-cover certificate because
the measured hull did not improve their remainder.
It measures the complete production
certificate API, including construction of the scalar approximant,
legacy interval residual, temporary Bernstein conversion where
needed, and control-hull subdivision. It also measures the legacy
interval-only reference, hull conversion plus cover, and prepared
control cover separately. Taylor singular residuals are included;
Taylor abs is reported as its unchanged analytic special case and
does not run a redundant hull path.

The quality table reports the old interval upper bound, hull upper
bound, production remainder and hits at 2^-2/4/6/8. Select the
fastest production-full median only among rows meeting the same
certified budget and workload; do not compare fixed-degree timings
as if their achieved errors were equal. The legacy/hull component
timings use already prepared scalar polynomials (except Taylor's
series generation) and are diagnostic, not full old/new API totals.
The production-full stage is the relevant end-to-end cost. This is
Bounds-only; Interval functional parity is covered by C++ tests.
Expected: 297 quality rows and at most 972 timing rows (Taylor abs
uses only its unchanged analytic production stage). Seven samples
per timing row. No timing is run or collected in CI.

Record exact checkout SHA, executable and log hashes, compiler/flags,
host/GPU, energy conditions and process RSS. Compare only with
measurements from the same host and equivalent build settings.

## References for the F6b targeted regimes

The exact-polynomial storage/bounding experiment is motivated by work
that uses the Bernstein expansion of an exactly represented polynomial
to bound polynomial images or prove positivity:

- T. Dang and D. Salinas, "Image Computation for Polynomial Dynamical
  Systems Using the Bernstein Expansion", CAV 2009, pp. 219-232.
  [DOI: 10.1007/978-3-642-02658-4_19](https://doi.org/10.1007/978-3-642-02658-4_19).
- T. Dreossi, T. Dang and C. Piazza, "Parallelotope Bundles for
  Polynomial Reachability", HSCC 2016, pp. 297-306.
  [DOI: 10.1145/2883817.2883838](https://doi.org/10.1145/2883817.2883838).
- T. Dreossi, T. Dang and C. Piazza, "Reachability Computation for
  Polynomial Dynamical Systems", Formal Methods in System Design,
  50(1), 2017, pp. 1-38.
  [DOI: 10.1007/s10703-016-0266-3](https://doi.org/10.1007/s10703-016-0266-3).
- M. A. Ben Sassi, S. Sankaranarayanan, X. Chen and E. Ábrahám,
  "Linear Relaxations of Polynomial Positivity for Polynomial
  Lyapunov Function Synthesis", IMA Journal of Mathematical Control
  and Information, 33(3), 2016, pp. 723-756.
  [DOI: 10.1093/imamci/dnv003](https://doi.org/10.1093/imamci/dnv003);
  [preprint: arXiv:1407.2952](https://arxiv.org/abs/1407.2952).

The nonsmooth/activation experiment is motivated by reachability
methods that approximate continuous neural-network activations using
Bernstein polynomials:

- C. Huang, J. Fan, W. Li, X. Chen and Q. Zhu, "ReachNN: Reachability
  Analysis of Neural-Network Controlled Systems", ACM Transactions
  on Embedded Computing Systems, 18(5s), 2019.
  [DOI: 10.1145/3358228](https://doi.org/10.1145/3358228).
- C. Huang, J. Fan, X. Chen, W. Li and Q. Zhu, "POLAR: A Polynomial
  Arithmetic Framework for Verifying Neural-Network Controlled
  Systems", ATVA 2022, LNCS 13505, pp. 414-430.
  [DOI: 10.1007/978-3-031-19992-9_27](https://doi.org/10.1007/978-3-031-19992-9_27);
  [preprint: arXiv:2106.13867](https://arxiv.org/abs/2106.13867).

These papers study polynomial image computation, reachability,
positivity relaxations or neural-network verification. The F6b
benchmarks are narrower scalar Function experiments: they do not
reimplement parallelotope bundles, LP synthesis, neural-network
abstraction or end-to-end reachability algorithms.
