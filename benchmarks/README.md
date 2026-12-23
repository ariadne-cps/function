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
native+Bernstein/2 row includes both operations and their intersection.
direct/apply is the independent interval baseline on the same box.
No assumption is made that the Bernstein hull is narrower than native.

Report actual polynomial degree, sparse term count and uniform error
for the full and restricted Taylor models separately from interval
endpoints, widths and timing statistics. Display conversion to double
is not part of certification or the timed region. Diagnostic point
intervals must overlap each bound; this is a necessary sanity check,
not a proof of containment. Subdivision nesting is checked using native
Bounds. Timings are microseconds per call, not solver-level performance.

A one-off Ubuntu x86 GCC Release CI run is enabled by the commit
message marker [benchmark-f1]; timings from shared runners should be
treated as diagnostic rather than controlled performance evidence.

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
query cost. A one-off Ubuntu GCC Release CI run is enabled by
[benchmark-bases-range]; record host/compiler/build configuration and
do not treat shared-runner times as performance gates.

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
