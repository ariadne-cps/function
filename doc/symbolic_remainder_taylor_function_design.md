# Symbolic remainder Taylor functions — design and journal

## 2026-12-02 — Phase 4, vector wrapper

Update geometry from ac405d5 to 2fdf4c2024646efee7111e892ceeb5a04480f21a
(the user's formatted main, including AffineRemainder, bindings
and native benchmark). The direct Build and Testing gitlinks
are unchanged and match Geometry's references.

The first Function contribution is SymbolicRemainderTaylorFunction<PR>,
with DP and MP aliases. It wraps the existing
ValidatedVectorMultivariateTaylorFunctionModel<Float<PR>>
and geometry/AffineRemainder<PR>. It is a pointwise enclosure

    f(s) in p(s) + R, for s in D,

where D is the existing physical domain, p has point coefficients
and zero scalar errors, and R is an output-space correlated
remainder. Generator coordinates are shared across output rows at
each argument, not assumed constant across different arguments.
No support-function hierarchy is introduced in Function; geometry
owns the set operations. No changes to scalar TaylorModel.

Construction from a conventional Taylor patch transfers its scalar
error radii to independent axis generators exactly once, preserving
the entire original enclosure. The overload accepting an additional
remainder adds the two errors by Minkowski sum, not by matching
coefficients. The stored polynomial and remainder are accessible
only through const references. The constructor also handles scalar
errors arising from subsequent polynomial operations.

Materialization adds the coordinate hull of the symbolic remainder
to a copy of the polynomial using validated Taylor arithmetic;
roundoff and any newly swept terms remain in the returned conventional
patch. Evaluation adds the same hull to validated polynomial values;
the underlying polynomial handles domain checking. Neither operation
replaces or modifies the stored correlated representation.
Range returns the materialized patch's range. Restriction uses
the existing physical-domain restriction and moves only newly
generated scalar errors into R. Linear image applies the matrix
to both components, preserving old generator correlations and
absorbing new arithmetic errors. An interval matrix denotes a
family of point maps; independent enclosure of both contributions
may lose dependency on the shared matrix but preserves inclusion.
Reduction delegates to Geometry. A zero budget is a boxed fallback.

Tests cover exact DP/MP80 conversion, source preservation, no
double counting, physical-domain evaluation and restriction, range,
materialization, correlated cancellation under a rectangular map,
boxed comparison, interval matrices and dimension checks.

## Next: certified nonlinear composition

Given an outer Taylor patch g represented by q(x)+J_g and an inner
wrapper p(s)+R, extract a point linear part L of the polynomial q in
physical coordinates, not its normalized coefficients. On a certified
domain covering p(s)+R and p(s), enclose the difference

    q(p(s)+r)-q(p(s))-L*r

by a validated bound on the derivative of q-L*x along the segment
from p(s) to p(s)+r (or by direct polynomial evaluation with
correlated arguments). Do not differentiate the unknown uniform
outer error J_g. Compose the polynomial with the inner polynomial,
and absorb arithmetic and truncation errors from that computation.
Add the outer remainder once and the nonlinear difference once,
and propagate the old R by L without intermediate boxing.
Handle failed domain checks explicitly. The integration and
evolution layers will supply local flow maps and persistent state.

This commit implements the wrapper only, not the nonlinear
composition or an integrator. New C++ tests have not been run
by the assistant. Python binding, native C++ benchmark and CI
validation remain subsequent work; do not introduce Python
benchmarks or alter Format/Coverage settings.
