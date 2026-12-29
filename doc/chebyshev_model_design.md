# Native Chebyshev models

## F3 — first native model increment (2026-12-25)

F2 and ACT have passed their functional gates. Function main
a415f7ba038f4b6f0f424a01a3aa11245a48fd74 has five successful
functional workflows; its deferred Format checkpoint is explicitly
accepted by the maintainer until F3. Symbolic f451f0b is 6/6 green.

A model is a native MultivariateChebyshevPolynomial<C> on the tensor
unit box [-1,1]^n and an independent uniform remainder e>=0. Start
with Bounds<F> coefficients in DP and MP, the existing instantiated
validated Chebyshev algebra backend. Coefficients enclose their own
rounding/uncertainty; no intermediate TaylorModel or monomial conversion.
The public class template reserves the paradigm/coefficient dimensions
used by Taylor, but only the validated Bounds specialization is enabled
in this increment. Raw and Interval backends remain F3/F6 requirements;
do not silently convert either into Bounds or claim their parity.

Construction, native evaluation, full-box range, norm, addition,
subtraction, multiplication, scalar multiplication and degree truncation
are implemented. For independent uniform errors the product remainder
is bounded by ||p||_1 e_q + ||q||_1 e_p + e_p e_q, outward-rounded.
The coefficient magnitude sum bounds the polynomial on the unit box,
because each tensor Chebyshev mode has magnitude at most one. Reuse
the existing Sweeper on a copy of the native expansion, transferring
discarded coefficient magnitudes exactly once to the uniform error.
No monomial evaluation is involved. The explicit policy is one-off;
arithmetic uses the left operand's stored policy. Construction of
coordinates/constants is exact in the native representation and does
not automatically discard modes. Reject mismatched precision, dimension
and invalid input enclosures before evaluation or arithmetic.

The CTest regression checks exact T0/T2 coefficients of x^2, tensor
evaluation, coefficient uncertainty, unit-domain validation, MP bit-count
mismatch rejection, error accounting and explicit/persistent sweeping.
The existing additive construction, evaluation, validated range and
simplification concepts are checked without relaxing their contracts.
Full arithmetic, lifecycle, selectable bounding, composition, calculus,
remaining coefficient backends, physical patches, Python and benchmarks
are not yet qualified. Next increment completes polynomial arithmetic
and generic F2 composition/approximation against this native backend;
reuse the shared contract tests as each capability is implemented.
No change to Taylor or existing numeric algorithms, dependencies or
workflows. Local build and apply-format not executed; CI pending.

## 2026-12-25 — Native scalar lifecycle and reuse of the F2 dispatcher

First F3 gate d2e15f2: all five functional workflows passed (macOS,
Windows, Ubuntu, Coverage, Sanitizers). Extend native Bounds DP/MP
models with scalar addition/subtraction/division, half scaling, constant
assignment, clear, swap and structural same (the numerical representation,
not equality of policies or sets of functions). Scalar division rejects
zero-containing divisors and delegates to native Bounds reciprocal and
existing certified model multiplication. Do not select a hidden default
for nonpolynomial model division at this increment.

Instantiate the existing F2 dispatch regression with both Chebyshev
models in addition to the six Taylor variants. The same 15 unary, two
binary and two integer-parameter operators, both certified approximation
methods, uncertain inputs, boundary and invalid-domain checks apply.
Construct the shared test's edge model via native constant lifting and
half scaling rather than assuming implicit literal conversion. All
certification and composition algorithms remain unchanged. No new
approximation default, no new generic global variable, no basis conversion,
no propagation beyond Function. Pending CI; local build and apply-format
not executed. General model division and powers, full composition and
remaining coefficient backends are still open.

## 2026-12-25 — Native composition, partial evaluation and polynomial powers

Gate fc43aa4: Ubuntu, macOS, Windows, Sanitizers and Coverage all
passed, including the shared 19-operator, two-method F2 dispatch test
for both Bounds Chebyshev precisions. Add native composition and partial
substitution through the existing tensor Chebyshev polynomial composition
kernel in Algebra, without a monomial conversion or a second recurrence.
For outer p+r and inner components q_i+s_i, require certified full inner
ranges inside the unit box; this also encloses the q_i values. The output
polynomial is p(q), with outward interval coefficients. Charge the uniform
error e_outer + sum_i ||partial_i p||_1 e_i, using native polynomial
derivatives and coefficient magnitude sums. This mean-value bound never
differentiates the unknown outer remainder. Sweep the final result once
with the outer policy. Intermediate polynomial composition is not yet
budgeted; qualify cost and more tightly controlled composition in F4/F6.
The current native range precondition can be conservative; selectable
range-based checks remain future work. The zero-dimensional case retains
the source dimension from the inner vector characteristics.

Expose model characteristics for vectors, lifting exact integer constants
at native precision and reusing the existing graded-algebra nonnegative
power implementation. Move the unchanged legacy Sweeper comparison to a
shared header; it is not equality of policy or precision, and composition
checks the actual precision and dimensions independently. Negative powers
require the explicit F2 certified approximation method; no silent choice
of a default. DP/MP tests cover exact cancellation, nonzero uniform error,
partial evaluation, empty input, domain rejection and precision checks.
No changes to Algebra, Taylor numerical algorithms, existing F2 algorithms,
workflow or downstream repositories. Local build and apply-format not
executed; CI pending. General division, native ordinary elementary dispatch,
Raw/Interval coefficient support and selectable bounding remain open.

## 2026-12-25 — Explicit certified division (proposed increment)

Gate 1102e71: all five functional workflows passed. Extend the existing
F2 dispatcher with binary Div rather than introducing a separate model
reciprocal or an implicit approximation strategy. For a numerator N and
nonzero denominator D, approximate Rec on the complete native range of D
and multiply the result by N using native model arithmetic. The certificate
requires that the denominator's entire range, including the uniform error,
excludes zero, even when the numerator is identically zero. Check normalized
argument dimensions and native precision before approximation. The physical
patch wrapper retains its equal-domain check. The outer degree and depth
control reciprocal approximation; they do not bound product degree or cost.
The normalized tests exercise both methods and all eight currently enabled
DP/MP model types, both denominator signs, constants, a remainder touching
zero, dimensional and MP precision mismatch. Extend existing physical and
Python dispatch tests and expose the same operation name div in existing
bindings. Ordinary model operator/ and the default approximation policy
remain unchanged. No new dependency, coefficient conversion or workflow.
Local compilation and CI of this increment remain to be performed.

## 2026-12-25 — Native calculus and shared exact-polynomial guard

The explicit division increment a6ee680 is published; its five functional
workflows are in progress. Do not wait passively for each independent
increment, but prioritize any known failures. The pinned Algebra backend
d51a249 currently instantiates native Chebyshev polynomials only for
Bounds and Approximation. Raw requires an explicit roundoff certificate;
Interval requires native arithmetic, evaluation, norm and range support.
Do not enable these by casting the stored coefficients to Bounds or by
treating approximate arithmetic as validated. Continue the independent
Bounds functionality while these Algebra prerequisites are designed.

Reuse Algebra's existing tensor derivative and zero-anchored integral.
The polynomial derivative discards the input uniform remainder by
contract, and is not a derivative enclosure of an arbitrary function in
the original model. Checked differentiation instead requires exact finite
singleton coefficients and zero uniform remainder. Extract Taylor's
existing exact-polynomial guard into a common header, unchanged in
semantics, for both bases. Integration from zero to a coordinate in
[-1,1] has length at most one; retain the uniform input error. Bounds
coefficients retain calculus roundoff, and the final native sweeper
accounts for any dropped modes once. No differentiation of unknown
remainders. The output preserves precision, dimension and policy.
The DP/MP regression exercises both tensor axes, zero anchoring, signed
integration limits, a non-dyadic integral, uncertain coefficients,
nonzero error, checked rejection, sweeping and invalid coordinates.
No change to the ordinary elementary dispatch, numeric algorithms,
dependencies or workflows. Local build and apply-format not executed.

## 2026-12-25 — Native directed-interval normalized model

The Algebra and Geometry dependency gates both passed 6/6; Function
propagation 6313a3d is published (four functional workflows passed,
Windows pending at initial observation). Enable validated native
Interval coefficient storage in the existing ChebyshevModel template,
with the same normalized model operations, explicit F2 approximation
dispatch, checked calculus, composition and sweeper as Bounds. Keep
the existing Bounds scalar and validated evaluation interface at the
actual working precision; lift individual input enclosures by the
existing make_interval operation and expose native result enclosures
by cast_singleton. These are endpoint-preserving scalar boundary
operations, not conversions of stored polynomials. Validate the
precision of both directed endpoints before converting a coefficient
for validation. Evaluate Interval polynomials on Interval arguments
using the existing Algebra recurrence, including zero-dimensional
arguments. No alternate numerical kernels, loss of precision, implicit
choice of approximation method or change to Bounds algorithms.

Instantiate the complete existing normalized model regression for
Bounds and Interval at DP and MP128, preserving all prior scenarios;
inspect native coefficient types and uncertain stored constants,
exercise non-dyadic multiplication and certified ranges. Extend
the existing shared F2 dispatcher test (including division) to both
new types. This increment does not yet introduce physical Chebyshev
patches, Python model bindings, ordinary elementary dispatch, selectable
bounding, or certified Raw storage. No local build or apply-format.

## 2026-12-25 — Selectable normalized bounding, shared with Taylor

Function native directed-interval model 3b7276f passed all five
functional workflows. Complete independent Function F3 capabilities
before returning to the remaining Raw prerequisites in Algebra; no
new lower-repository changes or gitlink updates in this increment.

Extract the existing Taylor Bernstein enclosure into a shared helper:
normalized subbox validation, affine mapping to the unit Bernstein
box, outward monomial-to-Bernstein conversion, recursive binary
subdivision with intersection against the parent enclosure, and one
addition of the original uniform remainder. Preserve the Taylor
algorithm and existing tests. The Chebyshev Native full-box range
is unchanged; for a proper subbox use the existing native polynomial
affine pullback without sweeping, and retain the original error.
For the explicit Bernstein method, convert the temporary native
polynomial to monomials with the existing Algebra routine, then lift
its coefficient enclosures to the common Bounds workspace at the
same precision. This is a query-local bound, not a change to the
stored basis or coefficient representation. Combined intersects the
two certified ranges. Bounds and Interval DP/MP share all code.
Zero-dimensional constants bypass unnecessary basis conversion.
Tests cover exact analytic bounds, binary subdivision, degenerate
subboxes, uncertain coefficients, preservation of model state,
invalid arguments and outward conversion of higher-precision endpoints.
No default policy change, no Raw enablement, no local build or
apply-format. CI qualification remains required.

## 2026-12-25 — Native normalized restriction, splitting and embedding

Function selectable bounding c0c5898 has passed Ubuntu, macOS,
Sanitizers and Coverage; Windows was in progress at entry. Continue
independent Function F3 implementation without changing lower
repositories or dependency pins.

Reuse the native polynomial affine pullback previously used for
Native subbox bounds. Restriction validates the normalized subbox
with the shared bounding helper and returns a unit-box model of the
pullback, retaining the original uniform remainder and policy. Full
box restriction is an identity; degenerate axes remain in the
argument dimension. No additional domain check on the rounded
enclosure of the affine map and no implicit sweeping. Split uses
Geometry's existing lower/middle/upper box subdivision and delegates
to restriction. Embedding uses the existing sparse expansion embed
operation; it inserts zero tensor indices and preserves coefficient
enclosures, remainder and policy. No arithmetic or new sweeping
budget is involved in embedding. Reject invalid axes, split parts,
subboxes and overflowing dimension sums.

DP/MP Bounds and Interval tests exercise analytic affine evaluation,
all three split parts, a second axis, degenerate and full subboxes,
embedding before and after existing axes, zero-dimensional constants,
retention of a stricter stored policy without discarding existing
modes, remainder and input preservation, invalid arguments, and
outward rounding of higher-precision endpoints. Native subbox range
and restriction share the same polynomial transformation. No local
build, apply-format or dependency change; CI qualification pending.

## 2026-12-25 — Shared selectable checked normalized composition

The domain-operation linkage fix through Geometry has passed Ubuntu,
macOS and Sanitizers in Function; Windows and Coverage were pending
at entry. Continue independent F3 work in Function only.

Move the existing normalized composition domain checks and the
checked vector wrapper out of the Taylor header into a common header.
The Taylor algorithms and legacy unchecked compose semantics remain
unchanged. Chebyshev retains its existing checked Native compose
semantics and exposes checked_compose with the explicit Native,
Bernstein or Combined method. The native tensor composition kernel
and the uniform-error mean-value propagation are unchanged. An
explicit unchecked entry requires a caller's certificate of the full
inner image, including the remainder; dimension and precision
checks remain. Vector composition shares the inner-domain validation
once across all outer components; no duplicate checking algorithm.

The four validated Chebyshev backends test a polynomial whose exact
image fits the unit interval but whose Native range is insufficient,
successful Bernstein/Combined scalar and vector composition,
sequence input, remainder-induced domain failure, wrong dimensions,
empty output and zero-arity source metadata, MP precision mismatch.
No new defaults, dependency changes, local build or apply-format.

## 2026-12-25 — Native normalized polynomial gradient

The domain-operation correction is qualified in all five functional
workflows. Shared checked composition 44047b9 has passed four,
with Windows pending at entry. Continue independent F3 in Function.

Expose the same polynomial_gradient, checked_gradient and
unchecked_polynomial_gradient interfaces as Taylor, plus the
polynomial-part gradient free function. Reuse the native Algebra
tensor derivative and evaluation kernels. Factor the existing
argument checks and native point lifting out of ordinary evaluation;
the gradient reuses the native point for all components. No new
polynomial representation, model derivative or sweeping budget.
The exact-polynomial guard remains common to the two model bases.
The unchecked variant skips containment only, for physical callers
with an independent domain certificate; it still validates finite
ordered arguments, precision and dimension. Never differentiate the
unknown uniform remainder.

Regression for Bounds/Interval DP/MP checks analytic point and
subbox gradients, coefficient uncertainty, rejection of arbitrary
remainders and uncertain coefficients for checked gradients, no
sweeping even under a restrictive stored policy, zero-dimensional
constants, dimension and precision checks, and distinction between
checked and externally certified coordinates. No lower-repository
change, local build or apply-format.

## 2026-12-25 — Native vector construction and affine scaling

Gradient c1b5085 has passed four functional workflows at entry,
with Windows pending. Complete the normalized vector construction
contract for Chebyshev Bounds/Interval DP/MP. Share homogeneous
vector generation with Taylor, preserving empty-vector metadata.
Construct affine scaling directly in the native T0/T1 modes using
the existing exact dyadic med/rad helpers on DP physical endpoints.
Enclose these coefficients at the actual model precision. No
sweeping or implicit basis change; retain coefficient uncertainty
and zero uniform remainder. Reject invalid axes and nonfinite or
reversed physical intervals. Test coordinates, constants, empty
vectors, degenerate intervals, restrictive policies, and adjacent
DP endpoints whose exact midpoint needs more than 53 bits.
No lower-repository changes or apply-format; CI pending.

## 2026-12-25 — Shared normalized reconditioning

Vector construction 73ba955 has passed macOS and Ubuntu at entry;
the other functional workflows were pending. Extract the existing
Taylor structural reconditioning loops into a common header. Both
monomial and Chebyshev tensor modes have magnitude at most one on
the unit box, and the degree-one mode is the normalized coordinate.
Embed the uniform error as a final linear mode and reset the
separate remainder; abstract variables by preserving independent
modes and adding the magnitude of every affected coefficient once
to the original uniform remainder. Do not substitute zero for a
discarded coordinate: even Chebyshev modes can be nonzero at zero.
Retain native coefficient representation, actual precision and
policy without implicit sweeping. Reject non-increasing, duplicate
and out-of-range axes. Approximate Taylor error embedding remains
an identity; its existing discard semantics are preserved.

Bounds/Interval DP/MP regressions cover mixed and even modes,
roundtrip of the error coordinate, complete and partial abstraction,
uncertain coefficients, a zero-dimensional remainder, restrictive
policy, invalid indices and input preservation. No new dependency
or lower-repository change; local build and apply-format not run.

## 2026-12-25 — Common model radius and accuracy hint

Vector construction 73ba955 is qualified 5/5. Reconditioning 939315e
has passed macOS and Ubuntu at entry. Complete the normalized bounds
and accuracy-control contracts. Share the existing series tolerance
hint and DP epsilon fallback at native working precision; do not
interpret error budgets or degree caps as approximation tolerances.
Preserve Chebyshev's existing native coefficient norm and expose the
norm/mag free functions. Share the coefficient-based radius algorithm
with Taylor: bound each nonconstant unit-bounded tensor mode by its
magnitude, include uncertainty in the constant coefficient via its
native-precision Bounds radius, and add the uniform remainder once.
This corrects the former validated Taylor Bounds/Interval radius,
which omitted constant coefficient uncertainty; exact coefficients
and the approximate Taylor semantics are unchanged. No range-policy
or basis change. Test both bases at Bounds/Interval DP/MP, uncertain
constants, nonconstant contributions, zero-dimensional models, error
and policy changes without sweeping. No lower-repository change,
local build or apply-format.

## 2026-12-25 — Shared validated normalized model relations

The radius correction has passed Ubuntu, macOS, Coverage and
Sanitizers; Windows remained pending at entry. Share sufficient
refines/consistent certificates and common refinement between
Taylor and Chebyshev. Preserve the Taylor origin witness fast path;
Chebyshev must evaluate all modes at the origin, including even
ones. For consistency, remove the original remainders from the
polynomial difference, retain arithmetic error, and compare the
upper norm with a downward sum of the two error radii. Constant
models can share a constant in the intersection of their ranges.
Do not interpret an inconclusive proof as its negation. Refinement
retains a common-function enclosure, not necessarily an exact
intersection or a subset of both models. Check native precision
and dimension, preserve approximate Taylor legacy paths, and
avoid changes to lower repositories. DP/MP Bounds/Interval tests
cover containment, residual refinement, disjoint and overlapping
constants, the even-mode origin witness, inconclusive relations,
zero dimensions and invalid precision/dimension. No local build
or apply-format.

## 2026-12-26 — Explicit approximation input bounding

The normalized relation campaign is qualified in all five functional
workflows. Before adding ordinary elementary dispatch, remove the
dependency of the explicit approximation method on the Native range.
Add an explicit bounding method and subdivision depth to the normalized
and physical dispatcher overloads; existing signatures retain Native
semantics. No automatic selection, new default, or basis conversion.
Horner and Clenshaw share the same certified argument range that was
used for the scalar certificate; do not recheck against a different
Native enclosure, or recalculate the selected expensive bound. Keep
the certificate depth separate from the Bernstein subdivision depth.
Legacy low-level entry points retain their Native contracts. All
unary, integer-graded and binary dispatch families forward the selection.
Tests cross Taylor/Chebyshev approximants, all ten existing normalized
validated backend/precision pairs, and Native/Bernstein/Combined
bounding on a positive quartic for which Native cannot prove positivity.
Check reference values, full remainder domain rejection, compatibility
with existing Native dispatch and unchanged input. Python exposure
and ordinary dispatch policy remain separate work. No dependency change,
local build or apply-format.

## 2026-12-26 — Ordinary native normed-algebra dispatch

Independent input bounding ab953c5 has passed macOS, Ubuntu,
Coverage and Sanitizers at entry, with Windows pending. Introduce
ordinary Chebyshev reciprocal and elementary functions by invoking
the existing certified NormedAlgebraOperations implementation in
Algebra, not by converting the stored model to Taylor or selecting a
new F2 approximation default. Explicit approximation/bounding
dispatch remains unchanged, and existing Taylor dispatch (including
its specialized tanh and lattice paths) is not modified. The centre
is the representable midpoint of T0; the common radius bounds the
uncertainty about this same centre including the uniform remainder.
Add the scalar/model compound operators needed by the generic
Horner and geometric-series kernels, checked ordinary division and
signed powers with safe unsigned magnitude. Instantiate the ordinary
analytic entry points for Bounds/Interval DP/MP in a separate
translation unit. Tests cover native references, uncertain constants,
nonzero remainder, domain failures, division, signed powers, precision,
zero-dimensional constants and input preservation. The ordinary
nonsmooth lattice dispatch and broader algebra adapter are separate
remaining work. No new dependency or lower-repository change, no
local build or apply-format.

## 2026-12-26 — Common ordinary pointwise order operations

Selectable input bounding is qualified 5/5. Ordinary analytic
dispatch has macOS, Ubuntu and Sanitizers green at entry.
Extract the existing Taylor signed-branch and even-polynomial
absolute-value path into one native-model kernel, shared with
Chebyshev. Preserve the legacy approximant and its error of 0.035;
independently checked the exact binary64 coefficients using rational
Bernstein control coefficients on [0,1] for p(t*t)-t: adaptive binary
subdivision terminates at depth 5, with a maximum absolute leaf bound
below 0.034960. Add a C++ regression with the same coefficients and
the existing outward Bernstein implementation (not yet run).
Enclose exact dyadic constants at native precision, retain scalar
image fallback when normalization reciprocal is nonfinite, and add
the analytic error once. Share min/max branch selection and enforce
matching domains and native precisions before returning a branch.
Approximate Taylor order operations remain unavailable.
Add a thin AlgebraOperations adapter forwarding to native arithmetic
and the existing NormedAlgebraOperations, not a second algorithm.
Test both bases across ten validated backends, uncertain arguments,
sign crossings, scalar order variants, exact branch paths, domain
and precision mismatch and input preservation. No dependency change,
local C++ build or apply-format.

## 2026-12-26 — Physical-coordinate evaluation foundation

Ordinary order operations efe175e have macOS, Ubuntu, Coverage
and Sanitizers green at entry, with Windows pending. Begin native
physical patches by extracting the scalar and vector evaluation path
from the existing ScaledFunctionPatch implementation, not creating
a second physical wrapper. Both call one outward unscale and the
native normalized evaluator. Add an explicit unchecked evaluation
entry point to Chebyshev with the same caller-certified-domain
contract as the legacy Taylor evaluator: the exact physical argument
is contained, while its rounded normalized enclosure may be wider
than [-1,1]. Do not extend the validity of the uniform remainder
outside the certified domain. Keep dimension, precision and finite
ordered point checks. The public normalized Chebyshev evaluator
continues to reject uncertified arguments outside its box.
Use the existing exact DP physical containment and gradient scaling
helpers in cross-basis tests on all ten validated backends. Cover
coordinate maps, gradient chain rule, value versus derivative error,
boundary enclosures, degenerate axes, zero-dimensional domain and
empty output vector precision, and lower MP precision containment.
The existing scaled patch evaluation uses the extracted helpers.
Full native Chebyshev scalar/vector patch instantiation is not yet
provided: the legacy polymorphic interface still assumes monomial
expansion access and conversion. Remove those assumptions in the
next increments. No lower-repository change, local C++ build or
apply-format.

## 2026-12-26 — Native representation inspection and explicit physical export

Physical evaluation 6d9f0be and ordinary order operations efe175e
are qualified in all five functional workflows. Separate native mode
inspection from explicit monomial export. Chebyshev exposes its native
expansion read-only. Factor its existing outward monomial enclosure
conversion out of Bernstein bounding and reuse it for physical
polynomial export. The scaled scalar and vector patch polynomial()
and polynomials() use one shared physical substitution kernel:
Taylor directly supplies the stored monomials; Chebyshev supplies a
temporary outward monomial enclosure with no value remainder.
Apply the inverse physical affine map and add the value remainder once
as constant coefficient uncertainty, leaving native storage unchanged.
Preserve existing Taylor export and diagnostic formatting. For a model
with explicit monomial conversion, diagnostic printing instead shows
the normalized native model without performing the conversion.
Constrain mutable patch expansion, coefficient and error access to
models that actually expose mutable references; preserve legacy
Taylor references and avoid creating unchecked Chebyshev mutations.
Regression covers all eight Bounds/Interval DP/MP models, native T2
versus monomial semantics, physical export, degenerate and non-dyadic
scalings, constant/zero-dimensional export, coefficient uncertainty,
precision and input preservation. Existing Taylor tests cover the
legacy Raw export. Full Chebyshev polymorphic patch instantiation
remains subsequent work. No dependency change, local C++ build or
apply-format.


## 2026-12-26 — Model metadata for physical patches

Resume F3 after the measured trigonometric performance recovery. Expose
native model metadata required by the existing scaled patch templates,
including the error precision, generic scalar and function handle types,
and exact DP codomain type. Share the codomain enclosure conversion with
Taylor: DP is unchanged, MP endpoints are rounded outward only at the
DP domain boundary. Expose the centre of T0 as value(), distinct from
point evaluation at the origin; set_value() checks native coefficient
endpoints and changes T0 only, leaving the other modes, remainder and
policy intact. Add a unit remainder ball including zero-dimensional
models. Tests cover both coefficient representations and precisions,
constant-mode versus origin semantics, uncertainty, mutation rejection,
and a non-DP-representable MP singleton codomain. These are prerequisites,
not full polymorphic patch instantiations; generic creation, basis-specific
constructors and remaining virtual methods still need auditing. No
new dependency, no local build or apply-format. Raw remains suspended.


## 2026-12-26 — Generic constants and native expansion adoption

The physical-patch metadata checkpoint 0cacde9 has macOS, Ubuntu,
Coverage and Sanitizers green at entry, with Windows pending. Extend
the normalized Chebyshev model construction protocol used by the
existing scaled patch templates: generic validated numbers are enclosed
at the chosen native precision and use the existing constant constructor,
including compatible creation and assignment. Exact-type constraints
avoid introducing ambiguous implicit scalar overloads. Adopt a typed
native sparse expansion via the existing Algebra Chebyshev constructor
and the validated model constructor, preserving the uniform remainder.
Mode indices are explicitly Chebyshev, never implicitly monomials.
Test all four backends, non-dyadic generic numbers, uncertainty, assignment
reset, a non-DP-representable MP singleton, T2 semantics, roundtrip,
zero-dimensional native expansion, duplicates and incompatible precision.
No raw/ExactDouble expansion import or general function evaluation implied;
no full polymorphic scaled-patch instantiation yet. No dependency change,
local build or apply-format.


## 2026-12-26 — Native approximate evaluation of physical models

The preceding construction checkpoint 408993e has macOS, Ubuntu,
Coverage and Sanitizers green at entry, with Windows pending. Expose
approximate argument evaluation of the stored Chebyshev polynomial
through the existing Algebra tensor evaluator with its promoted
arithmetic type. No uniform remainder is included, matching the
explicitly nonvalidated Taylor approximate evaluator. Check finite
native arguments, dimension and precision. This is not a new
approximate Chebyshev model paradigm or a validated extrapolation.
Both physical patch call operators now delegate to the existing
shared physical evaluation helpers, after their existing domain
checks. Remove the vector-only direct monomial expansion evaluation;
Taylor vectors consequently use the same normalized Horner evaluator
as Taylor scalars, rather than power summation, so approximate rounding
order may change. The validated paths are unchanged. Test T2 semantics,
nonzero remainder, physical scalar/vector normalization, empty outputs,
zero-dimensional inputs, precision mismatch and input preservation on
all four Chebyshev backends. Full polymorphic patch instantiation
and remaining virtual methods still need work. No dependency change,
local build or apply-format.


## 2026-12-26 — Generic scalar arithmetic for physical patch calculus

Continue F3 after propagation of the approximate interval precision
repair; the Function checkpoint has Sanitizers green at entry, with
other functional workflows pending. Reuse the same Algebra generic
number arithmetic dispatcher already inherited by TaylorModel. Convert
only the generic scalar operand at the existing model precision, then
forward to the native Chebyshev arithmetic. This supplies the Dyadic
arithmetic required by the existing common scale/unscale and physical
calculus templates without a second basis-specific affine algorithm or
implicit MP-to-DP conversion. Tests on all four validated backends cover
both operand orders, non-dyadic generic values, compound operations,
zero-divisor rejection, exact physical affine maps, degenerate axes,
physical derivative/integral scaling and MP-only scalar precision.
No full polymorphic patch instantiation or generic function evaluation
claimed. No dependency change, local build or apply-format.


## 2026-12-26 — Common vector partial evaluation

Complete the normalized substitution protocol required by the existing
vector physical patch. Move Taylor's componentwise substitution loop
into the shared normalized composition helper and use it for Chebyshev.
Each backend retains its scalar substitution semantics and coefficient
representation. Validate indices before reducing dimensions; for zero
outputs, perform scalar substitution on the metadata prototype so the
usual scalar validation is retained and precision/dimension survive.
Expose checked_partial_evaluate on Chebyshev, using the existing scalar
algorithm rather than a second kernel. Tests cover Bounds/Interval DP/MP
for both bases, nonzero remainder, substitution down to zero arguments,
empty outputs, invalid indices and unchanged inputs. Taylor now rejects
invalid vector indices explicitly rather than risking unsigned underflow
in the empty-vector metadata. No changes to the composition certificate,
physical-domain normalization or dependencies. Full polymorphic patch
instantiation remains open. No local build or apply-format.


## 2026-12-26 — Native vector composition and patch lifecycle hooks

Complete two required normalized interfaces of the existing scaled
patch templates. Native Chebyshev vector compose delegates to the
shared checked vector composition path, retaining the scalar Native
certificate and avoiding per-output domain checks. An empty native
output uses its typed prototype for the same argument certificate and
retains the input dimension and precision; the existing checked
sequence API still rejects empty outputs. No unchecked physical-domain
certificate is inferred from this change. Add the explicitly destructive
clobber operation required by the patch mixins, with the same meaning
as Taylor: zero the separate remainder without changing coefficients.
This operation is not a sound enclosure simplification. Extend existing
four-backend cases for vector composition, rejected domains and arities,
zero outputs, zero arguments, precision and retained coefficient
uncertainty after clobber. No new test fixture or dependency. Full
polymorphic instantiation remains open. No local build or apply-format.


## 2026-12-26 — Common native vector evaluation

Complete the normalized numeric vector evaluation interface required by
physical model patches. Extract one componentwise evaluation helper
shared by Taylor, Chebyshev and the existing unchecked physical path.
Keep the scalar evaluator as the policy: checked Chebyshev bounds
arguments retain their normalized-domain checks, approximate arguments
retain their promoted coefficient arithmetic without the uniform error,
and physical evaluation retains its caller-established certificate.
Evaluate the zero prototype for result characteristics, including empty
outputs. No change to numerical kernels or conversion of the stored
basis. Extend the existing four-backend case with native vector bounds
and approximate evaluation, empty output, invalid normalized domain,
wrong dimension and zero-argument constants. No additional test fixture
or dependency change. Full polymorphic patch instantiation remains open.
No local build or apply-format.


## 2026-12-26 — ElementaryAlgebra dispatch contract

The common vector evaluation checkpoint c97d89d is qualified on all
five functional workflows. Complete the ADL arithmetic contract used
by the existing Algebra type erasure, without adding numerical kernels.
Compound operators become nonmember friends, matching the explicit
operator calls in AnAlgebraOver and the Taylor dispatcher. Named
operations forward to the existing native operators; generic min/max
convert at the existing precision with exact-type constraints. Tests
instantiate the actual ElementaryAlgebra wrapper on all four validated
backends, exercise its arithmetic and creation and evaluate an ordinary
univariate function through the existing function interface. This is a
prerequisite for generic function-to-patch construction, not a claim of
complete scalar/vector patch instantiation. Normal compound-expression
syntax is unchanged; explicit member-operator calls on Chebyshev are
no longer available. No local build or apply-format.


## 2026-12-26 — Generic function evaluation over native model algebras

Use one common function-evaluation adapter for ordinary generic function
handles in scaled patch construction and composition. Retain the direct
virtual evaluation path where it exists (Taylor); otherwise use the
existing ElementaryAlgebra wrapper and extract the original model type.
No new per-basis virtual function overloads, monomial conversion or
precision conversion. Handle scalar and vector results, univariate and
multivariate arguments, and preserve the typed prototype when a vector
has zero entries. Existing scalar interval-patch rejection and the
function-model-specific composition overload are unchanged. Test actual
ordinary function handles, including affine physical coordinate inputs,
zero outputs, zero arguments, exact dyadic values and native precision
on Bounds/Interval DP/MP for both bases. These tests qualify the common
adapter, not complete polymorphic scaled patch instantiation. No local
build or apply-format; no dependency changes.

## 2026-12-26 — Common native vector embedding and combination

Resume from the maintainer's Function dependency correction 14964fb,
qualified in all five functional workflows. Extract the existing Taylor
vector embedding and Cartesian combination into the common normalized
composition helper, and expose the same operations for Chebyshev. Each
scalar backend retains its own index transformation and error semantics;
the vector's embedded zero prototype preserves native precision and
argument dimension even when there are no outputs. Combination delegates
to the existing uniform Vector join contract. Extend the existing shared
vector substitution regression for Bounds/Interval DP/MP on both bases
with independent exact point checks, remainder retention, empty outputs
on either or both sides, zero arity and input preservation. No new basis
conversion, dependency change, local build or apply-format. Full
polymorphic scaled-patch instantiation remains open.

## 2026-12-26 — Native expansion import for physical patch construction

Continue after the vector combination repair, with macOS green and the
other four functional workflows pending at entry. Make the physical
patch expansion constructors reflect the native model construction
capabilities: do not advertise raw or ExactDouble expansion imports
for a backend that cannot construct from them. Native typed modes keep
their meaning. All vector expansion constructors delegate to one shared
importer, including the legacy Taylor raw and ExactDouble paths, and
construct the typed prototype from the explicit domain and policy even
for empty output. Scalar expansion constructors delegate to the native
model constructor and check domain dimension at adoption. Extend the
existing Chebyshev construction regression for all four validated
backends with native mode semantics, separate errors, empty outputs,
precision and invalid physical dimensions. Full polymorphic patch
instantiation remains open. No dependency change, local build or
apply-format.

## 2026-12-26 — Native precision at the polymorphic evaluation boundary

The vector combination repair is qualified on all five functional
workflows. The expansion importer has four functional workflows green
and Windows pending at entry. Share one adapter for the scalar and
vector FunctionModelMixin DP/MP unchecked evaluation entry points.
Convert the caller's enclosure outward to the stored model precision,
perform only the native concrete evaluation, then convert the result
to the explicitly requested precision. The matching precision path
calls the existing concrete evaluator directly. Preserve typed empty
vectors and support differing MP bit counts; do not convert the model,
its remainder, or the sweeping policy. The unchecked domain contract
is unchanged: only the original physical argument must be certified.
Extend the physical kernel regression across the existing ten backends
with native and foreign precision requests, non-DP-representable MP
arguments, scalar/vector inclusion, and empty output characteristics.
No claim of complete Chebyshev polymorphic patch instantiation or of
local compilation. No dependency change or apply-format.

## 2026-12-26 — Shared native-model calls of physical patches

Resume after the native-precision interface repair, qualified on all
five functional workflows. Route calls on vectors of the patch's own
validated native models, as well as existing scaled-patch composition,
through one common physical normalization and native scalar/vector
composition adapter. The outer domain/arity and native precision must
match, including the typed zero-arity input. Keep the existing backend
composition contracts: no unchecked Chebyshev bypass or relaxed range
certificate, and no new check in the legacy Taylor composition kernel.
Other callable algebra types retain their existing dispatch. Extend the
physical kernel regression across the existing ten backends with
nonidentity source dimension, exact point values, zero arity and empty
output, and mismatched dimensions/MP precision. Exercise actual Taylor
scalar/vector patch native calls in the existing patch regression. Full
Chebyshev polymorphic patch instantiation is still open. No dependency
change, local build or apply-format.

## 2026-12-26 — First actual polymorphic Chebyshev patch gate

The shared native physical composition checkpoint is qualified on all
five functional workflows. Move from isolated kernel qualification to an
actual scalar/vector ScaledFunctionPatch instantiation, initially on the
validated Bounds DP Chebyshev backend. The test constructs native models
with a nonzero uniform error on a physical box, wraps them in the existing
polymorphic function model handles, and checks native and MP-requested
values, typed empty vector output, model preservation and a domain error.
This deliberately requires the complete virtual contract to instantiate;
the other coefficient/precision backends will follow after the first gate
is qualified. No new numerical kernel, dependency change or apply-format.
No local full build: publication triggers the compile-and-runtime gate,
not a claim that the virtual contract is already qualified.

## 2026-12-26 — Actual polymorphic Chebyshev Bounds MP gate

The first Bounds DP physical/polymorphic patch gate is now qualified
on all five functional workflows after the shared explicit-instantiation
repair. Extend the very same virtual call instantiation matrix to Bounds
MP, without adding a separate kernel or repeating the call list. Extract
the actual scalar/vector patch regression into a single typed helper,
retain the DP case, and exercise a native 192-bit MP model through its
concrete and polymorphic interfaces, including explicit requests at DP
and MP128, empty output characteristics, native precision preservation
and the existing domain/remainder checks. These are separate registered
DP and MP tests with one implementation. Interval DP/MP gates remain
open. No dependency change, local full build or apply-format.

## 2026-12-26 — Actual polymorphic Chebyshev Interval DP gate

Extend the existing explicit virtual call instantiation matrix to the
first interval-coefficient backend and register it in the same actual
physical/polymorphic regression as Bounds DP and MP. The helper is now
named for native models rather than Bounds coefficients. Preserve every
existing numerical and domain assertion, including the native and
foreign precision calls, nonzero uniform error and typed empty outputs.
This is a compile, link and runtime gate, not a claim that the interval
virtual interface is already qualified. The existing Bounds MP gate has
macOS, Ubuntu and Sanitizers green, with Coverage and Windows pending at
entry. No numerical kernel, dependency or format changes. Interval MP
remains a separate gate.

## 2026-12-26 — Actual polymorphic Chebyshev Interval MP gate

Extend the existing shared virtual call instantiation matrix to the last
validated Chebyshev backend, Interval MP, and register it in the same
physical/polymorphic regression as the other three backends. The native
model uses MP192; the existing shared assertions cover concrete and
virtual validated calls, DP and MP128 requests, generic validated
numbers, typed empty outputs, native precision, remainder retention,
and domain checks. The concrete approximate interval result remains
separate from the point-valued approximate virtual interface, which
explicitly rejects that result type. No existing test assertion removed.
The preceding Interval DP repair has green workflows: Sanitizers, Ubuntu.
Pending at the pre-commit observation: Windows, Coverage, macOS.
This completes registration, not qualification, of the four native
polymorphic gates. No new numerical kernel, dependency change, local
full build or apply-format.

## 2026-12-26 — Native polymorphic factory qualification gates

After registering all four validated physical patch backends, test the
actual FunctionModelFactory recovered through each scalar handle and
through a zero-output vector handle. One typed regression with four
registered cases checks native number, zero, constant, coordinate,
projection, identity and vector construction; nonaffine generic scalar
and vector function construction; and preservation of the dynamic
native patch type and precision. Empty vector construction and empty
generic functions exercise the typed prototype. No new kernels or
factory implementations, no dependency change or format operation. The
preceding Interval MP gate had macOS, Ubuntu and Sanitizers green and
Coverage/Windows pending at initial observation. Registration of these
factory gates is not evidence of full runtime qualification.

## 2026-12-26 — Actual polymorphic native operation gates

Extend the four validated Chebyshev handle regressions to arithmetic,
join, physical restriction (including invalid enlargement), partial
evaluation, embedding, Cartesian combination with empty outputs,
generic-function composition, and physical derivative/anchored
antiderivative. Use an exact affine input for calculus to avoid
claiming a derivative enclosure for an arbitrary uniform remainder.
Independent exact point expectations, dynamic type checks, precision
and input-preservation checks exercise the existing common operations.
One typed implementation and four registered cases; no numerical
kernel or dependency changes. Same-native handle-to-handle composition,
validated relations and reconditioning require separate qualification.
The preceding factory gate had four functional workflows green and
Windows pending on entry. No local full build or apply-format.

## 2026-12-26 — Same-native composition through polymorphic handles

The preceding arithmetic/domain/calculus gate is qualified 5/5. Recover
same-concrete-type outer patches at the erased scalar/vector function
boundary and delegate to the existing checked or caller-certified native
composition path. Keep ordinary generic functions and other concrete
types on their existing generic evaluation path. The multivariate
unchecked virtual calls use the native unchecked overload when available;
Chebyshev's normalized range checks are not weakened. No foreign basis
conversion, duplicated kernel or implicit precision change. One typed
regression with four cases compares native concrete and erased checked/
unchecked composition with independent dyadic point values, nonzero
outer remainder, invalid physical range, empty vector output and native
precision/representation. No dependencies, local full build or format
changes. New gate awaits CI; relations and reconditioning remain open.

## 2026-12-26 — Validated relations through native polymorphic handles

The preceding same-native composition gate is qualified 5/5. Register
one typed regression for the four validated Chebyshev backends covering
scalar handle refinement, noncontainment versus incompatibility, common
refinement of translated polynomial balls, nested physical domains and
invalid unequal-domain refinement. Exercise vector virtual relations and
both the public and concrete virtual common-refinement paths, including
zero outputs and result-size mismatch. Check independent exact dyadic
point enclosures, native dynamic types, MP precision mismatch and input
remainder preservation. No new relation kernel or change to the existing
relation contracts, dependencies or formatting. No local full build.
The new gate awaits CI; reconditioning and final F3 qualification remain
open.

## 2026-12-26 — Physical patch reconditioning in the two stored bases

Add the missing concrete physical patch adapters for error embedding and
variable abstraction, constrained by the normalized reconditioning
contract. Reuse scalar structural kernels, common vector orchestration
and exact DP box projection/product. Allocate one independent error
coordinate per vector output (not a single correlated error coordinate).
Preserve retained physical intervals, policy and precision, including
zero outputs and zero arity. Test Bounds Taylor DP/MP and all four
validated Chebyshev backends with opposite error signs, interval endpoint
checks, roundtrip, invalid axes and evaluation through the actual model
handles. Dimension-changing operations are not yet exposed on the
FunctionModel erased interface; this increment does not change it.
No new numerical kernel, dependencies, local full build or apply-format.
The preceding relation repair had four workflows green and Ubuntu pending
at initial observation. New gate awaits CI.

## 2026-12-27 — Reconditioning through erased function model handles

The physical reconditioning checkpoint 6d285b7 is qualified on all five
functional workflows. Expose error embedding and variable abstraction
on validated multivariate scalar/vector FunctionModel handles. Extend
the common interface with optional virtual capabilities (explicit
logic_error for unsupported models, not new pure virtual requirements)
and delegate from both mixins through shared capability-checked helpers
to the concrete physical patch operations. Keep nonvalidated and
univariate handle APIs unchanged. Preserve basis, native precision,
independent vector errors and exact DP domains. Extend the existing
six-backend regression with actual erased dimension-changing calls,
concrete model identity, independent numerical values, roundtrip, empty
outputs, zero arity, invalid axes and input preservation. No new kernel,
dependency changes, local full build or apply-format. The new checkpoint
awaits CI; final F3 qualification and downstream compatibility remain
open.

## 2026-12-27 — Selectable physical range and empty handle precision gate

The cumulative reconditioning checkpoint is qualified on all five
functional workflows. Audit the selectable range contract on actual
scalar/vector FunctionModel handles: the normalized range tests do not
by themselves exercise the virtual dispatch. During the audit, identify
a basis-independent defect: VectorFunctionModel::precision() accesses
component zero even for an empty model. Read the native precision via
the vector algebra interface, with a typed-value-prototype default for
existing implementations and a direct concrete precision query in the
common mixin. No new pure virtual requirement or numerical kernel.
Exercise six backends (Bounds Taylor DP/MP and Bounds/Interval Chebyshev
DP/MP) with independent dyadic range expectations, all three bounding
methods, physical subboxes, invalid requests, empty outputs, precision
and input preservation. The test stores vector range results before
accessing their components. No dependency changes, local full build,
apply-format or downstream propagation. The interface change requires
recompilation; binary compatibility is not claimed. Raw remains
suspended, final F3 qualification remains open.

## 2026-12-27 — F3 shared physical contract audit

The existing Taylor Bounds DP/MP physical contract registers eleven
common cases. The Chebyshev-specific kernel and handle tests do not
substitute for running that identical fixture on the new stored basis.
Register all eleven reference cases unchanged for the four validated
Chebyshev Bounds/Interval DP/MP patches in a separate CTest executable.
Use native trivial sweeping and MP128; the fixture checks enclosure
semantics rather than equal coefficients or rounding paths. No new
numerical kernel or API; no changes to reference Taylor cases, shared
assertions, dependencies or workflows. This is a parity gate, not a
claim of complete F3 coverage. Raw, Python parity and Format must remain
explicitly tracked; F4/F5/F6 are not advanced. The preceding selectable
range gate has three green workflows and two pending at entry.

## 2026-12-27 — F3 normalized Python bindings

The shared physical contract exposed two defects in generic conversion:
interval coefficient storage was mistaken for an interval-valued numeric
interface, and erased native algebra arguments were not dispatched to
physical composition. The corrective changes preserve all 44 cases;
Ubuntu and macOS are green at the cumulative correction when starting
this increment. Reuse the existing normalized Python binding templates
for all four validated Bounds/Interval Chebyshev variants. Adapt the
coefficient setter through a checked native mutation (no mutable
Chebyshev expansion), and read native indices, properties and primitives
through the common contracts. The Python smoke test checks exposed types,
precision, native coefficient mutation, approximation, calculus,
composition and reconditioning without duplicating C++ numerical tests.
No physical Chebyshev Python classes yet, no coefficient floating-point
backend, no dependency changes, no local build or apply-format.

## 2026-12-27 — F3 physical Python bindings

Share the existing Bounds-valued physical scalar/vector Python binding
implementation with Taylor, independent of stored coefficient type. Move
that template into a common header, register the four Chebyshev patch
pairs in separate DP/MP translation units, and expose the existing
physical certified approximation and reconditioning operations. Route
native coefficient mutation through the validated model setter, and
select single-valued function export by NumericType rather than stored
coefficient type. Python smoke tests cover native return types,
coefficient mutation, construction, evaluation, composition, calculus,
export and independent error coordinates. No new numerical kernel or
new dependencies. Prior normalized Python tests are green on Ubuntu
Debug; remaining cross-platform qualification is separate. Per the
user's clarification, Format is not a gate between F3 and F4 while
both phases continue in Function; defer apply-format until needed at
repository exit/propagation. No local full build or apply-format.

## 2026-12-27 — F3 shared normalized model contract

The normalized vector splitting checkpoint e5d1e07 has four functional
workflows green; Ubuntu is pending at entry. Register the existing twelve
normalized polynomial-model semantic cases unchanged for the four
Chebyshev Bounds/Interval DP/MP models. Use the same threshold policies
and MP128 as the Taylor reference fixture. Also instantiate the existing
validated coefficient-uncertainty case for each backend. Keep the
reference fixture and Taylor registrations unchanged. The separate
CTest executable isolates the common contract from the basis-specific
tests; it checks mathematical enclosures, not identical coefficients or
rounding paths. No new numerical kernel, dependencies, workflow changes,
local full build or apply-format. The new checkpoint is not yet qualified.

## 2026-12-27 — Native Chebyshev C++ and Python tutorials

The shared normalized model gate a459b35 is green on macOS, Coverage
and Sanitizers; Ubuntu and Windows are pending at entry. Add parallel
installed tutorial sections for the four validated Chebyshev
Bounds/Interval DP/MP128 backends. Demonstrate the actual stored
Chebyshev modes of t^2, normalized versus physical coordinates,
differentiation of the exact polynomial before adding a uniform
value remainder, selectable native/Bernstein/combined bounding and
vector splitting. Compare the same independently derived dyadic
point and range enclosures in both languages; no basis conversion
is implicit and the bounding choice does not change storage.
Keep all existing Taylor tutorial sections. No production kernel,
API, dependency or workflow changes. No local full build or
apply-format. This is preparation for the F4 usability/qualification
work while the functional F3 gate is still open, not a phase closure.

## 2026-12-27 — F4 native model child-reuse benchmark preparation

The normalized contract checkpoint a459b35 and vector splitting
checkpoint e5d1e07 are qualified on all five functional workflows.
The tutorial checkpoint a81d88d has four green workflows, Windows
pending at entry. Add a local Release benchmark crossing actual
Bounds Taylor/Chebyshev Function patches, DP/MP128, two explicit
approximation methods, two coupled functions, two dimensions and
three grades. Measure parent build, restriction versus reconstruction
on an identical exact physical child, and separate native/Bernstein
bounds. Report native midpoint-polynomial error (coefficient radii
plus uniform remainder), actual degree, terms and range quality
separately. Independent interval point overlap is diagnostic only.
No benchmark execution in CI, production changes, dependencies,
apply-format or downstream propagation. Equal-error search and
independent derivative certificates remain separate. F3 remains
open until the final gate and treatment of suspended coefficient
variants are explicit; this benchmark prepares F4.

## 2026-12-27 — F4 equal certified accuracy campaign

Fixed-grade checkpoint fe1ff90 is qualified on all five functional
workflows; the maintainer supplied the complete local fixed-grade output.
The observed error certificates favor Chebyshev storage, while restriction
is usually cheaper but retains the parent accuracy bound. Compare at the
same absolute midpoint-error budget before choosing a storage policy.
Share the fixed-grade construction, accuracy, diagnostic and timing helpers
with the new local benchmark_native_model_accuracy target. Use independent
parent/child first-hit searches on grades 2,4,6,8,10, budgets 2^-4 through
2^-16, native precision comparisons, explicit misses and child reuse
eligibility. Measure search, successful selected construction,
restriction plus check and range stages separately. No production kernel,
dependency or workflow changes; no local build or benchmark measurements
by the assistant. F3 closure and remaining F4 tasks are separate.

## 2026-12-27 — F4 independent approximation/sweeping grade diagnostic

The maintainer's equal-budget run at 4cffd49 completed all 128
configurations. Taylor storage certified 48/64 parents and 56/64
rebuilt children; Chebyshev storage 58/64 and 62/64. DP and MP128
selected the same grades and hit/miss outcomes. Reuse was usually
cheaper but repeated Bernstein queries can favor reconstruction.
The five functional workflows at 4cffd49 are green. Investigate the
remaining tanh/d4 misses with independent outer and sweep degrees
6,8,10,12,14, both methods and Bounds DP bases, exact parent and
child, native input bounding and certificate depth 4. Record the
scalar analytic bound separately from the final remainder,
coefficient radii and total midpoint certificate, without claiming
an additive error decomposition. No output Bernstein queries in
this diagnostic. Share argument construction, certificate and
point diagnostics with the previous benchmarks, preserve their
configuration and timing semantics. New local benchmark only;
no production, dependency, workflow, formatting or propagation changes.
Local results and the independent derivative-model and Interval
qualification work remain open.

## 2026-12-27 — F4 input bounding before approximation

The local independent-degree diagnostic at acc1c3f completed all
200 configurations. A higher outer degree at fixed sweep grade can
worsen the final certificate even as its scalar certificate improves.
The Native input ranges exceed the exact physical ranges; investigate
whether tighter certified input bounds improve the final certificate
and cost. Add a local benchmark crossing Native and Bernstein
depths 0/2 with the same 200 independent-degree configurations.
Validate certified input containment of exact attained extrema,
and recompute the scalar certificate on the exact range as a
reference only. The public approximation receives the chosen
certified range policy, never the oracle. Time input bound separately
and full approximation including input bounding; no double counting.
Reuse shared tanh scalar certificate and other benchmark helpers.
No output Bernstein, production kernel, dependency, workflow,
formatting or propagation changes. DP only for this targeted
diagnostic; independent derivative and Interval campaigns and
Chebyshev composition profiling remain open. Local build and
measurements are for the maintainer.

## 2026-12-27 — F4 native composition and product kernel profile

Input bounding checkpoint 2299f6a is qualified on all five functional
workflows and the maintainer supplied its complete local results.
Bernstein/0 and /2 gave the same exact inner ranges on this multiaffine
workload. Improved scalar bounds do not imply monotone final model
certificates; best successful times at tight budgets improved materially.
Target the higher cost of native Chebyshev multivariate composition.
Add a local benchmark separating input bound, scalar interpolation,
actual prepared-source Clenshaw and full public approximation, requiring
structural equality. Compare representative sparse/dense model products
and addition on the real benchmark operands, with separate raw
Chebyshev polynomial product, propagated error and prepared sweeping.
The microbenchmarks are not a trace of intermediate recurrence steps
and do not establish an additive attribution. Report degree and terms
before/after sweeping. Bounds DP, two dimensions, four grades,
Chebyshev approximation, Bernstein/0 input; 136 timings, 16 quality rows.
Also disable artificial Logger wrapping in every Function benchmark
entry point and document stderr capture. No production kernels,
dependencies, workflow, formatting or downstream changes. Local build
and measurements remain for the maintainer; optimize only after evidence.

## 2026-12-27 — F4 independent certified physical derivative campaign

The tensor optimization propagated through Algebra f5cfbd9 (6/6),
Geometry 4a0ebdb (6/6) and Function e4ff62d (3/5 at entry, Windows
and Coverage pending). The local Function interleaved comparison
confirmed identical displayed quality and a 2.485x complete
approximation speedup in the representative dimension-4 grade-14
Chebyshev case. Close the targeted tensor performance investigation,
not F3/F4. Resume the independent derivative qualification work.

Add benchmark_native_model_derivative using exp and sin and their
known analytic outer derivatives exp and cos, respectively. The
same exact coupled physical inner argument supplies checked_derivative
in coordinate zero, including the nonunit child radius; its certificate
does not come from a value model's unknown remainder. Construct the
value and derivative models independently with both approximation
methods and Bounds Taylor/Chebyshev DP/MP128, d2/d4, parent/child,
Bernstein/0 input and certificate depth four. Share the prior
finite-grade first-hit selection helper without changing its grid,
budget comparison or original workload. Compare independent budgets
2^-8, 2^-12, 2^-16, search including misses, selected build and
midpoint certificate; record native ranges and independent analytic
physical-point diagnostics outside timing. No output Bernstein in
this benchmark. 192 configurations, 384 selection rows, up to 768
timing rows. This is a targeted initial derivative benchmark, not a
general derivative approximation operator or an automatic controller.
No changes to production code, dependencies or CI workflows; no
assistant-side local build or benchmark measurements, no apply-format.
Interval value/derivative campaigns and post-optimization equal-error
evaluation remain open. Raw model storage remains suspended.

## 2026-12-27 — F4 Interval coefficient counterpart of derivative campaign

Bounds derivative checkpoint 57774b8 is green on all five functional
workflows. Local Bounds output completed 384 selections, with 376
hits; the eight misses are the Taylor-storage exp/d4 parent at the
tightest budget. Chebyshev storage hits all 192 of its selections.
The derivative search median cost relative to value is about 1.057.
Extend the same independent value/derivative campaign to Interval
DP/MP128 without altering the benchmark problem or grid.

Move the shared templated construction, selection, diagnostics,
reporting and entry driver into native_model_derivative_benchmark.hpp.
Keep separate thin Bounds and Interval executables so that each
translation unit instantiates four model types, not eight. The
existing Bounds entry point retains its workload and output labels.
Add the Interval target to the common benchmark CMake list. Adapt the
shared midpoint accuracy helper to convert native interval coefficients
outward to Bounds at the same precision before adding their radii.
Similarly convert native physical evaluations for point diagnostics
when needed. Neither conversion substitutes a Bounds model for an
Interval model or modifies production arithmetic. All budget decisions
remain in the selected native precision. The new executable carries
192 configurations and 384 independent selections, with the same
grade, method, box, budget and timing semantics as Bounds. Repeat the
Bounds measurement interleaved with Interval for contemporaneous
comparison. No CI benchmark execution or workflow, kernel, dependency,
formatting or downstream changes. Local build and measurement are
for the maintainer. F3/F4 remain open and Raw model variants suspended.

## 2026-12-27 — F4 post-optimization certified accuracy frontier

Function 0f14c62 is qualified on all five functional workflows. The
local interleaved derivative comparison gave 376/384 successes in
each coefficient family, identical displayed quality, and a median
paired Interval/Bounds cost ratio of 1.102 on successful strategies.
The maintainer clarified that Interval coefficients will be needed
for integrators of differential inclusions: intrinsic uncertainty
is not merely numerical approximation error, and the higher measured
cost is acceptable. Preserve the native Interval backend and DP/MP
functional parity; deterministic workloads are not evidence for
replacing or declassifying it. Do not start inclusion integration here.

Add two thin local accuracy-frontier executables with one shared
templated driver. Reuse tanh/exp, exact coupled argument, d2/d4 and
parent/child from the earlier equal-budget benchmark. Cross both
approximation methods, Taylor/Chebyshev storage, Bounds/Interval
DP/MP128, Native/Bernstein-0 input and 12 outer/sweep candidates:
diagonal 2,4,6,8,10,12,14 and (6,10), (6,12), (8,12), (8,14), (10,12).
The original diagonal grades 2–10 remain for comparison; off-diagonal
pairs are a finite targeted grid, not a Cartesian exhaustive search.
Measure complete construction only, seven samples per candidate;
evaluate native midpoint certificate and dyadic budget flags for
2^-4 through 2^-16 outside timing, report remainder/radii/terms/native
range and three independent physical point checks. No output
Bernstein query; earlier campaigns establish its potentially large
cost. Use ex-post budget envelope and Pareto analysis (time, error,
term count as a proxy, not memory), not an automatic selector or
measured search cost. Preserve the original equal-accuracy executable
and its first-hit, restriction and range timing definitions. Share
outward physical evaluation for diagnostic point checks with the
independent derivative campaign, without changing production model
representation or native precision. 1536 timing and 1536 quality rows
per family; no workflow, kernel, dependency or default changes.
Local build and measurements remain with the maintainer. F3/F4 remain
open, validated floating-point coefficient variants suspended.

## 2026-12-27 — F3/F4 final contract audit: physical reference registrations

The post-optimization frontier checkpoint 461de27 is qualified on all
five functional workflows, including the macOS Debug C++ and Python
tests and the installed Release C++ and Python tutorials. The local
Bounds and Interval frontier runs completed. No further combinatorial
benchmark or production optimization is required by these results.

The current Taylor Bounds DP and MP physical contract registers
fourteen common cases in its dp_contract and mp_contract variants.
Direct comparison of registration lists identifies five of these
cases not registered in the Chebyshev physical contract: physical
restriction, composition and calculus, physical Jacobian, normalized
representation, and physical polynomial export. Chebyshev already
registers nine of the fourteen plus two additional uncertainty cases.
Existing Chebyshev-specific tests cover related operations, but cannot
substitute for executing the unchanged reference assertions. Register
the five missing cases for each of the four Chebyshev Bounds/Interval
DP/MP128 variants, extending the shared physical gate from 44 to 64
cases. Preserve all eleven existing cases (including the two
uncertainty cases), fixture, reference Taylor registrations and
assertions; use the same native trivial sweeping and precision.
No production changes, dependency updates, workflow changes, benchmark
runs or apply-format. Any newly exposed failure must be diagnosed
without weakening the reference contract. The gate remains pending on
the new tip. Raw is still suspended; this does not assert full F6
equivalence or authorize downstream migration. Finish the F3/F4
audit before F5.

## 2026-12-27 — F4 semantic qualification of independent physical derivatives

The local independent exp/sin benchmark used overlap diagnostics, not
a standalone CTest gate. Add a common semantic fixture for the eight
active validated Taylor/Chebyshev Bounds/Interval DP/MP128 backends.
Verify exp and sin and additionally tanh, using two exact physical
charts (child radius one half) and both explicit approximation
methods. The value approximation uses degree four; the independent
derivative uses degree six and sweep eight. For tanh construct a new
certified auxiliary tanh and use the analytic identity 1-tanh^2,
then multiply by the checked exact inner derivative. This is
validated arithmetic on an independently approximated derivative
expression, not differentiation of a value remainder or a new
general derivative approximation API.

Check pointwise containment of independent analytic enclosures,
native range containment at those points, nonvacuous point widths,
native precision/domain, degree limit, rejection of checked
differentiation of uncertain value models, and restriction of a
certified parent derivative to the child against the independent
analytic reference. Sixteen separately registered fixture cases
(two per backend) in a dedicated CTest executable, with no production
or existing-test changes and no performance measurements in CI.
The preceding 94fe6c9 physical reference gate was 3/5 functional
green (Windows and Sanitizers pending) at entry. Neither this
increment nor the preceding green subset closes F3/F4 before
qualification. Raw remains suspended and Format deferred.

## 2026-12-27 — F3/F4 audit: Python approximation input bounding

The independent physical derivative regression is now qualified on
all five functional workflows, including the macOS Debug C++ and
Python tests and installed Release tutorials. The previous missing
Interval Taylor multifunction include is resolved without modifying
the fixture or its assertions.

A direct comparison of the public C++ approximation overloads and
the common Python name dispatchers reveals a remaining interface gap:
Python exposes explicit output range bounding but cannot select the
input-range certificate used by approximation. All 20 registered
normalized/physical model overload groups share the same three
dispatchers. Extend their existing signatures with trailing
bounding_method (default Native) and subdivision_depth (default 0)
and forward these to the existing C++ unary, binary and graded
overloads. Do not duplicate numeric kernels or change the default.
Preserve existing positional/keyword calls, return types and precision.

Add a binding smoke test only, using normalized Taylor Bounds DP and
physical Chebyshev Bounds MP128. Reuse the already qualified C++
positive quartic scenario: Native cannot establish positivity;
Bernstein/Combined subdivision can. Exercise log, div and negative
integer pow, check enclosed reference, physical domain, MP bits and
default-vs-explicit Native equality. The C++ matrix remains the
numerical qualification; do not replicate it in Python. No new
benchmark measurements, production arithmetic, dependencies or
workflows. Format remains deferred in Function.

F5 preparation: the pinned Algebra Bernstein implementation has
explicit Approximation and Bounds DP/MP instantiations but not native
Interval ones, and the certified control hull is currently Bounds-only.
This is a concrete future prerequisite for full Interval parity,
not permission to convert Interval models to Bounds or duplicate
Bernstein arithmetic. Retain the common normalized chart [-1,1]^n
at Function boundaries and map to the native Bernstein [0,1]^n
coordinate exactly once. Native tensor control indices and degree
reduction must not be reinterpreted as sparse Taylor modes or use
ordinary total-degree sweeping without a sound certificate.
The broader three-basis performance and memory gate remains open.

## 2026-12-27 — F3/F4 audit: equivalent installed approximation tutorials

The preceding Python input-bound binding checkpoint ac37ab6 is green
on macOS and Coverage at entry, with Ubuntu, Windows and Sanitizers
still running. Continue the same Function work without waiting for
pending CI; retain the final functional gate and prioritize failures.

Add an equivalent C++/Python installed tutorial section for the
independence of stored basis, approximation and input bounding.
Use a Chebyshev Bounds DP physical patch on [2,6], t=(x-4)/2,
and g=(t^2-1/4)^2+1/8. Native cannot certify positivity; Bernstein
subdivision depth two certifies it and permits a Taylor approximation
of log(g) without changing the stored Chebyshev basis. Verify the
analytic point enclosure log(1/8) at x=5.

Restrict the exact affine t to [3,4] (radius 1/2), check dt/dx=1/2,
construct exp(t) with the Chebyshev approximation method at degree
four and its independent analytic outer derivative exp(t) with the
Taylor method at degree six; multiply the latter by the checked exact
inner derivative. Verify child domains and analytic enclosures at
x=7/2. No differentiation of a value remainder, no numeric kernel
duplication, no new benchmark or Cartesian Python test campaign.
Update the tutorial README. Existing examples and tests stay intact.
No production, dependencies, workflow or formatting changes.

This completes the intended executable tutorial extension for the
F3/F4 audit, subject to actual CI qualification. The next development
prerequisite is native Interval Bernstein support in Algebra, as
identified in the preceding audit. The current Function tip must
be qualified and the maintainer's Format gate reconciled before
leaving the repository. No F5 implementation or downstream migration
in this commit. The three-basis memory/accuracy comparison remains
an F5b/F6 gate, and validated floating-point coefficient model
development remains suspended.

## 2026-12-27 — Explicit mathematical bounding methods (first migration increment)

The maintainer rejected the ambiguous Native selector. It was never
an approximation method: Taylor range() completes separable monomial
squares and charges the remaining magnitudes; Chebyshev range() uses
the sum of magnitudes of nonconstant unit-bounded tensor modes.
These are different algorithms. Introduce explicit CoefficientSum
and Quadratic choices, independent of stored basis and approximation
method, alongside Bernstein. CoefficientSum means a constant enclosure
plus the sum of magnitudes of other modes, in the stored unit-bounded
basis; it is not numerically invariant across basis conversions.
Quadratic operates on monomials and uses the existing native Taylor
arithmetic. For Chebyshev the native Algebra to_monomial conversion
encloses the polynomial at the selected precision; it does not change
the stored representation. Both kernels are shared in Function;
the legacy Taylor and Chebyshev range() defaults delegate to the
corresponding mathematical kernel. The independent Algebra polynomial
range API remains unchanged. Remainder is accounted for once. On
subboxes use the existing certified affine pullbacks. Fix scalar and
vector physical forwarding so new selectors are not misinterpreted
as the legacy intersection. Expose both enum values in Python.
No new approximation kernels or precision conversions.

The Native and Combined enum values remain temporarily for source
compatibility and to avoid changing legacy default behavior during
this migration; they are not the intended final mathematical policy.
Next: explicit composition of bounding certificates (intersection
with named constituents), migrate public calls, default policies,
tutorials and benchmark labels, then retire the ambiguous selectors.
Historical Native measurements retain their original per-basis meaning.
For Bernstein storage, define the certified convex hull explicitly
and implement the other methods using sound temporary transforms,
without interpreting dense control indices as sparse monomials.

Add a common C++ regression for Taylor/Chebyshev Bounds/Interval
DP/MP128, direct normalized and scalar/vector physical range, child
ranges, explicit subdivision-depth rejection, approximation input
dispatch, precision and nonmutation. A simple exact square with
uniform error distinguishes the two algorithms in Taylor storage.
No performance claims or benchmark runs, no dependency/workflow
changes. F3/F4 closure now includes explicit bounding migration;
F5 is not started. Format remains deferred during consecutive
Function work.

## Python certified-approximation binding smoke tests (2026-12-27)

Keep C++ responsible for numerical correctness and the full operator,
method, coefficient and precision matrix. The existing
`test_polynomial_approximation.cpp` qualifies the normalized dispatcher
on all ten registered coefficient/precision/basis combinations, including
signed branches, endpoints, domain rejection and certificate limits;
its physical-dispatch test qualifies the six Taylor variants.

In the shared Python approximation fixture, exercise the three distinct
registered overloads once per model (unary, binary and integer-graded),
and every remaining operator name once on a representative Raw DP model.
Use both approximation enums across these calls. Preserve result type,
physical domain, native Interval conversion, actual MP bits and a simple
inclusion check. Exercise default/keyword call forms, unknown names in
all three dispatchers, unsupported model types and exception translation
on the representative binding. Do not duplicate the C++ endpoint,
domain-error and signed-branch matrix. Other binding fixtures remain
unchanged pending individual coverage audit. No production, C++ test,
workflow or dependency changes; no local timing claim.

## Separate normalized sweeping numerics from Python binding coverage (2026-12-27)

The existing C++ accuracy-control and graded-product regressions cover
basic sweeping and multiplication. The normalized Python fixture also
qualified one-off versus persistent policies, sampled inclusion after
sweeping, and the degree cap on both certified approximation methods
across five Taylor coefficient/precision variants. The latter complete
scenario was not identified in a single existing C++ regression.
Transfer it to a separate C++ test executable, retaining all five
sample points for the swept polynomial and three for each approximation,
the original error and degree checks, and threshold removal. This is
a relocation of the numerical campaign, not a weakening of it.

In Python retain the constructor keyword, per-backend sweeper object
round-trip, explicit and stored sweeper calls, essential degree/error
and one-point inclusion checks, nonmutation, native MP threshold bits
and mismatched-precision exception checks. Exercise approximation with
a graded policy on one representative Interval MP128 binding rather
than all ten method/backend combinations. Keep the existing symbolic,
physical and calculus fixtures for separate audit. No production code,
dependency or workflow changes; no local timing measurement.

## Separate normalized calculus numerics from Python binding coverage (2026-12-27)

Audit the six Taylor variants in the normalized calculus, exact
restriction and derivative Python fixtures against
`test_taylor_model.cpp`: `test_derivative_contract` already exercises
both precision and all three coefficient families, including both
partial derivatives, gradients on boxes, uniform and coefficient
uncertainty rejection, bad indices and domain checks.
`test_compose` covers checked scalar/vector composition, both explicit
certificates and zero-arity input; `test_bernstein_subbox_range`
covers exact subbox validation and degenerate charts. Extend scalar and
vector composition with analytic endpoint checks, and add an affine
calculus regression to the existing C++ test executable for the
remaining numerical cases: partial substitution with uncertainty,
primitive at positive/negative/zero points, composition with independent
inner and outer errors, split child boundary agreement, exact full,
asymmetric and degenerate pullbacks. One templated fixture on Raw,
Bounds and Interval DP/MP128. Retain the original inclusion references.

Python exercises each registered calculus/result overload with a simple
representative value; preserve scalar/vector list dispatch, tuple
conversion, empty sequences, distinct DP box and native endpoint-pair
restriction overloads, and type, shape, MP precision and exception
translation checks. Numerical endpoint and error matrices belong to C++.
No production, CMake, workflow or dependency changes. No local timing
or compilation claim; new C++ regression and Python suite remain to
be qualified. Physical fixtures and the explicit bounding migration
remain open.

## Separate physical vector partition numerics from Python binding smoke tests (2026-12-27)

The existing physical common contract tests scalar restriction, splitting
and substitution, and vector structure and Cartesian product. The Python
physical partition fixture additionally checked vector child values, fixed
coordinates, both primitive forms, embedded scalar/vector models and all
four scalar/vector Cartesian-product overloads. Extend the common C++
contract with the full component-wise affine/domain checks and register
it on the four Taylor Raw/Bounds DP/MP128 variants exercised by that
fixture. Use independent exact dyadic reference values. No additional
test executable, production implementation or dependency.

Retain Python calls for each registered overload and backend, returned
types, domains, shape, a representative component and existing exception
translation checks. Evaluate each split child only once instead of once
per component. The anchor zero and every component of each primitive and
Cartesian-product overload are qualified in C++. Retain other physical
bridge, mixed arithmetic, replacement and Interval-specific fixtures
until individually audited. This is a scoped numerical qualification
transfer; do not claim that the full Python audit is complete or that
the total runtime improved without measurement.

## Separate ordinary physical elementary numerics from Python binding smoke tests (2026-12-27)

The existing C++ elementary function tests qualify ordinary Taylor
operations and approximation certificates, but the complete physical
graded-sweeper/nonzero-remainder sample matrix in the two Python
fixtures was not identified in C++. Move the three-point inclusion
checks to the existing common physical contract, with independently
specified dyadic input enclosures (including the uniform remainder).
Register ordinary sqr/rec/exp/log/sqrt/sin/cos/tan/tanh for Raw/Bounds
DP/MP128 and ordinary asin/acos/atan/sigmoid/softplus plus both closed
inverse-circular endpoints and invalid-domain rejection for the three
original non-legacy-DP backends. Preserve domain, actual precision,
input error and all original analytic reference intervals.

Python retains one representative point per operator per exposed
backend, result type, physical domain, precision, input error and
representative exception translation; it also exercises the endpoint
call on each inverse-circular binding. The two fixtures reduce sampled
model evaluations from 171 to 57, with the original numerical
checks retained in C++. The signed-power/order and Interval-specific
fixtures are not changed in this increment. No production code,
dependency, workflow, CMake or local compilation changes. The new
C++ tests require CI qualification; no performance measurement claim.

## Basis-independent named Taylor and Chebyshev bounding (2026-12-27)

Resume the F3/F4 production roadmap rather than extending the standalone
Python test cleanup. Replace the intermediate Quadratic and CoefficientSum
enumerators with Taylor and Chebyshev without aliases. Taylor retains the
existing monomial square-completion kernel. Chebyshev always means the
constant enclosure plus magnitudes of nonconstant Chebyshev modes, not
monomial magnitudes. Native Chebyshev storage takes the direct path; native
Taylor storage uses Algebra's certified tensor monomial-to-Chebyshev
conversion on a temporary expansion. Bounds and Interval retain their
coefficient families and actual precision; Raw uses outward Bounds for
the conversion. The original uniform error is added once. No model
mutation or changes to ordinary range defaults, physical forwarding or
existing certified subbox restriction semantics.

The parametrized C++ regression covers both methods in both stored bases
and the eight active validated coefficient/precision backends: x^2 and
x^4 distinguish basis-dependent magnitudes from the explicit algorithms,
and non-singleton coefficient uncertainty, uniform error, precision,
physical forwarding and approximation input certification are checked.
Python verifies the two new enum bindings with representative calls.
Native and Combined remain temporary compatibility choices pending
explicit intersection composition and downstream migration. No
dependency, workflow or benchmark execution changes.

## Explicit composition of named range certificates (2026-12-27)

Introduce BoundingPolicy as a nonempty ordered selection of distinct explicit
Taylor, Chebyshev and Bernstein methods. A single method has its original
semantics; several methods mean intersection of the independently certified
ranges. Reject empty, repeated and legacy Native/Combined selections; only
Bernstein receives a nonzero subdivision depth. No new mathematical method,
basis, fallback or numerical kernel. A common reduction calls the existing
method dispatcher and intersects scalar ranges or vector box components at
the original precision. Expose range(policy, depth) and exact-subbox
overloads in normalized, physical and erased scalar/vector model/patch
interfaces and the corresponding Python binding adapters. Existing single
method calls and legacy defaults remain temporarily unchanged.

The eight active backend regressions compare independent intersections
against the policy result, including full and subbox ranges, physical
scalar/vector forwarding, empty vectors, invalid selections, precision and
nonmutation. Python uses a representative range policy and validates the
selection constructor. Next migrate input certification and checked
composition to accept the selection, then remove Native/Combined and
migrate defaults and consumers. The public selection syntax is a design
choice for this increment, not a fourth axis of model configuration.
No dependency, workflow or benchmark execution change.

## Explicit bounding selection in certified approximation (2026-12-28)

Accept a single BoundingMethod or BoundingPolicy through BoundingSelection
(a variant) in the existing unary, binary and integer-graded approximation
dispatchers, including physical patches and Python. Preserve the existing
default and keyword for migration. Reuse the common policy reduction on
native validated argument bounds; the approximation kernel is unchanged.
Extend the existing positive quartic regression across the existing ten
normalized backend variants and both approximation methods, preserving
unsafe-remainder rejection, precision, and nonmutation; test singleton
equivalence and depth rejection. Add representative Python policy calls.
The next increment migrates checked composition, then removes legacy
Native/Combined choices. No dependency or workflow changes.

## Explicit bounding selection in checked normalized composition (2026-12-28)

Propagate BoundingSelection through checked scalar and vector composition
and their Python dispatchers. The common checked_arguments path validates
the selection once even for zero-arity inputs, obtains each inner range
through the existing single-method or policy dispatcher, and preserves
the common precision, dimension and unit-domain checks before calling
the existing unchecked composition kernel. Extract common policy-depth
validation into BoundingDetail::check; no new numerical reduction or
representation-specific composition path. Legacy default remains pending
migration. Extend the existing Taylor and Chebyshev composition tests
with the three-method intersection, invalid inner ranges and zero-arity
policy validation, retaining existing single-method cases. Python
exercises the policy through the existing scalar/vector sequence bindings.
No dependency or workflow changes.

## Remove implicit Combined bounding (2026-12-28)

Remove Combined from the enum, bindings and concrete range dispatch without aliases. Migrate Function tests, tutorials and benchmark to explicit Taylor/Bernstein or Chebyshev/Bernstein policies, as appropriate for the former storage. Native remains temporarily for the separate default migration. The Integration splitting benchmark still references Combined; migrate it when its Function dependency is updated, not by prematurely propagating gitlinks. No workflow or dependency change.

## Separate omitted bounding selection from mathematical methods (2026-12-28)

Preserve the ordinary range() contract when an approximation or checked
composition has no explicit bounding selection. Represent absence using
std::optional<BoundingSelection> (std::nullopt in C++, None in Python),
not a new mathematical enumerator. Keep the existing single-method and
intersection dispatch; reject nonzero Bernstein depth for an absent selection
even with zero inner components. The ordinary approximation overloads and
the normalized scalar/vector composition defaults use the absent selection.
No numerical kernel changes; the Native enumerator is temporarily retained
only for the remaining explicit range consumers and migration tests.
The next increment removes that enumerator and migrates those consumers.
Extend existing C++ regressions for equivalence of omitted and absent
selection and for invalid depth, including zero arity; representative Python
checks exercise None. No dependency or workflow changes.

## Remove Native bounding enumerator (2026-12-28)

Remove Native without aliases. Ordinary range() and omitted approximation or composition selection retain their previous contract; explicit range queries select Taylor, Chebyshev or Bernstein. Migrate tests, tutorials, binding and benchmark consumers. Integration splitting benchmark migration remains deferred until the Function dependency is updated. No dependency or workflow changes.

## F4 final bounding consumer audit and targeted comparison (2026-12-28)

Inspect the former explicit Native/Combined/Quadratic/CoefficientSum consumers at the exact published Function tip, including normalized and physical models, erased handles, Python, tests, tutorials and benchmarks. No remaining uses were found in the inspected source paths. Keep the ordinary-range benchmark label Native for historical comparison only, not as an API enumerator. Extend the existing selectable input bounding diagnostic with named Taylor, Chebyshev and two explicit intersections, preserving the original three configurations and identical mathematical workload, storage, degrees and analytic oracle. The seven selections produce 140 independent input timings and 1400 approximation timings; the latter already include the bound cost. This is a targeted DP comparison, not a qualification of every possible precision, workload or policy. Measurements are performed by the maintainer locally; no workflow changes. No change to public API or numerical kernels. F5 and F6 remain separate: the Bernstein model and direct certified approximation, common three-axis configuration and presets, validated basis conversion and equivalence must still be completed.

## F6a: independent model configuration (2026-12-28)

Introduce the lightweight PolynomialModelConfiguration value and PolynomialBasis enum. Move the existing ApproximationMethod definition into the shared configuration header without changing its values; retain its existing inclusion and Python name. A configuration independently specifies approximation, storage basis, explicit bounding selection and Bernstein subdivision depth. The Taylor and Chebyshev presets construct the same value as their explicit triples. No precision, coefficient type, sweeper or degree is stored in this configuration. Bernstein remains available as bounding, not as storage or approximation; requesting the reserved Bernstein basis throws, and unknown enum values and incompatible subdivision depths are rejected. No default changes. C++ tests cover the twelve elementary combinations, intersections, presets and rejection; Python exercises a representative mixed configuration. This increment defines and validates the value contract only: factory construction, consumption by approximation, certified model conversion and end-to-end equivalence remain subsequent F6a work. No dependency or workflow changes.

## F6a: certified normalized basis conversion (2026-12-28)

Introduce explicit `to_chebyshev_model` and `to_taylor_model` for validated Bounds and directed-Interval coefficients, in DP and MP. Reuse Algebra's native outward-rounded polynomial basis transforms, retaining the actual coefficient precision and copying the uniform remainder independently. Import the monomial expansion under a trivial sweeper, then restore the original policy, to avoid a second degree or error budget during conversion. Coefficient enclosure dependency may be lost by a basis change; no equality of interval widths or correlation preservation is claimed. C++ regression covers both directions, a nonzero remainder, interval uncertainty, a tensor cross term, native T2, strict policy preservation, zero-dimensional models and native precision. Physical and vector conversion, factory consumption and Python exposure remain separate increments. No changes to dependencies, workflows or defaults.

## F6a: physical and vector basis conversion (2026-12-28)

Extend the scalar normalized conversion with one shared componentwise vector adapter retaining zero-element characteristics, including empty outputs. Expose explicit physical `to_chebyshev_patch` and `to_taylor_patch` overloads for scalar and vector patches: reuse the normalized conversion and copy the original DP domain, never rescale or export to a physical monomial polynomial. Retain the actual coefficient precision, component remainders and stored policies. C++ tests use a non-unit two-dimensional domain and independent analytic point values, check rejection of a point outside the domain, component-specific errors and empty-vector domain/precision metadata across Bounds/Interval and DP/MP128. No change to numerical kernels, dependencies, defaults or workflows. Erased factory dispatch and configuration consumption remain separate.

## F6a: configured construction boundary (2026-12-28)

Introduce `ConfiguredPolynomialModelFactory<C>` as a runtime storage-basis dispatch boundary with a typed consumer. A single dispatch selects the concrete validated model; the consumer may execute an entire algorithm in the selected algebra and return a common result or void. The configuration and existing numeric policy remain independent; no variant of individual arithmetic operations, new erased hierarchy or implicit conversion between single-valued functions and interval multifunctors. Exact normalized zero and physical scalar zero/coordinate and vector identity/zeros reuse existing constructors, including empty outputs. No approximation or bound is computed by these exact constructors. C++ tests select each storage independently from the other two mathematical axes, with Bounds/Interval DP/MP128, native type checks, actual precision, physical domain and analytic coordinate values. Configured approximation dispatch and full end-to-end equivalence remain subsequent increments. No changes to defaults, dependencies or workflows.

## F6a: consume the configured approximation and bounding choices (2026-12-28)

Add `configured_polynomial_operations.hpp`: `configured_range` for complete domains and subboxes of normalized models and scalar/vector physical patches, and `approximate` overloads taking `PolynomialModelConfiguration` for unary, integer power/root and binary operations. Check the actual stored basis against the configuration at the typed boundary and reject mismatches, including empty vector patches; do not silently convert or select a different basis. Forward the approximation method, bounding selection and Bernstein depth to the existing certified dispatchers; approximation degree and certificate depth remain independent. Standalone range does not consume an approximation choice. No new numeric kernels or defaults. End-to-end C++ regression exercises all 12 elementary configurations with both coefficient families and DP/MP128, explicit dispatch equivalence, analytic logarithm enclosure, intersections, subboxes, invalid storage and singular-domain rejection, and empty vector range metadata. Additional Python exposure and final gate remain open.

## F6a: configured operation Python bindings (2026-12-28)

Expose configuration-taking unary, binary and integer-graded `approximate` overloads for the supported normalized and scalar physical Bounds/Interval models, forwarding the existing audited Python operator-name dispatchers after checking storage compatibility. Expose `configured_range` for complete domains and subboxes on normalized models and scalar/vector physical patches, reusing native endpoint conversion and the configured C++ range contract. No duplicate operator registry, no implicit basis conversion, no change to legacy overloads or numeric defaults. Smoke tests exercise configured approximation, mismatch rejection, range, native result type, physical domain and MP128 precision; the exhaustive matrix remains C++. Factory construction and explicit basis conversion bindings remain a separate increment.

## F6a: configured factory and explicit conversion Python bindings (2026-12-28)

Expose the existing configured factory for Bounds and directed-Interval in DP and MP, accepting either the existing sweeper or native precision (trivial sweeper). A single typed C++ dispatch returns an owning Python object of its registered concrete class; no new numerical backend or representation variant is introduced. Expose both explicit normalized scalar and scalar/vector physical basis conversions, with the original coefficient family and precision. Smoke tests exercise DP Bounds normalized conversion and MP128 Interval physical scalar/vector and empty-output construction; preserve domain and actual precision. The C++ matrix remains authoritative. No dependency or default changes.

## F6a: configured construction tutorials (2026-12-28)

Add executable C++ and Python examples selecting Chebyshev storage, Taylor approximation and Bernstein bounding independently, using the configured factory and existing positivity certificate for a logarithm. Demonstrate explicit roundtrip basis conversion and preserve the physical DP domain and native precision. No new numerical path or change to defaults. Format is deferred until completion of Bernstein (F5/F6b), not a gate for F6a/M1a; functional qualification remains mandatory.

## F6a: public module integration audit (2026-12-28)

Expose configuration, explicit basis conversion, configured construction and configured operations together through the public `ariadne-function.hpp` umbrella. The existing end-to-end C++ configuration matrix now obtains the configured API through that public header rather than directly including the implementation header. This is additive; no new arithmetic paths, no implicit conversion, no change to default range or approximation behavior, no dependency changes. The preceding cumulative tip passed all 18 functional checks, including Python and tutorials. This increment still requires its own CI qualification. Format remains deferred until F5/F6b. Raw coefficient models remain outside the configured two-basis contract. No downstream propagation is performed here.

## F6a: configured composition contract (2026-12-28)

The public API audit identified that physical ordinary composition can use a default codomain/normalized range even when the caller has selected an explicit bounding policy. Add `configured_compose` for native normalized scalar/vector models and scalar/vector physical patches. Reuse the common normalized checked argument certificate and existing unchecked numerical composition, with one common inner check for vector outputs and typed empty-output metadata. Physical composition reuses native normalization once, then certifies the normalized inner model range with the selected method/intersection and Bernstein depth; it may conservatively reject an admissible image if that enclosure is too wide. No MP-to-DP certificate conversion, no new numerical kernel, no change to ordinary composition or its defaults, and no G4 evidence collection. C++ coverage exercises both bases and coefficient families in DP/MP128, independently known scalar/vector values, distinct physical domains, empty outputs, range rejection, basis mismatch and incompatible MP precision. Python exposure of the new configured composition overload remains open.

## F6a: configured composition Python bindings (2026-12-28)

Expose configured composition for both validated bases and coefficient families in DP/MP. Physical scalar/vector overloads delegate directly to the configured C++ contract; normalized Python lists reuse the existing checked sequence adapter, including its nonempty outer-list requirement (untyped empty lists lack model characteristics). A typed empty physical patch retains its domain and precision. Smoke tests exercise the explicit Bernstein certificate on a nontrivial normalized Chebyshev composition, scalar/vector results, mismatched basis rejection and MP128 physical Taylor composition with empty output. No numerical kernels or default behavior are changed. This completes the planned F6a implementation scope; only cumulative functional qualification and closure remain. Format deferred until F6b.

## F5a: native Bernstein model foundation (2026-12-29)

The Algebra Interval prerequisite and propagation through Geometry are qualified (19/19, 19/19); Function baseline 55310e0 is 18/18. Introduce a standalone BernsteinModel<ValidatedTag,C> with native dense Bernstein storage, Bounds/Interval DP/MP, separate uniform error and the Function chart [-1,1]^n. The Algebra tensor remains on [0,1]^n; checked evaluation maps the arguments once with outward arithmetic. Native coordinate control points are -1 and +1, physical scaling uses the DP interval's midpoint and half-width, and the native convex hull adds the uniform error once. Reuse shared validated coefficient boundaries and checks, extracting them from Chebyshev without changing its public behavior or error messages. Tests cover both coefficient families, DP/MP128, native coefficients, tensor product/square imported from Algebra, uncertainty, remainder, affine scaling, nullary and invalid arguments. This is the construction/evaluation/range foundation, not full model arithmetic, simplification, composition, selectable bounding, patch or approximation support. No Python, configured factory, defaults, G4 or dependency changes. Format remains deferred until F6b.

## F5a: certified native Bernstein arithmetic (2026-12-29)

Implement native addition, subtraction, multiplication, scalar arithmetic (including division by a nonzero scalar enclosure), in-place operations, halving, square and nonnegative integer powers. Use the existing Algebra control-tensor operations, native coefficient uncertainty and the shared graded-algebra power algorithm. Extract the uniform product error formula from Chebyshev into a shared validated-model helper: for polynomial parts p,q and independent errors e,f, charge e*||q|| + f*||p|| + e*f using certified native polynomial norms. No conversion of stored basis or precision; reject incompatible model dimensions/precision and scalar divisors containing zero. Preserve the left model policy without applying it yet: native degree reduction and policy-driven simplification are the next F5a increment, and no coefficient is silently discarded in this foundation. Tests cover analytic values, separate nonzero remainders, uncertain and non-dyadic scalar operands, self-aliasing, nullary models and precision/domain rejection for Bounds/Interval DP/MP128. No Python, dependencies, Integration or configuration changes. Format remains deferred.

## F5a: explicit certified Bernstein simplification (2026-12-29)

The native arithmetic baseline is functionally qualified 18/18. Expose native multidegree elevation and reduction, one-axis reduction, total representation degree truncation and explicit inclusive control-magnitude sweeping. Reuse Algebra's native kernels; add the final degree-reduction residual or maximum discarded control magnitude to the original uniform error once. A total cap selects a deterministic componentwise target by decrementing the largest remaining axis degree, lowest axis on ties; no optimality claim. Do not treat dense control indices as sparse basis degrees. Elevation retains outward rounding in coefficients. Tests exercise exact elevation/reduction, nonzero residual and original error, multivariate total cap, uncertain control coefficients, max rather than sum charge, repeated/no-op operations, nullary and invalid requests for Bounds/Interval DP/MP128. Stored Sweeper replacement checks precision; automatic policy-driven simplification is not yet enabled, because sparse-mode policy semantics require a native Bernstein adapter. No Python, dependencies, configuration or Integration changes. Format deferred.

## F5a: native Bernstein sweeping policy adapter (2026-12-29)

Apply the stored policy to binary model and scalar arithmetic results, including products and natural powers, while explicit degree operations and unary negation remain unsimplified. Expose sweep/simplify with stored or explicit policy. Reuse mandatory total representation degree reduction and the native inclusive magnitude sweep, selecting the largest control magnitude strictly below an absolute threshold, or below the relative threshold using the native polynomial sup norm. For an ordinary budget, account for the mandatory reduction residual first and then the maximum discarded control magnitude; mandatory reduction can exceed the budget, existing model error is not part of it. Preserve the stored policy and commit only a checked candidate. Trivial and Null policies need no removal in dense storage. Sparse degree-dependent threshold and unrecognized policies without supported capabilities are explicitly rejected, not silently mapped to control indices; their cross-basis contract remains to be resolved in F6b. No changes to Algebra, Chebyshev, Python, dependencies or Integration. Tests cover strict thresholds, automatic versus explicit application, budget and mandatory excess, relative threshold, combined policy and rejection in Bounds/Interval DP/MP128. Format deferred.

## F5a: certified normalized Bernstein composition (2026-12-29)

Reuse Algebra's native tensor de Casteljau substitution and the shared normalized composition domain checks, including one common check for vector outputs and typed empty metadata. Convert each inner polynomial q_i from Function coordinates to the Algebra chart by (q_i+1)/2, without converting basis or sweeping intermediates. Given certified inner polynomial and represented values in [-1,1], the mean-value charge is sum_i (e_i/2)*||partial_i p|| on [0,1]^n plus the outer uniform error; do not differentiate that error. Apply the outer policy once to the complete result. Ordinary composition uses the native hull; the common domain helper accepts ordinary range for models not yet exposing selectable range and explicitly rejects unavailable selections. Selectable bounding, physical normalization and further domain operations remain subsequent increments. Tests cover independently known scalar/vector values, chart factor, nonzero inner/outer errors, distinct argument dimensions, nullary and empty metadata, domain/precision rejection and final policy application in Bounds/Interval DP/MP128. No Python, dependencies or Integration changes. Format deferred.

## F5a: native Bernstein calculus (2026-12-29)

Implement polynomial-only derivative and checked exact-polynomial derivative, with the factor 1/2 for the Function chart. Integrate with native Algebra primitive, subtract the pullback to the midpoint face and multiply by two. Preserve the uniform input remainder for centered integration; never differentiate arbitrary remainder. Apply sweeping only to final result. Tests cover both coefficient families DP/MP128. Gradient API remains a subsequent increment. No Python or dependency changes.

## F5a: Bernstein gradients and selectable bounding (2026-12-29)

Native polynomial gradient, checked exact-polynomial gradient and unchecked evaluation after independent domain certification: transform arguments once to the unit chart and multiply derivative values by one half; no sweep or differentiation of uniform remainder. Implement independent Taylor/Chebyshev/Bernstein full/subbox ranges and intersections. Bernstein uses native controls and outward affine restriction, sharing the existing subdivision/intersection kernel with the temporary Bernstein bounding path of the other model families. Taylor and Chebyshev requests convert only a temporary polynomial to centered monomials at native precision, retaining the native coefficient family and adding the remainder once. The stored basis and policy do not change. Enable explicit normalized composition bounding using the common domain check. Test analytic gradients, unswept evaluation, rejection, all three methods, intersections, subboxes, singleton and nullary, native MP working precision and selected composition in Bounds/Interval DP/MP128. No Python, dependencies or Integration changes. Physical patch operations and further parity remain subsequent work; Format deferred.

## F5a: Bernstein normalized domain operations (2026-12-29)

Expose checked restriction and half-box splitting using native affine pullbacks, preserving the original error and stored sweeping policy without a new sweep. Embed independent unused variables as degree-zero tensor axes by copying the native control coefficients, not by converting basis. Constant partial evaluation reduces the argument dimension through the existing checked composition and final policy; native vector evaluation, substitution, embedding, splitting and combination reuse common helpers including empty metadata. Add unchecked evaluation for callers independently certifying actual normalized arguments, with shape, precision and finite endpoint checks still enforced; this is not a certificate for arbitrary extrapolation. Tests cover pullbacks and singleton axes, native embedding, substitution of uncertain constants, vector/empty/nullary behavior and native precision in Bounds/Interval DP/MP128. Reconditioning and remaining model contracts and physical patch integration remain separate subsequent work. No Python, dependencies or Integration changes. Format deferred.

## F5a: native Bernstein structural reconditioning (2026-12-29)

Represent a uniform error by a new independent normalized coordinate with native control faces p-e and p+e; zero error adds an inactive axis. Abstract selected variables by reducing their degrees to zero using the existing certified final-residual kernel, then removing the inactive axes by direct control copying. Preserve the existing uniform remainder and add the reduction certificate once; this is a conservative abstraction, not an optimal fibre approximation. An independent inactive axis incurs no additional error. Preserve the stored policy without automatic sweeping in either structural operation. Reuse shared validation and vector reconditioning helpers, with independent error axes per output and typed empty metadata. Tests exercise exact dyadic embedding/recovery, multi-axis abstraction, uncertain controls, nullary and empty models, independent vector errors, invalid axes and DP/MP128 in both native coefficient families. No Python, dependencies or Integration changes. Physical patch and remaining model contracts are subsequent work. Format deferred.

## F5a: Bernstein physical patch boundary prerequisites (2026-12-29)

Reuse common homogeneous model construction for zero/constant vectors, normalized coordinates and exact-DP physical scalings, preserving typed zero prototypes. Add compatible lifecycle operations, generic validated constant construction, structural numerical equality, explicit remainder removal and the common tolerance/magnitude accessors. Expose a temporary centered monomial enclosure of the polynomial part (not its separate error), using the existing native Bernstein-to-monomial/chart kernel and retaining the native coefficient family until the Bounds export boundary. Tests in test_scaled_function_patch exercise the actual shared physical normalization, gradient scaling and physical monomial export including the remainder, and native construction/lifecycle, for Bounds/Interval DP/MP128. The dense tensor is not exposed as a sparse mode expansion. Full ScaledFunctionPatch Bernstein instantiation still needs the remaining normalized algebra/relations and storage-access contracts; no new parallel physical patch class is introduced. No Python, dependencies or Integration changes. Format deferred.
