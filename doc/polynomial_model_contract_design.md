# Polynomial model common contracts — design journal

## 2026-12-13 — Initial additive capability interface

Reference: TaylorModel at Function main f7b0d66e0db0ee9154df53a884b7fbbc32ba6e38. The objective is
functional and semantic parity of Taylor, Chebyshev and Bernstein models,
not identical storage or coefficient values. This journal records the
common functionality; basis-specific implementations will have their own
design journals.

Introduce `function/polynomial_model_concepts.hpp` with ten independent
C++20 capability concepts: construction, arithmetic, evaluation, validated
range/remainder, composition, domain operations, calculus, simplification,
elementary functions and validated relations. No existing public signature,
class, factory, Python binding or Taylor arithmetic path changes. No
dependency pin changes. Concepts are structural checks, not a proof of
mathematical validity; runtime semantic tests are mandatory.

The normalized mathematical domain is [-1,1]^n, matching TaylorModel.
A Bernstein representation may use [0,1]^n internally, with the appropriate
affine coordinate map. Properties are model-specific. Do not equate the
constant coefficient, evaluation at zero, average or gradient coefficients
across bases. Do not expose a common concrete expansion container yet.
Differentiation of a polynomial part is not a validated derivative of an
arbitrary function with an unknown uniform remainder: Taylor's current
differentiate explicitly discards that remainder. Integrals and derivatives
must document their actual contracts; shared derivative tests initially
use zero initial remainder.

Add a reusable parameterized semantic fixture in
`tests/polynomial_model_contract.hpp` and register it in the existing
Taylor test executable for validated DP and MP128. Five cases per precision
cover arithmetic/range, composition/substitution/normalized split,
polynomial calculus, remainder propagation and elementary functions.
Exact known values must lie inside the returned intervals; the tests do
not impose coefficient equality or identical rounding paths. Existing
Taylor tests remain untouched apart from adding the fixture registrations.

### Initial capability matrix

| Capability | Taylor validated DP/MP | Chebyshev model | Bernstein model |
|---|---|---|---|
| Construction | Concept and tests added | Not implemented | Not implemented |
| Arithmetic | Concept and tests added | Not implemented | Not implemented |
| Evaluation | Concept and tests added | Not implemented | Not implemented |
| Validated range/remainder | Concept and tests added | Not implemented | Not implemented |
| Composition/substitution | Concept and tests added | Not implemented | Not implemented |
| Domain operations | Concept; split test | Not implemented | Not implemented |
| Calculus | Concept; zero-remainder tests | Not implemented | Not implemented |
| Simplification | Concept; sweep preservation test | Not implemented | Not implemented |
| Elementary functions | Concept; point-value tests | Not implemented | Not implemented |
| Validated relations | Concept; consistency smoke test | Not implemented | Not implemented |

This is the first slice, not the complete Taylor public API inventory.
Remaining work includes access/iteration and basis semantics, constructors
from expansions, all numeric paradigms/coefficient types, scalar and vector
scaled function models, generic factory contracts, refinement, embedding,
discarding variables, rigorous truncation/roundoff, broader elementary
function tests and Python parity. No missing capability is implicitly waived.
Compile-time checks and semantic tests must pass before a capability is
marked verified. No forced migration of callers or new virtual interface.

## 2026-12-13 — Strict compiler warning fix

Clang 16 with `-Werror -Wshadow` rejected the shared test fixture because
its local variable `two` shadowed the namespace constant `Ariadne::two`
from `numeric/twoexp.hpp`. Rename it to `constant_two`. No test assertion,
mathematical scenario, production API, or dependency changes. CI must
confirm the fix before the shared contracts are marked verified.

## 2026-12-13 — Lifecycle, vector construction, order and reconditioning contracts

The reference commit 7d061a45025537f5247ead096bdce15ac898b22b passed Ubuntu,
macOS, Windows, Coverage and Sanitizers. Format remains the maintainer's
separate responsibility. The initial ten DP/MP contract cases therefore
have a passing CI baseline.

Add five independent capability concepts: lifecycle, vector construction
and affine scaling, validated pointwise order operations, validated
reconditioning, and accuracy control. Extend the reusable fixture with
five further cases for each precision. The new cases check copy/clear/swap
and compatible ball construction, vectors of constants/coordinates/zeros,
physical affine scalings, abs/min/max across a sign change, refinement and
inconsistency, normalized embedding and error-coordinate abstraction,
and explicit sweeping with a coarser threshold. The coarse properties are
supplied by the caller, not constructed from a Taylor-specific policy in
the common fixture. Containment checks use mathematical values rather than
coefficient identities. Simple lifecycle cases also check the reverse
containment, and the sweeping test checks a finite nonvacuous range.
The existing Taylor-specific tests remain unchanged. No production class,
API, binding, algorithm, or gitlink changes.

| Added capability | Taylor DP/MP | Chebyshev | Bernstein |
|---|---|---|---|
| Lifecycle | Concept + semantic tests; CI pending | Absent | Absent |
| Vector construction/scaling | Concept + semantic tests; CI pending | Absent | Absent |
| Pointwise order | Concept + semantic tests; CI pending | Absent | Absent |
| Reconditioning | Concept + semantic tests; CI pending | Absent | Absent |
| Accuracy control | Concept + semantic tests; CI pending | Absent | Absent |

Still to inventory and cover: basis-aware coefficient access/iteration,
representation-specific constructors, additional numeric types and
approximate paradigms, full scalar/vector scaled function patches,
factory and Python parity. The new concepts do not claim those capabilities
or require callers to change their concrete Taylor API.

## 2026-12-13 — Physical-domain scalar and vector function model contracts

The preceding lifecycle and reconditioning commit b06705b313dd25e8d7aa2cd551f3eca7c4e5ca57
is published and verified on main. Ubuntu, macOS, Coverage and Sanitizers
passed; Windows was in progress at the pre-publication audit, and Format
failed (maintainer-managed).

The existing ScaledFunctionPatch<M> and VectorScaledFunctionPatch<M>
provide the reference scalar and vector physical-domain APIs. Add four
structural concepts in polynomial_model_concepts.hpp:
PolynomialScalarFunctionModel, PolynomialVectorFunctionModel,
PolynomialFunctionModelCalculus, and PolynomialFunctionModelCreation.
Use independent scalar and vector template parameters rather than forcing
all models into ScaledFunctionPatch. The contracts use the existing
factory(prototype) creation API, not a new virtual factory hierarchy.
No production implementation, binding or existing public signature is changed.

Add tests/polynomial_function_model_contract.hpp and five parameterized
cases each for validated Taylor DP and MP128 in test_taylor_function.
Test physical coordinates on non-unit domains, restriction and subdivision,
substitution, rejection of out-of-domain evaluation and composition,
scalar/vector construction, component replacement, join and Cartesian
product combine, checked composition, physical derivatives of exact
polynomials and anchored integration, and compatible factory creation.
Values are independently calculated dyadic references, not extracted from
Taylor coefficients. The calculus contract preserves the polynomial-part
limitation of the normalized model. The checked composition contract
requires the inner codomain to fit the outer domain; it does not assert
that this check succeeds whenever the exact image is included.

These are the initial scaled-function contracts, not an exhaustive audit
of all overloads or abstract/type-erased APIs. Further work includes
function conversion, generic arithmetic and interface integration,
Jacobian and gradient semantics, all coefficient types and paradigms,
additional factory operations, and Python parity. Existing tests remain
intact. CI pending for the new cases.

## 2026-12-13 — Physical range type correction

The macOS build of 29be5a10c9e981e888105d1f09451db6eab148c7 rejected the
scalar physical-domain range assertion for both DP and MP: point-evaluation
Bounds and range Interval have distinct refines overloads. Use an exact
Interval<Float<PR>> for the expected [2,6] range, as in the normalized
model contract. The inclusion direction and expected endpoints remain
unchanged. No production code, existing tests, or other assertions change.
CI must confirm compilation and execution.

## 2026-12-13 — Jacobian and generic function/model conversion contracts

The reference 46b9459cbacee935c0b07681f007435e5aff82a2 passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed and remains maintainer-managed.
Add two independent capability concepts and two semantic cases for each of DP
and MP128. No existing production class, test assertion, dependency or API is
modified. The vector Jacobian case uses three outputs and two physical arguments
with unequal scaling radii, checking all six entries against analytic derivatives
of exact polynomials. A value remainder does not bound derivatives; this test
uses exact polynomial inputs only. The scalar physical gradient declaration and
implementation in ScaledFunctionPatch are commented out (as is its old test),
so no direct scalar gradient requirement is introduced. Normalized TaylorModel
has a free gradient function; its separate contract is still to be inventoried.

The conversion case exercises generic scalar/vector Function handles, existing
scalar/vector FunctionModel handles and compatible factory reconstruction from
nonconstant generic functions. It verifies domain/result dimension for handles
and reconstruction and value inclusion at two distinct physical points. It does
not require coefficient or error identity across conversions, nor does it assume
that a generic function carries a model interface. Generic handles need not
preserve the ability to convert back by a downcast; the tested reconstruction
uses the factory instead. The capability is independent of the structural
construction/arithmetic concepts and introduces no new virtual hierarchy.

| Added capability | Taylor DP/MP | Chebyshev | Bernstein |
|---|---|---|---|
| Native physical Jacobian | Concept + semantic tests; CI pending | Absent | Absent |
| Generic function/model conversion | Concept + semantic tests; CI pending | Absent | Absent |

Remaining inventory includes normalized gradient, generic function patches,
additional factory operations, representation-specific access, numeric variants,
paradigms and Python. No claim of exhaustive parity or validated derivatives of
an unknown remainder is made.

## 2026-12-13 — Normalized gradient, explicit factory domains and patch handles

The reference e9be474f134b5a87fa260d5d37f314a1f313aee6 passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed). All 34
prior semantic cases have a verified baseline. Add three independent concepts
and three cases for each of DP and MP128, preserving the existing tests.

The normalized gradient contract is a free function, matching TaylorModel.
For the exact polynomial x^2 + xy + 2z, check all three components at a point
and on an interval box against analytic derivative ranges. Taylor evaluates
its expansion using first-order differentials and adds the uniform error as
a constant; the latter does not certify derivatives of arbitrary represented
functions. No direct physical scalar gradient requirement is introduced.

The domain-aware factory contract covers constant vectors on inherited and
explicit domains, plus explicit-domain zero, constant, vector zeros and
identity creation. The second domain is disjoint from the prototype domain;
verify physical values, result dimensions, precision and prototype preservation.
The patch conversion contract covers existing scalar/vector domain-bearing
FunctionPatch handles, evaluation and reconstruction on a proper subdomain
through generic Function handles and the existing explicit-domain factory API.
Neither concept prescribes the concrete representation or introduces inheritance.

| Added capability | Taylor DP/MP | Chebyshev | Bernstein |
|---|---|---|---|
| Normalized gradient | Concept + semantic tests; CI pending | Absent | Absent |
| Explicit/inherited factory domains | Concept + semantic tests; CI pending | Absent | Absent |
| Generic function patch conversion | Concept + semantic tests; CI pending | Absent | Absent |

Remaining inventory includes direct factory coordinate/projection creation,
representation-specific access and constructors, numerical variants, paradigms,
and Python. No production implementation, dependency or existing test assertion
changes. No claim of exhaustive parity or derivative bounds for unknown remainders.

## 2026-12-13 — Direct factories and the normalized representation bridge

At the pre-publication audit of 81c2d68f2627c4540648042fe542434366ea4feb,
macOS, Windows, Coverage and Sanitizers passed; Ubuntu was still running and
Format failed (maintainer-managed). The six previous cases are verified on
those completed functional workflows. Add two independent concepts and two
cases for each of DP and MP128. No existing test assertion or production
implementation is changed.

The direct factory test separates the factory from FunctionModelCreator.
It checks coordinate selection, a nonzero-start half-open projection on a
three-dimensional physical domain, both named projection constructors,
interval identity (a scalar multivariate patch on a one-dimensional domain),
and compatible number creation at the requested precision. The factory type
is obtained from the existing creator, with no Taylor-specific class name.

The normalized representation bridge uses a basis-specific model type M,
without requiring any coefficient or expansion storage. It constructs scalar
and vector patches from normalized models, checks affine coordinate mapping,
component access and preservation of a nonzero uniform remainder, then mutates
the scalar patch's native model and checks that its source and vector copy
remain unchanged. All test values and interval endpoints are exact dyadics.

| Added capability | Taylor DP/MP | Chebyshev | Bernstein |
|---|---|---|---|
| Direct factory/projection | Concept + semantic tests; CI pending | Absent | Absent |
| Normalized representation bridge | Concept + semantic tests; CI pending | Absent | Absent |

### Representation inventory (static audit, not a common storage contract)

| Taylor reference API | Contract / interpretation | Status |
|---|---|---|
| TaylorModel(expansion, error, sweeper) | Three overloads: ExactDouble, coefficient type, raw float; normalized domain | Inventory; semantic parity tests pending |
| TaylorModel::expansion(), operator[](MultiIndex), begin/end | Mutable/const monomial coefficient access; native basis only | Inventory; basis-specific tests pending |
| TaylorModel::value(), average(), set_value(), set_gradient() | Constant and linear monomial coefficients, not basis-independent mean or derivative with unknown remainder | Inventory; basis-specific tests pending |
| TaylorModel::degree(), number_of_terms(), number_of_nonzeros() | Storage/degree queries; counts need not agree across bases | Inventory; degree/count tests pending |
| TaylorModel::radius(), norm(), mag(), tolerance() | Bounds and accuracy queries; tolerance is sweep threshold | Inventory; radius/mag/tolerance tests pending |
| ScaledFunctionPatch(domain, model), VectorScaledFunctionPatch(domain, Vector<Model>) | Normalized representation with physical-domain map | Shared test added; CI pending |
| ScaledFunctionPatch::model(), VectorScaledFunctionPatch::model(i), models() | Native normalized scalar/vector access | Shared test added; CI pending |
| ScaledFunctionPatch::expansion(), operator[], value(), set_value() | Normalized native basis, not physical coefficients | Inventory; basis-specific tests pending |
| ScaledFunctionPatch::polynomial(), VectorScaledFunctionPatch::polynomials() | Physical-coordinate monomial polynomial with interval constant enclosing remainder | Inventory; export tests pending |
| ScaledFunctionPatch::function(), generic() | Generic function conversion; interval-coefficient path has explicit limitations | Inventory; overload-specific tests pending |

Native coefficient access, storage iteration, expansion constructors and
physical-coordinate polynomial export are not interchangeable. In particular,
Taylor's polynomial() applies unscale to physical monomial coordinates and
adds a constant interval for the uniform error. Chebyshev and Bernstein
must provide equivalent mathematical capabilities, not identical coefficient
values or storage. Remaining work includes the above pending tests, numerical
variants, paradigms, factory/interface overloads and Python. No gitlink changes.

## 2026-12-13 — Bounds, physical polynomial export and native Taylor expansion access

The reference f116acfaa6e94691b317e0e83dee25e651a568ec passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed). All 44
previous common cases have a verified baseline. Add two independent concepts,
four common DP/MP128 cases and two Taylor-specific DP/MP128 cases.

The bounds contract checks a centered x-y polynomial with error 1/8: its
constant-enclosure radius and magnitude bounds must cover 17/8, including
the extreme corner values. A loose upper limit prevents vacuous bounds but
does not prescribe the same bound algorithm. Tolerance is checked only as
a positive numerical hint in this configuration, not as the uniform error.
Taylor tolerance uses the sweeper's series threshold hint or a fallback;
it is not universally equal to a sweep threshold.

The physical polynomial export contract checks scalar and vector exports
on a non-unit anisotropic domain. Different component remainders must be
included in the exported interval polynomials; the test uses two interior
points and a boundary corner with independent mathematical references.
Finite, nonvacuous bounds are required, not identical coefficient values.

The native Taylor test is intentionally registered in TestTaylorModel,
not the cross-basis fixture. It checks construction from raw and native
coefficient expansions, coefficient lookup and iteration, degree and term
counts, value/average (constant monomial coefficient), mutation via set_value,
set_gradient, subscript and expansion.set, preservation of remainder and
copy independence. The zero model has degree zero and no nonzero terms.
The ExactDouble overload, additional numerical representations and the
scaled patch coefficient accessors remain to cover explicitly. Equivalent
native coefficient operations for other bases must be tested separately;
no common storage interface or equality of term counts across bases is imposed.

| Added capability | Taylor DP/MP | Chebyshev | Bernstein |
|---|---|---|---|
| Magnitude/radius/tolerance | Common concept + tests; CI pending | Absent | Absent |
| Physical polynomial export | Common concept + tests; CI pending | Absent | Absent |
| Native expansion construction/access/mutation | Taylor-specific tests; CI pending | Absent | Absent |

No existing test assertion, production implementation, binding or dependency
pin is changed. Remaining inventory includes additional constructors, scaled
native access, numerical variants, paradigms, factory/interface overloads and Python.

## 2026-12-13 — ExactDouble construction and native scaled representation

The reference b85903a3f2c69dc4543681350e23aa93c4010aab passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed). All 48
common cases and two added native Taylor cases have a verified baseline.

The audit found a declaration of VectorScaledFunctionPatch(domain,
Vector<Expansion<MultiIndex, ExactDouble>>, properties) without a matching
definition in the patch template implementation or Taylor function translation
unit. Supply that existing overload, using the exact-expansion model constructor
with zero initial error for each component and the same dimension check as the
native-coefficient vector constructor. No existing overload, virtual interface,
rounding path or dependency pin is changed. Zero initial remainder does not
promise zero final rounding error for arbitrary coefficients or precision.

Add a common named generic-export concept and two DP/MP128 cases. For the
validated raw-coefficient scalar and vector patches, function() and generic()
return generic function handles that enclose the original values and remainders
on the physical domain, independently of subsequent modification of the source.
Do not require this capability for the interval-coefficient path, which explicitly
rejects such conversion; that limitation remains in the parity inventory.

Add six Taylor-specific cases (three scenarios, DP and MP128): exact-expansion
construction of the normalized model, the three scalar patch expansion overloads
and native mutation, and four vector patch expansion overloads including the
newly defined exact-expansion overload. Verify physical-coordinate evaluation,
remainder inclusion, nonvacuous exact-dyadic results, centre/values, component
and aggregate errors, coefficient access and detached vector expansions. Check
that the exact vector constructor rejects mismatched argument dimensions.
Native coefficient identity is Taylor-specific, not a cross-basis requirement.

| Added capability | Taylor DP/MP | Chebyshev | Bernstein |
|---|---|---|---|
| Named generic export | Common concept + tests; CI pending | Absent | Absent |
| ExactDouble normalized model constructor | Native tests; CI pending | Absent | Absent |
| Scalar native expansion construction/access/mutation | Native tests; CI pending | Absent | Absent |
| Vector native expansion construction/access/aggregate errors | Native tests; CI pending | Absent | Absent |

Remaining inventory includes numerical variants (approximate, bounds and upper
interval coefficients), their actual instantiation and conversion limitations,
remaining factory/interface overloads and Python. No existing assertions are
removed or weakened. The new implementation and tests require CI verification.

## 2026-12-13 — Numerical paradigms and coefficient uncertainty on the unit box

The reference 11652eba30bb0f5add41be1a69bff73220e7c9d5 passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed). All 50
previous common cases and eight added Taylor-specific cases have a verified
baseline. Add one independent approximate-evaluation concept, six common
numeric-variant cases and two Taylor-specific limitation cases (CI pending).

Static inventory: taylor_model.hpp declares raw validated, validated Bounds,
validated UpperInterval and approximate aliases for DP and MP. taylor_model.cpp
explicitly instantiates all eight normalized types and their algebra operations.
The validated Bounds and UpperInterval variants store interval coefficients;
the raw validated variant uses a uniform error for rounding and truncation.
The approximate variant uses UnknownError; a raw zero placeholder is not a
certified zero remainder. Existing DP-only tests of approximate and interval
models are preserved. The new common numeric fixture covers exact dyadic
approximate arithmetic and polynomial calculus separately from validated
coefficient uncertainty. For (a*x + 1), a in [2,3], it checks positive and
negative points, interval arguments, range, explicit additional error 1/8
and error propagation under multiplication by two, without prescribing storage.
Taylor-specific DP and MP limitation tests check rejection of range, codomain
and refinement in the approximate paradigm while point evaluation remains valid.

| Normalized numeric variant | Taylor DP/MP | Chebyshev | Bernstein |
|---|---|---|---|
| Validated raw coefficients | Prior 50 common cases; verified baseline (includes physical layer) | Absent | Absent |
| Approximate | Explicit instantiation; new common numerical case per precision and native limitation case; CI pending | Absent | Absent |
| Validated Bounds | Explicit instantiation; new uncertainty case per precision; CI pending | Absent | Absent |
| Validated UpperInterval | Explicit instantiation; new uncertainty case per precision; CI pending | Absent | Absent |

Physical function variant inventory: taylor_function.hpp declares approximate
and validated Bounds aliases for DP and MP as well as validated raw aliases.
The translation unit explicitly instantiates validated raw and Bounds factory
and selected mixin call paths; this is not evidence that every approximate or
UpperInterval physical-patch API is usable. UpperInterval normalized aliases
are explicit; no corresponding named physical UpperInterval aliases were found.
The named function()/generic() conversion rejects interval coefficient types.
Physical variant instantiation and conversion tests, remaining factory/interface
overloads and Python parity inventory remain open. No production implementation,
existing assertion or dependency pin changes. No claim of exhaustive parity.

## 2026-12-13 — Correct range comparison in numerical variant tests

The numerical-variant commit 5eebdd3d075276fa995007c36c1a2bf05b2daf29
failed to compile the new common uncertainty test on Windows Debug. The
reported diagnostic at polynomial_model_contract.hpp:388 is a mismatched
refines overload: ValidatedBoundsTaylorModelMP::NumericType is Bounds<FloatMP>,
whereas its RangeType is Interval<UpperBound<FloatMP>>. Other functional
workflows also reported build failures; their individual diagnostics were not
available through the connector. Use M::RangeType for the independent analytic
range reference, preserving both exact endpoints (-17/8, 33/8) and the original
containment direction. Point-evaluation comparisons continue to use NumericType.
No production code, existing test scenario, assertion semantics, precision,
dependency or test registration is changed. This is a test type correction,
not a change to the validated arithmetic or its error bounds. CI pending.

## 2026-12-13 — Validated Bounds physical function models

The reference aec2f30da554f4a785c33ec750587490f9bec384 passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed). All 56
common and ten added Taylor-specific cases have a verified baseline.

The existing named scalar and vector Bounds patch aliases for DP and MP have
explicitly instantiated factory and selected mixin call paths in
src/taylor_function.cpp. Instantiate the existing common scalar physical-domain
and vector-structure cases for these aliases, plus a new coefficient-uncertainty
case per precision. No additional concept is necessary: the existing physical
scalar and vector contracts suffice. The uncertainty case uses the anisotropic
box [2,6] x [-1,1], with a*(x-4)+1, a in [2,3], and y, with independently added
uniform remainders 1/8 and 1/4. It checks analytic enclosures at positive and
negative centered coordinates, interval arguments, physical range, precision,
component/aggregate error bounds, nonvacuous point evaluation and rejection
of outside points. Analytic range references use the model's RangeType, not
its point evaluation NumericType. Direct calls and free evaluate are exercised
without requiring equality of basis coefficients or rounding paths.

| Physical numeric variant | Taylor DP/MP | Chebyshev | Bernstein |
|---|---|---|---|
| Validated raw | Previous common and native tests; verified baseline | Absent | Absent |
| Validated Bounds | Six additional common case registrations; CI pending | Absent | Absent |
| Approximate | Named aliases; actual physical instantiation unverified | Absent | Absent |
| Validated UpperInterval | Normalized variants verified; no named physical aliases found | Absent | Absent |

Approximate physical patches require a separate instantiation audit. The
translation unit explicitly instantiates validated raw and Bounds factories
and their selected virtual call paths, but not the approximate patch paths.
Furthermore TaylorModel currently declares ScalarFunctionType and
VectorFunctionType as validated handles independently of its paradigm.
The model mixins and range/error interface obligations also need verification
before claiming approximate physical support. Named function()/generic() and
generic-Number evaluation have explicit AnInterval<CoefficientType> guards;
these must be tested for actual coefficient representations rather than
assuming that every numeric type with two bounds takes the same path.
No claim of successful approximate/UpperInterval patch instantiation or generic
conversion for Bounds is made. Remaining work includes those capabilities,
remaining factory/interface overloads and Python. No production implementation,
existing assertion, dependency pin or binding changes. CI pending.

## 2026-12-13 — Bounds conversion contracts and physical paradigm inventory

The reference 656414004e059bf3a0bdb508ddf0ca24ad3fa7f0 passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed). All 62
common and ten Taylor-specific registrations have a verified baseline.

The pinned Interval dependency (91b81421fdb5ece9b5ec2f615300172b06290361,
include/interval/interval.decl.hpp) defines AnInterval through IsInterval,
whose only positive specialization is Interval<UB>. Bounds<F> is a separate
class, not an Interval specialization. Consequently the existing named
function()/generic() and generic Number call guards in scaled_function_patch
exclude UpperInterval coefficients, not Bounds coefficients. This corrects
the scope of the earlier inventory: the presence of two bounds alone is
not a reason to reject the conversion. The guard does not establish that
all other physical UpperInterval operations instantiate successfully.

Reuse function_conversion, patch_conversion and named_generic_export for
validated Bounds DP and MP128. Add one common uncertainty-conversion test per
precision: on [2,6] x [-1,1], represent a*(x-4)+1 and y with a in [2,3] and
independent errors 1/8 and 1/4. Verify analytic enclosures at x=5 and x=3
through generic Function, type-erased FunctionModel and domain-bearing
FunctionPatch handles, with native numeric arguments and generic Number
arguments; also call the concrete generic Number overloads. Check preservation
of domain and output dimensions and reject vacuous enclosures. The original
exact-polynomial tests additionally cover factory reconstruction and copy
independence. Eight common case registrations are added, CI pending.

Physical Approximate inventory: FunctionModelTraits<ApproximateTag, PR>
uses UnknownError and Interval<Approximation<F>> for the normalized model
range; FunctionModelInterface obtains its range from SignatureTraits, which
uses Interval<UpperBound<FLT>> (or a Box of these). ScaledFunctionPatch and
VectorScaledFunctionPatch return their normalized model range types in the
inherited interface. Those distinct return types are a static compatibility
obstacle for virtual range() in approximate patches. The normalized TaylorModel
also declares validated ScalarFunctionType and VectorFunctionType regardless
of paradigm, and src/taylor_function.cpp lacks the corresponding explicit
Approximate mixin instantiations. No approximate patch instantiation is
claimed or forced here; a compile probe and a separate compatibility decision
remain necessary. UpperInterval physical aliases/instantiation remain open.

The approved implementation policy is incremental internal reuse during the
actual Chebyshev and Bernstein model development, preserving Taylor public
classes, API and behavior. No preliminary hierarchy refactor or client
migration. This commit changes only common tests, registrations and this
journal. No production implementation, binding or dependency pin changes.

## 2026-12-13 — Polymorphic factories, isolated patch probes and Python inventory

The reference 0c84e54e5712fc48b9294cfc22f713dd360f1279 passed Ubuntu, macOS,
Windows (including ARM Debug), Coverage and Sanitizers; Format failed
(maintainer-managed). All 70 common and ten native Taylor registrations have
an established CI baseline.

Add a shared semantic case for the polymorphic FunctionModelFactory and
FunctionModelCreator obtained from existing scalar/vector model interfaces.
Test the direct factory on a disjoint three-dimensional domain: zero,
constants via generic and concrete numbers, coordinate, zeros, constants,
projection, identity, generic scalar/vector reconstruction and number creation.
Check native evaluation, shape, precision, domain and preservation of the
original source. Check bound creators through erased scalar/vector handles.
Run this case for validated raw and Bounds DP/MP128. Reuse the existing three
factory cases for Bounds at both precisions (ten additional common registrations
in all). These operations are already declared; no factory or interface is
changed. The univariate factory overloads explicitly marked NOT_IMPLEMENTED
are not promoted to supported reference capabilities. The interval identity
on a multivariate factory is a one-dimensional multivariate model.

### Isolated physical-variant probes

Add eight opt-in compile/link targets, one for each combination of approximate
or UpperInterval, DP or MP128, scalar or vector. For example:

```sh
cmake --build <build-dir> --target probe_taylor_patch_approximate_dp_scalar
cmake --build <build-dir> --target probe_taylor_patch_approximate_mp_vector
cmake --build <build-dir> --target probe_taylor_patch_upper_interval_dp_scalar
cmake --build <build-dir> --target probe_taylor_patch_upper_interval_mp_vector
```

The full naming convention is probe_taylor_patch_<variant>_<precision>_<shape>.
Each probe constructs a coordinate or identity on an anisotropic physical
box and instantiates native evaluation. Targets are EXCLUDE_FROM_ALL and are
not dependencies of tests or registered CTest cases. A failure is an audit
result, not a required future behavior. A successful build establishes only
these construction/evaluation paths, not comprehensive support. No probe
has been compiled locally or remotely in this increment.

Static blockers in Approximate: the virtual range return types differ,
validated handles are hard-coded in TaylorModel and the vector error
aggregation constructs FloatError rather than UnknownError. Merely changing
an alias would not solve these issues. For UpperInterval the normalized type
is instantiated and tested, but the physical factory/mixin paths are not
explicitly instantiated in src/taylor_function.cpp; the AnInterval guard
rejects named function exports and generic Number evaluation. These are
reference limitations, not behaviors to reproduce in new families. Do not
change public interfaces or claim physical support solely from aliases.

### Python parity inventory (static)

In python/bindings/function_submodule.cpp, export_function_models actually
instantiates the approximate and validated normalized Taylor models, the
validated type-erased scalar/vector function models, and validated concrete
scalar/vector Taylor function models only for DP. Templated export routines
are not evidence of MP registration. The normalized validated binding exposes
construction, native expansion/keys, value/error and mutation, size/domain,
range/norm, sweeper, coefficient indexing, elementary/in-place/mixed algebra,
lattice, coordinate/constant and free evaluate. The approximate binding has
similar structural and algebraic operations but no free evaluate registration
(the line is commented out); range is bound although the C++ implementation
throws. Concrete scalar/vector validated bindings expose physical construction,
domain/codomain, value or centre, range/error(s), native access where bound,
properties, arithmetic, calls, function/polynomial export, restriction,
composition, calculus, and vector Jacobian/join/combine. Scalar direct gradient,
vector models access/slicing and split have commented-out bindings; do not
claim parity for them. The generic validated model bindings expose domain,
range, numeric calls and selected algebra/composition/calculus operations.
No normalized Bounds/UpperInterval or physical Approximate/Bounds/UpperInterval
registration is made by export_function_models. Python test_function.py has
function and Taylor remainder-policy tests; this inventory is not an exhaustive
runtime Python parity test. The next Python increment should exercise existing
DP bindings using the common semantic scenarios, preserving API names and
not assuming all C++ overloads are already available in Python.

No production implementation, binding or dependency pin changes. No change
to existing test assertions or workflow configuration. CI for the new ordinary
tests is pending; opt-in probes require separate explicit build evidence.

## 2026-12-13 — Python semantic baseline and opt-in physical diagnostics

The reference 3dc41432e8f641ca64f6ea316b1fedaadacd7c9b passed Ubuntu, macOS,
Windows, Coverage and Sanitizers; Format failed (maintainer-managed). All 80
common and ten Taylor-specific C++ registrations are verified at that baseline.

Correction to the previous Python inventory: export_function_models in
function_submodule.cpp registers the DP ordinary models, but the separately
called export_taylor_remainder_policies in taylor_remainder_submodule.cpp
also registers ValidatedVectorMultivariateTaylorFunctionModelMP through
export_mp_taylor_bridge. Its reduced API includes copy/construction from an
effective vector function, identity, constant, domain, sizes, precision,
range, numeric call, linear_image, addition and compose. The symbolic policy
wrappers are registered for DP and MP as well. Existing Python tests already
exercise the bridge. Do not equate absence in export_function_models with
absence in the module; no equivalent scalar MP or normalized MP ordinary
binding was found. Remainder-policy tests are retained unchanged.

Add five Python semantic scenarios to the existing pytest suite: normalized
validated DP (native coefficients, error, evaluation, copy and sweeping),
normalized approximate DP (native coefficient arithmetic and copy without
claiming certified evaluation), scalar physical DP (scaling, derivatives,
restriction, generic and erased exports, physical polynomial export with
remainder and copy independence), vector physical DP (analytic rectangular
Jacobian, independent errors, component access and generic/erased calls), and
vector MP bridge (construction, identity composition, addition and range
shape). Exact dyadic endpoints are checked directly. No binding implementation
is changed; this is a runtime reference subset, not exhaustive Python parity.

The eight opt-in physical probe targets remain excluded from default build and
CTest. The existing Ubuntu GCC x86 Debug job now has an explicitly selected
diagnostic step after the ordinary tests, activated only for a main push whose
head commit message includes [patch-probes]. This avoids a separate full build
and repeated probe cost on ordinary commits. Each target is independently
built and, if successful, executed with a 30-second limit. Results and compiler
logs are recorded in the job output, summary and per-target notice; failures
are diagnostic evidence rather than required negative tests or CI gates.
A build failure may arise from the probe itself or infrastructure and needs
inspection before classifying a model capability. No probe result has yet
been observed. The connector does not expose a workflow-dispatch operation.

No production code, existing assertions, public APIs, bindings or dependency
pins are changed. Ordinary C++ registrations stay at 80+10. Five additional
Python tests and the diagnostic step require remote verification.

## 2026-12-13 — Correct fractional Python domain construction

The reference feab8c417c61abe5bc69852689f43219ba9308f8 passed all Release
jobs, Debug C++ tests, Coverage and Sanitizers, but failed Debug Python tests
on Ubuntu, macOS and Windows. The supplied macOS pytest log reports six passed
and one failed out of seven: test_scalar_physical_polynomial_contract fails
before exercising its model, during construction of the fractional subdomain.
The Python dictionary conversion requires explicit exact endpoints for the
fractional interval, as demonstrated by the existing tutorial_function.py.
Wrap -0.5 and 0.5 with exact(), preserving the subdomain, mathematical scenario,
and all assertions. No binding, production code, numerical precision or test
registration changes. The other four new Python tests passed on macOS; the
remaining scalar assertions are not yet verified. Detailed logs from the
other platforms were unavailable through the connector. The previous probe
step was skipped because the ordinary Python tests failed. Request diagnostics
again using the existing [patch-probes] marker; no workflow change. CI pending.

## 2026-12-14 — Centred Taylor expansions versus domain-based bases

A polynomial model represents a polynomial p and a uniform validated remainder
on a specified domain (or an approximation without a certified remainder in
the approximate paradigm). Distinguish the physical-to-reference affine map,
the polynomial basis, the construction of the approximation, and range
bounding. Normalisation is common infrastructure, not Taylor centralisation.

For a nondegenerate physical box D with midpoint c and half-width vector r,
Taylor uses monomials t^alpha in t=(x-c)/r; equivalently the polynomial is
expanded about x=c. A genuine Taylor approximation is constructed from local
derivatives at an expansion point, although a general TaylorModel obtained by
arithmetic or conversion need not be the Taylor jet of the represented function.
Chebyshev uses products of T_k(t) on [-1,1]^n; Bernstein uses products of
binomial(d,k)*u^k*(1-u)^(d-k) on [0,1]^n, with u=(t+1)/2. These bases are
attached to a domain, not to an expansion point. Chebyshev's symmetric
coordinate map does not imply a Taylor expansion; Bernstein's first control
coefficient is the value at a corner, not a central value. Singleton axes
need the existing explicit degenerate-domain conventions, not division by zero.

Centralisation also matters in elementary-function composition. At the reference
c4591a388981686a6c7ec60df10ff3b19940fab8, TaylorModel::value() delegates to
average(), which returns the zero multi-index coefficient; set_value and
set_gradient address the zero and unit multi-indices. radius() sums magnitudes
of nonconstant monomials and the remainder. The AnalyticFunction composition
in taylor_model.tpl.hpp constructs a series at tm.value() and evaluates it on
x=tm-c; its series-based truncation estimate is specific to that algorithm and
has an explicit FIXME concerning monotonicity of the derivative. This audit
is not a proof of that estimate. Do not copy it as a general validated bound.
The centre of the physical box, the centre of an outer scalar approximation,
and a rounded coefficient centre are distinct notions. Taylor's raw-float
roundoff accounting may be reusable with a proved bound on each basis element;
it is not a requirement to centralise every approximation.

For Chebyshev and Bernstein, prefer a domain-based construction of the outer
approximation on an enclosure of the inner model's range, then compose using
native polynomial operations and rigorously propagate approximation, inner
remainder, rounding and discarded-term errors. A local Taylor construction
followed by conversion may be a valid alternative or baseline, but does not
constitute an independent domain-based approximation experiment. Basis alone
does not prescribe the approximation algorithm or guarantee tighter bounds.
A change of subdomain is a polynomial pullback (Taylor shift/scale,
Chebyshev affine composition, Bernstein subdivision or affine composition);
model restriction also needs containment in the original certified domain.
A uniform remainder does not certify derivatives, nor may restriction reduce
it without a new proof.

Do not make the zero-index coefficient equal to the central value in a shared
contract. For example, t^2=(T_0(t)+T_2(t))/2; the Chebyshev constant-mode
coefficient is 1/2 but p(0)=0. In Bernstein degree two on [0,1],
(t=2u-1)^2 has control coefficients (1,-1,1) and p(1/2)=0. The polynomial
value or derivative at a specified reference point can be a common semantic
contract (with physical chain-rule factors where appropriate); native mode
access and mutation are representation-specific. A future adapter for value,
average or set_gradient must define its mathematical meaning, not alias the
same coefficient index. Do not silently change existing Taylor API semantics.
A common range, norm or radius contract must specify its enclosure/reference
point; it must not require identical coefficients or numerical bounds.
Chebyshev can bound via |T_k|<=1, Bernstein via convex hull on its reference
box. For discarded terms, the same basis inequalities can justify a uniform
remainder increment, using directed arithmetic, but cancellation and degree
structure require separate treatment. Test centre values, derivatives,
restriction on asymmetric subboxes, nonzero remainder, and domain-based
composition separately from native coefficient semantics. Compare construction
strategy independently from representation and bounding in the benchmarks.
No API, production, test, dependency or workflow changes in this design update.

## 2026-12-16 — F1: certified full-box Bernstein range of Taylor models

The dependency-only checkpoint 2e5884a updates Geometry to 47ccf41 and
thus Algebra to the maintainer-formatted 9465e67. Introduce the additive
TaylorModel::bernstein_range() member for ValidatedTag only; the existing
range() is unchanged. Use the existing explicit class instantiations
for raw floating-point, Bounds and UpperInterval coefficients, in DP
and MP. Convert each coefficient into validated Bounds at its existing
precision (cast_singleton preserves both endpoints of UpperInterval).
Construct the monomial expansion without model sweeping, compose
with t=2*u-1 and convert to Bernstein. The interval hull of the
Bernstein control coefficients plus the original symmetric uniform
remainder is the result. The remainder is not transformed or swept.
Zero-argument models are handled directly by summing their constant
coefficients and adding the remainder, avoiding empty-vector
composition. No approximate certificate, default dispatch change,
solver integration, or new model family.

Add native C++ regressions through the existing Taylor fixture for
both precisions and all three validated coefficient kinds: constants
and zero models with zero/two arguments, exact affine endpoints,
interior quadratic extremum and its known control hull, mixed monomial,
cubic with non-dyadic Bernstein weights, point containment, original
error and term count preserved, non-singleton
coefficient uncertainty including zero-argument constants. No old
test removed. Subbox overload, physical patch integration, bindings,
matched tutorials, and model-level benchmarking remain later F1
increments. No local execution or apply-format.

## 2026-12-16 — F1: correct Bounds-to-Interval conversion

The first full-box Bernstein range checkpoint 6c729610bfca4daf27a7651ca03d21cc98843af0
failed in all five functional workflows (18 jobs), at the build step:
Ubuntu 49885082750, macOS 49885082641, Windows 49885082656,
Coverage 49885082664, Sanitizers 49885082620. The preceding dependency
checkpoint 2e5884a passed all five. Detailed compiler diagnostics and
annotations could not be retrieved through the GitHub connector.
Source inspection against the pinned numeric revision
1eae77a798af61ff803780e3b246186fee74cc03 confirms a definite API error:
Bounds<F> has lower()/upper() and lower_raw()/upper_raw(), not
lower_bound()/upper_bound(). Use the established make_interval(Bounds)
overloads in the pinned interval dependency
91b81421fdb5ece9b5ec2f615300172b06290361 on both return paths.
Keep the same certified endpoints, coefficient conversion and remainder.
Use cast_singleton to compare point enclosures and returned ranges in
one Bounds representation in the three new point-containment assertions;
this does not weaken the tests. Avoid new local names that could shadow
existing model methods. No change to existing tests, default range,
dependencies or numerical algorithm. The source correction is verified
statically, not compiled locally; the unavailable diagnostics prevent
claiming this exhausts the original compilation failures. No apply-format.
Subbox development remains gated on a successful functional CI.

## 2026-12-16 — F1: avoid shadowing the Taylor test fixture typedef

The maintainer's Clang 16 Debug log for checkpoint 154716d confirms
that the library build progressed to the test translation unit. The
new test_bernstein_range generic lambda declares E, shadowing the
existing TestTaylorModel<F>::E expansion typedef under -Wshadow -Werror.
Rename only that local alias to ModelError and its single use. Check
the other local aliases against the enclosing fixture declarations.
Preserve all test cases, assertions, precision variants and library
code. No apply-format or local compilation. Functional CI pending.

## 2026-12-16 — F1: preserve the Taylor expansion order in the Bernstein regression

The maintainer's macOS CTest log for 9036136 reports 87 passed, zero
failed, zero inconclusive, nine skipped and two errors in test_taylor_model.
Both dp/bernstein_range and mp/bernstein_range throw in the first
point-containment assertion, in horner_evaluate at evaluate.tpl.hpp:84,
with the precondition a[k] > na[k] violated. The preceding assertions
completed without failure. This is a malformed fixture, not evidence
of an incorrect Bernstein range: TaylorModel uses a reverse-lexicographic
SortedExpansion, and _append does not sort. The affine fixture inserted
(1,0) before (0,1), contrary to Horner's descending last-differing-axis
order. Append (0,1), (1,0), (0,0) instead, keeping the coefficients
-1, 2, 1 attached to their original indices. The other new fixtures
have a single term or descending univariate exponents and do not have
this ordering defect. No change to the polynomial, remainder, point,
expected enclosures, assertions, coverage, or library code. The six
validated variants remain exercised. No local execution or apply-format.
The full functional CI gate must still pass before the subbox increment.

## 2026-12-17 — F1: certified Bernstein range on normalized subboxes

The fixture-order correction 610f3ef is green in all five functional
workflows (Ubuntu 49902423008, macOS 49902422752, Windows 49902422951,
Coverage 49902422785, Sanitizers 49902422820). Introduce the validated-only
overload bernstein_range(const Box<Interval<RawFloatType>>&). Use exact
floating-point endpoints at the raw numeric type of the model, rather
than restrict MP requests to DP endpoints. The no-argument overload
delegates to the same implementation with the centered full unit box.
Check dimension, ordered endpoints and containment in [-1,1] before
conversion. For axis i, enclose the endpoints at model precision and
compose the monomial expansion with t_i=l_i+(h_i-l_i)*u_i; a singleton
axis is represented by its constant without a subtraction. This is
a validated pullback, not a model restriction or a new sweep. Retain
coefficient uncertainty, the original remainder exactly once, and the
zero-argument handling. The default range() is unchanged. No general
guarantee of a tighter bound than full-box Bernstein is made for every
inexact conversion.

Add a dedicated native regression in the DP and MP Taylor fixtures,
each covering the three validated coefficient kinds. Check full-box
equivalence, exact affine endpoints on asymmetric and degenerate
subboxes, mixed monomials, singleton point evaluation, zero-argument
constant, original error and term count, wrong dimension, out-of-domain
and reversed bounds, uncertain coefficients with endpoint evaluation,
and an MP singleton endpoint at higher precision than the model.
Append coefficients in the required descending reverse-lexicographic
order. No preexisting tests removed or modified except the additional
registrations. Physical patch mapping, subdivision and equivalent
language tutorials remain subsequent increments. No local execution
or apply-format; CI of this increment is pending.

## 2026-12-17 — F1: preserve singleton comparison operand lifetimes

The 9bfff1b increment compiled on the observed Release and Debug jobs,
but Debug tests failed on Ubuntu, macOS, Coverage and Sanitizers;
Windows was still in progress (x86 Debug failed, both Release jobs passed).
The maintainer supplied the DP CTest failure at test_taylor_model.cpp:883:
Bernstein returned the analytic enclosure [-1/4,0], but the comparison
with cast_singleton(evaluate(mixed, argument)) reported a corrupt value.
The generic cast_singleton(const X&) in taylor_model.tpl.hpp returns a
reference. EXPECT_SAME uses lambdas returning decltype(auto), and the
Testing context retains the returned references across statements.
For a Bounds temporary returned by evaluate this produces a dangling
reference. Materialize both operands as PointBounds before invoking the
same assertion. Preserve the analytic expected enclosure, the exact
identity comparison, all six validated variants and every other check.
No change to Taylor evaluation, Bernstein bounding, dependencies or
other tests. The lifetime defect is established by static inspection;
the runtime correction remains subject to the five functional CI gates.
No local build, test execution or apply-format.

## 2026-12-17 — F1: certified Bernstein ranges on physical patch subboxes

The d047cae correction passed macOS, Coverage, Sanitizers and all four
Ubuntu Debug jobs. Ubuntu x86 Clang 16 Release failed during dependency
setup, before compilation; Windows Debug was pending at preparation.
Add nonvirtual, capability-constrained scalar and vector patch overloads
bernstein_range() and bernstein_range(const DomainType&). The patch
physical domain is the existing exact DP box; map requested endpoints
using exact dyadic midpoint/radius and rational quotients, then outward
round to the working precision. Finite, ordered, contained boxes are
required. Degenerate physical axes map to zero, consistently with
unscale(), even for the full-domain overload. No model restriction,
rescaling, sweeping, extra remainder or change to range(). The vector
path normalizes once, evaluates each component separately and validates
the subbox even for an empty result vector. The resulting box is a
componentwise enclosure, not a joint image representation.

Test all four existing validated patch aliases (raw and Bounds, DP and
MP128), with independent analytic endpoints, unequal physical scales,
asymmetric subboxes, nonzero remainder, mixed term, full and singleton
boxes, a normalized non-dyadic point, degenerate domain, empty vector,
invalid boxes and preservation of the scalar model. UpperInterval has
no corresponding published physical-patch alias; its normalized model
coverage remains unchanged. No local execution or apply-format.

## 2026-12-17 — F1: native Bernstein subdivision on normalized models

The physical patch increment 89133e2 passed all five functional workflows
(Ubuntu 50036505831, Windows 50036505979, macOS 50036505741,
Coverage 50036505813, Sanitizers 50036505763). Add validated-only
bernstein_range(SizeType subdivision_depth) and the corresponding subbox
and depth overload. Depth zero preserves the existing single-hull path.
Convert the centered or pulled-back polynomial only once; split its
Bernstein representation at exactly one half by the Algebra de Casteljau
kernel. Visit positive-degree axes cyclically, skip constant axes, and
stop at the specified binary depth or a constant polynomial. At most
2^depth leaves are visited; this is a fixed-depth strategy, not an
adaptive solver or a claim of optimal axis selection. Intersect the hull
of the two child bounds with the parent bound at each node, guaranteeing
monotonic tightening across depths even for inexact coefficients.
Add the original uniform remainder once after the recursion. No change
to the default range(), model restriction, sweeping or dependencies.

Two additional normalized DP/MP fixture registrations exercise all six
validated coefficient variants. Check exact hulls for squares, cycling
across two axes, degenerate axes and singleton boxes, constants and arity
zero, zero-depth equivalence, invalid boxes, preservation of error and
term count, non-dyadic conversion weights and coefficient uncertainty.
The latter checks require containment and monotonic refinement rather
than an unjustified exact hull. Physical depth overloads and Python
bindings remain subsequent increments. No local execution or apply-format.

## 2026-12-17 — F1: native Bernstein subdivision on physical patches

The normalized subdivision increment b5545ce passed all five functional
workflows (Ubuntu 50058105054, Windows 50058105025, macOS 50058105055,
Coverage 50058105042, Sanitizers 50058104997). Add nonvirtual scalar
and vector patch overloads bernstein_range(depth) and
bernstein_range(subbox, depth), constrained by a separate normalized
subdivision capability so existing unsubdivided overloads retain their
original requirements. Reuse the certified physical-to-normalized box
map from 89133e2 once per call; delegate the depth and the resulting box
to the normalized kernel. Vector components independently subdivide their
own Bernstein representation, preserving their distinct uniform errors.
No common partition or joint image is claimed. Empty vectors still
validate the requested domain. Depth counts binary splits per path,
not per axis; at most 2^depth leaves per component. No new sweeping,
restriction, conversion algorithm or change to range().

One additional patch regression covers the four existing validated raw
and Bounds DP/MP128 aliases. Analytic full-domain and subbox bounds for
sums of squares, depth-zero equivalence, separate vector remainders,
monotonicity, asymmetric and degenerate boxes, singleton, non-dyadic
normalized point, empty vector and invalid-domain rejection. Preserve
all previous tests. No local execution or apply-format. Python binding
and equivalent tutorials remain subsequent increments.

## 2026-12-17 — F1: Python Bernstein range overloads

The physical subdivision increment 7e9aafc passed all five functional
workflows (Ubuntu 50066338698, Windows 50066338487, macOS 50066338421,
Coverage 50066338498, Sanitizers 50066338351). The Python bindings expose
all four existing C++ Bernstein range overloads, with named subbox and
subdivision_depth arguments, on the already exported validated raw DP
Taylor model, DP scalar and vector Taylor function models, and MP vector
Taylor bridge. Delegate directly to the C++ certified kernels; return the
native validated interval or box, not sampled values or DP approximations.
The MP vector bridge reuses the FloatMPUpperBox registered by Geometry's
affine remainder binding, including coordinate_bounds for MP access.
No change to the default range or approximate models. No new Python
classes for absent normalized/scalar MP or Bounds/UpperInterval variants;
that broader Taylor binding coverage remains an explicit F0/F6 item.

Three Python regressions exercise full-domain, exact-subbox, depth and
subbox-plus-depth overloads, named arguments, analytic bounds with distinct
remainders, invalid domains, preservation of error and default range,
absence of approximate certification, and MP-native component access.
The MP bridge constructs exact quadratic functions with its existing
precision parameter. No C++ algorithm, dependency pin or existing test
changed. No local native build, execution of the Python tests or
apply-format. Equivalent language tutorials and model benchmarks remain
subsequent F1 increments.

## 2026-12-17 — F1: equivalent C++ and Python Bernstein tutorials

The Python binding increment 9a0d6c4 passed all five functional workflows
(Ubuntu 50069904348, Windows 50069904310, macOS 50069904239,
Coverage 50069904435, Sanitizers 50069904485). Extend the existing installed
Function tutorials in both languages, preserving their earlier examples.
Use the same normalized sum of squares with error 1/8, physical domain
[2,6] x [-3,-1], centered half-size subbox, second vector component with
error 1/4, and a 128-bit physical quadratic vector with zero error.
Demonstrate the full and subbox overloads, explicit subdivision depth,
componentwise enclosures and native MP access. Check 17 independent
analytic endpoint pairs in each language, including in Release builds,
with matching output labels; formatting of interval and Bounds objects
need not be identical. Document fixed binary depth, opt-in range and
componentwise semantics in the tutorial README. No library, binding,
dependency or existing test changes. No local execution or apply-format;
installed tutorial execution remains subject to CI. Model benchmarks
remain the next F1 increment.

## 2026-12-17 — F1: model-level DP range benchmark

The installed tutorial increment 22228d1 passed all five functional
workflows (Ubuntu 50083409870, Windows 50083410047, macOS 50083409848,
Coverage 50083410067, Sanitizers 50083409955). Add an independent
benchmark_taylor_bernstein_range target using the existing Benchmarking
Runner, Report and Table. Four synthetic workload functions: polynomial
and tanh barriers B and their residuals R = Lie + B for a two-state
field (y,-x/2). Construct residual expressions before model construction,
never differentiate the Taylor value remainder. Sweep grades 2,4,6,8
on a fixed anisotropic physical domain and an asymmetric subbox.
Measure DP validated construction separately, direct apply, native
range on a prepared model, native restriction plus range, Bernstein
end-to-end at depths 0,2,4, and cumulative native plus Bernstein/2
intersection. All use the same source function and requested box.
Record actual degree, sparse terms, uniform error, range endpoints and
width separately from time. Check subdivision nesting and diagnostic
point overlap outside the timed region; overlap is not a certificate.
Seven samples of eight calls. No claim of speedup or Barr3 performance.

Document local invocation and add an explicitly marked one-off Ubuntu
x86 GCC Release benchmark run ([benchmark-f1]) to compile and exercise
the target without imposing timing gates on ordinary CI. No library,
binding, dependency or existing test changes; no local compilation,
execution or apply-format. The functional CI and actual benchmark
measurements are pending. Full Barr3 comparison remains for SMT.

## 2026-12-17 — F2.1: certified univariate Taylor approximation of tanh

F1 benchmark 70ab6fd: the maintainer supplied the complete DP log
(224 timing rows, 208 enclosure rows, 32 model metadata rows).
At grade 8 Bernstein/2 reduced full-domain polynomial B/R widths
by 48.24%/43.21%, but did not recover the tanh dependency lost in
TaylorModel's sign-crossing fallback (zero polynomial, error 1).
Bernstein remains opt-in. The Ubuntu x86 GCC Release benchmark step
failed in CI (run 50089403395); the other seven Ubuntu jobs and
Windows, macOS, Coverage and Sanitizers passed. The exact failed
step diagnostic is still unavailable, and the supplied log's origin
is not established. F1 is not formally closed. The maintainer agreed
to proceed with F2 in parallel to this outstanding diagnostic.

Reuse Numeric's native certified DP/MP tanh and Algebra's existing
Series<Tanh> recurrence f'=1-f^2 rather than implementing either
again. Add the separate ValidatedTanhTaylorApproximation<PR> API
in taylor_series.hpp, with an explicit finite ordered domain and
exact expansion point of matching precision. Its coefficients
enclose the exact unscaled Taylor jet in powers of x-centre.
The uniform error is the Lagrange remainder: radius^(n+1) times
an outward bound on |f^(n+1)/(n+1)!| over the entire interval.
Compute derivative bounds via interval Series on a closed binary
cover (default depth four); each leaf encloses all its possible
centres, not just samples. All coefficient and remainder operations
use native Bounds; Horner evaluation adds the remainder once.
A singleton has zero truncation error. Reject unsupported degrees
above 32, certificate depths above 8 and nonfinite certificates;
these are explicit initial resource limits, not optimal choices.
No change to the existing TaylorSeries or TaylorModel Tanh dispatch.
No claim of a derivative certificate for the uniform value remainder.

Extend the existing TaylorSeries fixture for DP and MP128:
independent rational Maclaurin coefficients, exact zero parity,
crossing-zero symmetric/asymmetric intervals, smaller certified
errors at higher degree and after partitioning, direct Numeric
point/interval enclosures, singleton, positive/negative saturated
regions and invalid argument/degree/depth. Point checks are diagnostic;
the Lagrange theorem and closed interval cover establish the certificate.
Integration as an opt-in model operation, benchmark and Chebyshev
comparison remain separate increments. No local compilation,
test execution or apply-format.

## 2026-12-17 — F2.1: operator-independent certified Taylor series

The previous e1eebab increment failed all five functional workflows.
The maintainer supplied the macOS Debug compiler diagnostic: the
declaration Series<Coefficient> series(Tanh(), Coefficient(centre))
was parsed as a function declaration (most vexing parse), so indexing
series[k] failed for both DP and MP. Use brace initialization in both
the centre and interval derivative paths. Other CI failures without
their exact logs are not attributed to this cause.

Replace the unpublished-in-release, newly introduced tanh-specific
representation with ValidatedTaylorSeries<PR> (no operator parameter
in the result type) and validated_taylor_approximation(op,domain,
centre,degree,depth). The operation selects the existing Algebra
Series recurrence; the result retains only domain, centre, interval
coefficients and independent Lagrange truncation error. Preserve the
legacy TaylorSeries<FloatDPBounds> raw-coefficient contract and all
previous tanh checks. Do not retain a tanh-specific compatibility
alias for this unverified incremental API.

Initially allow the audited globally smooth stateless operations
Tanh, Atan, Exp, Sin, Cos and Sqr. The explicit constraint prevents
accidentally certifying a singular or unimplemented recurrence.
Log, Sqrt, Rec, Tan and other operators require further domain and
recurrence audit before enabling. Reject nonfinite or unordered
coefficient/derivative intervals; use the same binary cover, radius
factor and Horner evaluation for every operation. No new recurrence
or arithmetic implementation in Numeric or Algebra. The new DP/MP128
tests use rational analytic coefficients, point diagnostics, degree
comparisons, exact polynomial truncation, nonzero centre, wide and
singleton domains. The existing tanh tests retain their coverage.

The existing compose(TaylorSeries, TaylorModel) and
compose(AnalyticFunction, TaylorModel) paths need separate audit
before integration (including the legacy derivative-monotonicity
FIXME). No dispatch or default behavior changes in this increment.
The F1 benchmark CI diagnostic remains outstanding. No local C++
build, test execution or apply-format.

## 2026-12-17 — F2: remove unused series containers; separate approximation from basis

The 888561a increment failed all five functional workflows. Observed
Debug compilation completed before test failures; exact assertion
diagnostics are unavailable through the connector. Do not claim a
specific cause or a restored gate.

Audit all 99 C++/Python source files of Function at 888561a and the
organization-wide index (47 accessible repositories, 46 indexed).
TaylorSeries only has its definition, dedicated tests, umbrella
include and a never-called legacy compose overload with mismatched
template argument (precision vs Bounds) that mutates a const input.
ValidatedTaylorSeries only has its new tests; no downstream call found.
Integration's similarly named solver families are unrelated. The index
is stale for recent Function commits, so the complete Function source
scan was used there; no external API-consumer guarantee.

With maintainer approval, remove both series containers, their header,
and the unused compose overload. Replace their test target with
test_polynomial_approximation. Keep Algebra Series (coefficient
generation), existing TaylorModel representation and default dispatch.
The new polynomial_approximation.hpp exposes functions, not a model
hierarchy: certified_taylor_truncation_error and
validated_taylor_approximation(op, argument_model, centre, degree, depth).
Use F0 construction and validated-range capabilities plus native
constant, ball and model arithmetic. No access to basis coefficients
or assumptions about their storage. The existing model range includes
the inner remainder. Horner in the model's native arithmetic charges
coefficient uncertainty, sweeping, rounding and input uncertainty;
add the separately certified Lagrange remainder once. The result is
the same model type, without a new persistent univariate representation.
No default transcendental dispatch or existing AnalyticFunction
composition changed. Degree/depth resource limits unchanged.

Migrate independent rational coefficient, parity, remainder magnitude,
depth and grade checks, symmetric/asymmetric/wide/saturated/constant
domains and invalid requests. Exercise native composition for all six
validated raw, Bounds and UpperInterval DP/MP model variants, plus
multivariate uncertain input, preservation of the input, exact square
and sweeping. The retired class's output format and dense zero-term
storage are not model contracts; native sweeping has a strict threshold.
The removed series evaluator's outside-domain precondition is not a
new model evaluation guarantee; certificate construction validates its
domain and centre. No evidence that this resolves the unknown 888561a
test failure yet. No local build or apply-format.

Next: validate this path, audit existing AnalyticFunction composition
and NormedAlgebraOperations, then develop Chebyshev approximation with
the same model-oriented contract. Approximation algorithm, native basis
and bounding strategy are orthogonal; no mandatory virtual base or
wholesale TaylorModel rewrite. ChebyshevModel and BernsteinModel will
reuse the existing F0 concepts and ScaledFunctionPatch<M> where possible.
F1 benchmark CI diagnostic remains outstanding.

## 2026-12-17 — F2: correct the native evaluation test adapter

All five functional workflows for caf37c8 failed. The maintainer
supplied the macOS Debug compiler log (job 154477319948): eight
errors, all from cast_singleton at lines 152 and 226 of
test_polynomial_approximation.cpp. For the raw and Bounds coefficient
variants (DP and MP), evaluate with Vector<Bounds> already returns
Bounds, for which the visible overload set has no cast_singleton.
The UpperInterval variants require the existing interval conversion.

Use a local evaluate_bounds adapter which materializes the evaluation
result and selects the conversion with if constexpr. Return a Bounds
value directly when that is already the native result. Otherwise use
cast_singleton on the materialized interval. Reuse at both call sites;
all six instantiations and every numerical assertion are unchanged.
No changes to production code, certificates, dispatch, dependencies
or compatibility. This fixes the reported compile error, not a
verified runtime gate; the previous 888561a assertion failures still
lack their precise diagnostics. No local build or apply-format.

The maintainer clarified the project into two phases: F0-F6 deliver
fully functional Chebyshev and Bernstein models, native operations,
common contracts and C++/Python substitution tests while preserving
the existing TaylorModel API and defaults. Only after parity and
explicit authorization, M1 migrates downstream consumers toward
basis-independent interfaces. The Taylor name may remain for actual
Taylor algorithms. The prior removal of unused series containers was
explicitly approved, not a precedent for further compatibility breaks.
No downstream migration or new architecture work before restoring CI.

## 2026-12-17 — F2: test analytic trigonometric parity as validated enclosure

All five workflows of 0b3c9ec failed. The maintainer supplied the
macOS Debug CTest output: test_polynomial_approximation compiled and
ran; two cases passed (native model composition and exact polynomial
model), one failed (taylor_certificate). The reported failing check
at line 63 demanded exact singleton zero from a sine coefficient;
the actual enclosure was approximately [-2.2204461e-16,2.2204461e-16].

Audit of pinned Numeric 1eae77a798af61ff803780e3b246186fee74cc03:
Operations<Bounds<F>>::_sin in include/numeric/float_bounds.tpl.hpp
computes cos(x-hlf(_pi(x.precision()))). The outward enclosure of pi
can widen sin of an exact zero, and the cosine series's odd
coefficients inherit this width. This is compatible with certified
enclosure semantics; it does not demonstrate a Numeric defect.
Require exact zero to be contained in each even sine and odd cosine
coefficient, and additionally require its magnitude <= 2^-48
(an exact dyadic absolute sanity bound for both DP and MP, not a
claim of optimal MP accuracy). The bound is tighter than 4e-15
and leaves a factor 16 over the observed maximum absolute endpoint.
Retain all other assertions and all model/precision scenarios.
No production, dependency or dispatch changes; no local build or
apply-format. CI must confirm the correction. Do not claim that
unexamined workflow failures are all explained by the supplied log.

Separately, maintainer identified missing polymorphic Bernstein
range on ValidatedVectorMultivariateFunctionPatch, used by Integration.
After the gate, expose the four existing bounding overloads through
the patch interface and mixins, with no Taylor downcast or silent
fallback. Bernstein bounding is part of the validated polynomial
model contract for all three bases; preserve existing range().
Do not introduce a try/optional API for ordinary polynomial backends.

## 2026-12-17 — F1/F0: Bernstein bounding through polymorphic patch handles

Gate eff90ee: all five functional workflows passed (Ubuntu 50108303655,
Coverage 50108303643, Sanitizers 50108304005, macOS 50108303687,
Windows 50108303719). The F2 regression is resolved. F1 benchmark
run 50089403395 step failure remains separately undiagnosed.

Integration uses ValidatedVectorMultivariateFunctionPatch, not a
concrete Taylor patch. Expose all four Bernstein range overloads on
validated scalar/vector FunctionPatch handles, with a single virtual
physical-subdomain/depth hook in FunctionPatchInterface. Dispatch
through both FunctionPatchMixin and FunctionModelMixin, the latter
being the route used by ScaledFunctionPatch. Full-domain calls use
domain(); omitted depth means zero. The result type is the existing
type-erased RangeType (DP outward enclosure even for MP backends).
There is no representation cast or ordinary-range fallback; the
native backend retains all containment and normalization checks.
The generic interface has a throwing default only for compatibility
with nonpolynomial or approximate implementations, not an optional
API for validated polynomial backends. Recompile dependent C++
binaries after this virtual-interface change; binary ABI compatibility
is not asserted. Existing source APIs and ordinary range() unchanged.
Add PolynomialModelBernsteinRange as a required parity capability
for the three validated polynomial bases; check six normalized
Taylor variants. Future Chebyshev and Bernstein models must satisfy
it; no try/optional API.

Test type-erased scalar/vector dispatch in raw and Bounds DP/MP
patches, exact physical subboxes, singleton, distinct remainders,
native equality after conversion, copy and component extraction,
interface dispatch, depth refinement, empty vector, invalid domains,
and unchanged native range. Add four Python overloads to validated
patch bindings, with factory-created type-erased scalar and vector
analytic tests. No changes to Numeric, Algebra or Integration, no
local C++ build or apply-format. The existing typed FunctionModel
handle and non-polynomial backend support are not expanded here.

## 2026-12-17 — F1/F2: approximation accuracy versus Bernstein range cost

Maintainer requested a comparison of Bernstein range starting from
approximations in all three bases, accounting for the cost to reach
representation accuracy. The existing Algebra A4 benchmark starts
from exact polynomials and does not answer this question; the F1
Taylor-only barrier benchmark compares bounds of the same model.
Add an independent opt-in Function benchmark with DP Bounds, actual
Taylor model construction and bernstein_range, native Chebyshev and
Bernstein Algebra polynomials plus explicit uniform error until their
complete model classes exist. Four univariate workloads (tanh on
two intervals, exp, cos); extend to coupled multidimensional models
after implementation. Do not interpret the surrogate timings as
complete-model performance.

Five routes: Taylor/monomial; certified Chebyshev-root interpolant
stored in each of the three bases (same fixed degree 8 control and
independent adaptive degree searches); classical sampled Bernstein
as a deliberately separate method, not optimal Bernstein approximation.
Use the Lagrange interpolation remainder with root product factor
2^-n, validated interval DCT coefficients, and Bernstein's binomial
variance remainder. Match native uniform certificate including
coefficient radius sum or maximum on the reference box, at exact
dyadic targets 2^-4,2^-8,2^-12. Record target misses and post-conversion
certificate separately. Degree grids and resource limits explicit.

Time search (all attempts), selected build, preparation/conversion,
cold full/subbox ranges at specified depths and prepared full-box
ranges, with no fictitious full-box conversion for native Bernstein.
Report endpoint quality independently of approximation error, include
remainder once, verify nesting and overlap with independent Numeric
point enclosures. Derive single and 16 repeated same-box cost
projections from median stages, no double charging successful build
to search. Document limitations and add explicit opt-in GCC Release
workflow step. No changes to production code, existing dispatch,
dependencies or Integration; no local build or apply-format.

## 2026-12-17 — F1/F2: local three-basis benchmark results and shadow warnings

Maintainer supplied a complete local DP benchmark run of 3ccc7c8:
512 timing rows, 72 configurations (54 hits, six misses, 12 fixed-degree
controls). Local compiler reported five -Wshadow warnings, not errors.
Rename the three result_size requires-expression parameters to
result_count and the two degree function parameters to
approximation_degree, preserving all types, defaults and operations.
No format run, no local rebuild. Ubuntu CI 50113489047 failed only
the opt-in benchmark step on x86 GCC13 Release job 154516382175;
the seven other jobs passed. macOS, Coverage and Sanitizers passed;
Windows was still running when checked. The supplied local output
does not identify the CI step failure.

All 12 accuracy targets reached by Taylor and the interpolant in each
of three bases; classical sampling only six. Interpolant needs a lower
requested degree in 10/12 cases, same in two. At tanh radius 1 and
2^-12, Taylor requests 24, interpolation 8, sampling misses at 128.
Search medians 1161.292, 352.583, 378.333, 421.084 us for Taylor,
interpolant Chebyshev, monomial, Bernstein respectively; cold full
depth-2 query 130.500, 37.708, 22.375, 4.875 us. Search+one cold
projection 1291.792,390.291,400.708,425.959 us; search+16 cold
3249.292,955.911,736.333,499.084 us; search+prepare+16 cached
1746.802,461.369,495.458,495.756 us. Same interpolant fixed d8
across four workloads: native Bernstein cold full depth2 4.667-4.875
us, versus 21.334-21.584 monomial and 37.708-45.042 Chebyshev;
prepared hull/subdivision times comparable. Native Bernstein wins
11/12 search+16 cold projections; Chebyshev interpolation wins 7/12
search+one cold and 7/12 cached-16 projections. These are sums of
stage medians, not independent end-to-end measurements.

Important counterexample: fixed-d8 native Bernstein cold subbox
depth2 87.083-90.875 us, monomial 21.375-21.875, Chebyshev
37.708-39.291. Sampled degree128 tanh radius1 target 2^-8:
273950.416 us subbox versus 819.750 us full depth2. Audit pinned
Algebra 9465e67: tensor affine_restrict reads each fibre and
univariate affine_restrict constructs a degree-one polynomial and
calls general compose. Prioritize a dedicated de Casteljau restriction
on contained subintervals (two cuts, endpoint/degenerate handling,
outward rounding, mixed precision), preserve general affine pullback
for extrapolation/reversed axes; test semantic equivalence, then
rerun same benchmark. Do not equate classical Bernstein sampling
with optimal Bernstein representation. No default basis decision:
univariate DP only, other two paths are Algebra surrogates, no
multivariate model arithmetic, composition or Integration timing.

## 2026-12-17 — Repeat basis benchmark with optimized Bernstein restriction

Algebra a870a0088be71c3ae6ec332401ef3e78fa025c7b includes native
contained affine restriction (15f9a2a), maintainer formatting (1c4ca08)
and portable exact dyadic test tolerances. Ubuntu, macOS, Coverage,
Sanitizers and Format passed; Windows pending with explicit maintainer
approval to propagate. Function 2fec96c passed all five workflows.
Geometry 372190c7a3ee02d26f594abfcd529b6f588bb7fa changes only ss/alg.
Update ss/geo to that commit, retaining all other gitlinks and sources.
Repeat the same benchmark with no changes to workloads, certificates,
degree grids or reporting, using the existing opt-in commit marker.
Compare primarily cold/subbox/2, full-domain controls and enclosure
quality. CI timings are diagnostic; use the same local build and host
as the previous run for quantitative before/after conclusions. No
apply-format or local compilation. Geometry and Function CI pending.

## 2026-12-17 — Bernstein restriction rerun and GCC benchmark portability

The maintainer supplied the second local benchmark after 2bc3ac8.
Fixed degree 8 interpolant/Bernstein cold/subbox/2 medians in us:
tanh radius .5 88.834 -> 8.084, tanh radius 1 90.875 -> 8.083,
exp radius 1 87.083 -> 7.834, cos radius 2 87.583 -> 7.791.
Sampled Bernstein degree 128 tanh radius 1: 273950.416 -> 1611.666
us (about 170x). All 54 target hits and six misses retained, with
unchanged selected degrees and reported approximation certificates.
The optimized native restriction removes the observed bottleneck;
no further algorithm changes justified by this experiment alone.

Function 2bc3ac8 passed macOS, Windows, Coverage and Sanitizers;
Ubuntu passed seven jobs, but x86 GCC13 Release opt-in benchmark
failed at compilation. Maintainer supplied the diagnostic:
-Werror=sign-promo on std::to_string of DegreeType (unsigned short).
Explicitly convert the requested degree, selected degree and actual
polynomial degree to unsigned int before formatting. No change to
numeric operations, timing policy, workloads, result schema or tests.
Re-enable the existing benchmark marker to verify the affected job.
No local compilation or apply-format.

Next: introduce deterministic per-call bounding method selection,
independent of representation and approximation method. Preserve
range() and all bernstein_range overloads; Native, Bernstein and
Combined (intersection of validated enclosures) are the initial
strategies. Adaptive is deferred. Expose selection on concrete and
type-erased scalar/vector validated models and physical patches,
including Python. Do not globally replace Taylor range(): its
quadratic-aware sparse algorithm remains inexpensive and can give
tighter bounds than unsubdivided Bernstein. Measure downstream
end-to-end consequences before changing defaults.

## 2026-12-17 — F1: unified selectable bounding API

Baseline 443dcdaa220e107621d24fabd8f80d2b8fe1c0b0 passed Ubuntu,
macOS, Windows, Coverage and Sanitizers. The maintainer explicitly
superseded the preceding compatibility decision for bernstein_range:
range() is the only public bounding API; no compatibility alias remains.
Other Phase I Taylor APIs and default behavior remain unchanged.

BoundingMethod is independent of basis and approximation construction.
Native selects the existing full-domain range, or certified affine
pullback followed by that range for a normalized subbox. Bernstein uses
the existing control-hull kernel and optional binary subdivision.
Combined intersects the two independently validated enclosures.
Nonzero Native subdivision depth and unknown methods are rejected.
Physical patches normalize outward once, handle degenerate axes and
validate even empty vector patches. Type-erased FunctionModel dispatch
preserves the concrete precision; FunctionPatch keeps its existing
canonical range type. Unsupported backend strategies fail explicitly.
Approximate models retain ordinary range without certified strategies.

Replace PolynomialModelBernsteinRange with PolynomialModelSelectableRange.
Migrate C++ and Python consumers, including the MP bridge, tests,
tutorials and both benchmarks. Preserve all earlier Bernstein reference
assertions and add Native equivalence, Combined analytic bounds,
subbox refinement, invalid depth and polymorphic dispatch checks.
The Taylor benchmark now invokes the production Combined API instead
of independently intersecting results; its historical native restriction
and prepared-range measurements remain separate. No timing comparison
between implementations is claimed without rerunning the benchmark.

This increment is a scoped, authorized API change; no gitlink updates,
consumer repository migration, adaptive selection, apply-format or
local build. Source audit is not a functional gate. CI verification of
this increment is required before proceeding to the reusable certified
Chebyshev approximation API (F2).

## 2026-12-17 — F2: reusable certified Chebyshev interpolation

Extract the interval DCT and nodal-product Lagrange certificate from
benchmark_approximation_bernstein_range into polynomial_approximation.hpp.
The basis-neutral CertifiedPolynomialApproximation result separates the
polynomial, physical domain and uniform analytic remainder; coefficient
uncertainty stays in the polynomial. certified_chebyshev_interpolation
constructs the exact-root interpolant on a general finite physical interval.
The affine midpoint and radius are outward bounds on exact real quantities,
not a silently rounded coordinate map. For a singleton use a constant with
zero analytic remainder. The normalized node product is 2^-n T_(n+1)(t);
reuse the audited derivative certificate on the entire physical interval.
Support the same operators, degree <=32 and partition depth <=8 as the
existing Taylor certificate. No sampled residual is used for validation.

Test DP/MP128, analytic coefficients of an asymmetric quadratic, conversion
to monomial, six smooth operators, endpoint/interior inclusion, refinement
of the certificate, a symmetric Taylor/interpolation certificate comparison,
singletons, degree zero, a wide interval, and invalid degree/depth.
The existing benchmark calls the new construction without changing its
workloads or reporting. No default elementary-function change; composition
with uncertain inner models, neutral strategy dispatch, Python and native
Chebyshev/Bernstein models remain separate increments. No local build,
apply-format or gitlink updates. CI and benchmark remeasurement pending.

## 2026-12-17 — F2: compose a certified Chebyshev interpolant in a native model

Add compose_certified_chebyshev(source, argument) to reuse an existing
certificate and validated_chebyshev_approximation(op, argument, degree,
certificate_depth) to construct on the full validated inner range. Check
physical-domain inclusion (including the inner remainder), dimension,
precision and finite nonnegative remainder. The caller must supply a
valid certificate of the outer function. Normalize by enclosing the exact
physical midpoint and reciprocal half-width; reject an unrepresentably
small positive half-width instead of assuming exact normalization. Degree
zero, including a singleton domain, needs no normalization or division.

Evaluate the Chebyshev expansion by Clenshaw recurrence using native model
arithmetic, not a conversion to monomials. Coefficient uncertainty is
lifted through the existing model-constant adapter, and all inner remainder,
rounding and sweeping errors are propagated by model arithmetic. The
normalized exact argument is in [-1,1], even if its model range is wider.
The outer analytic certificate is added exactly once. No claim that this
first generic Clenshaw path is the most accurate or fastest algorithm.

Add tests on six raw/bounds/interval DP and MP128 Taylor variants: all
six smooth operators, asymmetric intervals, certificate reuse on a strict
subdomain, analytic square accuracy, reject inner remainder extending
beyond the certificate, multivariate uncertain argument, singleton and
degree-zero cases, and invalid construction parameters. Preserve all prior
assertions and default Taylor transcendental paths. No Python or neutral
strategy dispatch yet, no gitlink changes, no apply-format or local build.

## 2026-12-17 — F2: representation-independent approximation dispatch

Add ApproximationMethod::{Taylor, Chebyshev} and approximate(op, argument,
method, degree, certificate_depth=4). The method and degree are explicit;
there is no automatic strategy, fallback or implicit change to the existing
transcendental operators. Return the same model type with its native
arithmetic and properties, not a basis-specific container. Both methods
use the full native inner range including the uniform remainder. The
Taylor branch selects the representable range midpoint as expansion
centre and delegates to validated_taylor_approximation; the explicit-centre
entry point is retained. The Chebyshev branch delegates to the certified
interpolation/composition path. Unknown methods fail explicitly. The
certificate partition depth is unrelated to Bernstein bounding subdivision.

Test direct-path equivalence and independent point enclosures with a
nonzero inner remainder for all six certified operators, on raw, Bounds
and interval DP/MP128 Taylor variants. Check singleton, invalid method,
degree and certificate depth, and input preservation. No new backend or
Python bindings in this increment. Preserve all prior APIs and defaults;
no gitlink changes, consumer migration, apply-format or local build.

## 2026-12-17 — F2: Python access to certified approximation dispatch

Use the maintainer's Function 6361a66a30459b5373edc933bd64ed776b7951b6
as parent, after 13e352f95c4238d8236c0d7282fc20360ae8e92d. The latter
renamed derivative_order to avoid generator shadowing and updated ss/geo
to fcee06b616b3f791e0343aae3217a523439b14b9; the former renames degree
in the interpolation and approximation constraints. Preserve both fixes
and all gitlinks. The new parent passed all five functional workflows
(Ubuntu 50147752531, macOS 50147752642, Windows 50147752627,
Coverage 50147752486, Sanitizers 50147752725). The new C++ binding uses
approximation_degree to avoid the same shadowing, while Python retains
the keyword degree. Previous dispatch f184f825 also passed all five
functional workflows.

Expose ApproximationMethod::{Taylor, Chebyshev} and the neutral module
function approximate(op, argument, method, degree, certificate_depth=4)
for the already exported normalized ValidatedTaylorModelDP. Python op
is one of the explicit names tanh, atan, exp, sin, cos, sqr; unsupported
names raise ValueError. These names select the six native C++ operator
tags, with no Python callbacks or duplicated numeric algorithm. The
separate binding translation unit limits template instantiation burden
on the existing large function binding. Do not expose certified dispatch
on approximate models or claim Python parity for normalized MP/bounds/
interval models that are not yet exported. Physical patch composition
and reusable certificate objects are not added as Python APIs here.

Tests exercise both methods and all six operators with nonzero input
remainder, independent numeric reference inclusion, singleton exactness,
invalid degree/depth/operator/model and input preservation. Equivalent
C++ and Python tutorial workloads also show bounding strategy selection
independent of approximation method. No new representation, changes to
native defaults, gitlink updates, local compilation or apply-format.

## Activation parity: dependency integration (ACT-17)

Integrate Geometry at 21c8e6409156b20ae33fa7a121398ab96ab3e4bc and
Benchmarking at 3f5a535280d6d7a979b3fa9c435b395945a568fa together.
Geometry and its Algebra dependency (2d8484ac7466106f76d09ff65bba530829099116)
both passed all six workflows. This isolates dependency propagation from
new Function activation implementations and allows the existing installed
Python tutorial (previously failing with NameError for tanh) to be checked
without a Python workaround. The Function parent passed two of five
functional workflows. No local build or apply-format was performed.
Native Formula/Procedure, model and certified approximation support for
sigmoid and softplus remains to be implemented and verified separately.

## Activation parity: Formula and Procedure dispatch (ACT-18)

The expanded Numeric UnaryElementaryOperator variant includes Sigmoid and
Softplus, but the Function affine visitor lacked their typed overloads,
and the backward visitor lacked their typed contractors. Add both before
the variant dispatch, using the existing tanh contracts: nonlinear in a
selected coordinate unless the argument is constant in it; propagate an
empty output constraint, otherwise retain the full input interval. This
conservative backward contractor does not claim inverse-image pruning.
The generic Formula differentiation visitor already delegates to the
operator derivative; no derivative algorithm is duplicated here.
Extend the existing affine classification, native Procedure forward
evaluation and empty/nonempty backward tests. No existing assertions,
Taylor defaults, dependencies or Python APIs are changed. ACT-17 has
cross-platform build failures; compiler diagnostics are unavailable, so
this fixes statically identified omissions without claiming that they
account for all failures. Local compilation and apply-format not run.

## Activation parity: exact endpoint comparison in contractor tests (ACT-22)

The maintainer's ACT-21 test output reports 19 passed and one inconclusive
Procedure case, elementary_empty_backpropagation, at the new directed
endpoint equality checks. The nonempty-target contract for Sigmoid and
Softplus requires the input interval to remain exactly unchanged. Compare
both raw endpoints against the exact reference interval [-1,1], following
the existing Abs and Hlf tests, instead of asking the directed comparison
to prove equality to an integer. Retain both operators, both endpoint
checks and the empty-target checks. No change to production contractors,
dependencies or test scenarios. The reported run reached test execution;
this is not a complete cross-platform validation of the ACT-21 fix.
No local compilation or apply-format; verify the new functional CI.

## Activation parity: certified C++ approximation (ACT-23)

Admit Sigmoid and Softplus to CertifiedTaylorOperator, using the existing
validated Series recurrences from Algebra. The same Taylor derivative
certificate, Chebyshev interpolation and native model composition apply;
no changes to the error formula, default elementary dispatch, degree
limits, dependency pins or public TaylorModel compatibility. Add
independent analytic series coefficients, singleton remainder checks,
fixed-domain degree comparisons and value enclosure checks to the
existing DP/MP scalar and six validated-model backend tests. Both
methods are exercised with nonzero input remainder through approximate.
The existing cases are unchanged. Python binding and paired tutorials
are reserved for a separate increment after the C++ gate. No local
compilation or apply-format performed.

## Activation parity: certified Python dispatch and paired tutorials (ACT-24)

Extend the existing normalized ValidatedTaylorModelDP Python dispatcher
with Sigmoid and Softplus, forwarding directly to the ACT-23 C++ kernels.
Retain all existing operators and validation of degree, certificate depth,
and invalid names. Both methods exercise a nonzero inner remainder in
Python; compare against the native scalar interval kernels. The paired
C++ and Python tutorials demonstrate all three activations with identical
input, degree, depth and range strategies, retaining the containment
checks. No new approximation implementation, default dispatch changes,
Gitlinks or local build. This binding has the same normalized model scope
as before; broader Python model parity remains a separate requirement.

F2 completion requires certified coverage of every elementary operation,
not only globally smooth unary functions. Audit operator domains, reject
undefined inputs, and use sound alternate certificates at defined
nonsmooth points or finite singular derivative boundaries. Reuse the
certification infrastructure in the model operations where appropriate;
keep construction strategy independent of polynomial basis and preserve
existing Taylor defaults and compatibility during phase I. ACT remains
the immediate priority, including Symbolic, before the remaining F2 work.

## 2026-12-23 — certified square root at zero

Expose `Sqrt` through the existing Taylor and Chebyshev dispatch in C++
and Python. The full model range, including the inner remainder, must
be nonnegative. Strictly positive intervals use the existing derivative
majorants. For a nonnegative interval touching zero, retain the requested
polynomial construction and bound its residual by interval evaluation on
a closed binary cover. Taylor uses the physical interval; Chebyshev uses
the normalized interval and the certified physical coordinate map.

A singleton, including zero, uses the scalar image with zero analytic
remainder. An explicitly requested positive-degree Taylor expansion
about zero on a nonsingleton remains undefined. The neutral Taylor
dispatch can choose the positive endpoint when the midpoint rounds to
zero. DP and MP tests cover the regular and singular branches, interval
subdivision, and the domain check including input remainder.

## 2026-12-23 — certified inverse sine and inverse cosine

Expose `Asin` and `Acos` through the C++ and Python certified dispatch.
Require the full argument range to lie in the closed interval [-1,1].
Strictly interior intervals use the Algebra derivative recurrences and
the existing Taylor and Chebyshev remainder bounds. Intervals touching
either endpoint use the same interval residual certificate as `Sqrt`.
The singular expansion centres are allowed for degree zero and singleton
domains. The automatic Taylor centre uses the other endpoint if the
midpoint of a nonsingleton interval rounds to a singular endpoint.
DP, MP and Python tests exercise both endpoints and the interior.

## 2026-12-23 — certified tangent on a single branch

Expose `Tan` through the C++ and Python certified dispatch. Require a
finite validated scalar image of the whole argument range, including
input error. The Numeric interval kernel detects poles even on shifted
branches and encloses the scalar image of a pole-free interval. Apply
the existing Algebra derivative bounds there. Intersect each enclosing
Chebyshev node with the certified physical domain before evaluating
tangent. Test the central branch, both adjacent branches and domains
containing poles in DP and MP, plus a shifted branch in Python.

## 2026-12-23 — certified absolute value across the cusp

The explicit C++ and Python dispatch accepts `Abs` on any finite
ordered range. Taylor uses its constant value at degree zero. At higher
degrees its Taylor polynomial on the centre's branch is the signed
identity, and its exact uniform residual is twice the extent on the
opposite branch. On a nonsingleton interval a positive-degree Taylor
centre must have strict sign. When the automatic midpoint is zero,
select the endpoint with greater magnitude, choosing the positive
endpoint on a tie.

Chebyshev interpolation has zero analytic error at positive degrees on
a signed interval. When the range crosses zero, retain the interpolant
and bound its residual on the existing binary cover. DP, MP and Python
tests exercise the cusp, and the C++ tests also cover one-sided intervals,
the singleton zero and a sign change introduced by the inner remainder.

## 2026-12-23 — certified pointwise minimum and maximum

The binary C++ and Python dispatch uses the native half-sum of the two
models and the certified absolute value of their half-difference.
Subtract this term for `Min` and add it for `Max`. Form the halves before
the sum and difference to keep intermediate scalar ranges smaller. The
degree and depth select the outer absolute-value approximation. Native
arithmetic accounts for the uniform errors of both operands. DP and MP
tests cover crossing and ordered operands, including a nonzero inner
remainder and degree zero. Python exercises both binary names.

## 2026-12-23 — certified integer powers

The C++ and Python dispatch specifies the integer exponent separately
from the approximation degree. Nonnegative powers allow zero and
negative arguments. Negative powers require a strictly signed range,
including the input error. Reuse the Algebra series for coefficient and
derivative enclosures, and intersect Chebyshev nodes with the certified
physical interval before scalar evaluation.

The most negative signed exponent has no representable opposite.
Evaluate that power by squaring the power of the half-exponent. For the
Taylor and derivative coefficients, multiply the two half-exponent
series with interval arithmetic. This keeps the exponent passed to
Numeric representable. DP and MP tests cover signed branches, zero,
the minimum exponent, and rejection when the inner error reaches zero.

## 2026-12-23 — certified real integer roots

The explicit C++ and Python dispatch takes a nonzero integer root order.
Even orders require nonnegative arguments. Odd orders allow negative
arguments, with the sign preserved. Negative orders require a range
excluding zero and have decreasing scalar images on either branch.
Use validated endpoint evaluation through exp and log of the magnitude.
An endpoint at zero has image zero for positive orders.

For general orders, the local series of a root on a strictly signed
branch has coefficients satisfying
`a[k] = (1/order - (k-1)) a[k-1] / (k centre)`. On a domain containing the
finite singular point zero, retain the requested Taylor truncation or
Chebyshev interpolant and certify its residual on interval covers.
For orders -1, 1 and 2 reuse the reciprocal, integer power and square
root implementations. Test inclusion on both signs of odd roots,
positive even roots touching zero, and rejection of invalid ranges.

## 2026-12-23 — certified approximation coverage across native Taylor models

The explicit C++ dispatch covers 15 unary, two binary, and two
integer-graded operations. The common dispatch test exercises all 19
with Taylor and Chebyshev on normalized Taylor models with raw,
bounds-valued and interval-valued coefficients, in DP and MP. It also
covers the closed inverse-trigonometric endpoints, zero-touching roots
and absolute value across its cusp in all six variants.

Construction, signed and affine transformations, addition, subtraction,
multiplication and multiply-add use native validated model arithmetic.
A quotient can also be constructed as native multiplication by the
certified reciprocal of a strictly signed denominator model. Predicates
and comparisons use their native logic results.

The Python dispatcher exposes all 19 operations for the normalized
`ValidatedTaylorModelDP` class. Additional normalized Python model
classes require their own bindings. The C++ coefficient variants are
variants of Taylor models. Native Chebyshev and Bernstein Function
models have separate implementation milestones.

## 2026-12-23 — coupled multivariate approximation benchmark

Extend the existing approximation/range benchmark with a fixed-grade
comparison of the explicit Taylor and Chebyshev strategies on complete
normalized bounds-coefficient Taylor models. Compose tanh and softplus
on a coupled two- or four-variable polynomial with a nonzero input
remainder. Use the same graded sweeper and certificate depth, report
intermediate and final uniform remainders, actual degree, sparse term
count and native/Bernstein range widths, and time the full nonlinear
composition and the two range queries separately. Independent interval
point containment checks include the input uncertainty; they are
diagnostic rather than a global proof. This experiment neither changes
the default arithmetic nor claims to compare native Chebyshev and
Bernstein Function models. The existing one-off [benchmark-bases-range]
CI marker is reused for this diagnostic measurement.

## 2026-12-23 — local approximation benchmark results and CI policy

The maintainer supplied a complete local run of the approximation
benchmark introduced in ef0a62f. Both the univariate and the coupled
multivariate tables were printed, so the benchmark's diagnostic checks
completed. Host/CPU, compiler and exact build configuration were not
included in the supplied output; the measurements are descriptive,
not a portable performance gate.

All 12 univariate workload/accuracy combinations reached their target
with Taylor/monomial and each of the three interpolant representations.
Classical sampled Bernstein reached six of 12 targets on its declared
finite degree grid, and none of the four 2^-12 targets.

On the coupled Taylor model, Chebyshev composition took more median
time than Taylor in all eight matched dimension/grade pairs (ratio
1.037–2.159), while giving smaller final uniform remainders in all
eight (reduction 0.05–61.38 percent). At dimension four, grade two,
Taylor and Chebyshev composition took 12.082 and 15.331 ms, and final
remainders were 0.196832 and 0.076011, respectively. Their depth-two
Bernstein widths were 0.924914 and 0.610846. At dimension two, grade
eight, the remainders were nearly identical (0.0221594 and 0.0221485)
despite a 2.159-fold composition cost. At dimension four, grade eight,
Taylor's Bernstein query took 6.184 ms against 10.166 us for native
range, narrowing the width from 1.104951 to 0.589903.

These are fixed-grade comparisons, not equal-accuracy comparisons.
The reported uniform remainder excludes the coefficient uncertainty
relative to midpoint coefficients. Native Chebyshev and Bernstein
Function model classes are not being compared. Keep Taylor as the
existing default; investigate equal-budget selection and amortized
range costs before choosing another default.

At the maintainer's request, remove both opt-in performance benchmark
steps from the Ubuntu workflow and their commit-message markers from
the benchmark README. Keep local executables, CMake targets, tests,
the functional CI matrix and unrelated patch diagnostics unchanged.
Performance measurements are local only.

## 2026-12-23 — normalized MP Python certified dispatch

Reuse the existing operator-name resolution and dispatcher registration
through a model type template. Export the normalized raw-coefficient
ValidatedTaylorModelMP with explicit precision and native trivial
sweeper, matching the existing physical MP vector bridge convention.
Expose native construction, basic model arithmetic, evaluation, error,
degree, term count and full-domain range. All 19 certified operations
are available through the same Python approximate overloads for DP and
MP; no conversion through DP or duplication of numerical algorithms.
The MP test exercises both methods on all 19 operations with interval
references, including domain rejection and input preservation.
This is a normalized MP bridge, not yet full Python Taylor calculus or
the bounds/interval-coefficient bindings. The DP API remains unchanged.

## 2026-12-23 — normalized bounds-coefficient Python dispatch

The raw MP binding in ec66d88 required an explicit const error accessor
to resolve the static, mutable and const overloads; fix 6a1c698 passed
all five functional workflows (Format pending maintainer checkpoint).
Generalize that bridge to the native model type and export
ValidatedBoundsTaylorModelDP and ValidatedBoundsTaylorModelMP. The
existing raw DP/MP interfaces and the single operator-name dispatcher
are preserved. No numerical implementation or model conversion is
introduced. Both bounds variants use a native trivial sweeper with
explicit precision. Reuse the MP test for all 19 operations and both
methods in both bounds precisions; additionally exercise a
non-singleton coefficient without an artificial uniform error.
The interval-coefficient bindings, complete MP sweeper API and
remaining native model calculus are separate increments.

## 2026-12-23 — normalized interval-coefficient Python dispatch

The bounds DP/MP increment 7b6d0f1 passed all five functional
workflows; Format remains red pending the formatting checkpoint.
Register the two native interval-coefficient variants through the
same normalized model binding and operator dispatcher. Constant
construction reuses the C++ certified model_constant helper, which
lifts validated bounds into the appropriate native numeric type.
Evaluation preserves the native upper-interval result instead of
converting the model or returning a different numeric representation.
The shared test covers both approximation methods and all 19 operators
in both interval precisions, with explicit interval-to-bounds views
only for the containment assertions. Non-singleton coefficient tests
also check that no separate uniform remainder is introduced at
construction and exercise all three bounding strategies.
All six normalized validated Taylor variants are now exposed in the
dispatcher; qualification of this increment, complete Python sweeper
and calculus parity, and physical-model interfaces are separate gates.

## 2026-12-23 — normalized DP sweeper parity

The interval dispatcher test in 81b9ac9 incorrectly requested a
nonzero subdivision depth for Native bounding. Fix b68c14b preserves
the C++ contract and tests rejection explicitly, then exercises
Native/0, Bernstein/2 and Combined/2. Published before this increment;
functional qualification remains open.

Reuse Algebra's existing SweeperDP, ThresholdSweeperDP and
GradedSweeperDP bindings for the normalized bounds/interval DP models.
Add native sweeper overloads for construction, coordinates and
constants, policy access and replacement, and both forms of sweeping.
Keep the explicit-precision trivial-sweeper overloads and the
existing raw DP API. Test one-off versus persistent sweeping,
discarded-term remainder containment, threshold and graded policies,
and propagation through both certified approximation methods.

The pinned Algebra commit 13b7871 exports only DP sweepers. MP
sweeper type registration belongs in Algebra, not in Function; do
not duplicate it here. Full MP sweeper parity requires a separate
upstream increment and dependency propagation. This Function
increment does not change dependency pins or numerical algorithms.

## 2026-12-23 — normalized structural calculus in Python

The interval test fix b68c14b passed all five functional workflows;
Format remains red. The DP sweeper increment 5606845 has passed
macOS, Coverage and Sanitizers; Ubuntu and Windows are still running
at the start of this increment.

Expose embedding, partial evaluation and zero-anchored antiderivative
for all six normalized validated Taylor model variants through one
binding template. These operations delegate to the native C++ model
without conversion to a different representation. Partial evaluation
rejects invalid coordinates and values outside the normalized domain
before calling the native operation; the interval numeric conversion
uses the same make_interval convention as certified model_constant.
Test all six variants with nonzero uniform error, exact and uncertain
substitutions, invalid domains, embedding and primitives on both
sides of the origin, while preserving the original model.

Do not expose the existing weak derivative as certified calculus:
TaylorModel::differentiate explicitly clobbers the uniform error.
A uniform remainder does not supply a derivative certificate. A
separate polynomial-only or derivative-certified contract is needed
before extending that operation. MP sweeper registration and native
MP exact-box Python support remain upstream API gaps; no dependency
pins or workflows are modified here.

## 2026-12-23 — checked normalized composition and binary splitting

Expose the existing native compose and split operations for all six
validated normalized Taylor variants using the shared calculus binding.
The underlying normalized compose implementation delegates to Horner
evaluation and adds the outer remainder; it does not itself enforce
domain containment. The Python entry point therefore checks arity,
inner dimensions, equal model precision, and certified native ranges
inside the unit interval before composing. A failed native range test
is conservative rejection, not proof that the actual image leaves the
domain. Nonempty inner lists are supported; zero-arity composition is
not exposed by this increment. Split returns both affine-reparameterized
children and checks the axis index. No new numerical algorithm is
introduced.

Extend the six-variant calculus test with nonzero inner and outer
remainders, both signs of the argument, invalid arity, dimensions and
out-of-domain ranges, both split halves and their common boundary.
This does not yet expose arbitrary normalized subbox restriction,
which should reuse the existing affine pullback instead of duplicating
it. The weak derivative and upstream MP sweeper gaps remain open.
The previous structural calculus commit abdf137 had macOS, Coverage
and Sanitizers green, Ubuntu and Windows running, and Format red at
the start of this increment. No dependency pins or workflows changed.

## 2026-12-23 — shared exact normalized restriction

Extract the existing native affine pullback from subbox range into a
single C++ restriction implementation. Both explicit restriction and
native/combined subbox bounding use the same validated subbox check
and pullback; Bernstein bounding keeps its existing direct path. Full
domain restriction copies the model without sweeping, and full-domain
range still avoids a model copy. Degenerate axes are supported.
Expose the operation for all six normalized Python variants: native
exact DP box and native raw endpoint pairs for DP/MP (Geometry does
not export an exact MP box). Endpoint pairs must share a precision,
which can differ from the model precision; no conversion through DP.
Add C++ tests for full/asymmetric/degenerate boxes, invalid boxes,
native range equivalence and higher-precision MP endpoints, plus
Python tests across all six variants with a nonzero uniform error.
No change to the numerical pullback formula, dependencies or workflows.

At the start of this increment, 87b0c69 passed Ubuntu, macOS and
Coverage; Windows and Sanitizers were running, Format failed.

## 2026-12-23 — checked normalized composition in C++

Move the Python-only composition checks into TaylorModel::checked_compose.
The common validated C++ entry checks arity, dimensions, precision,
bounding policy and inclusion of the inner ranges before calling the
existing native composition. It accepts a native Vector without a copy
or a model sequence (validated before constructing the uniform Vector).
Expose Native, Bernstein and Combined with the same depth contract as
range; the Python two-argument call retains its Native/0 default.
The legacy C++ compose remains unchecked for compatibility with callers
that already establish the domain precondition; unchecked_compose
explicitly names that existing path. No second Horner algorithm.
Do not globally change existing internal composition callers in this
increment; their domain evidence requires a separate audit.

C++ and Python tests across all six variants use x^4 - 1/2, whose
native enclosure cannot prove inclusion while subdivided Bernstein
and Combined can; also reject an actually out-of-domain image and
Native with nonzero depth. Existing remainder and invalid argument
tests remain. At entry, 348ed25 had Ubuntu, macOS and Coverage green,
Windows and Sanitizers running, Format red. No dependency or workflow
changes. Zero-arity and weak derivative contracts remain open.

## 2026-12-23 — normalized composition caller audit and checked substitution

Audit the composition paths in taylor_model.hpp/.tpl.hpp,
scaled_function_patch.hpp/.tpl.hpp and taylor_remainder_policy.hpp.
Exact normalized restriction has geometric inclusion evidence from
_check_subbox; an outward affine enclosure may exceed the unit box
even when the exact affine map does not. Retain its unchecked native
composition explicitly. Direct normalized partial evaluation had
only an index precondition; move the Python domain check and numeric
conversion into checked_partial_evaluate in C++ and retain the legacy
partial_evaluate entry for callers with independent evidence.
The physical scalar/vector partial-evaluation paths check contains
before unscaling. Physical patch composition checks subset of the
inner codomain and outer domain before delegating to its unchecked
path; physical restriction checks subset of exact domains. The
symbolic path separately checks finite segment endpoints, including
the polynomial alone, inherited and fresh input uncertainty, before
the unchecked physical composition. Do not substitute a normalized
range test for these stronger or different physical certificates.
The Bernstein conversion composes algebraic polynomials rather than
Taylor models; it needs no uniform-remainder domain check.

Canonical unchecked scalar composition calls the existing _compose;
legacy compose and checked_compose delegate to it. Componentwise
legacy normalized vector composition explicitly uses unchecked
scalar composition. No numerical changes, no second range check in
already certified paths. Tests cover uncertain substitutions and
invalid coordinates/values in all six C++ variants; existing Python
tests exercise the same common path. No migration of external
repositories or arbitrary legacy callers; vector checked composition
and a systematic downstream audit remain separate tasks.
At entry, 68acbd8 passed Ubuntu, macOS, Coverage and Sanitizers,
Windows was running. Format still requires the maintainer checkpoint.

## 2026-12-23 — checked normalized vector composition

Extract the scalar checked input validation and native-vector adaptation
into a shared internal helper. The checked vector API validates that
all outer components have matching domain dimension and precision,
certifies each inner range exactly once, then evaluates all outputs
through the same componentwise kernel as legacy vector compose.
Native vectors are borrowed; sequences are validated before constructing
a uniform vector. No repeated bounding per output, no change to Horner
or numerical remainder propagation. Python compose accepts a list of
outer models and returns a list of the same native model type.
Native/0 remains the default; Bernstein and Combined are selectable.
Empty outer and zero-arity input remain explicitly unsupported by the
checked API; legacy interfaces are unchanged.

Extend the C++ and Python six-variant tests to compare multi-output
composition with the existing unchecked path, independently propagate
outer remainders, certify a quartic by Bernstein/Combined, exercise
Native success and reject invalid domains, arity, dimensions and mixed
MP precision. At entry, 594f859 passed macOS and Ubuntu; Windows,
Coverage and Sanitizers were still running. Format remains an open
maintainer gate. No gitlink or workflow changes.

## 2026-12-23 — explicit normalized derivative contracts

The legacy weak derivative discards the uniform input remainder;
it is an operation on the stored polynomial and is not a certificate
of the derivative of an arbitrary function enclosed by the model.
Keep that legacy entry point for compatibility. Expose polynomial_derivative
and checked_derivative for the six validated normalized representations
in C++ and Python. Both reuse the same termwise differentiation kernel
and retain its arithmetic roundoff. The checked entry deliberately
requires a zero remainder and finite singleton coefficients: pointwise
enclosure with uncertain coefficients is not itself a derivative
certificate for an arbitrary enclosed function. The polynomial-only
entry instead preserves coefficient uncertainty in the derivative of
the polynomial family, ignoring the original uniform remainder.
Reject invalid coordinates, preserve the input, test exact partials,
nonzero uniform error and uncertain coefficients (bounds and interval).
Do not change physical derivative or gradient legacy contracts yet;
differentiation with a separate derivative remainder certificate is
not implemented.

The preceding Python vector compose overload regression in 91fccc8
was fixed by 46c78d7 using list/tuple-only typed conversion rather
than probing physical model instances for len(). At entry, Ubuntu,
macOS, Coverage and Sanitizers passed for that fix; Windows running.
No dependency pins, workflows or numerical kernel changes.

## 2026-12-23 — checked zero-arity normalized composition

Allow empty input exactly when the outer arity is zero, retaining all
ordinary arity and bounding-policy checks. A native empty Vector carries
the source dimension and precision in its zero element; reject mismatched
precision. An empty sequence has no such metadata and denotes a
zero-dimensional source. The Python list/tuple interface follows this
convention; existing embed explicitly lifts a constant to any desired
positive dimension. The native scalar composition kernel uses structural
embedding rather than Horner for zero-arity input, preserving coefficients,
uniform error and the outer sweeper without arithmetic or fresh sweeping.
The checked vector path shares this mechanism for each output. No change
to nonzero-arity Horner or certificate checking. Empty output remains
unsupported in the checked vector interface.

C++ tests across six model variants cover empty native vectors with
zero and positive source dimension, independent component remainders,
all three bounding policies, incorrect arity and invalid Native depth.
Python tests cover empty sequences, structural lifting, all six models
and independent remainders. The previous derivative fix bafa2d8
corrected the Bounds coefficient conversion; at entry macOS passed
while Ubuntu, Windows, Coverage and Sanitizers were still running.
No dependency pins or workflow changes.

## 2026-12-23 — explicit physical partial derivative contracts

Extend the normalized polynomial_derivative and checked_derivative
contracts to ordinary scalar/vector scaled Taylor patches. A single
physical radius validation rejects invalid axes, nonfinite endpoints
and degenerate intervals before division. Native normalized derivative
kernels handle coefficient uncertainty and arithmetic roundoff; physical
scaling uses the exact domain radius as in the legacy implementation.
Vector outputs share the radius, preserve their individual models, and
reject the whole checked operation if any component is not certified
exact. Preserve the legacy derivative and Jacobian APIs for compatibility.
Python exports the new named operations on the existing DP scalar/vector
and MP vector classes. Full physical MP scalar bindings remain open.

Audit: the normalized gradient and physical Jacobian are gradients of
the stored polynomial, not derivative certificates for arbitrary
pointwise remainder. Interval and symbolic remainder transport in
taylor_remainder_policy.hpp (inherited interval and symbolic composition)
already clobber a copy of the outer polynomial before taking its
gradient over the certified segment; the original outer uncertainty
is propagated independently. Do not change those algorithms or require
the whole symbolic function to have zero remainder. Clarify the legacy
gradient/Jacobian documentation; separate checked Jacobian/gradient
interfaces and external consumer audit remain open.

C++ raw DP/MP calculus tests include physical scaling, independent
component remainder rejection, invalid axes and degenerate domains.
Python tests exercise the existing DP scalar and both physical vector
precisions, including the materialized symbolic remainder and the
original remainder transport assertions. At entry, the zero-arity
commit b02e9c3 passed Coverage and Sanitizers but failed Python on the
missing legacy DP term-count accessor. Fix 6d69da6 adds that accessor
without weakening the test; all five workflows were running at entry.
No dependencies or workflow changes.

## 2026-12-23 — explicit gradient and Jacobian contracts

Extract the exact-polynomial precondition into require_exact_polynomial
and reuse it for checked derivative and checked gradient/Jacobian.
Expose polynomial_gradient and checked_gradient on all six normalized
variants, with dimension, precision and normalized point-box validation.
Reuse the native automatic differentiation gradient kernel; for interval
models only the evaluation argument and resulting covector are adapted
to/from bounds (the model is never converted). The output is a common
bounds covector. For physical scalar and vector bounds-valued models,
validate finite nondegenerate axes and exact physical containment before
unscaling; compare dyadic endpoints rather than rounding the domain to
the evaluation precision. Reuse native gradient and legacy Jacobian
kernels, including physical scaling, without repeated derivative model
construction. Python covers normalized six variants, physical DP scalar
and DP/MP vector. Physical interval-valued gradient/Jacobian and the
MP scalar Python bridge remain separate increments. No changes to the
symbolic or interval remainder-transport kernels or legacy APIs.

Tests cover exact and uncertain point boxes, nonzero uniform error,
uncertain coefficients, invalid coordinates/dimensions and physical
containment. C++ and Python test the new normalized and physical paths;
the symbolic remainder test retains its existing assertions. The
preceding zero-arity fix 6d69da6 passed all five functional workflows.
At entry, 80bf04a passed Ubuntu/macOS; Windows, Sanitizers and Coverage
were running. No dependency pins or workflow changes.

## 2026-12-23 — ordinary physical MP scalar Python bridge

The gradient/Jacobian commit 9a01cda exposed a Python test name
collision: the wildcard module import shadows the builtin range.
Fix 95bfb30 explicitly selects builtins.range, preserving every
Jacobian assertion; all five functional workflows pass on that fix.

Register the existing raw-coefficient physical MP scalar patch in
the ordinary MP bridge before the vector and symbolic registrations.
Use the same native precision-based trivial sweeper convention as
the MP vector bridge. Expose construction from a normalized MP model
or effective function, coordinate/constant/zero, native arithmetic,
evaluation, bounding, restriction, partial evaluation, antiderivative,
and named polynomial/checked derivatives and gradients. Return a
detached normalized model, and provide detached vector components,
native scalar/vector join and checked physical composition. No new
numerical kernels, no conversion through DP, no duplicate registration
of the native normalized MP model. Keep existing vector and symbolic
interfaces unchanged. Tests use an anisotropic physical box at 128
bits, including native subbox range, calculus, mixed scalar/vector
structure and rejection of nonzero remainder as derivative evidence.

This is a scoped physical raw MP increment, not complete parity with
the legacy DP API: full scalar mixed arithmetic and transcendental
dispatch, physical bounds/interval variants, MP sweeper bindings in
Algebra and tutorial qualification remain open. No dependencies or
workflows changed.

## 2026-12-23 — certified physical scalar approximation and mixed MP arithmetic

The preceding MP scalar bridge 27a2405 passed macOS and Ubuntu at
entry; Windows, Sanitizers and Coverage were running. Introduce
physical ScaledFunctionPatch approximation overloads that delegate
unary, integer-graded and binary operators to the common normalized
certified dispatcher, preserving the physical domain and representation.
Binary min/max require identical physical domains and precision before
operating on the normalized models. Register both raw DP and MP physical
scalar types through the existing Python operator-name dispatcher after
both classes are registered. No duplicated numerical algorithm.
Expose ordinary MP scalar model division and mixed bounds-valued
arithmetic in both operand orders using the existing native operators.
The ordinary legacy transcendental API is unchanged; explicit certified
approximate exposes all 19 operations and both approximation methods.

C++ tests compare normalized and physical results and check domain
rejection and inherited uncertainty at DP/MP. Python reuses the all-19
dispatch test on a non-unit physical domain, tests mixed precision and
domain rejection, and exercises mixed arithmetic. No dependency pins
or workflow changes. Full legacy ordinary transcendental binding parity,
physical bounds/interval registration and upstream MP sweepers remain
open.

## 2026-12-23 — physical bounds-coefficient Python patches

The fixture capture fix 0f3f6a5 passed Ubuntu, macOS, Coverage and
Sanitizers at entry, with Windows running. The native physical bounds
DP/MP scalar/vector aliases and their C++ instantiations already exist.
Generalize the raw MP Python bridge into one typed binding template and
register these four existing physical bounds classes. Reuse native
construction, arithmetic, evaluation, selectable bounding, restriction,
calculus, scalar/vector joins, composition and detached model access.
Expose the existing physical certified dispatcher for both bounds
scalar precisions. No conversion to raw-coefficient models and no
duplicate approximation or calculus kernels. Shared Python bridge tests
exercise physical scaling, vector restriction and Jacobian; additional
uncertain-coefficient tests check preservation of a zero uniform
remainder, containment and checked derivative rejection. Extend the
physical C++ dispatch comparison and all-19 Python operator regression
to bounds DP/MP. The legacy raw DP registration is unchanged.

This increment deliberately does not instantiate physical interval
patches: unlike Bounds, these have no existing physical aliases and
function-mixin/factory instantiations. Their numeric evaluation and
gradient/Jacobian contracts need a separate native C++ audit before
Python registration. Precision-based construction still uses the
trivial sweeper. No dependency pins or workflows changed.

## 2026-12-23 — shared physical gradient kernel for interval readiness

The native physical Bounds Python increment f9aeda4 passed Ubuntu,
macOS and Coverage at entry; Windows and Sanitizers were still running.
Audit of ScaledFunctionPatch shows a distinction from Bounds:
UpperInterval coefficients are multivalued, and generic Number evaluation,
single-valued function export and construction from generic functions
are explicitly guarded. The generic mixin and factory instantiations
cannot simply be copied from Bounds without resolving those contracts.
The existing opt-in instantiation probes remain unqualified.

Extract the normalized bounds-returning AD path into
unchecked_polynomial_gradient: it still checks dimension and precision,
but does not impose unit-box containment on a polynomial-only operation.
The ordinary normalized API continues to enforce unit-box inclusion.
Use a single physical scaling helper for the named scalar gradient and
vector Jacobian; exact physical containment is checked before outward
unscaling and the same normalized point is reused across outputs.
The interval AD adaptation is shared with the normalized path, not a
conversion of the model. The checked APIs retain the exact-polynomial
precondition. Legacy Jacobian and remainder transport are unchanged.

Add default C++ tests on all six normalized variants for the physical
scaling kernel, including anisotropic scaling, nonzero uniform error,
uncertain coefficients, strict normalized containment and polynomial-only
evaluation outside the normalized box. This deliberately does not
instantiate or register physical Interval patch classes yet. Next:
qualify concrete interval patch construction/evaluation and distinguish
multivalued native operations from the single-valued erased API before
adding Python bindings. No gitlink or workflow changes.

## 2026-12-23 — exact native physical evaluation and interval instantiation probes

The physical-gradient fix 9067113 passed all five functional workflows.
The maintainer subsequently advanced Geometry in 63a6be3 to 73fdf7a,
which supplies native MP enclosure predicates. The dependency change is
preserved; it is not part of this increment.

Share exact physical point containment between validated evaluation and
the named derivative APIs. Native Bounds and UpperInterval arguments
are checked against the exact DP domain using dyadic comparisons, not
an inward/outward conversion of that domain to the model precision.
Evaluation permits degenerate coordinates, whereas derivatives still
reject them. Check the argument dimension before accessing coordinates.
Scalar and vector native interval patches gain explicit Bounds-input
evaluate/unchecked_evaluate overloads that retain the interval-valued
result; the call operator delegates to that same native path. No
conversion of the model, no duplicated numerical evaluation kernel.

Default tests exercise bounds and interval containment, invalid dimensions,
degenerate axes and exact DP versus low-precision MP endpoints; existing
physical Raw/Bounds contract fixtures now check invalid arguments for
both scalar and vector evaluation/call operators. Extend the existing
opt-in UpperInterval instantiation probes to check native and bounds-input
evaluation, physical derivative scaling and invalid argument rejection,
rather than treating compilation alone as success. Request the existing
one-shot patch diagnostics via the commit marker [patch-probes].
Approximate probes are unchanged; no workflow definition, dependency,
generic erased interface or Python registration is changed.

The concrete Interval patch instantiation and the generic single-valued
mixin/factory boundary are not yet qualified. Inspect individual
compilation/link/runtime probe diagnostics before enabling these classes
in the normal library or Python. The diagnostic workflow is not a
performance benchmark and does not add a recurring execution.

Reconciliation at publication (2026-12-24): the maintainer advanced main
through 577f6e0, 898fc69 and 35c7252 (Geometry 256502a, including the
inverse circular series shadowing fix). All five functional workflows
passed on 35c7252. Each of the six affected files was compared against
63a6be3 and is unchanged by those intervening commits. Reapply the
prepared change on the new tip, explicitly declaring the scalar
ValidatedNumericType alias used by the new overloads. Preserve the
maintainer's changes and introduce no generic global identifiers.

## 2026-12-24 — physical partition and vector calculus Python parity

All five functional workflows passed on 99c3045. The existing opt-in
probe step also ran successfully in Ubuntu GCC x86 Debug
(51533712414, job 159265886859), but its success is intentionally
independent of the individual probe results. The connector does not
expose the job log or annotations; do not infer Interval instantiation
success or failure from this status. Continue with an independent
binding increment on the already qualified Raw and Bounds patches
rather than guessing at linker diagnostics.

Register checked-index physical splitting (scalar and vector, returned
as a tuple) and whole-box vector restriction through one binding
template for all four registered representations. Extend the existing
ordinary Raw MP/Bounds DP/MP bridge with scalar and vector embedding,
Cartesian combinations, vector-vector join, native vector evaluation,
substitution, antiderivatives with and without a physical anchor,
native vector arithmetic, and checked component replacement. Delegate
to existing C++ operations. Component replacement checks index, exact
domain and precision before mutating; detached access is unchanged.
No new numerical kernel, no generic global variable, no dependency
or workflow changes. Existing raw DP bindings are retained.

A common Python regression covers all four physical scalar/vector
representations on anisotropic exact DP domains, verifies both split
children, physical embedding and product domains, vector antiderivatives
and coordinate substitution. Additional checks exercise the extended
bridge operations, including invalid indices, domain and MP precision
mismatch on component replacement. Individual Interval probe evidence
remains outstanding; the new increment does not instantiate Interval
patches or claim their qualification.

## 2026-12-24 — ordinary physical elementary Python operations

All five functional workflows passed on 0d9445f. Extend the shared
Raw MP / Bounds DP / Bounds MP scalar bridge with the ordinary native
sqr, rec, exp, log, sqrt, sin, cos, tan and tanh operations. Bind the
existing ScaledFunctionPatch algebra directly; do not select a fixed
degree, replace the legacy approximation policy, or route through the
explicit certified approximate() dispatcher. Raw DP registration is
unchanged. No new numerical kernel or global identifier is introduced.

The shared Python regression uses all four physical scalar
representations, an exact non-unit one-dimensional DP
domain, native precision and three evaluation points. Independently
computed numeric bounds include a nonzero dyadic uniform error. Check
the concrete result type, physical domain and containment; verify the
input error is unchanged. The other ordinary operators and the
multivalued Interval patch remain separate increments. This test and
the new binding are not locally built or qualified at publication;
no gitlink or workflow changes.

## 2026-12-24 — ordinary physical order and integer powers in Python

At entry 9a84856 passed Ubuntu, macOS and Sanitizers; Windows and
Coverage were still running. Continue the independent ordinary API
increment without waiting for these intermediate workflows.

Register abs, min, max and signed integer pow in the same ordinary
Raw MP / Bounds DP / Bounds MP bridge, including Python abs() and **
operators. Use the existing native lattice and graded algebra dispatch;
do not change the default approximation policy or introduce a new
kernel. The legacy Raw DP binding and the explicit approximate()
dispatcher are unchanged. No global identifiers, gitlinks or workflow
changes.

The Python regression exercises the three newly bound representations
on an exact non-unit physical domain. Independently derived dyadic
enclosures test abs/min/max on both sides of and across a branch with
nonzero uniform error, both operand orders for the binary operations,
and signed integer powers including zero and reciprocal powers.
Check concrete result type, physical domain, precision and input error
preservation. New tests are not locally executed at publication.
Inverse circular and activation ordinary bindings, other API gaps and
individual Interval patch diagnostics remain open.

## 2026-12-24 — ordinary physical inverse circular and activation Python operations

Reconcile both fixes after 8025930. Commit 2436b73 corrects the
Python precision assertion (descriptors have no value equality;
compare the type and, for MP, bits()). The unchanged numerical
scenario then exposed a false zero rejection for the negative power
of x on [2,6]. Commit b830b9d adds the native Taylor Pow fallback:
retry the existing positive-power kernel on the reciprocal of the
original model when reciprocating the powered model fails. The
Python scenario is preserved and C++ tests cover all six validated
normalized representations, including a real pole. All five
functional workflows passed on b830b9d.

Register ordinary asin, acos, atan, sigmoid and softplus in the
shared physical Raw MP / Bounds DP / Bounds MP bridge, delegating
directly to the existing native algebra. The pinned Algebra's
normed composition already supplies these operations and the
closed-domain scalar-image fallback for inverse circular endpoints.
No degree is imposed, no new numerical implementation is added,
and approximate() remains opt-in. The legacy Raw DP bindings are
unchanged.

The new Python test checks concrete type, exact DP domain, native
precision (including the MP bit count), enclosure of independent
numeric Bounds references at three physical points with nonzero
uniform error, and preservation of the input error. It also checks
both closed inverse circular endpoints and rejection of an argument
whose range exceeds [-1,1]. No gitlink, workflow or generic global
identifier changes. Tests are not locally compiled or executed at
publication; the new increment awaits CI. Ordinary Raw DP parity
audit, remaining structural API gaps and individual Interval probe
diagnostics remain open.

## 2026-12-24 — physical Taylor inspection and unit-ball parity

At entry 35d983c passed Ubuntu, macOS, Coverage and Sanitizers;
Windows remained in progress. Audit the legacy Raw DP and shared
Raw MP / Bounds DP / Bounds MP scalar and vector registrations.
Expose precision and scalar degree on the legacy binding, and
standard Python vector length on all four representations while
retaining the legacy _len_ spelling. Add native codomain, norm and
scalar unit-ball construction to the shared bridge. The norm is
the existing native polynomial coefficient norm (not a tight
physical supremum); codomain is the existing exact DP enclosure
interface, whereas range retains its native precision. The unit
ball represents arbitrary values bounded by a unit uniform error.
No numerical kernels, generic global identifiers, workflows or
dependency pins are changed.

The common Python regression checks all four physical representations:
exact domain and codomain, actual MP bit count, polynomial degree,
vector length, independently known norms and the uniform unit-ball
enclosure at an interior physical point. No tests are removed.
Other audit gaps include native coefficient access, lifecycle and
sweeper controls, relations/refinement and generic function
interoperability. Do not equate this increment with complete API
parity or registration of the native Interval patches. Tests are
not locally compiled or run at publication.

## 2026-12-24 — physical native coefficient access and zero lifecycle

At entry 300b06e passed macOS and Coverage; Ubuntu, Windows and
Sanitizers were running. Extend the physical scalar API through a
single binding helper in function-utilities.hpp, shared by legacy
Raw DP and Raw MP / Bounds DP / Bounds MP. Replace the legacy
coefficient registration with this helper rather than maintaining
separate implementations. Read a MultiIndex coefficient by value in
its native representation (Raw or Bounds); a missing coefficient
returns the native zero without inserting a term. Explicit replacement
uses the native expansion set operation, with index dimension and
coefficient precision checked before mutation. The stored expansion
uses normalized coordinates even for a non-unit physical domain;
replacement changes the represented polynomial and preserves its
existing uniform remainder. It is not a certified transformation of
the original function.

Expose create_zero and clear through the normalized model's existing
lifecycle operations, preserving the exact physical domain and
sweeper properties. The test covers all four registered physical
scalar representations: coefficient type and uncertainty, absent
terms, copies and detached reads, insertion and replacement, unchanged
remainder, independently derived physical value bounds, wrong index
dimension, wrong MP precision, independent zero creation and clear.
No numerical kernels, generic global identifiers, workflow or
dependency changes. No local compilation or test execution. Other
lifecycle/sweeper controls, relations/refinement, generic
interoperability and native Interval patches remain open.

## 2026-12-24 — physical native relation predicates and uncertainty audit

Reconcile fix ba24003 after 1c54968: Python wildcard imports shadowed
builtins.range and builtins.abs. Explicit builtins calls repair the
coefficient test and exercise the real Python abs protocol. All five
functional workflows passed on ba24003.

Expose same, refines and inconsistent for physical scalar/vector
Raw MP and Bounds DP/MP; add same to the existing Raw DP registrations.
Reuse the native predicates. Audit found that normalized inconsistency
used the magnitude of the difference of average values rather than
a certified separation of the full constant coefficient enclosures.
For validated models compare outward Bounds of both constant
coefficients including their uniform errors at the normalized origin.
This is a sufficient certificate of incompatibility, not a complete
decision procedure. Keep the existing approximate-model path. Tests
cover all six normalized validated variants and four physical Python
representations, including touching enclosures, disjoint enclosures,
remainder contributions, both operand orders and componentwise vector
relations. No new numerical kernel, dependency or workflow changes.

Do not expose refinement on new representations yet. Its existing
coefficientwise algorithm inflates each coefficient by a uniform
function remainder; this does not in general certify coefficient
intersection. Counterexample for audit: s^3-s with zero remainder
versus the zero polynomial with remainder 1/2 on [-1,1]. They share
the exact function s^3-s, but individual coefficients differ by 1.
The existing algorithm may reject a nonempty common set. Repair and
qualify the native contract separately before expanding Python
registration. This increment leaves existing refinement and the
conservative refines algorithm unchanged. No local build or test run.

## 2026-12-24 — certified common-function refinement with a uniform remainder

At entry ebea488 passed Ubuntu, macOS, Coverage and Sanitizers;
Windows remained in progress. Replace the coefficientwise intersection
of Taylor models, which incorrectly treated a uniform function error
as independent coefficient errors. Explicitly document the outer
enclosure contract: every common function is represented by the
result, but a single model need not be a subset of both inputs.
A certified incompatibility can throw; absence of a throw is not
a proof of consistency.

Reuse the native origin inconsistency predicate, exact representation
test, certified refines fast paths and native range/arithmetic.
For constant models intersect their full scalar enclosures. Otherwise
select the input with the smaller uniform error, retain its coefficient
uncertainty, remove the remainder temporarily, enclose the difference
between the other model and this polynomial, and intersect that
residual enclosure with the original remainder interval. Add the
resulting interval through native numeric arithmetic, preserving
precision and rounding error. If the intersection does not narrow the
remainder return the original base. The procedure is conservative and
not a complete intersection solver; it does not promise optimality
or symmetry of the returned representation. Explicit dimension and
precision checks prevent incompatible model intersection.

Retain the two legacy numerical scenarios (including the rounded
coefficients) but replace their exact coefficientwise representation
oracles with enclosure of pointwise overlaps at five sample points.
Add the s^3-s versus zero +/-1/2 counterexample in all six validated
normalized variants, both operand orders, native precision, a narrowed residual for parallel
nonconstant bands, exact constant intersection and certified disjointness. No workflow,
dependency or global identifier changes. The implementation and tests
are not locally built or run at publication. Qualify before enabling
the additional Python refinement overloads; downstream users of the
old stronger subset claim need review before propagation.

## 2026-12-24 — physical scalar and vector simplification lifecycle in Python

At entry a789979 passed Ubuntu, macOS, Coverage and Sanitizers;
Windows remained in progress. Do not extend refinement registration
yet. Continue the independent lifecycle increment without waiting for
intermediate CI. Share a single simplification/lifecycle binding
helper across the legacy Raw DP and shared Raw MP / Bounds DP / Bounds
MP scalar and vector classes. Bind native simplify() and explicit
clobber() on all four representations. Consolidate legacy clobber and
DP properties registration, removing the duplicate legacy vector
clobber overload. Document clobber as destructive to the enclosure,
not as validated simplification.

For DP expose properties(), set_properties() and one-off
simplify(properties) for both scalar and vector patches, using the
already registered upstream SweeperDP. The explicit simplify policy
does not replace stored properties; set_properties changes subsequent
arithmetic. MP properties remain unbound pending Algebra's native
MP sweeper registration, while simplify() uses the already stored
native policy. No new numerical algorithms, precision conversions,
gitlink or workflow changes.

A common regression covers all four physical representations on the
exact non-unit domain [2,6], checking scalar/vector containment of
an independently computed quadratic at five samples, domain and
native precision, default simplification, explicit DP one-off
versus persistent degree policies (including subsequent arithmetic
on vector components), remainder transfer, explicit clobber and
copy isolation. New tests are not locally built or run at publication.
Further lifecycle and constructors, generic function interoperability,
refinement registration after native qualification, downstream audit
and Interval patch qualification remain open.

## 2026-12-24 — common-function refinement on physical Python patches

Reconcile fix 789b52a after 28f6781: all Debug Python jobs had failed
at vector_type(vector), with std::bad_alloc reported on macOS. The
legacy Raw DP vector binding lacked its explicit native copy
constructor; add it before the sequence overloads, without changing
the lifecycle regression. At entry macOS, Windows, Sanitizers and
Coverage passed on 789b52a; Ubuntu remained in progress.

Now that native refinement (a789979) is qualified on all five
functional workflows, expose its scalar and vector overloads for
Raw MP and Bounds DP/MP. Consolidate the legacy Raw DP overloads
into the same binding helper. Check exact physical domain, native
precision (including MP bit count), and vector result dimension
before native dispatch, even for empty vectors. Document that the
result encloses every common function but need not be a subset of
both inputs; incompatibility must be certified to raise an exception.
No change to the native algorithm or approximation policies.

Common Python tests exercise all four registered physical scalar
and vector representations on [2,6]: the cubic cancellation
counterexample, both operand orders, exact narrowing of parallel
bands, uncertain constant data, disjointness and incompatible
domain, result dimension or MP precision. Verify output concrete
types, native precision, physical domain and input remainder
preservation. No dependency pins, workflows or generic global
identifiers changed. No local build or test execution. Downstream
refinement usage audit remains a gate before propagation; native
Interval registration and MP sweeper bindings remain open.

## 2026-12-24 — physical zero, normalized-model and replicated constructors

At entry ea46252 passed macOS, Ubuntu and Sanitizers, with Windows
and Coverage still running. Continue the independent constructor
increment. Share the scalar and vector constructor bindings between
legacy Raw DP and Raw MP / Bounds DP / Bounds MP. Native scalar
construction from an existing normalized model checks the exact
physical domain dimension before copying the model, with no change
to its coefficients, error or properties. Precision-only scalar
and zero-vector construction uses the native trivial sweeper. Both
DP coefficient representations also accept the existing SweeperDP
for these constructors. Preserve legacy positional signatures and
add explicit keyword names.

Expose the existing repeated-component vector constructor, including
the result dimension and source component. Empty zero vectors retain
their domain and native precision. No new numerical kernel, mixed
precision conversion, workflow or dependency change. The common
Python regression checks all four physical representations on an
anisotropic two-dimensional exact domain, including native normalized
coordinates, independent copies, nonzero remainder, invalid dimension,
empty and zero vector construction, repeated components and DP policy
preservation through subsequent arithmetic. No local build or test run.
Named factory parity, generic function interoperability, Interval
registration, MP sweeper bindings and downstream audit remain open.

## 2026-12-24 — physical named factory policy parity

Reconcile fix 18b22ac after 6790f2e: MSVC C4459 rejected the local
result_size parameter shadowing Ariadne::result_size under /WX.
Rename it output_count, preserving the public Python keyword.
At entry Ubuntu, macOS, Sanitizers and Coverage passed on 18b22ac;
Windows remained in progress. Continue the independent factory increment.

Use shared scalar and vector named-factory registration for Raw DP/MP
and Bounds DP/MP. Register zero, unit_ball, coordinate and constant
for scalar patches, and identity and constant for vector patches.
Precision-only calls use a native trivial sweeper, and both DP
representations additionally accept an explicit SweeperDP. The same
registration code resolves either control to native properties; no
numerical implementation is duplicated. Preserve positional calls and
legacy Raw DP generic ValidatedNumber constant overloads. Check the
coordinate dimension for both controls and expose explicit keyword
names. No MP sweeper binding is attempted before upstream Algebra.

The common Python regression covers all four physical representations
on an anisotropic exact domain, scalar/vector factories, uncertain
constant values, type/domain/precision, unit-ball remainder, invalid
coordinate index and subsequent arithmetic under trivial versus graded
policies. No new generic global identifiers, gitlink or workflow changes.
Local build, tests and formatting verification not performed. The
new increment awaits CI. Generic function interoperability, Interval
patch qualification, upstream MP sweeper support and downstream
refinement audit remain open.

## 2026-12-24 — physical single-valued function snapshots and effective composition

All five functional workflows passed on 59e0b02. Extend generic
interoperability for the four registered ordinary representations
through a shared native function() snapshot binding, consolidating
Raw DP. The native implementation owns a copy of the physical patch.
The generic interface exposes dimensions rather than the original
exact box; calls must respect the original physical domain. Do not
register multivalued Interval patches through this helper.

Add shared effective scalar/vector outer composition overloads for
all four representations. Check the outer argument dimension against
the inner result dimension and delegate to the native validated
function composition using the inner model. Preserve existing legacy
validated-outer overloads; do not broaden them yet. Audit identified
that generic validated type erasure can hide restricted physical
domains, whereas concrete patch composition checks containment.
Generic validated-outer composition and reconstruction from generic
functions need a separate domain-contract audit before expansion.

The regression checks owning scalar/vector snapshots at native
precision, independence after source mutation, out-of-domain rejection
for matching-precision numerical evaluation, effective scalar/vector
composition, concrete result types and dimension errors. MP uses an
exact 2^-80 perturbation at 128 bits to detect unintended DP rounding,
not only a precision descriptor check. No new numerical kernel, global
identifier, dependency or workflow changes. No local build/test/format
execution. Interval and upstream MP sweeper qualification, downstream
refinement audit and broader generic interoperability remain open.

## 2026-12-24 — individually observable physical Interval qualification

All five functional workflows passed on 2677d8d (single-valued
function snapshots and effective outer composition). Resume the
physical UpperInterval instantiation diagnostics before enabling
the concrete classes in Python or the default library.

The earlier optional aggregate diagnostic step deliberately returned
success regardless of individual build/run outcomes. Its logs and
annotations were not retrievable through the available GitHub
connector; successful workflow status therefore did not establish
Interval support. On explicitly marked [patch-probes] pushes, split
the four Interval precision/shape combinations into separately
named build and execution steps. Each run is conditional on its own
successful build. Each build is independent of other probe failures
and requires the existing Debug test/binding build to have succeeded.
The steps run only on the existing Ubuntu x86 GCC Debug job, after
ordinary tests, and are skipped on ordinary pushes and pull requests.
The approximate diagnostic remains exploratory and non-failing.

A failed Interval build or execution now marks the opt-in diagnostic
job failed, intentionally, so that individual step conclusions are
available through the Jobs API. Distinguish such a diagnostic
failure from failures in the ordinary test/build steps. No default
build targets, C++ numerical code, tests, dependency pins, or Python
registrations change. No new generic C++ identifiers. This commit
requests the one-shot diagnostics; no outcome is asserted before
the actual individual step conclusions become observable. Retain
the existing probe scenarios (construction, native and Bounds
evaluation, checked derivatives, dimension and domain rejection).
No local C++ build or test run. The new workflow is not yet qualified.

## 2026-12-24 — executable physical refinement and snapshot tutorials

Reconciled the interrupted publication of 27f989f, then the
diagnostic fix bb2f83b. The original Ubuntu job 159467432923 passed
the ordinary build and C++/Python tests but all four Interval probe
builds failed, with their runtime steps skipped. The supplied MP
vector log showed polynomial.tpl.hpp preceding polynomial.hpp and
selection of the single-valued FunctionModelMixin rather than the
existing native multifunction specialization. The fix adds the
declaration header and taylor_multifunction.hpp without changing
the probe scenarios or numeric implementation.

On bb2f83b all five functional workflows passed: Ubuntu 51595587862,
Coverage 51595587858, Sanitizers 51595587788, macOS 51595587837,
Windows 51595587782. In the targeted GCC x86 Debug job 159471362317,
all eight dedicated Interval build/run steps succeeded: DP/MP,
scalar/vector. This qualifies the existing concrete construction,
native and Bounds evaluation, checked derivatives, dimension and
domain rejection scenarios on that configuration, not complete
physical API parity or Python registration. Approximate aggregate
diagnostics remain non-failing and are not independently qualified.

The tutorial increment was prepared before the fix; all three
affected paths are unchanged by bb2f83b. Rebuild the tree on this
verified HEAD, retaining the probe correction. Do not request
repeated optional probes on the tutorial push.

Extend installed C++ and Python tutorials in parallel with a common
physical example for Raw DP/MP and Bounds DP/MP. On [2,6], two affine
bands in normalized coordinate s=(x-4)/2 have uniform radius one
and a centre displacement of 3/2. The exact pointwise intersection
at x=5 is [1,3/2]; demonstrate native scalar and vector refinement
using independent exact endpoints, explicitly documenting the general
outer-enclosure contract. Demonstrate owning generic snapshots of the
scalar and vector patch, and show that explicit clobber removes the
original remainder without changing the snapshots. Document that
clobber is not enclosure-preserving simplification and the generic
interface does not expose the original physical box.

Use the same native trivial sweeper and exact DP domain for both
precisions and coefficient representations. Do not introduce an
Interval-to-single-valued conversion; leave Interval tutorials for
an increment following concrete API and Python registration. Existing tutorial scenarios are preserved.
The installed Release tutorial workflows execute these examples;
local C++ compilation and native Python execution are not performed.
No numeric kernel, dependency, workflow or global attribute changes.
Downstream refinement audit remains incomplete; the preliminary
cross-repository code search was not an exhaustive call-site audit.

## 2026-12-24 — initial native physical Interval Python patch registration

All five functional workflows passed on 2eec404 (installed refinement
and snapshot tutorials). The previous opt-in probe campaign on bb2f83b
qualified construction, checked native/Bounds evaluation and checked
derivatives for scalar/vector Interval DP/MP on GCC 13 x86 Debug.
Promote that concrete subset to the Python module in a separate
translation unit, with the same polynomial and multifunction header
order used by the successful probes. Register the actual
ScaledFunctionPatch and VectorScaledFunctionPatch specializations
and do not add single-valued bases, conversions or function().

Reuse the shared physical constructor and named-factory registration
for both precisions. The existing Algebra pin does not register
Vector<UpperInterval>, and Geometry does not register the native MP
upper box. Expose vector numerical results as Python lists of native
UpperInterval values, identically in DP and MP, rather than losing the
interval type by converting to Bounds. Explicit evaluate_native takes
a sequence of native intervals, constructs the native C++ argument
vector and delegates to checked evaluate. The ordinary call and
evaluate take the existing registered Bounds vector. Both entry paths
reject incompatible element precision before dispatch. The shared
vector named-factory helper skips the unsupported Interval-vector
constant signature for now; scalar constants and vector replication
retain native Interval coefficients. No numerical implementation is
duplicated and no new container type is registered in Function.

Expose domain, dimensions, precision, scalar normalized model snapshot,
degree and uniform error, vector component extraction, checked gradient
and Jacobian. The regression checks concrete native result types,
both evaluation paths, invalid dimensions/domains, non-singleton
input/constant, uniform remainder, independent copies, derivatives
and an MP 2^-80 perturbation below DP resolution. No conversion to
single-valued functions. Remaining arithmetic, calculus, bounding,
structural and relation API parity, native container bindings upstream,
multifunction interfaces/tutorials and downstream audit are open.
No local compilation, native Python execution or check-format.
No gitlink or workflow changes.

## 2026-12-24 — physical Interval arithmetic, coefficients and lifecycle

At entry cd292fe passed Ubuntu 51603178711, macOS 51603178712,
Coverage 51603178713 and Sanitizers 51603178641; Windows 51603178786
was in progress. Continue independently of the intermediate CI.

Extract the existing ordinary Raw MP / Bounds DP / Bounds MP
physical scalar and vector basic arithmetic bindings into common
helpers parameterized by the patch's native NumericType. Reuse these
for Interval DP/MP, along with shared vector component extraction and
replacement, scalar coefficient lifecycle and scalar/vector
simplification lifecycle. The legacy Raw DP arithmetic registration
and the ordinary abs/pow and elementary dispatcher remain unchanged.
No numerical kernel, dependency or workflow changes. No conversion
of Interval coefficients or results to Bounds, except explicit
cast_singleton in the Python test oracle. Preserve the existing
temporary sequence boundary for Interval vector results.

The new regression covers native scalar and vector basic arithmetic,
both scalar operand orders, division by a constant and a nonconstant
model, uncertain coefficients, normalized coefficient access, wrong
index dimension and precision, checked vector component replacement,
copy isolation, clear, create_zero, simplify and destructive clobber.
Treat distinct interval selections in vector subtraction independently,
rather than imposing a shared coefficient selection. The reference
for the nondyadic reciprocal is native outward Bounds arithmetic.
No local compilation, Python execution or format check. This
increment does not yet expose all Interval elementary operations,
calculus, range strategies, relations/refinement or generic
multifunction interfaces. Native Interval containers and MP sweepers
remain upstream tasks.

## 2026-12-24 — physical Interval elementary operations and certified bounding

The initial physical Interval registration cd292fe passed all five
functional workflows. At entry ad99752 passed Ubuntu, macOS, Coverage
and Sanitizers, with Windows still running. Continue the independent
binding increment without waiting for intermediate CI.

Move the ordinary elementary dispatcher registrations (including
Python abs and signed power operators) into one shared helper and
instantiate it for native Interval DP/MP. Reuse the native scalar
algebra; no degree is imposed and approximate() remains explicit.
Move the three physical range overloads into a shared helper with a
result-container adapter. Raw MP and Bounds DP/MP keep their previous
native box return types. Interval scalar ranges retain UpperInterval;
Interval vector ranges expose a list of native UpperInterval
components, consistent with the temporary evaluation boundary and
without registering duplicate Algebra or Geometry types. Native,
Bernstein and Combined dispatch and physical subbox checks remain
in the existing C++ implementation. Legacy Raw DP registration is
unchanged.

The common DP/MP regression exercises elementary, order and signed
power operations on physical models with nonzero uniform error,
including branch-crossing inputs, and checks native interval result
types, endpoint precision and independent numeric Bounds references.
Bounding checks full domain and exact subbox, all three methods,
subdivision, scalar/vector enclosures, exact narrowing for a simple
quadratic and invalid requests. No numeric kernels, gitlinks,
workflows or generic global identifiers changed. No local build,
native Python execution or format check. Structural/calculus parity,
relations, native containers, MP sweeper bindings and generic
multifunction interfaces remain open.

## 2026-12-24 — physical Interval structure and integral/differential calculus

At entry f93b3ad passed Ubuntu 51606811843, macOS 51606811853,
Coverage 51606811798 and Sanitizers 51606811807; Windows 51606811885
was running. Continue the independent increment. Extract physical
partition, restriction, embedding, partial evaluation, antiderivative,
polynomial/checked derivative and gradient/Jacobian, join and combine
registrations into common helpers. Reuse them for Interval DP/MP and
the existing Raw MP / Bounds DP/MP bridge; the partition helper also
retains the legacy Raw DP dispatch. The scalar/vector partial and
anchored integral operations use native NumericType and explicitly
reject incompatible precision. Derivative point evaluation deliberately
returns the existing native validated Bounds derivative enclosure;
this is the mathematical derivative contract, not a conversion of
the represented multifunction to single-valued.

The additional Python regression exercises both Interval precisions
on an anisotropic exact domain, scalar/vector split and restriction,
non-singleton partial evaluation, integrals with midpoint and
non-midpoint anchors, embedding, all join/combine operand shapes,
polynomial and checked derivatives, gradients/Jacobians, uncertainty
rejection and incompatible indices/domains/precision. No numerical
kernel, generic global identifier, dependency or workflow changes.
No local compilation, native Python execution or format check.
Concrete checked composition and relation/refinement semantics for
multifunctions remain to be audited separately; native containers,
MP sweeper bindings, generic multifunction interfaces, tutorials
and downstream audit remain open.

## 2026-12-24 — checked concrete physical Interval composition

At entry 4ed626a passed macOS, Windows, Sanitizers and Coverage;
Ubuntu remained in progress. Share checked concrete composition
registration across the ordinary Raw MP / Bounds DP/MP bridge and
Interval DP/MP. Both scalar and vector outer patches require
matching argument/result dimensions and native precision before
dispatch to the existing checked C++ composition. Native codomain
containment uses the existing outward exact DP box conversion, since
physical domains are DP; coefficients, errors and evaluations remain
at native precision. No unchecked or generic single-valued
composition is introduced for Interval.

Add regression coverage of affine uncertain outer coefficients and
nonzero inner and outer uniform remainders, scalar/vector results,
five physical samples, native result type and MP endpoint precision,
source preservation and incompatible domains, dimensions and
precision. This checks enclosure, not tightness or correlations.
No local compilation, native Python execution or format check.
No numerical kernel, workflow or dependency changes. Relation
semantics, generic multifunction interfaces and upstream containers
and sweepers remain open.

## 2026-12-24 — physical Interval common-selection relations

Structural/calculus commit 4ed626a passed all five functional
workflows. At entry 8a149ca passed Ubuntu 51611525543, macOS
51611525521, Coverage 51611525484 and Sanitizers 51611525455;
Windows 51611525596 was still running. Continue the independent
relation increment without waiting for intermediate CI.

Audit the native relation contract before registering Interval.
same compares the representation, not extensional equality. The
native refines sufficient certificate bounds the difference from
the second polynomial (with its uniform error removed); bounding
all coefficient choices is conservative but safe for inclusion.
It is not a complete inclusion decision. The native inconsistency
test certifies separation of the full origin enclosures, so it
excludes a common total selection; it does not imply disjoint
images at every physical point. The residual refinement algorithm
encloses all common total selections, not necessarily a subset of
both inputs; incompatibility at a single point can throw. It is
not an operation representing arbitrary pointwise intersections
with empty fibres. The existing constant intersection and residual
proof apply to native Interval coefficients without treating the
uniform error as independent coefficient uncertainty.

Share the predicate bindings across Raw MP, Bounds DP/MP and
Interval DP/MP, validating precision and vector result dimensions
and checking domain containment for refines even on empty vectors.
Use the existing checked refinement binding for the Interval
scalar/vector classes, with the explicit common-selection contract
in its docstring. Legacy Raw DP predicate registration and
native numerical algorithms remain unchanged. Add regression
coverage for uncertain coefficients inside a wider uniform band,
representation equality, sufficient inclusion, exact constant
intersection, componentwise vector results, touching/separated
enclosures, the s^3-s counterexample and the crucial distinction
between absence of a common total selection and image disjointness
at every point (s and 1 touch at x=6, but differ at x=4).
Check compatibility and endpoint precision. No local build,
native Python execution or formatting check. No dependency or
workflow changes. Pointwise intersection with empty fibres,
native containers, MP sweeper bindings, generic multifunction
interfaces, tutorials and downstream audit remain open.

## 2026-12-24 — owning compact multifunction snapshots and checked legacy wrappers

At entry 17cf12a passed Ubuntu 51613487416, macOS 51613487571,
Coverage 51613487500 and Sanitizers 51613487481; Windows 51613487463
was in progress. Audit the existing native MultifunctionInterface,
compact image wrappers and Geometry boundary before extending
generic interoperability. The existing scalar/vector Interval mixins
evaluate generic Number arguments at the original model precision.
However, Geometry SetTraits fixes the generic compact bounding_box()
to FloatDPUpperInterval / FloatDPUpperBox. This is an explicit
outward DP enclosure boundary, not a native MP numerical result.
CompactSetWrapper retains the native underlying set for inside()
and separated() predicates. Do not silently substitute the DP
bounding box for native Interval evaluation.

Expose overloaded make_interval_taylor_compact_multifunction
for concrete scalar and vector physical Interval patches, reusing
the existing owning MultifunctionWrapper and Interval Taylor
wrapper. No single-valued conversion or numerical kernel.
The legacy wrappers' typed Bounds-input call previously directly
unscaled the point without validating the physical domain. Delegate
both to existing checked physical evaluate, preserving the vector
Box result type. Generic calls already follow the checked path via
the native mixins. The new C++ regression covers both precisions:
uncertain native image, snapshot isolation after source mutation,
invalid domain and dimension for typed wrappers and erased handles,
and native compact-set separation at a gap of 2^-80 in MP even
when the generic outward DP bounding box touches the separator.
The test requires that native predicates retain the precision;
the new code is not yet locally built or run.

Geometry does not register these generic CompactSet handles in
Python at the current pin. Defer generic Python multifunction
registration rather than introduce a second incompatible set
binding or quietly return a DP box. Precision-preserving generic
bounding access requires a separate upstream interface decision.
Keep the existing concrete native Python evaluation unchanged.
No gitlink or workflow changes. Native Interval containers,
MP sweepers, generic domain metadata, pointwise intersections
with empty fibres, tutorials and downstream audit remain open.

## 2026-12-24 — executable concrete physical Interval tutorials

At entry 526f6e7 passed macOS 51615441355; Ubuntu 51615441452,
Windows 51615441277, Coverage 51615441557 and Sanitizers 51615441309
were still running. Continue the independent tutorial increment
without assuming generic multifunction snapshots are qualified yet.

Extend the installed C++ and Python function tutorials in parallel
for physical Interval DP and MP, using exact DP domain [2,6] and
native trivial sweeper policies. Demonstrate the two distinct
uncertainty sources x+[2,3]+[-1/8,1/8], native Interval and Bounds
arguments, scalar and vector images at x=5, destructive clobber
preserving coefficient uncertainty and copy isolation. Check exact
dyadic endpoints independently, even in Release builds. Demonstrate
Combined bounding on the full domain and exact subbox for a
quadratic with uniform remainder, exact constant common-selection
refinement for scalar and vector patches, and incompatibility of
total selections despite contact at the right endpoint. Python
keeps UpperInterval elements in the existing temporary list
boundary; cast_singleton is explicit solely for endpoint inspection.
No single-valued conversion or generic DP bounding-box substitution.

The examples use the already qualified concrete API; the new
generic compact snapshot API is deliberately not required. No
numerical kernel, binding, dependency or workflow changes.
Local native build/test and formatting not performed. Installed
tutorial CI is required to qualify the new examples. Remaining
upstream container and sweeper bindings, generic domain and
precision contract, Python compact sets, downstream audit and
F2/ACT gates remain open.

## 2026-12-24 — certified physical Interval approximation dispatch

Reconcile the current main tip 0884218 after the installed Interval
tutorial d819445 and its const-component-access fix. All five functional
workflows passed on the fixed tutorial tip and on compact snapshot
commit 526f6e7.

Register the existing certified physical approximation dispatcher for
the two concrete Interval Taylor patch specializations, after their
Python classes are registered. Use the same native physical overloads
and operator-name resolution as Raw and Bounds: 15 unary, two binary
and two integer-graded operators, with explicit Taylor or Chebyshev
method, degree and certificate depth. No conversion to a single-valued
function, new approximation kernel or change to ordinary operations.
Use the polynomial and multifunction headers required for the native
Interval patch instantiations.

Reuse the shared Python dispatcher regression with native Interval
constants on the physical domain, including signed powers, roots,
boundary and invalid-domain cases. Check endpoint precision in the
shared MP regression. Add a physical Interval regression with
independent coefficient uncertainty and nonzero uniform error, native
and Bounds input evaluation, source preservation, and rejection of
incompatible physical domains and MP precision. No dependency or
workflow changes. Local build, native tests and format check not
executed; functional qualification requires CI. Remaining generic
domain/bounding access, upstream native containers and MP sweepers,
downstream audit and F2/ACT gates remain open.

## 2026-12-24 — physical vector scaling by a scalar patch

At entry c2edbcc passed macOS 51620767922; Ubuntu 51620767988,
Coverage 51620767889, Sanitizers 51620767920 and Windows 51620767855
were in progress. Continue independently of the intermediate CI.

Extend the shared physical vector arithmetic binding used by Raw MP,
Bounds DP/MP and Interval DP/MP with multiplication in both operand
orders and division of a vector by a scalar patch. Delegate directly
to the existing native vector operations, including restriction to
the intersection of overlapping physical domains. Reject incompatible
argument dimensions and native precision before dispatch. The legacy
Raw DP vector arithmetic registration is unchanged. No new numerical
algorithm, global operator identifier, single-valued conversion,
dependency or workflow change.

The common regression covers all five bridge specializations, a
nonconstant scalar factor with uniform remainder, additional native
Interval coefficient uncertainty, both multiplication orders and
division, independent outward Bounds references at three physical
points, MP endpoint precision, overlapping domains, incompatible
dimensions/precision and preservation of both inputs. Local native
build, Python execution and format check not performed. Qualification
requires CI. Native containers, MP sweepers, generic domain and
bounding interfaces, downstream audit and F2/ACT remain open.

## 2026-12-24 — physical Interval norm and outward DP codomain

The certified physical approximation commit c2edbcc passed all five
functional workflows. At entry 7344d1f passed Ubuntu 51622306077,
macOS 51622306093, Coverage 51622306101 and Sanitizers 51622306118;
Windows 51622306047 was in progress. Continue independently.

Share the existing physical norm and codomain registrations across
Raw MP, Bounds DP/MP and Interval DP/MP. The native norm sums the
magnitudes of coefficients and the uniform remainder, taking a
maximum across vector components. It is not the exact function
supremum. The existing codomain implementation converts the native
range outward to the exact DP interval/box convention; expose that
boundary explicitly and keep range() and norm() native in MP.
No new kernel or single-valued conversion. Raw DP legacy unchanged.

The Interval regression checks scalar/vector coordinate norms,
asymmetric uncertain coefficients, independent uniform error,
vector and empty-output results, source preservation and the
explicit outward DP codomain on an MP dyadic constant 1+2^-80.
Native range and norm must retain the MP perturbation.
No local build, native Python execution or format check.
No new global identifiers outside the existing binding detail
namespace, no dependency or workflow changes. Native vector
constant and linear image bindings, upstream containers and MP
sweepers, generic contracts, downstream audit and F2/ACT remain open.

### 2026-12-24 — fix exact Python codomain test fixtures

The maintainer supplied the macOS Python failure on 7b4c59b:
43/44 tests passed; the new regression failed while constructing
the expected BoxDomainType from dictionaries with Python float
endpoints, before comparing the uncertain model's codomain.
Use explicit exact() endpoints, as in the existing fractional
physical box tests. Apply the same correction to the subsequent
MP outward-DP fixture, preserving the independent exact expected
endpoints and every norm/range/codomain assertion. No kernel or
binding changes. The scaling commit 7344d1f is qualified 5/5;
7b4c59b passed Coverage and Sanitizers, macOS failed, Ubuntu and
Windows were pending at inspection. Fix qualification pending;
local native test execution not performed.

## 2026-12-24 — native physical Interval vector constant factories

The scaling commit 7344d1f is qualified 5/5. The norm/codomain
fixture fix b4fd20e passed all five functional workflows (macOS
51626239070, Sanitizers 51626239166, Ubuntu 51626239199, Coverage
51626239289, Windows 51626239661).

Extend the shared physical named vector factory for Interval DP/MP.
Adapt a Python sequence to Vector<NumericType> at the existing
temporary container boundary; check every native value's precision
against the chosen properties before constructing the vector.
Delegate to the same native Patch::constant factory used by the
ordinary registered vector types. Support precision-only construction
and existing explicit DP sweepers, including empty vectors with
the specified domain and precision. No conversion to Bounds,
duplicate numerical algorithm, or new upstream container binding.

The regression covers uncertain asymmetric constants, zero, a native
MP sub-DP dyadic perturbation, exact coefficient/range/evaluation
enclosures, zero uniform remainder, source-list isolation, empty
results, DP sweeper policy retention and incompatible MP precision.
The ordinary vector factory path is unchanged. No gitlink or workflow
changes. Local native build, Python execution and format check not
performed; qualification requires CI. Linear images, upstream native
containers and MP sweepers, generic contracts, downstream audit and
F2/ACT remain open.

## 2026-12-24 — physical Interval linear images

Vector constant factory commit 391776f passed all five functional
workflows: Ubuntu 51631330957, Sanitizers 51631331018, macOS
51631330974, Coverage 51631331002, Windows 51631330993.

Share the physical linear-image registration across Raw MP,
Bounds DP/MP and Interval DP/MP. The ordinary overload keeps
its registered native Matrix type. For Interval, adapt a nested
sequence of native intervals to Matrix<NumericType>, checking
rectangular shape against the patch result dimension and all
entry precisions before constructing the native matrix. Both paths
delegate to the same existing matrix-patch product. A zero-row
sequence denotes a zero-dimensional output; rows of length zero
are valid for a zero-dimensional input vector. No conversion to
Bounds or separate numerical algorithm, upstream type registration,
gitlink or workflow change. Legacy Raw DP unchanged.

The new Interval regression exercises a rectangular uncertain
matrix, uncertain model coefficients and a uniform remainder,
independent outward numeric references at three physical points,
zero rows and columns, invalid shape and precision, source
preservation, and an exact MP matrix entry 1+2^-80. Local native
build, Python execution and format check not performed. Qualification
requires CI. Generic contracts, native containers and MP sweepers
upstream, downstream audit and F2/ACT remain open.

## 2026-12-24 — ordinary normalized scalar operation parity

At entry 06dffde passed macOS 51635519265; Ubuntu 51635519275,
Sanitizers 51635519191, Windows 51635519217 and Coverage 51635519216
were in progress. The previous vector constant factory 391776f
is qualified 5/5. Continue independently of the intermediate CI.

The physical binding audit identified a distinct normalized API gap:
the five newer normalized bindings expose explicit certified
approximation, but ordinary arithmetic only registers negation,
addition, subtraction and multiplication between models.
Generalize the existing shared scalar arithmetic and ordinary
elementary registration helpers to work on normalized models as
well as physical patches. Register unary plus, model division,
mixed native scalar arithmetic in both orders, and the fifteen
ordinary unary operations, two lattice operations and signed
integer power. Leave the legacy Raw DP binding unchanged.
Explicit Taylor/Chebyshev approximation remains a separate opt-in
API (including root); no algorithm or default changes.

The new regression checks five native normalized specializations,
native scalar operations, independent numeric references for
uncertain inputs and uniform remainder, signed powers, native
result types and MP endpoint precision. No single-valued conversion,
new numerical implementation, upstream binding or workflow change.
Local native build/test and format check not performed. The wider
audit of normalized coefficient/lifecycle access, native Interval
containers, MP sweepers, generic contracts and downstream use remains
open. F2 and ACT open, F3 suspended.

## 2026-12-24 — native normalized coefficient access and zero lifecycle

Physical linear-image commit 06dffde passed all five functional
workflows. At entry cbd30a9 passed macOS 51636383421, Ubuntu
51636383433, Coverage 51636383517 and Sanitizers 51636383417;
Windows 51636383454 was in progress. Continue independently.

Extract the existing checked physical coefficient registration
into a shared native scalar coefficient helper. Use it for the
five newer normalized bindings (Raw MP, Bounds DP/MP and
Interval DP/MP). Reads return detached native coefficient values,
including absent terms without insertion. Explicit writes check
index dimension and precision and preserve the uniform remainder.
Use the existing normalized create_zero and clear implementations
directly; the physical wrappers continue to delegate to them.
Legacy normalized Raw DP registration remains unchanged.

The shared regression covers native coefficient types, uncertain
coefficients, index and precision checks, source and detached-copy
isolation, unchanged remainder, exact dyadic evaluation enclosure,
zero lifecycle and retention of explicit DP graded sweeper policies.
No numerical kernel, new global operator, dependency or workflow
change. Local native build, test and format check not performed.
Remaining normalized inspection, simplification and relation API,
native containers and MP sweepers, generic contracts, downstream
audit and F2/ACT remain open. F3 suspended.

## 2026-12-24 — normalized inspection and simplification lifecycle

The ordinary normalized scalar operation commit cbd30a9 is qualified
5/5. At entry a61ebeb passed macOS 51637744548, Ubuntu 51637744672,
Coverage 51637744508 and Sanitizers 51637744662; Windows 51637744608
was still in progress. Continue independently of the intermediate CI.

Reuse the physical simplification lifecycle helper for the five
newer normalized model registrations. Expose native simplify, sweep
and explicit destructive clobber, with reference-internal return
policy for in-place operations. Preserve the existing DP sweeper
access and explicit one-off sweep; use the shared properties aliases.
MP supports stored-policy sweeping and simplification; explicit MP
sweeper registration remains an Algebra prerequisite. Add native
norm and radius inspection and detached term indices. Document that
radius excludes the constant coefficient including its uncertainty,
and is not in general a radius of the full set-valued image. Do not
expose average/value for uncertain coefficients through an implicit
singleton conversion. Raw DP legacy normalized registration unchanged.

Regression covers the five native representations, asymmetric
coefficient uncertainty, independent uniform remainder, native norm
and radius, detached indices, enclosure preservation, stored and
one-off DP sweeper semantics and explicit removal of the remainder.
No numerical kernel, dependency or workflow changes. No local
native compilation, test execution or formatting. Qualification
requires CI. Normalized relation and remaining structural API,
upstream containers and MP sweepers, generic contracts, downstream
audit and F2/ACT remain open. F3 suspended.

### 2026-12-24 — fix normalized term-index regression

On 75c7581 the maintainer's macOS run passed 48/49 Python tests.
The new inspection regression failed at the membership assertion
on the returned MultiIndex objects, after the norm, radius and
term-count assertions had passed. At the pinned Algebra revision
9ba635a, MultiIndex exposes length, indexed get/set and degree,
but no Python __eq__ binding. Python list membership therefore
does not establish equality of independently copied index values.
Compare the native index type, dimension and sorted exponent
values directly, including multiplicity. Mutate a returned
index and clear the returned list, checking a fresh snapshot after
each operation to verify isolation from the stored polynomial.
No change to the keys implementation, numerical kernels, bindings,
dependencies or workflows. The original numerical assertions
and remaining lifecycle tests are unchanged.
Coverage and Sanitizers passed on 75c7581; macOS and Ubuntu failed
and Windows was pending at inspection. Fix qualification pending;
local native execution not performed.

## 2026-12-24 — native normalized common-selection relations

The inspection fix b950dee passed macOS 51639866921, Ubuntu
51639866796, Coverage 51639866887 and Sanitizers 51639866731;
Windows 51639866944 was pending at entry. Continue independently.

Register same, refines, inconsistent and refinement for all six
validated normalized Taylor representations, including legacy Raw DP
which lacked these normalized overloads. Check argument dimensions
and precision before invoking the native predicates and refinement;
same returns false for incompatible characteristics. Delegate to
the existing normalized C++ relation implementation, not a new
numerical kernel or the physical patch wrapper. Retain the sufficient
certificate and common-total-selection semantics: refinement is an
outer enclosure of common functions, not necessarily a subset of both
inputs and not pointwise intersection supporting empty fibres.

Regression exercises all six specializations: representation equality,
certified inclusion by uniform remainders, constant intersections,
touching/disjoint images, pointwise incompatibility despite overlap
elsewhere, cubic with uniform band, input preservation and dimension/
precision rejection. Native result types and MP endpoint precision are
checked. No upstream identifiers, dependency or workflow changes.
Local native build/test and formatting not executed. Qualification
requires CI. F2 and ACT open; F3 suspended.

## 2026-12-24 — normalized error embedding and variable abstraction

At entry 2d5948e passed macOS 51643065211, Ubuntu 51643065239,
Sanitizers 51643065257 and Coverage 51643065222; Windows
51643065223 was in progress. Continue independently.

The normalized structural API audit found two existing native
operations not yet exposed in Python: embed_error and
discard_variables. Register both in the shared normalized calculus
binding for all six validated representations. Error embedding
appends a normalized variable with coefficient equal to the uniform
error and clears that error. Variable abstraction delegates to the
native magnitude bound for terms containing any removed coordinate;
the resulting model is an enclosure, not an exact projection in
general. Validate ordered, unique and in-range indices before
dispatch. No new numerical kernel or global operator identifier.

The regression covers all six specializations, exact error embedding
and discarding the appended variable, preservation of coefficient
uncertainty for Interval, removal of one or all original coordinates,
zero-dimensional evaluation, no-op abstraction, invalid indices,
native precision and source preservation. No dependency or workflow
changes. Local native build/test and formatting not executed;
qualification requires CI. Remaining generic interfaces, native
containers and MP sweepers, downstream audit and F2/ACT remain open.
F3 suspended.

## 2026-12-24 — certified normalized subbox bounding

Structural commit 5e9ec41 is qualified 5/5: Sanitizers 51645551777,
Ubuntu 51645551758, Coverage 51645551702, macOS 51645551774 and
Windows 51645551767. The normalized bounding audit found that the
five newer normalized bindings expose full-domain range but omit
the existing certified subbox overload.

Register subbox range for Raw MP, Bounds DP/MP and Interval DP/MP
with native exact endpoint pairs, plus the registered exact DP box
for DP. Extract the existing restriction endpoint adapter and reuse
it for both operations; preserve its endpoint-precision checks.
Delegate directly to the existing native Native/Bernstein/Combined
range implementation. The legacy Raw DP box overload remains
unchanged; its endpoint-pair range convenience remains a parity
item. No DP conversion of MP endpoints or new numerical kernel.

Regression checks all five newer models, full, proper, singleton
and zero-dimensional subboxes, nonzero uniform error, exact DP box
and endpoint-pair parity, invalid dimensions/domain and mixed
endpoint precision, native MP points separated by 2^-80, and source
preservation. No dependency or workflow changes. Local build,
native execution and formatting not performed. Qualification pending.
F2 and ACT open; F3 suspended. Generic contracts, remaining legacy
parity, native containers and MP sweepers upstream and downstream
audit remain open.

## 2026-12-24 — uniform normalized subbox API including legacy Raw DP

At entry 9da2e13 passed Sanitizers 51649273350 and failed macOS
51649273432 at Run Debug Python tests; Ubuntu 51649273390, Coverage
51649273500 and Windows 51649273325 were in progress. Job metadata
is accessible but job logs and check annotations are rejected by
the connector. The actual failing assertion is not yet established.

Close the independent Raw DP endpoint-pair range parity item.
Move the shared endpoint adapter and subbox range registration
into the existing binding detail header and reuse them for all
six normalized representations. Register the typed endpoint-pair
overload before the DP box overload in range and restriction:
the pinned Geometry registration also permits implicit list-to-box
conversion via a constructor casting each item to an interval.
This is a concrete overload ambiguity risk, not a confirmed
diagnosis of the macOS failure. Keep the existing DP box and
implicit list-of-intervals/dictionaries route and the native
endpoint precision checks. No change to numerical kernels.

Extend the existing subbox regression to Raw DP, explicit and
implicit DP box inputs and restriction/range agreement. Preserve
all previous expected numerical endpoints, invalid inputs and
MP fine-point tests. No dependency or workflow changes. No local
build, Python execution or formatting. Qualification pending;
prioritize the exact Python traceback when available. Generic
contracts, upstream native containers and MP sweepers, downstream
audit and F2/ACT remain open. F3 suspended.

## 2026-12-24 — optional exact bounded domain of compact multifunctions

At entry e30ce56 had all five functional workflows in progress:
Ubuntu 51650534597, Windows 51650534615, Sanitizers 51650534662,
macOS 51650534716 and Coverage 51650534666. The preceding Python
subbox failure remains undiagnosed; no change to its expectations.
Continue on this independent C++ generic interface contract.

The owning Interval multifunction snapshot currently preserves the
physical domain internally and rejects calls outside it, but the
generic handle cannot expose that domain. Add optional bounded_domain
metadata to MultifunctionInterface and Multifunction, using the
signature's existing exact DP BoundedDomainType. Default absence
means unavailable, not an entire-space or zero-dimensional domain.
The wrapper forwards explicit interface metadata or the exact
optional accessor of an already erased callable; it does not infer a
domain from argument count or attempt arbitrary domain conversions.
The scalar and vector Interval mixins supply their actual physical
domain through the existing native accessors. No conversion of MP
model coefficients or images, no change to existing calls or image
bounding, no new mandatory requirement on other implementations.
FunctionSet metadata, the single-valued generic domain contract and
native precision bounding of erased images remain separate work.

Extend existing C++ tests of DP/MP owning snapshots, subsequent
source mutation, an additional wrapper layer, and the curried
multiflow reach map. Test an otherwise callable FunctionSet wrapped
as a multifunction with unavailable metadata; evaluation is
unchanged. No dependency or workflow changes, no new global
operator identifiers. Local build, tests and formatting not executed;
CI qualification pending. F2 and ACT open, F3 suspended.

### 2026-12-24 — repair subbox test contract and explicit re-erasure construction

On adc10d8, Sanitizers 51651816357 failed during Build, Coverage
51651816291 failed in the combined build/test step, and macOS
51651816394 and Ubuntu 51651816332 failed during Debug build and
Release installed Python tutorial; Windows 51651816304 was pending.
Job metadata is visible but exact diagnostics remain inaccessible.

Source inspection identifies two independently demonstrable defects.
BoundingDetail::check rejects nonzero depth for Native, while the
subbox regression unconditionally iterated depths 0 and 1 for every
method. Exercise only depth zero for Native and explicitly assert
ValueError on depth one; preserve all expected numerical enclosures
and both depths for Bernstein and Combined.

The new re-erasure test attempted to construct the derived compact
Function from an object of its Multifunction base type via an
inherited constructor. A standalone C++20 compiler reproduction
confirms inherited constructors do not support this construction.
Instantiate the existing MultifunctionWrapper explicitly and pass
its shared pointer to the existing handle constructor, exercising
the intended additional layer without adding API or removing tests.

Also restrict endpoint-pair overload selection to explicit Python
lists/tuples of pairs, following the existing normalized composition
caster pattern. This avoids probing registered Box objects or lists
of interval dictionaries as arbitrary STL sequences, a plausible
cause of installed tutorial failure, not a confirmed log diagnosis.
Both range and restriction use the same typed boundary; the existing
DP box overload and implicit conversion remain available. No numerical
kernel, dependency or workflow changes. Full local build/test and
format check not performed. Fix qualification pending; no downstream
propagation.

## 2026-12-24 — bounded-domain metadata for generic single-valued functions

At entry fix 376abba passed Coverage 51652941149, macOS 51652941101,
Ubuntu 51652941108 and Sanitizers 51652941099; Windows 51652941091
was in progress. This restores the previously failing Debug Python,
installed tutorial and native build paths on the observed platforms.
Continue independently of the remaining Windows run.

Expose optional exact bounded-domain metadata on the common
FunctionInterface<Void, SIG> and generic Function handle, using
the same signature traits and absence semantics as Multifunction.
Keep domain() as the existing ambient argument space, not a
certificate of the validity domain. FunctionPatchInterface
forwards its existing exact domain without a numerical conversion
or requiring changes to other implementations. Do not infer metadata
for arbitrary formula/composite functions. The new method is not a
new enforcement mechanism for generic evaluation. Python generic
function bindings expose the optional metadata as the existing
domain type or None.

Add native coverage of a generic Taylor factory identity, extracted
component, weaker paradigm view and formula without explicit metadata.
Extend the existing four-representation Raw/Bounds physical generic
interop regression to check snapshot domains, vector components,
weaker paradigm conversion and source mutation, retaining the native
MP evaluation checks. No change to Interval-to-single-valued
conversion policy, numerical kernels, dependencies or workflows.
No local native build, test execution or formatting. Qualification
pending. FunctionSet metadata, erased-image native bounding,
composition metadata propagation, upstream containers and MP
sweepers, downstream audit and F2/ACT remain open. F3 suspended.

## 2026-12-24 — exact bounded-domain metadata for function sets

At entry 630339a had all five functional workflows in progress:
Sanitizers 51656389972, Windows 51656389986, Coverage 51656389916,
macOS 51656389918 and Ubuntu 51656389997. The earlier fix 376abba
was 4/5 successful with Windows pending. Continue independently.

Extend optional exact bounded-domain metadata to FunctionSetInterface,
FunctionSet and its owning wrapper. Extract the existing forwarding
policy into one internal helper shared by FunctionSetWrapper and
MultifunctionWrapper. Concrete scalar and vector Interval Taylor
function sets report the actual DP physical domain of their owned
models; other implementations remain unannotated by default.
Forward explicit metadata through nested handles, including conversion
from a FunctionSet handle to a compact multifunction. No inference
from dimensions, no change to evaluation, no numeric precision loss.
The curried trajectory set retains absent metadata for now: advertising
a time domain requires certification that its fixed initial-state
enclosure satisfies the spatial domain. No new implicit conversion
to a single-valued function.

Extend the existing native regression with scalar and vector DP/MP
function-set snapshots, exact domain retention after source mutation,
invalid-call rejection, native sub-DP separation and nested generic
handles. Replace the former metadata-absence fixture (now explicitly
annotated) with a genuinely unannotated callable, preserving the
negative assertion and checking both wrapper types. No changes to
dependencies, workflows or numerical kernels. Local build, tests
and format check not performed; qualification pending. Curried time
metadata, native bounding of erased images, upstream containers and
MP sweepers, downstream audit and F2/ACT remain open. F3 suspended.

### 2026-12-24 — fix FunctionSet overrides and Python paradigm conversions

The maintainer supplied Clang 16 diagnostics from 4d6d52e:
-Werror,-Winconsistent-missing-override in both scalar and vector
Interval Taylor FunctionSet implementations, instantiated for DP
and MP. The newly added _bounded_domain override made the existing
unmarked _call and _write overrides inconsistent. Mark all four
declarations override, preserving their signatures and bodies.
This accounts for all eight diagnostics in the supplied log.
Do not change warning policies, tests, or numerical semantics
to address this compilation failure.

Combine with the already identified Python registration omission:
export_functions registers implicit Effective-to-Approximate and
Validated-to-Approximate conversions but export_function does
not install those destination constructors. Register both using
the existing stronger-to-weaker C++ constructor. Keep the original
domain assertion and extend coverage to vector views, component
access and absent metadata across both weaker paradigms. Whether
this resolves the earlier Python failure remains to be verified
against execution; no Python traceback was available.

At inspection 4d6d52e failed Clang builds and GCC Debug Python
tests; Windows was pending. The older Windows Debug C++ failure
on 376abba remains undiagnosed. No changes to dependencies,
workflows, numerical kernels or warning flags. No local full
build, native tests or format check; qualification pending.

## 2026-12-24 — exact domain metadata for curried trajectory sets

The fix f39caef is fully qualified: Ubuntu 51660290739, macOS
51660290657, Coverage 51660290642, Sanitizers 51660290651 and
Windows 51660290734 all succeeded. The earlier subbox and generic
domain increments are now qualified cumulatively on this tip.

Complete the remaining independent Function domain contract before
changing upstream dependencies. A multiflow exposes the projection
of its exact DP physical box onto the initial-state coordinates.
The curried trajectory set exposes its exact time interval only
when the entire fixed initial-state enclosure is certified inside
that spatial box, using the same native Bounds conversion and
containment predicate as checked physical evaluation. Otherwise
return absent metadata, preserving existing construction and
checked-call behavior. This is a domain certificate, not a proof
of a differential inclusion or an integration certificate.

Regression covers DP and MP, a non-unit state/time box, boundary
initial states, interval-valued contained and crossing states,
outside-state and outside-time rejection, generic multiflow and
FunctionSet handles, and agreement with the uncurried reach map.
No new numerical kernel, dependency or workflow change. No local
build, native tests or formatting; qualification pending.

Native bounding of erased compact images remains open: the public
bounding_box contract is owned by Geometry and currently returns
DP outward. Avoid adding a Function-local parallel set interface
or a cast-based recovery API. Extend the Geometry contract upstream
before propagating it into Function; the existing native separation
predicates and image representations remain unchanged. Other upstream
prerequisites, composition metadata audit, downstream audit and
F2/ACT remain open. F3 suspended.

### 2026-12-24 — fix the FunctionSetFunction domain and owning handle contract

The maintainer supplied the macOS Clang diagnostic on ac7dd77:
the new multiflow _bounded_domain() cannot override a base virtual.
The nested FunctionSetFunction::Interface is distinct from
MultifunctionInterface and FunctionSetInterface. It had not received
the optional exact domain contract. Add the missing virtual and
public forwarding accessor using DomainTraits<ARG>::BoundedDomainType,
with absent metadata as the default. Do not remove override or
weaken the curried-domain regression.

Inspection also found that the existing FunctionSetFunction had no
owning constructor for its Handle and its call/curry accessed the
protected Handle::_ptr directly. Supply an explicit shared ownership
constructor, inherited publicly by the compact Function specialization,
and use the public const reference() accessor, as other erased
handles do. The pinned Utility Handle supports construction from
shared_ptr<const Interface> and const reference access without clone.
Add the virtual interface destructor for polymorphic ownership.
This retains the intended test through a real generic multiflow
handle, not just the concrete implementation. No numerical changes,
dependency changes, warning-policy changes or removed tests.
Local full compilation and regression not executed; CI qualification
pending. The prior f39caef tip remains qualified 5/5.

### 2026-12-24 — disambiguate one-dimensional initial-state test fixtures

The maintainer supplied the native failure on f55875c in
curried_domain_metadata immediately after check 7.2: the multiflow
domain projection passed, but the first DP curried trajectory
construction rejected the initial-state dimension. The Ubuntu
workflow 51664600458 failed in both Clang 16 Debug jobs; all six
other Ubuntu jobs passed. macOS 51664600507 and Coverage 51664600460
passed, Sanitizers 51664600476 failed, Windows 51664600479 pending
at inspection.

The new regression uses singleton integer brace construction of
Vector<ValidatedNumber>. The pinned Algebra Vector exposes multiple
initializer-list overloads and a variadic size constructor. Avoid
this overload-dependent fixture by explicitly constructing each
one-dimensional state with size 1 and a ValidatedNumber value.
Add explicit size assertions immediately before the curried calls.
Preserve all original boundary, outside, crossing and contained
state values, time-domain assertions and exception expectations.
Apply the same unambiguous construction to the older compact
snapshot sample and outside-domain fixture, ensuring the latter
tests spatial rejection rather than a dimension mismatch.
The precise original overload selection is not established by the
provided log alone. No change to production code, dimension checks,
domain semantics, dependencies, or workflows. Local native
execution not performed; CI qualification pending.

## 2026-12-24 — preserve explicit domain metadata in ordinary function wrappers

At entry 4df5721 passed Ubuntu 51665424774, macOS 51665424713,
Sanitizers 51665424585 and Coverage 51665424654; Windows
51665424746 was in progress. The previous Clang Debug and sanitizer
regressions are resolved on the observed workflows.

The generic-domain audit found that ordinary FunctionWrapper still
inherits the default absent-domain implementation, even when the
wrapped callable explicitly provides optional exact domain metadata.
Forward the exact optional accessor, or an explicitly qualified
public interface implementation when available. Do not infer a
domain from the ambient domain() method, and avoid recursive virtual
dispatch in the second path. The native patch and set-valued
interfaces and evaluation semantics are unchanged. Add regression
of an additional ordinary wrapping layer over a validated scalar
patch handle, its weaker paradigm view, and an unannotated formula.
Check domain retention, absence of invented metadata and evaluation.

Composition audit: the native DP vector-model dispatch in
_validated_compose is distinct from the generic composed-function
fallback (including MP models). Do not advertise the entire inner
domain in a generic composition without certifying the intermediate
image against the outer validity domain. That certification and any
precision-generic composition policy remain separate work.
No change to composition algorithms, numeric kernels, gitlinks or
workflows. Local native build/test and formatting not performed.
Qualification pending. Native erased-image bounds are a Geometry
contract; native containers and MP sweepers are Algebra prerequisites.
F2 and ACT open; F3 suspended. No downstream propagation.

## 2026-12-24 — native image containment certificates for generic composition

At entry 201663a passed macOS 51666886781, Sanitizers 51666886793,
Ubuntu 51666886783 and Coverage 51666886787; Windows 51666886843
was in progress. Continue independently of the remaining workflow.

Add a sufficient image containment predicate to the generic
single-valued Function interface, exposed in C++ and Python.
Default false denotes unavailable evidence, never certified
noncontainment. Implement it once in the precision-parametric
validated FunctionModelInterface using its native range() rather
than the DP codomain or erased DP range. Compare native outward
range endpoints to the exact target DP endpoints, rounding the
target inward when embedding it in MP. This remains sound at
MP precisions below 53 bits. Ordinary wrappers forward an explicit
certificate without changing evaluation or inventing evidence.

The generic ComposedFunction fallback now reports the inner
bounded domain only if both operand domains are available and
the inner image is certified within the outer domain. Do not
interpret absence of an outer bounded domain as global validity.
No change to the existing native eager DP vector-model composition
dispatch, numerical composition algorithm, or error semantics.
Compositions whose intermediate image cannot be certified retain
absent metadata. Further propagation of range certificates
through compositions is not implied by this increment.

Regression covers Raw and Bounds DP/MP, scalar and vector
certificates, incompatible dimensions, uniform error crossing a
boundary, MP sub-DP perturbations, inward target rounding at
32-bit MP, missing metadata, re-erasure, weaker paradigm views,
and the validated MP generic composition with native evaluation.
No dependencies or workflows changed. No local native build,
tests or format check; qualification pending. The Geometry
native erased-image bounding contract, Algebra native containers
and MP sweepers, and downstream audit remain open. F2 and ACT
open, F3 suspended. No downstream propagation.

## 2026-12-24 — nested composition certificates and guarded eager dispatch

At entry 7a66e40 is qualified 5/5: macOS 51668862426,
Ubuntu 51668862520, Coverage 51668862446, Sanitizers 51668862470,
Windows 51668862406. The previous wrapper commit 201663a also
passed all five workflows, including Windows 51666886843.

Propagate sufficient image containment evidence through the generic
ComposedFunction fallback: require a certified composite domain,
then delegate to the outer function's existing full-domain range
certificate. This is sound by inclusion, but conservative when the
intermediate image is much smaller than the outer validity domain.
No new bounding implementation or DP conversion of MP evidence.

Audit of _validated_compose identifies the eager DP vector-model
dispatch as a bypass of the newly introduced generic domain contract:
the generic-outer native compose overload evaluates the outer on
inner models and returns a model advertising the full inner domain.
For an explicitly bounded outer function, require the existing
inner image certificate before choosing that path; otherwise retain
the generic composed representation and its absent metadata.
Preserve the historical eager dispatch when the outer metadata
is unavailable, for compatibility with formula/model composition.
Absence is still not a certificate of global validity: this legacy
case and direct concrete/patch composition overloads remain audit
items, not claimed fixed by this increment. No evaluation algorithm,
precision policy or exception behavior of direct model overloads
changed.

Extend C++ and Python regression for two nested generic compositions,
positive and negative certificates, conservative target rejection,
and admissible/inadmissible eager DP dispatch. Raw and Bounds DP/MP
cases include uniform remainder crossing the outer boundary and
sub-DP perturbations. No dependency or workflow changes. No local
native compilation, test execution or formatting; qualification
pending. Geometry native erased-image bounds, Algebra native
containers and MP sweepers, residual composition audit and downstream
qualification remain open. F2 and ACT open, F3 suspended.

## 2026-12-24 — Native MP sweeper adoption for normalized Python models

Algebra now registers both native sweeper precisions, propagated through
Geometry. Remove the DP-only guard from the common normalized model
binding: explicit policy construction, coordinate/constant factories,
policy access and replacement, and one-off sweeping share the same
implementation for MP and DP. The existing legacy Raw DP binding is
unchanged. Extend the existing normalized sweeper regression to MP Raw,
Bounds and Interval, preserving the DP Bounds and Interval cases. Check
stored versus one-off policy semantics, certified point enclosures,
Taylor/Chebyshev dispatch, and retention of an MP128 threshold with a
sub-DP perturbation. No kernel, dependency or workflow changes.
Physical policy parity is a separate follow-up; build/CI pending.

## 2026-12-25 — Native MP policy parity for physical Python patches

Use the existing common scalar/vector constructors, named factories and
simplification lifecycle with both native policy precisions. Ordinary
Raw MP and Bounds bridges also accept explicit policies when constructed
from effective functions. The physical domain remains exact DP. The
shared lifecycle and normalized sweep/set_sweeper bindings reject a
policy of a different native precision before modifying a model; this
is necessary now that MP policies can carry distinct bit counts. Tests
extend the existing physical Raw/Bounds cases to MP, cover Interval
policy factories and one-off/persistent simplification, and check MP
precision rejection. No numerical kernel, dependency or workflow changes.
Local build not executed; CI qualification pending.

## 2026-12-25 — Native symbolic Taylor factory policy parity

The symbolic Taylor Python wrapper still selected explicit sweeper
factories and the properties accessor for DP only, with MP using a
precision-only trivial policy. Expose both forms for both precisions
through the existing native identity/constant factories. Preserve the
DP domain and symbolic generator-budget policy, with no mutable
properties setter added to the symbolic wrapper. The regression checks
identity/constant enclosures, retained properties of detached polynomial
and materialized copies, degree-limited subsequent arithmetic and a
native MP128 threshold that differs from its nearest DP value. Existing
correlated-remainder tests are unchanged. No numerical kernel, workflow
or dependency change. Local build not executed; CI qualification pending.

## 2026-12-25 — Finish native sweeper adoption at existing factory boundaries

The symbolic scalar join overloads are already implemented for either
Raw type in C++; register both operand orderings for MP as well as DP.
Extend the correlated-remainder regression to check output ordering and
cancellation of the original shared generator after mixed joins. The
ordinary erased patch factory has a DP-only convenience constructor,
although ScaledFunctionPatchFactory<ValidatedTaylorModelMP> is already
explicitly instantiated. Add the MP overload using that existing native
factory; the DP default and legacy type-erased range contract remain
unchanged. Test scalar, vector and constant construction and same-native-
precision evaluation, an MP-only dyadic input, and the degree-limiting
effect of the chosen policy. Do not equate this with a native-precision
replacement for the generic erased range interface. No new numerical
kernels, dependency or workflow changes. CI qualification pending.

## 2026-12-25 — F2 gate audit: native physical dispatch coverage

The full normalized approximation-dispatch regression already exercises
all 19 named operators (15 unary, two binary, two integer-parameter)
with both strategies and all six validated native variants. The Python
physical tests also exercise all six. The dedicated C++ physical
regression, however, instantiated only Raw and Bounds. Extend this
existing regression to Interval DP/MP, adapting only the numeric input
and the comparison of native enclosure results (not the model or the
algorithm). Preserve the previous unary/binary/graded checks and invalid
domain cases; verify native precision and exact physical domain for
all three result families. No new interface or production change.
The preceding factory/sweeper commit passed five functional workflows.
Symbolic remains at its old Function pin pending the formatted Function
gate. No local compilation or formatting performed; qualification pending.

## 2026-12-25 — Fix physical Interval regression translation unit

The macOS Debug log for 60b643e shows that the new Interval physical
instantiations select the ordinary single-valued function-model mixins.
The test translation unit omitted taylor_multifunction.hpp, which
provides the set-valued scalar/vector mixin and factory specializations.
Include that header before any instantiation and the polynomial template
implementation headers, matching the existing physical Interval probes
and Python binding translation units. Keep all six cases and their
assertions unchanged; do not convert the Interval model to a single-valued
model or modify generic mixins to accept it. No production change.
Local compilation not executed; CI qualification pending.

## 2026-12-25 — F2: common domain-contract regression across native backends

The physical Interval C++ dispatch regression and its include fix are
qualified at 0f1f605 (five functional workflows). The existing special
branch/domain tests concentrate on Raw coefficients; the shared dispatch
regressions already exercise the certified algorithms across all six
native validated variants. Add their missing common invalid-domain
checks in C++ and in the shared normalized/physical Python scenarios:
reciprocal, logarithm, square root, inverse circular functions, tangent,
negative powers and invalid integer roots. Check the valid negative
reciprocal branch, closed inverse-circular endpoints and absolute-value
cusp in the Python matrix. All earlier independent references and checks
remain. This is qualification of the existing F2 contract, not an API
extension or a new numerical algorithm. The legacy Raw DP normalized
Python test retains its dedicated domain checks. No workflow or dependency
change; local compilation and formatting not executed. After the gate,
reconcile the F2 evidence and request the maintainer's formatting checkpoint
before propagation to Symbolic. CI pending.

## 2026-12-25 — Shared Python binding declarations at the Symbolic boundary

The Symbolic Ubuntu binding build at 7c7d578 failed while parsing
function-utilities.hpp: ScaledFunctionPatch and VectorScaledFunctionPatch
were declared only in their concrete implementation header. The new
binding templates refer to these names before instantiation, even in a
consumer which never constructs those models. Move both existing forward
declarations to function/declarations.hpp, already included by the shared
binding header and the concrete patch header. Do not duplicate them or
add the heavy concrete Taylor implementation as a downstream prerequisite.
Parse the shared utilities before the concrete Taylor headers in the
ordinary Function binding translation unit to exercise this include
boundary within Function itself. No numerical changes, API changes or
weakening of the activation tests. The propagated Symbolic Sanitizers
workflow passed; the ordinary binding build still needs qualification.

## 2026-12-31 — Exact unit-endpoint Taylor section for Integration P8

The maintainer-local P8 attribution of Integration 0904823 with Function ec4495a on Apple M3 separates local forward restriction (10.06–12.77% of profiled step time) from the endpoint section (8.13–10.47%). These are absolute inclusive stage costs, not legacy/common differential overhead. Reconcile the earlier prepared endpoint candidate with the current Function coverage tip 21b9334. At x_k = +1 or -1, project each monomial to the remaining indices, negate odd powers for -1, merge collisions using existing certified addition and sweep using the existing policy. Attach the original outer remainder through the ordinary composition remainder operation. This is one template for validated native precisions and coefficient semantics, not an Integration-specific kernel or conversion. Non-singleton, interior, precision-mismatched or nonfinite inputs retain generic substitution. The changed arithmetic order can change rounding, sweeping and enclosure quality; no speedup or equal enclosure is asserted. Keep aggregate composition profiling consistent with the operations actually performed. Normalized DP and MP128 regressions cover Raw, Bounds and Interval, sign, axis, collisions, nonzero remainder, coefficient and argument uncertainty, zero arity and rounding. Add a representative DP/MP128 physical vector endpoint regression on a non-unit chart. Forward restriction is a separate remaining target. No default, basis, bounding, or approximation changes. Isolate qualification from concurrent Function main coverage work; do not propagate an unqualified dependency to Integration.
