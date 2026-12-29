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


## 2026-12-02 — Static remainder policies and reuse of the Taylor calculus

The user wants a configurable remainder independently of the
integrator and reconditioner, including no reconditioning, without
penalizing the conventional interval path. A prepared runtime
optional-state/snapshot design was not published. It would have
added storage, dispatch and possible snapshot checks to existing
vector patches.

Instead introduce ValidatedVectorTaylorFunction<F, RemainderPolicy>
in taylor_remainder_policy.hpp. The default IntervalRemainderPolicy
selects exactly ValidatedVectorMultivariateTaylorFunctionModel<F>.
Keep that historical alias itself unchanged: replacing it by a
dependent type selector could break template argument deduction
and PythonClassName/PythonTemplateName specializations. No changes
to its implementation, memory layout, ABI, factories or bindings.
SymbolicRemainderPolicy selects the correlated implementation of
the former prototype, now an implementation detail of the family.
An explicit runtime generator budget applies only to symbolic
objects. Select the policy at algorithm entry, not in every
scalar operation. The two specializations are different concrete
C++ types; they are not yet interchangeable through all legacy
function-model interfaces.

The symbolic implementation delegates polynomial construction,
evaluation, range, matrix multiplication, addition, physical
restriction, split and partial evaluation to the existing Taylor
function implementation. In particular remove the handwritten
matrix/polynomial multiplication loop in the prototype. Only the
remainder calculation and absorption of new scalar errors differ.
The common polynomial code is not duplicated. The policy factory
make_taylor_function_with_remainder accepts an existing patch;
the interval overload returns the same type, and the symbolic
overload transfers scalar errors. No implicit materialization or
conversion from a symbolic function is introduced. Use explicit
materialize() when a legacy interface requires a conventional
patch. The symbolic result is always reduced to its configured
budget after construction/operations. Independent sums use the
smaller operand budget. Budget zero is a compressed symbolic
calculation; it is not the legacy interval policy.

Reconditioning and the remainder policy are orthogonal: the
evolution layer may choose none, QR, or another certified
reconditioner separately. Its coordinate changes must propagate
the symbolic remainder using the appropriate certified linear
image and any additional nonlinear/error terms. No reconditioner
implementation or integration changes in this commit.

Compile-time type identity and size checks for the default and
explicit interval policies guard against extra storage and
dispatch. Existing interval headers and implementation are not
modified; neither are their tests or Python bindings. The migrated
DP/MP80 tests exercise the common matrix/call syntax, conversion,
addition, budget enforcement, restriction, split and partial
evaluation. Type identity provides a structural guarantee of no
additional runtime state or branches on the unchanged interval
path, not a measured wall-clock speed guarantee. A native C++
cross-build benchmark against the prior commit remains required
for empirical confirmation. At inspection cb26a18 passed all
completed functional checks (15); three Windows jobs were still
running. The new commit is not locally compiled or tested by
the assistant. Certified nonlinear composition using the common
existing polynomial composition remains the next task. Python
bindings and native comparative benchmarks follow it.


## 2026-12-02 — Certified symbolic composition

Commit fd73d01 passed all 18 functional CI checks (Linux, macOS,
Windows, sanitizers and coverage); Format alone failed, as expected
during this research phase.

Add compose(ordinary_outer, symbolic_inner) and
compose(symbolic_outer, symbolic_inner) to the symbolic policy.
The ordinary interval type and its composition are untouched.
Both overloads use the same implementation. The result keeps
the inner policy's generator budget: the outer flow contribution
is local, whereas the inner state carries the history.

Let the outer polynomial q use physical input x, with uniform
error J (or a correlated outer remainder), and let the inner
model represent p(s)+R. The pointwise identity is

    q(p+r) = q(p) + L*r
             + integral_0^1 (Dq(p+t*r)-L)*r dt.

Construct a coordinate hull H containing p(D) and p(D)+R from
the validated polynomial range and remainder bounding box.
Require H to lie inside the outer physical domain, using exact
dyadic endpoint comparisons. This is a sufficient domain
certificate; it can reject an otherwise valid composition
if the hull is too wide, or if p alone lies outside the domain
while p+R lies inside. Do not silently extrapolate.
Normalize H with the existing scaling. Singleton outer
coordinates use the existing normalization to zero, and the
domain certificate forces their remainder component to zero.

Extract L from degree-one normalized polynomial coefficients
divided by the exact physical domain radius, using validated
bounds. Choose a finite point (the lower endpoint of the
coefficient enclosure); use this identical L in the derivative
difference so coefficient rounding is covered. Columns with
identically zero remainder need not be propagated. For nonzero
R, reuse the existing validated polynomial gradient on normalized H
with the outer scalar errors cleared. Divide the gradient by
physical radii before subtracting L. Bound the mean value integral
by interval row products with the coordinate hull of R. No
derivative of an unknown uniform or symbolic error is assumed.

Reuse unchecked_compose(outer, inner_polynomial) only after
certifying the entire segment domain. For a conventional outer
patch this includes its scalar errors and any new arithmetic and
sweeping errors. For a symbolic outer patch, compose its
zero-error polynomial, and add its symbolic remainder once.
Then add the old R's linear image and the nonlinear increment
box. The result constructor absorbs new scalar errors exactly
once and enforces the inner budget. No intermediate boxing of the
propagated linear contribution. Zero R skips the derivative work.
The interval row product may lose correlation in the nonlinear
increment; tighter nonlinear estimates are not required here.

DP/MP80 tests exercise different physical domain scales, exact
correlated cancellation in an affine output, a quadratic output
with independent scalar error, endpoint and interior samples,
comparison with boxed composition, exact-once affine outer error,
symbolic outer error, zero inner error, domain rejection,
nonrepresentable physical linear coefficients and singleton
coordinates. These analytic cases are not a reachability
benchmark. New tests have not been compiled or run by the
assistant; CI is pending. No changes to the legacy interval
calculus, dependencies, reconditioners or integrators.


## 2026-12-02 — Native Python remainder policies

At inspection, 4a91633 passed 14 functional checks (including both
Coverage jobs, both sanitizers, macOS Debug/Release and Windows x86
Release); four platform jobs were still running. Format alone failed.
Add a separate binding translation unit to avoid increasing the size
of the already large function_submodule.cpp. Register
IntervalRemainderPolicy, SymbolicRemainderPolicy, and
ValidatedVectorTaylorFunctionSymbolicDP/MP. The selection function
make_taylor_function_with_remainder returns the existing interval
type or the native symbolic specialization. Bind construction,
identity/constant, evaluation, materialization, addition, both
matrix types, restriction, split, partial evaluation, composition
with either outer representation and budget reduction. Polynomial
and remainder access returns copies, preserving native invariants.

The legacy Python function calculus and Algebra's sweepers were
previously exported only for DP. To allow MP symbolic construction,
composition and materialization without lossy conversion, register
the existing MP vector Taylor patch with a minimal bridge API:
construct from an effective vector function or identity/constant
using explicit precision and a trivial sweeper, query/evaluate,
range, linear image, addition and composition. This is not a full
MP scalar Taylor calculus or configurable MP sweeper binding.
Do not duplicate Algebra-owned types or change upstream dependencies.
DP uses the existing sweeper bindings unchanged. Both symbolic
precisions share one binding template. No changes to the numerical
kernel, interval path, dependencies or reconditioning.

Python regressions exercise both policy selections, shared-error
cancellation, nonlinear composition, explicit boxing, mutation
isolation, restrictions, splitting, partial evaluation, addition
and budget changes. New tests are not yet executed by the assistant.
The next task is the native C++ benchmark and CI verification.


## 2026-12-02 — Fix registration namespace linkage

The Windows x86 linker rejected the Python extension at 06e6e46
with LNK2001/LNK1120: function_submodule.cpp declared
export_taylor_remainder_policies in the global namespace, whereas
taylor_remainder_submodule.cpp defined it in Ariadne. Place the
forward declaration in Ariadne and qualify the call explicitly.
The signature now matches the existing definition. No changes
to numerical code, tests, binding semantics or build flags.
CI after this correction remains to be verified.


## 2026-12-02 — Use the exported Python bounds endpoint API

The macOS Python regression at 11bf259 imports the extension
successfully and reaches the symbolic linear image check, but
FloatDPBounds has no lower_raw() method. Numeric exports lower()
and upper(), and the resulting one-sided bounds expose raw().
Replace all 13 affected endpoint assertions with lower().raw()
or upper().raw(), comparing against native point floats constructed
from exact dyadic constants at the tested precision. This also
avoids narrowing MP80 results to double via get_d(). The test
scenarios, reference values and comparison directions remain
unchanged. No modification to C++ or binding semantics. CI of
the correction is not yet verified.


## 2026-12-02 — Native composition benchmark and interval baseline

Commit ae9b7fa passed all 18 functional CI checks including
Python DP/MP, sanitizers and coverage. Format alone failed.
The symbolic composition and Python bindings are validated by
the current regression suite.

Add ss/bmk at 8dca1e7eb605a378852e574632c9e9b82641f582,
matching Geometry and Algebra. Reuse the native Benchmarking
registration and Logging object integration already verified
in Geometry. No changes to the functional dependency graph
or the interval Taylor implementation.

benchmark_taylor_remainder.cpp compares the original interval
type and symbolic budgets 0, 8, 32, 386, for DP and MP80.
The large budget allows up to six new explicit generators
per step plus the two initial axes; actual counts are reported.
There are two workloads: alternating stable noncommuting
affine maps, and the same linear maps with small quadratic
terms. Each starts from x/8, y/8 on [-1,1]^2 plus independent
radii 1/64 and adds a local error of 1/64 per coordinate per
composition. Use a degree-four GradedSweeper in every case.
Reset outside the timed region, compose 64 times per sample,
seven samples, normalize time per step. Report native ruled
timing tables and separate final remainder directional supports,
generator counts and enclosure widths at the domain centre.
The point widths include polynomial evaluation error, whereas
the directional support values describe only the stored
remainder. No whole-flow or reachability runtime claim.

For a reproducible cross-build interval baseline, compile this
identical benchmark with ARIADNE_BENCHMARK_INTERVAL_ONLY=ON
in a Release build. This excludes the new policy header and
all symbolic instantiations. To compare against pre-wrapper
Function (19e7291), use a separate checkout with the same
geometry gitlink (2fdf4c2), benchmarking gitlink and benchmark
source/CMake registration, same compiler/flags and machine.
Compare identical interval-only workloads between revisions.
The new default alias is statically identical to the legacy
type, but wall-clock regression must be measured, not inferred
from two executions of the same specialization in one binary.

No benchmark has yet been compiled or run by the assistant.
The next phase after actual measurements is Integration:
carry the symbolic remainder through Taylor flow-step
composition, without altering the default interval path.


## 2026-12-02 — Measured composition costs and legacy baseline

All 18 functional CI checks for 73ff2f8 passed, including
Windows, Linux, macOS, sanitizers and coverage; only Format
failed. User ran the native benchmark in the full and
interval-only builds, then ran an interval-only baseline
from 19e7291 with identical benchmark source and aligned
Geometry/Benchmarking gitlinks. In the baseline worktree
the restored gitlinks must also be staged (git restore
--staged --worktree); Build reads the index.

Mean microseconds per step (full build, seven samples):

| Precision | Map | Interval | Symbolic/0 | Symbolic/8 | Symbolic/32 | Symbolic/386 |
|---|---|---:|---:|---:|---:|---:|
| DP | affine | 22.472 | 42.108 | 38.914 | 43.285 | 63.526 |
| DP | quadratic | 37.225 | 53.219 | 56.002 | 64.939 | 123.112 |
| MP80 | affine | 26.902 | 50.957 | 66.361 | 108.693 | 213.081 |
| MP80 | quadratic | 198.298 | 225.483 | 242.938 | 306.131 | 708.339 |

Remainder support bounds and widths at the domain centre
coincide between DP and MP80 at displayed precision:

| Map | Policy | h(1,0) | h(0,1) | h(1,1) | h(1,-1) | Width x | Width y |
|---|---|---:|---:|---:|---:|---:|---:|
| affine | interval | .059210525 | .072368419 | .131578944 | .131578944 | .118421049 | .144736838 |
| affine | symbolic/0 | .059210525 | .072368419 | .131578944 | .131578944 | .118421049 | .144736838 |
| affine | symbolic/8 | .046878211 | .059377569 | .080193768 | .102349530 | .093756423 | .118755137 |
| affine | symbolic/32 | .042742605 | .056069084 | .057164068 | .094905438 | .085485209 | .112138167 |
| affine | symbolic/386 | .042699353 | .056034483 | .056921860 | .094827586 | .085398707 | .112068966 |
| quadratic | interval | .059445572 | .072644801 | .132090372 | .132090372 | .118891143 | .145289602 |
| quadratic | symbolic/0 | .059684359 | .072925598 | .132609957 | .132609957 | .119368719 | .145851195 |
| quadratic | symbolic/8 | .052126452 | .063691269 | .104035287 | .111885533 | .104252903 | .127382538 |
| quadratic | symbolic/32 | .043800976 | .056996104 | .062263438 | .096871327 | .087601953 | .113992208 |
| quadratic | symbolic/386 | .042885621 | .056260376 | .057167333 | .095220898 | .085771243 | .112520752 |

Actual generator counts for budget 386: affine DP/MP80
213/191; quadratic 377/377. Budget 32 reduces h(1,1)
by about 56.6% (affine) and 52.9% (quadratic) versus
interval. Full-build time ratios for budget 32 are
1.93, 1.74, 4.04 and 1.54 in table order. Budget 8
offers a cheaper option; budget 0 is not a replacement
for interval, and 386 is an experimental reference.

Interval-only cross-revision comparison, mean and MAD in
microseconds per step:

| Precision | Map | 19e7291 mean | MAD | 73ff2f8 mean | MAD | Change |
|---|---|---:|---:|---:|---:|---:|
| DP | affine | 22.469 | 1.822 | 22.063 | 0.209 | -1.81% |
| DP | quadratic | 53.209 | 2.847 | 53.093 | 3.053 | -0.22% |
| MP80 | affine | 33.213 | 0.532 | 32.655 | 1.559 | -1.68% |
| MP80 | quadratic | 212.720 | 3.512 | 208.212 | 3.717 | -2.12% |

All printed interval supports and widths match across
the three builds. No observed performance regression
on these four workloads; the small negative changes
are not evidence of a true acceleration. These are
user measurements, not assistant-run benchmarks.
One run per build with seven samples is not a statistical
equivalence test, nor a guarantee for every workload.
The much larger differences between the full and
interval-only builds of 73ff2f8 should not be attributed
to an algorithmic change (the interval type is identical).

Close Function's initial symbolic-calculus milestone.
Continue integration/evolution with interval default,
symbolic budgets 8 and 32 for initial comparison, and
386 for reference if useful; no universal budget chosen.
Keep remainder representation independent of the
reconditioner and integrator. Full reachability performance
and stiffness treatment remain to be tested.

## 2026-12-02 — Close Function milestone and remove experimental build flag

The temporary interval-only CMake option and all associated
preprocessor guards are removed at the user's request. The
standard benchmark always includes all 20 configurations.
The historical comparison remains reproducible using 73ff2f8
and the staged baseline procedure above; the option is no
longer supported on current main. No workload, measurement,
numerical implementation, dependency or test has changed.
The recorded measurements close this milestone; further Function
changes will be driven by integration/evolution requirements or
regressions rather than speculative optimization. CI for this
cleanup is pending; the prior benchmark commit passed all 18
functional checks. Format is left to the user.


## 2026-12-06 — Independent strategies, physical output and reconditioning

Experimental branch directional-slabs only. ROBE25 fixed-chart
continuation preserved mass to near machine precision but
increased physical widths; CVDP fixed-chart continuation
increased endpoint remainder by up to 2636 times. See
Integration's exponential series design journal. Neither
result justifies forcing a common coordinate chart on every
system.

Keep the following choices orthogonal: local integration
algorithm, optional geometric preconditioning (none, QR,
future methods), optional directional certification, and
remainder representation/transport (interval or symbolic).
Do not make any of them a prerequisite for the others.
Eventually generic preconditioning must replace the dedicated
PreconditionedGradedTaylorSeriesIntegrator, including its
use of the carried map; the existing specialized QR path is
a regression reference until numerical and hybrid semantics
have been preserved. Function must not depend on these solver
or coordinate selection strategies.

First add two mathematical primitives to the existing symbolic
wrapper, without changing ordinary interval arithmetic.

* expose_remainder(): return a conservative ordinary Taylor
  parameterisation on D x [-1,1]^m, with one new coordinate
  for each nonzero explicit generator and residual axis. Retain
  centre and original polynomial, and skip zero columns.
  New coordinates are scaled unit arguments, not componentwise
  resampled state variables. Clocks, fixed parameter maps and
  constraints must be embedded in the same domain by the
  caller. Valid for either UPPER or LOWER without subdivision.
  This is a value enclosure at a reconditioning boundary, NOT
  a differentiable time model of the unknown remainder.
* The common expose_remainder(function) operation exposes each
  nonzero remainder direction. An interval radius is a direction
  along one output axis. A shared generator can affect several
  outputs and still uses one parameter. The number of directions
  can exceed the output dimension. The bounded overload
  expose_remainder(function, max_new_parameters) retains any
  unexposed directions in the original remainder representation.
  It visits explicit columns in storage order and then coordinate
  radii in output order. This limit controls domain growth
  independently of the stored generator limit.
* discard_terms(function, terms): transfer selected normalized
  monomials to the remainder. Bound each monomial once for the
  full vector of coefficients. An affine remainder can keep the
  shared direction, and a uniform remainder bounds each output
  by a symmetric error. Keep the existing argument domain so
  the caller can update every associated map together.
* compose_linear_image(): compose in local output coordinates
  and transform to physical coordinates before generator
  reduction. Both the local and propagated remainder are
  included exactly once. Preserve all output correlations
  from the affine transformation subject to arithmetic
  rounding and the final budget. Neither a direction
  certificate nor QR is required. Existing compose overloads
  retain their previous path and budget.

Tests for DP/MP: shared generator, zero column, residual axis,
nonzero centre, unchanged domain with no new generator,
and independently certified local coordinate errors transformed
to a shared physical generator under a finite budget. No claim
that arbitrary nonlinear maps preserve all correlations.
These new primitives are standalone C++ APIs; Python,
polymorphic patch integration and Evolution are not modified.
No build/test run by the assistant. Validate before
propagating changes along every Function dependency path.

## 2026-12-06 — Argument embedding and output concatenation

Extend the symbolic function calculus with the ordinary function operations
embed and join. Embedding changes the argument domain by inserting unused
coordinates before and/or after the original domain; it preserves the
existing output remainder and its policy. Concatenation requires a shared
argument domain and precision. Preserve each operand's internal generator
columns in a block-diagonal generator matrix; coefficients of distinct
operands are independent, even when their columns are identical. Copy
centres and independent residual axes directly. Ordinary Taylor scalar
errors enter as independent contributions exactly once. Use the smaller
budget for two symbolic operands; an ordinary operand does not change
the symbolic budget. Scalar ordinary operands are also supported in C++.

Export these operations and the existing expose_remainder and
compose_linear_image in Python for DP and MP vector functions, with scalar
ordinary overloads in DP (the existing scalar binding precision).
Validate extension, concatenation, exact and uncertain ordinary outputs,
and preservation of within-operand versus independence of between-operand
errors. No changes to ordinary Taylor arithmetic, defaults, or dependencies.

### Common parameter-domain transformations, 2026-12-09

Function 2c2b7ef (affine composition evidence) passed all six workflows.
The next prerequisite for Integration's reconditioning policy is a
reusable TaylorParameterChange: a source domain, sorted discarded axes,
retained axes in original order and a common appended unit suffix. The
caller specifies protected axes and chooses all numerical decisions.
Project a reduced domain with the same change; this is an over-enclosure,
not a feasibility certificate. Scalar and vector reparameterize reuse
TaylorModel's certified discard_variables and structural embed. Optional
per-output axis assignments transfer the complete scalar error to an
independent new coordinate, without another sweep. Duplicate assignments
within a vector are rejected; callers must allocate disjoint indices
across independent maps. The symbolic overload extracts removed monomials
jointly across outputs and retains their shared directions with the old
remainder. It optionally exposes directions on a reserved prefix of the
common suffix using the existing parameterize_remainder kernel; pad
unused axes and reduce the generator budget only at the end. No heuristic,
trajectory state, integrator dependency or Evolution constraint semantics
are introduced. DP/MP regression checks nonunit retained domains, reduced
domain projection, protected axes, independent error exposure, correlated
symbolic cancellation, invalid assignments and input immutability.
CI pending. Integration owns the future choice of discarded coordinates,
reserved axes and when to recondition; Evolution applies that same plan
to the complete enclosure. No dependency changes.


## 2026-12-11 — Native interval composition budgets for Integration I4b(2)

The controller must support both carried remainder representations. Extract
the existing scalar Horner trial and common budget validation from the
symbolic wrapper without changing its numerical algorithm. Provide native
interval overloads for budgeted ordinary and affine composition. On the
complete certified segment p+[-r,r], transport the inherited error box by
a validated mean-value derivative bound on the exact outer polynomial.
The shared Horner trials see only p; the outer uniform radius and inherited
radius are charged once at assembly. The affine overload maps inherited
and fresh boxes separately and charges physical reconstruction arithmetic
only to the fresh certificate. It does not create symbolic objects or
extra chart axes. The ordinary uncontrolled Taylor operations and their
ABI are unchanged. Existing correlated clock/parameter uncertainty can be
part of the interval inner map; separately supplied fresh conditioning
errors are not yet exposed by these overloads. DP and MP regressions
exercise retries, prediction, inherited error larger than the Horner
allowance, independent output affine evidence and domain rejection.
Integration wiring follows after CI; no coverage campaign or format.

### 2026-12-11 — I4b(2) affine reconstruction after certified Horner trials

71dc3c5 fails the native interval physical total error assertion in DP
and MP. The carried threshold is restored structurally after each accepted
Horner trial; subsequent affine polynomial arithmetic can sweep out the
recovered quadratic term (1/64 below the carried 1/32 threshold) and
charge it again as fresh physical error. Use the existing degree-only
trial sweeper during physical reconstruction for both interval and
symbolic budgeted composition, retaining the hard degree cap. Restore
the original carried properties structurally after reconstruction.
Continue charging all actual arithmetic error, with no change to the
transported or fresh scalar bounds. Retain the original regression and
add exact reconstruction and symbolic parity checks for the same DP/MP
scenario, including physical enclosure and restored interval threshold.
No dependency update, apply-format or coverage campaign. Functional CI
must qualify this correction before Integration wiring.


### 2026-12-29 — Reusable evidence for ordinary symbolic composition

Expose an owning capture/replay capability for the ordinary composition of
an outer vector Taylor patch with a symbolic inner function. Capture during
the required ordinary composition, before scalar-error absorption or generator
reduction, and keep the certified composed polynomial with its original
scalar errors. Both point polynomials, exact physical charts, outer scalar
errors and policies remain fixed. Because the symbolic inner polynomial has
zero scalar radii, its ordinary substitution is independent of the changing
affine remainder; retaining the full certified substitution is sufficient,
without recording a redundant scalar-radius tape for this special case.
Replay accepts only replacement affine remainders and uses the same symbolic
composition kernel for domain checks, derivative enclosure on the new
segment, correlated linear transport, nonlinear residual, scalar-error
absorption and final reduction. No derivative evidence is reused across
changed segments. No second Horner substitution, new transport algorithm or
Integration-specific API. Replay rejects incompatible dimensions/precision
and uncertified containment. The ordinary captured result and certificate
are returned together. DP53/MP128 regressions compare fresh composition,
correlated cancellation, analytic nonlinear enclosures, zero and nonzero
replacement radii, ownership, domain and precision rejection, and diagnostic
counts of two initial scalar compositions versus zero during replay.
Scope is ordinary unbudgeted, unmapped composition with conventional outer
patch; budgeted/affine and separate fresh-input paths are not activated.
No local compilation or timings, no dependency/workflow modifications.
Qualification pending. Temporary measurement diagnostics remain until
campaign end. This is a general Function capability, independent of Integration.


### 2026-12-29 — Reusable budgeted symbolic composition evidence

Extend the existing owning symbolic composition evidence to capture the
accepted polynomial and its local trial report during ordinary budgeted,
conditioned and affine physical composition. The fixed local point
polynomials and outer scalar errors make the accepted Horner trials
independent of carried and separately supplied fresh affine errors.
Replay retains the historical accepted local budget evidence (explicitly
marked reused, not counted as new trials), rechecks the full physical
segment and uses the existing transport and physical completion kernel.
The output map is separately validated through the shared ordinary map
validation and its arithmetic, fresh-error mapping and generator reduction
are recomputed. The new physical totals are not inferred from old totals.
No separate Horner, transport, or affine reconstruction implementation.
Tests in DP53 and MP128 exercise a genuine local threshold retry,
changed inherited/fresh errors, ordinary/conditioned/affine paths,
analytic enclosures, original and new physical certificates, absence of
scalar composition during replay and domain/dimension rejection. The
captured local budget is fixed; a new budget selection requires a new
certificate or a separately qualified acceptance rule. No dependency or
workflow changes, local build or benchmark. Entry prior CI 17/18 green,
Windows ARM Debug pending. Qualification of this increment pending.
Temporary measurement diagnostics remain until campaign end.


### 2026-12-29 — Reusable budgeted interval composition evidence

Introduce owning interval evidence for the existing budgeted native vector
Taylor composition, with a fixed accepted local polynomial and trial report.
The ordinary and replay paths share the interval segment certification,
derivative transport, independent radius assembly and affine reconstruction.
Capture occurs during the required composition, before inherited-error
assembly. Replay changes only the independent inherited radii and reuses
the accepted local substitution, while recomputing the complete physical
segment and transport. Affine replay repeats map validation, fresh physical
error calculation and reconstruction, not the local Horner trials. The
output-map validator is shared between symbolic and interval policies.
No symbolic materialization, extra parameters or alternate Horner algorithm.
The local budget is fixed, historical trials marked reused. DP53/MP128 tests
exercise actual threshold retry, zero and larger radii, affine and ordinary
parity, analytic enclosures and invalid chart/dimension/precision. No local
build or benchmark, workflow or dependency modifications. Entry parent CI
15/18 green, three pending. Qualification of this increment pending; final
production contract and G4d handoff remain open.


### 2026-12-29 — Guarded reuse against the actual candidate and local allocation

Add a shared exact fixed-operand identity guard and local-budget acceptance
check for interval and symbolic budgeted evidence. Check exact DP charts,
native precision, expansion identity and immutable sweeper handles;
outer scalar errors and symbolic generator policy must agree. Independent
inner radii or affine remainders may change only through the existing
recertifying replay. Equivalent but independently constructed sweepers
may conservatively miss reuse. The actual accepted final local trial
radius must satisfy each newly allocated native target; a looser target
need not repeat the trials, while an insufficient certificate returns no
result. Do not equate historical targets or suggestions with acceptance.
Guarded affine overloads take the actual candidate, output map and current
local allocation, rejecting a mismatch before transport; the caller owns
fallback and fresh physical acceptance. No duplicate transport or trial
kernel. DP53/MP128 tests exercise actual retry, changed radius and relaxed
allocation, rejection of a real insufficient accepted trial, changed
polynomial, outer radius, chart, policy, size and precision; verify clean
report rejection. No downstream activation or dependency/workflow changes,
local compilation or benchmarks. Parent CI qualified 18/18; new qualification
pending. G4d final handoff not yet declared.


### 2026-12-29 — G4d qualification across changed output maps

Extend the existing native DP53/MP128 budgeted evidence regressions to
replay the same owning certificate after rejection, changing the output
matrix, offset and physical output dimension. Compare fresh ordinary
composition and physical evidence row by row. For symbolic replay also
remove the fresh conditioning contribution and change the final generator
budget to zero; verify freshly calculated zero conditioning charges and
reduction, not reused physical totals. Keep the same certified local
polynomial and actual native budget. Together with rounded ordinary
physical replay and the existing candidate/budget/precision/domain tests,
this is the final planned Function-side qualification increment. Handoff
requires successful functional CI; Integration-side recording overhead,
actual reuse frequency, quality and local benchmark qualification remain
open and no production activation is implied. Temporary diagnostics remain
until campaign end. No local builds, benchmark timings, workflow or
dependency changes.
