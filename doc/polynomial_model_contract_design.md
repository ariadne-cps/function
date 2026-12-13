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
