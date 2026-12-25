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
