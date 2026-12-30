# Choosing a validated polynomial model

The three choices in `PolynomialModelConfiguration` answer different
questions. They are not three competing, inseparable algorithms.

| Axis | Taylor | Chebyshev | Bernstein |
| --- | --- | --- | --- |
| Approximation method | Certified midpoint Taylor truncation | Certified interpolation at Chebyshev roots | Certified classical sampling |
| Stored basis | Sparse monomials | Sparse Chebyshev modes | Dense tensor control coefficients |
| Bounding method | Taylor bound | Chebyshev bound | Bernstein control hull, optionally subdivided |

The presets `taylor()`, `chebyshev()` and `bernstein()` select the
three matching choices, not separate backends. Precision, coefficient
family, approximation degree, sweeping policy and certificate depth
remain separate. Bounding selections may also explicitly intersect
certificates. Changing the bounding algorithm does not change the stored
basis. Unsupported operations must be rejected, never silently replaced
by another approximation or representation.

For example, the C++ and Python [tutorials](../tutorial/README) construct
a native Bernstein model and use this mixed configuration:

```cpp
const PolynomialModelConfiguration configuration(
    ApproximationMethod::Chebyshev, PolynomialBasis::Bernstein,
    BoundingMethod::Bernstein);
```

This example is supported; it is not evidence that every mixed
configuration is qualified or that this one has the same cost as
Chebyshev storage. Full three-family conversion and mixed-configuration
qualification remain separate work.

## Evidence at equal certified accuracy

The [native model accuracy benchmark](../benchmarks/README.md) compares
actual Bounds-valued Function models for exp and tanh of the same
coupled physical polynomial in dimensions 2 and 4, using parent and
child boxes. It searches outer degrees 2, 4, 6, 8, 10 at absolute
midpoint-error budgets 2^-4, 2^-8, 2^-12 and 2^-16, with
representation-aware sweeping caps (2*n for sparse models and d*n
for dense Bernstein). A hit is the first certified success on that
finite grid, not a global optimum. A parent miss makes restriction
ineligible but does not prevent independent child reconstruction.

The corrected campaign was run locally in Release at
[e93f70a](https://github.com/ariadne-cps/function/commit/e93f70aa9495b8d42edfdfdbc584149e98b2d3fd)
on Apple M2 Ultra and at
[24bd7be](https://github.com/ariadne-cps/function/commit/24bd7bef734932ffe2475a4b69833c5b3a0819d0)
on Apple M3. The intervening commit changes only tutorial files.
Per precision (DP53, MP53, MP128), the following hit counts were
identical on both hosts:

| Stored basis | Approximation | Parent /16 | Rebuild /16 | Restrict /16 | Total /48 |
| --- | --- | ---: | ---: | ---: | ---: |
| Taylor | Taylor | 14 | 15 | 14 | 43 |
| Taylor | Chebyshev | 16 | 16 | 16 | 48 |
| Chebyshev | Taylor | 14 | 15 | 14 | 43 |
| Chebyshev | Chebyshev | 16 | 16 | 16 | 48 |
| Bernstein | Bernstein | 5 | 6 | 5 | 16 |

Across the three precisions, 594 of 720 route records were hits,
81 misses and 45 ineligible restrictions. All 720 selection records
and 594 quality records agree in their printed fields across hosts;
this does not establish bitwise equality of internal coefficients.
The four other approximation/storage pairs were not measured in this
campaign. The output bounding queries compare the ordinary range
and Bernstein subdivision; this is not a full three-axis benchmark.

The midpoint certificate bounds uniform error relative to midpoint
coefficients: the remainder plus an outward bound on coefficient
uncertainty. Sparse monomials and Chebyshev modes use a sum of radii;
Bernstein uses a maximum radius by partition of unity. This certificate
is not the range width and must not be added again to an already
validated coefficient enclosure.

## Selection guidance

- **Approximation:** For the smooth workloads and strict budgets
  measured here, Chebyshev interpolation is the first candidate to
  try. Taylor truncation remains a valid choice, especially where its
  local derivative information or an existing Taylor workflow is useful.
  Neither result establishes a universal winner. Use classical direct
  Bernstein sampling when its certified accuracy and structural cost
  are acceptable; its independent availability is intentional.
- **Stored basis:** Choose separately according to subsequent arithmetic,
  composition, restriction, coefficient access and bounding needs.
  Sparse Taylor/Chebyshev avoid the compulsory dense tensor allocation.
  Bernstein offers a direct control hull and native affine restriction;
  a tighter approximation could also be stored in Bernstein. Measure
  mixed routes before selecting them on performance grounds.
- **Bounding:** Compare certified widths and end-to-end costs on the
  actual domain, including conversion, subdivision and possible reuse.
  Bernstein subdivision can improve a hull without changing storage.
  Do not assume one method always produces a tighter or cheaper bound.
- **Restriction versus reconstruction:** Reuse a parent only if the
  restricted child's certificate meets the required budget. Otherwise
  independently rebuild on the child or explicitly select another
  qualified configuration. Charge parent search when it is not already
  available; do not add selected construction to search a second time.
- **Precision and coefficients:** Compare DP53 and MP53 to study
  multiprecision overhead at equal significand width; use higher
  precision when the certificate or rounding behaviour warrants it.
  The identical hit patterns here do not imply that MP is generally
  unnecessary. Interval coefficients are needed for differential
  inclusions; the Bounds-only results do not justify substituting
  Bounds or discarding Interval support.

## Why classical Bernstein sampling misses tight budgets

For the smooth scalar certificate used here, the analytic remainder
is bounded by sup |f''/2| times the squared input radius divided by
the outer degree n. This O(1/n) term dominated the observed Bernstein
midpoint error. The dense tensor for the coupled input can contain
(n+1)^d controls, including zero controls. In four dimensions both
workloads succeeded at 2^-4 but none reached 2^-8 or tighter within
the measured degree grid.

From the parent certificates at n=10, the estimated degrees needed
for 2^-8 are 43 (tanh) and 136 (exp), corresponding to approximately
3.75 million and 352 million controls respectively in four dimensions.
These are extrapolations of the current certificate, not measured
high-degree runs or lower bounds on the actual approximation error.
The latter degree also exceeds the current sampling constructor cap
of 128. Increasing precision does not remove this analytic term.
Avoid blindly increasing the degree or relaxing the requested budget.
Changing to interpolation with Bernstein storage is an explicit choice,
not a replacement for direct Bernstein approximation or a hidden fallback.

## Cost and reproducibility

On the M3 baseline, the median paired MP53/DP53 ratios for parent
search were 1.361 (Taylor storage), 1.608 (Chebyshev storage) and
1.339 (Bernstein storage); MP128/DP53 ratios were 2.020, 2.422 and
2.020. Taylor and Chebyshev include both measured approximation
methods, Bernstein only sampling; these are within-route precision
ratios, not a cross-basis speed ranking. Search includes misses.
Successful Bernstein routes have fewer samples of configurations.
Compare costs between different routes only with the same workload
and an actually achieved budget.

The M3 run took 413.06 s, with peak process RSS 157220864 bytes
(149.94 MiB) and zero process swap; Apple clang 21.0.0, arm64,
CMake Release. This is a whole-process measurement, not per-basis
memory or compilation cost. The M2 Ultra run took 464.005 s;
its RSS and exact compiler version were not captured. Keep separate
host baselines; do not infer algorithmic speedup from this difference.

Run further measurements locally in Release on a stable host; record
checkout, executable hash, toolchain, actual flags, hardware and
energy conditions, full output and process memory. No benchmark
execution or performance measurement is triggered in CI. A finite-grid
budget miss is not a soundness violation. Point checks are diagnostic;
the validated certificates establish the enclosure contract.

No default is changed by this guide. Full parity, certified basis
conversions, and the remaining mixed configurations require their
own qualification before downstream adoption.
