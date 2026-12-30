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

This example is supported. The C++ configured approximation test
exercises all 27 elementary combinations for Bounds and Interval at
DP53 and MP128. Explicit certified conversions and reconfiguration
after each of the six directed basis changes are separately tested
on those four backends. These functional checks do not establish
equal cost across storage bases.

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
The four other approximation/storage pairs were measured separately
in the F6b complementary campaign below. The output bounding queries
compare the ordinary range and Bernstein subdivision; this is not a
full three-axis performance benchmark.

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
  Bernstein offers a direct control hull and native affine restriction.
  Chebyshev interpolation with Bernstein storage achieved all measured
  budgets in the complementary campaign, but dense storage can make
  restriction much more expensive than rebuilding the child.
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

No default is changed by this guide. Downstream adoption remains
subject to the final Function qualification and the downstream
compatibility gates.

## Complementary mixed approximation/storage measurements (F6b)

The maintainer supplied the complete local output of the
`--mixed-only` campaign introduced by
[2316525](https://github.com/ariadne-cps/function/commit/231652538a38b735309a79a2d13abc0e7f33427b).
The log `native_model_accuracy_mixed.log` has SHA-256
`5e9ff915252429460df79d9357bd3c4a0e9317c2399383699e79a00b453aa410`.
It contains all 192 configurations, 576 distinct route records,
354 corresponding quality rows and 1446 timing rows. All displayed
hit errors are within their budgets and miss errors exceed them;
the status, requested grade and attempt count are identical across
the three precisions. This is a consistency audit of the reported
measurements, not a proof from sampled evaluations.

| Stored basis | Approximation | Parent /16 | Rebuild /16 | Restrict /16 | Total /48 |
| --- | --- | ---: | ---: | ---: | ---: |
| Taylor | Bernstein | 3 | 6 | 3 | 12 |
| Chebyshev | Bernstein | 3 | 6 | 3 | 12 |
| Bernstein | Taylor | 15 | 16 | 15 | 46 |
| Bernstein | Chebyshev | 16 | 16 | 16 | 48 |

The counts are per precision. Totals across the complementary run
are 354 hits, 141 misses and 81 ineligible restrictions. Direct
Bernstein sampling did not achieve 2^-12 or 2^-16 in either sparse
storage basis. Bernstein storage with Taylor approximation missed
only the tanh/d4 parent at 2^-16 (grade 10, reported error about
5.903e-5), making its restriction ineligible; rebuilding succeeded.
Chebyshev interpolation in Bernstein storage met every budget on all
three routes. Together the two campaigns cover all nine
approximation/storage pairs: 948 hits out of 1296 route records,
222 misses and 126 ineligible restrictions. These are counts across
the measured runs, not a pooled timing comparison.

The paired median ratios for parent search (including unsuccessful
searches) are computed from 16 matched workload/dimension/budget
rows per pair, dividing each MP median time by the corresponding
DP53 median time before taking the median of ratios.

| Stored basis | Approximation | MP53 / DP53 | MP128 / DP53 |
| --- | --- | ---: | ---: |
| Taylor | Bernstein | 1.80 | 2.85 |
| Chebyshev | Bernstein | 1.70 | 2.58 |
| Bernstein | Taylor | 1.36 | 2.14 |
| Bernstein | Chebyshev | 1.52 | 2.53 |

Reuse does not imply cheaper computation: of the 111 cases with
both an eligible restriction and a successful child rebuild, 69
had a slower restriction-plus-certificate-check than selected-grade
child construction. This comparison excludes child search and assumes
the parent and selected child grade are already available.
For Bernstein storage with Taylor approximation, the median paired
restriction/rebuild ratio in d4 is 31.29 (21 comparisons across all
precisions); for Chebyshev approximation it is 1.68 (24 comparisons).
In d2 the corresponding ratios are 2.89 and 0.37. These figures
describe the current implementation and workloads, not inherent
lower bounds on restriction algorithms. Dense representation cost,
certification and achieved degree matter separately.

The whole process reports 189.80 s elapsed, 170131456 bytes maximum
RSS (162.25 MiB) and zero swaps. The supplied log does not itself
record the hardware identity, exact checkout, executable hash,
compiler flags or energy conditions; the command prescribed a
Release build but the log alone cannot independently verify it.
Keep these provenance fields unverified until confirmed by the
maintainer. In particular do not compare this elapsed time directly
with either earlier host baseline or infer a speedup from the
different number of configurations. The nine-pair quality evidence
is useful without that timing comparison. The complementary run
remains Bounds-only with default input bounding; it does not
substitute for the Interval functional qualification or for a
performance study of every explicit bounding policy.
