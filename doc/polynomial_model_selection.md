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

## Targeted polynomial and nonsmooth regimes (F6b)

The earlier exp/tanh experiment is not representative of all uses of
Bernstein polynomials. Dang and Salinas, *Image Computation for
Polynomial Dynamical Systems Using the Bernstein Expansion* (CAV 2009,
[DOI](https://doi.org/10.1007/978-3-642-02658-4_19)), and Dreossi, Dang
and Piazza, *Reachability Computation for Polynomial Dynamical Systems*
(FMSD 2017, [DOI](https://doi.org/10.1007/s10703-016-0266-3)), motivate
bounding exactly represented polynomials, not replacing them by a
classical sampling approximant. Ben Sassi, Sankaranarayanan, Chen and
Abraham ([arXiv:1407.2952](https://arxiv.org/abs/1407.2952)) motivate
positivity certificates. ReachNN ([DOI](https://doi.org/10.1145/3358228))
and POLAR ([arXiv:2106.13867](https://arxiv.org/abs/2106.13867)) motivate
nonsmooth activation approximations. The titles/identifiers have been
checked; the following workloads are our own Function-level experiments,
not reproductions of those reachability, LP or network algorithms.

### Exact polynomial storage and bounding

The supplied `polynomial_regime_bounding.log` (SHA-256
`f4d6db66f6ddcc7bd14cf57e499945d26eb21bad8fa5e7890b8bfb84414567d8`)
matches the experiment introduced at
[1c70b21](https://github.com/ariadne-cps/function/commit/1c70b21dafebc23041f424021772fd966d5aad6f).
All 441 timing rows and 378 quality rows are present without duplicates.
Every reported range encloses the attained analytic extrema and all
uniform remainders are zero. Coefficient uncertainty is reported
separately (the Bernstein quartic has nonzero displayed midpoint
error at DP53/MP53). Printed zero width excess denotes equality to
display precision, not necessarily bitwise equality.

For every precision and stored basis, Bernstein subdivision depth 2
attains the exact printed width on all seven workloads (63/63).
Taylor and Chebyshev bounding each do so on five (45/63).
SIR incidence needs Bernstein to prove nonnegativity in this
experiment: Taylor/Chebyshev return [-0.25,1.25] or another
overestimate of width 1.5, while Bernstein/0 attains [0,1].
The positive quartic has exact range [0.125,0.6875]; only
Bernstein/2 and /4 prove strict positivity, regardless of storage.

Fastest measured DP53 range call attaining the exact printed width,
with the model already available:

| Workload | Storage | Bounding | Median (us) |
| --- | --- | --- | ---: |
| Multiaffine d2 | Bernstein | Bernstein/0 | 1.459 |
| Multiaffine d4 | Bernstein | Bernstein/0 | 2.708 |
| Multiaffine d8 | Chebyshev | Chebyshev | 6.000 |
| Logistic | Chebyshev | Chebyshev | 0.875 |
| Hénon component | Chebyshev | Chebyshev | 1.375 |
| SIR incidence | Bernstein | Bernstein/0 | 1.291 |
| Positive quartic | Bernstein | Bernstein/2 | 2.458 |

The same winners occur at MP53 and MP128. With DP53 Bernstein storage,
SIR and the quartic attain exact printed widths in 1.291 and 2.458 us,
versus 10.292/14.125 us with Chebyshev storage and
11.500/12.500 us with Taylor storage (fastest tested exact-width
range calls). However the d8 multiaffine tensor contains 256 controls
versus 13 sparse terms, and its construction costs 162.917 us
versus 45.625 us for Taylor and 52.292 us for Chebyshev. Including
construction changes the fastest route for multiaffine d2 and d4
to Chebyshev and d8 to Taylor (sums of separately measured medians,
not end-to-end timings). Native Bernstein storage is particularly
interesting for repeated tight bounds or sign checks on already
available low-multidegree models; it is not a universal storage winner.

### Nonsmooth and singular approximation

The supplied `nonsmooth_model_accuracy.log` (SHA-256
`75eecaf9dcd914e817395415baec053be510c6378fe6ff9a30e890509300e868`)
matches the experiment introduced at
[a7d5ad2](https://github.com/ariadne-cps/function/commit/a7d5ad22e9bd13d72221c1b8e048621cff51b0c4).
All 1620 timing rows and 810 quality rows are present without
duplicates. Reported hit flags agree with the displayed midpoint
errors; min/median/max ordering is consistent in both logs.
All three precisions have identical hit patterns. At budget 2^-2
there are 126 hits (Taylor 27, Chebyshev 54, Bernstein 45) across
the 810 configurations; at 2^-4, 2^-6 and 2^-8 there are none.
No configuration certifies exact-range confinement or nonnegativity
through its complete returned range; the latter is only relevant for
nonnegative workloads.

Best displayed midpoint certificate within the finite grid
(over storage bases and precisions):

| Workload | Taylor | Chebyshev | Bernstein |
| --- | ---: | ---: | ---: |
| abs | 2.000000 | 0.155564 | 0.273364 |
| ReLU | 1.000000 | 0.077782 | 0.136682 |
| Saturation | 1.000000 | 0.164481 | 0.268064 |
| sqrt | 0.144889 | 0.139916 | 0.142233 |
| cbrt | 0.869421 | 0.350486 | 0.372672 |

A concrete benefit of direct Bernstein approximation is visible for
ReLU at the loose 2^-2 budget. With DP53, degree 4/depth 6 and
Taylor storage, Bernstein costs 59.875 us to construct (certificate
0.199591), whereas the fastest qualifying Chebyshev construction
uses Chebyshev storage and costs 156.708 us (certificate 0.077782).
This is a same-budget comparison, not equal actual error.
Adding the separately measured output bounding medians, the
fastest qualifying routes cost 68.875 us (Bernstein approximation,
Taylor storage) and 163.875 us (Chebyshev approximation, Bernstein
storage). This advantage narrows markedly at MP53/MP128.
Taylor's sqrt construction at degree 4/depth 6 with Taylor storage
is faster than both alternatives at this loose budget (21.666 us,
certificate 0.217145).

The most important unresolved numerical issue is certificate
tightness: e.g. abs/Chebyshev at grade 4/depth 6 gives 0.155564,
but grade 16/depth 6 gives 221.495847. Direct Bernstein abs
at grade 16/depth 6 gives 0.273364. At grade 16/depth 2 the
certificates are 2254.019868 and 20.831911, respectively.
These are upper error certificates, not measurements of actual
pointwise error. The implementation uses interval residual
evaluation over a binary cover for singular/nonsmooth branches;
dependency inflation in polynomial interval evaluation is a plausible
cause of the growth, not yet isolated experimentally. Further
investigation should compare the unchanged approximant with tighter
basis-aware range certificates on subintervals (including Bernstein
restriction/control hull) and, where mathematically justified,
piecewise or one-sided residual bounds. Do not equate this with
switching the approximation method; preserve the uniform certificate,
outward rounding and coefficient semantics. No production algorithm
has been changed by this experiment. High-degree results do not
establish an intrinsic convergence failure of the mathematical
approximation operators. The present data do not establish an
end-to-end neural network or reachability advantage.

### Provenance and next steps

The exact-polynomial process reported 0.50 s and 10256384 bytes RSS
(9.78 MiB); nonsmooth 4.41 s and 15958016 bytes RSS (15.22 MiB).
Both report zero swaps. Logs do not independently establish hardware,
build flags, exact checkout or executable hash; keep these fields
unverified pending maintainer confirmation. Do not pool the timings
with earlier host runs. These are Bounds-only measurements, not
evidence against Interval. The proposed next investigation of
nonsmooth residual certificates should be focused on the observed
failure regime, not another full combinatorial campaign. End-to-end
continuous integration and reachability remain downstream gates.

### Residual dependency diagnostic: unchanged scalar approximants

The maintainer supplied `residual_certificate.log` (SHA-256
`b3ca54cb5177c5d1f24f18f9fbc96e8c13f9ea468bdca7785e3dad674d666bc0`),
matching the diagnostic introduced at
[e4189fd](https://github.com/ariadne-cps/function/commit/e4189fdc1f84e5f978632e256afa9d3542243228).
All 162 distinct quality rows and 486 distinct timing rows are
present; the production and recomputed interval certificates agree
in every printed row. Min/median/max ordering and the minimum of
the two upper certificates are consistent. No reported sampled
lower diagnostic exceeds either upper certificate. These are
consistency checks, not a sampled proof of uniform enclosure.

The control hull produces a strictly tighter printed certificate
in all 162 cases. The following DP53 examples keep the same degree-16
Chebyshev interpolant and the same closed dyadic cover in each
comparison.

| Function | Cover depth | Interval upper | Hull upper | Sampled lower |
| --- | ---: | ---: | ---: | ---: |
| abs | 6 | 221.495847 | 0.065661 | 0.034405 |
| abs | 8 | 58.578711 | 0.042967 | 0.034405 |
| sqrt | 8 | 3.438747 | 0.058973 | 0.029443 |
| cbrt | 8 | 21.916768 | 0.225225 | 0.193722 |

The extreme inflation of the old Chebyshev certificate is therefore
not intrinsic to the interpolant. The median paired interval/hull
upper-bound ratio is 2.841 for Chebyshev (81 cases), with a maximum
of about 4402.4 (MP128 abs, grade 16/depth 2). For classical Bernstein
sampling the median ratio is 1.064, maximum 61.69 (81 cases).
At DP53 with depth 8, the sampled Bernstein abs certificate at
grade 16 is 0.196476 versus a sampled lower diagnostic of 0.196381;
further improvement of this particular approximant cannot be
expected to come solely from tightening its certificate.

The scalar analytic/residual certificate, rather than a composed
model's coefficient-aware midpoint error, reaches the following
budgets across all three precisions. This is a separate experiment
from the previous five-workload model matrix.

| Approximation | Cases | 2^-2 interval -> hull | 2^-4 interval -> hull |
| --- | ---: | ---: | ---: |
| Chebyshev | 81 | 21 -> 39 | 0 -> 6 |
| Bernstein | 81 | 18 -> 24 | 0 -> 0 |

All six new 2^-4 hits are Chebyshev abs/sqrt, grade 16/depth 8,
at each precision. Neither route reaches 2^-6 or 2^-8 within
this diagnostic grid. Precision does not change the hit patterns.

Timing is a trade-off: the median paired ratio of conversion/copy
plus hull cover to interval cover is 2.062 for Chebyshev and 0.966
for Bernstein (prepared controls: 1.420 and 0.962 respectively).
No Chebyshev case is faster with conversion included; 53/81 Bernstein
cases are. For abs at DP53 grade 16/depth 6 the certificate drops
from 221.495847 to 0.065661 while the median certificate time
rises from 82.750 to 437.667 us including conversion. Do not equate
this fixed-work comparison with a slowdown at equal certified
accuracy: the interval route cannot achieve the tighter budget on
the tested grid. Evaluating both certificates has additional cost,
not measured by the standalone timings.

The evidence supports a shared residual certification mechanism
using certified Bernstein subdivision for nonsmooth/singular
branches, without changing the approximation method, stored model
basis, public bounding selection, precision or coefficient family.
Preserve the previous rigorous bound when the alternative is looser
or unavailable; the minimum of independently valid bounds is valid.
Reuse existing chart conversion and subdivision, do not duplicate
kernels, and test coefficient/remainder preservation and native
DP/MP. Taylor singular residuals were not part of this diagnostic;
they require separate targeted qualification before adoption.
Keep smooth analytic certificates and the existing exact abs
Taylor residual intact. After implementation, qualify on the
existing functional tests and repeat only the affected local
workloads at equal certified accuracy. No new production algorithm
is introduced by this documentation update. The remaining
dependency in subtracting separate function and polynomial ranges
may still limit accuracy; piecewise/one-sided residual refinements
are not assumed necessary for this increment.

The diagnostic process reports 6.50 s elapsed, 8077312 bytes maximum
RSS (7.70 MiB), zero swaps. Host identity, executable hash, actual
checkout, build flags and energy conditions are not independently
established by the log. No cross-host timing conclusion is drawn.

### Complete residual-certificate production-cost campaign

The maintainer supplied `residual_certificate_cost.log` (SHA-256
`9c0274e68f72de6d9278c639c82bc0766ccfef3108dfa01b8a2e5abef0fe13ae`).
It contains all 243 expected quality rows and 810 timing rows for the
common grade/depth grid, without duplicate configurations. All three
precisions have identical hit patterns. The log was produced after the
Chebyshev unit-chart correction, but does not record `git rev-parse HEAD`,
the executable hash, compiler/flags, exact hardware, or `/usr/bin/time -l`
output; the source revision and process RSS/wall time therefore remain
unverified. Do not compare these timings with earlier host baselines.

Per precision, counts among the nine grade/depth combinations are:

| Workload | Approximation | 2^-2 | 2^-4 | 2^-6 | 2^-8 |
| --- | --- | ---: | ---: | ---: | ---: |
| abs | Taylor | 0 | 0 | 0 | 0 |
| abs | Chebyshev | 6 | 1 | 0 | 0 |
| abs | Bernstein | 2 | 0 | 0 | 0 |
| sqrt | Taylor | 6 | 0 | 0 | 0 |
| sqrt | Chebyshev | 6 | 1 | 0 | 0 |
| sqrt | Bernstein | 6 | 0 | 0 | 0 |
| cbrt | Taylor | 0 | 0 | 0 | 0 |
| cbrt | Chebyshev | 1 | 0 | 0 | 0 |
| cbrt | Bernstein | 0 | 0 | 0 | 0 |

No candidate reaches 2^-6 or 2^-8. The only 2^-4 hits are Chebyshev
grade 16/depth 8 for abs and sqrt. Taylor's cbrt expansion centred at
0.5 across the zero singularity is ineffective in this workload
(remainders exceed 3.7 even at the best tested grade and depth, and
become much larger at higher degree); this is a limitation of this
Taylor setup, not a general statement about Taylor models.

The Bernstein hull strictly tightens all 81 Chebyshev and all 81 native
Bernstein cases. For Taylor, it does not tighten any of the 27 sqrt
cases (21 equal, 6 looser when comparing the printed decimals;
all differences are at most 1.9e-14) or any of the 27 cbrt cases (all equal);
the existing minimum preserves the interval result, but the additional
conversion/subdivision costs time without improving these tested
positive-depth certificates. Taylor abs retains its existing analytic
special case. Component timing ratios (median of paired hull/legacy
residual medians) are:

| Approximation / workload | Hull route / interval route |
| --- | ---: |
| Taylor / sqrt | 4.46x |
| Taylor / cbrt | 1.25x |
| Chebyshev / abs | 3.35x |
| Chebyshev / sqrt | 3.47x |
| Chebyshev / cbrt | 1.39x |
| Bernstein / abs | 0.99x |
| Bernstein / sqrt | 0.93x |
| Bernstein / cbrt | 0.98x |

The Chebyshev conversion cost buys substantially tighter certificates
and the additional 2^-4 hits. Native Bernstein controls give a small
tightness gain at roughly the same or lower component cost. The Taylor
hull has no measured quality gain at the tested positive depths, so
production now reserves it for the unsplit depth-0 case (where the
existing regression demonstrates a strict improvement) and retains the
legacy interval cover at positive depths. A follow-up benchmark adds
Taylor-only depth-0 and depth-4 probes to verify this policy at the
unsplit and default-depth settings.

For DP53, fastest production-full medians meeting 2^-2 are: abs,
Chebyshev 4/6 at 283.334 us (Bernstein 16/6 at 532.584 us); sqrt,
Taylor 4/6 at 80.166 us, Bernstein 4/6 at 98.625 us, Chebyshev 4/6
at 252.417 us; cbrt, Chebyshev 16/8 at 9367.916 us. At 2^-4, only
Chebyshev reaches the budget: abs 16/8 at 2067.916 us and sqrt
16/8 at 2060.958 us. MP53 and MP128 preserve the same hit
configurations; their corresponding Chebyshev 2^-4 medians are
5007.875/9169.208 us for abs and 4965.333/9133.125 us for sqrt.
No method reaches 2^-4 for cbrt.

The `production-full` stage includes complete approximation and
certificate construction. Component stages operate on already prepared
polynomials (Taylor series generation is included in its interval
component), so do not subtract a component median from production-full
and call the result a precisely isolated API overhead. The benchmark
is Bounds-only; Interval functional parity remains a separate CI
qualification. No production defaults or public configuration axes
change.

### Residual-cost follow-up: restrict Taylor hull to square root at depth zero

The maintainer supplied `residual_certificate_cost(1).log`, SHA-256
`0bc903173b2e4d965d204c70946a365afa1ce33fd777f8c02e7eafc395640af4`.
The complete log contains 297 unique quality rows and 972 unique timing
rows. All timing min/median/max triples are ordered, and every production
remainder is consistent with the final numerical selection: minimum of
interval and hull for Chebyshev/Bernstein, and for Taylor only square-root
at depth zero; otherwise the legacy interval result (absolute-value Taylor
keeps its analytic special case). The measured revision still evaluated
the depth-zero Taylor hull for cube root, but obtained no improvement;
the printed equality does not prove that the conversion was skipped. Hit patterns are identical at DP53, MP53
and MP128. The log does not include checkout SHA, executable hash,
compiler/flags, host identity or the requested `/usr/bin/time -l`
footer; source/host provenance and cross-run timing comparability remain
unverified.

The 243 common quality configurations plus 54 Taylor-only probes
(depths 0 and 4) are all present. Per precision, the hit counts across
the nine common grade/depth cases remain:

| Workload | Method | 2^-2 | 2^-4 | 2^-6 | 2^-8 |
| --- | --- | ---: | ---: | ---: | ---: |
| abs | Taylor | 0 | 0 | 0 | 0 |
| abs | Chebyshev | 6 | 1 | 0 | 0 |
| abs | Bernstein | 2 | 0 | 0 | 0 |
| sqrt | Taylor | 6 | 0 | 0 | 0 |
| sqrt | Chebyshev | 6 | 1 | 0 | 0 |
| sqrt | Bernstein | 6 | 0 | 0 | 0 |
| cbrt | Taylor | 0 | 0 | 0 | 0 |
| cbrt | Chebyshev | 1 | 0 | 0 | 0 |
| cbrt | Bernstein | 0 | 0 | 0 | 0 |

No candidate reaches 2^-6 or 2^-8. The only 2^-4 hits remain
Chebyshev degree 16/depth 8 for abs and sqrt. These are certificate
budgets, not sampled-error thresholds.

The new Taylor-only probes show why the depth-zero hull must be
operator-specific. For square root at depth zero, the remainder
improves from 1.220864/1.275351/1.315254 to
0.988845/0.995815/0.998480 at degrees 4/8/16, consistently across
all three precisions. This is a 19–24% tighter certificate, but the
complete production call is materially more expensive: DP53 medians
are 6.791/16.125/47.500 us versus legacy residual-component medians
0.542/1.041/1.917 us. The hull conversion itself accounts for most
of that cost. It does not reach the 2^-2 budget, so this is a
tightness-versus-latency option for explicit depth-zero requests,
not a general speed improvement.

For signed cube root across zero, the hull does not improve the
Taylor certificate at depth zero for any tested degree or precision:
remainders remain 5.762203/140.603104/333224.054552 at degrees
4/8/16. Production conversion would add substantial cost (DP53
full-call medians 10.625/19.958/51.500 us versus legacy interval
component 3.875/4.208/5.042 us). Therefore do not invoke the Taylor
hull for cube root. At positive depths, the previous log showed no
Taylor hull benefit for either sqrt or cbrt; retain the interval path.
The implementation is narrowed to square root at depth zero only.
The shared certificate kernel remains available to Chebyshev and
Bernstein, where all 162 cases in the previous diagnostic were
strictly tightened.

For Taylor sqrt at depth four (the default certificate depth), the
new production medians track the legacy interval component closely;
the previous unnecessary hull overhead is absent. In DP53, the
grade-4 full-call median is 3.167 us at depth four, versus 6.791 us
for the depth-zero hull path; depth six reaches a 2^-2 certificate
at 15.666 us. Do not compare these as equal-accuracy alternatives:
depth four's certificate is 0.284277, while depth six is 0.217145.
For Taylor cbrt, the interval-only production path likewise avoids
the measured conversion cost.

The benchmark header now explicitly identifies the extra Taylor
depths. The next local run should confirm this operator-specific
policy with the same 297/972 row counts, recording `git rev-parse HEAD`,
executable/log SHA-256, compiler and flags, host/GPU and energy
conditions, and the `/usr/bin/time -l` footer. This log's 972 timing
rows are internally consistent but cannot be attributed to an exact
checkout or machine from the file alone. No benchmark timing in CI.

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

## F6b functional coverage audit

The functional qualification and performance characterization answer
different questions. At the qualified Function tip
[f3f120b](https://github.com/ariadne-cps/function/commit/f3f120b17e5e4d422d2d2eded9febda8b740e26f)
all 18 observed functional/coverage/sanitizer checks passed. The
formatting workflow is a separate gate; no Format result is inferred
from these 18 checks.

The C++ test registrations in `tests/test_polynomial_approximation.cpp`
cover the following aspects of the configured approximation contract:

| Contract | Representative coverage |
| --- | --- |
| Independent approximation, basis and bounding | `test_configured_approximation`: 27 configurations on each of Bounds DP, Interval DP, Bounds MP128 and Interval MP128; also explicit intersection policies and rejection of mismatched configurations |
| Change of stored basis | `test_configured_basis_transition`: six directed conversions across the four validated backends |
| Nonsmooth and singular scalar residual | `test_nonsmooth_residual_quality`, `test_taylor_singular_residual_quality`: absolute value and root quality, unchanged coefficients, interval baseline and precision checks |
| Composition of the refined certificate | `test_configured_singular_residual_parity`: square root through all nine approximation/storage pairs on the four validated backends, including uncertain input and nonzero input remainder |
| Analytic and domain-sensitive branches | Taylor and Chebyshev scalar certificate tests, native Bernstein quadratic/affine tests, restricted-domain, inverse circular, tangent, lattice, integer power/root and dispatch tests |

The normalized model contract additionally exercises arithmetic,
range, composition, calculus, remainder, vector construction,
ordering, reconditioning, accuracy control and validated coefficient
uncertainty. These are representative functional checks, not a proof
of identical numerical tightness or execution cost across methods.

The direct residual-control-hull regression uses the exact degree-two
polynomial u(1-u), with Bernstein controls (0,1/2,0). The unsplit
control hull gives a residual magnitude of 1/2 against the zero
function; one exact half split gives 1/4, the attained maximum.
With an independent valid baseline of 3/8 the selection must keep
3/8 at depth zero and tighten to 1/4 at depth one, without mutating
the controls. DP and MP at 80 bits exercise the native precision of
this kernel and the returned error independently of the MP128
functional matrix. No production algorithms or default selections
are changed by this test.

Remaining limits: finite-grid error certificates do not establish
general monotone convergence with degree or depth. The nonfinite
optional-candidate path is not exercised by this exact polynomial
test. Raw support remains suspended. Performance logs must not be
treated as a complete old/new equal-budget end-to-end comparison
when only component timings are available. The final targeted local
run, Format and downstream integration gates remain distinct.

## Final local residual-certificate qualification (2026-12-31)

The maintainer ran the full targeted campaign on Function commit
[40415ee](https://github.com/ariadne-cps/function/commit/40415eedf98142cf60790a2f7a4c419dbf557afc),
whose 18 functional checks and both Codecov statuses passed.

Provenance recorded in `residual_certificate_final.log`:

- Log SHA-256: `061d264159b941e8f3a8058107dd3304d46938ad7973a5555a0757ed47f30de1`.
- Executable SHA-256 (reported by the maintainer):
  `96dec43d10f6e54c16c508ee024779172cb8fb874c00863dd49c2c18779993e4`.
- Mac15,13, Apple M3, eight CPU cores, 24 GiB unified memory,
  AC power and fully charged battery. The recorded git status has
  only untracked files, with no tracked source changes reported.
- CMake Release, /usr/bin/clang++, empty CMAKE_CXX_FLAGS and
  CMAKE_CXX_FLAGS_RELEASE=-O3 -DNDEBUG. Exact compiler version,
  dependency build flags, GPU metadata and detailed thermal/power
  state were not captured; this is a CPU benchmark.
- Process time: 11.88 s real, 11.60 s user, 0.02 s sys;
  maximum RSS 9633792 bytes (9.1875 MiB), zero process swaps,
  peak memory footprint 5357952 bytes (a distinct OS metric).

The complete log was parsed with decimal arithmetic: all 297 expected
quality configurations and all 972 expected timing-stage keys are
present exactly once, with ordered min/median/max triples. All 252
nonanalytic rows follow the intended certificate selection at the
printed precision; Taylor abs has 45 analytic rows. All recorded
budget classifications match the displayed certified remainders.
The 243 quality rows shared with the first cost run and all 297
shared with the follow-up have identical printed production
remainders and budget classifications, configuration by configuration.
These observations concern the output, not proof of bitwise identity.

The control hull strictly tightens all 81 Chebyshev and all 81
Bernstein candidates. Taylor sqrt at depth zero improves in all nine
cases; at positive depths, 28 candidates are equal to the interval
bound and eight are slightly looser at printed precision. Taylor cbrt
has equal interval and hull bounds in all 45 cases. The final
operator/depth policy retains the legacy certificate except for
depth-zero Taylor sqrt, for which it selects the smaller bound.
Taylor abs remains analytic. No further production change is needed
on the evidence of this campaign.

Fastest measured complete production call meeting a common certified
budget, within each method and the tested finite grid (times in us,
seven samples per timing row, median):

| Workload | Budget | Method | Grade/depth | DP53 | MP53 | MP128 |
| --- | --- | --- | --- | ---: | ---: | ---: |
| abs | 2^-2 | Chebyshev | 4/6 | 278.875 | 232.209 | 380.292 |
| abs | 2^-2 | Bernstein | 16/6 | 510.583 | 1798.792 | 3302.542 |
| sqrt | 2^-2 | Taylor | 4/6 | 15.291 | 30.500 | 67.042 |
| sqrt | 2^-2 | Chebyshev | 4/6 | 262.292 | 236.125 | 404.458 |
| sqrt | 2^-2 | Bernstein | 4/6 | 100.167 | 208.208 | 393.792 |
| cbrt | 2^-2 | Chebyshev | 16/8 | 9311.000 | 13454.083 | 22664.792 |
| abs | 2^-4 | Chebyshev | 16/8 | 2019.000 | 4984.791 | 9232.334 |
| sqrt | 2^-4 | Chebyshev | 16/8 | 2081.292 | 4968.292 | 9218.083 |

No other method/workload combinations reach these budgets. No row
reaches 2^-6 or 2^-8. The hit patterns are identical at all three
precisions. The reported analytic Taylor abs rows have remainder 2
and no budget classification. In particular, MP53 is faster than
DP53 for Chebyshev at the selected low-grade abs/sqrt configurations,
but not at grade 16; do not generalize a single timing ratio to all
operations or attribute this difference to a particular implementation
without profiling. The medians of paired complete-call MP53/DP53 and
MP128/DP53 ratios (excluding the analytic abs special case) are
1.670/2.423 for Taylor, 1.205/1.929 for Chebyshev and 2.271/4.068
for Bernstein.

For DP53 Taylor cbrt at depth zero, the production medians at grades
4/8/16 are 3.916/4.209/4.916 us, versus 3.875/4.208/4.875 us
for the interval component and 9.917/19.166/50.375 us for series
generation plus temporary conversion and hull. The production path
thus tracks the interval component without paying for the unhelpful
conversion. All three printed remainders match those of the previous
run. Over all precisions, the median paired production/legacy
component ratio is 1.000 for Taylor cbrt and 0.9985 for Taylor sqrt
at positive depths. In contrast, depth-zero DP53 Taylor sqrt
retains a tighter bound (0.988845/0.995815/0.998480) at production
cost 6.667/15.834/47.125 us; this is a tightness trade-off, not
a latency improvement, and does not achieve the 2^-2 budget.

The earlier runs lack complete provenance. Their identical printed
quality outputs are useful for regression checks; absolute timing
comparisons between them and this identified M3 run are not a
controlled cross-run speedup measurement. Component timing ratios
do not establish full old/new API speedups. The final run closes the
targeted local measurement gate; no expansion of the benchmark grid
or change to public defaults is indicated. Interval functionality
remains qualified separately by the C++ matrix, not by these
Bounds-only performance timings. The Format gate and cumulative CI
on the final published tip must still be verified before Function
is handed off to the downstream M1b campaign.
