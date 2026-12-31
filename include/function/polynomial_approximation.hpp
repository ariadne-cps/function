/***************************************************************************
 *            function/polynomial_approximation.hpp
 *
 *  Copyright  2008-20  Pieter Collins
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Function.
 *
 *  Ariadne Function is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Function is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Function.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file function/polynomial_approximation.hpp
 *  @brief Certified approximation algorithms independent of model basis.
 */

#ifndef ARIADNE_POLYNOMIAL_APPROXIMATION_HPP
#define ARIADNE_POLYNOMIAL_APPROXIMATION_HPP

#include <concepts>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include "algebra/bernstein_polynomial.hpp"
#include "algebra/chebyshev_polynomial.hpp"
#include "algebra/series.hpp"
#include "function/polynomial_model_bounding.hpp"
#include "function/polynomial_model_concepts.hpp"
#include "function/polynomial_model_configuration.hpp"
#include "interval/interval.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne {

namespace PolynomialApproximationDetail {

//! \brief A power with a fixed integer exponent.
struct IntegerPower {
    Int exponent;

    //! \brief Whether the exponent must be split before calling Numeric.
    bool uses_squared_power() const { return exponent == std::numeric_limits<Int>::min(); }

    //! \brief The exponent accepted by the underlying signed power kernel.
    Int series_exponent() const { return uses_squared_power() ? exponent / 2 : exponent; }

    //! \brief Evaluate the integer power with validated arithmetic.
    template<class X>
    X operator()(const X& argument) const {
        const X value = pow(argument, series_exponent());
        return uses_squared_power() ? sqr(value) : value;
    }
};

//! \brief The real root for a fixed nonzero integer order.
struct IntegerRoot {
    Int order;

    //! \brief Enclose the real root on a domain satisfying the order's sign restrictions.
    template<class F>
    Bounds<F> operator()(const Bounds<F>& domain) const {
        using Bound = Bounds<F>;
        const auto pr = domain.precision();
        const Bound divisor(order, pr);
        const auto image_at = [&](const F& point) {
            if (point == 0) {
                return Bound(point);
            }
            const Bound magnitude = exp(log(Bound(point < 0 ? -point : point)) / divisor);
            return point < 0 ? -magnitude : magnitude;
        };
        const Bound lower_image = image_at(domain.lower_raw());
        if (domain.lower_raw() == domain.upper_raw()) {
            return lower_image;
        }
        const Bound upper_image = image_at(domain.upper_raw());
        return order > 0 ? Bound(lower_image.lower_raw(), upper_image.upper_raw())
                         : Bound(upper_image.lower_raw(), lower_image.upper_raw());
    }
};

} // namespace PolynomialApproximationDetail

//! \brief Scalar operators with certified polynomial approximations.
//! \details Each certificate checks that the operator is defined on its full argument range.
template<class OP>
concept CertifiedTaylorOperator = Same<OP, Tanh> || Same<OP, Atan> || Same<OP, Sigmoid> || Same<OP, Softplus> || Same<OP, Exp> || Same<OP, Sin> || Same<OP, Cos> || Same<OP, Sqr> || Same<OP, Rec> || Same<OP, Log> || Same<OP, Sqrt> || Same<OP, Asin> || Same<OP, Acos> || Same<OP, Tan> || Same<OP, Abs> || Same<OP, PolynomialApproximationDetail::IntegerPower> || Same<OP, PolynomialApproximationDetail::IntegerRoot>;

namespace PolynomialApproximationDetail {

template<class OP>
constexpr bool inverse_circular = Same<OP, Asin> || Same<OP, Acos>;

template<class OP>
constexpr bool has_singular_point = Same<OP, Sqrt> || inverse_circular<OP> || Same<OP, IntegerRoot>;

//! \brief Whether a defined point has a singular derivative.
template<class OP, class F>
    requires has_singular_point<OP>
bool is_singular_point(OP, const F& point) {
    if constexpr (Same<OP, Sqrt> || Same<OP, IntegerRoot>) {
        return point == 0;
    } else {
        return point == -1 || point == 1;
    }
}

//! \brief Whether the derivative bound on the full interpolation interval is unavailable.
template<class OP, class F>
    requires(Same<OP, Abs> || has_singular_point<OP>)
bool needs_interval_residual(OP op, const Bounds<F>& domain) {
    if constexpr (Same<OP, Abs>) {
        return domain.lower_raw() < 0 && domain.upper_raw() > 0;
    } else if constexpr (Same<OP, IntegerRoot>) {
        return domain.lower_raw() <= 0 && domain.upper_raw() >= 0;
    } else {
        return is_singular_point(op, domain.lower_raw()) || is_singular_point(op, domain.upper_raw());
    }
}

//! \brief Check an ordered finite interval.
template<class F>
void check_finite_bounds(const Bounds<F>& interval) {
    ARIADNE_PRECONDITION(is_finite(interval.lower_raw()) && is_finite(interval.upper_raw()));
    ARIADNE_PRECONDITION(interval.lower_raw() <= interval.upper_raw());
}

//! \brief Check that the entire domain lies within one supported branch.
template<CertifiedTaylorOperator OP, class F>
void check_operator_domain(OP op, const Bounds<F>& domain) {
    check_finite_bounds(domain);
    if constexpr (Same<OP, Rec>) {
        ARIADNE_PRECONDITION(domain.upper_raw() < 0 || domain.lower_raw() > 0);
    } else if constexpr (Same<OP, Log>) {
        ARIADNE_PRECONDITION(domain.lower_raw() > 0);
    } else if constexpr (Same<OP, Sqrt>) {
        ARIADNE_PRECONDITION(domain.lower_raw() >= 0);
    } else if constexpr (inverse_circular<OP>) {
        ARIADNE_PRECONDITION(domain.lower_raw() >= -1 && domain.upper_raw() <= 1);
    } else if constexpr (Same<OP, Tan>) {
        // The validated scalar image is unbounded on any interval containing a pole.
        check_finite_bounds(op(domain));
    } else if constexpr (Same<OP, IntegerPower>) {
        ARIADNE_PRECONDITION(op.exponent >= 0 || domain.upper_raw() < 0 || domain.lower_raw() > 0);
    } else if constexpr (Same<OP, IntegerRoot>) {
        ARIADNE_PRECONDITION(op.order != 0);
        ARIADNE_PRECONDITION(op.order % 2 != 0 || domain.lower_raw() >= 0);
        ARIADNE_PRECONDITION(op.order > 0 || domain.upper_raw() < 0 || domain.lower_raw() > 0);
    }
}

//! \brief Reuse the Algebra power series, squaring it for the minimum signed exponent.
template<class X>
class IntegerPowerSeries {
    IntegerPower _power;
    Series<X> _series;

  public:
    //! \brief Construct the signed power series about a validated centre.
    IntegerPowerSeries(IntegerPower power, const X& centre)
        : _power(power), _series(Pow{}, centre, power.series_exponent()) {}

    //! \brief Return the coefficient of the selected degree.
    X operator[](DegreeType coefficient_degree) const {
        if (!_power.uses_squared_power()) {
            return _series[coefficient_degree];
        }
        if (coefficient_degree == 0u) {
            return sqr(_series[0u]);
        }
        const auto& coefficients = _series.coefficients(coefficient_degree);
        const SizeType order = coefficient_degree;
        X value = coefficients[0u] * coefficients[order];
        for (SizeType k = 1u; k <= order; ++k) {
            value += coefficients[k] * coefficients[order - k];
        }
        return value;
    }
};

//! \brief Taylor coefficients of a real integer root on a strictly signed branch.
template<class X>
class IntegerRootSeries {
    IntegerRoot _root;
    X _centre;
    X _fraction;
    mutable List<X> _coefficients;

  public:
    //! \brief Initialize the exponent and centre of the root series.
    IntegerRootSeries(IntegerRoot root, const X& centre)
        : _root(root), _centre(centre), _fraction(X(1, centre.precision()) / X(root.order, centre.precision())) {}

    //! \brief Compute the normalized derivative of the selected order.
    const X& operator[](DegreeType coefficient_degree) const {
        if (_coefficients.empty()) {
            _coefficients.append(_root(_centre));
        }
        while (_coefficients.size() <= coefficient_degree) {
            const auto k = static_cast<DegreeType>(_coefficients.size());
            const X factor = _fraction - (k - 1u);
            _coefficients.append((_coefficients[k - 1u] * factor / _centre) / k);
        }
        return _coefficients[coefficient_degree];
    }
};

//! \brief Construct the series used by the Taylor and derivative certificates.
template<class OP, class X>
auto make_taylor_series(OP op, const X& centre) {
    if constexpr (Same<OP, IntegerPower>) {
        return IntegerPowerSeries<X>(op, centre);
    } else if constexpr (Same<OP, IntegerRoot>) {
        return IntegerRootSeries<X>(op, centre);
    } else {
        return Series<X>(op, centre);
    }
}

//! \brief Take the maximum of interval majorants on a closed binary cover.
template<class F, class Majorant>
F maximum_on_binary_cover(const Bounds<F>& domain, SizeType depth, const Majorant& majorant) {
    if (depth != 0u && domain.lower_raw() < domain.upper_raw()) {
        const F midpoint = domain.value();
        if (domain.lower_raw() < midpoint && midpoint < domain.upper_raw()) {
            const F left = maximum_on_binary_cover(Bounds<F>(domain.lower_raw(), midpoint), depth - 1u, majorant);
            const F right = maximum_on_binary_cover(Bounds<F>(midpoint, domain.upper_raw()), depth - 1u, majorant);
            return max(left, right);
        }
    }
    return majorant(domain);
}

//! \brief Bound |f^(order)/order!| on the domain.
template<CertifiedTaylorOperator OP, class F>
F taylor_derivative_bound(OP op, const Bounds<F>& domain, DegreeType derivative_order, SizeType depth) {
    return maximum_on_binary_cover(domain, depth, [&](const Bounds<F>& subdomain) {
        const auto series = make_taylor_series(op, subdomain);
        const Bounds<F> derivative = series[derivative_order];
        check_finite_bounds(derivative);
        return mag(derivative).raw();
    });
}

//! \brief Bound a polynomial's residual by evaluating it and the operator on whole subintervals.
template<class F, class Residual>
Error<F> certify_interval_residual(const Bounds<F>& domain, SizeType depth, const Residual& residual) {
    return Error<F>(maximum_on_binary_cover(domain, depth, [&](const Bounds<F>& subdomain) {
        const Bounds<F> enclosure = residual(subdomain);
        check_finite_bounds(enclosure);
        return mag(enclosure).raw();
    }));
}

//! \brief Enclose the residual of a fixed scalar polynomial using Bernstein control hulls.
//! \details Subdivide its control tensor and the normalized unit interval together.
//! A half split is used only when the exact midpoint is representable at the
//! original precision; otherwise the parent cell is retained. The source
//! coefficients and the function image both use validated arithmetic.
//! This is an auxiliary certificate, not a change of stored representation.
template<class F, class Image>
std::optional<F> bernstein_residual_bound(const MultivariateBernsteinPolynomial<Bounds<F>>& polynomial,
                                          SizeType depth, const Image& image) {
    using B = Bounds<F>;
    using Representation = MultivariateBernsteinPolynomial<B>;
    const auto pr = polynomial.precision();
    ARIADNE_PRECONDITION(polynomial.argument_size() == 1u);
    // A temporary conversion can overflow even when the original
    // certificate is finite. Do not use any invalid control enclosure.
    const auto finite = [](const B& enclosure) {
        return is_finite(enclosure.lower_raw()) && is_finite(enclosure.upper_raw()) &&
               enclosure.lower_raw() <= enclosure.upper_raw();
    };
    for (SizeType k = 0u; k < polynomial.number_of_terms(); ++k) {
        if (!finite(polynomial[MultiIndex{static_cast<DegreeType>(k)}])) {
            return std::nullopt;
        }
    }
    const auto cover = [&](const auto& recurse, const Representation& controls,
                           const B& cell, SizeType remaining) -> std::optional<F> {
        if (remaining != 0u) {
            const B midpoint = hlf(B(cell.lower_raw())) + hlf(B(cell.upper_raw()));
            if (midpoint.lower_raw() == midpoint.upper_raw() &&
                cell.lower_raw() < midpoint.lower_raw() && midpoint.upper_raw() < cell.upper_raw()) {
                const auto children = controls.subdivide(0u, B(0.5_x, pr));
                const auto left = recurse(recurse, children.first, B(cell.lower_raw(), midpoint.lower_raw()), remaining - 1u);
                const auto right = recurse(recurse, children.second, B(midpoint.upper_raw(), cell.upper_raw()), remaining - 1u);
                if (!left || !right) {
                    return std::nullopt;
                }
                return max(*left, *right);
            }
        }
        const B range = controls.range();
        if (!finite(range)) {
            return std::nullopt;
        }
        const B residual = image(cell) - range;
        if (!finite(residual)) {
            return std::nullopt;
        }
        return mag(residual).raw();
    };
    return cover(cover, polynomial, B(0u, 1u, pr), depth);
}

//! \brief Keep the tighter of two independent uniform residual certificates.
template<class F, class Image>
Error<F> refine_residual_certificate(const Error<F>& baseline,
                                     const MultivariateBernsteinPolynomial<Bounds<F>>& controls,
                                     SizeType depth, const Image& image) {
    const auto candidate = bernstein_residual_bound(controls, depth, image);
    return candidate ? Error<F>(min(baseline.raw(), *candidate)) : baseline;
}

//! \brief Intersect an enclosed physical coordinate with its known domain.
template<class F>
Bounds<F> restrict_to_domain(const Bounds<F>& coordinate, const Bounds<F>& domain) {
    const Bounds<F> restricted(max(coordinate.lower_raw(), domain.lower_raw()),
                               min(coordinate.upper_raw(), domain.upper_raw()));
    check_finite_bounds(restricted);
    return restricted;
}

//! \brief Enclose the unchanged Taylor polynomial in the unit Bernstein chart.
//! \details The series is expressed in displacement from its actual centre,
//! not necessarily the midpoint of the physical interval. Substitute
//! x-centre = (a-centre)+(b-a)*u using outward-rounded arithmetic.
//! This temporary representation does not change the Taylor coefficients.
template<class F, class TaylorSeries>
std::optional<MultivariateBernsteinPolynomial<Bounds<F>>>
    taylor_residual_controls(const TaylorSeries& series, const Bounds<F>& domain,
                             const F& centre, DegreeType approximation_degree) {
    using B = Bounds<F>;
    using Monomial = MultivariatePolynomial<B>;
    using Representation = MultivariateBernsteinPolynomial<B>;
    const auto pr = domain.precision();
    const B offset = B(domain.lower_raw()) - B(centre);
    const B scale = B(domain.upper_raw()) - B(domain.lower_raw());
    // The full physical width can overflow even when the legacy
    // residual is finite. Retain the legacy certificate in that case.
    if (!is_finite(offset.lower_raw()) || !is_finite(offset.upper_raw()) ||
        !is_finite(scale.lower_raw()) || !is_finite(scale.upper_raw())) {
        return std::nullopt;
    }
    Expansion<MultiIndex, B> expansion(1u, pr);
    for (DegreeType k = 0u; k <= approximation_degree; ++k) {
        const B coefficient = series[k];
        if (!is_finite(coefficient.lower_raw()) || !is_finite(coefficient.upper_raw())) {
            return std::nullopt;
        }
        expansion.append(MultiIndex{k}, coefficient);
    }
    const Monomial displacement = Monomial::coordinate(1u, 0u, B(0u, pr)) * scale + offset;
    const auto unit = compose(Monomial(expansion), Vector<Monomial>{displacement});
    return Representation::from_monomial(unit);
}

//! \brief Lift a validated scalar into the native model, preserving uncertainty.
template<class M>
M model_constant(const M& prototype, const typename M::ValidatedNumericType& coefficient) {
    using Numeric = typename M::NumericType;
    if constexpr (Same<Numeric, typename M::ValidatedNumericType>) {
        return prototype.create_constant(coefficient);
    } else {
        return prototype.create_constant(Numeric(make_interval(coefficient)));
    }
}

} // namespace PolynomialApproximationDetail

//! \brief Certify the uniform degree-n Taylor truncation error.
//! \details Bound the normalized (n+1)st derivative over the whole domain
//! and multiply by the outward-rounded radius^(n+1). The certificate is
//! independent of coefficient rounding and representation basis.
//! At a defined point with singular derivative, certify the same Taylor
//! polynomial by bounding its residual on interval subdomains. For square root
//! only, a depth-zero request also refines the residual with a temporary
//! Bernstein control hull; measured cube-root cases did not benefit.
//! Other Taylor singular branches retain the interval-cover certificate.
//! On a nonsingleton domain, positive degree requires a regular expansion centre.
//! For absolute value, bound the residual of the constant or signed linear
//! Taylor polynomial directly on the full interval.
//! Initially support degrees 0..32 and binary partition depths 0..8.
template<CertifiedTaylorOperator OP, class F>
Error<F> certified_taylor_truncation_error(OP op, const Bounds<F>& domain, const F& centre,
                                           DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    using namespace PolynomialApproximationDetail;
    check_operator_domain(op, domain);
    ARIADNE_PRECONDITION(is_finite(centre) && centre.precision() == domain.precision());
    ARIADNE_PRECONDITION(domain.lower_raw() <= centre && centre <= domain.upper_raw());
    ARIADNE_PRECONDITION(approximation_degree <= 32u && certificate_depth <= 8u);
    if (domain.lower_raw() == domain.upper_raw()) {
        return Error<F>(0u, domain.precision());
    }
    if constexpr (Same<OP, Abs>) {
        if (approximation_degree == 0u) {
            return mag(op(domain) - op(Bounds<F>(centre)));
        }
        ARIADNE_PRECONDITION(centre != 0);
        // On the opposite branch the residual is twice the distance from zero.
        const F zero_value(0, domain.precision());
        const F opposite_extent = max(zero_value, centre > 0 ? -domain.lower_raw() : domain.upper_raw());
        const Bounds<F> remainder = 2 * Bounds<F>(opposite_extent);
        check_finite_bounds(remainder);
        return Error<F>(remainder.upper_raw());
    } else {
        const F radius = mag(domain - Bounds<F>(centre)).raw();
        ARIADNE_PRECONDITION(is_finite(radius));
        if constexpr (has_singular_point<OP>) {
            if (needs_interval_residual(op, domain)) {
                ARIADNE_PRECONDITION(approximation_degree == 0u || !is_singular_point(op, centre));
                const auto series = make_taylor_series(op, Bounds<F>(centre));
                const auto baseline = certify_interval_residual(domain, certificate_depth, [&](const Bounds<F>& subdomain) {
                    const Bounds<F> displacement = subdomain - Bounds<F>(centre);
                    Bounds<F> value = series[approximation_degree];
                    for (DegreeType k = approximation_degree; k != 0u; --k) {
                        value = series[k - 1u] + displacement * value;
                    }
                    return op(subdomain) - value;
                });
                if constexpr (!Same<OP, Sqrt>) {
                    // No measured benefit for cube root; other singular
                    // Taylor operators keep the validated interval cover.
                    return baseline;
                } else {
                    if (approximation_degree == 0u || certificate_depth != 0u) {
                        // Constants have no polynomial dependency to eliminate.
                        // Positive-depth square-root covers were not improved
                        // by the control hull on the targeted workload.
                        return baseline;
                    }
                    const auto controls = taylor_residual_controls(series, domain, centre, approximation_degree);
                    if (!controls) {
                        return baseline;
                    }
                    using B = Bounds<F>;
                    const B lower_half = hlf(B(domain.lower_raw()));
                    const B upper_half = hlf(B(domain.upper_raw()));
                    const B midpoint = lower_half + upper_half;
                    const B halfwidth = upper_half - lower_half;
                    const auto pr = domain.precision();
                    return refine_residual_certificate(baseline, *controls, certificate_depth, [&](const B& unit) {
                        return op(restrict_to_domain(midpoint + halfwidth * (B(2u, pr) * unit - B(1u, pr)), domain));
                    });
                }
            }
        }
        const DegreeType derivative_order = approximation_degree + 1u;
        const F derivative_bound = taylor_derivative_bound(op, domain, derivative_order, certificate_depth);
        ARIADNE_PRECONDITION(is_finite(derivative_bound));
        if (derivative_bound == 0) {
            return Error<F>(0u, domain.precision());
        }
        const Bounds<F> remainder = Bounds<F>(derivative_bound) * pow(Bounds<F>(radius), Nat(derivative_order));
        check_finite_bounds(remainder);
        return Error<F>(remainder.upper_raw());
    }
}

//! \brief A certified scalar approximation in a specified polynomial representation.
//! \details The polynomial uses its native normalized coordinate: t in
//! [-1,1] for Chebyshev, u in [0,1] for Bernstein. The exact physical maps
//! are x=(a+b)/2+(b-a)*t/2 and x=a+(b-a)*u, respectively.
//! The uniform remainder is separate from outward coefficient uncertainty.
template<class Polynomial, class F>
struct CertifiedPolynomialApproximation {
    Polynomial polynomial; //!< Encloses the coefficients of the exact approximant.
    Bounds<F> domain;      //!< Physical interval of validity.
    Error<F> remainder;    //!< Uniform analytic approximation error.
};

//! \brief Construct a certified interpolant at the roots of T_(n+1).
//! \details Interval evaluation of the discrete cosine transform encloses
//! every coefficient of the exact interpolant. The normalized nodal product
//! is 2^-n T_(n+1)(t), so the Lagrange remainder is bounded by
//! sup |f^(n+1)/(n+1)!| * ((b-a)/2)^(n+1) * 2^-n.
//! This is an interpolation certificate, not a sampled residual.
//! At a defined point with singular derivative or across the cusp of
//! absolute value, certify the interpolant by bounding its residual on
//! subintervals of the normalized coordinate, refined by the control hull
//! of an outward-rounded temporary Bernstein representation.
//! A singleton domain yields a constant polynomial and zero analytic remainder.
//! Support degrees 0..32 and binary certificate depths 0..8, as for Taylor.
template<CertifiedTaylorOperator OP, class F>
auto certified_chebyshev_interpolation(OP op, const Bounds<F>& domain,
                                       DegreeType approximation_degree, SizeType certificate_depth = 4u)
    -> CertifiedPolynomialApproximation<MultivariateChebyshevPolynomial<Bounds<F>>, F> {
    using namespace PolynomialApproximationDetail;
    using Bound = Bounds<F>;
    using Polynomial = MultivariateChebyshevPolynomial<Bound>;
    check_operator_domain(op, domain);
    ARIADNE_PRECONDITION(approximation_degree <= 32u && certificate_depth <= 8u);
    const auto pr = domain.precision();
    Polynomial polynomial(1u, pr);
    if (domain.lower_raw() == domain.upper_raw()) {
        const Bound value = op(domain);
        check_finite_bounds(value);
        polynomial.set_coefficient(MultiIndex{0u}, value);
        return {polynomial, domain, Error<F>(0u, pr)};
    }

    // Enclose the exact midpoint and half-width, without selecting a rounded
    // midpoint as the interpolation centre. Halve first to avoid overflow.
    const Bound lower_half = hlf(Bound(domain.lower_raw()));
    const Bound upper_half = hlf(Bound(domain.upper_raw()));
    const Bound midpoint = lower_half + upper_half;
    const Bound radius = upper_half - lower_half;
    check_finite_bounds(midpoint);
    check_finite_bounds(radius);

    const unsigned count = static_cast<unsigned>(approximation_degree) + 1u;
    // All DCT angles are integer multiples of pi/(2*count). Reduce the
    // integer phase exactly by periodicity and reflection before evaluating
    // cosine. One outward enclosure per first-quadrant phase suffices for
    // both the nodes and every mode; the endpoints are exact.
    const Bound pi_value = acos(Bound(-1, pr));
    const Bound denominator(2u * count, pr);
    std::vector<Bound> cosine_quadrant;
    cosine_quadrant.reserve(count + 1u);
    cosine_quadrant.emplace_back(1u, pr);
    for (unsigned phase = 1u; phase < count; ++phase) {
        cosine_quadrant.push_back(cos(pi_value * Bound(phase, pr) / denominator));
    }
    cosine_quadrant.emplace_back(0u, pr);
    const auto cosine = [&](unsigned phase) -> Bound {
        phase %= 4u * count;
        if (phase > 2u * count) {
            phase = 4u * count - phase;
        }
        if (phase > count) {
            return -cosine_quadrant[2u * count - phase];
        }
        return cosine_quadrant[phase];
    };
    std::vector<Bound> values;
    values.reserve(count);
    for (unsigned j = 0u; j < count; ++j) {
        Bound node = midpoint + radius * cosine(2u * j + 1u);
        if constexpr (Same<OP, Rec> || Same<OP, Log> || Same<OP, Tan> || Same<OP, IntegerPower> || has_singular_point<OP>) {
            // The exact node lies inside the domain even if outward
            // normalization roundoff crosses a branch boundary.
            node = restrict_to_domain(node, domain);
        }
        const Bound value = op(node);
        check_finite_bounds(value);
        values.push_back(value);
    }
    for (unsigned k = 0u; k < count; ++k) {
        Bound coefficient(0, pr);
        for (unsigned j = 0u; j < count; ++j) {
            coefficient += values[j] * cosine(k * (2u * j + 1u));
        }
        coefficient *= Bound(k == 0u ? 1u : 2u, pr) / Bound(count, pr);
        check_finite_bounds(coefficient);
        polynomial.set_coefficient(MultiIndex{static_cast<DegreeType>(k)}, coefficient);
    }

    if constexpr (Same<OP, Abs> || has_singular_point<OP>) {
        if (needs_interval_residual(op, domain)) {
            const Bound normalized_domain(-1, 1, pr);
            const auto remainder = certify_interval_residual(normalized_domain, certificate_depth, [&](const Bound& subdomain) {
                const Bound physical = restrict_to_domain(midpoint + radius * subdomain, domain);
                return op(physical) - evaluate(polynomial, Vector<Bound>{subdomain});
            });
            const auto controls = BernsteinModelDetail::from_centered_monomial(polynomial.to_monomial());
            const auto refined = refine_residual_certificate(remainder, controls, certificate_depth, [&](const Bound& unit) {
                const Bound physical = restrict_to_domain(midpoint + radius * (Bound(2u, pr) * unit - Bound(1u, pr)), domain);
                return op(physical);
            });
            return {polynomial, domain, refined};
        }
    }
    if constexpr (Same<OP, Abs>) {
        // On a single signed branch the function is affine, even at the endpoint zero.
        return {polynomial, domain, approximation_degree == 0u ? Error<F>(radius.upper_raw()) : Error<F>(0u, pr)};
    } else {
        const DegreeType derivative_order = approximation_degree + 1u;
        const F derivative_bound = taylor_derivative_bound(op, domain, derivative_order, certificate_depth);
        if (derivative_bound == 0) {
            return {polynomial, domain, Error<F>(0u, pr)};
        }
        const Bound remainder = Bound(derivative_bound) * pow(Bound(radius.upper_raw()), Nat(derivative_order)) * pow(Bound(0.5_x, pr), Nat(approximation_degree));
        check_finite_bounds(remainder);
        return {polynomial, domain, Error<F>(remainder.upper_raw())};
    }
}

//! \brief Construct the classical sampled Bernstein approximant directly in its native basis.
//! \details The control of index k encloses f(a+(b-a)*k/n), not a
//! converted Taylor or Chebyshev coefficient. For n>0 and twice
//! differentiable f, Taylor's theorem about the evaluation point and
//! the binomial mean/variance identities give
//! |f(x)-B_n(f)(x)| <= sup|f''/2|*(b-a)^2/(4*n).
//! The linear Taylor term cancels under the Bernstein weights.
//! For nonsmooth/singular endpoints use a whole-subinterval residual
//! certificate refined by subdivision of the native Bernstein controls.
//! For n=0 use the midpoint sample and the interval residual certificate.
//! Singleton domains yield zero analytic remainder.
//! Permit degrees up to 128 (the existing sampled benchmark budget) and
//! certificate depths up to 8. This is not a minimax approximation:
//! smooth-function convergence of this bound is generally O(1/n).
template<CertifiedTaylorOperator OP, class F>
auto certified_bernstein_sampling(OP op, const Bounds<F>& domain,
                                  DegreeType approximation_degree, SizeType certificate_depth = 4u)
    -> CertifiedPolynomialApproximation<MultivariateBernsteinPolynomial<Bounds<F>>, F> {
    using namespace PolynomialApproximationDetail;
    using Bound = Bounds<F>;
    using Polynomial = MultivariateBernsteinPolynomial<Bound>;
    check_operator_domain(op, domain);
    ARIADNE_PRECONDITION(approximation_degree <= 128u && certificate_depth <= 8u);
    const auto pr = domain.precision();
    if (domain.lower_raw() == domain.upper_raw()) {
        Polynomial constant(1u, pr);
        const Bound value = op(domain);
        check_finite_bounds(value);
        constant.set_coefficient(MultiIndex{0u}, value);
        return {std::move(constant), domain, Error<F>(0u, pr)};
    }

    // Enclose the exact affine map, halving first to avoid overflow.
    const Bound lower_half = hlf(Bound(domain.lower_raw()));
    const Bound upper_half = hlf(Bound(domain.upper_raw()));
    const Bound midpoint = lower_half + upper_half;
    const Bound radius = upper_half - lower_half;
    check_finite_bounds(midpoint);
    check_finite_bounds(radius);
    const auto physical = [&](const Bound& unit) {
        return restrict_to_domain(midpoint + radius * (Bound(2u, pr) * unit - Bound(1u, pr)), domain);
    };

    Polynomial polynomial(MultiIndex{approximation_degree}, pr);
    const unsigned count = static_cast<unsigned>(approximation_degree);
    for (unsigned k = 0u; k <= count; ++k) {
        const Bound node = count == 0u ? restrict_to_domain(midpoint, domain)
                         : k == 0u     ? Bound(domain.lower_raw())
                         : k == count  ? Bound(domain.upper_raw())
                                       : physical(Bound(k, pr) / Bound(count, pr));
        const Bound value = op(node);
        check_finite_bounds(value);
        polynomial.set_coefficient(MultiIndex{static_cast<DegreeType>(k)}, value);
    }
    const auto residual_certificate = [&]() {
        return certify_interval_residual(Bound(0u, 1u, pr), certificate_depth, [&](const Bound& subdomain) {
            return op(physical(subdomain)) - evaluate(polynomial, Vector<Bound>{subdomain});
        });
    };
    if (count == 0u) {
        const auto remainder = residual_certificate();
        return {std::move(polynomial), domain, remainder};
    }
    if constexpr (Same<OP, Abs> || has_singular_point<OP>) {
        if (needs_interval_residual(op, domain)) {
            const auto baseline = residual_certificate();
            const auto remainder = refine_residual_certificate(baseline, polynomial, certificate_depth,
                                                               [&](const Bound& unit) { return op(physical(unit)); });
            return {std::move(polynomial), domain, remainder};
        }
    }
    if constexpr (Same<OP, Abs>) {
        // On either single signed branch the Bernstein operator reproduces affine functions.
        return {std::move(polynomial), domain, Error<F>(0u, pr)};
    } else {
        const F derivative_bound = taylor_derivative_bound(op, domain, 2u, certificate_depth);
        if (derivative_bound == 0) {
            return {std::move(polynomial), domain, Error<F>(0u, pr)};
        }
        const Bound remainder = Bound(derivative_bound) * sqr(Bound(radius.upper_raw())) / Bound(count, pr);
        check_finite_bounds(remainder);
        return {std::move(polynomial), domain, Error<F>(remainder.upper_raw())};
    }
}

namespace PolynomialApproximationDetail {

//! \brief Shared requirements for certified scalar construction and native composition.
template<class M>
concept ScalarCompositionModel = PolynomialModelConstruction<M> && PolynomialModelValidatedRange<M> && requires(const M& m, typename M::NumericType c, typename M::ErrorType e) {
    typename M::RawFloatType;
    typename M::ValidatedNumericType;
    { m.create_constant(c) } -> std::same_as<M>;
    { m.create_ball(e) } -> std::same_as<M>;
    { m + m } -> std::same_as<M>;
    { m - m } -> std::same_as<M>;
    { m * m } -> std::same_as<M>;
};

//! \brief Compute the complete certified inner range once at native precision.
//! \details An explicit mathematical choice requires selectable bounding.
template<class M>
typename M::ValidatedNumericType argument_range(const M& argument, BoundingMethod method, SizeType subdivision_depth) {
    using B = typename M::ValidatedNumericType;
    BoundingDetail::check(method, subdivision_depth);
    if constexpr (PolynomialModelSelectableRange<M>) {
        return B(cast_singleton(argument.range(method, subdivision_depth)));
    } else {
        throw std::invalid_argument("The argument model does not support selectable bounding.");
    }
}

//! \brief Obtain the ordinary certified range without selecting a mathematical method.
template<class M>
typename M::ValidatedNumericType argument_range(const M& argument) {
    return typename M::ValidatedNumericType(cast_singleton(argument.range()));
}

//! \brief Dispatch the explicit intersection without repeating the approximation kernel.
template<class M>
typename M::ValidatedNumericType argument_range(const M& argument, const BoundingSelection& selection,
                                                SizeType subdivision_depth) {
    using B = typename M::ValidatedNumericType;
    if (const auto* method = std::get_if<BoundingMethod>(&selection)) {
        return argument_range(argument, *method, subdivision_depth);
    }
    const auto& policy = std::get<BoundingPolicy>(selection);
    if constexpr (PolynomialModelSelectableRange<M>) {
        return BoundingDetail::evaluate_policy(policy, subdivision_depth,
                                               [&](BoundingMethod method, SizeType depth) -> B {
                                                   return argument_range(argument, method, depth);
                                               });
    } else {
        throw std::invalid_argument("The argument model does not support selectable bounding.");
    }
}

//! \brief Absence denotes the ordinary range contract, not an additional bounding method.
template<class M>
typename M::ValidatedNumericType argument_range(const M& argument, const std::optional<BoundingSelection>& selection,
                                                SizeType subdivision_depth) {
    BoundingDetail::check(selection, subdivision_depth);
    return selection ? argument_range(argument, *selection, subdivision_depth) : argument_range(argument);
}

//! \brief Horner composition on a range already certified by argument_range.
template<CertifiedTaylorOperator OP, ScalarCompositionModel M>
M taylor_on_certified_range(OP op, const M& argument, const typename M::ValidatedNumericType& domain,
                            const typename M::RawFloatType& centre, DegreeType approximation_degree,
                            SizeType certificate_depth) {
    using Bound = typename M::ValidatedNumericType;
    using ModelError = typename M::ErrorType;
    using namespace PolynomialApproximationDetail;
    const auto remainder = certified_taylor_truncation_error(op, domain, centre, approximation_degree, certificate_depth);
    if constexpr (Same<OP, Abs>) {
        const M residual = argument.create_ball(ModelError(remainder.raw()));
        if (approximation_degree == 0u || domain.lower_raw() == domain.upper_raw()) {
            return model_constant(argument, op(Bound(centre))) + residual;
        }
        const M polynomial = centre > 0 ? argument : argument.create_zero() - argument;
        return polynomial + residual;
    } else {
        if constexpr (Same<OP, IntegerPower> || has_singular_point<OP>) {
            if (domain.lower_raw() == domain.upper_raw()) {
                const Bound value = op(domain);
                check_finite_bounds(value);
                return model_constant(argument, value);
            }
        }
        const auto series = make_taylor_series(op, Bound(centre));
        const auto coefficient_model = [&](DegreeType k) {
            const Bound coefficient = series[k];
            check_finite_bounds(coefficient);
            return model_constant(argument, coefficient);
        };
        M result = coefficient_model(approximation_degree);
        if (approximation_degree != 0u) {
            const M displacement = argument - model_constant(argument, Bound(centre));
            for (DegreeType k = approximation_degree; k != 0u; --k) {
                result = result * displacement + coefficient_model(k - 1u);
            }
        }
        return result + argument.create_ball(ModelError(remainder.raw()));
    }
}

//! \brief Clenshaw composition after the selected inner range has been certified.
template<ScalarCompositionModel M>
M chebyshev_on_certified_range(
    const CertifiedPolynomialApproximation<MultivariateChebyshevPolynomial<typename M::ValidatedNumericType>,
                                           typename M::RawFloatType>& source,
    const M& argument, const typename M::ValidatedNumericType& domain) {
    using Bound = typename M::ValidatedNumericType;
    using ModelError = typename M::ErrorType;
    using namespace PolynomialApproximationDetail;
    const auto pr = argument.precision();
    check_finite_bounds(domain);
    check_finite_bounds(source.domain);
    ARIADNE_PRECONDITION(source.domain.precision() == pr && source.polynomial.precision() == pr);
    ARIADNE_PRECONDITION(source.remainder.raw().precision() == pr && is_finite(source.remainder.raw()));
    ARIADNE_PRECONDITION(source.remainder.raw() >= 0);
    ARIADNE_PRECONDITION(source.polynomial.argument_size() == 1u);
    ARIADNE_PRECONDITION(source.domain.lower_raw() <= domain.lower_raw() && domain.upper_raw() <= source.domain.upper_raw());

    const DegreeType interpolation_degree = source.polynomial.degree();
    const auto coefficient_model = [&](DegreeType k) {
        const Bound coefficient = source.polynomial[MultiIndex{k}];
        check_finite_bounds(coefficient);
        return model_constant(argument, coefficient);
    };
    const M analytic_error = argument.create_ball(ModelError(source.remainder.raw()));
    if (interpolation_degree == 0u) {
        return coefficient_model(0u) + analytic_error;
    }
    ARIADNE_PRECONDITION(source.domain.lower_raw() < source.domain.upper_raw());
    const Bound lower_half = hlf(Bound(source.domain.lower_raw()));
    const Bound upper_half = hlf(Bound(source.domain.upper_raw()));
    const Bound midpoint = lower_half + upper_half;
    const Bound radius = upper_half - lower_half;
    check_finite_bounds(midpoint);
    check_finite_bounds(radius);
    // Extremely small intervals may round the lower radius bound to zero.
    // Reject instead of manufacturing an uncertified normalization.
    ARIADNE_PRECONDITION(radius.lower_raw() > 0);
    const Bound inverse_radius = Bound(1u, pr) / radius;
    check_finite_bounds(inverse_radius);
    const M normalized = (argument - model_constant(argument, midpoint)) * model_constant(argument, inverse_radius);
    const M twice_normalized = normalized + normalized;

    M b_next = argument.create_zero();
    M b_after = argument.create_zero();
    for (DegreeType k = interpolation_degree; k != 0u; --k) {
        const M current = coefficient_model(k) + twice_normalized * b_next - b_after;
        b_after = b_next;
        b_next = current;
    }
    return coefficient_model(0u) + normalized * b_next - b_after + analytic_error;
}

} // namespace PolynomialApproximationDetail

//! \brief Approximate an elementary function of a validated polynomial model.
//! \details The entire argument range, including the input error, determines
//! the certificate. Horner arithmetic in the native model accounts for
//! coefficient uncertainty, propagation of the input remainder, rounding and
//! sweeping. Add the separate Lagrange remainder exactly once. No assumptions
//! about the native polynomial basis or storage of coefficients are made.
//! Degree refers to the scalar outer approximation, not the resulting
//! multivariate degree. The input model and its properties are unchanged.
template<CertifiedTaylorOperator OP, class M>
    requires PolynomialApproximationDetail::ScalarCompositionModel<M>
M validated_taylor_approximation(OP op, const M& argument, const typename M::RawFloatType& centre,
                                 DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    const auto domain = PolynomialApproximationDetail::argument_range(argument);
    return PolynomialApproximationDetail::taylor_on_certified_range(op, argument, domain, centre, approximation_degree, certificate_depth);
}

//! \brief Compose an already certified scalar Chebyshev interpolant with a validated model.
//! \details The caller must supply a valid certificate for the represented outer
//! function. Require the entire inner range (including its error) to lie in the
//! certified physical interval and use its exact affine normalization, enclosed
//! by outward-rounded constants. Clenshaw recurrence uses only native model
//! addition, subtraction and multiplication; these account for coefficient
//! uncertainty, inner remainder, rounding and sweeping. The exact normalized
//! inner function is in [-1,1], although its model enclosure may be wider:
//! polynomial evaluation remains valid there, and the analytic remainder applies
//! to the exact inner values. Add that remainder only once. No basis conversion,
//! division of models, or assumptions about their coefficient storage.
template<class M>
    requires PolynomialApproximationDetail::ScalarCompositionModel<M>
M compose_certified_chebyshev(
    const CertifiedPolynomialApproximation<MultivariateChebyshevPolynomial<typename M::ValidatedNumericType>,
                                           typename M::RawFloatType>& source,
    const M& argument) {
    const auto domain = PolynomialApproximationDetail::argument_range(argument);
    return PolynomialApproximationDetail::chebyshev_on_certified_range(source, argument, domain);
}

//! \brief Compose a certified directly sampled Bernstein polynomial with a validated model.
//! \details The source controls are native Bernstein coefficients. De Casteljau
//! recurrence evaluates that polynomial in the selected inner model's own basis;
//! no Taylor or Chebyshev conversion is performed. The exact inner range,
//! including its uniform remainder, must lie in the source certificate domain.
//! Model arithmetic propagates coefficient uncertainty, input remainder,
//! rounding and sweeping. Add the separate analytic residual exactly once.
template<class M>
    requires PolynomialApproximationDetail::ScalarCompositionModel<M>
M bernstein_on_certified_range(
    const CertifiedPolynomialApproximation<MultivariateBernsteinPolynomial<typename M::ValidatedNumericType>,
                                           typename M::RawFloatType>& source,
    const M& argument, const typename M::ValidatedNumericType& domain) {
    using Bound = typename M::ValidatedNumericType;
    using ModelError = typename M::ErrorType;
    using namespace PolynomialApproximationDetail;
    const auto pr = argument.precision();
    check_finite_bounds(domain);
    check_finite_bounds(source.domain);
    ARIADNE_PRECONDITION(source.domain.precision() == pr && source.polynomial.precision() == pr);
    ARIADNE_PRECONDITION(source.remainder.raw().precision() == pr && is_finite(source.remainder.raw()));
    ARIADNE_PRECONDITION(source.remainder.raw() >= 0);
    ARIADNE_PRECONDITION(source.polynomial.argument_size() == 1u);
    ARIADNE_PRECONDITION(source.domain.lower_raw() <= domain.lower_raw() &&
                         domain.upper_raw() <= source.domain.upper_raw());

    const DegreeType bernstein_degree = source.polynomial.degree();
    const auto coefficient_model = [&](DegreeType k) {
        const Bound coefficient = source.polynomial[MultiIndex{k}];
        check_finite_bounds(coefficient);
        return model_constant(argument, coefficient);
    };
    const M analytic_error = argument.create_ball(ModelError(source.remainder.raw()));
    if (bernstein_degree == 0u) {
        return coefficient_model(0u) + analytic_error;
    }

    const Bound lower(source.domain.lower_raw());
    const Bound width = Bound(source.domain.upper_raw()) - lower;
    check_finite_bounds(width);
    ARIADNE_PRECONDITION(width.lower_raw() > 0);
    const Bound inverse_width = Bound(1u, pr) / width;
    check_finite_bounds(inverse_width);
    const M unit_argument = (argument - model_constant(argument, lower)) *
                            model_constant(argument, inverse_width);
    const M one = model_constant(argument, Bound(1u, pr));
    const M complement = one - unit_argument;

    std::vector<M> work;
    work.reserve(static_cast<SizeType>(bernstein_degree) + 1u);
    for (DegreeType k = 0u; k <= bernstein_degree; ++k) {
        work.emplace_back(coefficient_model(k));
    }
    for (DegreeType level = 1u; level <= bernstein_degree; ++level) {
        for (DegreeType k = 0u; k <= bernstein_degree - level; ++k) {
            work[k] = complement * work[k] + unit_argument * work[k + 1u];
        }
    }
    return work.front() + analytic_error;
}

//! \brief Construct and compose a certified Chebyshev interpolant on the full inner range.
//! \details Degree and certificate depth refer to the scalar outer interpolant.
//! The default range algorithm and all input model properties remain unchanged.
template<CertifiedTaylorOperator OP, class M>
    requires PolynomialApproximationDetail::ScalarCompositionModel<M>
M validated_chebyshev_approximation(OP op, const M& argument, DegreeType approximation_degree,
                                    SizeType certificate_depth = 4u) {
    const auto domain = PolynomialApproximationDetail::argument_range(argument);
    const auto source = certified_chebyshev_interpolation(op, domain, approximation_degree, certificate_depth);
    return PolynomialApproximationDetail::chebyshev_on_certified_range(source, argument, domain);
}

//! \brief Construct and compose a directly sampled Bernstein approximation on the full input range.
template<CertifiedTaylorOperator OP, class M>
    requires PolynomialApproximationDetail::ScalarCompositionModel<M>
M validated_bernstein_approximation(OP op, const M& argument, DegreeType approximation_degree,
                                    SizeType certificate_depth = 4u) {
    const auto domain = PolynomialApproximationDetail::argument_range(argument);
    const auto source = certified_bernstein_sampling(op, domain, approximation_degree, certificate_depth);
    return bernstein_on_certified_range(source, argument, domain);
}

namespace PolynomialApproximationDetail {

//! \brief A model supporting all three certified scalar approximation methods.
template<class M, class OP>
concept ScalarApproximationModel = requires(OP op, const M& argument, const typename M::RawFloatType& centre, DegreeType requested_degree, SizeType depth) {
    { validated_taylor_approximation(op, argument, centre, requested_degree, depth) } -> std::same_as<M>;
    { validated_chebyshev_approximation(op, argument, requested_degree, depth) } -> std::same_as<M>;
    { validated_bernstein_approximation(op, argument, requested_degree, depth) } -> std::same_as<M>;
};

} // namespace PolynomialApproximationDetail

//! \brief Select a certified elementary-function approximation in the input model's native basis.
//! \details Explicit method and degree selection; no default method or automatic
//! fallback. Use the selected complete inner range, including its uniform error.
//! For Taylor, use its representable midpoint as expansion centre. For a
//! positive degree, if the midpoint is a singular endpoint, use the other
//! endpoint. At an interior singular midpoint or a zero midpoint for absolute
//! value, use the endpoint farthest from zero.
//! Chebyshev uses the exact affine map
//! of the entire interval, enclosed by outward-rounded constants. Degree and
//! certificate_depth concern the outer approximation, not the resulting model
//! degree or Bernstein bounding depth. Neither model properties nor the ordinary
//! elementary-function dispatch are changed.
template<CertifiedTaylorOperator OP, class M>
    requires PolynomialApproximationDetail::ScalarApproximationModel<M, OP>
M approximate(OP op, const M& argument, ApproximationMethod method, DegreeType approximation_degree,
              SizeType certificate_depth, const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth = 0u) {
    using namespace PolynomialApproximationDetail;
    const auto domain = argument_range(argument, bounding_method, subdivision_depth);
    switch (method) {
        case ApproximationMethod::Taylor: {
            check_finite_bounds(domain);
            auto centre = domain.value();
            if constexpr (has_singular_point<OP>) {
                if (approximation_degree != 0u && is_singular_point(op, centre)) {
                    if (centre == domain.lower_raw() || centre == domain.upper_raw()) {
                        centre = centre == domain.lower_raw() ? domain.upper_raw() : domain.lower_raw();
                    } else {
                        centre = -domain.lower_raw() > domain.upper_raw() ? domain.lower_raw() : domain.upper_raw();
                    }
                }
            } else if constexpr (Same<OP, Abs>) {
                if (approximation_degree != 0u && centre == 0) {
                    centre = -domain.lower_raw() > domain.upper_raw() ? domain.lower_raw() : domain.upper_raw();
                }
            }
            return taylor_on_certified_range(op, argument, domain, centre, approximation_degree, certificate_depth);
        }
        case ApproximationMethod::Chebyshev: {
            const auto source = certified_chebyshev_interpolation(op, domain, approximation_degree, certificate_depth);
            return chebyshev_on_certified_range(source, argument, domain);
        }
        case ApproximationMethod::Bernstein: {
            const auto source = certified_bernstein_sampling(op, domain, approximation_degree, certificate_depth);
            return bernstein_on_certified_range(source, argument, domain);
        }
        default:
            throw std::invalid_argument("Unknown certified approximation method.");
    }
}

//! \brief Preserve the ordinary approximation dispatch signature.
template<CertifiedTaylorOperator OP, class M>
    requires PolynomialApproximationDetail::ScalarApproximationModel<M, OP>
M approximate(OP op, const M& argument, ApproximationMethod method, DegreeType approximation_degree,
              SizeType certificate_depth = 4u) {
    return approximate(op, argument, method, approximation_degree, certificate_depth, std::nullopt, 0u);
}

//! \brief Approximate an integer power of a validated polynomial model.
//! \details Negative exponents require a strictly signed argument range.
//! The exponent specifies the scalar function, and degree specifies the
//! Taylor truncation or Chebyshev interpolation used to approximate it.
template<class M>
    requires PolynomialApproximationDetail::ScalarApproximationModel<M, PolynomialApproximationDetail::IntegerPower>
M approximate(Pow, const M& argument, Int exponent, ApproximationMethod method,
              DegreeType approximation_degree, SizeType certificate_depth, const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth = 0u) {
    return approximate(PolynomialApproximationDetail::IntegerPower{exponent}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
}

//! \brief Preserve the ordinary range dispatch overload.
template<class M>
    requires PolynomialApproximationDetail::ScalarApproximationModel<M, PolynomialApproximationDetail::IntegerPower>
M approximate(Pow, const M& argument, Int exponent, ApproximationMethod method,
              DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    return approximate(Pow{}, argument, exponent, method, approximation_degree, certificate_depth, std::nullopt, 0u);
}

//! \brief Approximate a real integer root of a validated polynomial model.
//! \details Even orders require nonnegative arguments. Negative orders
//! exclude zero, and order zero is undefined.
template<class M>
    requires PolynomialApproximationDetail::ScalarApproximationModel<M, PolynomialApproximationDetail::IntegerRoot>
M approximate(Root, const M& argument, Int root_order, ApproximationMethod method,
              DegreeType approximation_degree, SizeType certificate_depth, const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth = 0u) {
    switch (root_order) {
        case -1:
            return approximate(Rec{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
        case 1:
            return approximate(Pow{}, argument, 1, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
        case 2:
            return approximate(Sqrt{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
        default:
            return approximate(PolynomialApproximationDetail::IntegerRoot{root_order}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
}

//! \brief Preserve the ordinary range dispatch overload.
template<class M>
    requires PolynomialApproximationDetail::ScalarApproximationModel<M, PolynomialApproximationDetail::IntegerRoot>
M approximate(Root, const M& argument, Int root_order, ApproximationMethod method,
              DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    return approximate(Root{}, argument, root_order, method, approximation_degree, certificate_depth, std::nullopt, 0u);
}

//! \brief Approximate the pointwise minimum or maximum of two validated models.
//! \details Approximate the absolute value of the half-difference, then
//! subtract it from the half-sum for min or add it for max. The requested
//! degree and certificate depth apply to that absolute-value approximation.
//! The native model arithmetic propagates the errors of both operands.
template<class OP, class M>
    requires(Same<OP, Min> || Same<OP, Max>) && requires(const M& x, const M& y, ApproximationMethod method, DegreeType requested_degree, SizeType depth) {
        { hlf(x) } -> std::same_as<M>;
        { approximate(Abs{}, x - y, method, requested_degree, depth) } -> std::same_as<M>;
    }
M approximate(OP, const M& left, const M& right, ApproximationMethod method,
              DegreeType approximation_degree, SizeType certificate_depth, const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth = 0u) {
    const M half_left = hlf(left);
    const M half_right = hlf(right);
    const M midpoint = half_left + half_right;
    const M distance = approximate(Abs{}, half_left - half_right, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    if constexpr (Same<OP, Min>) {
        return midpoint - distance;
    } else {
        return midpoint + distance;
    }
}

//! \brief Preserve the ordinary range dispatch overload.
template<class OP, class M>
    requires(Same<OP, Min> || Same<OP, Max>) && requires(const M& x, const M& y, ApproximationMethod method, DegreeType requested_degree, SizeType depth) {
        { hlf(x) } -> std::same_as<M>;
        { approximate(Abs{}, x - y, method, requested_degree, depth) } -> std::same_as<M>;
    }
M approximate(OP, const M& left, const M& right, ApproximationMethod method,
              DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    return approximate(OP{}, left, right, method, approximation_degree, certificate_depth, std::nullopt, 0u);
}

//! \brief Divide validated normalized models using an explicitly selected reciprocal approximation.
//! \details The existing F2 reciprocal certificate checks the full denominator
//! range, including its uniform remainder. Native multiplication propagates the
//! uncertainties of both operands. Degree and certificate depth apply to the
//! reciprocal, not the resulting product; no implicit method or basis conversion.
template<class OP, class M>
    requires Same<OP, Div> && PolynomialApproximationDetail::ScalarApproximationModel<M, Rec> &&
             requires(const M& numerator, const M& denominator) {
                 { numerator * denominator } -> std::same_as<M>;
             }
M approximate(OP, const M& numerator, const M& denominator, ApproximationMethod method,
              DegreeType approximation_degree, SizeType certificate_depth, const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth = 0u) {
    if (numerator.argument_size() != denominator.argument_size() ||
        !(numerator.precision() == denominator.precision())) {
        throw std::invalid_argument("Certified division requires matching argument dimensions and precisions.");
    }
    return numerator * approximate(Rec{}, denominator, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
}

//! \brief Preserve the ordinary range dispatch overload.
template<class OP, class M>
    requires Same<OP, Div> && PolynomialApproximationDetail::ScalarApproximationModel<M, Rec> &&
             requires(const M& numerator, const M& denominator) {
                 { numerator * denominator } -> std::same_as<M>;
             }
M approximate(OP, const M& numerator, const M& denominator, ApproximationMethod method,
              DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    return approximate(OP{}, numerator, denominator, method, approximation_degree, certificate_depth, std::nullopt, 0u);
}

// Forward declaration keeps the normalized approximation header independent
// of the physical patch implementation.
template<class M>
class ScaledFunctionPatch;

//! \brief Apply certified scalar approximation without changing the physical domain.
template<CertifiedTaylorOperator OP, class M>
    requires PolynomialApproximationDetail::ScalarApproximationModel<M, OP>
ScaledFunctionPatch<M> approximate(OP op, const ScaledFunctionPatch<M>& argument, ApproximationMethod method,
                                   DegreeType approximation_degree, SizeType certificate_depth, const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth = 0u) {
    return ScaledFunctionPatch<M>(argument.domain(),
                                  approximate(op, argument.model(), method, approximation_degree, certificate_depth, bounding_method, subdivision_depth));
}

//! \brief Preserve the ordinary range dispatch overload.
template<CertifiedTaylorOperator OP, class M>
    requires PolynomialApproximationDetail::ScalarApproximationModel<M, OP>
ScaledFunctionPatch<M> approximate(OP op, const ScaledFunctionPatch<M>& argument, ApproximationMethod method,
                                   DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    return approximate(op, argument, method, approximation_degree, certificate_depth, std::nullopt, 0u);
}

//! \brief Certified integer power or root on a physical patch.
template<class OP, class M>
    requires(Same<OP, Pow> || Same<OP, Root>) && requires(OP op, const M& model, Int parameter, ApproximationMethod method, DegreeType requested_degree, SizeType depth) {
        { approximate(op, model, parameter, method, requested_degree, depth) } -> std::same_as<M>;
    }
ScaledFunctionPatch<M> approximate(OP op, const ScaledFunctionPatch<M>& argument, Int parameter,
                                   ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth, const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth = 0u) {
    return ScaledFunctionPatch<M>(argument.domain(),
                                  approximate(op, argument.model(), parameter, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth));
}

//! \brief Preserve the ordinary range dispatch overload.
template<class OP, class M>
    requires(Same<OP, Pow> || Same<OP, Root>) && requires(OP op, const M& model, Int parameter, ApproximationMethod method, DegreeType requested_degree, SizeType depth) {
        { approximate(op, model, parameter, method, requested_degree, depth) } -> std::same_as<M>;
    }
ScaledFunctionPatch<M> approximate(OP op, const ScaledFunctionPatch<M>& argument, Int parameter,
                                   ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    return approximate(op, argument, parameter, method, approximation_degree, certificate_depth, std::nullopt, 0u);
}

//! \brief Certified pointwise min/max or division on compatible physical patches.
//! \details The normalized models must refer to the same physical coordinates.
template<class OP, class M>
    requires(Same<OP, Min> || Same<OP, Max> || Same<OP, Div>) && requires(OP op, const M& a, const M& b, ApproximationMethod method, DegreeType requested_degree, SizeType depth) {
        { approximate(op, a, b, method, requested_degree, depth) } -> std::same_as<M>;
    }
ScaledFunctionPatch<M> approximate(OP op, const ScaledFunctionPatch<M>& left, const ScaledFunctionPatch<M>& right,
                                   ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth, const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth = 0u) {
    if (!(left.domain() == right.domain()) || !(left.precision() == right.precision())) {
        throw std::invalid_argument("Physical approximation requires equal operand domains and precisions.");
    }
    return ScaledFunctionPatch<M>(left.domain(),
                                  approximate(op, left.model(), right.model(), method, approximation_degree, certificate_depth, bounding_method, subdivision_depth));
}

//! \brief Preserve the ordinary range dispatch overload.
template<class OP, class M>
    requires(Same<OP, Min> || Same<OP, Max> || Same<OP, Div>) && requires(OP op, const M& a, const M& b, ApproximationMethod method, DegreeType requested_degree, SizeType depth) {
        { approximate(op, a, b, method, requested_degree, depth) } -> std::same_as<M>;
    }
ScaledFunctionPatch<M> approximate(OP op, const ScaledFunctionPatch<M>& left, const ScaledFunctionPatch<M>& right,
                                   ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    return approximate(op, left, right, method, approximation_degree, certificate_depth, std::nullopt, 0u);
}

} // namespace Ariadne

#endif // ARIADNE_POLYNOMIAL_APPROXIMATION_HPP
