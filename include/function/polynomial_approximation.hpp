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
#include <vector>

#include "algebra/chebyshev_polynomial.hpp"

#include "algebra/series.hpp"
#include "function/polynomial_model_concepts.hpp"
#include "interval/interval.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne {

//! \brief Stateless globally smooth operators with audited Algebra recurrences.
//! \details Singular operators require additional domain-regularity checks.
template<class OP>
concept CertifiedTaylorOperator = Same<OP, Tanh> || Same<OP, Atan>
    || Same<OP, Exp> || Same<OP, Sin> || Same<OP, Cos> || Same<OP, Sqr>;

namespace PolynomialApproximationDetail {

//! \brief Check an ordered finite interval.
template<class F>
void check_finite_bounds(const Bounds<F>& interval) {
    ARIADNE_PRECONDITION(is_finite(interval.lower_raw()) && is_finite(interval.upper_raw()));
    ARIADNE_PRECONDITION(interval.lower_raw() <= interval.upper_raw());
}

//! \brief Bound |f^(order)/order!| on a closed binary cover of the domain.
template<CertifiedTaylorOperator OP, class F>
F taylor_derivative_bound(OP op, const Bounds<F>& domain, DegreeType order, SizeType depth) {
    if (depth != 0u && domain.lower_raw() < domain.upper_raw()) {
        const F midpoint = domain.value();
        if (domain.lower_raw() < midpoint && midpoint < domain.upper_raw()) {
            const F left = taylor_derivative_bound(op, Bounds<F>(domain.lower_raw(), midpoint), order, depth - 1u);
            const F right = taylor_derivative_bound(op, Bounds<F>(midpoint, domain.upper_raw()), order, depth - 1u);
            return max(left, right);
        }
    }
    const Series<Bounds<F>> series{op, domain};
    const Bounds<F> derivative = series[order];
    check_finite_bounds(derivative);
    return mag(derivative).raw();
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
//! Initially support degrees 0..32 and binary partition depths 0..8.
template<CertifiedTaylorOperator OP, class F>
Error<F> certified_taylor_truncation_error(OP op, const Bounds<F>& domain, const F& centre,
                                           DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    using namespace PolynomialApproximationDetail;
    check_finite_bounds(domain);
    ARIADNE_PRECONDITION(is_finite(centre) && centre.precision() == domain.precision());
    ARIADNE_PRECONDITION(domain.lower_raw() <= centre && centre <= domain.upper_raw());
    ARIADNE_PRECONDITION(approximation_degree <= 32u && certificate_depth <= 8u);
    const F radius = mag(domain - Bounds<F>(centre)).raw();
    ARIADNE_PRECONDITION(is_finite(radius));
    if (radius == 0) {
        return Error<F>(0u, domain.precision());
    }
    const DegreeType order = approximation_degree + 1u;
    const F derivative_bound = taylor_derivative_bound(op, domain, order, certificate_depth);
    ARIADNE_PRECONDITION(is_finite(derivative_bound));
    const Bounds<F> remainder = Bounds<F>(derivative_bound) * pow(Bounds<F>(radius), Nat(order));
    check_finite_bounds(remainder);
    return Error<F>(remainder.upper_raw());
}

//! \brief A certified scalar approximation in a specified polynomial representation.
//! \details The polynomial uses a normalized coordinate t in [-1,1].
//! For domain [a,b], x=(a+b)/2+(b-a)*t/2 (exact real arithmetic).
//! The uniform remainder is separate from outward coefficient uncertainty.
template<class Polynomial, class F>
struct CertifiedPolynomialApproximation {
    Polynomial polynomial; //!< Encloses the coefficients of the exact approximant.
    Bounds<F> domain; //!< Physical interval of validity.
    Error<F> remainder; //!< Uniform analytic approximation error.
};

//! \brief Construct a certified interpolant at the roots of T_(n+1).
//! \details Interval evaluation of the discrete cosine transform encloses
//! every coefficient of the exact interpolant. The normalized nodal product
//! is 2^-n T_(n+1)(t), so the Lagrange remainder is bounded by
//! sup |f^(n+1)/(n+1)!| * ((b-a)/2)^(n+1) * 2^-n.
//! This is an interpolation certificate, not a sampled residual.
//! A singleton domain yields a constant polynomial and zero analytic remainder.
//! Support degrees 0..32 and binary certificate depths 0..8, as for Taylor.
template<CertifiedTaylorOperator OP, class F>
auto certified_chebyshev_interpolation(OP op, const Bounds<F>& domain,
                                        DegreeType approximation_degree, SizeType certificate_depth = 4u)
    -> CertifiedPolynomialApproximation<MultivariateChebyshevPolynomial<Bounds<F>>, F> {
    using namespace PolynomialApproximationDetail;
    using Bound = Bounds<F>;
    using Polynomial = MultivariateChebyshevPolynomial<Bound>;
    check_finite_bounds(domain);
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
    const Bound pi_value = acos(Bound(-1, pr));
    std::vector<Bound> angles, values;
    angles.reserve(count);
    values.reserve(count);
    for (unsigned j = 0u; j < count; ++j) {
        const Bound angle = pi_value * Bound(2u * j + 1u, pr) / Bound(2u * count, pr);
        const Bound value = op(midpoint + radius * cos(angle));
        check_finite_bounds(value);
        angles.push_back(angle);
        values.push_back(value);
    }
    for (unsigned k = 0u; k < count; ++k) {
        Bound coefficient(0, pr);
        for (unsigned j = 0u; j < count; ++j) {
            coefficient += values[j] * (k == 0u ? Bound(1, pr) : cos(Bound(k, pr) * angles[j]));
        }
        coefficient *= Bound(k == 0u ? 1u : 2u, pr) / Bound(count, pr);
        check_finite_bounds(coefficient);
        polynomial.set_coefficient(MultiIndex{static_cast<DegreeType>(k)}, coefficient);
    }

    const DegreeType order = approximation_degree + 1u;
    const F derivative_bound = taylor_derivative_bound(op, domain, order, certificate_depth);
    const Bound remainder = Bound(derivative_bound) * pow(Bound(radius.upper_raw()), Nat(order))
                            * pow(Bound(0.5_x, pr), Nat(approximation_degree));
    check_finite_bounds(remainder);
    return {polynomial, domain, Error<F>(remainder.upper_raw())};
}

//! \brief Approximate an elementary function of a validated polynomial model.
//! \details The entire argument range, including the input error, determines
//! the certificate. Horner arithmetic in the native model accounts for
//! coefficient uncertainty, propagation of the input remainder, rounding and
//! sweeping. Add the separate Lagrange remainder exactly once. No assumptions
//! about the native polynomial basis or storage of coefficients are made.
//! Degree refers to the scalar outer approximation, not the resulting
//! multivariate degree. The input model and its properties are unchanged.
template<CertifiedTaylorOperator OP, class M>
    requires PolynomialModelConstruction<M> && PolynomialModelValidatedRange<M>
        && requires(const M& m, typename M::NumericType c, typename M::ErrorType e) {
            typename M::RawFloatType;
            typename M::ValidatedNumericType;
            { m.create_constant(c) } -> std::same_as<M>;
            { m.create_ball(e) } -> std::same_as<M>;
            { m + m } -> std::same_as<M>;
            { m - m } -> std::same_as<M>;
            { m * m } -> std::same_as<M>;
        }
M validated_taylor_approximation(OP op, const M& argument, const typename M::RawFloatType& centre,
                                DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    using Bound = typename M::ValidatedNumericType;
    using ModelError = typename M::ErrorType;
    using namespace PolynomialApproximationDetail;
    const Bound domain(cast_singleton(argument.range()));
    const auto remainder = certified_taylor_truncation_error(op, domain, centre, approximation_degree, certificate_depth);
    const Series<Bound> series{op, Bound(centre)};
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

} // namespace Ariadne

#endif // ARIADNE_POLYNOMIAL_APPROXIMATION_HPP
