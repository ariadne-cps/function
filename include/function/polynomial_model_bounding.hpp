/***************************************************************************
 *            function/polynomial_model_bounding.hpp
 *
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

/** @file function/polynomial_model_bounding.hpp
 *  @brief Common certified Taylor, Chebyshev and Bernstein enclosures of a normalized polynomial.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_BOUNDING_HPP
#define ARIADNE_POLYNOMIAL_MODEL_BOUNDING_HPP

#include <type_traits>

#include "algebra/bernstein_polynomial.hpp"
#include "algebra/chebyshev_polynomial.hpp"
#include "algebra/polynomial.hpp"
#include "function/bounding_method.hpp"
#include "function/domain.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne {

namespace BernsteinModelDetail {

//! \brief Pull a unit-chart control tensor back to centered monomials.
//! \details All transformations use the original validated coefficient type.
template<class C>
MultivariatePolynomial<C> centered_monomial(const MultivariateBernsteinPolynomial<C>& polynomial) {
    const auto pr = polynomial.precision();
    const auto dimension = polynomial.argument_size();
    const auto monomial = polynomial.to_monomial();
    if (dimension == 0u) {
        return monomial;
    }
    using Monomial = MultivariatePolynomial<C>;
    const C half(0.5_x, pr);
    Vector<Monomial> coordinates(dimension, Monomial::constant(dimension, C(0u, pr)));
    for (SizeType axis = 0u; axis != dimension; ++axis) {
        coordinates.set(axis, Monomial::coordinate(dimension, axis, C(0u, pr)) * half + half);
    }
    return compose(monomial, coordinates);
}

//! \brief Transform centered monomials to unit-chart Bernstein controls.
//! \details Substitute s = 2*u - 1; no model sweeping or remainder manipulation.
template<class C>
MultivariateBernsteinPolynomial<C> from_centered_monomial(const MultivariatePolynomial<C>& centered) {
    const auto pr = centered.zero_coefficient().precision();
    const auto dimension = centered.argument_size();
    using Monomial = MultivariatePolynomial<C>;
    using Representation = MultivariateBernsteinPolynomial<C>;
    if (dimension == 0u) {
        return Representation::from_monomial(centered);
    }
    const C chart_scale(2u, pr);
    const C chart_offset(-1, pr);
    Vector<Monomial> coordinates(dimension, Monomial::constant(dimension, C(0u, pr)));
    for (SizeType axis = 0u; axis != dimension; ++axis) {
        coordinates.set(axis, Monomial::coordinate(dimension, axis, C(0u, pr)) * chart_scale + chart_offset);
    }
    return Representation::from_monomial(compose(centered, coordinates));
}

} // namespace BernsteinModelDetail

} // namespace Ariadne

namespace Ariadne::BoundingDetail {

//! \brief Enclose a validated native range in the exact DP domain type.
//! \details Only this domain-facing boundary converts MP endpoints to DP;
//! the model, its coefficients and its native range retain their precision.
template<class F>
IntervalDomainType model_codomain(const Interval<UpperBound<F>>& range) {
    if constexpr (Same<F, FloatDP>) {
        return cast_exact_interval(range);
    } else {
        return cast_exact_interval(Interval<FloatDPUpperBound>(
            FloatDP(range.lower_bound().raw(), down, dp),
            FloatDP(range.upper_bound().raw(), up, dp)));
    }
}

//! \brief Bound the radius about a constant for unit-bounded tensor basis modes.
//! \details Include the uncertainty of the constant coefficient as well as
//! the magnitudes of all other modes and the separate uniform remainder.
//! Preserve the legacy approximate-model radius, which is not a certificate.
template<class M, class E>
typename M::NormType model_radius(const M& model, const E& coefficients) {
    using C = typename M::CoefficientType;
    using F = typename M::RawFloatType;
    using N = typename M::NormType;
    N result(0u, model.precision());
    for (auto iter = coefficients.begin(); iter != coefficients.end(); ++iter) {
        const C coefficient(iter->coefficient());
        if (iter->index().degree() != 0u) {
            result += mag(coefficient);
        } else if constexpr (Same<typename M::Paradigm, ValidatedTag> && not Same<C, F>) {
            using B = typename M::ValidatedNumericType;
            const B enclosure = [&]() -> B {
                if constexpr (Same<C, B>) {
                    return coefficient;
                } else {
                    return cast_singleton(coefficient);
                }
            }();
            result += N(UpperBound<F>(enclosure.error().raw()));
        }
    }
    if constexpr (Same<typename M::Paradigm, ValidatedTag>) {
        result += N(UpperBound<F>(model.error().raw()));
    } else {
        result += model.error();
    }
    return result;
}

//! \brief Constant enclosure plus the sum of magnitudes of tensor Chebyshev modes.
//! \details The supplied expansion is in the Chebyshev basis on [-1,1]^n.
//! Keep native coefficient arithmetic and add the uniform remainder once.
template<class C, class E, class F>
UpperInterval<F> chebyshev_range(const E& expansion, const Error<F>& error) {
    using B = Bounds<F>;
    const auto pr = error.precision();
    C constant(0u, pr);
    PositiveUpperBound<F> radius(0u, pr);
    for (auto iter = expansion.begin(); iter != expansion.end(); ++iter) {
        const C coefficient(iter->coefficient());
        if (iter->index().degree() == 0u) {
            constant = coefficient;
        } else {
            radius += mag(coefficient);
        }
    }
    const B polynomial_range = [&]() -> B {
        if constexpr (Same<C, UpperInterval<F>>) {
            return cast_singleton(constant + C(-radius.raw(), radius.raw(), pr));
        } else {
            return B(constant) + B(-radius.raw(), radius.raw());
        }
    }();
    return make_interval(polynomial_range + B(-error.raw(), error.raw()));
}

//! \brief Certify a monomial expansion using the Chebyshev coefficient-sum method.
//! \details Reuse Algebra's tensor basis conversion. Bounds and directed-
//! interval coefficients retain their native arithmetic; exact raw coefficients
//! are lifted to Bounds before conversion to account for rounding. The
//! model's separate error is added only by chebyshev_range.
template<class C, class E, class F>
UpperInterval<F> chebyshev_range_from_monomials(const E& expansion, const Error<F>& error) {
    using X = std::conditional_t<Same<C, F>, Bounds<F>, C>;
    const auto pr = error.precision();
    Expansion<MultiIndex, X> enclosed(expansion.argument_size(), pr);
    for (auto iter = expansion.begin(); iter != expansion.end(); ++iter) {
        enclosed.append(iter->index(), X(C(iter->coefficient())));
    }
    const MultivariatePolynomial<X> monomial(enclosed);
    const auto converted = MultivariateChebyshevPolynomial<X>::from_monomial(monomial);
    return chebyshev_range<X>(converted.expansion(), error);
}

//! \brief Complete independent monomial squares, bound remaining terms by magnitudes.
//! \details The existing Taylor algorithm, shared with other bases after a
//! certified monomial conversion. Coefficient uncertainty is retained.
template<class C, class E, class F>
UpperInterval<F> taylor_range(const E& expansion, const Error<F>& error) {
    using R = UpperInterval<F>;
    using N = PositiveUpperBound<F>;
    const auto pr = error.precision();
    const SizeType dimension = expansion.argument_size();
    const C zero(pr);
    C constant(zero);
    Array<C> linear_terms(dimension, zero);
    Array<C> quadratic_terms(dimension, zero);
    N err(pr);
    for (auto iter = expansion.begin(); iter != expansion.end(); ++iter) {
        if (iter->index().degree() == 0u) {
            constant = iter->coefficient();
        } else if (iter->index().degree() == 1u) {
            SizeType j = 0u;
            while (iter->index()[j] == 0u) {
                ++j;
            }
            linear_terms[j] = iter->coefficient();
        } else if (iter->index().degree() == 2u) {
            SizeType j = 0u;
            while (iter->index()[j] == 0u) {
                ++j;
            }
            if (iter->index()[j] == 2u) {
                quadratic_terms[j] = iter->coefficient();
            } else {
                err += mag(iter->coefficient());
            }
        } else {
            err += mag(iter->coefficient());
        }
    }
    err += N(UpperBound<F>(error.raw()));
    R result(-err, +err);
    result = result + constant;
    const R unit(-1, 1, pr);
    for (SizeType j = 0u; j != dimension; ++j) {
        const C& a = quadratic_terms[j];
        const C& b = linear_terms[j];
        if (same(a, zero) && same(b, zero)) {
            continue;
        }
        const R symmetric = abs(a) * unit + abs(b) * unit;
        if (!same(a, zero)) {
            const R completed = a * sqr(unit + b / a / 2) - sqr(b) / a / 4;
            // Keep the symmetric enclosure first, including if completed is NaN.
            result += refinement(symmetric, completed);
        } else {
            result += symmetric;
        }
    }
    return result;
}

//! \brief Validate a subbox and identify the complete normalized domain.
template<class F>
Bool check_subbox(const Box<Interval<F>>& subbox, SizeType dimension) {
    ARIADNE_PRECONDITION(subbox.dimension() == dimension);
    Bool full = true;
    for (SizeType i = 0u; i != dimension; ++i) {
        const auto& axis = subbox[i];
        ARIADNE_PRECONDITION(-1 <= axis.lower_bound() && axis.lower_bound() <= axis.upper_bound() && axis.upper_bound() <= 1);
        full = full && axis.lower_bound() == -1 && axis.upper_bound() == 1;
    }
    return full;
}

//! \brief Bound a native Bernstein tensor by its control hull and optional subdivision.
//! \details Both native validated coefficient families retain their arithmetic.
//! Convert only scalar range endpoints to Bounds for intersection and union;
//! the uniform error is added once, after all recursive subdivision.
template<class C, class F>
UpperInterval<F> bernstein_control_range(const MultivariateBernsteinPolynomial<C>& bernstein,
                                         const Error<F>& error, SizeType subdivision_depth) {
    using B = Bounds<F>;
    using Representation = MultivariateBernsteinPolynomial<C>;
    const auto dimension = bernstein.argument_size();
    const C midpoint(0.5_x, error.precision());
    const auto enclose = [&](const auto& recurse, const Representation& representation,
                             SizeType remaining, SizeType first_axis) -> B {
        const B parent_range = [&]() -> B {
            if constexpr (Same<C, B>) {
                return representation.range();
            } else {
                return cast_singleton(representation.range());
            }
        }();
        if (remaining == 0u) {
            return parent_range;
        }
        SizeType axis_index = first_axis;
        for (SizeType visited = 0u; visited != dimension; ++visited) {
            if (representation.degree(axis_index) != 0u) {
                const auto children = representation.subdivide(axis_index, midpoint);
                const SizeType next_axis = (axis_index + 1u) % dimension;
                const B left_range = recurse(recurse, children.first, remaining - 1u, next_axis);
                const B right_range = recurse(recurse, children.second, remaining - 1u, next_axis);
                return refinement(parent_range, coarsening(left_range, right_range));
            }
            axis_index = (axis_index + 1u) % dimension;
        }
        return parent_range;
    };
    return make_interval(enclose(enclose, bernstein, subdivision_depth, 0u) + B(-error, +error));
}

//! \brief Enclose a temporary outward-rounded monomial expansion on a subbox.
//! \details The stored model basis and policy are not changed. The single
//! uniform remainder is added after all conversions and subdivisions.
template<class F>
UpperInterval<F> bernstein_range(const Expansion<MultiIndex, Bounds<F>>& centered_expansion,
                                 const Box<Interval<F>>& subbox, const Error<F>& error,
                                 SizeType subdivision_depth) {
    using BoundCoefficient = Bounds<F>;
    using MonomialPolynomial = MultivariatePolynomial<BoundCoefficient>;
    using BernsteinRepresentation = MultivariateBernsteinPolynomial<BoundCoefficient>;
    const auto pr = centered_expansion.zero_coefficient().precision();
    const SizeType dimension = centered_expansion.argument_size();
    const BoundCoefficient zero_value(0u, pr);
    static_cast<void>(check_subbox(subbox, dimension));
    const BoundCoefficient remainder(-error, +error);
    if (dimension == 0u) {
        BoundCoefficient value = zero_value;
        for (auto term: centered_expansion) {
            value += BoundCoefficient(term.coefficient());
        }
        value += remainder;
        return make_interval(value);
    }
    const MonomialPolynomial centered(centered_expansion);
    Vector<MonomialPolynomial> coordinates(dimension, MonomialPolynomial::constant(dimension, zero_value));
    for (SizeType i = 0u; i < dimension; ++i) {
        const auto& axis = subbox[i];
        // Enclose the exact endpoints at the model precision, even if the
        // supplied MP endpoints have a different precision.
        const BoundCoefficient lower_coefficient(BoundCoefficient(axis.lower_bound()), pr);
        if (axis.lower_bound() == axis.upper_bound()) {
            coordinates[i] = MonomialPolynomial::constant(dimension, lower_coefficient);
        } else {
            const BoundCoefficient upper_coefficient(BoundCoefficient(axis.upper_bound()), pr);
            coordinates[i] = (upper_coefficient - lower_coefficient) * MonomialPolynomial::coordinate(dimension, i, zero_value) + lower_coefficient;
        }
    }
    // Both coordinate and basis transforms use outward-rounded Bounds.
    // The remainder is not a polynomial coefficient and is added once.
    const auto unit = compose(centered, coordinates);
    const auto bernstein = BernsteinRepresentation::from_monomial(unit);
    return bernstein_control_range(bernstein, error, subdivision_depth);
}

} // namespace Ariadne::BoundingDetail

#endif // ARIADNE_POLYNOMIAL_MODEL_BOUNDING_HPP
