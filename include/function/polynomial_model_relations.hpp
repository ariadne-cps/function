/***************************************************************************
 *            function/polynomial_model_relations.hpp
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

/** @file function/polynomial_model_relations.hpp
 *  @brief Common sufficient certificates for normalized validated model relations.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_RELATIONS_HPP
#define ARIADNE_POLYNOMIAL_MODEL_RELATIONS_HPP

#include <stdexcept>

#include "algebra/multi_index.hpp"
#include "interval/interval.hpp"
#include "numeric/numeric.hpp"
#include "utility/exceptions.hpp"

namespace Ariadne {

/** @brief Exception reporting intersection. */
class IntersectionException : public std::runtime_error {
  public:
    /** @brief Construct a \c IntersectionException from what. */
    IntersectionException(const StringType& what) : std::runtime_error(what) {}
};

} // namespace Ariadne

namespace Ariadne::PolynomialModelRelationsDetail {

//! \brief Require a common normalized domain and native working precision.
template<class M>
void check_compatible(const M& x, const M& y) {
    if (x.argument_size() != y.argument_size() || !(x.precision() == y.precision())) {
        throw std::invalid_argument("Model relations require matching dimension and precision.");
    }
}

//! \brief Prove containment by bounding the distance to the target polynomial.
//! \details The difference includes the entire source remainder. Coefficient
//! uncertainty and any arithmetic/sweeping errors are bounded conservatively.
template<class M>
Bool proves_refines(const M& x, const M& y) {
    check_compatible(x, y);
    if (same(x, y)) {
        return true;
    }
    M target = y;
    target.set_error(typename M::ErrorType(0u, y.precision()));
    return (target - x).norm().raw() <= y.error().raw();
}

//! \brief Prove that the two models can represent a common function.
//! \details Bound the polynomial difference, excluding the two original
//! remainders, and compare with a downward-rounded sum of their radii.
//! This is sufficient even with uncertain coefficients; it is not necessary.
//! Arithmetic/sweeping errors in the difference remain part of the bound.
template<class M>
Bool proves_consistent(const M& x, const M& y) {
    check_compatible(x, y);
    if (same(x, y)) {
        return true;
    }
    using B = typename M::ValidatedNumericType;
    using E = typename M::ErrorType;
    if (x.degree() == 0u && y.degree() == 0u) {
        // Prove existence with inward endpoints, not overlapping outward
        // range enclosures (which may overlap only due to rounding).
        const auto index = MultiIndex::zero(x.argument_size());
        using C = typename M::CoefficientType;
        using F = typename M::RawFloatType;
        const auto coefficient_bounds = [](const C& coefficient) -> B {
            if constexpr (Same<C, B> || Same<C, F>) {
                return B(coefficient);
            } else {
                return cast_singleton(coefficient);
            }
        };
        const B first = coefficient_bounds(x[index]);
        const B second = coefficient_bounds(y[index]);
        const auto lower_first = sub(up, first.lower_raw(), x.error().raw());
        const auto upper_first = add(down, first.upper_raw(), x.error().raw());
        const auto lower_second = sub(up, second.lower_raw(), y.error().raw());
        const auto upper_second = add(down, second.upper_raw(), y.error().raw());
        return max(lower_first, lower_second) <= min(upper_first, upper_second);
    }
    M first = x;
    M second = y;
    first.set_error(E(0u, x.precision()));
    second.set_error(E(0u, y.precision()));
    return (first - second).norm().raw() <= add(down, x.error().raw(), y.error().raw());
}

//! \brief Enclose every common function; do not claim an exact intersection.
//! \details Inconsistency must be established by a certified witness or
//! disjoint residual enclosures. Retain the base polynomial uncertainty
//! and intersect only the residual enclosure with its original error ball.
template<class M>
M common_refinement(const M& x, const M& y) {
    check_compatible(x, y);
    using B = typename M::ValidatedNumericType;
    using X = typename M::NumericType;
    if (x.degree() == 0u && y.degree() == 0u) {
        // The scalar range already certifies every point of a constant model.
        const B first(cast_singleton(x.range()));
        const B second(cast_singleton(y.range()));
        if (inconsistent(first, second)) {
            throw IntersectionException("refinement: incompatible model enclosures.");
        }
        if (same(x, y)) {
            return x;
        }
        return x.create_constant(X(refinement(first, second)));
    }
    if (inconsistent(x, y)) {
        throw IntersectionException("refinement: incompatible model enclosures.");
    }
    if (same(x, y)) {
        return x;
    }
    if (proves_refines(x, y)) {
        return x;
    }
    if (proves_refines(y, x)) {
        return y;
    }
    const bool choose_first = x.error().raw() <= y.error().raw();
    const M& base = choose_first ? x : y;
    const M& other = choose_first ? y : x;
    const B ball(-base.error(), +base.error());
    M polynomial = base;
    polynomial.set_error(typename M::ErrorType(0u, base.precision()));
    const B residual(cast_singleton((other - polynomial).range()));
    if (inconsistent(ball, residual)) {
        throw IntersectionException("refinement: disjoint certified residual enclosures.");
    }
    const B common = refinement(ball, residual);
    if (same(common, ball)) {
        return base;
    }
    return polynomial + X(common);
}

} // namespace Ariadne::PolynomialModelRelationsDetail

#endif // ARIADNE_POLYNOMIAL_MODEL_RELATIONS_HPP
