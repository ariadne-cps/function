/***************************************************************************
 *            function/polynomial_model_order.hpp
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

/** @file function/polynomial_model_order.hpp
 *  @brief Common validated pointwise order operations on normalized models.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_ORDER_HPP
#define ARIADNE_POLYNOMIAL_MODEL_ORDER_HPP

#include <array>

#include "function/polynomial_model_relations.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne::PolynomialModelOrderDetail {

//! \brief Coefficients of the legacy even polynomial approximating |t| on [-1,1].
//! \details The exact binary64 values define the polynomial; its certificate
//! is checked independently by bounding p(t*t)-t on [0,1] with Bernstein
//! control coefficients and binary subdivision. Evenness covers [-1,0].
inline const std::array<ExactDouble, 7>& absolute_unit_coefficients() {
    static const std::array<ExactDouble, 7> coefficients = {
        0.0112167620474_pr, 5.6963263292747541_pr, -31.744583789655049_pr,
        100.43002481377681_pr, -162.01366698662306_pr, 127.45243493284417_pr,
        -38.829743345344667_pr};
    return coefficients;
}

//! \brief Certified uniform error of the even unit-interval approximant.
inline ExactDouble absolute_unit_error() { return 0.035_pr; }

//! \brief Enclose a scalar Bounds image in the model's numeric interface.
template<class M>
typename M::NumericType native_scalar(const typename M::ValidatedNumericType& value) {
    using X = typename M::NumericType;
    if constexpr (Same<X, typename M::ValidatedNumericType>) {
        return value;
    } else {
        return X(make_interval(value));
    }
}

//! \brief Enclose pointwise absolute value, retaining exact signed branches.
//! \details The existing even approximation is composed using the native
//! model arithmetic. Its analytic error is added once before rescaling.
//! A nonrepresentable reciprocal scale uses a certified scalar image.
template<class M>
M absolute(const M& x) {
    using F = typename M::RawFloatType;
    using B = typename M::ValidatedNumericType;
    using E = typename M::ErrorType;
    const auto range = x.range();
    if (definitely(range.lower_bound() >= 0)) {
        return x;
    }
    if (definitely(range.upper_bound() <= 0)) {
        return -x;
    }
    const auto pr = x.precision();
    const F scale = mag(range).raw();
    const B reciprocal = rec(B(scale));
    // The reciprocal of a positive scale can overflow only towards +infinity.
    if (!is_finite(reciprocal.upper_raw())) {
        const B scalar_range(cast_singleton(range));
        return x.create_constant(native_scalar<M>(abs(scalar_range)));
    }
    const auto& coefficients = absolute_unit_coefficients();
    const auto coefficient = [&](SizeType k) {
        return native_scalar<M>(B(Dyadic(coefficients[k]), pr));
    };
    const M square = sqr(x / native_scalar<M>(B(scale)));
    M result = x.create_constant(coefficient(coefficients.size() - 1u));
    for (SizeType k = coefficients.size() - 1u; k != 0u; --k) {
        result = square * result + coefficient(k - 1u);
    }
    result.set_error(result.error() + E(F(Dyadic(absolute_unit_error()), up, pr)));
    return result * native_scalar<M>(B(scale));
}

//! \brief Enclose pointwise minimum or maximum with certified branch selection.
template<class OP, class M>
    requires(Same<OP, Min> || Same<OP, Max>)
M select(OP, const M& x, const M& y) {
    PolynomialModelRelationsDetail::check_compatible(x, y);
    const auto xr = x.range();
    const auto yr = y.range();
    if constexpr (Same<OP, Min>) {
        if (definitely(xr.upper_bound() <= yr.lower_bound())) {
            return x;
        }
        if (definitely(yr.upper_bound() <= xr.lower_bound())) {
            return y;
        }
        return hlf((x + y) - absolute(x - y));
    } else {
        if (definitely(xr.lower_bound() >= yr.upper_bound())) {
            return x;
        }
        if (definitely(yr.lower_bound() >= xr.upper_bound())) {
            return y;
        }
        return hlf((x + y) + absolute(x - y));
    }
}

} // namespace Ariadne::PolynomialModelOrderDetail

#endif // ARIADNE_POLYNOMIAL_MODEL_ORDER_HPP
