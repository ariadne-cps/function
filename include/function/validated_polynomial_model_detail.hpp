/***************************************************************************
 *            function/validated_polynomial_model_detail.hpp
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

/** @file function/validated_polynomial_model_detail.hpp
 *  @brief Common native coefficient boundaries and normalized model validation.
 */
#ifndef ARIADNE_VALIDATED_POLYNOMIAL_MODEL_DETAIL_HPP
#define ARIADNE_VALIDATED_POLYNOMIAL_MODEL_DETAIL_HPP

#include <stdexcept>

#include "algebra/vector.hpp"
#include "interval/interval.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne::ValidatedPolynomialModelDetail {

//! \brief Validate and lift the two native validated coefficient families.
//! \details Bounds at the scalar interface and directed Interval in storage
//! share the same outward endpoints. No polynomial conversion is involved.
template<class C, class F>
struct NativeCoefficient {
    using B = Bounds<F>;
    using PR = typename F::PrecisionType;

    //! \brief Enclose a scalar in the original coefficient family.
    static C native(const B& value) {
        if constexpr (Same<C, B>) {
            return value;
        } else {
            return make_interval(value);
        }
    }

    //! \brief Expose the native coefficient endpoints as scalar Bounds.
    static B bounds(const C& value) {
        if constexpr (Same<C, B>) {
            return value;
        } else {
            return cast_singleton(value);
        }
    }

    //! \brief Reject nonfinite, unordered or incompatible scalar enclosures.
    static void check_value(const B& value, PR pr, const char* message) {
        if (!(value.precision() == pr) ||
            !is_finite(value.lower_raw()) || !is_finite(value.upper_raw()) ||
            !(value.lower_raw() <= value.upper_raw())) {
            throw std::invalid_argument(message);
        }
    }

    //! \brief Check both native endpoints before the scalar boundary conversion.
    static void check_coefficient(const C& value, PR pr, const char* endpoint_message, const char* value_message) {
        if constexpr (not Same<C, B>) {
            if (!(value.lower_bound().precision() == pr) ||
                !(value.upper_bound().precision() == pr)) {
                throw std::invalid_argument(endpoint_message);
            }
        }
        check_value(bounds(value), pr, value_message);
    }

    //! \brief Validate a normalized argument, retaining empty-vector characteristics.
    static void check_point(const Vector<B>& point, SizeType dimension, PR pr, bool check_domain,
                            const char* shape_message, const char* value_message, const char* domain_message) {
        if (point.size() != dimension || !(point.zero_element().precision() == pr)) {
            throw std::invalid_argument(shape_message);
        }
        for (SizeType i = 0u; i != point.size(); ++i) {
            check_value(point[i], pr, value_message);
            if (check_domain && (point[i].lower_raw() < -1 || point[i].upper_raw() > 1)) {
                throw std::invalid_argument(domain_message);
            }
        }
    }

    //! \brief Validate the separate nonnegative uniform remainder.
    static void check_error(const Error<F>& error, PR pr, const char* message) {
        if (!(error.precision() == pr) || !is_finite(error.raw()) ||
            !(error.raw() >= F(0, pr))) {
            throw std::invalid_argument(message);
        }
    }
};

//! \brief Uniform product remainder for two validated polynomial enclosures.
//! \details For f=p+r and g=q+s, bound p*s+q*r+r*s using certified
//! polynomial sup norms and independent uniform error bounds. Coefficient
//! arithmetic and its outward rounding remain in the native polynomial.
template<class E, class N>
E product_error(const E& left_error, const N& left_norm, const E& right_error, const N& right_norm) {
    return left_error * right_norm + right_error * left_norm + left_error * right_error;
}

} // namespace Ariadne::ValidatedPolynomialModelDetail

#endif // ARIADNE_VALIDATED_POLYNOMIAL_MODEL_DETAIL_HPP
