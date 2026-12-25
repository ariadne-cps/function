/***************************************************************************
 *            function/polynomial_model_calculus.hpp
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

/** @file function/polynomial_model_calculus.hpp
 *  @brief Common exact-polynomial precondition for validated model calculus.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_CALCULUS_HPP
#define ARIADNE_POLYNOMIAL_MODEL_CALCULUS_HPP

#include <stdexcept>

#include "numeric/numeric.hpp"

namespace Ariadne::PolynomialModelCalculusDetail {

//! \brief Require an exact finite polynomial before certifying its derivative.
//! \details A uniform value enclosure, even with zero uniform remainder but
//! uncertain coefficients, is not a derivative enclosure for arbitrary
//! represented functions. Inspect native coefficients without changing precision.
template<class M, class Expansion>
void require_exact_polynomial(const M& model, const Expansion& coefficients) {
    using RawFloatType = typename M::RawFloatType;
    using CoefficientType = typename M::CoefficientType;
    using ValidatedNumericType = typename M::ValidatedNumericType;
    if (model.error().raw() != RawFloatType(0u, model.precision())) {
        throw std::invalid_argument("Checked derivative requires zero uniform remainder.");
    }
    for (auto iter = coefficients.begin(); iter != coefficients.end(); ++iter) {
        const CoefficientType coefficient(iter->coefficient());
        if constexpr (Same<CoefficientType, RawFloatType>) {
            if (!is_finite(coefficient)) {
                throw std::invalid_argument("Checked derivative requires finite singleton coefficients.");
            }
        } else {
            const ValidatedNumericType enclosure = [&]() -> ValidatedNumericType {
                if constexpr (Same<CoefficientType, ValidatedNumericType>) {
                    return coefficient;
                } else {
                    return cast_singleton(coefficient);
                }
            }();
            if (!is_finite(enclosure.lower_raw()) || enclosure.lower_raw() != enclosure.upper_raw()) {
                throw std::invalid_argument("Checked derivative requires finite singleton coefficients.");
            }
        }
    }
}

} // namespace Ariadne::PolynomialModelCalculusDetail

#endif // ARIADNE_POLYNOMIAL_MODEL_CALCULUS_HPP
