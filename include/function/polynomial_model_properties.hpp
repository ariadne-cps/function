/***************************************************************************
 *            function/polynomial_model_properties.hpp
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

/** @file function/polynomial_model_properties.hpp
 *  @brief Shared construction properties of normalized polynomial models.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_PROPERTIES_HPP
#define ARIADNE_POLYNOMIAL_MODEL_PROPERTIES_HPP

#include <limits>

#include "algebra/sweeper.hpp"
#include "algebra/vector.hpp"

namespace Ariadne {

//! \brief Legacy compatibility comparison of sweeper construction characteristics.
//! \details This is not semantic equality of policies or equality of their
//! precision. Consumers must check working precision separately.
template<class PR>
Bool operator==(const Sweeper<PR>&, const Sweeper<PR>&) { return true; }

namespace PolynomialModelPropertiesDetail {

//! \brief Return the existing series tolerance hint independently of the model basis.
//! \details Preserve the legacy DP epsilon fallback at native working precision.
//! A sweeping budget or degree cap is not an analytic approximation tolerance.
template<class F>
F tolerance(const Sweeper<F>& properties) {
    const auto hint = properties.series_threshold_hint();
    return hint ? *hint : F(cast_exact(std::numeric_limits<double>::epsilon()), properties.precision());
}

} // namespace PolynomialModelPropertiesDetail

namespace PolynomialModelConstructionDetail {

//! \brief Construct a homogeneous vector, retaining prototype metadata for empty outputs.
template<class M, class Generator>
Vector<M> generate(SizeType count, const M& prototype, Generator generator) {
    Vector<M> result(count, prototype);
    for (SizeType i = 0u; i != count; ++i) {
        result[i] = generator(i);
    }
    return result;
}

} // namespace PolynomialModelConstructionDetail

} // namespace Ariadne

#endif // ARIADNE_POLYNOMIAL_MODEL_PROPERTIES_HPP
