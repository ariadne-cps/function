/***************************************************************************
 *            function/polynomial_model_conversion.hpp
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

/** @file function/polynomial_model_conversion.hpp
 *  @brief Certified changes of normalized polynomial model representation.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_CONVERSION_HPP
#define ARIADNE_POLYNOMIAL_MODEL_CONVERSION_HPP

#include "function/chebyshev_model.hpp"
#include "function/taylor_model.hpp"

namespace Ariadne {

//! \brief Convert a validated monomial model to tensor Chebyshev modes.
//! \details The Algebra conversion encloses the transformed coefficients
//! at their original precision. The uniform remainder and policy are
//! transferred separately; changing basis does not spend a sweeping budget.
//! Interval coefficient correlations need not survive the change of basis.
template<class C>
    requires (Same<C, Bounds<typename TaylorModel<ValidatedTag, C>::RawFloatType>> ||
              Same<C, UpperInterval<typename TaylorModel<ValidatedTag, C>::RawFloatType>>)
ChebyshevModel<ValidatedTag, C> to_chebyshev_model(const TaylorModel<ValidatedTag, C>& source) {
    Expansion<MultiIndex, C> expansion(source.argument_size(), source.precision());
    for (auto iter = source.expansion().begin(); iter != source.expansion().end(); ++iter) {
        expansion.append(iter->index(), C(iter->coefficient()));
    }
    const MultivariatePolynomial<C> monomial(expansion);
    auto converted = MultivariateChebyshevPolynomial<C>::from_monomial(monomial);
    return ChebyshevModel<ValidatedTag, C>(std::move(converted), source.error(), source.properties());
}

//! \brief Convert a validated tensor Chebyshev model to monomial coefficients.
//! \details Preserve the coefficient family, precision and uniform remainder.
//! Use a trivial policy during import because the ordinary Taylor constructor
//! performs cleanup and sweeping. Restore the original policy for future
//! arithmetic, not for this representation-only transformation.
template<class C>
TaylorModel<ValidatedTag, C> to_taylor_model(const ChebyshevModel<ValidatedTag, C>& source) {
    using F = typename ChebyshevModel<ValidatedTag, C>::RawFloatType;
    const auto converted = source.polynomial().to_monomial();
    Expansion<MultiIndex, C> expansion(source.argument_size(), source.precision());
    for (auto iter = converted.expansion().begin(); iter != converted.expansion().end(); ++iter) {
        expansion.append(iter->index(), C(iter->coefficient()));
    }
    TaylorModel<ValidatedTag, C> result(expansion, source.error(), TrivialSweeper<F>(source.precision()));
    result.set_properties(source.properties());
    return result;
}

} // namespace Ariadne

#endif // ARIADNE_POLYNOMIAL_MODEL_CONVERSION_HPP
