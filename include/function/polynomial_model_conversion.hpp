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
// The Taylor Interval patch mixins are specialized as multifunctions.
#include "function/taylor_multifunction.hpp"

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

namespace PolynomialModelConversionDetail {

//! \brief Apply a scalar conversion while preserving empty-vector characteristics.
template<class M, class Convert>
auto convert_vector(const Vector<M>& source, Convert convert) {
    const auto prototype = convert(source.zero_element());
    return PolynomialModelConstructionDetail::generate(source.size(), prototype,
        [&](SizeType i) { return convert(source.get(i)); });
}

} // namespace PolynomialModelConversionDetail

//! \brief Convert a vector of normalized monomial models componentwise.
template<class C>
    requires requires(const TaylorModel<ValidatedTag, C>& model) { to_chebyshev_model(model); }
Vector<ChebyshevModel<ValidatedTag, C>> to_chebyshev_model(const Vector<TaylorModel<ValidatedTag, C>>& source) {
    return PolynomialModelConversionDetail::convert_vector(source,
        [](const auto& model) { return to_chebyshev_model(model); });
}

//! \brief Convert a vector of normalized Chebyshev models componentwise.
template<class C>
Vector<TaylorModel<ValidatedTag, C>> to_taylor_model(const Vector<ChebyshevModel<ValidatedTag, C>>& source) {
    return PolynomialModelConversionDetail::convert_vector(source,
        [](const auto& model) { return to_taylor_model(model); });
}

//! \brief Change the basis of a scalar physical patch without changing its DP domain.
//! \details The normalized coordinates are identical, so no rescaling is required.
template<class C>
    requires requires(const TaylorModel<ValidatedTag, C>& model) { to_chebyshev_model(model); }
ScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>
to_chebyshev_patch(const ScaledFunctionPatch<TaylorModel<ValidatedTag, C>>& source) {
    return ScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>(source.domain(), to_chebyshev_model(source.model()));
}

//! \brief Convert a scalar physical patch to monomial representation.
template<class C>
ScaledFunctionPatch<TaylorModel<ValidatedTag, C>>
to_taylor_patch(const ScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>& source) {
    return ScaledFunctionPatch<TaylorModel<ValidatedTag, C>>(source.domain(), to_taylor_model(source.model()));
}

//! \brief Convert all components of a physical patch, retaining its original DP domain.
template<class C>
    requires requires(const TaylorModel<ValidatedTag, C>& model) { to_chebyshev_model(model); }
VectorScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>
to_chebyshev_patch(const VectorScaledFunctionPatch<TaylorModel<ValidatedTag, C>>& source) {
    return VectorScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>(source.domain(), to_chebyshev_model(source.models()));
}

//! \brief Convert a vector physical patch to monomial representation.
template<class C>
VectorScaledFunctionPatch<TaylorModel<ValidatedTag, C>>
to_taylor_patch(const VectorScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>& source) {
    return VectorScaledFunctionPatch<TaylorModel<ValidatedTag, C>>(source.domain(), to_taylor_model(source.models()));
}

} // namespace Ariadne

#endif // ARIADNE_POLYNOMIAL_MODEL_CONVERSION_HPP
