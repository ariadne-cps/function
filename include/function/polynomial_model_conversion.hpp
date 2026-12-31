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

#include "function/bernstein_model.hpp"
#include "function/chebyshev_model.hpp"
#include "function/taylor_model.hpp"
// The Taylor Interval patch mixins are specialized as multifunctions.
#include "function/taylor_multifunction.hpp"

namespace Ariadne {

namespace PolynomialModelConversionDetail {

//! \brief Import centered monomials without spending the original sweep budget.
template<class C>
TaylorModel<ValidatedTag, C> taylor_from_monomial(const MultivariatePolynomial<C>& polynomial,
                                                  const typename TaylorModel<ValidatedTag, C>::ErrorType& error,
                                                  const typename TaylorModel<ValidatedTag, C>::PropertiesType& properties) {
    using F = typename TaylorModel<ValidatedTag, C>::RawFloatType;
    Expansion<MultiIndex, C> expansion(polynomial.argument_size(), error.precision());
    for (auto iter = polynomial.expansion().begin(); iter != polynomial.expansion().end(); ++iter) {
        expansion.append(iter->index(), C(iter->coefficient()));
    }
    TaylorModel<ValidatedTag, C> result(expansion, error, TrivialSweeper<F>(error.precision()));
    result.set_properties(properties);
    return result;
}

} // namespace PolynomialModelConversionDetail

//! \brief Convert a validated monomial model to tensor Chebyshev modes.
//! \details The Algebra conversion encloses the transformed coefficients
//! at their original precision. The uniform remainder and policy are
//! transferred separately; changing basis does not spend a sweeping budget.
//! Interval coefficient correlations need not survive the change of basis.
template<class C>
    requires(Same<C, Bounds<typename TaylorModel<ValidatedTag, C>::RawFloatType>> ||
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
    return PolynomialModelConversionDetail::taylor_from_monomial(
        source.polynomial().to_monomial(), source.error(), source.properties());
}

//! \brief Convert a validated Taylor model to native Bernstein controls.
//! \details The Function chart stays [-1,1]^n; only the internal
//! representation uses [0,1]^n. Preserve coefficient family, precision,
//! remainder and future arithmetic policy. No automatic sweep is applied.
template<class C>
    requires requires(const TaylorModel<ValidatedTag, C>& model) { to_chebyshev_model(model); }
BernsteinModel<ValidatedTag, C> to_bernstein_model(const TaylorModel<ValidatedTag, C>& source) {
    Expansion<MultiIndex, C> expansion(source.argument_size(), source.precision());
    for (auto iter = source.expansion().begin(); iter != source.expansion().end(); ++iter) {
        expansion.append(iter->index(), C(iter->coefficient()));
    }
    return BernsteinModel<ValidatedTag, C>(
        BernsteinModelDetail::from_centered_monomial(MultivariatePolynomial<C>(expansion)),
        source.error(), source.properties());
}

//! \brief Convert Chebyshev modes to native Bernstein controls.
//! \details The temporary monomials are validated Algebra coefficients,
//! not an intermediate swept Taylor model.
template<class C>
BernsteinModel<ValidatedTag, C> to_bernstein_model(const ChebyshevModel<ValidatedTag, C>& source) {
    return BernsteinModel<ValidatedTag, C>(
        BernsteinModelDetail::from_centered_monomial(source.polynomial().to_monomial()),
        source.error(), source.properties());
}

//! \brief Convert native Bernstein controls to a centered Taylor model.
template<class C>
TaylorModel<ValidatedTag, C> to_taylor_model(const BernsteinModel<ValidatedTag, C>& source) {
    return PolynomialModelConversionDetail::taylor_from_monomial(
        BernsteinModelDetail::centered_monomial(source.polynomial()), source.error(), source.properties());
}

//! \brief Convert native Bernstein controls to centered Chebyshev modes.
//! \details Coefficient enclosures can widen under basis conversion; the
//! original uniform remainder is transferred separately and exactly once.
template<class C>
ChebyshevModel<ValidatedTag, C> to_chebyshev_model(const BernsteinModel<ValidatedTag, C>& source) {
    auto converted = MultivariateChebyshevPolynomial<C>::from_monomial(
        BernsteinModelDetail::centered_monomial(source.polynomial()));
    return ChebyshevModel<ValidatedTag, C>(std::move(converted), source.error(), source.properties());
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

//! \brief Convert normalized Taylor models componentwise, preserving empty-vector characteristics.
template<class C>
    requires requires(const TaylorModel<ValidatedTag, C>& model) { to_bernstein_model(model); }
Vector<BernsteinModel<ValidatedTag, C>> to_bernstein_model(const Vector<TaylorModel<ValidatedTag, C>>& source) {
    return PolynomialModelConversionDetail::convert_vector(source,
                                                           [](const auto& model) { return to_bernstein_model(model); });
}

//! \brief Convert normalized Chebyshev models componentwise, preserving empty-vector characteristics.
template<class C>
Vector<BernsteinModel<ValidatedTag, C>> to_bernstein_model(const Vector<ChebyshevModel<ValidatedTag, C>>& source) {
    return PolynomialModelConversionDetail::convert_vector(source,
                                                           [](const auto& model) { return to_bernstein_model(model); });
}

//! \brief Convert normalized Bernstein models componentwise, preserving empty-vector characteristics.
template<class C>
Vector<TaylorModel<ValidatedTag, C>> to_taylor_model(const Vector<BernsteinModel<ValidatedTag, C>>& source) {
    return PolynomialModelConversionDetail::convert_vector(source,
                                                           [](const auto& model) { return to_taylor_model(model); });
}

//! \brief Convert normalized Bernstein models componentwise, preserving empty-vector characteristics.
template<class C>
Vector<ChebyshevModel<ValidatedTag, C>> to_chebyshev_model(const Vector<BernsteinModel<ValidatedTag, C>>& source) {
    return PolynomialModelConversionDetail::convert_vector(source,
                                                           [](const auto& model) { return to_chebyshev_model(model); });
}

//! \brief Convert a scalar physical Taylor patch to Bernstein, retaining its DP domain.
template<class C>
    requires requires(const TaylorModel<ValidatedTag, C>& model) { to_bernstein_model(model); }
ScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>
    to_bernstein_patch(const ScaledFunctionPatch<TaylorModel<ValidatedTag, C>>& source) {
    return ScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>(source.domain(), to_bernstein_model(source.model()));
}

//! \brief Convert a vector physical Taylor patch to Bernstein, retaining its DP domain.
template<class C>
    requires requires(const TaylorModel<ValidatedTag, C>& model) { to_bernstein_model(model); }
VectorScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>
    to_bernstein_patch(const VectorScaledFunctionPatch<TaylorModel<ValidatedTag, C>>& source) {
    return VectorScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>(source.domain(), to_bernstein_model(source.models()));
}

//! \brief Convert a scalar physical Chebyshev patch to Bernstein, retaining its DP domain.
template<class C>
ScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>
    to_bernstein_patch(const ScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>& source) {
    return ScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>(source.domain(), to_bernstein_model(source.model()));
}

//! \brief Convert a vector physical Chebyshev patch to Bernstein, retaining its DP domain.
template<class C>
VectorScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>
    to_bernstein_patch(const VectorScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>& source) {
    return VectorScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>(source.domain(), to_bernstein_model(source.models()));
}

//! \brief Convert a scalar physical Bernstein patch to Taylor, retaining its DP domain.
template<class C>
ScaledFunctionPatch<TaylorModel<ValidatedTag, C>>
    to_taylor_patch(const ScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>& source) {
    return ScaledFunctionPatch<TaylorModel<ValidatedTag, C>>(source.domain(), to_taylor_model(source.model()));
}

//! \brief Convert a vector physical Bernstein patch to Taylor, retaining its DP domain.
template<class C>
VectorScaledFunctionPatch<TaylorModel<ValidatedTag, C>>
    to_taylor_patch(const VectorScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>& source) {
    return VectorScaledFunctionPatch<TaylorModel<ValidatedTag, C>>(source.domain(), to_taylor_model(source.models()));
}

//! \brief Convert a scalar physical Bernstein patch to Chebyshev, retaining its DP domain.
template<class C>
ScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>
    to_chebyshev_patch(const ScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>& source) {
    return ScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>(source.domain(), to_chebyshev_model(source.model()));
}

//! \brief Convert a vector physical Bernstein patch to Chebyshev, retaining its DP domain.
template<class C>
VectorScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>
    to_chebyshev_patch(const VectorScaledFunctionPatch<BernsteinModel<ValidatedTag, C>>& source) {
    return VectorScaledFunctionPatch<ChebyshevModel<ValidatedTag, C>>(source.domain(), to_chebyshev_model(source.models()));
}

} // namespace Ariadne

#endif // ARIADNE_POLYNOMIAL_MODEL_CONVERSION_HPP
