/***************************************************************************
 *            function/polynomial_model_factory.hpp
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

/** @file function/polynomial_model_factory.hpp
 *  @brief Select the stored validated polynomial basis at a construction boundary.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_FACTORY_HPP
#define ARIADNE_POLYNOMIAL_MODEL_FACTORY_HPP

#include <type_traits>
#include <utility>
#include "function/polynomial_model_configuration.hpp"
#include "function/polynomial_model_conversion.hpp"
#include "function/bernstein_model.hpp"

namespace Ariadne {

//! \brief Construct concrete validated models with a runtime choice of storage basis.
//! \details The coefficient family and arithmetic precision are supplied separately.
//! Dispatch once into a typed consumer, which can run a complete algorithm in the
//! chosen algebra. The consumer must return a common result type (or void).
//! This does not introduce a new single-valued interface for interval multifunctors.
//! Exact constructors have no approximation or bounding operation to select.
template<class C>
    requires (Same<C, Bounds<typename TaylorModel<ValidatedTag, C>::RawFloatType>> ||
              Same<C, UpperInterval<typename TaylorModel<ValidatedTag, C>::RawFloatType>>)
class ConfiguredPolynomialModelFactory {
    using Taylor = TaylorModel<ValidatedTag, C>;
    using Chebyshev = ChebyshevModel<ValidatedTag, C>;
    using Bernstein = BernsteinModel<ValidatedTag, C>;

  public:
    using PropertiesType = typename Taylor::PropertiesType;
    using PrecisionType = typename Taylor::PrecisionType;

    //! \brief Combine independent mathematical configuration with the existing numeric policy.
    ConfiguredPolynomialModelFactory(PolynomialModelConfiguration configuration, PropertiesType properties)
        : _configuration(std::move(configuration)), _properties(std::move(properties)) {}

    //! \brief Return the mathematical choices to be used by the typed consumer.
    const PolynomialModelConfiguration& configuration() const { return _configuration; }
    //! \brief Return the original numeric policy.
    PropertiesType properties() const { return _properties; }
    //! \brief Return the actual working precision.
    PrecisionType precision() const { return _properties.precision(); }

    //! \brief Dispatch one typed construction or algorithm, not each numerical operation.
    template<class Consumer>
    decltype(auto) dispatch(Consumer&& consume) const {
        switch (_configuration.polynomial_basis()) {
            case PolynomialBasis::Taylor:
                return std::forward<Consumer>(consume)(std::type_identity<Taylor>{});
            case PolynomialBasis::Chebyshev:
                return std::forward<Consumer>(consume)(std::type_identity<Chebyshev>{});
            case PolynomialBasis::Bernstein:
                return std::forward<Consumer>(consume)(std::type_identity<Bernstein>{});
            default:
                throw std::invalid_argument("Unavailable polynomial model basis.");
        }
    }

    //! \brief Construct a zero normalized model and pass it to the typed consumer.
    template<class Consumer>
    decltype(auto) create_zero_model(SizeType dimension, Consumer&& consume) const {
        return dispatch([&](auto tag) -> decltype(auto) {
            using M = typename decltype(tag)::type;
            return std::forward<Consumer>(consume)(M::zero(dimension, _properties));
        });
    }

    //! \brief Construct a zero physical scalar patch on the given DP domain.
    template<class Consumer>
    decltype(auto) create_zero(const BoxDomainType& domain, Consumer&& consume) const {
        return dispatch([&](auto tag) -> decltype(auto) {
            using M = typename decltype(tag)::type;
            return std::forward<Consumer>(consume)(ScaledFunctionPatch<M>::zero(domain, _properties));
        });
    }

    //! \brief Construct a physical coordinate in the selected stored basis.
    template<class Consumer>
    decltype(auto) create_coordinate(const BoxDomainType& domain, SizeType index, Consumer&& consume) const {
        return dispatch([&](auto tag) -> decltype(auto) {
            using M = typename decltype(tag)::type;
            return std::forward<Consumer>(consume)(ScaledFunctionPatch<M>::coordinate(domain, index, _properties));
        });
    }

    //! \brief Construct a physical vector identity in the selected stored basis.
    template<class Consumer>
    decltype(auto) create_identity(const BoxDomainType& domain, Consumer&& consume) const {
        return dispatch([&](auto tag) -> decltype(auto) {
            using M = typename decltype(tag)::type;
            return std::forward<Consumer>(consume)(VectorScaledFunctionPatch<M>::identity(domain, _properties));
        });
    }

    //! \brief Construct vector zeros, retaining domain and precision for an empty output.
    template<class Consumer>
    decltype(auto) create_zeros(SizeType output_dimension, const BoxDomainType& domain, Consumer&& consume) const {
        return dispatch([&](auto tag) -> decltype(auto) {
            using M = typename decltype(tag)::type;
            return std::forward<Consumer>(consume)(VectorScaledFunctionPatch<M>(output_dimension, domain, _properties));
        });
    }

  private:
    PolynomialModelConfiguration _configuration;
    PropertiesType _properties;
};

} // namespace Ariadne

#endif // ARIADNE_POLYNOMIAL_MODEL_FACTORY_HPP
