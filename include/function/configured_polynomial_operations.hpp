/***************************************************************************
 *            function/configured_polynomial_operations.hpp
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

/** @file function/configured_polynomial_operations.hpp
 *  @brief Consume independent approximation, representation and bounding choices.
 */

#ifndef ARIADNE_CONFIGURED_POLYNOMIAL_OPERATIONS_HPP
#define ARIADNE_CONFIGURED_POLYNOMIAL_OPERATIONS_HPP

#include "function/polynomial_model_factory.hpp"
#include "function/polynomial_approximation.hpp"

namespace Ariadne {

namespace ConfiguredPolynomialDetail {

//! \brief Identify storage without converting or inspecting numerical coefficients.
template<class C>
    requires requires(const TaylorModel<ValidatedTag, C>& model) { to_chebyshev_model(model); }
constexpr PolynomialBasis basis(const TaylorModel<ValidatedTag, C>&) {
    return PolynomialBasis::Taylor;
}

//! \brief Identify the native tensor Chebyshev representation.
template<class C>
constexpr PolynomialBasis basis(const ChebyshevModel<ValidatedTag, C>&) {
    return PolynomialBasis::Chebyshev;
}

//! \brief A physical scalar patch has the basis of its normalized model.
template<class M>
    requires requires(const M& model) { basis(model); }
constexpr PolynomialBasis basis(const ScaledFunctionPatch<M>& patch) {
    return basis(patch.model());
}

//! \brief A physical vector patch retains the basis even for empty output.
template<class M>
    requires requires(const M& model) { basis(model); }
constexpr PolynomialBasis basis(const VectorScaledFunctionPatch<M>& patch) {
    return basis(patch.models().zero_element());
}

//! \brief Reject inconsistent storage instead of silently converting the model.
template<class M>
    requires requires(const M& model) { basis(model); }
void check_basis(const M& model, const PolynomialModelConfiguration& configuration) {
    if (basis(model) != configuration.polynomial_basis()) {
        throw std::invalid_argument("Configured polynomial operations require the selected stored basis.");
    }
}

template<class M>
concept ConfigurableModel = requires(const M& model, const PolynomialModelConfiguration& configuration) {
    check_basis(model, configuration);
};

} // namespace ConfiguredPolynomialDetail

//! \brief Bound a normalized model or physical patch with the configured method or intersection.
//! \details The approximation choice is irrelevant to a standalone range query.
//! The existing mathematical certificate dispatch owns the subdivision policy.
template<ConfiguredPolynomialDetail::ConfigurableModel M>
auto configured_range(const M& model, const PolynomialModelConfiguration& configuration) {
    ConfiguredPolynomialDetail::check_basis(model, configuration);
    return std::visit([&](const auto& selection) {
        return model.range(selection, configuration.subdivision_depth());
    }, configuration.bounding_selection());
}

//! \brief Bound a specified subbox using the same configuration and coordinate contract.
template<ConfiguredPolynomialDetail::ConfigurableModel M, class D>
auto configured_range(const M& model, const D& subbox, const PolynomialModelConfiguration& configuration) {
    ConfiguredPolynomialDetail::check_basis(model, configuration);
    return std::visit([&](const auto& selection) {
        return model.range(subbox, selection, configuration.subdivision_depth());
    }, configuration.bounding_selection());
}

//! \brief Select a certified unary approximation on the already selected storage basis.
//! \details Delegate to the existing native approximation dispatcher. Degree and
//! certificate depth are independent of the mathematical configuration.
template<class OP, ConfiguredPolynomialDetail::ConfigurableModel M>
    requires requires(OP op, const M& model, ApproximationMethod method, DegreeType requested_degree, SizeType depth,
                      const BoundingSelection& selection) {
        { approximate(op, model, method, requested_degree, depth, selection, 0u) } -> std::same_as<M>;
    }
M approximate(OP op, const M& argument, const PolynomialModelConfiguration& configuration,
              DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    ConfiguredPolynomialDetail::check_basis(argument, configuration);
    return approximate(op, argument, configuration.approximation_method(), approximation_degree,
                       certificate_depth, configuration.bounding_selection(), configuration.subdivision_depth());
}

//! \brief Select a certified integer power or root on the chosen storage basis.
template<class OP, ConfiguredPolynomialDetail::ConfigurableModel M>
    requires requires(OP op, const M& model, Int parameter, ApproximationMethod method, DegreeType requested_degree,
                      SizeType depth, const BoundingSelection& selection) {
        { approximate(op, model, parameter, method, requested_degree, depth, selection, 0u) } -> std::same_as<M>;
    }
M approximate(OP op, const M& argument, Int parameter, const PolynomialModelConfiguration& configuration,
              DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    ConfiguredPolynomialDetail::check_basis(argument, configuration);
    return approximate(op, argument, parameter, configuration.approximation_method(), approximation_degree,
                       certificate_depth, configuration.bounding_selection(), configuration.subdivision_depth());
}

//! \brief Select a certified binary approximation without changing either operand's basis.
template<class OP, ConfiguredPolynomialDetail::ConfigurableModel M>
    requires requires(OP op, const M& left, const M& right, ApproximationMethod method, DegreeType requested_degree,
                      SizeType depth, const BoundingSelection& selection) {
        { approximate(op, left, right, method, requested_degree, depth, selection, 0u) } -> std::same_as<M>;
    }
M approximate(OP op, const M& left, const M& right, const PolynomialModelConfiguration& configuration,
              DegreeType approximation_degree, SizeType certificate_depth = 4u) {
    ConfiguredPolynomialDetail::check_basis(left, configuration);
    ConfiguredPolynomialDetail::check_basis(right, configuration);
    return approximate(op, left, right, configuration.approximation_method(), approximation_degree,
                       certificate_depth, configuration.bounding_selection(), configuration.subdivision_depth());
}

} // namespace Ariadne

#endif // ARIADNE_CONFIGURED_POLYNOMIAL_OPERATIONS_HPP
