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

#include "function/polynomial_approximation.hpp"
#include "function/polynomial_model_factory.hpp"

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

//! \brief Identify the native tensor Bernstein control representation.
template<class C>
constexpr PolynomialBasis basis(const BernsteinModel<ValidatedTag, C>&) {
    return PolynomialBasis::Bernstein;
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
    },
                      configuration.bounding_selection());
}

//! \brief Bound a specified subbox using the same configuration and coordinate contract.
template<ConfiguredPolynomialDetail::ConfigurableModel M, class D>
auto configured_range(const M& model, const D& subbox, const PolynomialModelConfiguration& configuration) {
    ConfiguredPolynomialDetail::check_basis(model, configuration);
    return std::visit([&](const auto& selection) {
        return model.range(subbox, selection, configuration.subdivision_depth());
    },
                      configuration.bounding_selection());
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

//! \brief Compose normalized models using the configured inner-domain certificate.
//! \details The approximation choice is irrelevant to polynomial substitution.
//! Do not fall back to ordinary range checks in the selected backend.
template<ConfiguredPolynomialDetail::ConfigurableModel M>
    requires requires(const M& outer, const Vector<M>& inner, const BoundingSelection& selection) {
        { outer.checked_compose(inner, selection, 0u) } -> std::same_as<M>;
    }
M configured_compose(const M& outer, const Vector<M>& inner, const PolynomialModelConfiguration& configuration) {
    ConfiguredPolynomialDetail::check_basis(outer, configuration);
    return outer.checked_compose(inner, configuration.bounding_selection(), configuration.subdivision_depth());
}

//! \brief Compose normalized vector outputs with one common inner-domain certificate.
//! \details A native empty vector carries the outer prototype, unlike an untyped
//! empty sequence. Validate that prototype before returning a native empty result.
template<ConfiguredPolynomialDetail::ConfigurableModel M>
    requires requires(const M& outer, const Vector<M>& inner, const BoundingSelection& selection) {
        { outer.checked_compose(inner, selection, 0u) } -> std::same_as<M>;
    }
Vector<M> configured_compose(const Vector<M>& outer, const Vector<M>& inner,
                             const PolynomialModelConfiguration& configuration) {
    ConfiguredPolynomialDetail::check_basis(outer.zero_element(), configuration);
    if (outer.size() == 0u) {
        const auto prototype = outer.zero_element();
        // For a native vector, checked_arguments validates and returns inner.
        // Use the original reference directly; no temporary selection can escape.
        NormalizedCompositionDetail::checked_arguments(
            prototype, inner, configuration.bounding_selection(), configuration.subdivision_depth());
        return NormalizedCompositionDetail::unchecked_vector_compose(outer, inner);
    }
    return checked_compose_vector(outer, inner, configuration.bounding_selection(), configuration.subdivision_depth());
}

//! \brief Compose a physical scalar patch after certified normalization.
//! \details Normalize once in the native arithmetic and use the explicit
//! bounding selection on the normalized inner models. An insufficient
//! enclosure rejects composition, even if the true inner image is admissible.
template<ConfiguredPolynomialDetail::ConfigurableModel M>
ScaledFunctionPatch<M> configured_compose(const ScaledFunctionPatch<M>& outer, const VectorScaledFunctionPatch<M>& inner,
                                          const PolynomialModelConfiguration& configuration) {
    ConfiguredPolynomialDetail::check_basis(outer, configuration);
    const auto arguments = ScaledFunctionPatchDetail::normalize_model_arguments(
        outer.model(), outer.domain(), inner.models());
    return ScaledFunctionPatch<M>(inner.domain(), configured_compose(outer.model(), arguments, configuration));
}

//! \brief Compose physical vector outputs using the same normalized certificate.
template<ConfiguredPolynomialDetail::ConfigurableModel M>
VectorScaledFunctionPatch<M> configured_compose(const VectorScaledFunctionPatch<M>& outer, const VectorScaledFunctionPatch<M>& inner,
                                                const PolynomialModelConfiguration& configuration) {
    ConfiguredPolynomialDetail::check_basis(outer, configuration);
    const auto arguments = ScaledFunctionPatchDetail::normalize_model_arguments(
        outer.models().zero_element(), outer.domain(), inner.models());
    return VectorScaledFunctionPatch<M>(inner.domain(), configured_compose(outer.models(), arguments, configuration));
}

} // namespace Ariadne

#endif // ARIADNE_CONFIGURED_POLYNOMIAL_OPERATIONS_HPP
