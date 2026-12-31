/***************************************************************************
 *            function/polynomial_model_composition.hpp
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

/** @file function/polynomial_model_composition.hpp
 *  @brief Common normalized model composition domain checks.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_COMPOSITION_HPP
#define ARIADNE_POLYNOMIAL_MODEL_COMPOSITION_HPP

#include <stdexcept>
#include <type_traits>

#include "algebra/vector.hpp"
#include "function/bounding_method.hpp"
#include "function/domain.hpp"
#include "numeric/numeric.hpp"

namespace Ariadne {

namespace NormalizedCompositionDetail {

//! \brief Use the selected bounding contract without changing the model representation.
template<class M>
auto composition_argument_range(const M& component, const std::optional<BoundingSelection>& method,
                                SizeType subdivision_depth) {
    if (!method) {
        return component.range();
    }
    if constexpr (requires(const BoundingPolicy& policy) {
                      component.range(BoundingMethod::Bernstein, subdivision_depth);
                      component.range(policy, subdivision_depth);
                  }) {
        return std::visit([&](const auto& selected) {
            return component.range(selected, subdivision_depth);
        },
                          *method);
    } else {
        throw std::invalid_argument("Explicit bounding selection is not supported by this model.");
    }
}

//! \brief Certify physical model arguments before outward affine normalization.
//! \details Compare native enclosure endpoints against the exact DP chart
//! using dyadics, including singleton axes. A valid physical argument need
//! not have a rounded normalized enclosure contained in the unit box.
//! This is the common physical containment obligation, independent of basis.
template<class M>
void check_physical_arguments(const M& outer, const BoxDomainType& domain, const Vector<M>& inner,
                              const std::optional<BoundingSelection>& method, SizeType subdivision_depth) {
    BoundingDetail::check(method, subdivision_depth);
    if (outer.argument_size() != domain.dimension() || inner.size() != domain.dimension() ||
        inner.zero_element().precision() != outer.precision()) {
        throw std::invalid_argument("Physical composition requires matching dimensions and model precisions.");
    }
    const auto source_dimension = inner.zero_element().argument_size();
    for (SizeType i = 0u; i != inner.size(); ++i) {
        const M& component = inner[i];
        if (component.argument_size() != source_dimension || component.precision() != outer.precision()) {
            throw std::invalid_argument("Physical composition requires homogeneous inner models.");
        }
        const auto range = composition_argument_range(component, method, subdivision_depth);
        const typename M::ValidatedNumericType enclosure(cast_singleton(range));
        const auto& axis = domain[i];
        if (!is_finite(axis.lower_bound()) || !is_finite(axis.upper_bound()) ||
            !is_finite(enclosure.lower_raw()) || !is_finite(enclosure.upper_raw()) ||
            enclosure.lower_raw() > enclosure.upper_raw() ||
            Dyadic(enclosure.lower_raw()) < Dyadic(axis.lower_bound()) ||
            Dyadic(enclosure.upper_raw()) > Dyadic(axis.upper_bound())) {
            throw std::invalid_argument("Physical composition requires each inner range to be certified inside its outer axis.");
        }
    }
}

//! \brief Validate the common input once, and borrow a native vector or materialize a sequence.
template<class M, class Arguments>
decltype(auto) checked_arguments(const M& outer, const Arguments& inner,
                                 const std::optional<BoundingSelection>& method, SizeType subdivision_depth) {
    BoundingDetail::check(method, subdivision_depth);
    if (inner.size() != outer.argument_size()) {
        throw std::invalid_argument("Normalized composition requires an argument list of the outer model's dimension.");
    }
    if constexpr (Same<Arguments, Vector<M>>) {
        if (inner.size() == 0u && !(inner.zero_element().precision() == outer.precision())) {
            throw std::invalid_argument("Normalized composition requires matching model precisions.");
        }
    }
    for (SizeType i = 0u; i != inner.size(); ++i) {
        const M& component = inner[i];
        if (component.argument_size() != inner[0].argument_size() || !(component.precision() == outer.precision())) {
            throw std::invalid_argument("Normalized composition requires matching inner dimensions and model precisions.");
        }
        const auto range = composition_argument_range(component, method, subdivision_depth);
        const typename M::ValidatedNumericType enclosure(cast_singleton(range));
        if (!(enclosure.lower_raw() >= -1 && enclosure.upper_raw() <= 1 && enclosure.lower_raw() <= enclosure.upper_raw())) {
            throw std::invalid_argument("Normalized composition requires each inner range to be certified inside [-1,1].");
        }
    }
    if constexpr (Same<Arguments, Vector<M>>) {
        return (inner);
    } else {
        // An empty sequence has no source-domain metadata; use dimension zero.
        if (inner.size() == 0u) {
            return Vector<M>(0u, outer.create_zero());
        }
        // Validate heterogeneous input before building the uniform native vector.
        Vector<M> arguments(inner.size(), inner[0]);
        for (SizeType i = 0u; i != inner.size(); ++i) {
            arguments[i] = inner[i];
        }
        return arguments;
    }
}

//! \brief Componentwise evaluation after the caller has established the common domain precondition.
template<class Outer, class M>
Vector<M> unchecked_vector_compose(const Outer& outer, const Vector<M>& inner) {
    Vector<M> result(outer.size(), inner.zero_element());
    for (SizeType i = 0u; i != result.size(); ++i) {
        result[i] = unchecked_compose(outer[i], inner);
    }
    return result;
}

//! \brief Substitute one coordinate in every component using its native kernel.
//! \details Preserve the source model precision and reduced argument dimension
//! even for empty outputs. Validate the index before subtracting one from the
//! dimension. For empty output, use the scalar substitution on the prototype
//! so the backend's usual argument validation is not bypassed.
template<class M>
Vector<M> vector_partial_evaluate(const Vector<M>& outer, SizeType index, const typename M::NumericType& value) {
    const M& prototype = outer.zero_element();
    if (index >= prototype.argument_size()) {
        throw std::invalid_argument("Vector partial evaluation index out of range.");
    }
    if (outer.size() == 0u) {
        return Vector<M>(0u, partial_evaluate(prototype, index, value));
    }
    Vector<M> result(outer.size(), M::zero(prototype.argument_size() - 1u, prototype.properties()));
    for (SizeType i = 0u; i != result.size(); ++i) {
        result[i] = partial_evaluate(outer[i], index, value);
    }
    return result;
}

//! \brief Insert independent unused variables into every component.
//! \details Delegate mode/index handling to the scalar backend. The typed
//! zero prototype preserves dimensions and precision even with no outputs.
template<class M>
Vector<M> vector_embed(SizeType before, const Vector<M>& models, SizeType after) {
    Vector<M> result(models.size(), embed(before, models.zero_element(), after));
    for (SizeType i = 0u; i != models.size(); ++i) {
        result.set(i, embed(before, models[i], after));
    }
    return result;
}

//! \brief Split every component using the scalar model's native pullback.
//! \details Validate indices and the split part even for zero outputs, and
//! retain the typed prototype's dimension, precision and policy.
template<class M>
Vector<M> vector_split(const Vector<M>& models, SizeType index, SplitPart part) {
    if (index >= models.zero_element().argument_size()) {
        throw std::invalid_argument("Vector split requires a valid coordinate.");
    }
    switch (part) {
        case SplitPart::LOWER:
        case SplitPart::MIDDLE:
        case SplitPart::UPPER:
            break;
        default:
            throw std::invalid_argument("Unknown vector split part.");
    }
    Vector<M> result(models.size(), models.zero_element());
    for (SizeType i = 0u; i != models.size(); ++i) {
        result.set(i, split(models[i], index, part));
    }
    return result;
}

//! \brief Combine native vectors over independent argument spaces.
//! \details Use the common Vector join contract for compatible characteristics.
template<class M>
Vector<M> vector_combine(const Vector<M>& left, const Vector<M>& right) {
    const M left_zero = left.zero_element();
    const M right_zero = right.zero_element();
    if (!(left_zero.precision() == right_zero.precision())) {
        throw std::invalid_argument("Vector combination requires matching model precisions.");
    }
    // The legacy Vector join constructs an Array without characteristics.
    // Two empty operands cannot supply those characteristics from an element.
    if (left.size() == 0u && right.size() == 0u) {
        return vector_embed(0u, left, right_zero.argument_size());
    }
    return join(vector_embed(0u, left, right_zero.argument_size()),
                vector_embed(left_zero.argument_size(), right, 0u));
}

} // namespace NormalizedCompositionDetail

//! \brief Certified vector composition with one common inner-domain check for all outputs.
//! \details Accept native vectors or model sequences. All outer components must have
//! the same argument dimension and precision. Zero-arity input follows the scalar
//! convention. Empty output remains unsupported by this checked interface.
template<class Outer, class Inner>
auto checked_compose_vector(const Outer& outer, const Inner& inner,
                            const std::optional<BoundingSelection>& method = std::nullopt, SizeType subdivision_depth = 0u) {
    using M = std::remove_cvref_t<decltype(outer[0])>;
    static_assert(Same<typename M::Paradigm, ValidatedTag>);
    if (outer.size() == 0u) {
        throw std::invalid_argument("Normalized vector composition requires a nonempty outer model list.");
    }
    const M& prototype = outer[0];
    for (SizeType i = 1u; i != outer.size(); ++i) {
        if (outer[i].argument_size() != prototype.argument_size() || !(outer[i].precision() == prototype.precision())) {
            throw std::invalid_argument("Normalized vector composition requires matching outer dimensions and precisions.");
        }
    }
    const auto& arguments = NormalizedCompositionDetail::checked_arguments(prototype, inner, method, subdivision_depth);
    return NormalizedCompositionDetail::unchecked_vector_compose(outer, arguments);
}

} // namespace Ariadne

#endif // ARIADNE_POLYNOMIAL_MODEL_COMPOSITION_HPP
