/***************************************************************************
 *            function/bounding_method.hpp
 *
 *  Copyright  2008-20  Pieter Collins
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

/*! @file function/bounding_method.hpp
 *  \brief ApproximateTag functions on a is_bounded domain with a sparse representation.
 */

#ifndef ARIADNE_BOUNDING_METHOD_HPP
#define ARIADNE_BOUNDING_METHOD_HPP

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <utility>
#include <variant>
#include <vector>

#include "function/domain.hpp"

namespace Ariadne {

//! \brief Deterministic per-query bounding strategy, independent of the stored polynomial basis.
enum class BoundingMethod {
    Native,    //!< Legacy compatibility policy, not an explicit mathematical method.
    Bernstein, //!< Use Bernstein control coefficients and optional binary subdivision.
    Chebyshev, //!< Constant enclosure plus magnitudes of nonconstant tensor Chebyshev modes.
    Taylor     //!< Complete monomial squares and bound the remaining terms by magnitudes.
};

//! \brief An explicit nonempty selection of mathematical bounding methods.
//! \details Multiple methods denote the intersection of their certificates.
class BoundingPolicy {
    std::vector<BoundingMethod> _methods;

  public:
    //! \brief Select one or more distinct named mathematical methods.
    explicit BoundingPolicy(std::vector<BoundingMethod> methods)
        : _methods(std::move(methods)) {
        if (_methods.empty()) {
            throw std::invalid_argument("A bounding policy requires at least one method.");
        }
        for (auto iter = _methods.begin(); iter != _methods.end(); ++iter) {
            switch (*iter) {
                case BoundingMethod::Taylor:
                case BoundingMethod::Chebyshev:
                case BoundingMethod::Bernstein:
                    break;
                default:
                    throw std::invalid_argument("A bounding policy requires explicit mathematical methods.");
            }
            if (std::find(_methods.begin(), iter, *iter) != iter) {
                throw std::invalid_argument("A bounding policy cannot repeat a method.");
            }
        }
    }

    //! \brief Return the selected methods in evaluation order.
    const std::vector<BoundingMethod>& methods() const { return _methods; }
};

//! \brief Accept a single method or an explicit intersection in certificate consumers.
using BoundingSelection = std::variant<BoundingMethod, BoundingPolicy>;

namespace BoundingDetail {

//! \brief Reject unsupported methods and depth arguments rather than silently ignoring them.
inline void check(BoundingMethod method, SizeType subdivision_depth) {
    switch (method) {
        case BoundingMethod::Native:
        case BoundingMethod::Chebyshev:
        case BoundingMethod::Taylor:
            if (subdivision_depth != 0u) {
                throw std::invalid_argument("This bounding method does not accept a nonzero Bernstein subdivision depth.");
            }
            return;
        case BoundingMethod::Bernstein:
            return;
        default:
            throw std::invalid_argument("Unknown bounding method.");
    }
}

//! \brief Validate a policy even when a consumer has no components to certify.
inline void check(const BoundingPolicy& policy, SizeType subdivision_depth) {
    const auto& methods = policy.methods();
    if (methods.empty()) {
        throw std::invalid_argument("A bounding policy requires at least one method.");
    }
    if (subdivision_depth != 0u &&
        std::find(methods.begin(), methods.end(), BoundingMethod::Bernstein) == methods.end()) {
        throw std::invalid_argument("A bounding policy without Bernstein does not accept a nonzero Bernstein subdivision depth.");
    }
}

//! \brief Validate either form of explicit selection.
inline void check(const BoundingSelection& selection, SizeType subdivision_depth) {
    std::visit([&](const auto& selected) { check(selected, subdivision_depth); }, selection);
}

//! \brief Validate an optional selection; absence requests the ordinary range().
inline void check(const std::optional<BoundingSelection>& selection, SizeType subdivision_depth) {
    if (selection) {
        check(*selection, subdivision_depth);
    } else if (subdivision_depth != 0u) {
        throw std::invalid_argument("The ordinary range does not accept a nonzero Bernstein subdivision depth.");
    }
}

//! \brief Evaluate and intersect independent certificates at their original precision.
//! \details Only Bernstein receives subdivision depth. Intersect vector boxes
//! componentwise; scalar and vector dispatch share this reduction.
template<class Evaluate>
auto evaluate_policy(const BoundingPolicy& policy, SizeType subdivision_depth, Evaluate&& evaluate) {
    const auto& methods = policy.methods();
    check(policy, subdivision_depth);
    const auto certificate = [&](BoundingMethod method) {
        return evaluate(method, method == BoundingMethod::Bernstein ? subdivision_depth : 0u);
    };
    auto result = certificate(methods.front());
    for (SizeType i = 1u; i < methods.size(); ++i) {
        const auto next = certificate(methods[i]);
        if constexpr (requires { result.dimension(); result[0u]; }) {
            for (SizeType j = 0u; j < result.dimension(); ++j) {
                result[j] = refinement(result[j], next[j]);
            }
        } else {
            result = refinement(result, next);
        }
    }
    return result;
}

} // namespace BoundingDetail
} // namespace Ariadne

#endif // ARIADNE_BOUNDING_METHOD_HPP
