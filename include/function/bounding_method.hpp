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

#include <stdexcept>

#include "function/domain.hpp"

namespace Ariadne {

//! \brief Deterministic per-query bounding strategy, independent of the stored polynomial basis.
enum class BoundingMethod {
    Native,    //!< Legacy compatibility policy, not an explicit mathematical method.
    Bernstein, //!< Use Bernstein control coefficients and optional binary subdivision.
    Combined,  //!< Legacy intersection of the representation's ordinary range and Bernstein.
    CoefficientSum, //!< Constant enclosure plus magnitudes of nonconstant unit-bounded modes.
    Quadratic       //!< Complete monomial squares and bound the remaining modes by magnitudes.
};

namespace BoundingDetail {

//! \brief Reject unsupported methods and depth arguments rather than silently ignoring them.
inline void check(BoundingMethod method, SizeType subdivision_depth) {
    switch (method) {
        case BoundingMethod::Native:
        case BoundingMethod::CoefficientSum:
        case BoundingMethod::Quadratic:
            if (subdivision_depth != 0u) {
                throw std::invalid_argument("This bounding method does not accept a nonzero Bernstein subdivision depth.");
            }
            return;
        case BoundingMethod::Bernstein:
        case BoundingMethod::Combined:
            return;
        default:
            throw std::invalid_argument("Unknown bounding method.");
    }
}

} // namespace BoundingDetail
} // namespace Ariadne

#endif // ARIADNE_BOUNDING_METHOD_HPP
