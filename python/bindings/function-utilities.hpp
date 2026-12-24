/***************************************************************************
 *            function-utilities.hpp
 *
 *  Ariadne-layer Python binding utilities.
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Function. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file function-utilities.hpp
 *  @brief Python binding declarations and utilities for function types.
 */

#ifndef ARIADNE_PYTHON_ARIADNE_UTILITIES_HPP
#define ARIADNE_PYTHON_ARIADNE_UTILITIES_HPP

#include <stdexcept>

#include "algebra/multi_index.hpp"
#include "function/declarations.hpp"
#include "geometry/declarations.hpp"

#include "algebra-utilities.hpp"

namespace Ariadne {
namespace PhysicalTaylorPythonDetail {

//! \brief Expose native normalized coefficients and zero lifecycle on physical scalar patches.
//! \details Coefficients are returned by value. Explicit replacement edits the
//! represented polynomial, rather than approximating the previous function;
//! the uniform remainder is not changed. Validate shape and precision before
//! accessing or mutating the expansion.
template<class Patch>
void bind_coefficient_lifecycle(pybind11::class_<Patch>& cls) {
    using C = typename Patch::CoefficientType;
    cls.def("__getitem__", [](const Patch& patch, const MultiIndex& index) -> C {
        if (index.size() != patch.argument_size()) {
            throw std::invalid_argument("Physical Taylor coefficient index has the wrong dimension.");
        }
        return patch[index];
    });
    cls.def("__setitem__", [](Patch& patch, const MultiIndex& index, const C& coefficient) {
        if (index.size() != patch.argument_size()) {
            throw std::invalid_argument("Physical Taylor coefficient index has the wrong dimension.");
        }
        if (!(coefficient.precision() == patch.precision())) {
            throw std::invalid_argument("Physical Taylor coefficient requires matching precision.");
        }
        patch.expansion().set(index, coefficient);
    });
    cls.def("create_zero", [](const Patch& patch) {
        return Patch(patch.domain(), patch.model().create_zero());
    }, "Create an independent zero patch with the same physical domain and properties.");
    cls.def("clear", [](Patch& patch) {
        patch.model().clear();
    }, "Replace the polynomial and remainder with zero, preserving domain and properties.");
}

} // namespace PhysicalTaylorPythonDetail
} // namespace Ariadne

#endif /* ARIADNE_PYTHON_ARIADNE_UTILITIES_HPP */
