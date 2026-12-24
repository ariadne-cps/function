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

//! \brief Share native scalar and vector simplification and remainder lifecycle.
//! \details Explicit DP sweeping is one-off; setting properties changes the
//! stored policy. MP properties remain inaccessible until Algebra binds them.
template<class Patch>
void bind_simplification_lifecycle(pybind11::class_<Patch>& cls) {
    cls.def("simplify", [](Patch& patch) -> Patch& { return patch.simplify(); },
            pybind11::return_value_policy::reference_internal,
            "Simplify using the stored policy and preserve the represented enclosure.");
    cls.def("clobber", &Patch::clobber,
            "Discard the uniform remainder explicitly; this does not preserve the original enclosure.");
    if constexpr (Same<typename Patch::PrecisionType, DoublePrecision>) {
        using Properties = typename Patch::PropertiesType;
        cls.def("properties", &Patch::properties);
        cls.def("set_properties", &Patch::set_properties, pybind11::arg("properties"));
        cls.def("simplify", [](Patch& patch, const Properties& properties) -> Patch& {
            return patch.simplify(properties);
        }, pybind11::arg("properties"), pybind11::return_value_policy::reference_internal,
           "Simplify once using the supplied policy, without replacing the stored policy.");
    }
}

//! \brief Expose the native outer enclosure of the common-function intersection.
//! \details Validate compatibility before native refinement, including empty
//! vectors. The result need not be a subset of both inputs.
template<class Patch, bool IsVector = false>
void bind_common_function_refinement(pybind11::module& module) {
    module.def("refinement", [](const Patch& first, const Patch& second) {
        if (!(first.domain() == second.domain())) {
            throw std::invalid_argument("Physical Taylor refinement requires matching domains.");
        }
        if (!(first.precision() == second.precision())) {
            throw std::invalid_argument("Physical Taylor refinement requires matching precision.");
        }
        if constexpr (IsVector) {
            if (first.result_size() != second.result_size()) {
                throw std::invalid_argument("Physical Taylor refinement requires matching result dimensions.");
            }
        }
        return refinement(first, second);
    }, pybind11::arg("first"), pybind11::arg("second"),
       "Enclose every common function; not necessarily a subset of both inputs. "
       "Certified incompatibility may raise an exception.");
}

//! \brief Construct physical scalar patches without changing the native model.
//! \details The model uses normalized coordinates; the exact physical domain
//! must have the same dimension. Precision-only construction uses a trivial
//! sweeper; DP also accepts the existing native sweeper type.
template<class Patch>
void bind_scalar_constructors(pybind11::class_<Patch>& cls) {
    using M = typename Patch::ModelType;
    using D = typename Patch::DomainType;
    using PR = typename Patch::PrecisionType;
    using Raw = typename M::RawFloatType;
    cls.def(pybind11::init([](const D& domain, const M& model) {
        if (domain.dimension() != model.argument_size()) {
            throw std::invalid_argument("Physical Taylor construction requires matching domain and model dimensions.");
        }
        return Patch(domain, model);
    }), pybind11::arg("domain"), pybind11::arg("model"));
    cls.def(pybind11::init([](const D& domain, PR precision) {
        return Patch(domain, TrivialSweeper<Raw>(precision));
    }), pybind11::arg("domain"), pybind11::arg("precision"));
    if constexpr (Same<PR, DoublePrecision>) {
        using Properties = typename Patch::PropertiesType;
        cls.def(pybind11::init<const D&, Properties>(),
                pybind11::arg("domain"), pybind11::arg("sweeper"));
    }
}

//! \brief Construct zero and replicated vector patches, retaining characteristics
//! even when the result dimension is zero.
template<class Patch, class Scalar>
void bind_vector_constructors(pybind11::class_<Patch>& cls) {
    using M = typename Patch::ModelType;
    using D = typename Patch::DomainType;
    using PR = typename Patch::PrecisionType;
    using Raw = typename M::RawFloatType;
    cls.def(pybind11::init([](SizeType output_count, const D& domain, PR precision) {
        return Patch(output_count, domain, TrivialSweeper<Raw>(precision));
    }), pybind11::arg("result_size"), pybind11::arg("domain"), pybind11::arg("precision"));
    if constexpr (Same<PR, DoublePrecision>) {
        using Properties = typename Patch::PropertiesType;
        cls.def(pybind11::init<SizeType, const D&, Properties>(),
                pybind11::arg("result_size"), pybind11::arg("domain"), pybind11::arg("sweeper"));
    }
    cls.def(pybind11::init<SizeType, const Scalar&>(),
            pybind11::arg("result_size"), pybind11::arg("component"));
}

} // namespace PhysicalTaylorPythonDetail
} // namespace Ariadne

#endif /* ARIADNE_PYTHON_ARIADNE_UTILITIES_HPP */
