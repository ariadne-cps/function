/***************************************************************************
 *            taylor_interval_submodule.cpp
 *
 *  Copyright 2026 Luca Geretti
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

/** @file taylor_interval_submodule.cpp
 *  @brief Native physical Interval Taylor patch bindings.
 */

#include <vector>

#include <pybind11/stl.h>

#include "algebra/polynomial.hpp"
#include "algebra/polynomial.tpl.hpp"
#include "function/taylor_function.hpp"
#include "function/taylor_multifunction.hpp"
#include "pybind11.hpp"

#include "function-utilities.hpp"

namespace Ariadne {
namespace {

//! \brief Keep native Interval values at the Python boundary.
//! \details Algebra has no registered Vector<UpperInterval> at this pin.
//! Only the container is adapted; neither endpoints nor precision change.
template<class I>
I physical_interval_python_result(const I& enclosure) {
    static_assert(AnInterval<I>);
    return enclosure;
}

template<class I>
std::vector<I> physical_interval_python_result(const Vector<I>& enclosure) {
    static_assert(AnInterval<I>);
    std::vector<I> components;
    components.reserve(enclosure.size());
    for (SizeType component_index = 0u; component_index != enclosure.size(); ++component_index) {
        components.push_back(enclosure[component_index]);
    }
    return components;
}

//! \brief Bind checked Bounds-input and native Interval-input evaluation.
template<class Patch>
void bind_physical_interval_evaluation(pybind11::module& module, pybind11::class_<Patch>& cls) {
    using M = typename Patch::ModelType;
    using B = typename M::ValidatedNumericType;
    using I = typename M::NumericType;
    const auto evaluate_bounds = [](const Patch& patch, const Vector<B>& physical_point) {
        for (SizeType coordinate_index = 0u; coordinate_index != physical_point.size(); ++coordinate_index) {
            if (!(physical_point[coordinate_index].precision() == patch.precision())) {
                throw std::invalid_argument("Physical Interval evaluation requires matching precision.");
            }
        }
        return physical_interval_python_result(evaluate(patch, physical_point));
    };
    const auto evaluate_intervals = [](const Patch& patch, const std::vector<I>& physical_point) {
        for (const auto& coordinate_interval: physical_point) {
            if (!(coordinate_interval.precision() == patch.precision())) {
                throw std::invalid_argument("Physical Interval evaluation requires matching precision.");
            }
        }
        Vector<I> native_point(physical_point.size(), I(0u, patch.precision()));
        for (SizeType coordinate_index = 0u; coordinate_index != physical_point.size(); ++coordinate_index) {
            native_point[coordinate_index] = physical_point[coordinate_index];
        }
        return physical_interval_python_result(evaluate(patch, native_point));
    };
    cls.def("__call__", evaluate_bounds, pybind11::arg("point"),
            "Evaluate on a contained Bounds point box, returning native intervals.");
    module.def("evaluate", evaluate_bounds, pybind11::arg("model"), pybind11::arg("point"));
    cls.def("evaluate_native", evaluate_intervals, pybind11::arg("point"),
            "Evaluate on a sequence of native intervals at matching precision.");
}

//! \brief Register the concrete set-valued patches without a single-valued base.
template<class M>
void export_physical_interval_patch_pair(pybind11::module& module, const char* scalar_name, const char* vector_name) {
    using S = ScaledFunctionPatch<M>;
    using V = VectorScaledFunctionPatch<M>;
    using E = typename M::ErrorType;
    auto scalar_class = pybind11::class_<S>(module, scalar_name);
    scalar_class.def(pybind11::init<const S&>())
        .def("domain", &S::domain)
        .def("precision", &S::precision)
        .def("argument_size", &S::argument_size)
        .def("degree", &S::degree)
        .def("number_of_nonzeros", &S::number_of_nonzeros)
        .def("model", [](const S& patch) -> M { return patch.model(); })
        .def("error", [](const S& patch) -> E { return patch.error(); })
        .def("set_error", &S::set_error);
    PhysicalTaylorPythonDetail::bind_scalar_constructors<S>(scalar_class);
    PhysicalTaylorPythonDetail::bind_scalar_factories<S>(scalar_class);
    PhysicalTaylorPythonDetail::bind_coefficient_lifecycle(scalar_class);
    PhysicalTaylorPythonDetail::bind_simplification_lifecycle(scalar_class);
    PhysicalTaylorPythonDetail::bind_physical_scalar_arithmetic<S>(scalar_class);
    PhysicalTaylorPythonDetail::bind_physical_scalar_elementary<S>(module, scalar_class);
    PhysicalTaylorPythonDetail::bind_physical_norm_and_codomain(module, scalar_class);
    PhysicalTaylorPythonDetail::bind_physical_ranges(scalar_class);
    bind_physical_interval_evaluation(module, scalar_class);
    PhysicalTaylorPythonDetail::bind_physical_calculus(module, scalar_class);
    PhysicalTaylorPythonDetail::bind_physical_scalar_differential<S>(module);
    module.def("restriction", [](const S& patch, const BoxDomainType& subbox) {
        return restriction(patch, subbox);
    });

    auto vector_class = pybind11::class_<V>(module, vector_name);
    vector_class.def(pybind11::init<const V&>())
        .def("domain", &V::domain)
        .def("precision", &V::precision)
        .def("argument_size", &V::argument_size)
        .def("result_size", &V::result_size)
        .def("__len__", &V::result_size);
    PhysicalTaylorPythonDetail::bind_vector_constructors<V, S>(vector_class);
    PhysicalTaylorPythonDetail::bind_vector_factories<V>(vector_class);
    PhysicalTaylorPythonDetail::bind_physical_vector_components<V, S>(vector_class);
    PhysicalTaylorPythonDetail::bind_physical_vector_arithmetic<V>(vector_class);
    PhysicalTaylorPythonDetail::bind_physical_linear_image(vector_class);
    PhysicalTaylorPythonDetail::bind_physical_norm_and_codomain(module, vector_class);
    PhysicalTaylorPythonDetail::bind_physical_ranges(vector_class, [](const typename V::RangeType& enclosure) {
        std::vector<typename S::RangeType> components;
        components.reserve(enclosure.dimension());
        for (SizeType component_index = 0u; component_index != enclosure.dimension(); ++component_index) {
            components.push_back(enclosure[component_index]);
        }
        return components;
    });
    PhysicalTaylorPythonDetail::bind_simplification_lifecycle(vector_class);
    bind_physical_interval_evaluation(module, vector_class);
    PhysicalTaylorPythonDetail::bind_physical_calculus(module, vector_class);
    PhysicalTaylorPythonDetail::bind_physical_vector_differential<V>(module);
    PhysicalTaylorPythonDetail::bind_physical_partition_operations<M>(module);
    PhysicalTaylorPythonDetail::bind_physical_join_combine<S, V>(module);
    PhysicalTaylorPythonDetail::bind_checked_physical_composition<S, V>(module);
    PhysicalTaylorPythonDetail::bind_checked_physical_composition<V, V>(module);
    PhysicalTaylorPythonDetail::bind_physical_relation_predicates<S>(module);
    PhysicalTaylorPythonDetail::bind_physical_relation_predicates<V, true>(module);
    PhysicalTaylorPythonDetail::bind_common_function_refinement<S>(module);
    PhysicalTaylorPythonDetail::bind_common_function_refinement<V, true>(module);
    module.def("embed", [](const V& patch, const BoxDomainType& after) {
        return embed(patch, after);
    });
}

} // namespace

//! \brief Export native DP and MP Interval patches after normalized model registration.
void export_physical_interval_patches(pybind11::module& module) {
    export_physical_interval_patch_pair<ValidatedIntervalTaylorModelDP>(
        module, "ValidatedScalarMultivariateIntervalTaylorFunctionModelDP",
        "ValidatedVectorMultivariateIntervalTaylorFunctionModelDP");
    export_physical_interval_patch_pair<ValidatedIntervalTaylorModelMP>(
        module, "ValidatedScalarMultivariateIntervalTaylorFunctionModelMP",
        "ValidatedVectorMultivariateIntervalTaylorFunctionModelMP");
}

} // namespace Ariadne
