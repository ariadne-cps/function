/***************************************************************************
 *            physical_model_bindings.hpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Function. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file physical_model_bindings.hpp
 *  @brief Common Python bindings for bounds-valued physical polynomial patches.
 */

#ifndef ARIADNE_PYTHON_PHYSICAL_MODEL_BINDINGS_HPP
#define ARIADNE_PYTHON_PHYSICAL_MODEL_BINDINGS_HPP

#include <pybind11/stl.h>

#include "function/scaled_function_patch.hpp"
#include "pybind11.hpp"
#include "function-utilities.hpp"

namespace Ariadne::PhysicalModelPythonDetail {

//! \brief Export ordinary bounds-valued physical scalar and vector polynomial patches.
//! \details Share the binding implementation across stored bases and coefficient
//! representations with a Bounds-valued numerical contract.
template<class M>
void export_bounds_valued_patch_pair(pybind11::module& module, const char* scalar_name, const char* vector_name) {
    using P = VectorScaledFunctionPatch<M>;
    using S = ScaledFunctionPatch<M>;
    using Raw = typename M::RawFloatType;
    using X = typename M::ValidatedNumericType;
    using PR = typename M::PrecisionType;
    using E = typename S::ErrorType;
    using Properties = typename S::PropertiesType;
    auto scalar_class = pybind11::class_<S>(module, scalar_name);
    scalar_class
        .def(pybind11::init<const S&>())
        .def(pybind11::init([](const BoxDomainType& domain, const EffectiveScalarMultivariateFunction& function, PR precision) {
                 return S(domain, function, TrivialSweeper<Raw>(precision));
             }),
             pybind11::arg("domain"), pybind11::arg("function"), pybind11::arg("precision"))
        .def(pybind11::init<const BoxDomainType&, const EffectiveScalarMultivariateFunction&, Properties>(),
             pybind11::arg("domain"), pybind11::arg("function"), pybind11::arg("sweeper"))
        .def("domain", &S::domain)
        .def("precision", &S::precision)
        .def("argument_size", &S::argument_size)
        .def("degree", &S::degree)
        .def("model", [](const S& f) -> M { return f.model(); })
        .def("error", [](const S& f) -> E { return f.error(); })
        .def("set_error", &S::set_error)
        .def("__call__", [](const S& f, const Vector<X>& point) { return f(point); });
    if constexpr (requires(const S& patch) { patch.number_of_nonzeros(); }) {
        scalar_class.def("number_of_nonzeros", &S::number_of_nonzeros);
    } else {
        // Dense Bernstein controls are not sparse nonzero modes.
        scalar_class.def("number_of_controls", [](const S& patch) {
            return patch.model().number_of_terms();
        }, "Dense Bernstein control tensor cardinality, including zero controls.");
    }
    PhysicalTaylorPythonDetail::bind_native_scalar_arithmetic<S>(scalar_class);
    PhysicalTaylorPythonDetail::bind_physical_ranges(scalar_class);
    PhysicalTaylorPythonDetail::bind_physical_calculus(module, scalar_class);
    PhysicalTaylorPythonDetail::bind_scalar_constructors<S>(scalar_class);
    PhysicalTaylorPythonDetail::bind_scalar_factories<S>(scalar_class);
    PhysicalTaylorPythonDetail::bind_single_valued_function_snapshot(scalar_class);
    PhysicalTaylorPythonDetail::bind_coefficient_lifecycle(scalar_class);
    PhysicalTaylorPythonDetail::bind_simplification_lifecycle(scalar_class);
    PhysicalTaylorPythonDetail::bind_native_scalar_elementary<S>(module, scalar_class);
    PhysicalTaylorPythonDetail::bind_physical_norm_and_codomain(module, scalar_class);
    PhysicalTaylorPythonDetail::bind_physical_relation_predicates<S>(module);
    PhysicalTaylorPythonDetail::bind_common_function_refinement<S>(module);
    module.def("evaluate", [](const S& f, const Vector<X>& point) { return f(point); });
    module.def("restriction", [](const S& f, const BoxDomainType& subbox) { return restriction(f, subbox); });
    PhysicalTaylorPythonDetail::bind_physical_scalar_differential<S>(module);
    auto vector_class = pybind11::class_<P>(module, vector_name);
    vector_class
        .def(pybind11::init<const P&>())
        .def(pybind11::init([](const BoxDomainType& domain,
                               const EffectiveVectorMultivariateFunction& function, PR precision) {
                 return P(domain, function, TrivialSweeper<Raw>(precision));
             }),
             pybind11::arg("domain"), pybind11::arg("function"), pybind11::arg("precision"))
        .def(pybind11::init<const BoxDomainType&, const EffectiveVectorMultivariateFunction&, Properties>(),
             pybind11::arg("domain"), pybind11::arg("function"), pybind11::arg("sweeper"))
        .def("domain", &P::domain)
        .def("argument_size", &P::argument_size)
        .def("result_size", &P::result_size)
        .def("__len__", &P::result_size)
        .def("precision", &P::precision)
        .def("__call__", [](const P& f, const Vector<X>& arguments) { return f(arguments); });
    PhysicalTaylorPythonDetail::bind_physical_linear_image(vector_class);
    PhysicalTaylorPythonDetail::bind_physical_vector_components<P, S>(vector_class);
    PhysicalTaylorPythonDetail::bind_physical_vector_arithmetic<P>(vector_class);
    PhysicalTaylorPythonDetail::bind_physical_ranges(vector_class);
    PhysicalTaylorPythonDetail::bind_physical_calculus(module, vector_class);
    PhysicalTaylorPythonDetail::bind_vector_constructors<P, S>(vector_class);
    PhysicalTaylorPythonDetail::bind_vector_factories<P>(vector_class);
    PhysicalTaylorPythonDetail::bind_single_valued_function_snapshot(vector_class);
    PhysicalTaylorPythonDetail::bind_effective_outer_composition<P>(module);
    PhysicalTaylorPythonDetail::bind_simplification_lifecycle(vector_class);
    module.def("evaluate", [](const P& f, const Vector<X>& point) { return f(point); });
    PhysicalTaylorPythonDetail::bind_physical_norm_and_codomain(module, vector_class);
    PhysicalTaylorPythonDetail::bind_physical_relation_predicates<P, true>(module);
    PhysicalTaylorPythonDetail::bind_common_function_refinement<P, true>(module);
    module.def("embed", [](const P& f, const BoxDomainType& after) { return embed(f, after); });
    PhysicalTaylorPythonDetail::bind_checked_physical_composition<S, P>(module);
    PhysicalTaylorPythonDetail::bind_physical_join_combine<S, P>(module);
    PhysicalTaylorPythonDetail::bind_checked_physical_composition<P, P>(module);
    PhysicalTaylorPythonDetail::bind_physical_vector_differential<P>(module);
}

//! \brief Bind structural physical reconditioning using the common patch kernels.
template<class Patch>
void bind_physical_reconditioning(pybind11::module& module) {
    module.def("embed_error", [](const Patch& patch) { return embed_error(patch); },
               pybind11::arg("model"));
    module.def("discard_variables", [](const Patch& patch, const std::vector<SizeType>& axes) {
        Array<SizeType> discarded(axes.size());
        for (SizeType i = 0u; i != axes.size(); ++i) {
            discarded[i] = axes[i];
        }
        return discard_variables(patch, discarded);
    }, pybind11::arg("model"), pybind11::arg("indices"));
}

//! \brief Register the common bounds-valued physical interface and structural operations.
template<class M>
void export_reconditionable_patch_pair(pybind11::module& module, const char* scalar_name, const char* vector_name) {
    export_bounds_valued_patch_pair<M>(module, scalar_name, vector_name);
    PhysicalTaylorPythonDetail::bind_physical_partition_operations<M>(module);
    bind_physical_reconditioning<ScaledFunctionPatch<M>>(module);
    bind_physical_reconditioning<VectorScaledFunctionPatch<M>>(module);
}

} // namespace Ariadne::PhysicalModelPythonDetail

#endif // ARIADNE_PYTHON_PHYSICAL_MODEL_BINDINGS_HPP
