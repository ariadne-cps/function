/***************************************************************************
 *            taylor_remainder_submodule.cpp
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

/** @file taylor_remainder_submodule.cpp
 *  @brief Native Python access to the static vector Taylor remainder policies.
 */

#include <pybind11/stl.h>

#include "function/taylor_remainder_policy.hpp"
#include "pybind11.hpp"

namespace Ariadne {
namespace {

//! \brief Export the minimal MP interval-patch bridge required by the symbolic policy.
//! \details The existing Python Taylor model and sweeper exports are DP only.
//! Use a native MP patch with a trivial sweeper, without introducing another
//! floating-point or sweeper type or converting through double. A full MP
//! scalar Taylor calculus is outside the scope of remainder tracking.
void export_mp_taylor_bridge(pybind11::module& module) {
    using P = ValidatedVectorMultivariateTaylorFunctionModelMP;
    using X = FloatMPBounds;
    using PR = MultiplePrecision;
    pybind11::class_<P>(module, "ValidatedVectorMultivariateTaylorFunctionModelMP")
        .def(pybind11::init<const P&>())
        .def(pybind11::init([](const BoxDomainType& domain,
                               const EffectiveVectorMultivariateFunction& function, PR precision) {
                 return P(domain, function, TrivialSweeper<FloatMP>(precision));
             }),
             pybind11::arg("domain"), pybind11::arg("function"), pybind11::arg("precision"))
        .def_static("identity", [](const BoxDomainType& domain, PR precision) { return P::identity(domain, TrivialSweeper<FloatMP>(precision)); }, pybind11::arg("domain"), pybind11::arg("precision"))
        .def_static("constant", [](const BoxDomainType& domain, const Vector<X>& values, PR precision) { return P::constant(domain, values, TrivialSweeper<FloatMP>(precision)); }, pybind11::arg("domain"), pybind11::arg("values"), pybind11::arg("precision"))
        .def("domain", &P::domain)
        .def("argument_size", &P::argument_size)
        .def("result_size", &P::result_size)
        .def("precision", &P::precision)
        .def("range", [](const P& model) { return model.range(); })
        .def("range", [](const P& model, BoundingMethod method, SizeType subdivision_depth) { return model.range(method, subdivision_depth); }, pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u, "Certified component ranges on the full domain.")
        .def("range", [](const P& model, const BoxDomainType& subbox, BoundingMethod method, SizeType subdivision_depth) { return model.range(subbox, method, subdivision_depth); }, pybind11::arg("subbox"), pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u, "Certified component ranges on an exact physical subbox.")
        .def("__call__", [](const P& f, const Vector<X>& arguments) { return f(arguments); })
        .def("linear_image", [](const P& f, const Matrix<X>& matrix) { return matrix * f; })
        .def("__add__", [](const P& f, const P& g) { return f + g; }, pybind11::is_operator());
    module.def("compose", [](const P& outer, const P& inner) { return compose(outer, inner); });
    module.def("polynomial_derivative", [](const P& model, SizeType index) { return polynomial_derivative(model, index); },
               pybind11::arg("model"), pybind11::arg("index"), "Derivative of the stored polynomials in physical coordinates.");
    module.def("checked_derivative", [](const P& model, SizeType index) { return checked_derivative(model, index); },
               pybind11::arg("model"), pybind11::arg("index"), "Certified physical derivative of exact finite polynomials.");
    module.def("polynomial_jacobian", [](const P& model, const Vector<X>& point) { return model.polynomial_jacobian(point); },
               pybind11::arg("model"), pybind11::arg("point"));
    module.def("checked_jacobian", [](const P& model, const Vector<X>& point) { return model.checked_jacobian(point); },
               pybind11::arg("model"), pybind11::arg("point"));
}

//! \brief Bind symbolic Taylor functions using exactly the native C++ policy.
//! \details Return detached copies of the polynomial and remainder to
//! prevent mutation of the wrapper's invariant through Python references.
template<class Raw>
void export_symbolic_taylor_function(pybind11::module& module, const char* name) {
    using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
    using P = typename F::Polynomial;
    using R = typename F::Remainder;
    using X = typename F::Bounds;
    using PR = typename F::PR;
    using Policy = SymbolicRemainderPolicy;

    auto cls = pybind11::class_<F>(module, name);
    cls.def(pybind11::init<const F&>())
        .def(pybind11::init<P, R, Policy>(), pybind11::arg("function"),
             pybind11::arg("remainder"), pybind11::arg("policy"))
        .def_static("from_taylor_function", &F::from_taylor_function,
                    pybind11::arg("function"), pybind11::arg("policy"))
        .def("domain", &F::domain)
        .def("argument_size", &F::argument_size)
        .def("result_size", &F::result_size)
        .def("precision", &F::precision)
        .def("remainder_policy", &F::remainder_policy)
        .def("polynomial_part", &F::polynomial_part, pybind11::return_value_policy::copy)
        .def("symbolic_remainder", &F::symbolic_remainder, pybind11::return_value_policy::copy)
        .def("materialize", &F::materialize)
        .def("expose_remainder", pybind11::overload_cast<>(&F::expose_remainder, pybind11::const_))
        .def("expose_remainder", pybind11::overload_cast<SizeType>(&F::expose_remainder, pybind11::const_),
             pybind11::arg("max_new_parameters"))
        .def("discard_terms", &F::discard_terms, pybind11::arg("terms"))
        .def("range", &F::range)
        .def("evaluate", &F::evaluate, pybind11::arg("arguments"))
        .def("__call__", &F::evaluate)
        .def("restriction", &F::restriction, pybind11::arg("domain"))
        .def("linear_image", [](const F& f, const Matrix<X>& matrix) { return f.linear_image(matrix); })
        .def("linear_image", [](const F& f, const Matrix<Raw>& matrix) { return f.linear_image(matrix); })
        .def("__rmul__", [](const F& f, const Matrix<X>& matrix) { return matrix * f; }, pybind11::is_operator())
        .def("__add__", [](const F& f, const F& g) { return f + g; }, pybind11::is_operator())
        .def("reduce_remainder", &F::reduce_remainder, pybind11::arg("max_generators"));

    if constexpr (std::is_same_v<Raw, FloatDP>) {
        cls.def_static("identity", &F::identity, pybind11::arg("domain"),
                       pybind11::arg("sweeper"), pybind11::arg("policy"));
        cls.def_static("constant", &F::constant, pybind11::arg("domain"),
                       pybind11::arg("values"), pybind11::arg("sweeper"), pybind11::arg("policy"));
        cls.def("properties", &F::properties);
    } else {
        cls.def_static("identity", [](const BoxDomainType& domain, PR precision, Policy policy) { return F::identity(domain, TrivialSweeper<Raw>(precision), policy); }, pybind11::arg("domain"), pybind11::arg("precision"), pybind11::arg("policy"));
        cls.def_static("constant", [](const BoxDomainType& domain, const Vector<X>& values, PR precision, Policy policy) { return F::constant(domain, values, TrivialSweeper<Raw>(precision), policy); }, pybind11::arg("domain"), pybind11::arg("values"), pybind11::arg("precision"), pybind11::arg("policy"));
    }

    module.def("expose_remainder", [](const P& f) { return expose_remainder(f); }, pybind11::arg("function"));
    module.def("expose_remainder", [](const P& f, SizeType limit) { return expose_remainder(f, limit); }, pybind11::arg("function"), pybind11::arg("max_new_parameters"));
    module.def("expose_remainder", [](const F& f) { return expose_remainder(f); }, pybind11::arg("function"));
    module.def("expose_remainder", [](const F& f, SizeType limit) { return expose_remainder(f, limit); }, pybind11::arg("function"), pybind11::arg("max_new_parameters"));
    module.def("discard_terms", [](const P& f, const std::vector<MultiIndex>& terms) { return discard_terms(f, terms); }, pybind11::arg("function"), pybind11::arg("terms"));
    module.def("discard_terms", [](const F& f, const std::vector<MultiIndex>& terms) { return discard_terms(f, terms); }, pybind11::arg("function"), pybind11::arg("terms"));
    module.def("make_taylor_function_with_remainder", [](P f, IntervalRemainderPolicy policy) { return make_taylor_function_with_remainder(std::move(f), policy); }, pybind11::arg("function"), pybind11::arg("policy"));
    module.def("make_taylor_function_with_remainder", [](P f, Policy policy) { return make_taylor_function_with_remainder(std::move(f), policy); }, pybind11::arg("function"), pybind11::arg("policy"));
    module.def("embed", [](const F& f, const BoxDomainType& after) { return embed(f, after); });
    module.def("embed", [](const BoxDomainType& before, const F& f) { return embed(before, f); });
    module.def("embed", [](const BoxDomainType& before, const F& f, const BoxDomainType& after) {
        return embed(before, f, after);
    });
    module.def("embed", [](const F& f, const IntervalDomainType& after) { return embed(f, after); });
    module.def("join", [](const F& a, const F& b) { return join(a, b); });
    module.def("join", [](const F& a, const P& b) { return join(a, b); });
    module.def("join", [](const P& a, const F& b) { return join(a, b); });
    if constexpr (std::is_same_v<Raw, FloatDP>) {
        using S = ValidatedScalarMultivariateTaylorFunctionModelDP;
        module.def("join", [](const F& a, const S& b) { return join(a, b); });
        module.def("join", [](const S& a, const F& b) { return join(a, b); });
    }
    module.def("compose_linear_image", [](const Matrix<X>& output, const P& outer, const F& inner) {
        return compose_linear_image(output, outer, inner);
    });
    module.def("compose_linear_image", [](const Matrix<X>& output, const F& outer, const F& inner) {
        return compose_linear_image(output, outer, inner);
    });
    module.def("compose", [](const P& outer, const F& inner) { return compose(outer, inner); });
    module.def("compose", [](const F& outer, const F& inner) { return compose(outer, inner); });
    module.def("restriction", [](const F& f, const BoxDomainType& domain) { return restriction(f, domain); });
    module.def("partial_evaluate", [](const F& f, SizeType argument, const X& value) {
        return partial_evaluate(f, argument, value);
    });
    module.def("split", [](const F& f, SizeType argument) {
        auto parts = split(f, argument);
        return pybind11::make_tuple(std::move(parts.first), std::move(parts.second));
    });
    module.def("evaluate", [](const F& f, const Vector<X>& arguments) { return f(arguments); });
}

} // namespace

//! \brief Register remainder policies after the conventional Taylor bindings.
void export_taylor_remainder_policies(pybind11::module& module) {
    pybind11::class_<IntervalRemainderPolicy>(module, "IntervalRemainderPolicy")
        .def(pybind11::init<>());
    pybind11::class_<SymbolicRemainderPolicy>(module, "SymbolicRemainderPolicy")
        .def(pybind11::init<SizeType>(), pybind11::arg("max_generators"))
        .def_readwrite("max_generators", &SymbolicRemainderPolicy::max_generators);

    export_mp_taylor_bridge(module);
    export_symbolic_taylor_function<FloatDP>(module, "ValidatedVectorTaylorFunctionSymbolicDP");
    export_symbolic_taylor_function<FloatMP>(module, "ValidatedVectorTaylorFunctionSymbolicMP");
}

} // namespace Ariadne
