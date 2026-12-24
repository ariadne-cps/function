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

#include "function-utilities.hpp"

namespace Ariadne {
namespace {

//! \brief Export physical splitting and full-box vector restriction for every registered representation.
template<class M>
void export_physical_partition_operations(pybind11::module& module) {
    using S = ScaledFunctionPatch<M>;
    using V = VectorScaledFunctionPatch<M>;
    const auto bind_split = [&module]<class Patch>() {
        module.def("split", [](const Patch& model, SizeType index) {
            if (index >= model.argument_size()) {
                throw std::invalid_argument("Physical splitting requires a valid coordinate.");
            }
            const auto children = split(model, index);
            return pybind11::make_tuple(children.first, children.second);
        }, pybind11::arg("model"), pybind11::arg("index"));
    };
    bind_split.template operator()<S>();
    bind_split.template operator()<V>();
    module.def("restriction", [](const V& model, const BoxDomainType& subbox) { return restriction(model, subbox); });
}

//! \brief Export ordinary bounds-valued scalar and vector Taylor patches.
//! \details Share the binding implementation between raw MP and native
//! bounds-coefficient DP/MP models. Precision-based construction uses a
//! native trivial sweeper until the full sweeper API is available.
template<class M>
void export_ordinary_taylor_bridge(pybind11::module& module, const char* scalar_name, const char* vector_name) {
    using P = VectorScaledFunctionPatch<M>;
    using S = ScaledFunctionPatch<M>;
    using Raw = typename M::RawFloatType;
    using X = typename M::ValidatedNumericType;
    using PR = typename M::PrecisionType;
    using E = typename S::ErrorType;
    auto scalar_class = pybind11::class_<S>(module, scalar_name);
    scalar_class
        .def(pybind11::init<const S&>())
        .def(pybind11::init<const BoxDomainType&, const M&>(), pybind11::arg("domain"), pybind11::arg("model"))
        .def(pybind11::init([](const BoxDomainType& domain, PR precision) {
            return S(domain, TrivialSweeper<Raw>(precision));
        }), pybind11::arg("domain"), pybind11::arg("precision"))
        .def(pybind11::init([](const BoxDomainType& domain, const EffectiveScalarMultivariateFunction& function, PR precision) {
            return S(domain, function, TrivialSweeper<Raw>(precision));
        }), pybind11::arg("domain"), pybind11::arg("function"), pybind11::arg("precision"))
        .def_static("zero", [](const BoxDomainType& domain, PR precision) { return S::zero(domain, TrivialSweeper<Raw>(precision)); }, pybind11::arg("domain"), pybind11::arg("precision"))
        .def_static("unit_ball", [](const BoxDomainType& domain, PR precision) { return S::unit_ball(domain, TrivialSweeper<Raw>(precision)); }, pybind11::arg("domain"), pybind11::arg("precision"))
        .def_static("coordinate", [](const BoxDomainType& domain, SizeType index, PR precision) {
            if (index >= domain.dimension()) {
                throw std::invalid_argument("Physical coordinate index is outside the domain dimension.");
            }
            return S::coordinate(domain, index, TrivialSweeper<Raw>(precision));
        }, pybind11::arg("domain"), pybind11::arg("index"), pybind11::arg("precision"))
        .def_static("constant", [](const BoxDomainType& domain, const X& value, PR precision) { return S::constant(domain, value, TrivialSweeper<Raw>(precision)); }, pybind11::arg("domain"), pybind11::arg("value"), pybind11::arg("precision"))
        .def("domain", &S::domain)
        .def("codomain", &S::codomain)
        .def("precision", &S::precision)
        .def("argument_size", &S::argument_size)
        .def("degree", &S::degree)
        .def("number_of_nonzeros", &S::number_of_nonzeros)
        .def("model", [](const S& f) -> M { return f.model(); })
        .def("error", [](const S& f) -> E { return f.error(); })
        .def("set_error", &S::set_error)
        .def("range", [](const S& f) { return f.range(); })
        .def("range", [](const S& f, BoundingMethod method, SizeType depth) { return f.range(method, depth); }, pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u)
        .def("range", [](const S& f, const BoxDomainType& subbox, BoundingMethod method, SizeType depth) { return f.range(subbox, method, depth); }, pybind11::arg("subbox"), pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u)
        .def("__call__", [](const S& f, const Vector<X>& point) { return f(point); })
        .def("restriction", [](const S& f, const BoxDomainType& subbox) { return restriction(f, subbox); })
        .def("__neg__", [](const S& f) { return -f; }, pybind11::is_operator())
        .def("__abs__", [](const S& f) { return abs(f); })
        .def("__pow__", [](const S& f, Int exponent) { return pow(f, exponent); }, pybind11::is_operator())
        .def("__add__", [](const S& f, const S& g) { return f + g; }, pybind11::is_operator())
        .def("__sub__", [](const S& f, const S& g) { return f - g; }, pybind11::is_operator())
        .def("__mul__", [](const S& f, const S& g) { return f * g; }, pybind11::is_operator())
        .def("__truediv__", [](const S& f, const S& g) { return f / g; }, pybind11::is_operator())
        .def("__add__", [](const S& f, const X& c) { return f + c; }, pybind11::is_operator())
        .def("__radd__", [](const S& f, const X& c) { return c + f; }, pybind11::is_operator())
        .def("__sub__", [](const S& f, const X& c) { return f - c; }, pybind11::is_operator())
        .def("__rsub__", [](const S& f, const X& c) { return c - f; }, pybind11::is_operator())
        .def("__mul__", [](const S& f, const X& c) { return f * c; }, pybind11::is_operator())
        .def("__rmul__", [](const S& f, const X& c) { return c * f; }, pybind11::is_operator())
        .def("__truediv__", [](const S& f, const X& c) { return f / c; }, pybind11::is_operator())
        .def("__rtruediv__", [](const S& f, const X& c) { return c / f; }, pybind11::is_operator());
    PhysicalTaylorPythonDetail::bind_coefficient_lifecycle(scalar_class);
    PhysicalTaylorPythonDetail::bind_simplification_lifecycle(scalar_class);
    // Preserve the ordinary native Taylor operation; approximate() remains opt-in.
    module.def("sqr", [](const S& f) { return sqr(f); });
    module.def("rec", [](const S& f) { return rec(f); });
    module.def("exp", [](const S& f) { return exp(f); });
    module.def("log", [](const S& f) { return log(f); });
    module.def("sqrt", [](const S& f) { return sqrt(f); });
    module.def("sin", [](const S& f) { return sin(f); });
    module.def("cos", [](const S& f) { return cos(f); });
    module.def("tan", [](const S& f) { return tan(f); });
    module.def("tanh", [](const S& f) { return tanh(f); });
    module.def("asin", [](const S& f) { return asin(f); });
    module.def("acos", [](const S& f) { return acos(f); });
    module.def("atan", [](const S& f) { return atan(f); });
    module.def("sigmoid", [](const S& f) { return sigmoid(f); });
    module.def("softplus", [](const S& f) { return softplus(f); });
    module.def("abs", [](const S& f) { return abs(f); });
    module.def("min", [](const S& f, const S& g) { return min(f, g); });
    module.def("max", [](const S& f, const S& g) { return max(f, g); });
    module.def("pow", [](const S& f, Int exponent) { return pow(f, exponent); });
    module.def("norm", [](const S& f) { return norm(f); });
    module.def("same", [](const S& f, const S& g) { return same(f, g); });
    module.def("refines", [](const S& f, const S& g) { return refines(f, g); });
    module.def("inconsistent", [](const S& f, const S& g) { return inconsistent(f, g); });
    PhysicalTaylorPythonDetail::bind_common_function_refinement<S>(module);
    module.def("evaluate", [](const S& f, const Vector<X>& point) { return f(point); });
    module.def("restriction", [](const S& f, const BoxDomainType& subbox) { return restriction(f, subbox); });
    module.def("partial_evaluate", [](const S& f, SizeType index, const X& value) {
        if (index >= f.argument_size()) {
            throw std::invalid_argument("Partial evaluation requires a valid physical coordinate.");
        }
        return partial_evaluate(f, index, value);
    });
    module.def("antiderivative", [](const S& f, SizeType index) {
        if (index >= f.argument_size()) {
            throw std::invalid_argument("Antiderivative requires a valid physical coordinate.");
        }
        return antiderivative(f, index);
    });
    module.def("antiderivative", [](const S& f, SizeType index, const X& anchor) {
        if (index >= f.argument_size()) {
            throw std::invalid_argument("Antiderivative requires a valid physical coordinate.");
        }
        return antiderivative(f, index, anchor);
    });
    module.def("embed", [](const BoxDomainType& before, const S& f, const BoxDomainType& after) {
        return embed(before, f, after);
    });
    module.def("polynomial_derivative", [](const S& f, SizeType index) { return polynomial_derivative(f, index); });
    module.def("checked_derivative", [](const S& f, SizeType index) { return checked_derivative(f, index); });
    module.def("polynomial_gradient", [](const S& f, const Vector<X>& point) { return f.polynomial_gradient(point); });
    module.def("checked_gradient", [](const S& f, const Vector<X>& point) { return f.checked_gradient(point); });
    auto vector_class = pybind11::class_<P>(module, vector_name);
    vector_class
        .def(pybind11::init<const P&>())
        .def(pybind11::init([](const BoxDomainType& domain,
                               const EffectiveVectorMultivariateFunction& function, PR precision) {
                 return P(domain, function, TrivialSweeper<Raw>(precision));
             }),
             pybind11::arg("domain"), pybind11::arg("function"), pybind11::arg("precision"))
        .def_static("identity", [](const BoxDomainType& domain, PR precision) { return P::identity(domain, TrivialSweeper<Raw>(precision)); }, pybind11::arg("domain"), pybind11::arg("precision"))
        .def_static("constant", [](const BoxDomainType& domain, const Vector<X>& values, PR precision) { return P::constant(domain, values, TrivialSweeper<Raw>(precision)); }, pybind11::arg("domain"), pybind11::arg("values"), pybind11::arg("precision"))
        .def("domain", &P::domain)
        .def("codomain", &P::codomain)
        .def("argument_size", &P::argument_size)
        .def("result_size", &P::result_size)
        .def("__len__", &P::result_size)
        .def("precision", &P::precision)
        .def("__getitem__", [](const P& f, SizeType index) {
            if (index >= f.result_size()) {
                throw pybind11::index_error("Physical vector component index out of range.");
            }
            return S(f.domain(), f.model(index));
        })
        .def("__setitem__", [](P& f, SizeType index, const S& component) {
            if (index >= f.result_size()) {
                throw pybind11::index_error("Physical vector component index out of range.");
            }
            if (!(f.domain() == component.domain()) || !(f.precision() == component.precision())) {
                throw std::invalid_argument("Physical vector component requires matching domain and precision.");
            }
            f.set(index, component);
        })
        .def("range", [](const P& model) { return model.range(); })
        .def("range", [](const P& model, BoundingMethod method, SizeType subdivision_depth) { return model.range(method, subdivision_depth); }, pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u, "Certified component ranges on the full domain.")
        .def("range", [](const P& model, const BoxDomainType& subbox, BoundingMethod method, SizeType subdivision_depth) { return model.range(subbox, method, subdivision_depth); }, pybind11::arg("subbox"), pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u, "Certified component ranges on an exact physical subbox.")
        .def("__call__", [](const P& f, const Vector<X>& arguments) { return f(arguments); })
        .def("linear_image", [](const P& f, const Matrix<X>& matrix) { return matrix * f; })
        .def("restriction", [](const P& f, const BoxDomainType& subbox) { return restriction(f, subbox); })
        .def("__add__", [](const P& f, const P& g) { return f + g; }, pybind11::is_operator())
        .def("__sub__", [](const P& f, const P& g) { return f - g; }, pybind11::is_operator())
        .def("__neg__", [](const P& f) { return -f; }, pybind11::is_operator())
        .def("__mul__", [](const P& f, const X& scalar) { return f * scalar; }, pybind11::is_operator())
        .def("__rmul__", [](const P& f, const X& scalar) { return scalar * f; }, pybind11::is_operator())
        .def("__truediv__", [](const P& f, const X& scalar) { return f / scalar; }, pybind11::is_operator());
    PhysicalTaylorPythonDetail::bind_simplification_lifecycle(vector_class);
    module.def("evaluate", [](const P& f, const Vector<X>& point) { return f(point); });
    module.def("norm", [](const P& f) { return norm(f); });
    module.def("same", [](const P& f, const P& g) { return same(f, g); });
    module.def("refines", [](const P& f, const P& g) { return refines(f, g); });
    module.def("inconsistent", [](const P& f, const P& g) { return inconsistent(f, g); });
    PhysicalTaylorPythonDetail::bind_common_function_refinement<P, true>(module);
    module.def("partial_evaluate", [](const P& f, SizeType index, const X& value) {
        if (index >= f.argument_size()) {
            throw std::invalid_argument("Partial evaluation requires a valid physical coordinate.");
        }
        return partial_evaluate(f, index, value);
    });
    module.def("antiderivative", [](const P& f, SizeType index) {
        if (index >= f.argument_size()) {
            throw std::invalid_argument("Antiderivative requires a valid physical coordinate.");
        }
        return antiderivative(f, index);
    });
    module.def("antiderivative", [](const P& f, SizeType index, const X& anchor) {
        if (index >= f.argument_size()) {
            throw std::invalid_argument("Antiderivative requires a valid physical coordinate.");
        }
        return antiderivative(f, index, anchor);
    });
    module.def("embed", [](const BoxDomainType& before, const P& f, const BoxDomainType& after) {
        return embed(before, f, after);
    });
    module.def("embed", [](const P& f, const BoxDomainType& after) { return embed(f, after); });
    module.def("compose", [](const S& outer, const P& inner) { return compose(outer, inner); });
    module.def("join", [](const S& first, const S& second) { return join(first, second); });
    module.def("join", [](const S& first, const P& second) { return join(first, second); });
    module.def("join", [](const P& first, const S& second) { return join(first, second); });
    module.def("join", [](const P& first, const P& second) { return join(first, second); });
    module.def("combine", [](const S& first, const S& second) { return combine(first, second); });
    module.def("combine", [](const S& first, const P& second) { return combine(first, second); });
    module.def("combine", [](const P& first, const S& second) { return combine(first, second); });
    module.def("combine", [](const P& first, const P& second) { return combine(first, second); });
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

    export_ordinary_taylor_bridge<ValidatedTaylorModelMP>(
        module, "ValidatedScalarMultivariateTaylorFunctionModelMP", "ValidatedVectorMultivariateTaylorFunctionModelMP");
    export_ordinary_taylor_bridge<ValidatedBoundsTaylorModelDP>(
        module, "ValidatedScalarMultivariateBoundsTaylorFunctionModelDP", "ValidatedVectorMultivariateBoundsTaylorFunctionModelDP");
    export_ordinary_taylor_bridge<ValidatedBoundsTaylorModelMP>(
        module, "ValidatedScalarMultivariateBoundsTaylorFunctionModelMP", "ValidatedVectorMultivariateBoundsTaylorFunctionModelMP");
    export_physical_partition_operations<ValidatedTaylorModelDP>(module);
    export_physical_partition_operations<ValidatedTaylorModelMP>(module);
    export_physical_partition_operations<ValidatedBoundsTaylorModelDP>(module);
    export_physical_partition_operations<ValidatedBoundsTaylorModelMP>(module);
    export_symbolic_taylor_function<FloatDP>(module, "ValidatedVectorTaylorFunctionSymbolicDP");
    export_symbolic_taylor_function<FloatMP>(module, "ValidatedVectorTaylorFunctionSymbolicMP");
}

} // namespace Ariadne
