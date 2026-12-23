/***************************************************************************
 *            polynomial_approximation_submodule.cpp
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

/** @file polynomial_approximation_submodule.cpp
 *  @brief Python access to native certified approximation strategy selection.
 */

#include <stdexcept>
#include <string>
#include <vector>

#include <pybind11/stl.h>

#include "function/polynomial_approximation.hpp"
#include "function/taylor_model.hpp"
#include "pybind11.hpp"

namespace Ariadne {

namespace {

//! \brief Resolve an explicit Python operator name to an audited C++ operator.
template<class M>
M approximate_named(const std::string& op, const M& argument,
                    ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth) {
    if (op == "tanh") {
        return approximate(Tanh{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "sigmoid") {
        return approximate(Sigmoid{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "softplus") {
        return approximate(Softplus{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "atan") {
        return approximate(Atan{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "exp") {
        return approximate(Exp{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "sin") {
        return approximate(Sin{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "cos") {
        return approximate(Cos{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "sqr") {
        return approximate(Sqr{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "rec") {
        return approximate(Rec{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "log") {
        return approximate(Log{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "sqrt") {
        return approximate(Sqrt{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "asin") {
        return approximate(Asin{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "acos") {
        return approximate(Acos{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "tan") {
        return approximate(Tan{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "abs") {
        return approximate(Abs{}, argument, method, approximation_degree, certificate_depth);
    }
    throw std::invalid_argument("Unknown certified approximation operator; expected tanh, sigmoid, softplus, atan, exp, sin, cos, sqr, rec, log, sqrt, asin, acos, tan or abs.");
}

//! \brief Resolve an explicit Python name for a binary certified approximation.
template<class M>
M approximate_binary_named(const std::string& op, const M& left, const M& right,
                    ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth) {
    if (op == "min") {
        return approximate(Min{}, left, right, method, approximation_degree, certificate_depth);
    }
    if (op == "max") {
        return approximate(Max{}, left, right, method, approximation_degree, certificate_depth);
    }
    throw std::invalid_argument("Unknown certified binary approximation operator; expected min or max.");
}

//! \brief Resolve an explicit Python name for an integer-graded certified approximation.
template<class M>
M approximate_graded_named(const std::string& op, const M& argument, Int parameter,
                    ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth) {
    if (op == "pow") {
        return approximate(Pow{}, argument, parameter, method, approximation_degree, certificate_depth);
    }
    if (op == "root") {
        return approximate(Root{}, argument, parameter, method, approximation_degree, certificate_depth);
    }
    throw std::invalid_argument("Unknown certified integer-graded approximation operator; expected pow or root.");
}

//! \brief Export the same operator-name dispatcher for each registered model.
template<class M>
void export_approximation_overloads(pybind11::module& module) {
    module.def("approximate", &approximate_named<M>, pybind11::arg("op"), pybind11::arg("argument"),
               pybind11::arg("method"), pybind11::arg("degree"), pybind11::arg("certificate_depth") = 4u,
               "Certified approximation in the input model's native basis. "
               "Operators: tanh, sigmoid, softplus, atan, exp, sin, cos, sqr, rec, log, sqrt, asin, acos, tan, abs.");
    module.def("approximate", &approximate_binary_named<M>, pybind11::arg("op"), pybind11::arg("left"), pybind11::arg("right"),
               pybind11::arg("method"), pybind11::arg("degree"), pybind11::arg("certificate_depth") = 4u,
               "Certified minimum or maximum of two models. The degree and certificate depth apply to the absolute value of their half-difference.");
    module.def("approximate", &approximate_graded_named<M>, pybind11::arg("op"), pybind11::arg("argument"), pybind11::arg("parameter"),
               pybind11::arg("method"), pybind11::arg("degree"), pybind11::arg("certificate_depth") = 4u,
               "Certified integer power or real integer root. The parameter is the exponent for pow and the order for root.");
}

//! \brief Native normalized model access for the certified dispatcher.
//! \details Use one binding implementation with an explicit precision and
//! native trivial sweeper, without converting between coefficient types.
template<class M>
void export_normalized_model(pybind11::module& module, const char* name) {
    using Raw = typename M::RawFloatType;
    using X = typename M::ValidatedNumericType;
    using PR = typename M::PrecisionType;
    using E = typename M::ErrorType;
    auto cls = pybind11::class_<M>(module, name);
    cls.def(pybind11::init<const M&>())
        .def(pybind11::init([](SizeType dimension, PR precision) { return M(dimension, TrivialSweeper<Raw>(precision)); }), pybind11::arg("dimension"), pybind11::arg("precision"))
        .def_static("coordinate", [](SizeType dimension, SizeType index, PR precision) { return M::coordinate(dimension, index, TrivialSweeper<Raw>(precision)); }, pybind11::arg("dimension"), pybind11::arg("index"), pybind11::arg("precision"))
        .def_static("constant", [](SizeType dimension, const X& value, PR precision) {
            const M prototype(dimension, TrivialSweeper<Raw>(precision));
            return PolynomialApproximationDetail::model_constant(prototype, value);
        }, pybind11::arg("dimension"), pybind11::arg("value"), pybind11::arg("precision"))
        .def("precision", &M::precision)
        .def("argument_size", &M::argument_size)
        .def("degree", &M::degree)
        .def("number_of_terms", &M::number_of_terms)
        .def("error", [](const M& model) -> E { return model.error(); })
        .def("set_error", [](M& model, const E& error) { model.set_error(error); })
        .def("range", [](const M& model) { return model.range(); })
        .def("range", [](const M& model, BoundingMethod method, SizeType subdivision_depth) { return model.range(method, subdivision_depth); }, pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u)
        .def("__neg__", [](const M& model) { return -model; }, pybind11::is_operator())
        .def("__add__", [](const M& left, const M& right) { return left + right; }, pybind11::is_operator())
        .def("__sub__", [](const M& left, const M& right) { return left - right; }, pybind11::is_operator())
        .def("__mul__", [](const M& left, const M& right) { return left * right; }, pybind11::is_operator());
    // Algebra currently registers the DP sweeper types only.
    // Reuse them rather than registering duplicate Python types here.
    if constexpr (Same<Raw, FloatDP>) {
        using S = typename M::SweeperType;
        cls.def(pybind11::init<SizeType, S>(), pybind11::arg("dimension"), pybind11::arg("sweeper"))
            .def_static("coordinate", [](SizeType dimension, SizeType index, S sweeper) { return M::coordinate(dimension, index, sweeper); }, pybind11::arg("dimension"), pybind11::arg("index"), pybind11::arg("sweeper"))
            .def_static("constant", [](SizeType dimension, const X& value, S sweeper) {
                const M prototype(dimension, sweeper);
                return PolynomialApproximationDetail::model_constant(prototype, value);
            }, pybind11::arg("dimension"), pybind11::arg("value"), pybind11::arg("sweeper"))
            .def("sweeper", &M::sweeper)
            .def("set_sweeper", &M::set_sweeper)
            .def("sweep", [](M& model) -> M& { return model.sweep(); }, pybind11::return_value_policy::reference_internal)
            .def("sweep", [](M& model, const S& sweeper) -> M& { return model.sweep(sweeper); }, pybind11::arg("sweeper"), pybind11::return_value_policy::reference_internal);
    }
    module.def("evaluate", [](const M& model, const Vector<X>& point) { return evaluate(model, point); });
}

//! \brief Expose native normalized domain operations without changing coefficient type.
//! \details Differentiation is deliberately excluded: the existing weak derivative
//! discards a uniform remainder, which cannot bound the derivative of an arbitrary error.
template<class M>
void export_normalized_calculus(pybind11::module& module) {
    using X = typename M::ValidatedNumericType;
    using Numeric = typename M::NumericType;
    module.def("embed", [](SizeType before, const M& model, SizeType after) {
        return embed(before, model, after);
    }, pybind11::arg("before"), pybind11::arg("model"), pybind11::arg("after"));
    module.def("partial_evaluate", [](const M& model, SizeType index, const X& value) {
        if (index >= model.argument_size() || !(value.lower_raw() >= -1 && value.upper_raw() <= 1 && value.lower_raw() <= value.upper_raw())) {
            throw std::invalid_argument("Partial evaluation requires a valid coordinate and a value in the normalized domain.");
        }
        if constexpr (Same<Numeric, X>) {
            return partial_evaluate(model, index, value);
        } else {
            return partial_evaluate(model, index, Numeric(make_interval(value)));
        }
    }, pybind11::arg("model"), pybind11::arg("index"), pybind11::arg("value"));
    module.def("compose", [](const M& outer, const std::vector<M>& inner) {
        if (inner.empty() || inner.size() != outer.argument_size()) {
            throw std::invalid_argument("Normalized composition requires a nonempty argument list of the outer model's dimension.");
        }
        Vector<M> arguments(inner.size(), inner.front());
        for (SizeType i = 0u; i != arguments.size(); ++i) {
            const M& component = inner[i];
            if (component.argument_size() != inner.front().argument_size() || !(component.precision() == outer.precision())) {
                throw std::invalid_argument("Normalized composition requires matching inner dimensions and model precisions.");
            }
            const X enclosure(cast_singleton(component.range()));
            if (!(enclosure.lower_raw() >= -1 && enclosure.upper_raw() <= 1 && enclosure.lower_raw() <= enclosure.upper_raw())) {
                throw std::invalid_argument("Normalized composition requires each inner range to be certified inside [-1,1].");
            }
            arguments[i] = component;
        }
        return compose(outer, arguments);
    }, pybind11::arg("outer"), pybind11::arg("inner"), "Compose native models after checking their dimensions, precisions and certified inner ranges.");
    // Geometry registers the exact DP box but not the exact MP box.
    // Accept native exact endpoints for both precisions without routing MP through DP.
    using Raw = typename M::RawFloatType;
    using Axis = Interval<Raw>;
    using Subbox = Box<Axis>;
    if constexpr (Same<Raw, FloatDP>) {
        module.def("restriction", [](const M& model, const Subbox& subbox) {
            return model.restriction(subbox);
        }, pybind11::arg("model"), pybind11::arg("subbox"));
    }
    module.def("restriction", [](const M& model, const std::vector<std::pair<Raw, Raw>>& endpoints) {
        const auto pr = endpoints.empty() ? model.precision() : endpoints.front().first.precision();
        Subbox subbox(endpoints.size(), Axis(-1, 1, pr));
        for (SizeType i = 0u; i != endpoints.size(); ++i) {
            const auto& [lower, upper] = endpoints[i];
            if (!(lower.precision() == pr && upper.precision() == pr)) {
                throw std::invalid_argument("Exact subbox endpoints must share a precision.");
            }
            subbox[i] = Axis(lower, upper);
        }
        return model.restriction(subbox);
    }, pybind11::arg("model"), pybind11::arg("subbox"), "Pull back an exact normalized subbox given by endpoint pairs.");
    module.def("split", [](const M& model, SizeType index) {
        if (index >= model.argument_size()) {
            throw std::invalid_argument("Splitting requires a valid normalized coordinate.");
        }
        return pybind11::make_tuple(split(model, index, SplitPart::LOWER), split(model, index, SplitPart::UPPER));
    }, pybind11::arg("model"), pybind11::arg("index"), "Return the two native models reparameterized onto the normalized unit domain.");
    module.def("antiderivative", [](const M& model, SizeType index) {
        M result(model);
        result.antidifferentiate(index);
        return result;
    }, pybind11::arg("model"), pybind11::arg("index"), "Primitive anchored at zero in the selected normalized coordinate.");
}

} // namespace

//! \brief Export the certified dispatcher for all six normalized validated Taylor models.
void export_polynomial_approximation(pybind11::module& module) {
    pybind11::enum_<ApproximationMethod>(module, "ApproximationMethod")
        .value("Taylor", ApproximationMethod::Taylor)
        .value("Chebyshev", ApproximationMethod::Chebyshev);
    export_normalized_model<ValidatedTaylorModelMP>(module, "ValidatedTaylorModelMP");
    export_normalized_model<ValidatedBoundsTaylorModelDP>(module, "ValidatedBoundsTaylorModelDP");
    export_normalized_model<ValidatedBoundsTaylorModelMP>(module, "ValidatedBoundsTaylorModelMP");
    export_normalized_model<ValidatedIntervalTaylorModelDP>(module, "ValidatedIntervalTaylorModelDP");
    export_normalized_model<ValidatedIntervalTaylorModelMP>(module, "ValidatedIntervalTaylorModelMP");
    export_approximation_overloads<ValidatedTaylorModelDP>(module);
    export_approximation_overloads<ValidatedTaylorModelMP>(module);
    export_approximation_overloads<ValidatedBoundsTaylorModelDP>(module);
    export_approximation_overloads<ValidatedBoundsTaylorModelMP>(module);
    export_approximation_overloads<ValidatedIntervalTaylorModelDP>(module);
    export_approximation_overloads<ValidatedIntervalTaylorModelMP>(module);
    export_normalized_calculus<ValidatedTaylorModelDP>(module);
    export_normalized_calculus<ValidatedTaylorModelMP>(module);
    export_normalized_calculus<ValidatedBoundsTaylorModelDP>(module);
    export_normalized_calculus<ValidatedBoundsTaylorModelMP>(module);
    export_normalized_calculus<ValidatedIntervalTaylorModelDP>(module);
    export_normalized_calculus<ValidatedIntervalTaylorModelMP>(module);
}

} // namespace Ariadne
