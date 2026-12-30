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

#include "algebra/polynomial.hpp"
#include "algebra/polynomial.tpl.hpp"
#include "function/bernstein_model.hpp"
#include "function/chebyshev_model.hpp"
#include "function/polynomial_approximation.hpp"
#include "function/taylor_function.hpp"
#include "function/taylor_model.hpp"
#include "function/taylor_multifunction.hpp"
#include "function/configured_polynomial_operations.hpp"
#include "pybind11.hpp"

#include "function-utilities.hpp"

namespace Ariadne::PythonBindingDetail {

//! \brief Typed list/tuple input, without probing unrelated sequence-like models.
template<class M>
struct NormalizedCompositionList : std::vector<M> {};

} // namespace Ariadne::PythonBindingDetail

namespace pybind11::detail {

template<class M>
struct type_caster<Ariadne::PythonBindingDetail::NormalizedCompositionList<M>>
    : list_caster<Ariadne::PythonBindingDetail::NormalizedCompositionList<M>, M> {
    using Base = list_caster<Ariadne::PythonBindingDetail::NormalizedCompositionList<M>, M>;

    bool load(handle src, bool convert) {
        if (!src || !(PyList_Check(src.ptr()) || PyTuple_Check(src.ptr()))) {
            return false;
        }
        return Base::load(src, convert);
    }
};

} // namespace pybind11::detail

namespace Ariadne {

namespace {

//! \brief Resolve an explicit Python operator name to an audited C++ operator.
template<class M>
M approximate_named(const std::string& op, const M& argument,
                    ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth,
                    const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth) {
    if (op == "tanh") {
        return approximate(Tanh{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "sigmoid") {
        return approximate(Sigmoid{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "softplus") {
        return approximate(Softplus{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "atan") {
        return approximate(Atan{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "exp") {
        return approximate(Exp{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "sin") {
        return approximate(Sin{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "cos") {
        return approximate(Cos{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "sqr") {
        return approximate(Sqr{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "rec") {
        return approximate(Rec{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "log") {
        return approximate(Log{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "sqrt") {
        return approximate(Sqrt{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "asin") {
        return approximate(Asin{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "acos") {
        return approximate(Acos{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "tan") {
        return approximate(Tan{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "abs") {
        return approximate(Abs{}, argument, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    throw std::invalid_argument("Unknown certified approximation operator; expected tanh, sigmoid, softplus, atan, exp, sin, cos, sqr, rec, log, sqrt, asin, acos, tan or abs.");
}

//! \brief Resolve an explicit Python name for a binary certified approximation.
template<class M>
M approximate_binary_named(const std::string& op, const M& left, const M& right,
                           ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth,
                    const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth) {
    if (op == "min") {
        return approximate(Min{}, left, right, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "max") {
        return approximate(Max{}, left, right, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "div") {
        return approximate(Div{}, left, right, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    throw std::invalid_argument("Unknown certified binary approximation operator; expected min, max or div.");
}

//! \brief Resolve an explicit Python name for an integer-graded certified approximation.
template<class M>
M approximate_graded_named(const std::string& op, const M& argument, Int parameter,
                           ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth,
                    const std::optional<BoundingSelection>& bounding_method, SizeType subdivision_depth) {
    if (op == "pow") {
        return approximate(Pow{}, argument, parameter, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    if (op == "root") {
        return approximate(Root{}, argument, parameter, method, approximation_degree, certificate_depth, bounding_method, subdivision_depth);
    }
    throw std::invalid_argument("Unknown certified integer-graded approximation operator; expected pow or root.");
}

//! \brief Bind configured full-domain and subbox range queries using the native C++ dispatcher.
template<class M>
void export_configured_ranges(pybind11::module& module) {
    module.def("configured_range", [](const M& model, const PolynomialModelConfiguration& configuration) {
        return configured_range(model, configuration);
    }, pybind11::arg("model"), pybind11::arg("configuration"));
    if constexpr (requires(const M& model) { model.models(); } || requires(const M& model) { model.model(); }) {
        module.def("configured_range", [](const M& model, const BoxDomainType& subbox, const PolynomialModelConfiguration& configuration) {
            return configured_range(model, subbox, configuration);
        }, pybind11::arg("model"), pybind11::arg("subbox"), pybind11::arg("configuration"));
    } else {
        using Raw = typename M::RawFloatType;
        module.def("configured_range", [](const M& model, const PythonBindingDetail::NormalizedEndpointPairs<Raw>& endpoints,
                                          const PolynomialModelConfiguration& configuration) {
            return configured_range(model, PhysicalTaylorPythonDetail::normalized_endpoint_box(model, endpoints), configuration);
        }, pybind11::arg("model"), pybind11::arg("subbox"), pybind11::arg("configuration"));
        if constexpr (Same<Raw, FloatDP>) {
            module.def("configured_range", [](const M& model, const Box<Interval<Raw>>& subbox, const PolynomialModelConfiguration& configuration) {
                return configured_range(model, subbox, configuration);
            }, pybind11::arg("model"), pybind11::arg("subbox"), pybind11::arg("configuration"));
        }
    }
}

//! \brief Export the same operator-name dispatcher for each registered model.
template<class M>
void export_approximation_overloads(pybind11::module& module) {
    module.def("approximate", &approximate_named<M>, pybind11::arg("op"), pybind11::arg("argument"),
               pybind11::arg("method"), pybind11::arg("degree"), pybind11::arg("certificate_depth") = 4u,
               pybind11::arg("bounding_method") = pybind11::none(), pybind11::arg("subdivision_depth") = 0u,
               "Certified approximation in the input model's native basis. "
               "Operators: tanh, sigmoid, softplus, atan, exp, sin, cos, sqr, rec, log, sqrt, asin, acos, tan, abs.");
    module.def("approximate", &approximate_binary_named<M>, pybind11::arg("op"), pybind11::arg("left"), pybind11::arg("right"),
               pybind11::arg("method"), pybind11::arg("degree"), pybind11::arg("certificate_depth") = 4u,
               pybind11::arg("bounding_method") = pybind11::none(), pybind11::arg("subdivision_depth") = 0u,
               "Certified minimum, maximum or division of two models. The degree and certificate depth apply to the absolute value of their half-difference (min/max) or the reciprocal of the right operand (div).");
    module.def("approximate", &approximate_graded_named<M>, pybind11::arg("op"), pybind11::arg("argument"), pybind11::arg("parameter"),
               pybind11::arg("method"), pybind11::arg("degree"), pybind11::arg("certificate_depth") = 4u,
               pybind11::arg("bounding_method") = pybind11::none(), pybind11::arg("subdivision_depth") = 0u,
               "Certified integer power or real integer root. The parameter is the exponent for pow and the order for root.");
    if constexpr (ConfiguredPolynomialDetail::ConfigurableModel<M>) {
        // Reuse the audited operator-name dispatchers; validate the stored
        // basis before forwarding the other two mathematical choices.
        module.def("approximate", [](const std::string& op, const M& argument, const PolynomialModelConfiguration& configuration,
                                     DegreeType requested_degree, SizeType certificate_depth) {
            ConfiguredPolynomialDetail::check_basis(argument, configuration);
            return approximate_named(op, argument, configuration.approximation_method(), requested_degree, certificate_depth,
                                     configuration.bounding_selection(), configuration.subdivision_depth());
        }, pybind11::arg("op"), pybind11::arg("argument"), pybind11::arg("configuration"), pybind11::arg("degree"),
           pybind11::arg("certificate_depth") = 4u);
        module.def("approximate", [](const std::string& op, const M& left, const M& right, const PolynomialModelConfiguration& configuration,
                                     DegreeType requested_degree, SizeType certificate_depth) {
            ConfiguredPolynomialDetail::check_basis(left, configuration);
            ConfiguredPolynomialDetail::check_basis(right, configuration);
            return approximate_binary_named(op, left, right, configuration.approximation_method(), requested_degree, certificate_depth,
                                            configuration.bounding_selection(), configuration.subdivision_depth());
        }, pybind11::arg("op"), pybind11::arg("left"), pybind11::arg("right"), pybind11::arg("configuration"), pybind11::arg("degree"),
           pybind11::arg("certificate_depth") = 4u);
        module.def("approximate", [](const std::string& op, const M& argument, Int parameter, const PolynomialModelConfiguration& configuration,
                                     DegreeType requested_degree, SizeType certificate_depth) {
            ConfiguredPolynomialDetail::check_basis(argument, configuration);
            return approximate_graded_named(op, argument, parameter, configuration.approximation_method(), requested_degree, certificate_depth,
                                            configuration.bounding_selection(), configuration.subdivision_depth());
        }, pybind11::arg("op"), pybind11::arg("argument"), pybind11::arg("parameter"), pybind11::arg("configuration"), pybind11::arg("degree"),
           pybind11::arg("certificate_depth") = 4u);
        export_configured_ranges<M>(module);
    }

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
            return PolynomialApproximationDetail::model_constant(prototype, value); }, pybind11::arg("dimension"), pybind11::arg("value"), pybind11::arg("precision"))
        .def("precision", &M::precision)
        .def("argument_size", &M::argument_size)
        .def("degree", &M::degree)
        .def("number_of_terms", [](const M& model) {
            if constexpr (requires { model.expansion(); }) {
                return model.expansion().number_of_terms();
            } else {
                return model.number_of_terms();
            }
        })
        .def("error", [](const M& model) -> E { return model.error(); })
        .def("set_error", [](M& model, const E& error) { model.set_error(error); })
        .def("range", [](const M& model) { return model.range(); })
        .def("range", [](const M& model, const BoundingPolicy& policy, SizeType subdivision_depth) { return model.range(policy, subdivision_depth); }, pybind11::arg("policy"), pybind11::arg("subdivision_depth") = 0u)
        .def("range", [](const M& model, BoundingMethod method, SizeType subdivision_depth) { return model.range(method, subdivision_depth); }, pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u);
    PhysicalTaylorPythonDetail::bind_normalized_subbox_ranges(cls);
    PhysicalTaylorPythonDetail::bind_native_coefficients(cls);
    cls.def("create_zero", &M::create_zero,
            "Create an independent zero model with the same dimension and properties.");
    cls.def("clear", &M::clear,
            "Replace the polynomial and remainder with zero, preserving dimension and properties.");
    PhysicalTaylorPythonDetail::bind_native_scalar_arithmetic(cls);
    PhysicalTaylorPythonDetail::bind_native_scalar_elementary(module, cls);
    PhysicalTaylorPythonDetail::bind_simplification_lifecycle(cls);
    cls.def("norm", &M::norm,
            "Native sum of coefficient magnitudes plus uniform remainder.");
    cls.def("radius", &M::radius,
            "Native radius bound using the model's coefficient and remainder conventions.");
    if constexpr (requires(const M& model) { model.expansion(); }) {
        cls.def("keys", [](const M& model) {
            std::vector<MultiIndex> indices;
            const auto& expansion = model.expansion();
            indices.reserve(expansion.number_of_terms());
            for (auto iter = expansion.begin(); iter != expansion.end(); ++iter) {
                indices.push_back(iter->index());
            }
            return indices; }, "Detached sparse indices of the stored polynomial terms.");
    } else {
        // Dense Bernstein controls are not sparse monomial/Chebyshev modes.
        cls.def("degrees", [](const M& model) { return model.polynomial().degrees(); })
            .def("number_of_controls", &M::number_of_terms,
                 "Dense control tensor cardinality, including zero controls.");
    }
    cls.def("sweep", [](M& model) -> M& { return model.sweep(); }, pybind11::return_value_policy::reference_internal, "Sweep using the stored native policy.");
    module.def("norm", [](const M& model) { return norm(model); });
    // Reuse the native DP/MP policy types registered by Algebra.
    using S = typename M::PropertiesType;
    cls.def(pybind11::init<SizeType, S>(), pybind11::arg("dimension"), pybind11::arg("sweeper"))
        .def_static("coordinate", [](SizeType dimension, SizeType index, S sweeper) { return M::coordinate(dimension, index, sweeper); }, pybind11::arg("dimension"), pybind11::arg("index"), pybind11::arg("sweeper"))
        .def_static("constant", [](SizeType dimension, const X& value, S sweeper) {
            const M prototype(dimension, sweeper);
            return PolynomialApproximationDetail::model_constant(prototype, value); }, pybind11::arg("dimension"), pybind11::arg("value"), pybind11::arg("sweeper"))
        .def("sweeper", &M::properties)
        .def("set_sweeper", [](M& model, const S& sweeper) {
            PhysicalTaylorPythonDetail::require_matching_policy_precision(model, sweeper);
            model.set_properties(sweeper); })
        .def("sweep", [](M& model, const S& sweeper) -> M& {
            PhysicalTaylorPythonDetail::require_matching_policy_precision(model, sweeper);
            return model.sweep(sweeper); }, pybind11::arg("sweeper"), pybind11::return_value_policy::reference_internal, "Sweep once with the supplied policy, without replacing the stored policy.");
    module.def("evaluate", [](const M& model, const Vector<X>& point) { return evaluate(model, point); });
}

//! \brief Expose native normalized relations on compatible unit domains.
//! \details Refinement encloses common total selections, not necessarily
//! a subset of both inputs. Incompatibility is a sufficient certificate.
template<class M>
void export_normalized_relations(pybind11::module& module) {
    const auto require_compatible = [](const M& first, const M& second) {
        if (first.argument_size() != second.argument_size()) {
            throw std::invalid_argument("Normalized Taylor relations require matching argument dimensions.");
        }
        if (!(first.precision() == second.precision())) {
            throw std::invalid_argument("Normalized Taylor relations require matching precision.");
        }
    };
    module.def("same", [](const M& first, const M& second) { return first.argument_size() == second.argument_size() && first.precision() == second.precision() && same(first, second); }, pybind11::arg("first"), pybind11::arg("second"), "Compare dimension, precision, polynomial representation and uniform remainder.");
    module.def("refines", [require_compatible](const M& first, const M& second) {
        require_compatible(first, second);
        return refines(first, second); }, pybind11::arg("first"), pybind11::arg("second"), "Sufficient certificate of inclusion of represented functions.");
    module.def("inconsistent", [require_compatible](const M& first, const M& second) {
        require_compatible(first, second);
        return inconsistent(first, second); }, pybind11::arg("first"), pybind11::arg("second"), "Certify absence of a common total selection; false is inconclusive.");
    module.def("refinement", [require_compatible](const M& first, const M& second) {
        require_compatible(first, second);
        return refinement(first, second); }, pybind11::arg("first"), pybind11::arg("second"), "Enclose every common total selection; not necessarily a subset of both inputs. "
                                                                                                                                         "Certified incompatibility may raise an exception. Not pointwise intersection.");
}

//! \brief Expose native normalized domain operations without changing coefficient type.
//! \details Expose the polynomial-only derivative and exact-polynomial checked
//! derivative under distinct names, rather than silently discarding an input error.
template<class M>
void export_normalized_calculus(pybind11::module& module) {
    using X = typename M::ValidatedNumericType;
    module.def("embed_error", [](const M& model) { return embed_error(model); }, pybind11::arg("model"), "Append one normalized error variable and replace the uniform remainder by its linear term.");
    module.def("discard_variables", [](const M& model, const std::vector<SizeType>& indices) {
        Array<SizeType> discarded(indices.size());
        for (SizeType i = 0u; i != indices.size(); ++i) {
            if (indices[i] >= model.argument_size() || (i != 0u && indices[i-1u] >= indices[i])) {
                throw std::invalid_argument("Discarded variables must be valid, strictly increasing coordinate indices.");
            }
            discarded[i] = indices[i];
        }
        return discard_variables(model, discarded); }, pybind11::arg("model"), pybind11::arg("indices"), "Remove normalized coordinates, enclosing discarded terms in the uniform remainder.");
    module.def("embed", [](SizeType before, const M& model, SizeType after) { return embed(before, model, after); }, pybind11::arg("before"), pybind11::arg("model"), pybind11::arg("after"));
    module.def("partial_evaluate", [](const M& model, SizeType index, const X& value) { return model.checked_partial_evaluate(index, value); }, pybind11::arg("model"), pybind11::arg("index"), pybind11::arg("value"));
    module.def("compose", [](const M& outer, const std::vector<M>& inner, const std::optional<BoundingSelection>& method, SizeType subdivision_depth) { return outer.checked_compose(inner, method, subdivision_depth); }, pybind11::arg("outer"), pybind11::arg("inner"), pybind11::arg("method") = pybind11::none(), pybind11::arg("subdivision_depth") = 0u, "Compose native models after certifying their inner ranges. An empty input denotes a zero-dimensional source domain.");
    using ModelList = PythonBindingDetail::NormalizedCompositionList<M>;
    module.def("compose", [](const ModelList& outer, const ModelList& inner, const std::optional<BoundingSelection>& method, SizeType subdivision_depth) {
        const auto result = checked_compose_vector(outer, inner, method, subdivision_depth);
        std::vector<M> outputs;
        outputs.reserve(result.size());
        for (SizeType i = 0u; i != result.size(); ++i) {
            outputs.push_back(result[i]);
        }
        return outputs; }, pybind11::arg("outer"), pybind11::arg("inner"), pybind11::arg("method") = pybind11::none(), pybind11::arg("subdivision_depth") = 0u, "Compose a list of native models with one common inner-domain certificate. An empty input denotes a zero-dimensional source domain.");
    // Geometry registers the exact DP box but not the exact MP box.
    // Accept native exact endpoints for both precisions without routing MP through DP.
    using Raw = typename M::RawFloatType;
    using Axis = Interval<Raw>;
    using Subbox = Box<Axis>;
    module.def("restriction", [](const M& model, const PythonBindingDetail::NormalizedEndpointPairs<Raw>& endpoints) { return model.restriction(PhysicalTaylorPythonDetail::normalized_endpoint_box(model, endpoints)); }, pybind11::arg("model"), pybind11::arg("subbox"), "Pull back an exact normalized subbox given by endpoint pairs.");
    if constexpr (Same<Raw, FloatDP>) {
        module.def("restriction", [](const M& model, const Subbox& subbox) { return model.restriction(subbox); }, pybind11::arg("model"), pybind11::arg("subbox"));
    }
    module.def("split", [](const M& model, SizeType index) {
        if (index >= model.argument_size()) {
            throw std::invalid_argument("Splitting requires a valid normalized coordinate.");
        }
        return pybind11::make_tuple(split(model, index, SplitPart::LOWER), split(model, index, SplitPart::UPPER)); }, pybind11::arg("model"), pybind11::arg("index"), "Return the two native models reparameterized onto the normalized unit domain.");
    module.def("polynomial_derivative", [](const M& model, SizeType index) { return model.polynomial_derivative(index); }, pybind11::arg("model"), pybind11::arg("index"), "Derivative of the stored polynomial only; ignores the input uniform remainder.");
    module.def("checked_derivative", [](const M& model, SizeType index) { return model.checked_derivative(index); }, pybind11::arg("model"), pybind11::arg("index"), "Certified derivative for an exact finite polynomial (zero remainder, singleton coefficients).");
    module.def("polynomial_gradient", [](const M& model, const Vector<X>& point) { return model.polynomial_gradient(point); }, pybind11::arg("model"), pybind11::arg("point"), "Bounds on the gradient of the stored normalized polynomial.");
    module.def("checked_gradient", [](const M& model, const Vector<X>& point) { return model.checked_gradient(point); }, pybind11::arg("model"), pybind11::arg("point"), "Bounds on the gradient of an exact normalized polynomial.");
    module.def("antiderivative", [](const M& model, SizeType index) {
        return antiderivative(model, index); }, pybind11::arg("model"), pybind11::arg("index"), "Primitive anchored at zero in the selected normalized coordinate.");
}

//! \brief Python owns the concrete object returned by the single typed factory dispatch.
template<class C>
void export_configured_factory(pybind11::module& module, const char* name) {
    using Factory = ConfiguredPolynomialModelFactory<C>;
    using PR = typename Factory::PrecisionType;
    using S = typename Factory::PropertiesType;
    using F = typename TaylorModel<ValidatedTag, C>::RawFloatType;
    auto cls = pybind11::class_<Factory>(module, name);
    const auto own = [](auto&& model) -> pybind11::object {
        return pybind11::cast(std::forward<decltype(model)>(model));
    };
    cls.def(pybind11::init<PolynomialModelConfiguration, S>(), pybind11::arg("configuration"), pybind11::arg("sweeper"))
        .def(pybind11::init([](PolynomialModelConfiguration configuration, PR precision) {
            return Factory(std::move(configuration), TrivialSweeper<F>(precision));
        }), pybind11::arg("configuration"), pybind11::arg("precision"))
        .def("configuration", [](const Factory& factory) { return factory.configuration(); })
        .def("sweeper", &Factory::properties)
        .def("precision", &Factory::precision)
        .def("create_zero_model", [own](const Factory& factory, SizeType dimension) {
            return factory.create_zero_model(dimension, own);
        }, pybind11::arg("dimension"))
        .def("create_zero", [own](const Factory& factory, const BoxDomainType& domain) {
            return factory.create_zero(domain, own);
        }, pybind11::arg("domain"))
        .def("create_coordinate", [own](const Factory& factory, const BoxDomainType& domain, SizeType index) {
            return factory.create_coordinate(domain, index, own);
        }, pybind11::arg("domain"), pybind11::arg("index"))
        .def("create_identity", [own](const Factory& factory, const BoxDomainType& domain) {
            return factory.create_identity(domain, own);
        }, pybind11::arg("domain"))
        .def("create_zeros", [own](const Factory& factory, SizeType result_size, const BoxDomainType& domain) {
            return factory.create_zeros(result_size, domain, own);
        }, pybind11::arg("result_size"), pybind11::arg("domain"));
}

//! \brief Expose explicit certified changes of basis without changing the coefficient family.
template<class C>
void export_basis_conversions(pybind11::module& module) {
    using T = TaylorModel<ValidatedTag, C>;
    using H = ChebyshevModel<ValidatedTag, C>;
    using B = BernsteinModel<ValidatedTag, C>;
    module.def("to_chebyshev_model", [](const T& model) { return to_chebyshev_model(model); }, pybind11::arg("model"));
    module.def("to_taylor_model", [](const H& model) { return to_taylor_model(model); }, pybind11::arg("model"));
    module.def("to_chebyshev_patch", [](const ScaledFunctionPatch<T>& patch) { return to_chebyshev_patch(patch); }, pybind11::arg("patch"));
    module.def("to_taylor_patch", [](const ScaledFunctionPatch<H>& patch) { return to_taylor_patch(patch); }, pybind11::arg("patch"));
    module.def("to_chebyshev_patch", [](const VectorScaledFunctionPatch<T>& patch) { return to_chebyshev_patch(patch); }, pybind11::arg("patch"));
    module.def("to_taylor_patch", [](const VectorScaledFunctionPatch<H>& patch) { return to_taylor_patch(patch); }, pybind11::arg("patch"));
    module.def("to_bernstein_model", [](const T& model) { return to_bernstein_model(model); }, pybind11::arg("model"));
    module.def("to_bernstein_patch", [](const ScaledFunctionPatch<T>& patch) { return to_bernstein_patch(patch); }, pybind11::arg("patch"));
    module.def("to_bernstein_patch", [](const VectorScaledFunctionPatch<T>& patch) { return to_bernstein_patch(patch); }, pybind11::arg("patch"));
    module.def("to_bernstein_model", [](const H& model) { return to_bernstein_model(model); }, pybind11::arg("model"));
    module.def("to_bernstein_patch", [](const ScaledFunctionPatch<H>& patch) { return to_bernstein_patch(patch); }, pybind11::arg("patch"));
    module.def("to_bernstein_patch", [](const VectorScaledFunctionPatch<H>& patch) { return to_bernstein_patch(patch); }, pybind11::arg("patch"));
    module.def("to_taylor_model", [](const B& model) { return to_taylor_model(model); }, pybind11::arg("model"));
    module.def("to_taylor_patch", [](const ScaledFunctionPatch<B>& patch) { return to_taylor_patch(patch); }, pybind11::arg("patch"));
    module.def("to_taylor_patch", [](const VectorScaledFunctionPatch<B>& patch) { return to_taylor_patch(patch); }, pybind11::arg("patch"));
    module.def("to_chebyshev_model", [](const B& model) { return to_chebyshev_model(model); }, pybind11::arg("model"));
    module.def("to_chebyshev_patch", [](const ScaledFunctionPatch<B>& patch) { return to_chebyshev_patch(patch); }, pybind11::arg("patch"));
    module.def("to_chebyshev_patch", [](const VectorScaledFunctionPatch<B>& patch) { return to_chebyshev_patch(patch); }, pybind11::arg("patch"));
}

//! \brief Bind configured composition with the existing normalized sequence contract.
template<class M>
void export_configured_composition(pybind11::module& module) {
    using S = ScaledFunctionPatch<M>;
    using V = VectorScaledFunctionPatch<M>;
    using ModelList = PythonBindingDetail::NormalizedCompositionList<M>;
    module.def("configured_compose", [](const M& outer, const std::vector<M>& inner,
                                        const PolynomialModelConfiguration& configuration) {
        ConfiguredPolynomialDetail::check_basis(outer, configuration);
        return outer.checked_compose(inner, configuration.bounding_selection(), configuration.subdivision_depth());
    }, pybind11::arg("outer"), pybind11::arg("inner"), pybind11::arg("configuration"));
    module.def("configured_compose", [](const ModelList& outer, const ModelList& inner,
                                        const PolynomialModelConfiguration& configuration) {
        // An untyped empty list cannot preserve the outer model characteristics.
        if (outer.size() == 0u) {
            throw std::invalid_argument("Configured normalized composition requires a nonempty outer model list.");
        }
        ConfiguredPolynomialDetail::check_basis(outer[0], configuration);
        const auto result = checked_compose_vector(outer, inner, configuration.bounding_selection(), configuration.subdivision_depth());
        std::vector<M> outputs;
        outputs.reserve(result.size());
        for (SizeType i = 0u; i != result.size(); ++i) {
            outputs.push_back(result[i]);
        }
        return outputs;
    }, pybind11::arg("outer"), pybind11::arg("inner"), pybind11::arg("configuration"));
    module.def("configured_compose", [](const S& outer, const V& inner,
                                        const PolynomialModelConfiguration& configuration) {
        return configured_compose(outer, inner, configuration);
    }, pybind11::arg("outer"), pybind11::arg("inner"), pybind11::arg("configuration"));
    module.def("configured_compose", [](const V& outer, const V& inner,
                                        const PolynomialModelConfiguration& configuration) {
        return configured_compose(outer, inner, configuration);
    }, pybind11::arg("outer"), pybind11::arg("inner"), pybind11::arg("configuration"));
}

} // namespace

//! \brief Export normalized validated models and their common certified dispatcher.
void export_polynomial_approximation(pybind11::module& module) {
    pybind11::enum_<ApproximationMethod>(module, "ApproximationMethod")
        .value("Taylor", ApproximationMethod::Taylor)
        .value("Chebyshev", ApproximationMethod::Chebyshev)
        .value("Bernstein", ApproximationMethod::Bernstein);
    pybind11::enum_<PolynomialBasis>(module, "PolynomialBasis")
        .value("Taylor", PolynomialBasis::Taylor)
        .value("Chebyshev", PolynomialBasis::Chebyshev)
        .value("Bernstein", PolynomialBasis::Bernstein);
    pybind11::class_<PolynomialModelConfiguration>(module, "PolynomialModelConfiguration")
        .def(pybind11::init<ApproximationMethod, PolynomialBasis, BoundingSelection, SizeType>(),
             pybind11::arg("approximation"), pybind11::arg("basis"), pybind11::arg("bounding"),
             pybind11::arg("subdivision_depth") = 0u)
        .def_static("taylor", &PolynomialModelConfiguration::taylor)
        .def_static("chebyshev", &PolynomialModelConfiguration::chebyshev)
        .def_static("bernstein", &PolynomialModelConfiguration::bernstein)
        .def("approximation_method", &PolynomialModelConfiguration::approximation_method)
        .def("polynomial_basis", &PolynomialModelConfiguration::polynomial_basis)
        .def("bounding_selection", &PolynomialModelConfiguration::bounding_selection)
        .def("subdivision_depth", &PolynomialModelConfiguration::subdivision_depth);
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
    export_normalized_relations<ValidatedTaylorModelDP>(module);
    export_normalized_relations<ValidatedTaylorModelMP>(module);
    export_normalized_relations<ValidatedBoundsTaylorModelDP>(module);
    export_normalized_relations<ValidatedBoundsTaylorModelMP>(module);
    export_normalized_relations<ValidatedIntervalTaylorModelDP>(module);
    export_normalized_relations<ValidatedIntervalTaylorModelMP>(module);
    export_normalized_model<ValidatedBoundsChebyshevModelDP>(module, "ValidatedBoundsChebyshevModelDP");
    export_approximation_overloads<ValidatedBoundsChebyshevModelDP>(module);
    export_normalized_calculus<ValidatedBoundsChebyshevModelDP>(module);
    export_normalized_relations<ValidatedBoundsChebyshevModelDP>(module);
    export_normalized_model<ValidatedBoundsChebyshevModelMP>(module, "ValidatedBoundsChebyshevModelMP");
    export_approximation_overloads<ValidatedBoundsChebyshevModelMP>(module);
    export_normalized_calculus<ValidatedBoundsChebyshevModelMP>(module);
    export_normalized_relations<ValidatedBoundsChebyshevModelMP>(module);
    export_normalized_model<ValidatedIntervalChebyshevModelDP>(module, "ValidatedIntervalChebyshevModelDP");
    export_approximation_overloads<ValidatedIntervalChebyshevModelDP>(module);
    export_normalized_calculus<ValidatedIntervalChebyshevModelDP>(module);
    export_normalized_relations<ValidatedIntervalChebyshevModelDP>(module);
    export_normalized_model<ValidatedIntervalChebyshevModelMP>(module, "ValidatedIntervalChebyshevModelMP");
    export_approximation_overloads<ValidatedIntervalChebyshevModelMP>(module);
    export_normalized_calculus<ValidatedIntervalChebyshevModelMP>(module);
    export_normalized_relations<ValidatedIntervalChebyshevModelMP>(module);    export_normalized_model<ValidatedBoundsBernsteinModelDP>(module, "ValidatedBoundsBernsteinModelDP");
    export_approximation_overloads<ValidatedBoundsBernsteinModelDP>(module);
    export_normalized_calculus<ValidatedBoundsBernsteinModelDP>(module);
    export_normalized_relations<ValidatedBoundsBernsteinModelDP>(module);
    export_normalized_model<ValidatedBoundsBernsteinModelMP>(module, "ValidatedBoundsBernsteinModelMP");
    export_approximation_overloads<ValidatedBoundsBernsteinModelMP>(module);
    export_normalized_calculus<ValidatedBoundsBernsteinModelMP>(module);
    export_normalized_relations<ValidatedBoundsBernsteinModelMP>(module);
    export_normalized_model<ValidatedIntervalBernsteinModelDP>(module, "ValidatedIntervalBernsteinModelDP");
    export_approximation_overloads<ValidatedIntervalBernsteinModelDP>(module);
    export_normalized_calculus<ValidatedIntervalBernsteinModelDP>(module);
    export_normalized_relations<ValidatedIntervalBernsteinModelDP>(module);
    export_normalized_model<ValidatedIntervalBernsteinModelMP>(module, "ValidatedIntervalBernsteinModelMP");
    export_approximation_overloads<ValidatedIntervalBernsteinModelMP>(module);
    export_normalized_calculus<ValidatedIntervalBernsteinModelMP>(module);
    export_normalized_relations<ValidatedIntervalBernsteinModelMP>(module);
}

//! \brief Register physical overloads after the corresponding Python classes exist.
void export_physical_approximation(pybind11::module& module) {
    export_approximation_overloads<ValidatedScalarMultivariateTaylorFunctionModelDP>(module);
    export_approximation_overloads<ValidatedScalarMultivariateTaylorFunctionModelMP>(module);
    export_approximation_overloads<ValidatedScalarMultivariateBoundsTaylorFunctionModelDP>(module);
    export_approximation_overloads<ValidatedScalarMultivariateBoundsTaylorFunctionModelMP>(module);
    export_approximation_overloads<ScaledFunctionPatch<ValidatedIntervalTaylorModelDP>>(module);
    export_approximation_overloads<ScaledFunctionPatch<ValidatedIntervalTaylorModelMP>>(module);
    export_approximation_overloads<ScaledFunctionPatch<ValidatedBoundsChebyshevModelDP>>(module);
    export_approximation_overloads<ScaledFunctionPatch<ValidatedBoundsChebyshevModelMP>>(module);
    export_approximation_overloads<ScaledFunctionPatch<ValidatedIntervalChebyshevModelDP>>(module);
    export_approximation_overloads<ScaledFunctionPatch<ValidatedIntervalChebyshevModelMP>>(module);
    export_approximation_overloads<ScaledFunctionPatch<ValidatedBoundsBernsteinModelDP>>(module);
    export_approximation_overloads<ScaledFunctionPatch<ValidatedBoundsBernsteinModelMP>>(module);
    export_approximation_overloads<ScaledFunctionPatch<ValidatedIntervalBernsteinModelDP>>(module);
    export_approximation_overloads<ScaledFunctionPatch<ValidatedIntervalBernsteinModelMP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedBoundsTaylorModelDP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedBoundsTaylorModelMP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedIntervalTaylorModelDP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedIntervalTaylorModelMP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedBoundsChebyshevModelDP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedBoundsChebyshevModelMP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedIntervalChebyshevModelDP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedIntervalChebyshevModelMP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedBoundsBernsteinModelDP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedBoundsBernsteinModelMP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedIntervalBernsteinModelDP>>(module);
    export_configured_ranges<VectorScaledFunctionPatch<ValidatedIntervalBernsteinModelMP>>(module);
    export_configured_factory<Bounds<FloatDP>>(module, "ConfiguredPolynomialModelFactoryBoundsDP");
    export_basis_conversions<Bounds<FloatDP>>(module);
    export_configured_factory<Bounds<FloatMP>>(module, "ConfiguredPolynomialModelFactoryBoundsMP");
    export_basis_conversions<Bounds<FloatMP>>(module);
    export_configured_factory<UpperInterval<FloatDP>>(module, "ConfiguredPolynomialModelFactoryIntervalDP");
    export_basis_conversions<UpperInterval<FloatDP>>(module);
    export_configured_factory<UpperInterval<FloatMP>>(module, "ConfiguredPolynomialModelFactoryIntervalMP");
    export_basis_conversions<UpperInterval<FloatMP>>(module);
    export_configured_composition<ValidatedBoundsTaylorModelDP>(module);
    export_configured_composition<ValidatedBoundsTaylorModelMP>(module);
    export_configured_composition<ValidatedIntervalTaylorModelDP>(module);
    export_configured_composition<ValidatedIntervalTaylorModelMP>(module);
    export_configured_composition<ValidatedBoundsChebyshevModelDP>(module);
    export_configured_composition<ValidatedBoundsChebyshevModelMP>(module);
    export_configured_composition<ValidatedIntervalChebyshevModelDP>(module);
    export_configured_composition<ValidatedIntervalChebyshevModelMP>(module);
    export_configured_composition<ValidatedBoundsBernsteinModelDP>(module);
    export_configured_composition<ValidatedBoundsBernsteinModelMP>(module);
    export_configured_composition<ValidatedIntervalBernsteinModelDP>(module);
    export_configured_composition<ValidatedIntervalBernsteinModelMP>(module);
}

} // namespace Ariadne
