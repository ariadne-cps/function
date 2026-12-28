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
#include <utility>
#include <vector>

#include <pybind11/stl.h>

#include "algebra/matrix.hpp"
#include "algebra/multi_index.hpp"
#include "function/bounding_method.hpp"
#include "function/declarations.hpp"
#include "geometry/declarations.hpp"

#include "algebra-utilities.hpp"

namespace Ariadne::PythonBindingDetail {

//! \brief Explicit list/tuple of native endpoint pairs, not a generic sequence-like box.
template<class Raw>
struct NormalizedEndpointPairs : std::vector<std::pair<Raw, Raw>> {};

} // namespace Ariadne::PythonBindingDetail

namespace pybind11::detail {

template<class Raw>
struct type_caster<Ariadne::PythonBindingDetail::NormalizedEndpointPairs<Raw>>
    : list_caster<Ariadne::PythonBindingDetail::NormalizedEndpointPairs<Raw>, std::pair<Raw, Raw>> {
    using Base = list_caster<Ariadne::PythonBindingDetail::NormalizedEndpointPairs<Raw>, std::pair<Raw, Raw>>;

    bool load(handle src, bool convert) {
        if (!src || !(PyList_Check(src.ptr()) || PyTuple_Check(src.ptr()))) {
            return false;
        }
        // Do not probe a DP box or its implicit list of intervals/dictionaries
        // through a generic STL sequence caster. Only pairs select this route.
        for (auto item: reinterpret_borrow<sequence>(src)) {
            if (!(PyList_Check(item.ptr()) || PyTuple_Check(item.ptr()))) {
                return false;
            }
        }
        return Base::load(src, convert);
    }
};

} // namespace pybind11::detail

namespace Ariadne {
namespace PhysicalTaylorPythonDetail {

//! \brief Expose native normalized coefficients on scalar models and physical patches.
//! \details Coefficients are returned by value. Explicit replacement edits the
//! represented polynomial, rather than approximating the previous function;
//! the uniform remainder is not changed. Validate shape and precision before
//! accessing or mutating the expansion.
template<class Patch>
void bind_native_coefficients(pybind11::class_<Patch>& cls) {
    using C = typename Patch::CoefficientType;
    cls.def("__getitem__", [](const Patch& patch, const MultiIndex& index) -> C {
        if (index.size() != patch.argument_size()) {
            throw std::invalid_argument("Taylor coefficient index has the wrong dimension.");
        }
        return patch[index];
    });
    cls.def("__setitem__", [](Patch& patch, const MultiIndex& index, const C& coefficient) {
        if (index.size() != patch.argument_size()) {
            throw std::invalid_argument("Taylor coefficient index has the wrong dimension.");
        }
        if (!(coefficient.precision() == patch.precision())) {
            throw std::invalid_argument("Taylor coefficient requires matching precision.");
        }
        if constexpr (requires { patch.set_coefficient(index, coefficient); }) {
            patch.set_coefficient(index, coefficient);
        } else if constexpr (requires { patch.model().set_coefficient(index, coefficient); }) {
            patch.model().set_coefficient(index, coefficient);
        } else {
            patch.expansion().set(index, coefficient);
        }
    });
}

//! \brief Expose the common coefficient access and physical zero lifecycle.
template<class Patch>
void bind_coefficient_lifecycle(pybind11::class_<Patch>& cls) {
    bind_native_coefficients(cls);
    cls.def("create_zero", [](const Patch& patch) { return Patch(patch.domain(), patch.model().create_zero()); }, "Create an independent zero patch with the same physical domain and properties.");
    cls.def("clear", [](Patch& patch) { patch.model().clear(); }, "Replace the polynomial and remainder with zero, preserving domain and properties.");
}

//! \brief Reject policies that would mix native coefficient precisions.
template<class Patch, class Properties>
void require_matching_policy_precision(const Patch& patch, const Properties& properties) {
    if (!(patch.precision() == properties.precision())) {
        throw std::invalid_argument("Sweeping policy requires matching precision.");
    }
}

//! \brief Share native scalar and vector simplification and remainder lifecycle.
//! \details Explicit sweeping is one-off; setting properties changes the
//! stored policy. Both operations require matching native precision.
template<class Patch>
void bind_simplification_lifecycle(pybind11::class_<Patch>& cls) {
    cls.def("simplify", [](Patch& patch) -> Patch& { return patch.simplify(); }, pybind11::return_value_policy::reference_internal, "Simplify using the stored policy and preserve the represented enclosure.");
    cls.def("clobber", &Patch::clobber, pybind11::return_value_policy::reference_internal,
            "Discard the uniform remainder explicitly; this does not preserve the original enclosure.");
    using Properties = typename Patch::PropertiesType;
    cls.def("properties", &Patch::properties);
    cls.def("set_properties", [](Patch& patch, const Properties& properties) {
        require_matching_policy_precision(patch, properties);
        patch.set_properties(properties); }, pybind11::arg("properties"));
    cls.def("simplify", [](Patch& patch, const Properties& properties) -> Patch& {
        require_matching_policy_precision(patch, properties);
        return patch.simplify(properties); }, pybind11::arg("properties"), pybind11::return_value_policy::reference_internal, "Simplify once using the supplied policy, without replacing the stored policy.");
}

//! \brief Bind representation equality and sufficient certificates of inclusion and incompatibility.
//! \details For Interval patches, incompatibility means there is no common total
//! selection on the common domain, not that every pointwise image is disjoint.
//! A negative certificate is inconclusive. Require compatible numerical
//! characteristics before calling the native predicates.
template<class Patch, bool IsVector = false>
void bind_physical_relation_predicates(pybind11::module& module) {
    const auto require_compatible = [](const Patch& first, const Patch& second) {
        if (!(first.precision() == second.precision())) {
            throw std::invalid_argument("Physical Taylor relations require matching precision.");
        }
        if constexpr (IsVector) {
            if (first.result_size() != second.result_size()) {
                throw std::invalid_argument("Physical Taylor relations require matching result dimensions.");
            }
        }
    };
    module.def("same", [](const Patch& first, const Patch& second) { return first.precision() == second.precision() && same(first, second); }, pybind11::arg("first"), pybind11::arg("second"), "Compare the domain, precision, polynomial representation and uniform remainder.");
    module.def("refines", [require_compatible](const Patch& first, const Patch& second) {
        require_compatible(first, second);
        // The native vector predicate is componentwise, including for empty vectors.
        // Check the domain separately so that vacuous component inclusion is not enough.
        if (!subset(second.domain(), first.domain())) {
            return false;
        }
        return refines(first, second); }, pybind11::arg("first"), pybind11::arg("second"), "Sufficient certificate that the first enclosure is contained in the second on the second domain.");
    module.def("inconsistent", [require_compatible](const Patch& first, const Patch& second) {
        require_compatible(first, second);
        return inconsistent(first, second); }, pybind11::arg("first"), pybind11::arg("second"), "Certify that no total common selection exists on the common domain. "
                                                                                                                                                   "This does not certify disjointness of all pointwise images; false is inconclusive.");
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
        return refinement(first, second); }, pybind11::arg("first"), pybind11::arg("second"), "Enclose every common total selection; not necessarily a subset of both inputs. "
                                                                                                                               "Certified incompatibility at a point may raise an exception. "
                                                                                                                               "Not a pointwise intersection operation supporting empty fibres.");
}

//! \brief Construct physical scalar patches without changing the native model.
//! \details The model uses normalized coordinates; the exact physical domain
//! must have the same dimension. Precision-only construction uses a trivial
//! sweeper; both precisions also accept their native sweeper type.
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
            }),
            pybind11::arg("domain"), pybind11::arg("model"));
    cls.def(pybind11::init([](const D& domain, PR precision) {
                return Patch(domain, TrivialSweeper<Raw>(precision));
            }),
            pybind11::arg("domain"), pybind11::arg("precision"));
    using Properties = typename Patch::PropertiesType;
    cls.def(pybind11::init<const D&, Properties>(),
            pybind11::arg("domain"), pybind11::arg("sweeper"));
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
            }),
            pybind11::arg("result_size"), pybind11::arg("domain"), pybind11::arg("precision"));
    using Properties = typename Patch::PropertiesType;
    cls.def(pybind11::init<SizeType, const D&, Properties>(),
            pybind11::arg("result_size"), pybind11::arg("domain"), pybind11::arg("sweeper"));
    cls.def(pybind11::init<SizeType, const Scalar&>(),
            pybind11::arg("result_size"), pybind11::arg("component"));
}

//! \brief Resolve the precision or explicit sweeper into the native factory policy.
template<class Patch, class Control>
auto named_factory_properties(const Control& factory_control) -> typename Patch::PropertiesType {
    if constexpr (Same<Control, typename Patch::PrecisionType>) {
        return TrivialSweeper<typename Patch::ModelType::RawFloatType>(factory_control);
    } else {
        return factory_control;
    }
}

//! \brief Register the same scalar factories for precision and explicit sweeper controls.
template<class Patch, class Control>
void bind_scalar_named_factories(pybind11::class_<Patch>& cls, const char* control_name) {
    using D = typename Patch::DomainType;
    using X = typename Patch::NumericType;
    cls.def_static("zero", [](const D& physical_box, Control factory_control) { return Patch::zero(physical_box, named_factory_properties<Patch>(factory_control)); }, pybind11::arg("domain"), pybind11::arg(control_name));
    cls.def_static("unit_ball", [](const D& physical_box, Control factory_control) { return Patch::unit_ball(physical_box, named_factory_properties<Patch>(factory_control)); }, pybind11::arg("domain"), pybind11::arg(control_name));
    cls.def_static("coordinate", [](const D& physical_box, SizeType coordinate_index, Control factory_control) {
        if (coordinate_index >= physical_box.dimension()) {
            throw std::invalid_argument("Physical coordinate index is outside the domain dimension.");
        }
        return Patch::coordinate(physical_box, coordinate_index, named_factory_properties<Patch>(factory_control)); }, pybind11::arg("domain"), pybind11::arg("index"), pybind11::arg(control_name));
    cls.def_static("constant", [](const D& physical_box, const X& constant_value, Control factory_control) { return Patch::constant(physical_box, constant_value, named_factory_properties<Patch>(factory_control)); }, pybind11::arg("domain"), pybind11::arg("value"), pybind11::arg(control_name));
}

//! \brief Register native vector identity and constant factories.
template<class Patch, class Control>
void bind_vector_named_factories(pybind11::class_<Patch>& cls, const char* control_name) {
    using D = typename Patch::DomainType;
    using X = typename Patch::NumericType;
    cls.def_static("identity", [](const D& physical_box, Control factory_control) { return Patch::identity(physical_box, named_factory_properties<Patch>(factory_control)); }, pybind11::arg("domain"), pybind11::arg(control_name));
    if constexpr (AnInterval<X>) {
        // Algebra does not yet register native Interval vectors. Adapt
        // the Python sequence without changing the native coefficient type.
        cls.def_static("constant", [](const D& physical_box, const std::vector<X>& component_values, Control factory_control) {
            auto properties = named_factory_properties<Patch>(factory_control);
            for (const auto& component_value : component_values) {
                if (!(component_value.precision() == properties.precision())) {
                    throw std::invalid_argument("Physical vector constant requires matching precision.");
                }
            }
            Vector<X> native_values(component_values.size(), X(0u, properties.precision()));
            for (SizeType component_index = 0u; component_index != component_values.size(); ++component_index) {
                native_values[component_index] = component_values[component_index];
            }
            return Patch::constant(physical_box, native_values, properties); }, pybind11::arg("domain"), pybind11::arg("values"), pybind11::arg(control_name), "Construct a vector constant from native intervals with matching precision.");
    } else {
        cls.def_static("constant", [](const D& physical_box, const Vector<X>& component_values, Control factory_control) { return Patch::constant(physical_box, component_values, named_factory_properties<Patch>(factory_control)); }, pybind11::arg("domain"), pybind11::arg("values"), pybind11::arg(control_name));
    }
}

//! \brief Expose named factories uniformly on each ordinary scalar patch.
template<class Patch>
void bind_scalar_factories(pybind11::class_<Patch>& cls) {
    using PR = typename Patch::PrecisionType;
    bind_scalar_named_factories<Patch, PR>(cls, "precision");
    bind_scalar_named_factories<Patch, typename Patch::PropertiesType>(cls, "sweeper");
}

//! \brief Expose named factories uniformly on each ordinary vector patch.
template<class Patch>
void bind_vector_factories(pybind11::class_<Patch>& cls) {
    using PR = typename Patch::PrecisionType;
    bind_vector_named_factories<Patch, PR>(cls, "precision");
    bind_vector_named_factories<Patch, typename Patch::PropertiesType>(cls, "sweeper");
}

//! \brief Export the native owning single-valued function snapshot.
//! \details The generic function interface exposes argument dimension rather
//! than the exact physical box. Evaluation must respect the original patch domain.
//! Patches with interval-valued evaluation must not be registered here;
//! interval coefficient storage alone does not determine the numeric contract.
template<class Patch>
void bind_single_valued_function_snapshot(pybind11::class_<Patch>& cls) {
    static_assert(!AnInterval<typename Patch::NumericType>);
    cls.def("function", &Patch::function,
            "Copy the patch into a validated single-valued function; respect its original physical domain.");
}

//! \brief Compose an effective multivariate function with native physical patches.
//! \details Retain the native model of the inner patch and check dimension.
//! Do not add a generic validated-outer overload here: type erasure can hide
//! a restricted physical domain, unlike checked concrete patch composition.
template<class Patch>
void bind_effective_outer_composition(pybind11::module& module) {
    module.def("compose", [](const EffectiveScalarMultivariateFunction& outer_function, const Patch& inner_patch) {
        if (outer_function.argument_size() != inner_patch.result_size()) {
            throw std::invalid_argument("Physical Taylor composition requires matching dimensions.");
        }
        return compose(ValidatedScalarMultivariateFunction(outer_function), inner_patch); }, pybind11::arg("outer"), pybind11::arg("inner"));
    module.def("compose", [](const EffectiveVectorMultivariateFunction& outer_function, const Patch& inner_patch) {
        if (outer_function.argument_size() != inner_patch.result_size()) {
            throw std::invalid_argument("Physical Taylor composition requires matching dimensions.");
        }
        return compose(ValidatedVectorMultivariateFunction(outer_function), inner_patch); }, pybind11::arg("outer"), pybind11::arg("inner"));
}

//! \brief Register scalar model arithmetic using the native numeric type.
template<class S>
void bind_native_scalar_arithmetic(pybind11::class_<S>& cls) {
    using X = typename S::NumericType;
    cls
        .def("__pos__", [](const S& f) { return +f; }, pybind11::is_operator())
        .def("__neg__", [](const S& f) { return -f; }, pybind11::is_operator())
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
}

//! \brief Register physical vector arithmetic using the native numeric type.
template<class P>
void bind_physical_vector_arithmetic(pybind11::class_<P>& cls) {
    using X = typename P::NumericType;
    using S = ScaledFunctionPatch<typename P::ModelType>;
    const auto require_compatible = [](const P& vector_patch, const S& scalar_patch) {
        if (vector_patch.argument_size() != scalar_patch.argument_size()) {
            throw std::invalid_argument("Physical vector scaling requires matching argument dimensions.");
        }
        if (!(vector_patch.precision() == scalar_patch.precision())) {
            throw std::invalid_argument("Physical vector scaling requires matching precision.");
        }
    };
    cls
        .def("__mul__", [require_compatible](const P& f, const S& g) {
            require_compatible(f, g);
            return f * g; }, pybind11::is_operator())
        .def("__rmul__", [require_compatible](const P& f, const S& g) {
            require_compatible(f, g);
            return g * f; }, pybind11::is_operator())
        .def("__truediv__", [require_compatible](const P& f, const S& g) {
            require_compatible(f, g);
            return f / g; }, pybind11::is_operator())
        .def("__add__", [](const P& f, const P& g) { return f + g; }, pybind11::is_operator())
        .def("__sub__", [](const P& f, const P& g) { return f - g; }, pybind11::is_operator())
        .def("__neg__", [](const P& f) { return -f; }, pybind11::is_operator())
        .def("__mul__", [](const P& f, const X& scalar) { return f * scalar; }, pybind11::is_operator())
        .def("__rmul__", [](const P& f, const X& scalar) { return scalar * f; }, pybind11::is_operator())
        .def("__truediv__", [](const P& f, const X& scalar) { return f / scalar; }, pybind11::is_operator());
}

//! \brief Register native matrix images of physical vector patches.
//! \details Interval matrices use a temporary nested sequence boundary until
//! Algebra registers their native Python type. Both paths use the same
//! matrix-patch product. An empty sequence denotes zero output rows.
template<class Patch>
void bind_physical_linear_image(pybind11::class_<Patch>& cls) {
    using X = typename Patch::NumericType;
    const auto apply_matrix = [](const Patch& patch, const Matrix<X>& matrix) {
        if (matrix.column_size() != patch.result_size()) {
            throw std::invalid_argument("Physical linear image requires matching matrix columns and result dimension.");
        }
        if (!(matrix.zero_element().precision() == patch.precision())) {
            throw std::invalid_argument("Physical linear image requires matching precision.");
        }
        return matrix * patch;
    };
    if constexpr (AnInterval<X>) {
        cls.def("linear_image", [apply_matrix](const Patch& patch, const std::vector<std::vector<X>>& rows) {
            for (const auto& matrix_row : rows) {
                if (matrix_row.size() != patch.result_size()) {
                    throw std::invalid_argument("Physical linear image requires matching matrix columns and result dimension.");
                }
                for (const auto& entry : matrix_row) {
                    if (!(entry.precision() == patch.precision())) {
                        throw std::invalid_argument("Physical linear image requires matching precision.");
                    }
                }
            }
            Matrix<X> native_matrix(rows.size(), patch.result_size(), X(0u, patch.precision()));
            for (SizeType row_index = 0u; row_index != rows.size(); ++row_index) {
                for (SizeType column_index = 0u; column_index != patch.result_size(); ++column_index) {
                    native_matrix.at(row_index, column_index) = rows[row_index][column_index];
                }
            }
            return apply_matrix(patch, native_matrix); }, pybind11::arg("matrix"), "Native Interval matrix image; pass rows of matching-precision intervals. Empty rows list means zero output dimension.");
    } else {
        cls.def("linear_image", apply_matrix, pybind11::arg("matrix"));
    }
}

//! \brief Return detached physical components and check compatibility on replacement.
template<class P, class S>
void bind_physical_vector_components(pybind11::class_<P>& cls) {
    cls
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
        });
}

//! \brief Register native elementary operations without selecting a new approximation policy.
template<class S>
void bind_native_scalar_elementary(pybind11::module& module, pybind11::class_<S>& cls) {
    cls.def("__abs__", [](const S& f) { return abs(f); });
    cls.def("__pow__", [](const S& f, Int exponent) { return pow(f, exponent); }, pybind11::is_operator());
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
}

//! \brief Register physical norm and the explicit outward DP codomain enclosure.
//! \details The norm is the coefficient magnitude sum plus uniform error
//! (maximum over vector components), not the exact supremum of the function.
//! The codomain uses the exact DP box convention even for MP patches;
//! range() is the native-precision numerical enclosure.
template<class Patch>
void bind_physical_norm_and_codomain(pybind11::module& module, pybind11::class_<Patch>& cls) {
    cls.def("codomain", &Patch::codomain,
            "Outward exact DP codomain enclosure; use range() for native-precision bounds.");
    module.def("norm", [](const Patch& patch) { return norm(patch); }, pybind11::arg("model"), "Native coefficient magnitude bound plus uniform remainder (component maximum for vectors).");
}

//! \brief Adapt exact normalized endpoint pairs without narrowing MP endpoints to DP.
//! \details Used by both restriction and certified subbox bounding.
template<class M>
auto normalized_endpoint_box(const M& model,
                             const std::vector<std::pair<typename M::RawFloatType, typename M::RawFloatType>>& endpoints) {
    using Axis = Interval<typename M::RawFloatType>;
    const auto pr = endpoints.empty() ? model.precision() : endpoints.front().first.precision();
    Box<Axis> subbox(endpoints.size(), Axis(-1, 1, pr));
    for (SizeType i = 0u; i != endpoints.size(); ++i) {
        const auto& [lower, upper] = endpoints[i];
        if (!(lower.precision() == pr && upper.precision() == pr)) {
            throw std::invalid_argument("Exact subbox endpoints must share a precision.");
        }
        subbox[i] = Axis(lower, upper);
    }
    return subbox;
}

//! \brief Expose exact normalized subbox bounding with the native endpoint type.
//! \details Register endpoint sequences before the DP Box overload: Geometry
//! also permits implicit list-to-Box conversion. Preserve the existing DP box
//! and list-of-intervals input, without letting it intercept endpoint pairs.
template<class M>
void bind_normalized_subbox_ranges(pybind11::class_<M>& cls) {
    using Raw = typename M::RawFloatType;
    cls.def("range", [](const M& model, const PythonBindingDetail::NormalizedEndpointPairs<Raw>& endpoints, BoundingMethod method, SizeType subdivision_depth) { return model.range(normalized_endpoint_box(model, endpoints), method, subdivision_depth); }, pybind11::arg("subbox"), pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u, "Certified range on a normalized subbox specified by native exact endpoint pairs.");
    cls.def("range", [](const M& model, const PythonBindingDetail::NormalizedEndpointPairs<Raw>& endpoints, const BoundingPolicy& policy, SizeType subdivision_depth) { return model.range(normalized_endpoint_box(model, endpoints), policy, subdivision_depth); }, pybind11::arg("subbox"), pybind11::arg("policy"), pybind11::arg("subdivision_depth") = 0u, "Intersection of selected certified ranges on a normalized subbox specified by native exact endpoint pairs.");
    if constexpr (Same<Raw, FloatDP>) {
        cls.def("range", [](const M& model, const Box<Interval<Raw>>& subbox, BoundingMethod method, SizeType subdivision_depth) { return model.range(subbox, method, subdivision_depth); }, pybind11::arg("subbox"), pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u, "Certified range on an exact normalized subbox.");
        cls.def("range", [](const M& model, const Box<Interval<Raw>>& subbox, const BoundingPolicy& policy, SizeType subdivision_depth) { return model.range(subbox, policy, subdivision_depth); }, pybind11::arg("subbox"), pybind11::arg("policy"), pybind11::arg("subdivision_depth") = 0u, "Intersection of selected certified ranges on an exact normalized subbox.");
    }
}

//! \brief Register the same certified bounding methods for every physical patch.
//! \details Adapt only the Python result container when the native box type
//! is not registered. The numerical range computation is unchanged.
template<class Patch, class Adapter>
void bind_physical_ranges(pybind11::class_<Patch>& cls, Adapter adapt_range) {
    cls.def("range", [adapt_range](const Patch& patch) { return adapt_range(patch.range()); });
    cls.def("range", [adapt_range](const Patch& patch, BoundingMethod method, SizeType subdivision_depth) { return adapt_range(patch.range(method, subdivision_depth)); }, pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u, "Certified range on the full physical domain.");
    cls.def("range", [adapt_range](const Patch& patch, const BoundingPolicy& policy, SizeType subdivision_depth) { return adapt_range(patch.range(policy, subdivision_depth)); }, pybind11::arg("policy"), pybind11::arg("subdivision_depth") = 0u, "Intersection of selected certified ranges on the full physical domain.");
    cls.def("range", [adapt_range](const Patch& patch, const typename Patch::DomainType& subbox, BoundingMethod method, SizeType subdivision_depth) { return adapt_range(patch.range(subbox, method, subdivision_depth)); }, pybind11::arg("subbox"), pybind11::arg("method"), pybind11::arg("subdivision_depth") = 0u, "Certified range on an exact physical subbox.");
    cls.def("range", [adapt_range](const Patch& patch, const typename Patch::DomainType& subbox, const BoundingPolicy& policy, SizeType subdivision_depth) { return adapt_range(patch.range(subbox, policy, subdivision_depth)); }, pybind11::arg("subbox"), pybind11::arg("policy"), pybind11::arg("subdivision_depth") = 0u, "Intersection of selected certified ranges on an exact physical subbox.");
}

//! \brief Preserve the registered native scalar interval or vector box result.
template<class Patch>
void bind_physical_ranges(pybind11::class_<Patch>& cls) {
    bind_physical_ranges(cls, [](const typename Patch::RangeType& enclosure) { return enclosure; });
}

//! \brief Export physical splitting and full-box vector restriction for every registered representation.
template<class M>
void bind_physical_partition_operations(pybind11::module& module) {
    using S = ScaledFunctionPatch<M>;
    using V = VectorScaledFunctionPatch<M>;
    const auto bind_split = [&module]<class Patch>() {
        module.def("split", [](const Patch& model, SizeType index) {
            if (index >= model.argument_size()) {
                throw std::invalid_argument("Physical splitting requires a valid coordinate.");
            }
            const auto children = split(model, index);
            return pybind11::make_tuple(children.first, children.second); }, pybind11::arg("model"), pybind11::arg("index"));
    };
    bind_split.template operator()<S>();
    bind_split.template operator()<V>();
    module.def("restriction", [](const V& model, const BoxDomainType& subbox) { return restriction(model, subbox); });
}

//! \brief Register native physical restriction, embedding and integral calculus.
template<class Patch>
void bind_physical_calculus(pybind11::module& module, pybind11::class_<Patch>& cls) {
    using X = typename Patch::NumericType;
    using D = typename Patch::DomainType;
    cls.def("restriction", [](const Patch& patch, const D& subbox) {
        return restriction(patch, subbox);
    });
    module.def("partial_evaluate", [](const Patch& patch, SizeType coordinate_index, const X& value) {
        if (coordinate_index >= patch.argument_size()) {
            throw std::invalid_argument("Partial evaluation requires a valid physical coordinate.");
        }
        if (!(value.precision() == patch.precision())) {
            throw std::invalid_argument("Partial evaluation requires matching precision.");
        }
        return partial_evaluate(patch, coordinate_index, value);
    });
    module.def("antiderivative", [](const Patch& patch, SizeType coordinate_index) {
        if (coordinate_index >= patch.argument_size()) {
            throw std::invalid_argument("Antiderivative requires a valid physical coordinate.");
        }
        return antiderivative(patch, coordinate_index);
    });
    module.def("antiderivative", [](const Patch& patch, SizeType coordinate_index, const X& anchor) {
        if (coordinate_index >= patch.argument_size()) {
            throw std::invalid_argument("Antiderivative requires a valid physical coordinate.");
        }
        if (!(anchor.precision() == patch.precision())) {
            throw std::invalid_argument("Antiderivative requires matching precision.");
        }
        return antiderivative(patch, coordinate_index, anchor);
    });
    module.def("embed", [](const D& before, const Patch& patch, const D& after) {
        return embed(before, patch, after);
    });
}

//! \brief Register native polynomial and checked physical derivatives.
template<class Patch>
void bind_physical_derivative_models(pybind11::module& module) {
    module.def("polynomial_derivative", [](const Patch& patch, SizeType coordinate_index) { return polynomial_derivative(patch, coordinate_index); }, pybind11::arg("model"), pybind11::arg("index"), "Derivative of the stored polynomial, not of its uniform remainder.");
    module.def("checked_derivative", [](const Patch& patch, SizeType coordinate_index) { return checked_derivative(patch, coordinate_index); }, pybind11::arg("model"), pybind11::arg("index"), "Certified derivative of an exact finite polynomial.");
}

//! \brief Scalar differential evaluation returns native validated derivative bounds.
template<class Patch>
void bind_physical_scalar_differential(pybind11::module& module) {
    using B = typename Patch::ModelType::ValidatedNumericType;
    bind_physical_derivative_models<Patch>(module);
    module.def("polynomial_gradient", [](const Patch& patch, const Vector<B>& point) { return patch.polynomial_gradient(point); }, pybind11::arg("model"), pybind11::arg("point"));
    module.def("checked_gradient", [](const Patch& patch, const Vector<B>& point) { return patch.checked_gradient(point); }, pybind11::arg("model"), pybind11::arg("point"));
}

//! \brief Vector differential evaluation returns native validated derivative bounds.
template<class Patch>
void bind_physical_vector_differential(pybind11::module& module) {
    using B = typename Patch::ModelType::ValidatedNumericType;
    bind_physical_derivative_models<Patch>(module);
    module.def("polynomial_jacobian", [](const Patch& patch, const Vector<B>& point) { return patch.polynomial_jacobian(point); }, pybind11::arg("model"), pybind11::arg("point"));
    module.def("checked_jacobian", [](const Patch& patch, const Vector<B>& point) { return patch.checked_jacobian(point); }, pybind11::arg("model"), pybind11::arg("point"));
}

//! \brief Register joins on a shared domain and products of independent domains.
template<class S, class P>
void bind_physical_join_combine(pybind11::module& module) {
    module.def("join", [](const S& first, const S& second) { return join(first, second); });
    module.def("join", [](const S& first, const P& second) { return join(first, second); });
    module.def("join", [](const P& first, const S& second) { return join(first, second); });
    module.def("join", [](const P& first, const P& second) { return join(first, second); });
    module.def("combine", [](const S& first, const S& second) { return combine(first, second); });
    module.def("combine", [](const S& first, const P& second) { return combine(first, second); });
    module.def("combine", [](const P& first, const S& second) { return combine(first, second); });
    module.def("combine", [](const P& first, const P& second) { return combine(first, second); });
}

//! \brief Register checked concrete composition, retaining the native patch representation.
template<class Outer, class Inner>
void bind_checked_physical_composition(pybind11::module& module) {
    module.def("compose", [](const Outer& outer_patch, const Inner& inner_patch) {
        if (outer_patch.argument_size() != inner_patch.result_size()) {
            throw std::invalid_argument("Physical Taylor composition requires matching dimensions.");
        }
        if (!(outer_patch.precision() == inner_patch.precision())) {
            throw std::invalid_argument("Physical Taylor composition requires matching precision.");
        }
        return compose(outer_patch, inner_patch); }, pybind11::arg("outer"), pybind11::arg("inner"), "Compose concrete patches only if the inner certified codomain is contained in the outer domain.");
}

} // namespace PhysicalTaylorPythonDetail
} // namespace Ariadne

#endif /* ARIADNE_PYTHON_ARIADNE_UTILITIES_HPP */
