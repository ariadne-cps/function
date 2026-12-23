/***************************************************************************
 *            function/polynomial_model_concepts.hpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Function.  If not, see <https://www.gnu.org/licenses/>.
 */

/** @file function/polynomial_model_concepts.hpp
 *  @brief Additive capability contracts for polynomial models.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_CONCEPTS_HPP
#define ARIADNE_POLYNOMIAL_MODEL_CONCEPTS_HPP

#include <concepts>

#include "algebra/vector.hpp"
#include "function/bounding_method.hpp"
#include "function/domain.hpp"
#include "numeric/numeric.hpp"
#include "utility/array.hpp"

namespace Ariadne {

//! \brief Construction and structural queries on the normalized unit box.
//! \details The coordinate denotes the mathematical coordinate in [-1,1],
//! regardless of the internal polynomial basis. Properties are basis-specific.
template<class M>
concept PolynomialModelConstruction = requires(
    const M& model, SizeType dimension, SizeType coordinate,
    typename M::PropertiesType properties, typename M::NumericType value) {
    typename M::Paradigm;
    typename M::PrecisionType;
    { M(dimension, properties) } -> std::same_as<M>;
    { M::zero(dimension, properties) } -> std::same_as<M>;
    { M::constant(dimension, value, properties) } -> std::same_as<M>;
    { M::coordinate(dimension, coordinate, properties) } -> std::same_as<M>;
    { model.create_zero() } -> std::same_as<M>;
    { model.create_constant(value) } -> std::same_as<M>;
    { model.create_coordinate(coordinate) } -> std::same_as<M>;
    model.argument_size();
    model.degree();
    model.domain();
    model.precision();
    model.properties();
};

//! \brief Closed model arithmetic and arithmetic with numeric scalars.
template<class M>
concept PolynomialModelArithmetic = requires(
    const M& a, const M& b, typename M::NumericType scalar) {
    { +a } -> std::same_as<M>;
    { -a } -> std::same_as<M>;
    { a + b } -> std::same_as<M>;
    { a - b } -> std::same_as<M>;
    { a * b } -> std::same_as<M>;
    { a / b } -> std::same_as<M>;
    { a + scalar } -> std::same_as<M>;
    { a - scalar } -> std::same_as<M>;
    { a * scalar } -> std::same_as<M>;
    { a / scalar } -> std::same_as<M>;
    { scalar + a } -> std::same_as<M>;
    { scalar - a } -> std::same_as<M>;
    { scalar * a } -> std::same_as<M>;
    { scalar / a } -> std::same_as<M>;
    { sqr(a) } -> std::same_as<M>;
    { pow(a, 2u) } -> std::same_as<M>;
};

//! \brief Evaluation of a model using its native validated numeric argument.
//! \details This is a syntactic capability, not a proof of numerical validity.
template<class M>
concept PolynomialModelEvaluation = requires(
    const M& model, const Vector<typename M::ValidatedNumericType>& point) {
    evaluate(model, point);
};

//! \brief Range, norm and uniform remainder operations for validated models.
//! \details A range must contain the values of all represented functions on
//! the domain. The numeric error type represents a nonnegative uniform bound.
template<class M>
concept PolynomialModelValidatedRange = requires(
    M& model, const M& constant_model, typename M::ErrorType error) {
    requires std::same_as<typename M::Paradigm, ValidatedTag>;
    constant_model.range();
    constant_model.norm();
    constant_model.error();
    model.set_error(error);
};

//! \brief Required selectable bounding contract for validated polynomial backends.
//! \details Native preserves the representation's ordinary bounding algorithm;
//! Bernstein and Combined support subdivision on the full normalized domain or a subbox.
template<class M>
concept PolynomialModelSelectableRange = PolynomialModelValidatedRange<M> && requires(
                                                                                 const M& model, const Box<Interval<typename M::RawFloatType>>& subbox, BoundingMethod method, SizeType depth) {
    { model.range(method) } -> std::same_as<typename M::RangeType>;
    { model.range(method, depth) } -> std::same_as<typename M::RangeType>;
    { model.range(subbox, method) } -> std::same_as<typename M::RangeType>;
    { model.range(subbox, method, depth) } -> std::same_as<typename M::RangeType>;
};

//! \brief Composition and substitution, with the usual domain preconditions.
template<class M>
concept PolynomialModelComposition = requires(
    const M& model, const Vector<M>& arguments,
    SizeType coordinate, typename M::NumericType value) {
    { compose(model, arguments) } -> std::same_as<M>;
    { partial_evaluate(model, coordinate, value) } -> std::same_as<M>;
};

//! \brief Domain subdivision and embedding on normalized coordinates.
template<class M>
concept PolynomialModelDomainOperations = requires(
    const M& model, SizeType coordinate, SizeType dimension) {
    split(model, coordinate);
    { embed(dimension, model, dimension) } -> std::same_as<M>;
};

//! \brief Polynomial differentiation and integration operations.
//! \details Differentiation of a polynomial part does not bound derivatives
//! of an arbitrary unknown uniform remainder. Callers must respect this
//! limitation; the concept intentionally makes no stronger claim.
template<class M>
concept PolynomialModelCalculus = requires(const M& model, SizeType coordinate) {
    { derivative(model, coordinate) } -> std::same_as<M>;
    { antiderivative(model, coordinate) } -> std::same_as<M>;
};

//! \brief Simplification using a model's own approximation properties.
template<class M>
concept PolynomialModelSimplification = requires(
    M& model, typename M::PropertiesType properties) {
    { model.sweep() } -> std::same_as<M&>;
    { model.simplify() } -> std::same_as<M&>;
    { model.simplify(properties) } -> std::same_as<M&>;
};

//! \brief Elementary functions, subject to their mathematical domain checks.
template<class M>
concept PolynomialModelElementaryFunctions = requires(const M& model) {
    { exp(model) } -> std::same_as<M>;
    { log(model) } -> std::same_as<M>;
    { sqrt(model) } -> std::same_as<M>;
    { sin(model) } -> std::same_as<M>;
    { cos(model) } -> std::same_as<M>;
    { tan(model) } -> std::same_as<M>;
    { tanh(model) } -> std::same_as<M>;
};

//! \brief Relations between sets of functions represented by validated models.
template<class M>
concept PolynomialModelValidatedRelations = requires(const M& a, const M& b) {
    requires std::same_as<typename M::Paradigm, ValidatedTag>;
    consistent(a, b);
    inconsistent(a, b);
    refines(a, b);
    { refinement(a, b) } -> std::same_as<M>;
};

//! \brief Lifecycle of a model, including creation of an uncertain zero.
//! \details Clear and assignment keep the argument domain and properties;
//! swap exchanges all model state. The ball represents a uniform error.
template<class M>
concept PolynomialModelLifecycle = requires(
    M& a, M& b, const M& model, typename M::NumericType value,
    typename M::ErrorType error) {
    { model.create() } -> std::same_as<M>;
    { model.create_ball(error) } -> std::same_as<M>;
    { a = value } -> std::same_as<M&>;
    a.clear();
    a.swap(b);
    same(model, model);
};

//! \brief Construct vectors of normalized models and affine scalings.
//! \details Scaling maps each normalized coordinate to its supplied
//! physical interval; the model domain remains the normalized unit box.
template<class M>
concept PolynomialModelVectorConstruction = requires(
    SizeType dimension, SizeType coordinate, SizeType result_count,
    typename M::PropertiesType properties,
    const Vector<typename M::NumericType>& values,
    const IntervalDomainType& interval, const BoxDomainType& box) {
    { M::zeros(result_count, dimension, properties) } -> std::same_as<Vector<M>>;
    { M::constants(dimension, values, properties) } -> std::same_as<Vector<M>>;
    { M::coordinates(dimension, properties) } -> std::same_as<Vector<M>>;
    { M::scaling(dimension, coordinate, interval, properties) } -> std::same_as<M>;
    { M::scalings(box, properties) } -> std::same_as<Vector<M>>;
};

//! \brief Pointwise order operations for validated models.
//! \details The returned model must represent the pointwise absolute value,
//! minimum or maximum even where a branch changes within the domain.
template<class M>
concept PolynomialModelOrderOperations = requires(const M& a, const M& b) {
    requires std::same_as<typename M::Paradigm, ValidatedTag>;
    { abs(a) } -> std::same_as<M>;
    { min(a, b) } -> std::same_as<M>;
    { max(a, b) } -> std::same_as<M>;
};

//! \brief Recondition a validated model by adding or abstracting variables.
//! \details The embedded error is an extra normalized coordinate. Discarding
//! variables must include all possible values over those coordinates; the
//! variable list is strictly increasing and contains valid indices.
template<class M>
concept PolynomialModelReconditioning = requires(
    const M& model, const Array<SizeType>& variables) {
    requires std::same_as<typename M::Paradigm, ValidatedTag>;
    { embed_error(model) } -> std::same_as<M>;
    { discard_variables(model, variables) } -> std::same_as<M>;
};

//! \brief Control approximation properties and apply explicit sweeping.
//! \details In a validated model, simplification must bound all discarded
//! contributions. The properties need not use the same coefficient policy
//! for different polynomial bases.
template<class M>
concept PolynomialModelAccuracyControl = requires(
    M& model, const M& constant_model, typename M::PropertiesType properties) {
    model.set_properties(properties);
    constant_model.properties();
    constant_model.tolerance();
    { model.sweep(properties) } -> std::same_as<M&>;
    { model.simplify(properties) } -> std::same_as<M&>;
};

//! \brief Scalar validated function model on a physical box.
//! \details Evaluation and differentiation use physical coordinates,
//! not the normalized coordinates of the underlying polynomial model.
//! Restriction requires a subdomain of the original domain.
template<class S>
concept PolynomialScalarFunctionModel = requires(
    const S& f, const S& g, S& mutable_model,
    const BoxDomainType& domain, SizeType coordinate,
    typename S::PropertiesType properties, typename S::NumericType value,
    const Vector<typename S::NumericType>& argument) {
    requires std::same_as<typename S::Paradigm, ValidatedTag>;
    { S(domain, properties) } -> std::same_as<S>;
    { S::zero(domain, properties) } -> std::same_as<S>;
    { S::constant(domain, value, properties) } -> std::same_as<S>;
    { S::coordinate(domain, coordinate, properties) } -> std::same_as<S>;
    { f.create_zero() } -> std::same_as<S>;
    { f.create_constant(value) } -> std::same_as<S>;
    f.domain();
    f.argument_size();
    f.result_size();
    f.range();
    f.error();
    f.precision();
    f.properties();
    evaluate(f, argument);
    { f + g } -> std::same_as<S>;
    { f - g } -> std::same_as<S>;
    { f * g } -> std::same_as<S>;
    { f / g } -> std::same_as<S>;
    { restriction(f, domain) } -> std::same_as<S>;
    split(f, coordinate);
    { partial_evaluate(f, coordinate, value) } -> std::same_as<S>;
    { mutable_model.simplify() } -> std::same_as<S&>;
};

//! \brief Vector validated function model with scalar components of type S.
//! \details Component access preserves the common physical domain.
//! Joining uses the same arguments; combining uses Cartesian product domains.
template<class V, class S>
concept PolynomialVectorFunctionModel = requires(
    const V& f, const V& g, V& mutable_model, const S& component,
    const BoxDomainType& domain, SizeType index,
    typename V::PropertiesType properties,
    const Vector<typename V::NumericType>& argument) {
    requires std::same_as<typename V::Paradigm, ValidatedTag>;
    { V(index, domain, properties) } -> std::same_as<V>;
    { V::identity(domain, properties) } -> std::same_as<V>;
    { V::constant(domain, argument, properties) } -> std::same_as<V>;
    { f.get(index) } -> std::same_as<S>;
    mutable_model.set(index, component);
    f.argument_size();
    f.result_size();
    f.domain();
    f.range();
    f.errors();
    f.properties();
    evaluate(f, argument);
    { join(component, component) } -> std::same_as<V>;
    { join(f, g) } -> std::same_as<V>;
    { combine(component, component) } -> std::same_as<V>;
    { combine(f, g) } -> std::same_as<V>;
    { restriction(f, domain) } -> std::same_as<V>;
    split(f, index);
    { mutable_model.simplify() } -> std::same_as<V&>;
};

//! \brief Composition and calculus of scalar and vector function models.
//! \details Checked composition requires that the inner codomain fits the
//! outer domain. Derivatives retain the polynomial-part limitation of
//! PolynomialModelCalculus; no derivative bound on an unknown remainder
//! is implied. Anchored integration uses the supplied physical coordinate.
template<class S, class V>
concept PolynomialFunctionModelCalculus = requires(
    const S& scalar_function, const V& vector_function,
    SizeType coordinate, typename S::NumericType anchor) {
    { compose(scalar_function, vector_function) } -> std::same_as<S>;
    { compose(vector_function, vector_function) } -> std::same_as<V>;
    { derivative(scalar_function, coordinate) } -> std::same_as<S>;
    { derivative(vector_function, coordinate) } -> std::same_as<V>;
    { antiderivative(scalar_function, coordinate) } -> std::same_as<S>;
    { antiderivative(vector_function, coordinate) } -> std::same_as<V>;
    { antiderivative(scalar_function, coordinate, anchor) } -> std::same_as<S>;
    { antiderivative(vector_function, coordinate, anchor) } -> std::same_as<V>;
};

//! \brief Compatible creation through the existing function-model factory API.
//! \details Creation from a prototype preserves its domain and properties;
//! scalar and vector results need not use the same representation internally.
template<class S, class V>
concept PolynomialFunctionModelCreation = requires(
    const S& scalar_function, const V& vector_function,
    typename S::GenericNumericType value, SizeType result_count) {
    { factory(scalar_function).create_zero() } -> std::same_as<S>;
    { factory(scalar_function).create_constant(value) } -> std::same_as<S>;
    { factory(scalar_function).create_identity() } -> std::same_as<V>;
    { factory(vector_function).create_zeros(result_count) } -> std::same_as<V>;
};

//! \brief Native Jacobian of a vector polynomial function model on physical coordinates.
//! \details For exact polynomial models, entries enclose the corresponding
//! partial derivatives. A uniform value remainder alone does not certify
//! derivatives of the represented function.
template<class V>
concept PolynomialFunctionModelJacobian = requires(
    const V& model, const Vector<typename V::NumericType>& argument) {
    model.jacobian(argument);
};

//! \brief Integration with existing generic function and model handles.
//! \details SF and VF are generic function handles; SM and VM are existing
//! type-erased model handles. This is a separate capability, not a required
//! base class of other polynomial-model concepts.
template<class S, class V, class SF, class VF, class SM, class VM>
concept PolynomialFunctionModelConversion = requires(
    const S& scalar_function, const V& vector_function,
    const SF& generic_scalar, const VF& generic_vector) {
    { SF(scalar_function) } -> std::same_as<SF>;
    { VF(vector_function) } -> std::same_as<VF>;
    { SM(scalar_function) } -> std::same_as<SM>;
    { VM(vector_function) } -> std::same_as<VM>;
    { factory(scalar_function).create(generic_scalar) } -> std::same_as<S>;
    { factory(vector_function).create(generic_vector) } -> std::same_as<V>;
};

//! \brief Gradient of the polynomial part on normalized coordinates.
//! \details For an exact polynomial, each component encloses the respective
//! partial derivative throughout the supplied interval argument. A value
//! remainder alone provides no derivative guarantee.
template<class M>
concept PolynomialModelGradient = requires(
    const M& model, const Vector<typename M::NumericType>& argument) {
    gradient(model, argument);
};

//! \brief Compatible factory creation with explicit or inherited domains.
//! \details Supplying another domain uses that domain, rather than silently
//! retaining the prototype's domain. Constant vectors have independent components.
template<class S, class V>
concept PolynomialFunctionModelFactoryDomains = requires(
    const S& scalar_function, const V& vector_function,
    const BoxDomainType& domain, SizeType result_count,
    typename S::GenericNumericType value,
    const Vector<typename S::GenericNumericType>& values) {
    { factory(scalar_function).create_constants(values) } -> std::same_as<V>;
    { factory(scalar_function).create_zero(domain) } -> std::same_as<S>;
    { factory(scalar_function).create_constant(domain, value) } -> std::same_as<S>;
    { factory(vector_function).create_zeros(domain, result_count) } -> std::same_as<V>;
    { factory(vector_function).create_constants(domain, values) } -> std::same_as<V>;
    { factory(scalar_function).create_identity(domain) } -> std::same_as<V>;
};

//! \brief Integration with existing domain-bearing generic function patches.
//! \details Patch handles preserve the physical domain, unlike unrestricted
//! generic functions. This capability imposes no concrete patch inheritance.
template<class S, class V, class SP, class VP>
concept PolynomialFunctionModelPatchConversion = requires(
    const S& scalar_function, const V& vector_function) {
    { SP(scalar_function) } -> std::same_as<SP>;
    { VP(vector_function) } -> std::same_as<VP>;
};

//! \brief Direct factory creation of coordinates, projections and compatible numbers.
//! \details The projection selects the half-open coordinate index range on
//! the supplied physical domain. F is the concrete factory, not its bound creator.
template<class F, class S, class V>
concept PolynomialFunctionModelDirectFactory = requires(
    const F& direct_factory, const BoxDomainType& domain,
    const IntervalDomainType& interval, SizeType index, Range indices,
    typename S::GenericNumericType value, typename S::PropertiesType properties) {
    { F(properties) } -> std::same_as<F>;
    { direct_factory.create_coordinate(domain, index) } -> std::same_as<S>;
    { direct_factory.create_projection(domain, indices) } -> std::same_as<V>;
    { direct_factory.create_identity(interval) } -> std::same_as<S>;
    direct_factory.create_number(value);
    { S::projection(domain, index, properties) } -> std::same_as<S>;
    { S::projection(domain, indices, properties) } -> std::same_as<V>;
    { V::projection(domain, indices, properties) } -> std::same_as<V>;
};

//! \brief Construct physical function models from normalized models of type M.
//! \details The native normalized representation is basis-specific. The
//! affine map between the domains and uniform remainder must be preserved;
//! no coefficient container or common basis is prescribed.
template<class S, class V, class M>
concept PolynomialFunctionModelNormalizedRepresentation = requires(
    S& scalar_function, V& vector_function,
    const S& constant_scalar, const V& constant_vector,
    const BoxDomainType& domain, const M& normalized,
    const Vector<M>& components, SizeType index) {
    { S(domain, normalized) } -> std::same_as<S>;
    { V(domain, components) } -> std::same_as<V>;
    constant_scalar.model();
    scalar_function.model();
    constant_vector.model(index);
    vector_function.model(index);
    constant_vector.models();
    vector_function.models();
};

//! \brief Bounds on magnitude and variation, plus the numerical accuracy hint.
//! \details Radius is an upper bound on the radius of a constant enclosure,
//! not necessarily optimal. The tolerance is an algorithmic hint, not a
//! certified approximation error.
template<class M>
concept PolynomialModelBounds = requires(const M& model) {
    model.radius();
    model.norm();
    norm(model);
    mag(model);
    model.tolerance();
};

//! \brief Export validated polynomial enclosures in physical coordinates.
//! \details The exported scalar and vector polynomials must enclose the
//! original model including its uniform remainder throughout the domain.
//! Their representation need not match the model's native basis.
template<class S, class V>
concept PolynomialFunctionModelPolynomialExport = requires(
    const S& scalar_function, const V& vector_function,
    const Vector<typename S::NumericType>& argument) {
    scalar_function.polynomial();
    vector_function.polynomials();
    evaluate(scalar_function.polynomial(), argument);
    evaluate(vector_function.polynomials()[0u], argument);
};

//! \brief Export scalar and vector models through the named generic function accessors.
//! \details Available for model representations supporting generic function
//! conversion. The returned function must preserve the value enclosure on
//! the original domain, including the uniform remainder.
template<class S, class V, class SF, class VF>
concept PolynomialFunctionModelGenericExport = requires(
    const S& scalar_function, const V& vector_function) {
    { scalar_function.function() } -> std::same_as<SF>;
    { scalar_function.generic() } -> std::same_as<SF>;
    { vector_function.function() } -> std::same_as<VF>;
    { vector_function.generic() } -> std::same_as<VF>;
};

//! \brief Point evaluation in the approximate information paradigm.
//! \details This capability describes numerical approximation only; it
//! promises neither a certified range nor a uniform error enclosure.
template<class M>
concept PolynomialModelApproximateEvaluation = requires(
    const M& model, const Vector<typename M::ApproximateNumericType>& point) {
    requires std::same_as<typename M::Paradigm, ApproximateTag>;
    evaluate(model, point);
};

} // namespace Ariadne

#endif
