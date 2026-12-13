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
    SizeType dimension, SizeType coordinate, SizeType result_size,
    typename M::PropertiesType properties,
    const Vector<typename M::NumericType>& values,
    const IntervalDomainType& interval, const BoxDomainType& box) {
    { M::zeros(result_size, dimension, properties) } -> std::same_as<Vector<M>>;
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

} // namespace Ariadne

#endif
