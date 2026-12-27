/***************************************************************************
 *            function/function_model_mixin.hpp
 *
 *  Copyright  2011-20  Pieter Collins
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

/*! @file function/function_model_mixin.hpp
 *  \brief Mixin for concrete functions on bounded domains.
 */

#ifndef ARIADNE_FUNCTION_MODEL_MIXIN_HPP
#define ARIADNE_FUNCTION_MODEL_MIXIN_HPP

#include <concepts>
#include <cstdarg>
#include <stdexcept>
#include <iosfwd>
#include <iostream>

#include "algebra/algebra_mixin.hpp"
#include "algebra/matrix.hpp"
#include "algebra/operations.hpp"
#include "algebra/vector.hpp"
#include "function/domain.hpp"
#include "function/function.hpp"
#include "function/function_interface.hpp"
#include "function/function_mixin.hpp"
#include "function/function_model.hpp"
#include "function/function_model_interface.hpp"
#include "function/polynomial_model_evaluation.hpp"
#include "numeric/numeric.hpp"
#include "numeric/operators.hpp"

namespace Ariadne {

namespace FunctionModelReconditioningDetail {

//! \brief Forward an optional reconditioning capability without converting the model.
template<class FM>
FM* embed_native_error(const FM& model) {
    if constexpr (requires { { embed_error(model) } -> std::same_as<FM>; }) {
        return new FM(embed_error(model));
    } else {
        throw std::logic_error("Error embedding is not supported by this function model.");
    }
}

//! \brief Forward physical variable abstraction to the concrete backend.
template<class FM>
FM* discard_native_variables(const FM& model, const Array<SizeType>& axes) {
    if constexpr (requires { { discard_variables(model, axes) } -> std::same_as<FM>; }) {
        return new FM(discard_variables(model, axes));
    } else {
        throw std::logic_error("Variable abstraction is not supported by this function model.");
    }
}

} // namespace FunctionModelReconditioningDetail

/** @brief Reusable implementation of function model. */
template<class FM, class P, class SIG, class PR = DoublePrecision, class PRE = PR>
class FunctionModelMixin;
template<class FM, class P, class PR = DoublePrecision, class PRE = PR>
using ScalarMultivariateFunctionModelMixin = FunctionModelMixin<FM, P, RealScalar(RealVector), PR, PRE>;
template<class FM, class P, class PR = DoublePrecision, class PRE = PR>
using VectorMultivariateFunctionModelMixin = FunctionModelMixin<FM, P, RealVector(RealVector), PR, PRE>;

/** @brief Reusable implementation of function model. */
template<class FM, class P, class ARG, class PR, class PRE>
class FunctionModelMixin<FM, P, RealScalar(ARG), PR, PRE>
    : public FunctionMixin<FM, P, RealScalar(ARG), ScalarFunctionModelInterface<P, ARG, PR, PRE>> {
    static_assert(Same<ARG, RealScalar> or Same<ARG, RealVector>);
    using RES = RealScalar;
    using SIG = RES(ARG);
    using C = BoundedDomainType<RES>;
    using D = BoundedDomainType<ARG>;
    using X = typename FunctionModelInterface<P, SIG, PR, PRE>::NumericType;

  public:
    typedef FunctionPatchInterface<P, SIG> GenericInterface;
    typedef typename GenericInterface::ErrorType GenericErrorType;
    typedef typename GenericInterface::NormType GenericNormType;
    typedef typename GenericInterface::RangeType GenericRangeType;

  public:
    typedef FunctionModelInterface<P, SIG, PR, PRE> Interface;
    typedef typename Interface::ValueType ValueType;
    typedef typename Interface::ErrorType ErrorType;
    typedef typename Interface::NormType NormType;
    typedef typename Interface::RangeType RangeType;

  public:
    /** @brief Return a dynamically allocated copy preserving the concrete type using the concrete implementation. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _concrete_clone() const override {
        return new FM(static_cast<const FM&>(*this));
    }
    /** @brief Create a function patch with compatible characteristics. */
    ScalarFunctionPatchInterface<P, ARG>* _patch_create() const override {
        return this->_concrete_create();
    }

    /** @brief Construct a compatible copy of the supplied object. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _create_copy() const override {
        return new FM(static_cast<const FM&>(*this));
    }
    /** @brief Construct a zero object with compatible characteristics. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _create_zero() const override {
        return new FM(factory(static_cast<FM const&>(*this)).create_zero());
    }
    /** @brief Construct a constant object with the supplied value. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _create_constant(const Number<P>& c) const override {
        return new FM(factory(static_cast<FM const&>(*this)).create_constant(c));
    }
    /** @brief Construct a constant object with the supplied value. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _create_constant(const CanonicalNumericType<P, PR, PRE>& c) const override {
        return new FM(factory(static_cast<FM const&>(*this)).create_constant(c));
    }

    /** @brief Apply the supplied operation to the operands. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _apply(UnaryElementaryOperator op) const override {
        return new FM(op(static_cast<FM const&>(*this)));
    }
    /** @brief Apply the supplied operation to the operands. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _apply(GradedElementaryOperator op, Int n) const override {
        return new FM(op(static_cast<FM const&>(*this), n));
    }

    /** @brief Apply the supplied operation to the operands. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _apply(
        BinaryElementaryOperator op,
        const ElementaryAlgebraInterface<CanonicalNumericType<P, PR, PRE>>& other) const override {
        const auto* ptr = dynamic_cast<FM const*>(&other);
        ARIADNE_PRECONDITION(ptr);
        return new FM(op(static_cast<FM const&>(*this), *ptr));
    }
    /** @brief Apply the supplied operation to the operands. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _apply(
        BinaryElementaryOperator op, const CanonicalNumericType<P, PR, PRE>& value) const override {
        return new FM(op(static_cast<FM const&>(*this), value));
    }
    /** @brief Apply the operation with reversed operand order. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _rapply(
        BinaryElementaryOperator op, const CanonicalNumericType<P, PR, PRE>& value) const override {
        return new FM(op(value, static_cast<FM const&>(*this)));
    }

    /** @brief Apply the supplied operation to the operands. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _apply(
        BinaryElementaryOperator op,
        const ElementaryAlgebraInterface<Number<P>>& other) const override {
        const auto* ptr = dynamic_cast<FM const*>(&other);
        ARIADNE_PRECONDITION(ptr);
        return new FM(op(static_cast<FM const&>(*this), *ptr));
    }
    /** @brief Apply the supplied operation to the operands. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _apply(
        BinaryElementaryOperator op, const Number<P>& value) const override {
        return new FM(op(static_cast<FM const&>(*this), value));
    }
    /** @brief Apply the operation with reversed operand order. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _rapply(
        BinaryElementaryOperator op, const Number<P>& value) const override {
        return new FM(op(value, static_cast<FM const&>(*this)));
    }

    /** @brief Return the range enclosure. */
    const GenericRangeType _range() const override {
        return static_cast<GenericRangeType>(static_cast<const FM&>(*this).range());
    }
    //! \brief Dispatch selectable bounding at native precision.
    const RangeType _concrete_range_with_method(const D& subbox, BoundingMethod method, SizeType subdivision_depth) const override {
        if constexpr (Same<P, ValidatedTag> && requires(const FM& patch) {
                          static_cast<RangeType>(patch.range(subbox, method, subdivision_depth));
                      }) {
            return static_cast<RangeType>(static_cast<const FM&>(*this).range(subbox, method, subdivision_depth));
        } else {
            return Interface::_concrete_range_with_method(subbox, method, subdivision_depth);
        }
    }
    //! \brief Convert the native certified result to the generic patch range type.
    const GenericRangeType _range_with_method(const D& subbox, BoundingMethod method, SizeType subdivision_depth) const override {
        return static_cast<GenericRangeType>(this->_concrete_range_with_method(subbox, method, subdivision_depth));
    }
    /** @brief Return the component error bounds. */
    const GenericErrorType _errors() const override {
        return static_cast<const FM&>(*this).error();
    }
    /** @brief Return the error bound. */
    const GenericErrorType _error() const override {
        return static_cast<const FM&>(*this).error();
    }
    /** @brief Return the norm. */
    const GenericNormType _norm() const override {
        return static_cast<GenericNormType>(norm(static_cast<const FM&>(*this)));
    }

    /** @brief Return the stored value. */
    const ValueType _value() const override {
        return static_cast<const FM&>(*this).value();
    }
    /** @brief Return the error bound using the concrete implementation. */
    const ErrorType _concrete_error() const override {
        return static_cast<const FM&>(*this).error();
    }
    /** @brief Return the norm using the concrete implementation. */
    const NormType _concrete_norm() const override {
        return norm(static_cast<const FM&>(*this));
    }
    /** @brief Discard the error bound of the model. */
    Void _clobber() override {
        static_cast<FM&>(*this).clobber();
    }
    /** @brief Return the derivative with respect to the selected argument using the concrete implementation. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _concrete_derivative(SizeType j) const override {
        return new FM(derivative(static_cast<const FM&>(*this), j));
    }
    /** @brief Return an antiderivative with respect to the selected argument. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _antiderivative(SizeType j) const override {
        return new FM(antiderivative(static_cast<const FM&>(*this), j));
    }
    /** @brief Return an antiderivative with respect to the selected argument. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _antiderivative(SizeType j, Number<P> c) const override {
        return new FM(antiderivative(static_cast<const FM&>(*this), j, c));
    }
    /** @brief Return an antiderivative with respect to the selected argument using the concrete implementation. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _concrete_antiderivative(SizeType j, CanonicalNumericType<P, PR, PRE> c) const override {
        return new FM(antiderivative(static_cast<const FM&>(*this), j, c));
    }
    /** @brief Return the object restricted to the supplied domain. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _restriction(const BoxDomainType& d) const override {
        return new FM(restriction(static_cast<const FM&>(*this), d));
    }
    /** @brief Evaluate without checking that the argument belongs to the domain. */
    Number<P> _unchecked_evaluate(const Vector<Number<P>>& x) const override {
        return unchecked_evaluate(static_cast<const FM&>(*this), x);
    }
    /** @brief Evaluate without checking that the argument belongs to the domain. */
    CanonicalNumericType<P, DP> _unchecked_evaluate(const Vector<CanonicalNumericType<P, DP>>& x) const override {
        using Native = CanonicalNumericType<P, PR, PRE>;
        return PolynomialModelEvaluationDetail::evaluate_at_native_precision<Native>(
            x, static_cast<const FM&>(*this).precision(), [&](const Vector<Native>& native) {
                return this->_concrete_unchecked_evaluate(native);
            });
    }
    /** @brief Evaluate without checking that the argument belongs to the domain. */
    CanonicalNumericType<P, MultiplePrecision> _unchecked_evaluate(const Vector<CanonicalNumericType<P, MultiplePrecision>>& x) const override {
        using Native = CanonicalNumericType<P, PR, PRE>;
        return PolynomialModelEvaluationDetail::evaluate_at_native_precision<Native>(
            x, static_cast<const FM&>(*this).precision(), [&](const Vector<Native>& native) {
                return this->_concrete_unchecked_evaluate(native);
            });
    }
    /** @brief Evaluate without checking that the argument belongs to the domain using the concrete implementation. */
    CanonicalNumericType<P, PR, PRE> _concrete_unchecked_evaluate(const Vector<CanonicalNumericType<P, PR, PRE>>& x) const override {
        return unchecked_evaluate(static_cast<const FM&>(*this), x);
    }
    /** @brief Fix the selected argument to the supplied value. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _partial_evaluate(SizeType j, const Number<P>& c) const override {
        return heap_copy(partial_evaluate(static_cast<const FM&>(*this), j, c));
    }
    /** @brief Fix the selected argument to the supplied value using the concrete implementation. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _concrete_partial_evaluate(SizeType j, const CanonicalNumericType<P, PR, PRE>& c) const override {
        return heap_copy(partial_evaluate(static_cast<const FM&>(*this), j, c));
    }

    //! \brief Dispatch error embedding to the concrete validated multivariate patch.
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _concrete_embed_error() const override {
        if constexpr (Same<P, ValidatedTag> && Same<ARG, RealVector>) {
            return FunctionModelReconditioningDetail::embed_native_error(static_cast<const FM&>(*this));
        } else {
            throw std::logic_error("Error embedding requires a validated multivariate model.");
        }
    }
    //! \brief Dispatch variable abstraction without changing the backend or precision.
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _concrete_discard_variables(const Array<SizeType>& axes) const override {
        if constexpr (Same<P, ValidatedTag> && Same<ARG, RealVector>) {
            return FunctionModelReconditioningDetail::discard_native_variables(static_cast<const FM&>(*this), axes);
        } else {
            throw std::logic_error("Variable abstraction requires a validated multivariate model.");
        }
    }

    /** @brief Compose the outer object with the inner object. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _compose(const ScalarUnivariateFunction<P>& f) const override {
        return heap_copy(compose(f, static_cast<const FM&>(*this)));
    }
    /** @brief Compose the outer object with the inner object. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _compose(const VectorUnivariateFunction<P>& f) const override {
        return heap_copy(compose(f, static_cast<const FM&>(*this)));
    }
    /** @brief Compose without checking domain compatibility. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _unchecked_compose(const ScalarUnivariateFunction<P>& f) const override {
        return heap_copy(compose(f, static_cast<const FM&>(*this)));
    }
    /** @brief Compose without checking domain compatibility. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _unchecked_compose(const VectorUnivariateFunction<P>& f) const override {
        return heap_copy(compose(f, static_cast<const FM&>(*this)));
    }

    /** @brief Embed in the larger argument space. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _embed(const BoxDomainType& d1, const BoxDomainType& d2) const override {
        return new FM(embed(d1, static_cast<const FM&>(*this), d2));
    }
    /** @brief Test whether the first enclosure is contained in the second. */
    Bool _refines(const FunctionPatchInterface<P, SIG>& fp) const override {
        ARIADNE_PRECONDITION(dynamic_cast<const FM*>(&fp));
        return refines(static_cast<const FM&>(*this), dynamic_cast<const FM&>(fp));
    }
    /** @brief Test whether the first enclosure is contained in the second using the concrete implementation. */
    Boolean _concrete_refines(const ScalarFunctionModelInterface<P, ARG, PR, PRE>& f) const override {
        ARIADNE_PRECONDITION(dynamic_cast<const FM*>(&f));
        return refines(static_cast<const FM&>(*this), dynamic_cast<const FM&>(f));
    }
    /** @brief Test whether the enclosures cannot represent a common value using the concrete implementation. */
    Boolean _concrete_inconsistent(const ScalarFunctionModelInterface<P, ARG, PR, PRE>& f) const override {
        ARIADNE_PRECONDITION(dynamic_cast<const FM*>(&f));
        return inconsistent(static_cast<const FM&>(*this), dynamic_cast<const FM&>(f));
    }
    /** @brief Return the common refinement of the enclosures using the concrete implementation. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _concrete_refinement(const ScalarFunctionModelInterface<P, ARG, PR, PRE>& f) const override {
        ARIADNE_PRECONDITION(dynamic_cast<const FM*>(&f));
        return new FM(refinement(static_cast<const FM&>(*this), dynamic_cast<const FM&>(f)));
    }

    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const override {
        return os << static_cast<FM const&>(*this);
    }
};

/** @brief Reusable implementation of function model. */
template<class FM, class P, class ARG, class PR, class PRE>
class FunctionModelMixin<FM, P, RealVector(ARG), PR, PRE>
    : public FunctionMixin<FM, P, RealVector(ARG), VectorFunctionModelInterface<P, ARG, PR, PRE>>,
      public FunctionGetterMixin<FM, P, RealVector(ARG)> {
    using RES = RealVector;
    using SIG = RES(ARG);
    using C = BoundedDomainType<RES>;
    using D = BoundedDomainType<ARG>;
    using X = typename FunctionModelInterface<P, SIG, PR, PRE>::NumericType;

  public:
    typedef FunctionPatchInterface<P, SIG> GenericInterface;
    typedef typename GenericInterface::ErrorType GenericErrorType;
    typedef typename GenericInterface::NormType GenericNormType;
    typedef typename GenericInterface::RangeType GenericRangeType;

  public:
    typedef FunctionModelInterface<P, SIG, PR, PRE> Interface;
    typedef typename Interface::ValueType ValueType;
    typedef typename Interface::ErrorType ErrorType;
    typedef typename Interface::NormType NormType;
    typedef typename Interface::RangeType RangeType;

    typedef typename Element<FM>::Type ScalarMultivariateFunctionType;

  public:
    /** @brief Return a dynamically allocated copy preserving the concrete type using the concrete implementation. */
    virtual VectorFunctionModelInterface<P, ARG, PR, PRE>* _concrete_clone() const override { return new FM(static_cast<const FM&>(*this)); }
    /** @brief Create a function patch with compatible characteristics. */
    virtual VectorFunctionPatchInterface<P, ARG>* _patch_create() const override { return this->_concrete_create(); }
    /** @brief Return the selected component as a function patch. */
    virtual ScalarFunctionPatchInterface<P, ARG>* _patch_get(SizeType i) const override {
        return heap_copy(static_cast<const FM&>(*this)[i]);
    }
    /** @brief Return the requested element or stored value using the concrete implementation. */
    virtual ScalarFunctionModelInterface<P, ARG, PR, PRE>* _concrete_get(SizeType i) const override {
        return heap_copy(static_cast<const FM&>(*this)[i]);
    }
    /** @brief Replace the selected value. */
    virtual Void _set(SizeType i, const ScalarFunctionPatchInterface<P, ARG>& sf) override {
        if (!dynamic_cast<const typename FM::ScalarMultivariateFunctionType*>(&sf)) {
            ARIADNE_FAIL_MSG("Cannot set element of VectorMultivariateFunctionModel " << *this << " to " << sf);
        }
        static_cast<FM&>(*this).FM::set(i, dynamic_cast<const ScalarMultivariateFunctionType&>(sf));
    }
    /** @brief Replace the selected value using the concrete implementation. */
    virtual Void _concrete_set(SizeType i, const ScalarFunctionModelInterface<P, ARG, PR, PRE>& sf) override {
        if (!dynamic_cast<const typename FM::ScalarMultivariateFunctionType*>(&sf)) {
            ARIADNE_FAIL_MSG("Cannot set element of VectorMultivariateFunctionModel " << *this << " to " << sf);
        }
        static_cast<FM&>(*this).FM::set(i, dynamic_cast<const ScalarMultivariateFunctionType&>(sf));
    }
    /** @brief Return the range enclosure. */
    const GenericRangeType _range() const override {
        return static_cast<GenericRangeType>(static_cast<const FM&>(*this).range());
    }
    //! \brief Dispatch selectable bounding at native precision.
    const RangeType _concrete_range_with_method(const D& subbox, BoundingMethod method, SizeType subdivision_depth) const override {
        if constexpr (Same<P, ValidatedTag> && requires(const FM& patch) {
                          static_cast<RangeType>(patch.range(subbox, method, subdivision_depth));
                      }) {
            return static_cast<RangeType>(static_cast<const FM&>(*this).range(subbox, method, subdivision_depth));
        } else {
            return Interface::_concrete_range_with_method(subbox, method, subdivision_depth);
        }
    }
    //! \brief Convert the native certified result to the generic patch range type.
    const GenericRangeType _range_with_method(const D& subbox, BoundingMethod method, SizeType subdivision_depth) const override {
        return static_cast<GenericRangeType>(this->_concrete_range_with_method(subbox, method, subdivision_depth));
    }
    /** @brief Return the component error bounds. */
    const Vector<GenericErrorType> _errors() const override {
        return static_cast<const FM&>(*this).errors();
    }
    /** @brief Return the error bound. */
    const GenericErrorType _error() const override {
        return static_cast<const FM&>(*this).error();
    }
    /** @brief Return the norm. */
    const GenericNormType _norm() const override {
        return static_cast<GenericNormType>(norm(static_cast<const FM&>(*this)));
    }
    /** @brief Return the stored values using the concrete implementation. */
    const Vector<ValueType> _concrete_values() const override {
        return static_cast<const FM&>(*this).values();
    }
    //! \brief Read the native model precision without extracting a component.
    PR _concrete_precision() const override {
        if constexpr (requires(const FM& model) { { model.precision() } -> std::same_as<PR>; }) {
            return static_cast<const FM&>(*this).precision();
        } else {
            return Interface::_concrete_precision();
        }
    }
    /** @brief Return the component error bounds using the concrete implementation. */
    const Vector<ErrorType> _concrete_errors() const override {
        return static_cast<const FM&>(*this).errors();
    }
    /** @brief Return the error bound using the concrete implementation. */
    const ErrorType _concrete_error() const override {
        return static_cast<const FM&>(*this).error();
    }
    /** @brief Return the norm using the concrete implementation. */
    const NormType _concrete_norm() const override {
        return norm(static_cast<const FM&>(*this));
    }
    /** @brief Return the derivative with respect to the selected argument using the concrete implementation. */
    virtual VectorFunctionModelInterface<P, ARG, PR, PRE>* _concrete_derivative(SizeType j) const override {
        return new FM(derivative(static_cast<const FM&>(*this), j));
    }
    /** @brief Return an antiderivative with respect to the selected argument. */
    virtual VectorFunctionModelInterface<P, ARG, PR, PRE>* _antiderivative(SizeType j) const override {
        return new FM(antiderivative(static_cast<const FM&>(*this), j));
    }
    /** @brief Return an antiderivative with respect to the selected argument. */
    virtual VectorFunctionModelInterface<P, ARG, PR, PRE>* _antiderivative(SizeType j, Number<P> c) const override {
        return new FM(antiderivative(static_cast<const FM&>(*this), j, c));
    }
    /** @brief Return an antiderivative with respect to the selected argument using the concrete implementation. */
    virtual VectorFunctionModelInterface<P, ARG, PR, PRE>* _concrete_antiderivative(SizeType j, CanonicalNumericType<P, PR, PRE> c) const override {
        return new FM(antiderivative(static_cast<const FM&>(*this), j, c));
    }
    /** @brief Embed in the larger argument space. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _embed(const BoxDomainType& d1, const BoxDomainType& d2) const override {
        return heap_copy(embed(d1, static_cast<const FM&>(*this), d2));
    }
    /** @brief Return the object restricted to the supplied domain. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _restriction(const BoxDomainType& d) const override {
        return new FM(restriction(static_cast<const FM&>(*this), d));
    }
    /** @brief Add the supplied value or component. */
    Void _adjoin(const ScalarFunctionPatchInterface<P, ARG>& f) override {
        static_cast<FM&>(*this).FM::adjoin(dynamic_cast<const ScalarMultivariateFunctionType&>(f));
    }
    /** @brief Add the supplied value or component using the concrete implementation. */
    Void _concrete_adjoin(const ScalarFunctionModelInterface<P, ARG, PR, PRE>& f) override {
        static_cast<FM&>(*this).FM::adjoin(dynamic_cast<const ScalarMultivariateFunctionType&>(f));
    }
    /** @brief Join the operands in their natural order. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _join(const VectorFunctionPatchInterface<P, ARG>& f) const override {
        return heap_copy(join(static_cast<const FM&>(*this), dynamic_cast<const FM&>(f)));
    }
    /** @brief Join the operands in their natural order using the concrete implementation. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _concrete_join(const VectorFunctionModelInterface<P, ARG, PR, PRE>& f) const override {
        return heap_copy(join(static_cast<const FM&>(*this), dynamic_cast<const FM&>(f)));
    }
    /** @brief Combine the operands over their respective arguments. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _combine(const VectorFunctionPatchInterface<P, ARG>& f) const override {
        return heap_copy(combine(static_cast<const FM&>(*this), dynamic_cast<const FM&>(f)));
    }
    /** @brief Combine the operands over their respective arguments using the concrete implementation. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _concrete_combine(const VectorFunctionModelInterface<P, ARG, PR, PRE>& f) const override {
        return heap_copy(combine(static_cast<const FM&>(*this), dynamic_cast<const FM&>(f)));
    }
    /** @brief Evaluate without checking that the argument belongs to the domain. */
    Vector<Number<P>> _unchecked_evaluate(const Vector<Number<P>>& y) const override {
        return unchecked_evaluate(static_cast<const FM&>(*this), y);
    }
    /** @brief Evaluate without checking that the argument belongs to the domain. */
    Vector<CanonicalNumericType<P, DP>> _unchecked_evaluate(const Vector<CanonicalNumericType<P, DP>>& x) const override {
        using Native = CanonicalNumericType<P, PR, PRE>;
        return PolynomialModelEvaluationDetail::evaluate_at_native_precision<Native>(
            x, static_cast<const FM&>(*this).precision(), [&](const Vector<Native>& native) {
                return this->_concrete_unchecked_evaluate(native);
            });
    }
    /** @brief Evaluate without checking that the argument belongs to the domain. */
    Vector<CanonicalNumericType<P, MultiplePrecision>> _unchecked_evaluate(const Vector<CanonicalNumericType<P, MultiplePrecision>>& x) const override {
        using Native = CanonicalNumericType<P, PR, PRE>;
        return PolynomialModelEvaluationDetail::evaluate_at_native_precision<Native>(
            x, static_cast<const FM&>(*this).precision(), [&](const Vector<Native>& native) {
                return this->_concrete_unchecked_evaluate(native);
            });
    }
    /** @brief Evaluate without checking that the argument belongs to the domain using the concrete implementation. */
    Vector<CanonicalNumericType<P, PR, PRE>> _concrete_unchecked_evaluate(const Vector<CanonicalNumericType<P, PR, PRE>>& x) const override {
        return unchecked_evaluate(static_cast<const FM&>(*this), x);
    }
    /** @brief Compose the outer object with the inner object. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _compose(const ScalarMultivariateFunction<P>& f) const override {
        return heap_copy(compose(f, static_cast<const FM&>(*this)));
    }
    /** @brief Compose the outer object with the inner object. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _compose(const VectorMultivariateFunction<P>& f) const override {
        return heap_copy(compose(f, static_cast<const FM&>(*this)));
    }

    /** @brief Compose without checking domain compatibility. */
    ScalarFunctionModelInterface<P, ARG, PR, PRE>* _unchecked_compose(const ScalarMultivariateFunction<P>& f) const override {
        const auto& inner = static_cast<const FM&>(*this);
        if constexpr (requires { unchecked_compose(f, inner); }) {
            return heap_copy(unchecked_compose(f, inner));
        } else {
            return heap_copy(compose(f, inner));
        }
    }
    /** @brief Compose without checking domain compatibility. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _unchecked_compose(const VectorMultivariateFunction<P>& f) const override {
        const auto& inner = static_cast<const FM&>(*this);
        if constexpr (requires { unchecked_compose(f, inner); }) {
            return heap_copy(unchecked_compose(f, inner));
        } else {
            return heap_copy(compose(f, inner));
        }
    }

    /** @brief Fix the selected argument to the supplied value. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _partial_evaluate(SizeType j, const Number<P>& c) const override {
        return heap_copy(partial_evaluate(static_cast<const FM&>(*this), j, c));
    }
    /** @brief Fix the selected argument to the supplied value using the concrete implementation. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _concrete_partial_evaluate(SizeType j, const CanonicalNumericType<P, PR, PRE>& c) const override {
        return heap_copy(partial_evaluate(static_cast<const FM&>(*this), j, c));
    }

    //! \brief Dispatch error embedding to the concrete validated multivariate patch.
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _concrete_embed_error() const override {
        if constexpr (Same<P, ValidatedTag> && Same<ARG, RealVector>) {
            return FunctionModelReconditioningDetail::embed_native_error(static_cast<const FM&>(*this));
        } else {
            throw std::logic_error("Error embedding requires a validated multivariate model.");
        }
    }
    //! \brief Dispatch variable abstraction without changing the backend or precision.
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _concrete_discard_variables(const Array<SizeType>& axes) const override {
        if constexpr (Same<P, ValidatedTag> && Same<ARG, RealVector>) {
            return FunctionModelReconditioningDetail::discard_native_variables(static_cast<const FM&>(*this), axes);
        } else {
            throw std::logic_error("Variable abstraction requires a validated multivariate model.");
        }
    }

    /** @brief Discard the error bound of the model. */
    Void _clobber() override {
        return static_cast<FM&>(*this).clobber();
    }

    /** @brief Test whether the first enclosure is contained in the second. */
    Bool _refines(const FunctionPatchInterface<P, SIG>& fp) const override {
        ARIADNE_PRECONDITION(dynamic_cast<const FM*>(&fp));
        return refines(static_cast<const FM&>(*this), dynamic_cast<const FM&>(fp));
    }
    /** @brief Test whether the enclosures cannot represent a common value using the concrete implementation. */
    Boolean _concrete_inconsistent(const VectorFunctionModelInterface<P, ARG, PR, PRE>& f) const override {
        ARIADNE_PRECONDITION(dynamic_cast<const FM*>(&f));
        return inconsistent(static_cast<const FM&>(*this), dynamic_cast<const FM&>(f));
    }
    /** @brief Test whether the first enclosure is contained in the second using the concrete implementation. */
    Boolean _concrete_refines(const VectorFunctionModelInterface<P, ARG, PR, PRE>& f) const override {
        ARIADNE_PRECONDITION(dynamic_cast<const FM*>(&f));
        return refines(static_cast<const FM&>(*this), dynamic_cast<const FM&>(f));
    }
    /** @brief Return the common refinement of the enclosures using the concrete implementation. */
    VectorFunctionModelInterface<P, ARG, PR, PRE>* _concrete_refinement(const VectorFunctionModelInterface<P, ARG, PR, PRE>& f) const override {
        ARIADNE_PRECONDITION(dynamic_cast<const FM*>(&f));
        return new FM(refinement(static_cast<const FM&>(*this), dynamic_cast<const FM&>(f)));
    }

    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const override {
        return os << static_cast<FM const&>(*this);
    }
};

/** @brief Reusable implementation of function model factory. */
template<class FCTRY, class P, class PR, class PRE>
class FunctionModelFactoryMixin
    : public FunctionModelFactoryInterface<P, PR, PRE> {
    typedef RealScalar SARG;
    typedef RealVector VARG;
    typedef BoxDomainType VD;
    typedef IntervalDomainType SD;
    friend class FunctionModelFactory<P, PR, PRE>;

  public:
    typedef VD VectorDomainType;
    typedef SD ScalarDomainType;

  public:
    /** @brief Return a dynamically allocated copy preserving the concrete type. */
    virtual FunctionModelFactoryInterface<P, PR, PRE>* clone() const override { return new FCTRY(this->upcast()); }
    /** @brief Write the value to the output stream. */
    virtual OutputStream& _write(OutputStream& os) const override { return os << this->upcast(); }
    /*
        CanonicalNumericType<P,PR,PRE> create(const Number<P>& number) const;
        ScalarFunctionModel<P,ARG,PR,PRE> create(const BoxDomainType& domain, const ScalarMultivariateFunctionInterface<P>& function) const;
        VectorFunctionModel<P,ARG,PR,PRE> create(const BoxDomainType& domain, const VectorMultivariateFunctionInterface<P>& function) const;
        ScalarFunctionModel<P,ARG,PR,PRE> create_zero(const BoxDomainType& domain) const;
        VectorFunctionModel<P,ARG,PR,PRE> create_zeros(SizeType result_size, const BoxDomainType& domain) const;
        ScalarFunctionModel<P,ARG,PR,PRE> create_constant(const BoxDomainType& domain, const Number<P>& value) const;
        ScalarFunctionModel<P,ARG,PR,PRE> create_constant(const BoxDomainType& domain, const CanonicalNumericType<P,PR,PRE>& value) const;
        VectorFunctionModel<P,ARG,PR,PRE> create_constants(const BoxDomainType& domain, const Vector<Number<P>>& values) const;
        VectorFunctionModel<P,ARG,PR,PRE> create_constants(const BoxDomainType& domain, const Vector<CanonicalNumericType<P,PR,PRE>>& values) const;
        ScalarFunctionModel<P,ARG,PR,PRE> create_coordinate(const BoxDomainType& domain, SizeType index) const;
        ScalarFunctionModel<P,ARG,PR,PRE> create_identity(const IntervalDomainType& domain) const;
        VectorFunctionModel<P,ARG,PR,PRE> create_identity(const BoxDomainType& domain) const;
        CanonicalNumericType<P,PR,PRE> create_number(const Number<P>& number) const;
    */

  private:
    /** @brief Return a dynamically allocated moved value. */
    template<class T>
    static inline T* heap_move(T&& t) { return new T(std::forward<T>(t)); }
    /** @brief Convert to the common interface or value type. */
    inline FCTRY const& upcast() const { return static_cast<FCTRY const&>(*this); }

    /** @brief Construct a compatible object from the supplied value and characteristics. */
    virtual CanonicalNumericType<P, PR, PRE> _create(const Number<P>& number) const override {
        return this->upcast().create(number);
    }
    /** @brief Construct a compatible object from the supplied value and characteristics. */
    virtual ScalarUnivariateFunctionPatchInterface<P>* _create(const ScalarDomainType&, const ScalarUnivariateFunctionInterface<P>&) const override {
        ARIADNE_NOT_IMPLEMENTED;
    } // return heap_move(this->upcast().create(domain,function)); };
    /** @brief Construct a compatible object from the supplied value and characteristics. */
    virtual VectorUnivariateFunctionPatchInterface<P>* _create(const ScalarDomainType&, const VectorUnivariateFunctionInterface<P>&) const override {
        ARIADNE_NOT_IMPLEMENTED;
    } // return heap_move(this->upcast().create(domain,function)); };
    /** @brief Construct a compatible object from the supplied value and characteristics. */
    virtual ScalarFunctionModelInterface<P, VARG, PR, PRE>* _create(const VectorDomainType& domain, const ScalarMultivariateFunctionInterface<P>& function) const override {
        return heap_move(this->upcast().create(domain, function));
    };
    /** @brief Construct a compatible object from the supplied value and characteristics. */
    virtual VectorFunctionModelInterface<P, VARG, PR, PRE>* _create(const VectorDomainType& domain, const VectorMultivariateFunctionInterface<P>& function) const override {
        return heap_move(this->upcast().create(domain, function));
    };

    /** @brief Construct a zero object with compatible characteristics. */
    virtual ScalarUnivariateFunctionPatchInterface<P>* _create_zero(const ScalarDomainType&) const override {
        ARIADNE_NOT_IMPLEMENTED;
    } // return heap_move(this->upcast().create_zero(domain)); };
    /** @brief Construct a constant object with the supplied value. */
    virtual ScalarUnivariateFunctionPatchInterface<P>* _create_constant(const ScalarDomainType&, const Number<P>&) const override {
        ARIADNE_NOT_IMPLEMENTED;
    } // return heap_move(this->upcast().create_constant(domain,value)); };
    /** @brief Construct zero components with compatible characteristics. */
    virtual VectorUnivariateFunctionPatchInterface<P>* _create_zeros(SizeType, const ScalarDomainType&) const override {
        ARIADNE_NOT_IMPLEMENTED;
    } // return heap_move(this->upcast().create_zeros(rsize,domain)); };
    /** @brief Construct constant components with the supplied values. */
    virtual VectorUnivariateFunctionPatchInterface<P>* _create_constants(const ScalarDomainType&, const Vector<Number<P>>&) const override {
        ARIADNE_NOT_IMPLEMENTED;
    } // return heap_move(this->upcast().create_constants(domain,values)); };
    /** @brief Construct the identity function. */
    virtual ScalarUnivariateFunctionPatchInterface<P>* _create_identity(const ScalarDomainType&) const override {
        ARIADNE_NOT_IMPLEMENTED;
    } // return heap_move(this->upcast().create_identity(domain)); };

    /** @brief Construct a zero object with compatible characteristics. */
    virtual ScalarFunctionModelInterface<P, VARG, PR, PRE>* _create_zero(const VectorDomainType& domain) const override {
        return heap_move(this->upcast().create_zero(domain));
    };
    /** @brief Construct a constant object with the supplied value. */
    virtual ScalarFunctionModelInterface<P, VARG, PR, PRE>* _create_constant(const VectorDomainType& domain, const Number<P>& value) const override {
        return heap_move(this->upcast().create_constant(domain, value));
    };
    /** @brief Construct the function returning the selected coordinate. */
    virtual ScalarFunctionModelInterface<P, VARG, PR, PRE>* _create_coordinate(const VectorDomainType& domain, SizeType index) const override {
        return heap_move(this->upcast().create_coordinate(domain, index));
    };
    /** @brief Construct zero components with compatible characteristics. */
    virtual VectorFunctionModelInterface<P, VARG, PR, PRE>* _create_zeros(SizeType rsize, const VectorDomainType& domain) const override {
        return heap_move(this->upcast().create_zeros(rsize, domain));
    };
    /** @brief Construct constant components with the supplied values. */
    virtual VectorFunctionModelInterface<P, VARG, PR, PRE>* _create_constants(const VectorDomainType& domain, const Vector<Number<P>>& values) const override {
        return heap_move(this->upcast().create_constants(domain, values));
    };
    /** @brief Construct the function selecting the supplied coordinates. */
    virtual VectorFunctionModelInterface<P, VARG, PR, PRE>* _create_projection(const VectorDomainType& domain, Range indices) const override {
        return heap_move(this->upcast().create_projection(domain, indices));
    };
    /** @brief Construct the identity function. */
    virtual VectorFunctionModelInterface<P, VARG, PR, PRE>* _create_identity(const VectorDomainType& domain) const override {
        return heap_move(this->upcast().create_identity(domain));
    };
};

} // namespace Ariadne

#endif
