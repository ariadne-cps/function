/***************************************************************************
 *            function/scaled_function_patch.hpp
 *
 *  Copyright  2008-20  Pieter Collins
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

/*! @file function/scaled_function_patch.hpp
 *  \brief Over-approximations of functions on box domains.
 */

#ifndef ARIADNE_SCALED_FUNCTION_PATCH_HPP
#define ARIADNE_SCALED_FUNCTION_PATCH_HPP

#include <concepts>
#include <iosfwd>
#include <sstream>

#include "algebra/operations.hpp"
#include "algebra/vector.hpp"
#include "function/declarations.hpp"
#include "function/function_interface.hpp"
#include "function/function_mixin.hpp"
#include "function/function_model.hpp"
#include "function/function_model_mixin.hpp"
#include "function/function_patch.hpp"
#include "function/function_patch_mixin.hpp"
#include "function/polynomial_model_concepts.hpp"
#include "function/polynomial_model_evaluation.hpp"
#include "function/polynomial_model_reconditioning.hpp"
#include "function/scaling.hpp"
#include "function/taylor_model.hpp"
#include "numeric/numeric.hpp"
#include "utility/container.hpp"
#include "utility/exceptions.hpp"

// FIXME: Added to prevent compilation error in Clang++-5.0. Should not be necessary.
#include "function/formula.hpp"

namespace Ariadne {

namespace ScaledFunctionPatchDetail {

//! \brief Determine the physical evaluation result from the model's numeric contract.
//! \details Native validated evaluation returns the declared NumericType,
//! which need not be the storage coefficient type (e.g. Bounds-valued
//! evaluation of interval-coefficient models). Keep the existing arithmetic
//! promotion for other argument types, including approximate intervals.
//! The generic-number call retains the existing interval-valued restriction.
template<class M, class X>
using EvaluationResult = std::conditional_t<
    Same<X, typename M::NumericType> ||
        (Same<X, typename M::GenericNumericType> && !AnInterval<typename M::NumericType>),
    X, ArithmeticType<typename M::CoefficientType, X>>;

//! \brief Read a genuinely stored sparse expansion, without manufacturing one for a dense model.
template<class M>
concept HasReadableExpansion = requires(const M& model) {
    typename M::ExpansionType;
    { model.expansion() } -> std::same_as<const typename M::ExpansionType&>;
};

//! \brief Mutable storage is a separate, optional model capability.
template<class M>
concept HasWritableExpansion = HasReadableExpansion<M> && requires(M& model) {
    { model.expansion() } -> std::same_as<typename M::ExpansionType&>;
};

//! \brief Preserve the historical public alias only for models with sparse storage.
template<class M, bool = HasReadableExpansion<M>>
struct NativeExpansionAlias {};

template<class M>
struct NativeExpansionAlias<M, true> {
    using ExpansionType = typename M::ExpansionType;
};

//! \brief Require a native model constructor for an expansion import.
template<class M, class C, class E>
concept CanImportExpansion = requires(const Expansion<MultiIndex, C>& expansion, const E& error,
                                      const typename M::PropertiesType& properties) {
    M(expansion, error, properties);
};

//! \brief Require a genuine finite physical coordinate for differentiation.
inline auto checked_derivative_radius(const BoxDomainType& domain, SizeType index) {
    if (index >= domain.dimension()) {
        throw std::invalid_argument("Physical derivative requires a valid coordinate.");
    }
    const auto& axis = domain[index];
    if (!is_finite(axis.lower_bound()) || !is_finite(axis.upper_bound()) || !(axis.lower_bound() < axis.upper_bound())) {
        throw std::invalid_argument("Physical derivative requires a finite nondegenerate coordinate interval.");
    }
    return rad(axis);
}

//! \brief Check a native validated argument against the exact physical domain.
//! \details Degenerate axes are permitted for evaluation. In particular, do
//! not round DP domain endpoints to the argument's (possibly smaller) MP
//! precision before comparing them. UpperInterval arguments are interpreted
//! through their native bounds enclosure, not through an approximate point.
template<class X>
Bool contains_validated_point(const BoxDomainType& domain, const Vector<X>& point) {
    if (point.size() != domain.dimension()) {
        return false;
    }
    for (SizeType j = 0u; j != point.size(); ++j) {
        const auto value = [&]() {
            if constexpr (AnInterval<X>) {
                return cast_singleton(point[j]);
            } else {
                return point[j];
            }
        }();
        const auto& axis = domain[j];
        if (!is_finite(axis.lower_bound()) || !is_finite(axis.upper_bound()) ||
            !is_finite(value.lower_raw()) || !is_finite(value.upper_raw()) ||
            value.lower_raw() > value.upper_raw() ||
            Dyadic(value.lower_raw()) < Dyadic(axis.lower_bound()) ||
            Dyadic(value.upper_raw()) > Dyadic(axis.upper_bound())) {
            return false;
        }
    }
    return true;
}

//! \brief Evaluate a normalized model after a caller-established physical domain certificate.
//! \details The legacy Taylor evaluator already has this unchecked contract.
//! Other normalized bases can expose it explicitly. In particular, do not
//! reject a certified physical argument because outward unscaling widened
//! its normalized enclosure beyond the unit box.
template<class M, class X>
decltype(auto) evaluate_normalized(const M& model, const Vector<X>& point) {
    if constexpr (requires { unchecked_evaluate(model, point); }) {
        return unchecked_evaluate(model, point);
    } else {
        return evaluate(model, point);
    }
}

//! \brief Apply one physical normalization and evaluate the native scalar model.
template<class M, class X>
decltype(auto) evaluate_physical_unchecked(const M& model, const BoxDomainType& domain, const Vector<X>& point) {
    return evaluate_normalized(model, unscale(point, domain));
}

//! \brief Apply one physical normalization for every output of a native model vector.
//! \details The prototype preserves numeric precision even for zero outputs.
template<class M, class X>
auto evaluate_physical_unchecked(const Vector<M>& models, const BoxDomainType& domain, const Vector<X>& point) {
    const auto normalized = unscale(point, domain);
    return PolynomialModelEvaluationDetail::vector_evaluate(models, [&](const M& model) {
        return evaluate_normalized(model, normalized);
    });
}

//! \brief Normalize native inner models at their existing precision.
//! \details The domain remains exact DP. The typed inner prototype carries
//! the source dimension and precision even when the outer arity is zero.
template<class M>
Vector<M> normalize_model_arguments(const M& outer, const BoxDomainType& domain, const Vector<M>& inner) {
    ARIADNE_PRECONDITION(outer.argument_size() == domain.dimension());
    ARIADNE_PRECONDITION(inner.size() == domain.dimension());
    ARIADNE_PRECONDITION(outer.precision() == inner.zero_element().precision());
    return unscale(inner, domain);
}

//! \brief Compose a native scalar model with physical-coordinate models.
//! \details Retain the backend's existing normalized composition contract:
//! Taylor requires a caller-established domain certificate; Chebyshev
//! checks the normalized ranges. Neither path changes polynomial basis.
template<class M>
M compose_physical_models(const M& outer, const BoxDomainType& domain, const Vector<M>& inner) {
    return compose(outer, normalize_model_arguments(outer, domain, inner));
}

//! \brief Compose native vector outputs with one common physical normalization.
//! \details Delegate to the backend's vector composition, including its
//! typed empty-output contract, rather than evaluating each patch separately.
template<class M>
Vector<M> compose_physical_models(const Vector<M>& outer, const BoxDomainType& domain, const Vector<M>& inner) {
    return compose(outer, normalize_model_arguments(outer.zero_element(), domain, inner));
}

//! \brief Recover a same-native outer patch through its erased function interface.
//! \details Delegate both scalar and vector composition to the existing native
//! kernels. In particular do not evaluate the outer patch via a foreign algebra
//! or lose its uniform remainder. Ordinary functions and different concrete
//! types retain the existing generic evaluation path.
template<class NativeOuter, class GenericOuter, class Inner>
NativeOuter compose_erased_patch(const GenericOuter& outer, const Inner& inner, Bool checked) {
    if (const auto* native = dynamic_cast<const NativeOuter*>(outer.raw_pointer())) {
        if (checked) {
            return compose(*native, inner);
        }
        return unchecked_compose(*native, inner);
    }
    return NativeOuter(inner.domain(), PolynomialModelEvaluationDetail::evaluate_function(outer, inner.models()));
}

//! \brief Validate an exact physical box and a bounds-valued derivative point.
template<class X>
Void check_derivative_point(const BoxDomainType& domain, const Vector<X>& point, typename X::PrecisionType precision) {
    if (point.size() != domain.dimension() || !(point.zero_element().precision() == precision)) {
        throw std::invalid_argument("Physical gradient requires matching dimension and precision.");
    }
    for (SizeType j = 0u; j != point.size(); ++j) {
        checked_derivative_radius(domain, j);
    }
    if (!contains_validated_point(domain, point)) {
        throw std::invalid_argument("Physical gradient requires a point box contained in the exact domain.");
    }
}

//! \brief Scale native polynomial derivatives into physical coordinates.
//! \details The caller has checked the exact physical domain and unscaled its
//! argument outward. Do not recheck the possibly widened normalized enclosure.
//! The coefficient representation is retained by the normalized AD kernel.
template<class M>
auto scaled_polynomial_gradient(const M& model, const BoxDomainType& domain,
                                const Vector<typename M::ValidatedNumericType>& normalized)
    -> Covector<typename M::ValidatedNumericType> {
    auto result = model.unchecked_polynomial_gradient(normalized);
    for (SizeType j = 0u; j != result.size(); ++j) {
        result[j] = result[j] / rad(domain[j]);
    }
    return result;
}

// Keep exception construction in ordinary noreturn functions: callers have
// a single, explicit failure path, including in template instantiations.
/** @brief Report an argument outside the function-patch domain. */
template<class F, class X>
[[noreturn]] Void throw_domain_error(
    const char* operation, const F& function, const X& argument) {
    std::ostringstream message;
    message << operation << ": function=" << function << ", argument=" << argument
            << " is outside the function domain " << function.domain();
    throw DomainException(message.str());
}

/** @brief Report incompatible function-call characteristics. */
template<class F, class X>
[[noreturn]] Void throw_incompatible_call(
    const F& function, const X& argument) {
    std::ostringstream message;
    message << "evaluate scaled patch: function=" << function << ", argument="
            << argument << ": incompatible types for function call";
    throw std::runtime_error(message.str());
}

/** @brief Normalize an exact physical subbox with outward-rounded endpoints.
 *  @details Degenerate physical axes map to zero, as in unscale().
 *  The enclosing normalized box stays within the signed unit box.
 */
template<class PR>
Box<Interval<RawFloat<PR>>> normalized_bernstein_subbox(
    const BoxDomainType& domain, const BoxDomainType& subbox, PR pr) {
    using Axis = Interval<RawFloat<PR>>;
    ARIADNE_PRECONDITION(subbox.dimension() == domain.dimension());
    Box<Axis> result(domain.dimension(), Axis(0, 0, pr));
    for (SizeType i = 0u; i != domain.dimension(); ++i) {
        const auto& axis = domain[i];
        const auto& requested = subbox[i];
        ARIADNE_PRECONDITION(is_finite(axis.lower_bound()) && is_finite(axis.upper_bound()));
        ARIADNE_PRECONDITION(axis.lower_bound() <= requested.lower_bound() && requested.lower_bound() <= requested.upper_bound() && requested.upper_bound() <= axis.upper_bound());
        if (axis.lower_bound() != axis.upper_bound()) {
            // med() and rad() are exact dyadics; their quotient is rational.
            const auto center = med(axis);
            const auto radius = rad(axis);
            const FloatBounds<PR> lower((Dyadic(requested.lower_bound()) - center) / radius, pr);
            const FloatBounds<PR> upper((Dyadic(requested.upper_bound()) - center) / radius, pr);
            result[i] = Axis(lower.lower_raw(), upper.upper_raw());
        }
    }
    return result;
}

/** @brief A normalized validated model offering selectable certified range enclosures. */
template<class M>
concept HasBoundingMethod = requires(const M& normalized_model,
                                     const Box<Interval<typename M::RawFloatType>>& normalized_box, BoundingMethod method, SizeType subdivision_depth) {
    normalized_model.range(method, subdivision_depth);
    normalized_model.range(normalized_box, method, subdivision_depth);
};

} // namespace ScaledFunctionPatchDetail

template<class I, class X>
class Polynomial;
template<class X>
using MultivariatePolynomial = Polynomial<MultiIndex, X>;

template<class T>
using NumericType = typename T::NumericType;
template<class T>
using FunctionType = typename T::FunctionType;

template<class M>
using ScalarFunctionType = typename M::ScalarFunctionType;
template<class M>
using VectorFunctionType = typename M::VectorFunctionType;
// TODO: Remove hard-coded RealVector ARG parameter
template<class M>
using ScalarFunctionModelType = ScalarFunctionModel<Paradigm<M>, RealVector, PrecisionType<M>, ErrorPrecisionType<M>>;
template<class M>
using VectorFunctionModelType = VectorFunctionModel<Paradigm<M>, RealVector, PrecisionType<M>, ErrorPrecisionType<M>>;

template<class M>
using ScalarScaledFunctionPatch = ScaledFunctionPatch<M>;
template<class M>
class VectorScaledFunctionPatchElementReference;

/** @brief Convert the model error into a compatible interval bound. */
inline FloatDPApproximation convert_error_to_bounds(const PositiveFloatDPApproximation&) { return FloatDPApproximation(0.0, dp); }
/** @brief Convert the model error into a compatible interval bound. */
inline FloatDPBounds convert_error_to_bounds(const PositiveFloatDPUpperBound& e) { return FloatDPBounds(-e.raw(), +e.raw()); }
/** @brief Convert the model error into a compatible interval bound. */
inline FloatDPBounds convert_error_to_bounds(const FloatDPError& e) { return FloatDPBounds(-e.raw(), +e.raw()); }

/** @brief Convert the model error into a compatible interval bound. */
inline FloatMPApproximation convert_error_to_bounds(const PositiveFloatMPApproximation& e) { return FloatMPApproximation(0.0, e.precision()); }
/** @brief Convert the model error into a compatible interval bound. */
inline FloatMPBounds convert_error_to_bounds(const PositiveFloatMPUpperBound& e) { return FloatMPBounds(-e.raw(), +e.raw()); }
/** @brief Convert the model error into a compatible interval bound. */
inline FloatMPBounds convert_error_to_bounds(const FloatMPError& e) { return FloatMPBounds(-e.raw(), +e.raw()); }

/*
template<class X> X operator+(const X& x1, const GenericType<X>& y2) { return x1+x1.create(y2); }
template<class X> X operator-(const X& x1, const GenericType<X>& y2) { return x1-x1.create(y2); }
template<class X> X operator*(const X& x1, const GenericType<X>& y2) { return x1*x1.create(y2); }
template<class X> X operator/(const X& x1, const GenericType<X>& y2) { return x1/x1.create(y2); }
template<class X> X operator+(const GenericType<X>& y1, const X& x2) { return x2.create(y1)+x2; }
template<class X> X operator-(const GenericType<X>& y1, const X& x2) { return x2.create(y1)-x2; }
template<class X> X operator*(const GenericType<X>& y1, const X& x2) { return x2.create(y1)*x2; }
template<class X> X operator/(const GenericType<X>& y1, const X& x2) { return x2.create(y1)/x2; }
*/

// FIXME: Try to abstract away this template
template<class R, class F, class X>
concept CanEvaluate = requires(const F& f, const X& x) { { evaluate(f,x) } -> AssignableTo<R>; };
template<class R, class F, class X>
concept CanCall = requires(const F& f, const X& x) { { f(x) } -> ConvertibleTo<R>; };

template<class M>
class ScaledFunctionPatchFactory;
template<class M>
class ScaledFunctionPatchCreator;

/** @brief Operations supported by algebra objects. */
template<class M>
struct AlgebraOperations<ScaledFunctionPatch<M>> {
    typedef typename M::NumericType NumericType;

  public:
    /** @brief Apply the supplied operation to the operands. */
    static ScaledFunctionPatch<M> apply(UnaryElementaryOperator op, const ScaledFunctionPatch<M>& f);
    /** @brief Apply the supplied operation to the operands. */
    static ScaledFunctionPatch<M> apply(BinaryElementaryOperator op, const ScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2);
    /** @brief Apply the supplied operation to the operands. */
    static ScaledFunctionPatch<M> apply(BinaryElementaryOperator op, const ScaledFunctionPatch<M>& f1, const NumericType& c2);
    /** @brief Apply the supplied operation to the operands. */
    static ScaledFunctionPatch<M> apply(BinaryElementaryOperator op, const NumericType& c1, const ScaledFunctionPatch<M>& f2);
    /** @brief Apply the supplied operation to the operands. */
    static ScaledFunctionPatch<M> apply(GradedElementaryOperator op, const ScaledFunctionPatch<M>& f, Int n);
};

/** @brief Reusable implementation of scaled function patch. */
template<class M>
class ScaledFunctionPatchMixin
    : public ScalarMultivariateFunctionModelMixin<ScaledFunctionPatch<M>, typename M::Paradigm, typename M::PrecisionType, typename M::ErrorPrecisionType> {
    using Base = ScalarMultivariateFunctionModelMixin<ScaledFunctionPatch<M>, typename M::Paradigm, typename M::PrecisionType, typename M::ErrorPrecisionType>;

  public:
    // Use the interface return type so explicit instantiation needs no covariant thunk.
    // Define this only after ScaledFunctionPatch<M> is complete.
    /** @brief Construct a compatible object from the supplied value and characteristics using the concrete implementation. */
    typename Base::Interface* _concrete_create() const override;
};

/** @brief Reusable implementation of vector scaled function patch. */
template<class M>
class VectorScaledFunctionPatchMixin
    : public VectorMultivariateFunctionModelMixin<VectorScaledFunctionPatch<M>, typename M::Paradigm, typename M::PrecisionType, typename M::ErrorPrecisionType> {
    using Base = VectorMultivariateFunctionModelMixin<VectorScaledFunctionPatch<M>, typename M::Paradigm, typename M::PrecisionType, typename M::ErrorPrecisionType>;

  public:
    // Define this only after VectorScaledFunctionPatch<M> is complete.
    /** @brief Construct a compatible object from the supplied value and characteristics using the concrete implementation. */
    typename Base::Interface* _concrete_create() const override;
};

//! \ingroup FunctionModelSubModule
//!  \brief A a type of function model in which a the restriction of a scalar function \f$f:\R^n\rightarrow\R\f$ on a domain \f$D\f$ is approximated by the composition of a scaling function \f$s^{-1}:D\fto\I^n=[-1\!:\!+1]^n\f$ with a scaled function model, such as a polynomial \f$p\f$ on \f$\I^n\f$ with uniform error \f$e\f$.
//!  \tparam M	The class used for the function model over the box \f$[-1\!:\!+1]^n\f$.
//!   For example, \ref TaylorModel::ValidatedTaylorModel "ValidatedTaylorModel<F>" would give a scaled representation
//!   which is a polynomial with coefficients of type \c F, with a uniform error bound.
//!
//! \details Formally, a ValidatedScalarMultivariateTaylorFunctionModelDP is a triple \f$(D,p,e)\f$ representing a set of continuous functions \f$\mathrm{T}(D,p,e)\f$ by
//! \f[ \mathrm{T}(D,p,e) = \{ f:\R^n\rightarrow \R \mid \sup_{x\in D}|f(x)-p(x)| \leq e \} . \f]
//! Note that there is no need for the functions \f$f\f$ to be themselves polynomial, and that no information is given
//! about the values of \f$f\f$ outside of \f$D\f$. Information about the derivatives of \f$f\f$ is also unavailable.
//! However, integrals of \f$f\f$ can be computed.
//!
//! Internally, the polynomial \f$p\f$ is represented as the composition \f$p=m\circ s^{-1}\f$,
//! where \f$m:[-1,+1]^n\rightarrow\R\f$ and \f$s:[-1,+1]^n\rightarrow D\f$ is a scaling function,
//! \f$s_i(y_i)=(a_i+b_i)/2+(b_i-a_i)y_i/2\f$ where \f$D_i=[a_i,b_i]\f$ is the \f$i^\textrm{th}\f$ subinterval of \f$D\f$.
//!
//! When solving algebraic equations by iterative Newton-like methods, it is necessary to compute the derivatives of \f$f\f$.
//! For these applications, it suffices to compute the derivative of \f$p\f$, since only a uniform approximation to the solution is required.
//!
//! Finding exact bounds for the range of \f$p\f$ over \f$D\f$ is an NP-complete problem,
//! for but there are a number of techniques available.
//!
//! \sa VectorScaledFunctionPatch, Expansion, TaylorModel, ValidatedVectorMultivariateTaylorFunctionModelDP, TaylorConstrainedImageSet.
template<class M>
class ScaledFunctionPatch
    : public ScaledFunctionPatchMixin<M>,
      public ScaledFunctionPatchDetail::NativeExpansionAlias<M>,
      public DispatchElementaryAlgebraOperations<ScaledFunctionPatch<M>, NumericType<M>>,
      public ProvideConcreteGenericArithmeticOperators<ScaledFunctionPatch<M>, ScalarMultivariateFunction<typename M::Paradigm>>,
      public DispatchConcreteGenericAlgebraNumberOperations<ScaledFunctionPatch<M>, NumericType<M>, Number<typename M::Paradigm>> {
    typedef BoxDomainType D;
    typedef IntervalDomainType C;
    typedef RealVector ARG;
    typedef RealVector RES;
    typedef RES SIG(ARG);
    typedef typename M::Paradigm P;
    typedef typename M::RawFloatType F;
    typedef typename M::PrecisionType PR;
    typedef typename M::ErrorPrecisionType PRE;

  public:
    typedef typename D::DimensionType ArgumentSizeType;
    typedef typename C::DimensionType ResultSizeType;
    typedef D DomainType;
    typedef M ModelType;
    typedef typename ModelType::CodomainType CodomainType;
    typedef typename ModelType::RangeType RangeType;
    typedef typename ModelType::CoefficientType CoefficientType;
    typedef typename ModelType::ValueType ValueType;
    typedef typename ModelType::ErrorType ErrorType;
    typedef typename ModelType::NumericType NumericType;
    typedef typename ModelType::ValidatedNumericType ValidatedNumericType;
    typedef typename ModelType::Paradigm Paradigm;
    typedef typename ModelType::PrecisionType PrecisionType;
    typedef typename ModelType::ErrorPrecisionType ErrorPrecisionType;
    typedef typename ModelType::NormType NormType;
    typedef ScaledFunctionPatch<M> ScaledFunctionPatchType;
    typedef ScalarMultivariateFunction<Paradigm> FunctionType;
    typedef ScalarMultivariateFunction<Paradigm> GenericType;
    typedef Number<Paradigm> GenericNumericType;
    typedef typename ModelType::PropertiesType PropertiesType;
    typedef Tuple<DomainType, PropertiesType> CharacteristicsType;

    template<class Y>
    using Argument = typename SignatureTraits<SIG>::template Argument<Y>;
    template<class Y>
    using Result = typename SignatureTraits<SIG>::template Result<Y>;

  private:
    DomainType _domain;
    ModelType _model;

  public:
    //!@{
    //! \name Constructors and destructors.
    /** @brief Destroy the object and release its owned resources. */
    virtual ~ScaledFunctionPatch() = default;

    //! \brief Construct a ScaledFunctionPatch<M> over the domain \a d.
    // explicit ScaledFunctionPatch(const DomainType& d);
    explicit ScaledFunctionPatch(const DomainType& d, PropertiesType prp);
    //! \brief Construct a ScaledFunctionPatch<M> over the domain \a d, based on the scaled model \a m.
    explicit ScaledFunctionPatch(const DomainType& d, const ModelType& m);

    /** @brief Construct a \c ScaledFunctionPatch from d, p, e, prp. */
    explicit ScaledFunctionPatch(const BoxDomainType& d, const Expansion<MultiIndex, CoefficientType>& p, const ErrorType& e, const Sweeper<RawFloat<PR>>& prp)
        requires ScaledFunctionPatchDetail::CanImportExpansion<M, CoefficientType, ErrorType>;
    /** @brief Construct a \c ScaledFunctionPatch from d, p, e, prp. */
    explicit ScaledFunctionPatch(const BoxDomainType& d, const Expansion<MultiIndex, RawFloat<PR>>& p, const RawFloat<PR>& e, const Sweeper<RawFloat<PR>>& prp)
        requires ScaledFunctionPatchDetail::CanImportExpansion<M, RawFloat<PR>, RawFloat<PR>>;
    /** @brief Construct a \c ScaledFunctionPatch from d, p, e, prp. */
    explicit ScaledFunctionPatch(const BoxDomainType& d, const Expansion<MultiIndex, ExactDouble>& p, const ExactDouble& e, const Sweeper<RawFloat<PR>>& prp)
        requires ScaledFunctionPatchDetail::CanImportExpansion<M, ExactDouble, ExactDouble>;

    /** @brief Construct a \c ScaledFunctionPatch from f. */
    explicit ScaledFunctionPatch(const ScalarFunctionModelType<M>& f);
    /** @brief Assign the supplied value and return this object. */
    ScaledFunctionPatch& operator=(const ScalarFunctionModelType<M>& f);

    //! \brief Construct a ScaledFunctionPatch over the domain \a d from the function \a f.
    explicit ScaledFunctionPatch(const DomainType& d, const ScalarFunctionType<M>& f, PropertiesType prp);
    //!@}

    //!@{
    //! \name Assignment to constant values.
    //! \brief Set equal to a constant, keeping the same number of arguments.
    /** @brief Assign the supplied value and return this object. */
    ScaledFunctionPatch<M>& operator=(const NumericType& c) {
        this->_model = c;
        return *this;
    }
    //! \brief Set equal to a constant, keeping the same number of arguments.
    ScaledFunctionPatch<M>& operator=(const GenericNumericType c) {
        this->_model = c;
        return *this;
    }
    //!@}

    //!@{
    //! \name Named constructors.
    //! \brief Construct a zero function over domain \a d.
    /** @brief Return the additive zero. */
    static ScaledFunctionPatch<M> zero(const DomainType& d, PropertiesType prp);
    //! \brief Construct a constant quantity in \a as independent variables.
    static ScaledFunctionPatch<M> constant(const DomainType& d, const NumericType& c, PropertiesType prp);
    /** @brief Construct a constant with the supplied value. */
    static ScaledFunctionPatch<M> constant(const DomainType& d, const GenericNumericType& c, PropertiesType prp);
    //! \brief Construct the coordinate \f$x_{j}\f$ over the domain \a d.
    static ScaledFunctionPatch<M> coordinate(const DomainType& d, SizeType j, PropertiesType prp);
    //! \brief Construct a constant quantity in \a as independent variables with value zero and uniform error \a 1
    static ScaledFunctionPatch<M> unit_ball(const DomainType& d, PropertiesType prp);
    //! \brief Construct the coordinate \f$x_{j}\f$ over the domain \a d.
    static ScaledFunctionPatch<M> projection(const BoxDomainType& d, SizeType j, PropertiesType prp);
    //! \brief Return the vector function of coordinates in the range \a js over domain \a d.
    static VectorScaledFunctionPatch<M> projection(const BoxDomainType& d, Range js, PropertiesType prp);
    //! \brief Construct the identity function over the domain \a d.
    static VectorScaledFunctionPatch<M> identity(const DomainType& d, PropertiesType prp);

    //!@}

    //!@{
    //! \name Prototype constructors.
    /** @brief Return a factory for compatible objects. */
    friend ScaledFunctionPatchCreator<M> factory(const ScaledFunctionPatch<M>& f) {
        return ScaledFunctionPatchCreator<M>(f.domain(), f.properties());
    }
    //! \brief Construct a constant function over the same domain with the same computational properties.
    ScaledFunctionPatch<M> create_zero() const;
    //! \brief Construct a zero function over the same domain with the same computational properties.
    ScaledFunctionPatch<M> create_constant(const NumericType& c) const;
    /** @brief Construct a constant object with the supplied value. */
    ScaledFunctionPatch<M> create_constant(const GenericNumericType& c) const;
    //!@}

    //!@{
    //! \name Data access
    //! \brief The domain of the quantity.
    /** @brief Return the domain. */
    const DomainType domain() const { return this->_domain; }
    //! \brief The scaled expansion over a unit box with error bound.
    const ModelType& model() const { return this->_model; }
    //! \brief A reference to the scaled expansion over a unit box with error bound.
    ModelType& model() { return this->_model; }

    //! \brief An over-approximation to the range of the quantity; not necessarily tight.
    const CodomainType codomain() const { return this->_model.codomain(); }
    //! \brief Inspect the stored normalized expansion in the model's native basis.
    //! \details The indices are interpreted according to ModelType, not
    //! necessarily as monomials. Use polynomial() for a physical monomial export.
    decltype(auto) expansion() const
        requires ScaledFunctionPatchDetail::HasReadableExpansion<M>
    { return this->_model.expansion(); }
    //! \brief The error of the expansion over the domain.
    const ErrorType error() const { return this->_model.error(); }
    //! \brief The arguments needed to crease a compatible zero function model.
    CharacteristicsType characteristics() const { return CharacteristicsType(this->domain(), this->properties()); }
    //! \brief The accuracy parameter used to control approximation of the function model.
    PropertiesType properties() const { return this->_model.properties(); }
    //! \brief The precision of the numbers used.
    PrecisionType precision() const { return this->_model.precision(); }
    //! \brief Mutable expansion access only for models explicitly providing it.
    decltype(auto) expansion()
        requires ScaledFunctionPatchDetail::HasWritableExpansion<M>
    { return this->_model.expansion(); }
    //! \brief Mutable error access only for models explicitly providing it.
    ErrorType& error()
        requires requires(M& model) { { model.error() } -> std::same_as<ErrorType&>; }
    { return this->_model.error(); }

    //! \brief The native model's representable centre (not necessarily a stored coefficient).
    const ValueType value() const { return this->_model.value(); }

    //! \brief Explicit export of a monomial enclosure in physical coordinates.
    //! \details Includes the uniform value remainder as constant coefficient
    //! uncertainty. Does not change the stored normalized representation.
    MultivariatePolynomial<NumericType> polynomial() const;
    //! \brief A multivalued function equal to the model on the domain.
    ScalarFunctionType<M> function() const;
    //! \brief Cast to a generic function.
    ScalarFunctionType<M> generic() const;

    //! \brief Set the error of the expansion.
    Void set_error(const ErrorType& ne) { this->_model.set_error(ne); }
    //! \brief Replace a constant-mode coefficient only where the native model supports it.
    Void set_value(const CoefficientType& c)
        requires requires(M& model, const CoefficientType& value) { model.set_value(value); }
    { this->_model.set_value(c); }

    //! \brief Read a coefficient in the native basis, preserving its access semantics.
    decltype(auto) operator[](const MultiIndex& a) const { return this->_model[a]; }
    //! \brief Mutable coefficient access only where the model explicitly permits it.
    CoefficientType& operator[](const MultiIndex& a)
        requires requires(M& model) { { model[a] } -> std::same_as<CoefficientType&>; }
    { return this->_model[a]; }

    //! \brief The number of variables in the argument of the quantity.
    SizeType argument_size() const { return this->_model.argument_size(); }
    //! \brief The number of variables in the argument of the quantity.
    SizeOne result_size() const { return SizeOne(); }
    //! \brief The maximum degree of terms in the expansion expansion.
    DegreeType degree() const { return this->_model.degree(); }
    //! \brief Sparse term count where the underlying representation defines it.
    SizeType number_of_nonzeros() const
        requires requires(const M& model) { model.number_of_nonzeros(); }
    { return this->_model.number_of_nonzeros(); }
    //!@}

    //!@{
    //! \name Function operations.
    //! \brief An over-approximation to the range of the function.
    /** @brief Return the range enclosure. */
    const RangeType range() const { return this->_model.range(); }
    //! \brief Select the bounding algorithm on the full physical domain.
    RangeType range(BoundingMethod method, SizeType subdivision_depth = 0u) const
        requires ScaledFunctionPatchDetail::HasBoundingMethod<M>
    {
        BoundingDetail::check(method, subdivision_depth);
        return this->range(this->_domain, method, subdivision_depth);
    }
    //! \brief Select the bounding algorithm on an exact physical subbox.
    //! \details Normalize the exact physical subbox outward once, including degenerate axes.
    RangeType range(const DomainType& subbox, BoundingMethod method, SizeType subdivision_depth = 0u) const
        requires ScaledFunctionPatchDetail::HasBoundingMethod<M>
    {
        BoundingDetail::check(method, subdivision_depth);
        const auto normalized = ScaledFunctionPatchDetail::normalized_bernstein_subbox(this->_domain, subbox, this->precision());
        return this->_model.range(normalized, method, subdivision_depth);
    }

    //! \brief Intersect the selected certificates over the full domain.
    RangeType range(const BoundingPolicy& policy, SizeType subdivision_depth = 0u) const
        requires ScaledFunctionPatchDetail::HasBoundingMethod<M>
    {
        return BoundingDetail::evaluate_policy(policy, subdivision_depth,
                                               [this](BoundingMethod method, SizeType depth) { return this->range(method, depth); });
    }
    //! \brief Intersect the selected certificates on the supplied exact subbox.
    RangeType range(const DomainType& subbox, const BoundingPolicy& policy, SizeType subdivision_depth = 0u) const
        requires ScaledFunctionPatchDetail::HasBoundingMethod<M>
    {
        return BoundingDetail::evaluate_policy(policy, subdivision_depth,
                                               [this, &subbox](BoundingMethod method, SizeType depth) { return this->range(subbox, method, depth); });
    }

    //! \brief Evaluate the function at the point \a x.
    ScaledFunctionPatchDetail::EvaluationResult<M, FloatBounds<PR>> operator()(const Vector<FloatBounds<PR>>& x) const;
    /** @brief Apply the callable to the supplied arguments. */
    ScaledFunctionPatchDetail::EvaluationResult<M, FloatBounds<PR>> operator()(const Vector<Float<PR>>& x) const;
    /** @brief Apply the callable to the supplied arguments. */
    ArithmeticType<CoefficientType, FloatApproximation<PR>> operator()(const Vector<FloatApproximation<PR>>& x) const;
    /** @brief Apply the callable to the supplied arguments. */
    ValidatedNumber operator()(const Vector<ValidatedNumber>& x) const;

    //! \brief Bound the physical gradient of the stored polynomial.
    Covector<typename M::ValidatedNumericType> polynomial_gradient(const Vector<typename M::ValidatedNumericType>& point) const
        requires requires(const M& model) { model.require_exact_polynomial(); model.unchecked_polynomial_gradient(point); }
    {
        ScaledFunctionPatchDetail::check_derivative_point(this->domain(), point, this->precision());
        const auto normalized = unscale(point, this->domain());
        return ScaledFunctionPatchDetail::scaled_polynomial_gradient(this->model(), this->domain(), normalized);
    }
    //! \brief Bound the physical gradient of an exact finite polynomial.
    Covector<typename M::ValidatedNumericType> checked_gradient(const Vector<typename M::ValidatedNumericType>& point) const
        requires requires(const M& model) { model.require_exact_polynomial(); model.unchecked_polynomial_gradient(point); }
    {
        this->model().require_exact_polynomial();
        return this->polynomial_gradient(point);
    }
    //!@}

    //!@{
    //! \name Simplification operations.
    //! \brief Remove all terms whose coefficient has magnitude
    //! lower than the cutoff threshold of the quantity.
    /** @brief Simplify the formula or model representation. */
    ScaledFunctionPatch<M>& simplify() {
        this->_model.simplify();
        return *this;
    }
    //! \brief Remove all terms whose degree is higher than \a deg or
    //! whose coefficient has magnitude less than \a eps.
    ScaledFunctionPatch<M>& simplify(const PropertiesType& prp) {
        this->_model.simplify(prp);
        return *this;
    }
    //!@}

    //!@{
    //! \name Accuracy parameters.
    //! \copydoc TaylorModel::set_properties()
    /** @brief Set the properties. */
    Void set_properties(const PropertiesType& prp) { this->_model.set_properties(prp); }
    //!@}

    //!@{
    //! \name Non-arithmetic operations.
    //! \brief Restrict to a subdomain.
    /** @brief Restrict to the supplied subset or domain. */
    Void restrict(const DomainType& d);
    //!@}

    //!@{
    //! \name Stream input/output operators.
    //! \brief Write a full representation to an output stream.
    /** @brief Write the representation of the object. */
    OutputStream& repr(OutputStream& os) const;
    //! \brief Write to an output stream.
    friend OutputStream& operator<<(OutputStream& os, const ScaledFunctionPatch<M>& x) {
        return x._write(os);
    }
    //!@}

  public:
    /** @brief Discard the error bound of the model. */
    Void clobber() { this->_model.clobber(); }

  private:
    friend class TaylorFunctionFactory;
    friend class FunctionMixin<ScaledFunctionPatch<M>, P, SIG>;
    friend class FunctionModelMixin<ScaledFunctionPatch<M>, P, SIG, PR>;

  public:
    /** @brief Apply the callable to the supplied arguments. */
    template<class X>
    X operator()(const Vector<X>& a) const;

  private:
    /** @brief Return a factory for compatible objects. */
    virtual ScaledFunctionPatchFactory<M>* _factory() const;
    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const;

  public:
    //    using ScalarMultivariateFunctionModelMixin<ScaledFunctionPatch<M>, typename M::Paradigm, BoxDomainType, typename M::PrecisionType, typename M::ErrorPrecisionType>::_apply;

    /** @brief Join the operands in their natural order. */
    friend VectorScaledFunctionPatch<M> join(const ScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2);
    /** @brief Combine the operands over their respective arguments. */
    friend VectorScaledFunctionPatch<M> combine(const ScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2);

    //! \brief Restrict to a subdomain.
    friend ScaledFunctionPatch<M> restriction(const ScaledFunctionPatch<M>& f, const BoxDomainType& dom) {
        if (not(subset(dom, f.domain()))) {
            ScaledFunctionPatchDetail::throw_domain_error("restriction", f, dom);
        }
        return unchecked_compose(f, ScaledFunctionPatch<M>::identity(dom, f.properties()));
    }

    //! \brief Restrict a component to a subdomain
    // To scale from a model on [a,b] to a model on [c,d], use scale factor s=(d-c)/(b-a)
    // and translation t=((c+d)-(a+b))/(b-a)
    // Because we are scaling the model on [-1,+1], this is not the same as
    // the mapping taking [a,b] to [c,d]
    friend ScaledFunctionPatch<M> partial_restriction(const ScaledFunctionPatch<M>& f, SizeType k, const IntervalDomainType& ivl) {
        BoxDomainType dom = f.domain();
        dom[k] = ivl;
        return restriction(f, dom);
    }

    //! \brief Pre-compose with a projection from the Cartesian product of the given domains.
    friend ScaledFunctionPatch<M> embed(const BoxDomainType& dom1, const ScaledFunctionPatch<M>& f2, const BoxDomainType& dom3) {
        return ScaledFunctionPatch<M>(product(dom1, f2.domain(), dom3), embed(dom1.size(), f2.model(), dom3.size()));
    }

    //! \brief Split the domain into two.
    friend Pair<ScaledFunctionPatch<M>, ScaledFunctionPatch<M>> split(const ScaledFunctionPatch<M>& f, SizeType j) {
        Pair<ModelType, ModelType> models = split(f.model(), j);
        Pair<BoxDomainType, BoxDomainType> subdomains = split(f.domain(), j);
        return make_pair(ScaledFunctionPatch<M>(subdomains.first, models.first), ScaledFunctionPatch<M>(subdomains.second, models.second));
    }

    /** @brief Compose the outer object with the inner object. */
    friend ScaledFunctionPatch<M> compose(const ScalarUnivariateFunction<P>& g, const ScaledFunctionPatch<M>& f) {
        return ScaledFunctionPatch<M>(f.domain(), PolynomialModelEvaluationDetail::evaluate_function(g, f.model()));
    }
    /** @brief Compose the outer object with the inner object. */
    friend VectorScaledFunctionPatch<M> compose(const VectorUnivariateFunction<P>& g, const ScaledFunctionPatch<M>& f) {
        return VectorScaledFunctionPatch<M>(f.domain(), PolynomialModelEvaluationDetail::evaluate_function(g, f.model()));
    }
    //! \brief Legacy weak physical derivative; does not certify derivatives of the uniform remainder.
    friend ScaledFunctionPatch<M> derivative(const ScaledFunctionPatch<M>& f, SizeType k) {
        return ScaledFunctionPatch<M>(f.domain(), derivative(f.model(), k) / rad(f.domain()[k]));
    }
    //! \brief Differentiate the stored polynomial in physical coordinates.
    friend ScaledFunctionPatch<M> polynomial_derivative(const ScaledFunctionPatch<M>& f, SizeType k)
        requires requires(const M& model) { model.polynomial_derivative(k); }
    {
        const auto radius = ScaledFunctionPatchDetail::checked_derivative_radius(f.domain(), k);
        return ScaledFunctionPatch<M>(f.domain(), f.model().polynomial_derivative(k) / radius);
    }
    //! \brief Certify the physical derivative of an exact finite polynomial.
    friend ScaledFunctionPatch<M> checked_derivative(const ScaledFunctionPatch<M>& f, SizeType k)
        requires requires(const M& model) { model.checked_derivative(k); }
    {
        const auto radius = ScaledFunctionPatchDetail::checked_derivative_radius(f.domain(), k);
        return ScaledFunctionPatch<M>(f.domain(), f.model().checked_derivative(k) / radius);
    }
    /** @brief Return an antiderivative with respect to the selected argument. */
    friend ScaledFunctionPatch<M> antiderivative(const ScaledFunctionPatch<M>& f, SizeType k) {
        return ScaledFunctionPatch<M>(f.domain(), antiderivative(f.model(), k) * rad(f.domain()[k]));
    }
    /** @brief Return an antiderivative with respect to the selected argument. */
    friend ScaledFunctionPatch<M> antiderivative(const ScaledFunctionPatch<M>& f, SizeType k, const NumericType& c) {
        ARIADNE_PRECONDITION(k < f.argument_size());
        ARIADNE_PRECONDITION(decide(contains(f.domain()[k], c)));
        ScaledFunctionPatch<M> g = antiderivative(f, k);
        VectorScaledFunctionPatch<M> h(VectorScaledFunctionPatch<M>::identity(f.domain(), f.properties()));
        h[k] = ScaledFunctionPatch<M>::constant(f.domain(), c, f.properties());
        return g - compose(g, h);
    }
    /** @brief Return an antiderivative with respect to the selected argument. */
    friend ScaledFunctionPatch<M> antiderivative(const ScaledFunctionPatch<M>& f, SizeType k, const GenericNumericType& c) {
        return antiderivative(f, k, NumericType(c, f.precision()));
    }

    /** @brief Fix the selected argument to the supplied value. */
    friend ScaledFunctionPatch<M> partial_evaluate(const ScaledFunctionPatch<M>& f, SizeType k, const NumericType& c) {
        ARIADNE_PRECONDITION(decide(contains(f.domain()[k], c)));
        return ScaledFunctionPatch<M>(remove(f.domain(), k), partial_evaluate(f.model(), k, unscale(c, f.domain()[k])));
    }
    /** @brief Fix the selected argument to the supplied value. */
    friend ScaledFunctionPatch<M> partial_evaluate(const ScaledFunctionPatch<M>& f, SizeType k, const GenericNumericType& c) {
        ARIADNE_PRECONDITION(decide(contains(f.domain()[k], c)));
        return partial_evaluate(f, k, NumericType(c, f.precision()));
    }
    /** @brief Evaluate at the supplied argument. */
    friend ScaledFunctionPatchDetail::EvaluationResult<M, NumericType> evaluate(const ScaledFunctionPatch<M>& f, const Vector<NumericType>& x) {
        if constexpr (Same<NumericType, ValidatedNumericType> || AnInterval<NumericType>) {
            if (!ScaledFunctionPatchDetail::contains_validated_point(f.domain(), x)) {
                ScaledFunctionPatchDetail::throw_domain_error("evaluate", f, x);
            }
        } else {
            if (!definitely(contains(f.domain(), x))) {
                ScaledFunctionPatchDetail::throw_domain_error("evaluate", f, x);
            }
        }
        return unchecked_evaluate(f, x);
    }
    //! \brief Evaluate a native interval model on bounds without erasing its result representation.
    friend ScaledFunctionPatchDetail::EvaluationResult<M, ValidatedNumericType> evaluate(const ScaledFunctionPatch<M>& f, const Vector<ValidatedNumericType>& x)
        requires AnInterval<NumericType> && (!Same<NumericType, ValidatedNumericType>)
    {
        if (!ScaledFunctionPatchDetail::contains_validated_point(f.domain(), x)) {
            ScaledFunctionPatchDetail::throw_domain_error("evaluate", f, x);
        }
        return unchecked_evaluate(f, x);
    }
    //! \brief Bounds-input evaluation with a caller-established physical domain certificate.
    friend ScaledFunctionPatchDetail::EvaluationResult<M, ValidatedNumericType> unchecked_evaluate(const ScaledFunctionPatch<M>& f, const Vector<ValidatedNumericType>& x)
        requires AnInterval<NumericType> && (!Same<NumericType, ValidatedNumericType>)
    {
        return ScaledFunctionPatchDetail::evaluate_physical_unchecked(f.model(), f.domain(), x);
    }
    /** @brief Evaluate at the supplied argument. */
    friend ScaledFunctionPatchDetail::EvaluationResult<M, NumericType> evaluate(const ScaledFunctionPatch<M>& f, const Vector<GenericNumericType>& x) {
        return evaluate(f, Vector<NumericType>(x, f.precision()));
    }
    /** @brief Evaluate without checking that the argument belongs to the domain. */
    friend ScaledFunctionPatchDetail::EvaluationResult<M, NumericType> unchecked_evaluate(const ScaledFunctionPatch<M>& f, const Vector<NumericType>& x) {
        return ScaledFunctionPatchDetail::evaluate_physical_unchecked(f.model(), f.domain(), x);
    }
    /** @brief Evaluate without checking that the argument belongs to the domain. */
    friend ScaledFunctionPatchDetail::EvaluationResult<M, NumericType> unchecked_evaluate(const ScaledFunctionPatch<M>& f, const Vector<GenericNumericType>& x) {
        return unchecked_evaluate(f, Vector<NumericType>(x, f.precision()));
    }

    /** @brief Return the norm. */
    friend NormType norm(const ScaledFunctionPatch<M>& f) {
        return norm(f.model());
    }
    /** @brief Return the distance between the operands. */
    friend NormType distance(const ScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2) {
        return norm(f1 - f2);
    }
    /** @brief Return the distance between the operands. */
    friend NormType distance(const ScaledFunctionPatch<M>& f1, const ScalarMultivariateFunction<P>& f2)
        requires requires { factory(f1).create(f2); }
    {
        return distance(f1, factory(f1).create(f2));
    }

    /** @brief Return the polynomial part. */
    friend MultivariatePolynomial<NumericType> polynomial(const ScaledFunctionPatch<M>& tfn) { return tfn.polynomial(); }

    // TODO: These should be automatically created by function Algebra
    /** @brief Return the maximum of the operands. */
    friend ScaledFunctionPatch<M> max(const ScaledFunctionPatch<M>& f1, const ValidatedNumber& c2) {
        return max(f1, f1.create_constant(c2));
    }
    /** @brief Return the minimum of the operands. */
    friend ScaledFunctionPatch<M> min(const ScaledFunctionPatch<M>& f1, const ValidatedNumber& c2) {
        return min(f1, f1.create_constant(c2));
    }
    /** @brief Return the maximum of the operands. */
    friend ScaledFunctionPatch<M> max(const ValidatedNumber& c1, const ScaledFunctionPatch<M>& f2) {
        return max(f2.create_constant(c1), f2);
    }
    /** @brief Return the minimum of the operands. */
    friend ScaledFunctionPatch<M> min(const ValidatedNumber& c1, const ScaledFunctionPatch<M>& f2) {
        return min(f2.create_constant(c1), f2);
    }
};

template<class M>
template<class X>
X ScaledFunctionPatch<M>::operator()(const Vector<X>& a) const {
    if constexpr (Same<X, M> && Same<typename M::Paradigm, ValidatedTag>) {
        return ScaledFunctionPatchDetail::compose_physical_models(this->_model, this->_domain, a);
    } else if constexpr (CanCall<X, M, Vector<X>>) {
        return this->_model(unscale(a, this->_domain));
    } else if constexpr (Same<X, ElementaryAlgebra<typename M::GenericNumericType>> &&
                         Same<typename M::Paradigm, ValidatedTag> &&
                         requires(const M& model) { X(model); }) {
        // A generic function evaluation may erase the very same native
        // polynomial algebra. Recover it and use the physical composition
        // kernel, not an evaluation in a different stored basis.
        const auto native = PolynomialModelEvaluationDetail::extract_function_arguments<M>(a);
        return X(ScaledFunctionPatchDetail::compose_physical_models(this->_model, this->_domain, native));
    } else {
        ScaledFunctionPatchDetail::throw_incompatible_call(*this, a);
    }
}

/** @brief Check that the argument lies within the function-patch domain. */
template<class FP1, class FP2>
Void check_function_patch_domain(const String& op_str, const FP1& f1, const FP2& f2) {
    ARIADNE_PRECONDITION_MSG(!is_empty(intersection(f1.domain(), f2.domain())),
                             op_str << "((Vector)ScaledFunctionPatch<M> f1, (Vector)ScaledFunctionPatch<M> f2) with f1=" << f1 << " f2=" << f2 << ": domains are disjoint");
}

template<class M>
ScaledFunctionPatch<M> AlgebraOperations<ScaledFunctionPatch<M>>::apply(BinaryElementaryOperator op, const ScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2) {
    ARIADNE_PRECONDITION_MSG(f1.domain() == f2.domain(), "f1=" << f1 << ", f2=" << f2);
    return ScaledFunctionPatch<M>(f1.domain(), op(f1.model(), f2.model()));
}
template<class M>
ScaledFunctionPatch<M> AlgebraOperations<ScaledFunctionPatch<M>>::apply(UnaryElementaryOperator op, const ScaledFunctionPatch<M>& f) {
    return ScaledFunctionPatch<M>(f.domain(), op(f.model()));
}
template<class M>
ScaledFunctionPatch<M> AlgebraOperations<ScaledFunctionPatch<M>>::apply(BinaryElementaryOperator op, const ScaledFunctionPatch<M>& f1, const typename M::NumericType& c2) {
    return ScaledFunctionPatch<M>(f1.domain(), op(f1.model(), c2));
}
template<class M>
ScaledFunctionPatch<M> AlgebraOperations<ScaledFunctionPatch<M>>::apply(BinaryElementaryOperator op, const typename M::NumericType& c1, const ScaledFunctionPatch<M>& f2) {
    return ScaledFunctionPatch<M>(f2.domain(), op(c1, f2.model()));
}
template<class M>
ScaledFunctionPatch<M> AlgebraOperations<ScaledFunctionPatch<M>>::apply(GradedElementaryOperator op, const ScaledFunctionPatch<M>& f, Int n) {
    return ScaledFunctionPatch<M>(f.domain(), op(f.model(), n));
}

//! \brief Test if the function models have the same representation.
template<class M>
Bool same(const ScaledFunctionPatch<M>& tv1, const ScaledFunctionPatch<M>& tv2) {
    return tv1.domain() == tv2.domain() && same(tv1.model(), tv2.model());
}
//! \brief Test if the quantity is a better approximation than \a t throughout the domain.
//! If the result is \a true, then the first function model definitely refines the second;
//! may return \a false even if the first function model actually does refine the second.
template<class M>
Bool refines(const ScaledFunctionPatch<M>& tv1, const ScaledFunctionPatch<M>& tv2) {
    if (tv1.domain() == tv2.domain()) {
        return refines(tv1.model(), tv2.model());
    }
    if (subset(tv2.domain(), tv1.domain())) {
        return refines(restriction(tv1, tv2.domain()).model(), tv2.model());
    } else {
        return false;
    }
}
//! \brief Test if the function models are inconsistent with representing the same exact function.
//! Equivalent to checking that the two sets of possible functions are disjoint.
//! If the result is \a true, then the models are definitely inconsistent;
//! may return \a false even if the models are inconsistent.
template<class M>
Bool inconsistent(const ScaledFunctionPatch<M>& tv1, const ScaledFunctionPatch<M>& tv2) {
    if (tv1.domain() == tv2.domain()) {
        return inconsistent(tv1.model(), tv2.model());
    } else {
        BoxDomainType domain = intersection(tv1.domain(), tv2.domain());
        return inconsistent(restriction(tv1, domain).model(), restriction(tv2, domain).model());
    }
}
//! \brief Compute an over-approximation to the common refinement of \a x1 and \a x2.
template<class M>
ScaledFunctionPatch<M> refinement(const ScaledFunctionPatch<M>& tv1, const ScaledFunctionPatch<M>& tv2) {
    ARIADNE_PRECONDITION(tv1.domain() == tv2.domain());
    return ScaledFunctionPatch<M>(tv1.domain(), refinement(tv1.model(), tv2.model()));
}
//! \brief Remove the error term.
template<class M>
ScaledFunctionPatch<M> midpoint(const ScaledFunctionPatch<M>& f) {
    M tm = f.model();
    tm.set_error(0u);
    return ScaledFunctionPatch<M>(f.domain(), tm);
}

//! \ingroup FunctionModelSubModule
//!  \brief A a type of function model in which a the restriction of a vector function \f$f:\R^n\rightarrow\R^m\f$ on a domain \f$D\f$ is approximated by the composition of a scaling function \f$s^{-1}:D\fto\I^n=[-1\!:\!+1]^n\f$ with a vector function \f$p\f$ (such as a polynomial) on \f$\I^n\f$ with uniform errors \f$e\f$.
//!  \tparam M	The class used for the component function models over the box \f$[-1\!:\!+1]^n\f$.
//!
//! \see TaylorModel, ScaledFunctionPatch, ValidatedVectorMultivariateTaylorFunctionModelDP
template<class M>
class VectorScaledFunctionPatch
    : public VectorScaledFunctionPatchMixin<M>,
      public ScaledFunctionPatchDetail::NativeExpansionAlias<M> {
    friend class VectorScaledFunctionPatchElementReference<M>;
    typedef BoxDomainType D;
    typedef BoxDomainType C;
    typedef RealVector ARG;
    typedef RealVector RES;
    typedef RES SIG(ARG);
    typedef typename M::Paradigm P;
    typedef typename M::RawFloatType F;
    typedef typename M::PrecisionType PR;
    typedef typename M::ErrorPrecisionType PRE;

  public:
    typedef D DomainType;
    typedef M ModelType;
    typedef P Paradigm;
    typedef PR PrecisionType;
    typedef PRE ErrorPrecisionType;
    typedef Box<typename ModelType::CodomainType> CodomainType;
    typedef Box<typename ModelType::RangeType> RangeType;
    typedef typename ModelType::CoefficientType CoefficientType;
    typedef typename ModelType::ValueType ValueType;
    typedef typename ModelType::ErrorType ErrorType;
    typedef typename ModelType::NumericType NumericType;
    typedef Number<Paradigm> GenericNumericType;
    typedef typename ModelType::NormType NormType;
    typedef typename M::PropertiesType PropertiesType;

    typedef FloatApproximation<PR> ApproximateNumericType;
    typedef FloatBounds<PR> ValidatedNumericType;
    typedef Float<PR> ExactNumericType;

    template<class Y>
    using Argument = typename SignatureTraits<SIG>::template Argument<Y>;
    template<class Y>
    using Result = typename SignatureTraits<SIG>::template Result<Y>;

    //! \brief Construct from a result size and a domain.
    VectorScaledFunctionPatch(SizeType output_size, const BoxDomainType& domain, PropertiesType properties);

    //! \brief Construct a vector function all of whose components are the same.
    VectorScaledFunctionPatch(SizeType output_size, const ScaledFunctionPatch<M>& scalar_function);

    //! \brief Construct from a domain and the expansion.
    VectorScaledFunctionPatch(const BoxDomainType& domain,
                              const Vector<Expansion<MultiIndex, CoefficientType>>& expansion,
                              PropertiesType properties)
        requires ScaledFunctionPatchDetail::CanImportExpansion<M, CoefficientType, ErrorType>;

    //! \brief Construct from a domain, and expansion and errors.
    VectorScaledFunctionPatch(const BoxDomainType& domain,
                              const Vector<Expansion<MultiIndex, CoefficientType>>& expansion,
                              const Vector<ErrorType>& error,
                              PropertiesType properties)
        requires ScaledFunctionPatchDetail::CanImportExpansion<M, CoefficientType, ErrorType>;

    //! \brief Construct from a domain, and expansion and errors.
    VectorScaledFunctionPatch(const BoxDomainType& domain,
                              const Vector<Expansion<MultiIndex, RawFloat<PR>>>& expansion,
                              const Vector<RawFloat<PR>>& error,
                              PropertiesType properties)
        requires ScaledFunctionPatchDetail::CanImportExpansion<M, RawFloat<PR>, RawFloat<PR>>;

    //! \brief Construct from a domain, and expansion and errors.
    VectorScaledFunctionPatch(const BoxDomainType& domain,
                              const Vector<Expansion<MultiIndex, ExactDouble>>& expansion,
                              PropertiesType properties)
        requires ScaledFunctionPatchDetail::CanImportExpansion<M, ExactDouble, ExactDouble>;

    //! \brief Construct from a domain and the models.
    explicit VectorScaledFunctionPatch(const BoxDomainType& domain, const Vector<ModelType>& variables);

    //! \brief Construct from a \a domain, a \a function, and \a properties determining the accuracy.
    VectorScaledFunctionPatch(const BoxDomainType& domain,
                              const VectorFunctionType<M>& function,
                              const PropertiesType& properties);

    //! \brief Construct from a vector of scalar Taylor functions.
    explicit VectorScaledFunctionPatch(const Vector<ScaledFunctionPatch<M>>& components);

    //! \brief Construct from a list of scalar Taylor functions.
    explicit VectorScaledFunctionPatch(const List<ScaledFunctionPatch<M>>& components);

    //! \brief Construct from an initializer list of scalar Taylor functions.
    VectorScaledFunctionPatch(InitializerList<ScaledFunctionPatch<M>> components);

    //! \brief Construct from a vector expression.
    template<class E>
    explicit VectorScaledFunctionPatch(const VectorExpression<E>& ve);

    /** @brief Construct a \c VectorScaledFunctionPatch from f. */
    explicit VectorScaledFunctionPatch(const VectorFunctionModelType<M>& f);
    /** @brief Assign the supplied value and return this object. */
    VectorScaledFunctionPatch<M>& operator=(const VectorFunctionModelType<M>& f);

    // Data access
    //! \brief The properties used to control approximation of the function model.
    PropertiesType properties() const;
    //! \brief The precision of the numbers used.
    PrecisionType precision() const;
    //! \brief Set the properties used to control approximation of the function model.
    Void set_properties(PropertiesType prp);
    //! \brief The data used to define the domain of the Taylor model.
    const BoxDomainType domain() const;
    //! \brief A rough bound for the range of the function.
    const BoxDomainType codomain() const;
    //! \brief The centre of the Taylor model.
    const Vector<CoefficientType> centre() const;
    //! \brief The range of the Taylor model.
    const RangeType range() const;
    //! \brief Select the component bounding algorithm on the full physical domain.
    RangeType range(BoundingMethod method, SizeType subdivision_depth = 0u) const
        requires ScaledFunctionPatchDetail::HasBoundingMethod<M>
    {
        BoundingDetail::check(method, subdivision_depth);
        return this->range(this->_domain, method, subdivision_depth);
    }
    //! \brief Select the component bounding algorithm on an exact physical subbox.
    //! \details Normalize once and validate even empty vectors.
    RangeType range(const DomainType& subbox, BoundingMethod method, SizeType subdivision_depth = 0u) const
        requires ScaledFunctionPatchDetail::HasBoundingMethod<M>
    {
        BoundingDetail::check(method, subdivision_depth);
        const auto normalized = ScaledFunctionPatchDetail::normalized_bernstein_subbox(this->_domain, subbox, this->precision());
        RangeType result(this->result_size(), typename ModelType::RangeType(0, 0, this->precision()));
        for (SizeType i = 0u; i != this->result_size(); ++i) {
            result[i] = this->_models[i].range(normalized, method, subdivision_depth);
        }
        return result;
    }

    //! \brief Intersect the selected certificates over the full domain.
    RangeType range(const BoundingPolicy& policy, SizeType subdivision_depth = 0u) const
        requires ScaledFunctionPatchDetail::HasBoundingMethod<M>
    {
        return BoundingDetail::evaluate_policy(policy, subdivision_depth,
                                               [this](BoundingMethod method, SizeType depth) { return this->range(method, depth); });
    }
    //! \brief Intersect the selected certificates on the supplied exact subbox.
    RangeType range(const DomainType& subbox, const BoundingPolicy& policy, SizeType subdivision_depth = 0u) const
        requires ScaledFunctionPatchDetail::HasBoundingMethod<M>
    {
        return BoundingDetail::evaluate_policy(policy, subdivision_depth,
                                               [this, &subbox](BoundingMethod method, SizeType depth) { return this->range(subbox, method, depth); });
    }

    //! \brief The data used to define the Taylor models.
    const Vector<ModelType>& models() const;
    /** @brief Test whether the enclosure contains the supplied value. */
    Vector<ModelType>& models();
    //! \brief Copies of the components' native normalized expansions.
    const Vector<Expansion<MultiIndex, CoefficientType>> expansions() const
        requires ScaledFunctionPatchDetail::HasReadableExpansion<M>;

    //! \brief The \a i<sup>th</sup> Taylor model used to define the function.
    const ModelType& model(SizeType i) const;
    //! \brief The \a i<sup>th</sup> Taylor model used to define the function.
    ModelType& model(SizeType i);

    //! \brief The size of the argument.
    SizeType argument_size() const;
    //! \brief The size of the result.
    SizeType result_size() const;

    // For compatibility with Vector.
    //! \brief The number of scalar function components.
    SizeType size() const;
    //! \brief A null function compatible with the elements.
    ScaledFunctionPatch<M> zero_element() const;
    //! \brief Get the \a ith Taylor variable
    ScaledFunctionPatch<M> get(SizeType i) const;
    //! \brief Set the \a ith Taylor variable
    Void set(SizeType i, const ScaledFunctionPatch<M>& te);
    //! \brief The \a ith Taylor variable
    const ScaledFunctionPatch<M> operator[](SizeType i) const;
    //! \brief The \a ith Taylor variable
    VectorScaledFunctionPatchElementReference<M> operator[](SizeType i);

    //! \brief Evaluate the Taylor model at the point \a x.
    Vector<ScaledFunctionPatchDetail::EvaluationResult<M, ValidatedNumericType>> operator()(const Vector<ValidatedNumericType>& x) const;
    /** @brief Apply the callable to the supplied arguments. */
    Vector<ArithmeticType<CoefficientType, ApproximateNumericType>> operator()(const Vector<ApproximateNumericType>& x) const;
    /** @brief Apply the callable to the supplied arguments. */
    Vector<ScaledFunctionPatchDetail::EvaluationResult<M, ValidatedNumericType>> operator()(const Vector<ExactNumericType>& x) const;
    /** @brief Apply the callable to the supplied arguments. */
    Vector<ScaledFunctionPatchDetail::EvaluationResult<M, ValidatedNumber>> operator()(const Vector<ValidatedNumber>& x) const;
    //! \brief Legacy Jacobian of the stored polynomials; not a derivative enclosure for an arbitrary remainder.
    Matrix<NumericType> jacobian(const Vector<NumericType>& x) const;
    //! \brief Bound the Jacobian of the stored polynomials on a physical point box.
    Matrix<ValidatedNumericType> polynomial_jacobian(const Vector<ValidatedNumericType>& point) const
        requires requires(const M& model) { model.require_exact_polynomial(); model.unchecked_polynomial_gradient(point); }
    {
        ScaledFunctionPatchDetail::check_derivative_point(this->domain(), point, this->precision());
        Matrix<ValidatedNumericType> result(this->size(), point.size(), point.zero_element());
        if (point.size() != 0u && this->size() != 0u) {
            const auto normalized = unscale(point, this->domain());
            for (SizeType i = 0u; i != this->size(); ++i) {
                result[i] = ScaledFunctionPatchDetail::scaled_polynomial_gradient(this->model(i), this->domain(), normalized);
            }
        }
        return result;
    }
    //! \brief Bound the physical Jacobian when every component is an exact finite polynomial.
    Matrix<ValidatedNumericType> checked_jacobian(const Vector<ValidatedNumericType>& point) const
        requires requires(const M& model) { model.require_exact_polynomial(); model.unchecked_polynomial_gradient(point); }
    {
        for (SizeType i = 0u; i != this->size(); ++i) {
            this->model(i).require_exact_polynomial();
        }
        return this->polynomial_jacobian(point);
    }

    //! \brief Simplify the representation.
    VectorScaledFunctionPatch<M>& simplify();
    //! \brief Simplify the representation as specified by \a properties.
    VectorScaledFunctionPatch<M>& simplify(const PropertiesType& properties);
    //! \brief Set the error to zero.
    Void clobber();

    /** @brief Return a factory for compatible objects. */
    friend ScaledFunctionPatchCreator<M> factory(const VectorScaledFunctionPatch<M>& f) {
        return ScaledFunctionPatchCreator<M>(f.domain(), f.properties());
    }

    //! \brief The constant Taylor model with range \a r and argument domain \a d.
    static VectorScaledFunctionPatch<M> constant(const BoxDomainType& d, const Vector<NumericType>& r, PropertiesType prp);
    //! \brief The identity Taylor model on domain \a d.
    static VectorScaledFunctionPatch<M> identity(const BoxDomainType& d, PropertiesType prp);
    //! \brief Return the vector of variables in the range with values \a x over domain \a d.
    static VectorScaledFunctionPatch<M> projection(const BoxDomainType& d, Range js, PropertiesType prp);

    //! \brief Convert to an interval polynomial.
    Vector<MultivariatePolynomial<NumericType>> polynomials() const;
    //! \brief The constant term in the expansions.
    const Vector<ValueType> values() const;
    //! \brief The vector of roundoff/truncation errors of each component.
    const Vector<ErrorType> errors() const;
    //! \brief The maximum roundoff/truncation error of the components.
    const ErrorType error() const;
    //! \brief A multivalued function equal to the model on the domain.
    VectorFunctionType<M> function() const;
    //! \brief Cast to a generic function.
    VectorFunctionType<M> generic() const;

    //! \brief Restrict to a subdomain.
    Void restrict(const BoxDomainType& d);
    //! \brief Adjoin a scalar function.
    Void adjoin(const ScaledFunctionPatch<M>& sf);

    //! \brief Write to an output stream.
    friend OutputStream& operator<<(OutputStream& os, const VectorScaledFunctionPatch<M>& p) {
        return p._write(os);
    }

    //! \brief Write a full representation to an output stream.
    OutputStream& repr(OutputStream& os) const;

  private:
    /** @brief Compute the jacobian. */
    Void _compute_jacobian() const;
    /** @brief Set the argument size. */
    Void _set_argument_size(SizeType n);
    /** @brief Compute the maximum component size. */
    SizeType _compute_maximum_component_size() const;
    /** @brief Return a factory for compatible objects. */
    virtual ScaledFunctionPatchFactory<M>* _factory() const;
    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const;

  private:
    friend class VectorFunctionMixin<VectorScaledFunctionPatch<M>, P, ARG>;
    friend class TaylorFunctionFactory;

  public:
    /** @brief Apply the callable to the supplied arguments. */
    template<class X>
    Vector<X> operator()(const Vector<X>& a) const;

  private:
    /* Domain of definition. */
    BoxDomainType _domain;
    Vector<ModelType> _models;

  private:
    /** @brief Compose scaled function patches without checking domain compatibility. */
    static ScaledFunctionPatch<M> _unchecked_compose_scaled_patches(const ScaledFunctionPatch<M>& g, const VectorScaledFunctionPatch<M>& f);
    /** @brief Compose scaled function patches without checking domain compatibility. */
    static VectorScaledFunctionPatch<M> _unchecked_compose_scaled_patches(const VectorScaledFunctionPatch<M>& g, const VectorScaledFunctionPatch<M>& f);

  public:
    //! \brief Compute the function \f$(f \oplus g)(x)=(f(x),g(x))\f$.
    friend VectorScaledFunctionPatch<M> join(const VectorScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2) {
        ARIADNE_PRECONDITION_MSG(f1.domain() == f2.domain(), "f1=" << f1 << ", f2=" << f2);
        return VectorScaledFunctionPatch<M>(f1.domain(), join(f1.models(), f2.model()));
    }
    /** @brief Join the operands in their natural order. */
    friend VectorScaledFunctionPatch<M> join(const VectorScaledFunctionPatch<M>& f, const VectorScaledFunctionPatch<M>& g) {
        ARIADNE_PRECONDITION(f.domain() == g.domain());
        return VectorScaledFunctionPatch<M>(f.domain(), join(f.models(), g.models()));
    }
    /** @brief Join the operands in their natural order. */
    friend VectorScaledFunctionPatch<M> join(const ScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2) {
        ARIADNE_PRECONDITION(f1.domain() == f2.domain());
        return VectorScaledFunctionPatch<M>(f1.domain(), {f1.model(), f2.model()});
    }
    /** @brief Join the operands in their natural order. */
    friend VectorScaledFunctionPatch<M> join(const ScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
        ARIADNE_PRECONDITION(f1.domain() == f2.domain());
        return VectorScaledFunctionPatch<M>(f1.domain(), join(f1.model(), f2.models()));
    }

    //! \brief Compute the function \f$(f\otimes g)(x,y)=(f(x),g(y))\f$.
    friend VectorScaledFunctionPatch<M> combine(const ScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2) {
        return VectorScaledFunctionPatch<M>(product(f1.domain(), f2.domain()), combine(Vector<M>(1u, f1.model()), {f2.model()}));
    }
    /** @brief Combine the operands over their respective arguments. */
    friend VectorScaledFunctionPatch<M> combine(const ScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
        return VectorScaledFunctionPatch<M>(product(f1.domain(), f2.domain()), combine({f1.model()}, f2.models()));
    }
    /** @brief Combine the operands over their respective arguments. */
    friend VectorScaledFunctionPatch<M> combine(const VectorScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2) {
        return VectorScaledFunctionPatch<M>(product(f1.domain(), f2.domain()), combine(f1.models(), {f2.model()}));
    }
    /** @brief Combine the operands over their respective arguments. */
    friend VectorScaledFunctionPatch<M> combine(const VectorScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
        return VectorScaledFunctionPatch<M>(product(f1.domain(), f2.domain()), combine(f1.models(), f2.models()));
    }

    /** @brief Embed in the larger argument space. */
    friend VectorScaledFunctionPatch<M> embed(const VectorScaledFunctionPatch<M>& f, const IntervalDomainType& d) {
        return embed(BoxDomainType(), f, BoxDomainType(1u, d));
    }
    /** @brief Embed in the larger argument space. */
    friend VectorScaledFunctionPatch<M> embed(const VectorScaledFunctionPatch<M>& f, const BoxDomainType& d) {
        return embed(BoxDomainType(), f, d);
    }
    /** @brief Embed in the larger argument space. */
    friend VectorScaledFunctionPatch<M> embed(const BoxDomainType& d, const VectorScaledFunctionPatch<M>& f) {
        return embed(d, f, BoxDomainType());
    }
    /** @brief Embed in the larger argument space. */
    friend VectorScaledFunctionPatch<M> embed(const BoxDomainType& d1, const VectorScaledFunctionPatch<M>& f, const BoxDomainType& d2) {
        return VectorScaledFunctionPatch<M>(product(d1, f.domain(), d2), embed(d1.size(), f.models(), d2.size()));
    }

    /** @brief Return the object restricted to the supplied domain. */
    friend VectorScaledFunctionPatch<M> restriction(const VectorScaledFunctionPatch<M>& f, const BoxDomainType& d) {
        ARIADNE_PRECONDITION_MSG(subset(d, f.domain()), "Cannot restriction " << f << " to non-sub-domain " << d);
        if (d == f.domain()) {
            return f;
        }
        VectorScaledFunctionPatch<M> r(f.result_size(), d, f.properties());
        for (SizeType i = 0; i != r.result_size(); ++i) {
            r.set(i, restriction(f[i], d));
        }
        return r;
    }
    /** @brief Restrict only the selected domain coordinate. */
    friend VectorScaledFunctionPatch<M> partial_restriction(const VectorScaledFunctionPatch<M>& tf, SizeType k, const IntervalDomainType& d) {
        VectorScaledFunctionPatch<M> r(tf.result_size(), tf.domain(), tf.properties());
        for (SizeType i = 0; i != tf.result_size(); ++i) {
            r[i] = partial_restriction(tf[i], k, d);
        }
        return r;
    }
    /** @brief Return the object restricted to the supplied domain. */
    friend VectorScaledFunctionPatch<M> restriction(const VectorScaledFunctionPatch<M>& tf, SizeType k, const IntervalDomainType& d) {
        return partial_restriction(tf, k, d);
    }
    /** @brief Split the domain or model along the selected coordinate. */
    friend Pair<VectorScaledFunctionPatch<M>, VectorScaledFunctionPatch<M>> split(const VectorScaledFunctionPatch<M>& tf, SizeType j) {
        Vector<M> lower_models = split(tf.models(), j, SplitPart::LOWER);
        Vector<M> upper_models = split(tf.models(), j, SplitPart::UPPER);
        Pair<BoxDomainType, BoxDomainType> subdomains = split(tf.domain(), j);
        return make_pair(VectorScaledFunctionPatch<M>(subdomains.first, lower_models),
                         VectorScaledFunctionPatch<M>(subdomains.second, upper_models));
    }

    /** @brief Add the operand in place. */
    friend VectorScaledFunctionPatch<M>& operator+=(VectorScaledFunctionPatch<M>& f, const VectorScaledFunctionPatch<M>& g) {
        ARIADNE_PRECONDITION(f.result_size() == g.result_size());
        ARIADNE_PRECONDITION(f.domain() == g.domain());
        f.models() += g.models();
        return f;
    }
    /** @brief Subtract the operand in place. */
    friend VectorScaledFunctionPatch<M>& operator-=(VectorScaledFunctionPatch<M>& f, const VectorScaledFunctionPatch<M>& g) {
        ARIADNE_PRECONDITION(f.result_size() == g.result_size());
        ARIADNE_PRECONDITION(f.domain() == g.domain());
        f.models() -= g.models();
        return f;
    }
    /** @brief Add the operand in place. */
    friend VectorScaledFunctionPatch<M>& operator+=(VectorScaledFunctionPatch<M>& f, const Vector<NumericType>& c) {
        ARIADNE_PRECONDITION(f.result_size() == c.size());
        f.models() += c;
        return f;
    }
    /** @brief Subtract the operand in place. */
    friend VectorScaledFunctionPatch<M>& operator-=(VectorScaledFunctionPatch<M>& f, const Vector<NumericType>& c) {
        ARIADNE_PRECONDITION(f.result_size() == c.size());
        f.models() -= c;
        return f;
    }
    /** @brief Multiply by the operand in place. */
    friend VectorScaledFunctionPatch<M>& operator*=(VectorScaledFunctionPatch<M>& f, const NumericType& c) {
        f.models() *= c;
        return f;
    }
    /** @brief Divide by the operand in place. */
    friend VectorScaledFunctionPatch<M>& operator/=(VectorScaledFunctionPatch<M>& f, const NumericType& c) {
        f.models() /= c;
        return f;
    }

    /** @brief Apply the supplied operation to the operands. */
    template<class OP>
    static VectorScaledFunctionPatch<M> _apply(OP op, const VectorScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2);
    /** @brief Apply the supplied operation to the operands. */
    template<class OP>
    static VectorScaledFunctionPatch<M> _apply(OP op, const ScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2);
    /** @brief Apply the supplied operation to the operands. */
    template<class OP>
    static VectorScaledFunctionPatch<M> _apply(OP op, const VectorScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2);
    /** @brief Return the sum or unary positive value. */
    friend VectorScaledFunctionPatch<M> operator+(const VectorScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
        return _apply(Plus(), f1, f2);
    }
    /** @brief Return the difference or additive inverse. */
    friend VectorScaledFunctionPatch<M> operator-(const VectorScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
        return _apply(Minus(), f1, f2);
    }
    /** @brief Return the product. */
    friend VectorScaledFunctionPatch<M> operator*(const ScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
        return _apply(Times(), f1, f2);
    }
    /** @brief Return the product. */
    friend VectorScaledFunctionPatch<M> operator*(const VectorScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2) {
        return _apply(Times(), f1, f2);
    }
    /** @brief Return the quotient. */
    friend VectorScaledFunctionPatch<M> operator/(const VectorScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2) {
        return _apply(Divides(), f1, f2);
    }

    /** @brief Return the sum or unary positive value. */
    friend VectorScaledFunctionPatch<M> operator+(const VectorScaledFunctionPatch<M>& f) {
        return VectorScaledFunctionPatch<M>(f.domain(), Vector<M>(+f.models()));
    }
    /** @brief Return the difference or additive inverse. */
    friend VectorScaledFunctionPatch<M> operator-(const VectorScaledFunctionPatch<M>& f) {
        return VectorScaledFunctionPatch<M>(f.domain(), Vector<M>(-f.models()));
    }
    /** @brief Return the product. */
    friend VectorScaledFunctionPatch<M> operator*(const NumericType& c, const VectorScaledFunctionPatch<M>& f) {
        return VectorScaledFunctionPatch<M>(f.domain(), Vector<M>(f.models() * c));
    }
    /** @brief Return the product. */
    friend VectorScaledFunctionPatch<M> operator*(const VectorScaledFunctionPatch<M>& f, const NumericType& c) {
        return VectorScaledFunctionPatch<M>(f.domain(), Vector<M>(f.models() * c));
    }
    /** @brief Return the quotient. */
    friend VectorScaledFunctionPatch<M> operator/(const VectorScaledFunctionPatch<M>& f, const NumericType& c) {
        return VectorScaledFunctionPatch<M>(f.domain(), Vector<M>(f.models() / c));
    }
    /** @brief Return the sum or unary positive value. */
    friend VectorScaledFunctionPatch<M> operator+(const VectorScaledFunctionPatch<M>& f, const Vector<NumericType>& c) {
        return VectorScaledFunctionPatch<M>(f.domain(), Vector<M>(f.models() + c));
    }
    /** @brief Return the difference or additive inverse. */
    friend VectorScaledFunctionPatch<M> operator-(const VectorScaledFunctionPatch<M>& f, const Vector<NumericType>& c) {
        return VectorScaledFunctionPatch<M>(f.domain(), Vector<M>(f.models() - c));
    }

    /** @brief Return the product. */
    friend VectorScaledFunctionPatch<M> operator*(const Matrix<NumericType>& A, const VectorScaledFunctionPatch<M>& f) {
        ARIADNE_PRECONDITION(A.column_size() == f.size());
        return VectorScaledFunctionPatch<M>(f.domain(), A * f.models());
    }
    /** @brief Return the sum or unary positive value. */
    friend VectorScaledFunctionPatch<M> operator+(const VectorMultivariateFunction<P>& f1, const VectorScaledFunctionPatch<M>& tf2) {
        return VectorScaledFunctionPatch<M>(tf2.domain(), f1, tf2.properties()) + tf2;
    }
    /** @brief Return the difference or additive inverse. */
    friend VectorScaledFunctionPatch<M> operator-(const VectorMultivariateFunction<P>& f1, const VectorScaledFunctionPatch<M>& tf2) {
        return VectorScaledFunctionPatch<M>(tf2.domain(), f1, tf2.properties()) - tf2;
    }
    /** @brief Return the product. */
    friend VectorScaledFunctionPatch<M> operator*(const ScalarMultivariateFunction<P>& f1, const VectorScaledFunctionPatch<M>& tf2) {
        return ScaledFunctionPatch<M>(tf2.domain(), f1, tf2.properties()) * tf2;
    }
    /** @brief Return the product. */
    friend VectorScaledFunctionPatch<M> operator*(const VectorMultivariateFunction<P>& f1, const ScaledFunctionPatch<M>& tf2) {
        return VectorScaledFunctionPatch<M>(tf2.domain(), f1, tf2.properties()) * tf2;
    }
    /** @brief Return the quotient. */
    friend VectorScaledFunctionPatch<M> operator/(const VectorMultivariateFunction<P>& f1, const ScaledFunctionPatch<M>& tf2) {
        return VectorScaledFunctionPatch<M>(tf2.domain(), f1, tf2.properties()) / tf2;
    }
    /** @brief Return the sum or unary positive value. */
    friend VectorScaledFunctionPatch<M> operator+(const VectorScaledFunctionPatch<M>& tf1, const VectorMultivariateFunction<P>& f2) {
        return tf1 + VectorScaledFunctionPatch<M>(tf1.domain(), f2, tf1.properties());
    }
    /** @brief Return the difference or additive inverse. */
    friend VectorScaledFunctionPatch<M> operator-(const VectorScaledFunctionPatch<M>& tf1, const VectorMultivariateFunction<P>& f2) {
        return tf1 - VectorScaledFunctionPatch<M>(tf1.domain(), f2, tf1.properties());
    }
    /** @brief Return the product. */
    friend VectorScaledFunctionPatch<M> operator*(const ScaledFunctionPatch<M>& tf1, const VectorMultivariateFunction<P>& f2) {
        return tf1 * VectorScaledFunctionPatch<M>(tf1.domain(), f2, tf1.properties());
    }
    /** @brief Return the product. */
    friend VectorScaledFunctionPatch<M> operator*(const VectorScaledFunctionPatch<M>& tf1, const ScalarMultivariateFunction<P>& f2) {
        return tf1 * ScaledFunctionPatch<M>(tf1.domain(), f2, tf1.properties());
    }
    /** @brief Return the quotient. */
    friend VectorScaledFunctionPatch<M> operator/(const VectorScaledFunctionPatch<M>& tf1, const ScalarMultivariateFunction<P>& f2) {
        return tf1 / ScaledFunctionPatch<M>(tf1.domain(), f2, tf1.properties());
    }

    /** @brief Fix the selected argument to the supplied value. */
    friend VectorScaledFunctionPatch<M> partial_evaluate(const VectorScaledFunctionPatch<M>& tf, SizeType k, const NumericType& c) {
        ARIADNE_PRECONDITION(decide(contains(tf.domain()[k], c)));
        return VectorScaledFunctionPatch<M>(remove(tf.domain(), k), partial_evaluate(tf.models(), k, unscale(c, tf.domain()[k])));
    }
    /** @brief Fix the selected argument to the supplied value. */
    friend VectorScaledFunctionPatch<M> partial_evaluate(const VectorScaledFunctionPatch<M>& tf, SizeType k, const GenericNumericType& c) {
        return partial_evaluate(tf, k, NumericType(c, tf.precision()));
    }

    /** @brief Evaluate at the supplied argument. */
    friend Vector<ScaledFunctionPatchDetail::EvaluationResult<M, NumericType>> evaluate(const VectorScaledFunctionPatch<M>& f, const Vector<NumericType>& x) {
        if constexpr (Same<NumericType, ValidatedNumericType> || AnInterval<NumericType>) {
            if (!ScaledFunctionPatchDetail::contains_validated_point(f.domain(), x)) {
                ScaledFunctionPatchDetail::throw_domain_error("evaluate", f, x);
            }
        } else {
            if (!definitely(contains(f.domain(), x))) {
                ScaledFunctionPatchDetail::throw_domain_error("evaluate", f, x);
            }
        }
        return unchecked_evaluate(f, x);
    }
    //! \brief Evaluate native interval components on one bounds-valued physical argument.
    friend Vector<ScaledFunctionPatchDetail::EvaluationResult<M, ValidatedNumericType>> evaluate(const VectorScaledFunctionPatch<M>& f, const Vector<ValidatedNumericType>& x)
        requires AnInterval<NumericType> && (!Same<NumericType, ValidatedNumericType>)
    {
        if (!ScaledFunctionPatchDetail::contains_validated_point(f.domain(), x)) {
            ScaledFunctionPatchDetail::throw_domain_error("evaluate", f, x);
        }
        return unchecked_evaluate(f, x);
    }
    //! \brief Bounds-input evaluation with a caller-established physical domain certificate.
    friend Vector<ScaledFunctionPatchDetail::EvaluationResult<M, ValidatedNumericType>> unchecked_evaluate(const VectorScaledFunctionPatch<M>& f, const Vector<ValidatedNumericType>& x)
        requires AnInterval<NumericType> && (!Same<NumericType, ValidatedNumericType>)
    {
        return ScaledFunctionPatchDetail::evaluate_physical_unchecked(f.models(), f.domain(), x);
    }
    /** @brief Evaluate at the supplied argument. */
    friend Vector<ScaledFunctionPatchDetail::EvaluationResult<M, NumericType>> evaluate(const VectorScaledFunctionPatch<M>& f, const Vector<GenericNumericType>& x) {
        return evaluate(f, Vector<NumericType>(x, f.precision()));
    }
    /** @brief Evaluate without checking that the argument belongs to the domain. */
    friend Vector<ScaledFunctionPatchDetail::EvaluationResult<M, NumericType>> unchecked_evaluate(const VectorScaledFunctionPatch<M>& f, const Vector<NumericType>& x) {
        return ScaledFunctionPatchDetail::evaluate_physical_unchecked(f.models(), f.domain(), x);
    }
    /** @brief Evaluate without checking that the argument belongs to the domain. */
    friend Vector<ScaledFunctionPatchDetail::EvaluationResult<M, NumericType>> unchecked_evaluate(const VectorScaledFunctionPatch<M>& f, const Vector<GenericNumericType>& x) {
        return unchecked_evaluate(f, Vector<NumericType>(x, f.precision()));
    }

    /** @brief Compose the outer object with the inner object. */
    friend ScaledFunctionPatch<M> compose(const ScalarMultivariateFunction<P>& g, const VectorScaledFunctionPatch<M>& f) {
        return ScaledFunctionPatchDetail::compose_erased_patch<ScaledFunctionPatch<M>>(g, f, true);
    }
    /** @brief Compose an erased scalar outer function using the native path when available. */
    friend ScaledFunctionPatch<M> unchecked_compose(const ScalarMultivariateFunction<P>& g, const VectorScaledFunctionPatch<M>& f) {
        return ScaledFunctionPatchDetail::compose_erased_patch<ScaledFunctionPatch<M>>(g, f, false);
    }
    /** @brief Compose the outer object with the inner object. */
    friend ScaledFunctionPatch<M> compose(const ScaledFunctionPatch<M>& g, const VectorScaledFunctionPatch<M>& f) {
        if (!subset(f.codomain(), g.domain())) {
            ScaledFunctionPatchDetail::throw_domain_error("compose", g, f);
        }
        return unchecked_compose(g, f);
    }
    /** @brief Compose without checking domain compatibility. */
    friend ScaledFunctionPatch<M> unchecked_compose(const ScaledFunctionPatch<M>& g, const VectorScaledFunctionPatch<M>& f) {
        return _unchecked_compose_scaled_patches(g, f);
    }

    /** @brief Compose the outer object with the inner object. */
    friend VectorScaledFunctionPatch<M> compose(const VectorMultivariateFunction<P>& g, const VectorScaledFunctionPatch<M>& f) {
        return ScaledFunctionPatchDetail::compose_erased_patch<VectorScaledFunctionPatch<M>>(g, f, true);
    }
    /** @brief Compose an erased vector outer function using the native path when available. */
    friend VectorScaledFunctionPatch<M> unchecked_compose(const VectorMultivariateFunction<P>& g, const VectorScaledFunctionPatch<M>& f) {
        return ScaledFunctionPatchDetail::compose_erased_patch<VectorScaledFunctionPatch<M>>(g, f, false);
    }
    /** @brief Compose the outer object with the inner object. */
    friend VectorScaledFunctionPatch<M> compose(const VectorMultivariateFunctionModel<P, PR, PRE>& g, const VectorScaledFunctionPatch<M>& f) {
        return compose(static_cast<VectorMultivariateFunction<P>>(g), f);
    }
    /** @brief Compose the outer object with the inner object. */
    friend VectorScaledFunctionPatch<M> compose(const VectorScaledFunctionPatch<M>& g, const VectorScaledFunctionPatch<M>& f) {
        if (!subset(f.codomain(), g.domain())) {
            ScaledFunctionPatchDetail::throw_domain_error("compose", g, f);
        }
        return unchecked_compose(g, f);
    }
    /** @brief Compose without checking domain compatibility. */
    friend VectorScaledFunctionPatch<M> unchecked_compose(const VectorScaledFunctionPatch<M>& g, const VectorScaledFunctionPatch<M>& f) {
        return _unchecked_compose_scaled_patches(g, f);
    }

    //! \brief Legacy componentwise weak derivative of the stored polynomials.
    friend VectorScaledFunctionPatch<M> derivative(const VectorScaledFunctionPatch<M>& f, SizeType k) {
        ARIADNE_PRECONDITION_MSG(k < f.argument_size(), "f=" << f << "\n f.argument_size()=" << f.argument_size() << " k=" << k);
        VectorScaledFunctionPatch<M> g = f;
        for (SizeType i = 0; i != g.size(); ++i) {
            g[i] = derivative(f[i], k);
        }
        return g;
    }
    //! \brief Componentwise derivative of the stored polynomials in physical coordinates.
    friend VectorScaledFunctionPatch<M> polynomial_derivative(const VectorScaledFunctionPatch<M>& f, SizeType k)
        requires requires(const M& model) { model.polynomial_derivative(k); }
    {
        const auto radius = ScaledFunctionPatchDetail::checked_derivative_radius(f.domain(), k);
        VectorScaledFunctionPatch<M> result = f;
        for (SizeType i = 0u; i != result.size(); ++i) {
            result[i] = ScaledFunctionPatch<M>(f.domain(), f.model(i).polynomial_derivative(k) / radius);
        }
        return result;
    }
    //! \brief Certify all physical partial derivatives for exact finite polynomial components.
    friend VectorScaledFunctionPatch<M> checked_derivative(const VectorScaledFunctionPatch<M>& f, SizeType k)
        requires requires(const M& model) { model.checked_derivative(k); }
    {
        const auto radius = ScaledFunctionPatchDetail::checked_derivative_radius(f.domain(), k);
        VectorScaledFunctionPatch<M> result = f;
        for (SizeType i = 0u; i != result.size(); ++i) {
            result[i] = ScaledFunctionPatch<M>(f.domain(), f.model(i).checked_derivative(k) / radius);
        }
        return result;
    }
    /** @brief Return an antiderivative with respect to the selected argument. */
    friend VectorScaledFunctionPatch<M> antiderivative(const VectorScaledFunctionPatch<M>& f, SizeType k) {
        ARIADNE_PRECONDITION_MSG(k < f.argument_size(), "f=" << f << "\n f.argument_size()=" << f.argument_size() << " k=" << k);
        VectorScaledFunctionPatch<M> g = f;
        for (SizeType i = 0; i != g.size(); ++i) {
            g[i] = antiderivative(f[i], k);
        }
        return g;
    }
    /** @brief Return an antiderivative with respect to the selected argument. */
    friend VectorScaledFunctionPatch<M> antiderivative(const VectorScaledFunctionPatch<M>& f, SizeType k, NumericType c) {
        ARIADNE_PRECONDITION_MSG(k < f.argument_size(), "f=" << f << "\n f.argument_size()=" << f.argument_size() << " k=" << k);
        VectorScaledFunctionPatch<M> g = f;
        for (SizeType i = 0; i != g.size(); ++i) {
            g[i] = antiderivative(f[i], k, c);
        }
        return g;
    }
    /** @brief Return an antiderivative with respect to the selected argument. */
    friend VectorScaledFunctionPatch<M> antiderivative(const VectorScaledFunctionPatch<M>& f, SizeType k, GenericNumericType c) {
        return antiderivative(f, k, NumericType(c, f.precision()));
    }
    /** @brief Return the norm. */
    friend NormType norm(const VectorScaledFunctionPatch<M>& f) {
        NormType res = norm(f.zero_element());
        for (SizeType i = 0; i != f.result_size(); ++i) {
            res = max(res, norm(f[i]));
        }
        return res;
    }
    /** @brief Return the distance between the operands. */
    NormType distance(const VectorScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
        return norm(f1 - f2);
    }
    /** @brief Return the distance between the operands. */
    NormType distance(const VectorScaledFunctionPatch<M>& f1, const VectorMultivariateFunction<P>& f2) {
        return distance(f1, VectorScaledFunctionPatch<M>(f1.domain(), f2, f1.properties()));
    }

    /** @brief Return the component polynomial parts. */
    friend Vector<MultivariatePolynomial<NumericType>> polynomials(const VectorScaledFunctionPatch<M>& tfn) {
        return tfn.polynomials();
    }
};

template<class M>
template<class X>
Vector<X> VectorScaledFunctionPatch<M>::operator()(const Vector<X>& a) const {
    if constexpr (Same<X, M> && Same<typename M::Paradigm, ValidatedTag>) {
        return ScaledFunctionPatchDetail::compose_physical_models(this->_models, this->_domain, a);
    } else if constexpr (CanCall<X, M, Vector<X>>) {
        Vector<X> sa = Ariadne::unscale(a, this->_domain);
        Vector<X> r(this->result_size(), a.zero_element());
        for (SizeType i = 0; i != r.size(); ++i) {
            r[i] = this->_models[i](sa);
        }
        return r;
    } else if constexpr (Same<X, ElementaryAlgebra<typename M::GenericNumericType>> &&
                         Same<typename M::Paradigm, ValidatedTag> &&
                         requires(const M& model) { X(model); }) {
        const auto native = PolynomialModelEvaluationDetail::extract_function_arguments<M>(a);
        return PolynomialModelEvaluationDetail::erase_function_models(
            ScaledFunctionPatchDetail::compose_physical_models(this->_models, this->_domain, native));
    } else {
        ScaledFunctionPatchDetail::throw_incompatible_call(*this, a);
    }
}

template<class M>
template<class OP>
VectorScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::_apply(OP op, const VectorScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
    check_function_patch_domain(to_str(op), f1, f2);
    if (f1.domain() == f2.domain()) {
        return VectorScaledFunctionPatch<M>(f1.domain(), Vector<ModelType>(op(f1.models(), f2.models())));
    } else {
        BoxDomainType new_domain = intersection(f1.domain(), f2.domain());
        return op(restriction(f1, new_domain), restriction(f2, new_domain));
    }
}
template<class M>
template<class OP>
VectorScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::_apply(OP op, const ScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
    check_function_patch_domain(to_str(op), f1, f2);
    if (f1.domain() == f2.domain()) {
        return VectorScaledFunctionPatch<M>(f1.domain(), Vector<ModelType>(op(f1.model(), f2.models())));
    } else {
        BoxDomainType new_domain = intersection(f1.domain(), f2.domain());
        return op(restriction(f1, new_domain), restriction(f2, new_domain));
    }
}
template<class M>
template<class OP>
VectorScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::_apply(OP op, const VectorScaledFunctionPatch<M>& f1, const ScaledFunctionPatch<M>& f2) {
    check_function_patch_domain(to_str(op), f1, f2);
    if (f1.domain() == f2.domain()) {
        return VectorScaledFunctionPatch<M>(f1.domain(), Vector<ModelType>(op(f1.models(), f2.model())));
    } else {
        BoxDomainType new_domain = intersection(f1.domain(), f2.domain());
        return op(restriction(f1, new_domain), restriction(f2, new_domain));
    }
}

template<class M>
template<class E>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(const VectorExpression<E>& ve)
    : _domain(), _models(ve().size(), ve().zero_element().model()) {
    if (ve().size() != 0) {
        this->_domain = ve().zero_element().domain();
    }
    for (SizeType i = 0; i != ve().size(); ++i) {
        this->set(i, ve()[i]);
    }
}

//! \brief Test if the function models have the same representation.
template<class M>
Bool same(const VectorScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
    if (f1.result_size() != f2.result_size()) {
        return false;
    }
    if (!same(f1.domain(), f2.domain())) {
        return false;
    }
    for (SizeType i = 0; i != f1.result_size(); ++i) {
        if (!same(f1[i], f2[i])) {
            return false;
        }
    }
    return true;
}
//! \brief Tests if a function \a f refines another function \a g.
//! To be a refinement, the domain of \a f must contain the domain of \a g.
template<class M>
Bool refines(const VectorScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
    ARIADNE_PRECONDITION(f1.result_size() == f2.result_size());
    for (SizeType i = 0; i != f1.result_size(); ++i) {
        if (!refines(f1[i], f2[i])) {
            return false;
        }
    }
    return true;
}
/** @brief Test whether the enclosures cannot represent a common value. */
template<class M>
Bool inconsistent(const VectorScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
    ARIADNE_PRECONDITION(f1.result_size() == f2.result_size());
    for (SizeType i = 0; i != f1.result_size(); ++i) {
        if (inconsistent(f1[i], f2[i])) {
            return true;
        }
    }
    return false;
}
/** @brief Return the common refinement of the enclosures. */
template<class M>
VectorScaledFunctionPatch<M> refinement(const VectorScaledFunctionPatch<M>& f1, const VectorScaledFunctionPatch<M>& f2) {
    ARIADNE_PRECONDITION(f1.result_size() == f2.result_size());
    VectorScaledFunctionPatch<M> r(f1.result_size(), f1.zero_element());
    for (SizeType i = 0; i != r.result_size(); ++i) {
        r[i] = refinement(f1[i], f2[i]);
    }
    return r;
}

//! \brief Embed the scalar uniform remainder in an independent unit coordinate.
//! \details Keep the original physical coordinates and the native model policy.
template<PolynomialModelReconditioning M>
ScaledFunctionPatch<M> embed_error(const ScaledFunctionPatch<M>& patch) {
    const auto model = embed_error(patch.model());
    return ScaledFunctionPatch<M>(product(patch.domain(), BoxDomainType{
                                                              {-1, 1}
    }),
                                  model);
}

//! \brief Embed one independent unit coordinate per vector component.
//! \details For zero outputs the physical domain remains unchanged.
template<PolynomialModelReconditioning M>
VectorScaledFunctionPatch<M> embed_error(const VectorScaledFunctionPatch<M>& patch) {
    const auto models = PolynomialModelReconditioningDetail::vector_embed_error(patch.models());
    const BoxDomainType extra(patch.result_size(), IntervalDomainType(-1, 1));
    return VectorScaledFunctionPatch<M>(product(patch.domain(), extra), models);
}

//! \brief Abstract selected physical axes into the scalar uniform remainder.
//! \details The retained physical intervals keep their original order and scaling.
template<PolynomialModelReconditioning M>
ScaledFunctionPatch<M> discard_variables(const ScaledFunctionPatch<M>& patch, const Array<SizeType>& axes) {
    const auto model = discard_variables(patch.model(), axes);
    return ScaledFunctionPatch<M>(project(patch.domain(), complement(patch.argument_size(), axes)), model);
}

//! \brief Abstract selected physical axes into each independent component remainder.
template<PolynomialModelReconditioning M>
VectorScaledFunctionPatch<M> discard_variables(const VectorScaledFunctionPatch<M>& patch, const Array<SizeType>& axes) {
    const auto models = PolynomialModelReconditioningDetail::vector_discard_variables(patch.models(), axes);
    return VectorScaledFunctionPatch<M>(project(patch.domain(), complement(patch.argument_size(), axes)), models);
}

// Sanitised output
/** @brief Write the value to the output stream. */
template<class M>
OutputStream& operator<<(OutputStream& os, const Representation<ScaledFunctionPatch<M>>& repr) {
    return repr.pointer->repr(os);
}
/** @brief Write the value to the output stream. */
template<class M>
OutputStream& operator<<(OutputStream& os, const Representation<VectorScaledFunctionPatch<M>>& repr) {
    return repr.pointer->repr(os);
}

/** @brief Non-owning wrapper selecting complete function-model output. */
template<class F>
struct ModelRepresentation {
    const F* pointer;
    double threshold;
};
/** @brief Return a wrapper for displaying the complete model representation. */
template<class F>
ModelRepresentation<F> model_representation(const F& f, double prpt) {
    ModelRepresentation<F> r = {&f, prpt};
    return r;
}
template<class M>
OutputStream& operator<<(OutputStream&, const ModelRepresentation<ScaledFunctionPatch<M>>&);
/** @brief Write the value to the output stream. */
template<class M>
OutputStream& operator<<(OutputStream&, const ModelRepresentation<VectorScaledFunctionPatch<M>>&);

/** @brief Non-owning wrapper selecting polynomial-part output. */
template<class F>
struct PolynomialRepresentation {
    const F* pointer;
    double threshold;
    List<String> names;
};
/** @brief Return a wrapper for displaying the polynomial representation. */
template<class F>
PolynomialRepresentation<F> polynomial_representation(const F& f, double prpt) {
    PolynomialRepresentation<F> r = {&f, prpt};
    return r;
}
/** @brief Return a wrapper for displaying the polynomial representation. */
template<class F>
PolynomialRepresentation<F> polynomial_representation(const F& f, double prpt, const List<String>& names) {
    PolynomialRepresentation<F> r = {&f, prpt, names};
    return r;
}
template<class M>
OutputStream& operator<<(OutputStream&, const PolynomialRepresentation<ScaledFunctionPatch<M>>&);
template<class M>
OutputStream& operator<<(OutputStream&, const PolynomialRepresentation<VectorScaledFunctionPatch<M>>&);

/** @brief Write the value to the output stream. */
template<class M>
OutputStream& operator<<(OutputStream& os, const PolynomialRepresentation<VectorScaledFunctionPatch<M>>& repr) {
    const VectorScaledFunctionPatch<M>& function = *repr.pointer;
    os << "[";
    for (SizeType i = 0; i != function.result_size(); ++i) {
        if (i != 0) {
            os << ",";
        }
        os << polynomial_representation(function[i], repr.threshold, repr.names);
    }
    return os << "]";
}

/** @brief Write the value to the output stream. */
template<class M>
OutputStream& operator<<(OutputStream& os, const PolynomialRepresentation<List<ScaledFunctionPatch<M>>>& repr) {
    const List<ScaledFunctionPatch<M>>& functions = *repr.pointer;
    os << "[";
    for (SizeType i = 0; i != functions.size(); ++i) {
        if (i != 0) {
            os << ",";
        }
        os << polynomial_representation(functions[i], repr.threshold);
    }
    return os << "]";
}

#ifdef ARIADNE_UNDEF

/** @brief Check the predicate at the supplied effort or validate the supplied data. */
template<class M>
Bool check(const Vector<ScaledFunctionPatch<M>>& tv) {
    for (SizeType i = 0; i != tv.size(); ++i) {
        if (tv.zero_element().domain() != tv[i].domain()) {
            return false;
        }
    }
    return true;
}

/** @brief Return the coefficient expansion. */
template<class M>
Vector<Expansion<MultiIndex, typename M::CoefficientType>> expansion(const Vector<ScaledFunctionPatch<M>>& x) {
    Vector<Expansion<MultiIndex, typename M::CoefficientType>> r(x.size());
    for (SizeType i = 0; i != x.size(); ++i) {
        r[i] = x[i].expansion();
    }
    return r;
}

/** @brief Return the component error bounds. */
template<class M>
Vector<typename M::ErrorType> errors(const Vector<ScaledFunctionPatch<M>>& x) {
    Vector<typename M::ErrorType> r(x.size());
    for (SizeType i = 0; i != x.size(); ++i) {
        r[i] = x[i].error();
    }
    return r;
}

/** @brief Return the stored values. */
template<class M>
Vector<typename M::ValueType> values(const Vector<ScaledFunctionPatch<M>>& x) {
    Vector<typename M::ValueType> r(x.size());
    for (SizeType i = 0; i != x.size(); ++i) {
        r[i] = x[i].value();
    }
    return r;
}

/** @brief Return the component range enclosures. */
template<class M>
Vector<typename M::RangeType> ranges(const Vector<ScaledFunctionPatch<M>>& x) {
    Vector<typename M::RangeType> r(x.size());
    for (SizeType i = 0; i != x.size(); ++i) {
        r[i] = x[i].range();
    }
    return r;
}

#endif // ARIADNE_UNDEF

/** @brief Reference proxy into vector scaled function patch element storage. */
template<class M>
class VectorScaledFunctionPatchElementReference
    : public DispatchTranscendentalAlgebraOperations<ScaledFunctionPatch<M>, NumericType<M>>,
      public ProvideConcreteGenericArithmeticOperators<ScaledFunctionPatch<M>, ScalarMultivariateFunction<typename M::Paradigm>>,
      public DispatchConcreteGenericAlgebraNumberOperations<ScaledFunctionPatch<M>, NumericType<M>, Number<typename M::Paradigm>> {
    using P = typename M::Paradigm;
    typedef M ModelType;
    typedef typename M::NumericType NumericType;
    typedef typename M::ErrorType ErrorType;
    typedef typename M::NormType NormType;
    typedef VectorScaledFunctionPatchElementReference<M> SelfType;
    typedef ScaledFunctionPatch<M> FunctionType;

  public:
    /** @brief Construct a \c VectorScaledFunctionPatchElementReference from c, i. */
    VectorScaledFunctionPatchElementReference(VectorScaledFunctionPatch<M>& c, SizeType i) : _c(&c), _i(i) {}
    /** @brief Convert to scalar scaled function patch< m >. */
    operator ScalarScaledFunctionPatch<M>() const { return this->_c->get(this->_i); }
    /** @brief Copy-construct the object from the supplied instance. */
    VectorScaledFunctionPatchElementReference(const VectorScaledFunctionPatchElementReference<M>& x) = default;
    /** @brief Assign the supplied value. */
    Void operator=(const VectorScaledFunctionPatchElementReference<M>& x) { this->_c->set(this->_i, x._c->get(x._i)); }
    /** @brief Assign the supplied value. */
    Void operator=(const ScalarScaledFunctionPatch<M>& x) { this->_c->set(this->_i, x); }
    /** @brief Assign the supplied value. */
    Void operator=(const ScalarMultivariateFunctionPatch<P> x) {
        ScalarScaledFunctionPatch<M> sfp = factory(*this->_c).create(x);
        *this = sfp;
    }
    /** @brief Assign the supplied value. */
    Void operator=(const ScalarMultivariateFunction<P> x) {
        ScalarScaledFunctionPatch<M> sfp = factory(*this->_c).create(x);
        *this = sfp;
    }
    /** @brief Return the selected component. */
    ScalarScaledFunctionPatch<M> element() const { return this->_c->get(this->_i); }
    /** @brief Return the domain. */
    const BoxDomainType& domain() const { return this->_c->domain(); }
    /** @brief Return the selected function model. */
    const ModelType& model() const { return this->_c->_models[this->_i]; }
    /** @brief Return the error bound. */
    ErrorType error() const { return this->_c->_models[this->_i].error(); }
    /** @brief Set the error. */
    Void set_error(const ErrorType& e) { this->_c->_models[this->_i].set_error(e); }
    /** @brief Increase the model error by the supplied bound. */
    Void add_error(const ErrorType& e) { this->_c->_models[this->_i].set_error(this->_c->_models[this->_i].error() + e); }
    /** @brief Simplify the formula or model representation. */
    Void simplify() { this->_c->_models[this->_i].simplify(); }
    /** @brief Apply the callable to the supplied arguments. */
    template<class X>
    X operator()(const Vector<X>& x) const { return this->_c->get(this->_i).operator()(x); }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const VectorScaledFunctionPatchElementReference<M>& f) { return os << f.element(); }

  public:
    /** @brief Return the sum or unary positive value. */
    friend FunctionType operator+(SelfType e1, SelfType e2) { return e1.element() + e2.element(); }
    /** @brief Return the sum or unary positive value. */
    friend FunctionType operator+(NumericType c, SelfType e) { return c + e.element(); }
    /** @brief Return the sum or unary positive value. */
    friend FunctionType operator+(SelfType e, NumericType c) { return e.element() + c; }
    /** @brief Return the sum or unary positive value. */
    friend FunctionType operator+(FunctionType f, SelfType e) { return f + e.element(); }
    /** @brief Return the sum or unary positive value. */
    friend FunctionType operator+(SelfType e, FunctionType f) { return e.element() + f; }
    /** @brief Return the product. */
    friend FunctionType operator*(SelfType e1, SelfType e2) { return e1.element() * e2.element(); }
    /** @brief Return the product. */
    friend FunctionType operator*(NumericType c, SelfType e) { return c * e.element(); }
    /** @brief Return the product. */
    friend FunctionType operator*(SelfType e, NumericType c) { return e.element() * c; }
    /** @brief Return the product. */
    friend FunctionType operator*(FunctionType f, SelfType e) { return f * e.element(); }
    /** @brief Return the product. */
    friend FunctionType operator*(SelfType e, FunctionType f) { return e.element() * f; }

  private:
    VectorScaledFunctionPatch<M>* _c;
    SizeType _i;
};

/** @brief Reusable implementation of scaled function patch factory. */
template<class M>
class ScaledFunctionPatchFactoryMixin
    : public FunctionModelFactoryMixin<ScaledFunctionPatchFactory<M>, ValidatedTag, typename M::PrecisionType, typename M::ErrorPrecisionType> {};

/** @brief Factory constructing compatible scaled function patch. */
template<class M>
class ScaledFunctionPatchFactory
    : public ScaledFunctionPatchFactoryMixin<M> {
    typedef BoxDomainType D;
    typedef IntervalDomainType SD;
    typedef RealVector ARG;

    typedef typename M::Paradigm P;
    typedef typename M::PrecisionType PR;
    typedef typename M::ErrorPrecisionType PRE;

  public:
    typedef P Paradigm;
    typedef PR PrecisionType;
    typedef PRE ErrorPrecisionType;
    typedef typename M::PropertiesType PropertiesType;
    typedef typename M::GenericNumericType GenericNumericType;
    typedef typename M::NumericType NumericType;
    typedef typename M::CoefficientType CoefficientType;
    typedef BoxDomainType DomainType;

    /** @brief Construct a \c ScaledFunctionPatchFactory from properties. */
    explicit ScaledFunctionPatchFactory(PropertiesType properties) : _properties(properties) {}
    /** @brief Return the model configuration properties. */
    PropertiesType properties() const { return this->_properties; }

    /** @brief Construct a compatible object from the supplied value and characteristics. */
    CanonicalNumericType<P, PR, PRE> create(const Number<P>& number) const;
    /** @brief Construct a compatible object from the supplied value and characteristics. */
    ScalarScaledFunctionPatch<M> create(const BoxDomainType& domain, const ScalarFunctionInterface<P, ARG>& function) const;
    /** @brief Construct a compatible object from the supplied value and characteristics. */
    VectorScaledFunctionPatch<M> create(const BoxDomainType& domain, const VectorFunctionInterface<P, ARG>& function) const;

    /** @brief Construct a zero object with compatible characteristics. */
    ScaledFunctionPatch<M> create_zero(const DomainType& domain) const;
    /** @brief Construct a constant object with the supplied value. */
    ScaledFunctionPatch<M> create_constant(const DomainType& domain, const GenericNumericType& value) const;
    /** @brief Construct a constant object with the supplied value. */
    ScaledFunctionPatch<M> create_constant(const DomainType& domain, const NumericType& value) const {
        return this->create_constant(domain, Number<P>(value));
    };
    /** @brief Construct a constant object with the supplied value. */
    template<class X = CoefficientType>
        requires(not Same<X, NumericType>)
    ScaledFunctionPatch<M> create_constant(X) const;

    /** @brief Construct the function returning the selected coordinate. */
    ScaledFunctionPatch<M> create_coordinate(const DomainType& domain, SizeType index) const;
    /** @brief Construct zero components with compatible characteristics. */
    VectorScaledFunctionPatch<M> create_zeros(SizeType output_size, const DomainType& domain) const;
    /** @brief Construct constant components with the supplied values. */
    VectorScaledFunctionPatch<M> create_constants(const DomainType& domain, const Vector<Number<P>>& values) const;
    /** @brief Construct the function selecting the supplied coordinates. */
    VectorScaledFunctionPatch<M> create_projection(const DomainType& domain, Range indices) const;
    /** @brief Construct the identity function. */
    VectorScaledFunctionPatch<M> create_identity(const DomainType& domain) const;
    /** @brief Construct the identity function. */
    ScalarScaledFunctionPatch<M> create_identity(const IntervalDomainType& domain) const { return this->create_coordinate(BoxDomainType(1u, domain), 0u); };
    /** @brief Create a scalar number with characteristics matching the function. */
    CanonicalNumericType<P, PR, PRE> create_number(const Number<P>& number) const { return this->create(number); }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const ScaledFunctionPatchFactory<M>& factory) {
        return os << "ScaledFunctionPatchFactory( properties=" << factory._properties << " )";
    }

  private:
    PropertiesType _properties;
};

/** @brief Construction helper for scaled function patch. */
template<class M>
class ScaledFunctionPatchCreator
    : public FunctionModelCreator<ScaledFunctionPatchFactory<M>, RealVector> {
  public:
    typedef BoxDomainType DomainType;
    typedef typename M::PropertiesType PropertiesType;
    /** @brief Construct a \c ScaledFunctionPatchCreator from domain, properties. */
    explicit ScaledFunctionPatchCreator(DomainType domain, PropertiesType properties)
        : FunctionModelCreator<ScaledFunctionPatchFactory<M>, RealVector>(domain, ScaledFunctionPatchFactory<M>(properties)) {}
    /** @brief Return the model configuration properties. */
    PropertiesType properties() const { return this->_factory.properties(); }
};

template<class M>
auto ScaledFunctionPatchMixin<M>::_concrete_create() const -> typename Base::Interface* {
    const auto& f = static_cast<const ScaledFunctionPatch<M>&>(*this);
    return new ScaledFunctionPatch<M>(f.domain(), f.properties());
}

template<class M>
auto VectorScaledFunctionPatchMixin<M>::_concrete_create() const -> typename Base::Interface* {
    const auto& f = static_cast<const VectorScaledFunctionPatch<M>&>(*this);
    return new VectorScaledFunctionPatch<M>(f.result_size(), ScaledFunctionPatch<M>(f.domain(), f.properties()));
}

} // namespace Ariadne

#include "function/scaled_function_patch.tpl.hpp"

#endif // ARIADNE_FUNCTION_PATCH_HPP
