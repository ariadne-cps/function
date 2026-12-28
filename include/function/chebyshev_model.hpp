/***************************************************************************
 *            function/chebyshev_model.hpp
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

/** @file function/chebyshev_model.hpp
 *  @brief Validated models with a native tensor Chebyshev polynomial part.
 */

#ifndef ARIADNE_CHEBYSHEV_MODEL_HPP
#define ARIADNE_CHEBYSHEV_MODEL_HPP

#include <limits>
#include <stdexcept>
#include <utility>

#include "algebra/chebyshev_polynomial.hpp"
#include "algebra/covector.hpp"
#include "algebra/operations.hpp"
#include "algebra/sweeper.hpp"
#include "function/declarations.hpp"
#include "function/domain.hpp"
#include "function/function_traits.hpp"
#include "function/polynomial_model_bounding.hpp"
#include "function/polynomial_model_calculus.hpp"
#include "function/polynomial_model_composition.hpp"
#include "function/polynomial_model_evaluation.hpp"
#include "function/polynomial_model_order.hpp"
#include "function/polynomial_model_properties.hpp"
#include "function/polynomial_model_reconditioning.hpp"
#include "function/polynomial_model_relations.hpp"
#include "function/scaling.hpp"

namespace Ariadne {

//! \brief A native polynomial and a uniform remainder on the normalized unit box.
//! \details Supports validated Bounds and directed-interval coefficients at
//! either native precision. Coefficient uncertainty is retained in the polynomial;
//! the nonnegative error accounts separately for discarded modes and value error.
template<class P, class C>
class ChebyshevModel
    : public DispatchConcreteGenericAlgebraNumberOperations<
          ChebyshevModel<P, C>, typename FunctionModelTraits<P, typename C::PrecisionType>::NumericType, Number<P>> {
  public:
    using Paradigm = P;
    using CoefficientType = C;
    using PrecisionType = typename C::PrecisionType;
    using ErrorPrecisionType = PrecisionType;
    using Traits = FunctionModelTraits<P, PrecisionType>;
    using RawFloatType = typename Traits::RawFloatType;
    using NumericType = typename Traits::NumericType;
    using GenericNumericType = typename Traits::GenericNumericType;
    using ValueType = typename Traits::ValueType;
    using CodomainType = IntervalDomainType;
    using ScalarFunctionType = ValidatedScalarMultivariateFunction;
    using VectorFunctionType = ValidatedVectorMultivariateFunction;
    using ValidatedNumericType = Bounds<RawFloatType>;
    using ApproximateNumericType = FloatApproximation<PrecisionType>;
    using RangeType = typename Traits::RangeType;
    using NormType = typename Traits::NormType;
    using ErrorType = typename Traits::ErrorType;
    using PropertiesType = Sweeper<RawFloatType>;
    using PolynomialType = MultivariateChebyshevPolynomial<C>;
    using ExpansionType = Expansion<MultiIndex, C>;
    using CharacteristicsType = Tuple<SizeType, PropertiesType>;

    static_assert(Same<P, ValidatedTag> && (Same<C, ValidatedNumericType> || Same<C, UpperInterval<RawFloatType>>),
                  "Only validated Bounds and Interval coefficient backends are implemented.");

  private:
    PolynomialType _polynomial;
    ErrorType _error;
    PropertiesType _properties;

    //! \brief Check an enclosure without converting to a different precision.
    static void _check_value(const NumericType& value, PrecisionType precision) {
        if (!(value.precision() == precision) ||
            !is_finite(value.lower_raw()) || !is_finite(value.upper_raw()) ||
            !(value.lower_raw() <= value.upper_raw())) {
            throw std::invalid_argument("Chebyshev model requires finite ordered bounds at matching precision.");
        }
    }

    //! \brief Lift a scalar enclosure into the native coefficient representation.
    //! \details This is an endpoint-preserving boundary operation at the same
    //! precision, not a conversion of the polynomial or its arithmetic kernels.
    static CoefficientType _native_coefficient(const NumericType& value) {
        if constexpr (Same<C, NumericType>) {
            return value;
        } else {
            return make_interval(value);
        }
    }

    //! \brief Expose a coefficient or evaluation enclosure as a validated scalar.
    static NumericType _coefficient_bounds(const CoefficientType& value) {
        if constexpr (Same<C, NumericType>) {
            return value;
        } else {
            return cast_singleton(value);
        }
    }

    //! \brief Validate stored coefficient endpoints before any boundary conversion.
    static void _check_coefficient(const CoefficientType& value, PrecisionType pr) {
        if constexpr (not Same<C, NumericType>) {
            if (!(value.lower_bound().precision() == pr) ||
                !(value.upper_bound().precision() == pr)) {
                throw std::invalid_argument("Chebyshev coefficient endpoints require matching precision.");
            }
        }
        _check_value(_coefficient_bounds(value), pr);
    }

    //! \brief Validate an evaluation argument at native precision.
    //! \details Physical-coordinate callers may have established containment
    //! independently, before the outward affine map to normalized coordinates.
    void _check_point(const Vector<ValidatedNumericType>& point, bool check_domain) const {
        if (point.size() != argument_size() ||
            !(point.zero_element().precision() == precision())) {
            throw std::invalid_argument("Chebyshev evaluation requires matching dimension and precision.");
        }
        for (SizeType i = 0u; i != point.size(); ++i) {
            _check_value(point[i], precision());
            if (check_domain && (point[i].lower_raw() < -1 || point[i].upper_raw() > 1)) {
                throw std::invalid_argument("Chebyshev evaluation outside the normalized box.");
            }
        }
    }

    //! \brief Borrow a Bounds argument or lift its endpoints to native Interval.
    //! \details Preserve the precision of zero-dimensional arguments as well.
    static decltype(auto) _native_point(const Vector<ValidatedNumericType>& point) {
        if constexpr (Same<C, NumericType>) {
            return (point);
        } else {
            Vector<C> native(point.size(), _native_coefficient(point.zero_element()));
            for (SizeType i = 0u; i != point.size(); ++i) {
                native.set(i, _native_coefficient(point[i]));
            }
            return native;
        }
    }

    //! \brief Evaluate each native polynomial derivative without sweeping.
    Covector<ValidatedNumericType> _polynomial_gradient(const Vector<ValidatedNumericType>& point) const {
        const auto& native = _native_point(point);
        Covector<ValidatedNumericType> result(argument_size(), precision());
        for (SizeType i = 0u; i != argument_size(); ++i) {
            result[i] = _coefficient_bounds(evaluate(derivative(_polynomial, i), native));
        }
        return result;
    }

    //! \brief Verify the remainder is finite, nonnegative and native.
    void _check_error(const ErrorType& error) const {
        if (!(error.precision() == precision()) || !is_finite(error.raw()) ||
            !(error.raw() >= RawFloatType(0, precision()))) {
            throw std::invalid_argument("Chebyshev model requires a finite nonnegative error at matching precision.");
        }
    }

    //! \brief Prevent implicit precision changes and incompatible unit boxes.
    void _check_compatible(const ChebyshevModel& other) const {
        if (argument_size() != other.argument_size() || !(precision() == other.precision())) {
            throw std::invalid_argument("Chebyshev model arithmetic requires matching dimension and precision.");
        }
    }

    //! \brief Construct the native affine pullback on a previously checked subbox.
    //! \details No sweeping: this is an exact change of coordinates, with
    //! coefficient arithmetic enclosed at the model's native precision.
    PolynomialType _restricted_polynomial(const Box<Interval<RawFloatType>>& subbox) const {
        const auto pr = precision();
        const auto dimension = argument_size();
        Vector<C> offset(dimension, C(0u, pr));
        Vector<C> scale(dimension, C(0u, pr));
        for (SizeType i = 0u; i != dimension; ++i) {
            const NumericType lower(NumericType(subbox[i].lower_bound()), pr);
            const NumericType upper(NumericType(subbox[i].upper_bound()), pr);
            offset.set(i, _native_coefficient(hlf(lower + upper)));
            scale.set(i, _native_coefficient(hlf(upper - lower)));
        }
        return _polynomial.affine_restrict(offset, scale);
    }

    //! \brief Bound the same certified pullback used by restriction.
    RangeType _native_subbox_range(const Box<Interval<RawFloatType>>& subbox) const {
        return BoundingDetail::chebyshev_range<C>(_restricted_polynomial(subbox).expansion(), _error);
    }

    //! \brief Convert only a temporary enclosure for the selected Bernstein bound.
    RangeType _bernstein_range(const Box<Interval<RawFloatType>>& subbox, SizeType subdivision_depth) const {
        if (argument_size() == 0u) {
            return range();
        }
        return BoundingDetail::bernstein_range(monomial_expansion_enclosure(), subbox, _error, subdivision_depth);
    }

    //! \brief Construct an arithmetic result and apply the left operand's policy once.
    ChebyshevModel _result(PolynomialType polynomial, const ErrorType& error) const {
        ChebyshevModel result(std::move(polynomial), error, _properties);
        result.sweep();
        return result;
    }

  public:
    //! \brief Construct the zero model with the supplied dimension and policy.
    ChebyshevModel(SizeType dimension, PropertiesType properties)
        : _polynomial(dimension, properties.precision()), _error(0u, properties.precision()),
          _properties(std::move(properties)) {}

    //! \brief Adopt a native Chebyshev polynomial and an independently certified remainder.
    ChebyshevModel(PolynomialType polynomial, ErrorType error, PropertiesType properties)
        : _polynomial(std::move(polynomial)), _error(std::move(error)), _properties(std::move(properties)) {
        if (!(_polynomial.precision() == _properties.precision())) {
            throw std::invalid_argument("Chebyshev polynomial and policy require matching precision.");
        }
        _check_error(_error);
        for (auto term: _polynomial.expansion()) {
            _check_coefficient(term.coefficient(), precision());
        }
    }

    //! \brief Adopt sparse native Chebyshev modes and a certified uniform remainder.
    //! \details Indices denote tensor Chebyshev modes, not monomials.
    //! The Algebra constructor checks uniqueness; the model constructor
    //! checks coefficient endpoints, precision and the separate remainder.
    ChebyshevModel(const ExpansionType& modes, const ErrorType& error, PropertiesType properties)
        : ChebyshevModel(PolynomialType(modes), error, std::move(properties)) {}

    //! \brief Construct zero without changing the domain or policy.
    static ChebyshevModel zero(SizeType dimension, PropertiesType properties) {
        return ChebyshevModel(dimension, std::move(properties));
    }
    //! \brief Construct a constant enclosure, preserving its coefficient uncertainty.
    static ChebyshevModel constant(SizeType dimension, const NumericType& value, PropertiesType properties) {
        _check_value(value, properties.precision());
        const ErrorType error(0u, properties.precision());
        return ChebyshevModel(PolynomialType::constant(dimension, _native_coefficient(value)), error, std::move(properties));
    }
    //! \brief Enclose a generic validated number at the selected native precision.
    //! \details Constrain this overload to generic numbers to keep the native
    //! coefficient and integer construction paths unambiguous.
    template<class N>
        requires Same<N, GenericNumericType>
    static ChebyshevModel constant(SizeType dimension, const N& value, PropertiesType properties) {
        const NumericType enclosure(value, properties.precision());
        return constant(dimension, enclosure, std::move(properties));
    }
    //! \brief Construct a compatible zero polynomial with unit uniform remainder.
    static ChebyshevModel unit_ball(SizeType dimension, PropertiesType properties) {
        const ErrorType error(1u, properties.precision());
        return zero(dimension, std::move(properties)).create_ball(error);
    }
    //! \brief Construct a mathematical coordinate (a single T1 mode).
    static ChebyshevModel coordinate(SizeType dimension, SizeType index, PropertiesType properties) {
        if (index >= dimension) {
            throw std::invalid_argument("Chebyshev coordinate index out of range.");
        }
        const auto pr = properties.precision();
        return ChebyshevModel(PolynomialType::coordinate(dimension, index, pr), ErrorType(0u, pr), std::move(properties));
    }

    //! \brief Construct a coordinatewise affine map to a finite physical interval.
    //! \details Domain endpoints remain DP, while the exact dyadic midpoint
    //! and half-width are enclosed at the model's actual working precision.
    //! T0 and T1 are written directly without spending a sweeping budget.
    static ChebyshevModel scaling(SizeType dimension, SizeType index, const IntervalDomainType& interval,
                                  PropertiesType properties) {
        if (index >= dimension || !is_finite(interval.lower_bound()) ||
            !is_finite(interval.upper_bound()) || !(interval.lower_bound() <= interval.upper_bound())) {
            throw std::invalid_argument("Chebyshev scaling requires a valid coordinate and finite ordered interval.");
        }
        const auto pr = properties.precision();
        const NumericType midpoint(med(interval), pr);
        const NumericType half_width(rad(interval), pr);
        PolynomialType polynomial = PolynomialType::constant(dimension, _native_coefficient(midpoint));
        if (half_width.lower_raw() != 0 || half_width.upper_raw() != 0) {
            polynomial.set_coefficient(MultiIndex::unit(dimension, index), _native_coefficient(half_width));
        }
        return ChebyshevModel(std::move(polynomial), ErrorType(0u, pr), std::move(properties));
    }

    //! \brief Construct a vector of zero models with common normalized domain.
    static Vector<ChebyshevModel> zeros(SizeType count, SizeType dimension, PropertiesType properties) {
        return Vector<ChebyshevModel>(count, zero(dimension, properties));
    }

    //! \brief Construct a vector of constant models.
    static Vector<ChebyshevModel> constants(SizeType dimension, const Vector<NumericType>& values,
                                           PropertiesType properties) {
        return PolynomialModelConstructionDetail::generate(values.size(), zero(dimension, properties),
            [&](SizeType i) { return constant(dimension, values[i], properties); });
    }

    //! \brief Construct all mathematical normalized coordinates.
    static Vector<ChebyshevModel> coordinates(SizeType dimension, PropertiesType properties) {
        return PolynomialModelConstructionDetail::generate(dimension, zero(dimension, properties),
            [&](SizeType i) { return coordinate(dimension, i, properties); });
    }

    //! \brief Construct all affine coordinate maps to a physical box.
    static Vector<ChebyshevModel> scalings(const BoxDomainType& box, PropertiesType properties) {
        return PolynomialModelConstructionDetail::generate(box.size(), zero(box.size(), properties),
            [&](SizeType i) { return scaling(box.size(), i, box[i], properties); });
    }

    //! \brief Return a compatible zero.
    ChebyshevModel create_zero() const { return zero(argument_size(), _properties); }
    //! \brief Return a compatible zero.
    ChebyshevModel create() const { return create_zero(); }
    //! \brief Return a compatible constant.
    ChebyshevModel create_constant(const NumericType& value) const {
        return constant(argument_size(), value, _properties);
    }
    //! \brief Create a compatible enclosure from a generic validated number.
    template<class N>
        requires Same<N, GenericNumericType>
    ChebyshevModel create_constant(const N& value) const {
        return create_constant(NumericType(value, precision()));
    }
    //! \brief Lift an exact integer without relying on a default floating precision.
    template<BuiltinIntegral N>
    ChebyshevModel create_constant(N value) const {
        return create_constant(NumericType(value, precision()));
    }
    //! \brief Return a compatible coordinate.
    ChebyshevModel create_coordinate(SizeType index) const {
        return coordinate(argument_size(), index, _properties);
    }
    //! \brief Return a compatible model containing only a uniform remainder.
    ChebyshevModel create_ball(const ErrorType& error) const {
        ChebyshevModel result = create_zero();
        result.set_error(error);
        return result;
    }

    //! \brief Assign a constant while retaining the domain and policy.
    ChebyshevModel& operator=(const NumericType& value) {
        return *this = create_constant(value);
    }
    //! \brief Assign a generic constant using the same native enclosure boundary.
    template<class N>
        requires Same<N, GenericNumericType>
    ChebyshevModel& operator=(const N& value) {
        return *this = create_constant(value);
    }
    //! \brief Reset to zero while retaining the domain and policy.
    void clear() { *this = create_zero(); }
    //! \brief Exchange the complete representation, error and policy.
    void swap(ChebyshevModel& other) {
        using std::swap;
        swap(_polynomial, other._polynomial);
        swap(_error, other._error);
        swap(_properties, other._properties);
    }
    //! \brief Compare structural numerical representations, not set inclusion.
    friend Bool same(const ChebyshevModel& left, const ChebyshevModel& right) {
        return left.precision() == right.precision() &&
               left._error.raw() == right._error.raw() &&
               same(left._polynomial.expansion(), right._polynomial.expansion());
    }

    //! \brief Return the dimension of the normalized box.
    SizeType argument_size() const { return _polynomial.argument_size(); }
    //! \brief Return the largest stored total Chebyshev degree.
    DegreeType degree() const { return _polynomial.degree(); }
    //! \brief Return the number of stored native modes.
    SizeType number_of_nonzeros() const { return _polynomial.number_of_terms(); }
    //! \brief Return the native numerical precision.
    PrecisionType precision() const { return _polynomial.precision(); }
    //! \brief Return the normalized model domain.
    UnitBox domain() const { return UnitBox(argument_size()); }
    //! \brief Return the stored sweeping policy.
    PropertiesType properties() const { return _properties; }
    //! \brief Retain dimension and policy in homogeneous vector construction.
    CharacteristicsType characteristics() const { return std::make_pair(argument_size(), _properties); }
    //! \brief Return the native polynomial without exposing mutable storage.
    const PolynomialType& polynomial() const { return _polynomial; }
    //! \brief Inspect the native tensor modes without exposing mutable storage.
    //! \details These indices identify products of Chebyshev polynomials,
    //! not products of powers. In particular T2 is not the monomial x^2.
    const ExpansionType& expansion() const { return _polynomial.expansion(); }

    //! \brief Explicitly enclose the polynomial part in normalized monomial coordinates.
    //! \details Convert with the existing native Algebra kernel, then lift
    //! coefficients to Bounds at the same precision. No uniform error is
    //! added here and the stored representation and policy are unchanged.
    Expansion<MultiIndex, NumericType> monomial_expansion_enclosure() const {
        const auto monomial = _polynomial.to_monomial();
        Expansion<MultiIndex, NumericType> result(argument_size(), precision());
        for (auto term: monomial.expansion()) {
            result.append(term.index(), _coefficient_bounds(C(term.coefficient())));
        }
        return result;
    }

    //! \brief Return the coefficient of a native tensor mode.
    CoefficientType operator[](const MultiIndex& index) const { return _polynomial[index]; }
    //! \brief Replace a native tensor-mode coefficient without exposing mutable storage.
    //! \details Preserve the separate uniform remainder and validate the native coefficient.
    void set_coefficient(const MultiIndex& index, const CoefficientType& coefficient) {
        if (index.size() != argument_size()) {
            throw std::invalid_argument("Chebyshev coefficient index has the wrong dimension.");
        }
        _check_coefficient(coefficient, precision());
        _polynomial.set_coefficient(index, coefficient);
    }
    //! \brief Return the separate uniform remainder.
    const ErrorType& error() const { return _error; }
    //! \brief Replace the uniform remainder with a compatible certified error.
    void set_error(const ErrorType& error) {
        _check_error(error);
        _error = error;
    }

    //! \brief Explicitly discard the uniform remainder, as in TaylorModel.
    //! \details This changes the represented set of functions; it is not
    //! a sound simplification of the original enclosure. Coefficient
    //! uncertainty and all native modes are retained.
    ChebyshevModel& clobber() {
        set_error(ErrorType(0u, precision()));
        return *this;
    }

    //! \brief Centre used by the common normed-algebra series kernel.
    //! \details This is the representable midpoint of the T0 coefficient,
    //! not evaluation at zero; radius() includes the uncertainty of that
    //! coefficient about the same midpoint and all other tensor modes.
    RawFloatType average() const {
        return _coefficient_bounds((*this)[MultiIndex::zero(argument_size())]).value();
    }

    //! \brief Return the representable centre of T0, not evaluation at the origin.
    ValueType value() const { return average(); }
    //! \brief Replace T0 only, retaining the other modes and the uniform remainder.
    //! \details Validate coefficient endpoints and precision before mutation.
    void set_value(const CoefficientType& coefficient) {
        set_coefficient(MultiIndex::zero(argument_size()), coefficient);
    }

    //! \brief Write the native polynomial and its separate uniform remainder.
    friend OutputStream& operator<<(OutputStream& os, const ChebyshevModel& model) {
        return os << model._polynomial << "+/-" << model._error;
    }

    //! \brief Bound the radius of a constant enclosure including coefficient uncertainty.
    NormType radius() const {
        return BoundingDetail::model_radius(*this, _polynomial.expansion());
    }

    //! \brief Return the series tolerance hint, independent of the stored polynomial basis.
    RawFloatType tolerance() const {
        return PolynomialModelPropertiesDetail::tolerance(_properties);
    }

    //! \brief Bound the polynomial and remainder using the native coefficient norm.
    NormType norm() const {
        // Bounds and directed-interval polynomial magnitudes have different
        // wrapper types. Lift the same nonnegative upper endpoint at native
        // precision before combining the polynomial and remainder bounds.
        const NormType polynomial_norm(UpperBound<RawFloatType>(_polynomial.sup_norm().raw()));
        return polynomial_norm + NormType(UpperBound<RawFloatType>(_error.raw()));
    }
    //! \brief Return an upper bound on the magnitude of the represented functions.
    friend NormType norm(const ChebyshevModel& model) { return model.norm(); }
    //! \brief Return an upper bound on the magnitude of the represented functions.
    friend NormType mag(const ChebyshevModel& model) { return model.norm(); }

    //! \brief Enclose the native range in the exact DP physical-domain type.
    CodomainType codomain() const { return BoundingDetail::model_codomain(range()); }

    //! \brief Return a certified range on the full normalized box.
    RangeType range() const {
        return BoundingDetail::chebyshev_range<C>(_polynomial.expansion(), _error);
    }

    //! \brief Select a certified bounding method without changing the model.
    RangeType range(BoundingMethod method, SizeType subdivision_depth = 0u) const {
        BoundingDetail::check(method, subdivision_depth);
        if (method == BoundingMethod::Native || method == BoundingMethod::Chebyshev) {
            return range();
        }
        if (method == BoundingMethod::Taylor) {
            return BoundingDetail::taylor_range<C>(_polynomial.to_monomial().expansion(), _error);
        }
        const Box<Interval<RawFloatType>> full(argument_size(), Interval<RawFloatType>(-1, 1, precision()));
        return range(full, method, subdivision_depth);
    }

    //! \brief Select a bound on a normalized subbox with the same uniform error.
    RangeType range(const Box<Interval<RawFloatType>>& subbox, BoundingMethod method,
                    SizeType subdivision_depth = 0u) const {
        BoundingDetail::check(method, subdivision_depth);
        const Bool full = BoundingDetail::check_subbox(subbox, argument_size());
        if (method == BoundingMethod::Bernstein) {
            return _bernstein_range(subbox, subdivision_depth);
        }
        if (method == BoundingMethod::Taylor) {
            return full ? range(method) : BoundingDetail::taylor_range<C>(
                _restricted_polynomial(subbox).to_monomial().expansion(), _error);
        }
        const RangeType native = full ? range() : _native_subbox_range(subbox);
        if (method == BoundingMethod::Native || method == BoundingMethod::Chebyshev) {
            return native;
        }
        return refinement(native, _bernstein_range(subbox, subdivision_depth));
    }

    //! \brief Intersect the selected certificates over the full domain.
    RangeType range(const BoundingPolicy& policy, SizeType subdivision_depth = 0u) const
    {
        return BoundingDetail::evaluate_policy(policy, subdivision_depth,
            [this](BoundingMethod method, SizeType depth) { return this->range(method, depth); });
    }
    //! \brief Intersect the selected certificates on the supplied exact subbox.
    RangeType range(const Box<Interval<RawFloatType>>& subbox, const BoundingPolicy& policy, SizeType subdivision_depth = 0u) const
    {
        return BoundingDetail::evaluate_policy(policy, subdivision_depth,
            [this, &subbox](BoundingMethod method, SizeType depth) { return this->range(subbox, method, depth); });
    }


    //! \brief Evaluate after the caller has certified the actual normalized argument.
    //! \details A physical-coordinate map can enclose an exact boundary point
    //! in a box extending outside [-1,1]. Evaluate the polynomial on that
    //! enclosure and add the remainder applicable to the certified actual
    //! arguments. This is not a certificate for arbitrary extrapolation.
    //! Dimension, native precision and finite ordered bounds are still checked.
    friend NumericType unchecked_evaluate(const ChebyshevModel& model, const Vector<ValidatedNumericType>& point) {
        model._check_point(point, false);
        const auto& native = _native_point(point);
        const NumericType polynomial_value = _coefficient_bounds(evaluate(model._polynomial, native));
        return polynomial_value + NumericType(-model._error.raw(), model._error.raw());
    }

    //! \brief Evaluate the stored polynomial in approximate arithmetic.
    //! \details This is not a validated function enclosure: like Taylor's
    //! approximate evaluation, it omits the uniform value remainder.
    //! Use the native tensor evaluator and retain its promoted result type
    //! (including approximate interval coefficients where applicable).
    friend auto evaluate(const ChebyshevModel& model, const Vector<ApproximateNumericType>& point)
        -> ArithmeticType<CoefficientType, ApproximateNumericType> {
        if (point.size() != model.argument_size() ||
            !(point.zero_element().precision() == model.precision())) {
            throw std::invalid_argument("Approximate Chebyshev evaluation requires matching dimension and precision.");
        }
        for (SizeType i = 0u; i != point.size(); ++i) {
            if (!(point[i].precision() == model.precision()) || !is_finite(point[i].raw())) {
                throw std::invalid_argument("Approximate Chebyshev evaluation requires finite native arguments.");
            }
        }
        return evaluate(model._polynomial, point);
    }

    //! \brief Evaluate on a native bounds point or subbox of the normalized domain.
    friend NumericType evaluate(const ChebyshevModel& model, const Vector<ValidatedNumericType>& point) {
        model._check_point(point, true);
        return unchecked_evaluate(model, point);
    }
    //! \brief Evaluate with the same checked native semantics.
    NumericType operator()(const Vector<ValidatedNumericType>& point) const {
        return evaluate(*this, point);
    }

    //! \brief Replace the stored policy without discarding any coefficients.
    void set_properties(const PropertiesType& properties) {
        if (!(properties.precision() == precision())) {
            throw std::invalid_argument("Chebyshev sweeping policy requires matching precision.");
        }
        _properties = properties;
    }
    //! \brief Apply an explicit policy once, keeping the stored policy unchanged.
    //! \details The existing native sweeper only examines mode indices and
    //! magnitudes. Each Chebyshev tensor mode has absolute value at most one
    //! on the unit box, so the same discarded-coefficient charge is sound.
    ChebyshevModel& sweep(const PropertiesType& properties) {
        if (!(properties.precision() == precision())) {
            throw std::invalid_argument("Chebyshev sweeping policy requires matching precision.");
        }
        auto expansion = _polynomial.expansion();
        ErrorType error = _error;
        properties.sweep(expansion, error);
        _check_error(error);
        _polynomial = PolynomialType(expansion);
        _error = error;
        return *this;
    }
    //! \brief Apply the stored policy.
    ChebyshevModel& sweep() { return sweep(_properties); }
    //! \brief Apply the stored policy.
    ChebyshevModel& simplify() { return sweep(); }
    //! \brief Apply an explicit policy once.
    ChebyshevModel& simplify(const PropertiesType& properties) { return sweep(properties); }

    //! \brief Explicit total-degree truncation, charging every discarded mode.
    ChebyshevModel& truncate(DegreeType maximum_degree) {
        auto polynomial = _polynomial;
        const ErrorType error = _error + polynomial.truncate(maximum_degree);
        _check_error(error);
        _polynomial = std::move(polynomial);
        _error = error;
        return *this;
    }

    //! \brief Prove containment of the represented function sets.
    friend Bool refines(const ChebyshevModel& x, const ChebyshevModel& y) {
        return PolynomialModelRelationsDetail::proves_refines(x, y);
    }

    //! \brief Prove compatibility; failure to prove is not incompatibility.
    friend Bool consistent(const ChebyshevModel& x, const ChebyshevModel& y) {
        return PolynomialModelRelationsDetail::proves_consistent(x, y);
    }

    //! \brief Prove incompatibility by evaluating at the normalized origin.
    //! \details Even Chebyshev modes can be nonzero at zero; inspecting only
    //! the constant coefficient would not establish a valid witness.
    friend Bool inconsistent(const ChebyshevModel& x, const ChebyshevModel& y) {
        PolynomialModelRelationsDetail::check_compatible(x, y);
        const Vector<ValidatedNumericType> origin(x.argument_size(), ValidatedNumericType(x.precision()));
        return inconsistent(evaluate(x, origin), evaluate(y, origin));
    }

    //! \brief Enclose all common functions; the exact intersection may not be representable.
    friend ChebyshevModel refinement(const ChebyshevModel& x, const ChebyshevModel& y) {
        return PolynomialModelRelationsDetail::common_refinement(x, y);
    }

    //! \brief Preserve the same model for unary positive.
    friend ChebyshevModel operator+(const ChebyshevModel& model) { return model; }
    //! \brief Negate the native polynomial, retaining its symmetric remainder.
    friend ChebyshevModel operator-(const ChebyshevModel& model) {
        return ChebyshevModel(-model._polynomial, model._error, model._properties);
    }
    //! \brief Add two native models, accumulating uniform errors outward.
    friend ChebyshevModel operator+(const ChebyshevModel& left, const ChebyshevModel& right) {
        left._check_compatible(right);
        return left._result(left._polynomial + right._polynomial, left._error + right._error);
    }
    //! \brief Subtract two native models, accumulating independent errors outward.
    friend ChebyshevModel operator-(const ChebyshevModel& left, const ChebyshevModel& right) {
        left._check_compatible(right);
        return left._result(left._polynomial - right._polynomial, left._error + right._error);
    }
    //! \brief Multiply in the Chebyshev basis with a certified product remainder.
    friend ChebyshevModel operator*(const ChebyshevModel& left, const ChebyshevModel& right) {
        left._check_compatible(right);
        const ErrorType error = left._error * right._polynomial.sup_norm() +
                                right._error * left._polynomial.sup_norm() +
                                left._error * right._error;
        return left._result(left._polynomial * right._polynomial, error);
    }
    //! \brief In-place model addition through the same certified arithmetic.
    friend ChebyshevModel& operator+=(ChebyshevModel& model, const ChebyshevModel& other) { return model = model + other; }
    //! \brief In-place model subtraction through the same certified arithmetic.
    friend ChebyshevModel& operator-=(ChebyshevModel& model, const ChebyshevModel& other) { return model = model - other; }
    //! \brief In-place product used by the shared nonnegative power algorithm.
    friend ChebyshevModel& operator*=(ChebyshevModel& model, const ChebyshevModel& other) { return model = model * other; }
    //! \brief Multiply by a native scalar enclosure.
    friend ChebyshevModel operator*(const ChebyshevModel& model, const NumericType& value) {
        _check_value(value, model.precision());
        return model._result(model._polynomial * _native_coefficient(value), model._error * mag(value));
    }
    //! \brief Multiply by a native scalar enclosure.
    friend ChebyshevModel operator*(const NumericType& value, const ChebyshevModel& model) {
        return model * value;
    }
    //! \brief Add a native scalar enclosure.
    friend ChebyshevModel operator+(const ChebyshevModel& model, const NumericType& value) {
        return model + model.create_constant(value);
    }
    //! \brief Add a native scalar enclosure.
    friend ChebyshevModel operator+(const NumericType& value, const ChebyshevModel& model) {
        return model + value;
    }
    //! \brief Subtract a native scalar enclosure.
    friend ChebyshevModel operator-(const ChebyshevModel& model, const NumericType& value) {
        return model - model.create_constant(value);
    }
    //! \brief Subtract a model from a native scalar enclosure.
    friend ChebyshevModel operator-(const NumericType& value, const ChebyshevModel& model) {
        return model.create_constant(value) - model;
    }
    //! \brief Divide by a finite scalar enclosure excluding zero.
    friend ChebyshevModel operator/(const ChebyshevModel& model, const NumericType& value) {
        _check_value(value, model.precision());
        if (value.lower_raw() <= 0 && value.upper_raw() >= 0) {
            throw std::invalid_argument("Chebyshev scalar divisor contains zero.");
        }
        return model * rec(value);
    }
    //! \brief In-place scalar addition for the shared normed-algebra kernel.
    friend ChebyshevModel& operator+=(ChebyshevModel& model, const NumericType& value) { return model = model + value; }
    //! \brief In-place scalar subtraction for the shared normed-algebra kernel.
    friend ChebyshevModel& operator-=(ChebyshevModel& model, const NumericType& value) { return model = model - value; }
    //! \brief In-place scalar multiplication for the shared normed-algebra kernel.
    friend ChebyshevModel& operator*=(ChebyshevModel& model, const NumericType& value) { return model = model * value; }
    //! \brief In-place scalar division for the shared normed-algebra kernel.
    friend ChebyshevModel& operator/=(ChebyshevModel& model, const NumericType& value) { return model = model / value; }

    //! \brief Named algebra operations expose the same native arithmetic to Algebra's type erasure.
    friend ChebyshevModel nul(const ChebyshevModel& model) { return model.create_zero(); }
    //! \brief Forward unary positive to the native operator.
    friend ChebyshevModel pos(const ChebyshevModel& model) { return +model; }
    //! \brief Forward negation to the native operator.
    friend ChebyshevModel neg(const ChebyshevModel& model) { return -model; }
    //! \brief Forward addition to the native operator.
    friend ChebyshevModel add(const ChebyshevModel& x, const ChebyshevModel& y) { return x + y; }
    //! \brief Forward subtraction to the native operator.
    friend ChebyshevModel sub(const ChebyshevModel& x, const ChebyshevModel& y) { return x - y; }
    //! \brief Forward multiplication to the native operator.
    friend ChebyshevModel mul(const ChebyshevModel& x, const ChebyshevModel& y) { return x * y; }
    //! \brief Forward addition to the native scalar operator.
    friend ChebyshevModel add(const ChebyshevModel& x, const NumericType& y) { return x + y; }
    //! \brief Forward addition to the native scalar operator.
    friend ChebyshevModel add(const NumericType& x, const ChebyshevModel& y) { return x + y; }
    //! \brief Forward subtraction to the native scalar operator.
    friend ChebyshevModel sub(const ChebyshevModel& x, const NumericType& y) { return x - y; }
    //! \brief Forward subtraction to the native scalar operator.
    friend ChebyshevModel sub(const NumericType& x, const ChebyshevModel& y) { return x - y; }
    //! \brief Forward multiplication to the native scalar operator.
    friend ChebyshevModel mul(const ChebyshevModel& x, const NumericType& y) { return x * y; }
    //! \brief Forward multiplication to the native scalar operator.
    friend ChebyshevModel mul(const NumericType& x, const ChebyshevModel& y) { return x * y; }
    //! \brief Forward division, preserving the native domain check.
    friend ChebyshevModel div(const ChebyshevModel& x, const NumericType& y) { return x / y; }
    //! \brief Forward division to the native operator.
    friend ChebyshevModel div(const NumericType& x, const ChebyshevModel& y) { return x / y; }
    //! \brief Forward division to the native operator.
    friend ChebyshevModel div(const ChebyshevModel& x, const ChebyshevModel& y) { return x / y; }

    //! \brief Ordinary reciprocal using the existing certified normed-algebra kernel.
    friend ChebyshevModel rec(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Rec{}, model);
    }
    //! \brief Ordinary division after checking dimension and native precision.
    friend ChebyshevModel operator/(const ChebyshevModel& numerator, const ChebyshevModel& denominator) {
        numerator._check_compatible(denominator);
        return numerator * rec(denominator);
    }
    //! \brief Ordinary scalar numerator division at native precision.
    friend ChebyshevModel operator/(const NumericType& numerator, const ChebyshevModel& denominator) {
        _check_value(numerator, denominator.precision());
        return numerator * rec(denominator);
    }
    //! \brief In-place model division through the same certified reciprocal.
    friend ChebyshevModel& operator/=(ChebyshevModel& model, const ChebyshevModel& other) { return model = model / other; }

    //! \brief Halve using a native exact dyadic scalar.
    friend ChebyshevModel hlf(const ChebyshevModel& model) {
        return model * NumericType(0.5_x, model.precision());
    }
    //! \brief Square using the native certified product.
    friend ChebyshevModel sqr(const ChebyshevModel& model) { return model * model; }
    //! \brief Use the common graded-algebra power algorithm with certified products.
    friend ChebyshevModel pow(const ChebyshevModel& model, Nat exponent) {
        return GradedAlgebraOperations<ChebyshevModel>::apply(Pow{}, model, exponent);
    }
    //! \brief Signed integer power, using the certified ordinary reciprocal.
    //! \details Avoid negating the minimum representable signed exponent.
    friend ChebyshevModel pow(const ChebyshevModel& model, Int exponent) {
        if (exponent >= 0) {
            return pow(model, static_cast<Nat>(exponent));
        }
        const Nat magnitude = static_cast<Nat>(-(exponent + 1)) + 1u;
        return pow(rec(model), magnitude);
    }

    //! \brief Ordinary sqrt using the common certified normed-algebra kernel.
    friend ChebyshevModel sqrt(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Sqrt{}, model);
    }
    //! \brief Ordinary exp using the common certified normed-algebra kernel.
    friend ChebyshevModel exp(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Exp{}, model);
    }
    //! \brief Ordinary log using the common certified normed-algebra kernel.
    friend ChebyshevModel log(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Log{}, model);
    }
    //! \brief Ordinary sin using the common certified normed-algebra kernel.
    friend ChebyshevModel sin(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Sin{}, model);
    }
    //! \brief Ordinary cos using the common certified normed-algebra kernel.
    friend ChebyshevModel cos(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Cos{}, model);
    }
    //! \brief Ordinary tan using the common certified normed-algebra kernel.
    friend ChebyshevModel tan(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Tan{}, model);
    }
    //! \brief Ordinary tanh using the common certified normed-algebra kernel.
    friend ChebyshevModel tanh(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Tanh{}, model);
    }
    //! \brief Ordinary asin using the common certified normed-algebra kernel.
    friend ChebyshevModel asin(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Asin{}, model);
    }
    //! \brief Ordinary acos using the common certified normed-algebra kernel.
    friend ChebyshevModel acos(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Acos{}, model);
    }
    //! \brief Ordinary atan using the common certified normed-algebra kernel.
    friend ChebyshevModel atan(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Atan{}, model);
    }
    //! \brief Ordinary sigmoid using the common certified normed-algebra kernel.
    friend ChebyshevModel sigmoid(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Sigmoid{}, model);
    }
    //! \brief Ordinary softplus using the common certified normed-algebra kernel.
    friend ChebyshevModel softplus(const ChebyshevModel& model) {
        return NormedAlgebraOperations<ChebyshevModel>::apply(Softplus{}, model);
    }

    //! \brief Enclose the pointwise absolute value using the shared order kernel.
    friend ChebyshevModel abs(const ChebyshevModel& model) {
        return PolynomialModelOrderDetail::absolute(model);
    }
    //! \brief Enclose the pointwise minimum, preserving certified active branches.
    friend ChebyshevModel min(const ChebyshevModel& x, const ChebyshevModel& y) {
        return PolynomialModelOrderDetail::select(Min{}, x, y);
    }
    //! \brief Enclose the pointwise maximum, preserving certified active branches.
    friend ChebyshevModel max(const ChebyshevModel& x, const ChebyshevModel& y) {
        return PolynomialModelOrderDetail::select(Max{}, x, y);
    }
    //! \brief Compare against a native scalar at the model precision.
    friend ChebyshevModel min(const ChebyshevModel& x, const NumericType& y) {
        return min(x, x.create_constant(y));
    }
    //! \brief Compare a native scalar against a model at its precision.
    friend ChebyshevModel min(const NumericType& x, const ChebyshevModel& y) {
        return min(y.create_constant(x), y);
    }
    //! \brief Compare against a native scalar at the model precision.
    friend ChebyshevModel max(const ChebyshevModel& x, const NumericType& y) {
        return max(x, x.create_constant(y));
    }
    //! \brief Compare a native scalar against a model at its precision.
    friend ChebyshevModel max(const NumericType& x, const ChebyshevModel& y) {
        return max(y.create_constant(x), y);
    }

    //! \brief Select a branch against a generic scalar at the model precision.
    template<class N>
        requires Same<N, GenericNumericType>
    friend ChebyshevModel min(const ChebyshevModel& x, const N& y) { return min(x, NumericType(y, x.precision())); }
    //! \brief Select a branch against a generic scalar at the model precision.
    template<class N>
        requires Same<N, GenericNumericType>
    friend ChebyshevModel min(const N& x, const ChebyshevModel& y) { return min(NumericType(x, y.precision()), y); }
    //! \brief Select a branch against a generic scalar at the model precision.
    template<class N>
        requires Same<N, GenericNumericType>
    friend ChebyshevModel max(const ChebyshevModel& x, const N& y) { return max(x, NumericType(y, x.precision())); }
    //! \brief Select a branch against a generic scalar at the model precision.
    template<class N>
        requires Same<N, GenericNumericType>
    friend ChebyshevModel max(const N& x, const ChebyshevModel& y) { return max(NumericType(x, y.precision()), y); }

    //! \brief Restrict to a normalized subbox and reparameterize it by the unit box.
    //! \details The exact affine image is inside the original unit box. The
    //! interval coefficients enclosing that map may be wider, so do not
    //! use a second domain check on their range. Keep the original error
    //! and policy and do not spend a new sweeping budget.
    ChebyshevModel restriction(const Box<Interval<RawFloatType>>& subbox) const {
        if (BoundingDetail::check_subbox(subbox, argument_size())) {
            return *this;
        }
        return ChebyshevModel(_restricted_polynomial(subbox), _error, _properties);
    }

    //! \brief Restrict the model to the specified normalized subbox.
    friend ChebyshevModel restriction(const ChebyshevModel& model, const Box<Interval<RawFloatType>>& subbox) {
        return model.restriction(subbox);
    }

    //! \brief Restrict one coordinate to its lower, middle or upper half.
    friend ChebyshevModel split(const ChebyshevModel& model, SizeType index, SplitPart part) {
        if (index >= model.argument_size()) {
            throw std::invalid_argument("Chebyshev split requires a valid coordinate.");
        }
        switch (part) {
            case SplitPart::LOWER:
            case SplitPart::MIDDLE:
            case SplitPart::UPPER:
                break;
            default:
                throw std::invalid_argument("Unknown Chebyshev split part.");
        }
        using Axis = Interval<RawFloatType>;
        const Box<Axis> full(model.argument_size(), Axis(-1, 1, model.precision()));
        return model.restriction(full.split(index, part));
    }

    //! \brief Return the lower and upper halves of a normalized coordinate.
    friend Pair<ChebyshevModel, ChebyshevModel> split(const ChebyshevModel& model, SizeType index) {
        return make_pair(split(model, index, SplitPart::LOWER), split(model, index, SplitPart::UPPER));
    }

    //! \brief Insert independent unused variables before and after the existing ones.
    //! \details Embedding changes only mode indices. The stored coefficients,
    //! uniform error and sweeping policy are retained without arithmetic.
    friend ChebyshevModel embed(SizeType before, const ChebyshevModel& model, SizeType after) {
        constexpr SizeType limit = std::numeric_limits<SizeType>::max();
        if (before > limit - model.argument_size() ||
            after > limit - before - model.argument_size()) {
            throw std::invalid_argument("Chebyshev embedding dimension overflows.");
        }
        if (before == 0u && after == 0u) {
            return model;
        }
        return ChebyshevModel(PolynomialType(embed(before, model._polynomial.expansion(), after)),
                              model._error, model._properties);
    }

    //! \brief Embed the uniform error as a new independent normalized coordinate.
    //! \details The linear T1 mode encloses every possible value of the
    //! original remainder, with no new sweeping budget.
    friend ChebyshevModel embed_error(const ChebyshevModel& model) {
        const auto dimension = model.argument_size();
        if (dimension == std::numeric_limits<SizeType>::max()) {
            throw std::invalid_argument("Invalid error embedding dimension.");
        }
        Expansion<MultiIndex, C> terms(dimension + 1u, model.precision());
        PolynomialModelReconditioningDetail::embed_error_terms(model._polynomial.expansion(),
            _native_coefficient(NumericType(model.error().raw())), terms);
        return ChebyshevModel(PolynomialType(terms), ErrorType(0u, model.precision()), model._properties);
    }

    //! \brief Abstract selected variables into an independently certified uniform remainder.
    friend ChebyshevModel discard_variables(const ChebyshevModel& model, const Array<SizeType>& axes) {
        if (axes.empty()) {
            return model;
        }
        const SizeType dimension = model.argument_size();
        PolynomialModelReconditioningDetail::check_discarded_axes(dimension, axes);
        Expansion<MultiIndex, C> terms(dimension - axes.size(), model.precision());
        ErrorType error = model.error();
        PolynomialModelReconditioningDetail::discard_terms(model._polynomial.expansion(), axes, terms, error);
        return ChebyshevModel(PolynomialType(terms), error, model._properties);
    }

    //! \brief Enclose the derivative of the stored polynomial, not the unknown uniform remainder.
    ChebyshevModel polynomial_derivative(SizeType index) const {
        if (index >= argument_size()) {
            throw std::invalid_argument("Polynomial derivative requires a valid coordinate.");
        }
        return _result(derivative(_polynomial, index), ErrorType(0u, precision()));
    }
    //! \brief Require zero uniform remainder and finite singleton coefficients.
    void require_exact_polynomial() const {
        PolynomialModelCalculusDetail::require_exact_polynomial(*this, _polynomial.expansion());
    }
    //! \brief Differentiate a model that determines an exact finite polynomial.
    ChebyshevModel checked_derivative(SizeType index) const {
        if (index >= argument_size()) {
            throw std::invalid_argument("Checked derivative requires a valid coordinate.");
        }
        require_exact_polynomial();
        return polynomial_derivative(index);
    }
    //! \brief Legacy polynomial-only derivative; not a derivative certificate for an uncertain function.
    friend ChebyshevModel derivative(const ChebyshevModel& model, SizeType index) {
        return model.polynomial_derivative(index);
    }
    //! \brief Evaluate the stored polynomial gradient without a containment check.
    //! \details The caller must independently establish the applicable domain
    //! when using this in a physical-coordinate calculation. Finite arguments,
    //! dimensions and precision are still checked. No uniform error is
    //! differentiated and no sweeping budget is spent.
    Covector<ValidatedNumericType> unchecked_polynomial_gradient(const Vector<ValidatedNumericType>& point) const {
        _check_point(point, false);
        return _polynomial_gradient(point);
    }

    //! \brief Enclose the stored polynomial gradient on a normalized subbox.
    //! \details A uniform value remainder cannot certify a derivative.
    Covector<ValidatedNumericType> polynomial_gradient(const Vector<ValidatedNumericType>& point) const {
        _check_point(point, true);
        return _polynomial_gradient(point);
    }

    //! \brief Enclose the gradient of an exact finite polynomial.
    Covector<ValidatedNumericType> checked_gradient(const Vector<ValidatedNumericType>& point) const {
        require_exact_polynomial();
        return polynomial_gradient(point);
    }

    //! \brief Legacy polynomial-part gradient, not a derivative of the unknown remainder.
    friend Covector<ValidatedNumericType> gradient(const ChebyshevModel& model, const Vector<ValidatedNumericType>& point) {
        return model.polynomial_gradient(point);
    }

    //! \brief Integrate along a normalized coordinate from zero to the argument.
    //! \details The integration length is at most one on the unit box; retain
    //! the input uniform error. Native validated calculus encloses coefficient
    //! roundoff, and final sweeping adds discarded modes once.
    friend ChebyshevModel antiderivative(const ChebyshevModel& model, SizeType index) {
        if (index >= model.argument_size()) {
            throw std::invalid_argument("Antiderivative requires a valid coordinate.");
        }
        return model._result(antiderivative(model._polynomial, index), model._error);
    }

    //! \brief Compose after the caller has certified the complete inner ranges.
    //! \details Both the inner polynomial values and the represented function
    //! values must lie in the normalized box. The mean-value bound uses
    //! derivatives of the outer polynomial only; it never differentiates its
    //! arbitrary uniform error. Final sweeping is charged once.
    friend ChebyshevModel unchecked_compose(const ChebyshevModel& outer, const Vector<ChebyshevModel>& inner) {
        if (inner.size() != outer.argument_size()) {
            throw std::invalid_argument("Chebyshev composition requires the outer argument dimension.");
        }
        const auto prototype = inner.zero_element();
        if (!(prototype.precision() == outer.precision())) {
            throw std::invalid_argument("Chebyshev composition requires matching precision.");
        }
        const auto pr = outer.precision();
        const auto dimension = prototype.argument_size();
        Vector<PolynomialType> polynomials(inner.size(), PolynomialType(dimension, pr));
        ErrorType error = outer.error();
        for (SizeType i = 0u; i != inner.size(); ++i) {
            const ChebyshevModel& component = inner[i];
            if (component.argument_size() != dimension || !(component.precision() == pr)) {
                throw std::invalid_argument("Chebyshev composition requires matching inner dimensions and precision.");
            }
            polynomials.set(i, component.polynomial());
            if (component.error().raw() != 0) {
                error += component.error() * derivative(outer._polynomial, i).sup_norm();
            }
        }
        return outer._result(compose(outer._polynomial, polynomials), error);
    }

    //! \brief Compose after validating the complete inner ranges with the selected method.
    //! \details Keep bounding independent of the stored polynomial basis.
    //! Native vectors retain source-domain metadata even at zero arity.
    template<class Arguments>
    ChebyshevModel checked_compose(const Arguments& inner, const BoundingSelection& method = BoundingMethod::Native,
                                   SizeType subdivision_depth = 0u) const {
        return unchecked_compose(*this, NormalizedCompositionDetail::checked_arguments(*this, inner, method, subdivision_depth));
    }

    //! \brief Preserve the existing checked Native composition semantics.
    friend ChebyshevModel compose(const ChebyshevModel& outer, const Vector<ChebyshevModel>& inner) {
        return outer.checked_compose(inner);
    }

    //! \brief Substitute a certified constant coordinate, reducing the argument dimension.
    ChebyshevModel checked_partial_evaluate(SizeType index, const ValidatedNumericType& value) const {
        const ChebyshevModel& outer = *this;
        if (index >= outer.argument_size()) {
            throw std::invalid_argument("Chebyshev partial evaluation index out of range.");
        }
        _check_value(value, outer.precision());
        if (value.lower_raw() < -1 || value.upper_raw() > 1) {
            throw std::invalid_argument("Chebyshev partial evaluation outside the normalized box.");
        }
        const SizeType dimension = outer.argument_size() - 1u;
        const auto prototype = zero(dimension, outer._properties);
        Vector<ChebyshevModel> arguments(outer.argument_size(), prototype);
        for (SizeType i = 0u; i != outer.argument_size(); ++i) {
            arguments.set(i, i == index ? prototype.create_constant(value)
                                        : prototype.create_coordinate(i < index ? i : i - 1u));
        }
        return compose(outer, arguments);
    }

    //! \brief Substitute with the same checked native semantics.
    friend ChebyshevModel partial_evaluate(const ChebyshevModel& outer, SizeType index, const NumericType& value) {
        return outer.checked_partial_evaluate(index, value);
    }
};

//! \brief Evaluate a native Chebyshev model vector at a common numeric argument.
//! \details Retain scalar checked validated semantics or approximate polynomial
//! semantics according to the argument type. No physical-domain certificate
//! is assumed by this normalized entry point.
template<class P, class C, class X>
    requires (Same<X, typename ChebyshevModel<P, C>::ValidatedNumericType> ||
              Same<X, typename ChebyshevModel<P, C>::ApproximateNumericType>)
auto evaluate(const Vector<ChebyshevModel<P, C>>& models, const Vector<X>& point) {
    return PolynomialModelEvaluationDetail::vector_evaluate(models, [&](const ChebyshevModel<P, C>& model) {
        return evaluate(model, point);
    });
}

//! \brief Componentwise substitution through the common normalized model helper.
template<class P, class C>
Vector<ChebyshevModel<P, C>> partial_evaluate(
    const Vector<ChebyshevModel<P, C>>& outer, SizeType index,
    const typename ChebyshevModel<P, C>::NumericType& value) {
    return NormalizedCompositionDetail::vector_partial_evaluate(outer, index, value);
}

//! \brief Embed every component over a larger independent argument space.
template<class P, class C>
Vector<ChebyshevModel<P, C>> embed(SizeType before, const Vector<ChebyshevModel<P, C>>& models, SizeType after) {
    return NormalizedCompositionDetail::vector_embed(before, models, after);
}

//! \brief Split every component through the common native vector helper.
template<class P, class C>
Vector<ChebyshevModel<P, C>> split(const Vector<ChebyshevModel<P, C>>& models, SizeType index, SplitPart part) {
    return NormalizedCompositionDetail::vector_split(models, index, part);
}

//! \brief Combine native vectors over disjoint independent argument spaces.
template<class P, class C>
Vector<ChebyshevModel<P, C>> combine(const Vector<ChebyshevModel<P, C>>& left,
                                    const Vector<ChebyshevModel<P, C>>& right) {
    return NormalizedCompositionDetail::vector_combine(left, right);
}

//! \brief Compose a native vector after one common normalized domain check.
//! \details Retain the checked Native semantics of scalar Chebyshev
//! composition. A native empty output has a prototype with valid outer
//! argument characteristics, unlike an untyped empty sequence.
template<class P, class C>
Vector<ChebyshevModel<P, C>> compose(
    const Vector<ChebyshevModel<P, C>>& outer,
    const Vector<ChebyshevModel<P, C>>& inner) {
    if (outer.size() == 0u) {
        const auto prototype = outer.zero_element();
        NormalizedCompositionDetail::checked_arguments(prototype, inner, BoundingMethod::Native, 0u);
        return NormalizedCompositionDetail::unchecked_vector_compose(outer, inner);
    }
    return checked_compose_vector(outer, inner);
}

//! \brief Operator-tag adapter for the native model; no independent numerical algorithms.
//! \details Ordinary smooth operations are inherited from the same
//! NormedAlgebraOperations used by the model's free functions.
template<class P, class C>
struct AlgebraOperations<ChebyshevModel<P, C>> : NormedAlgebraOperations<ChebyshevModel<P, C>> {
    using M = ChebyshevModel<P, C>;
    using X = typename M::NumericType;
    using ModelType = M;
    using NumericType = X;
    using NormedAlgebraOperations<M>::apply;
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Nul, const M& x) { return x.create_zero(); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Pos, const M& x) { return +x; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Neg, const M& x) { return -x; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Hlf, const M& x) { return hlf(x); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Sqr, const M& x) { return sqr(x); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Pow, const M& x, Nat n) { return pow(x, n); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Pow, const M& x, Int n) { return pow(x, n); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Abs, const M& x) { return abs(x); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Add, const M& x, const M& y) { return x + y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Add, const M& x, const X& y) { return x + y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Add, const X& x, const M& y) { return x + y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Sub, const M& x, const M& y) { return x - y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Sub, const M& x, const X& y) { return x - y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Sub, const X& x, const M& y) { return x - y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Mul, const M& x, const M& y) { return x * y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Mul, const M& x, const X& y) { return x * y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Mul, const X& x, const M& y) { return x * y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Div, const M& x, const M& y) { return x / y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Div, const M& x, const X& y) { return x / y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Div, const X& x, const M& y) { return x / y; }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Min, const M& x, const M& y) { return min(x, y); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Min, const M& x, const X& y) { return min(x, y); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Min, const X& x, const M& y) { return min(x, y); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Max, const M& x, const M& y) { return max(x, y); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Max, const M& x, const X& y) { return max(x, y); }
    //! \brief Forward the operation to the native model arithmetic.
    static M apply(Max, const X& x, const M& y) { return max(x, y); }
};

//! \brief Validated model with native bounds coefficients at the selected raw precision.
template<class F>
using ValidatedBoundsChebyshevModel = ChebyshevModel<ValidatedTag, Bounds<F>>;
using ValidatedBoundsChebyshevModelDP = ValidatedBoundsChebyshevModel<FloatDP>;
using ValidatedBoundsChebyshevModelMP = ValidatedBoundsChebyshevModel<FloatMP>;

//! \brief Validated model with native directed-interval coefficients at the selected raw precision.
template<class F>
using ValidatedIntervalChebyshevModel = ChebyshevModel<ValidatedTag, UpperInterval<F>>;
using ValidatedIntervalChebyshevModelDP = ValidatedIntervalChebyshevModel<FloatDP>;
using ValidatedIntervalChebyshevModelMP = ValidatedIntervalChebyshevModel<FloatMP>;

} // namespace Ariadne

#endif // ARIADNE_CHEBYSHEV_MODEL_HPP
