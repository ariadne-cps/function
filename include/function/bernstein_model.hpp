/***************************************************************************
 *            function/bernstein_model.hpp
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

/** @file function/bernstein_model.hpp
 *  @brief Validated models with a native tensor Bernstein polynomial part.
 */
#ifndef ARIADNE_BERNSTEIN_MODEL_HPP
#define ARIADNE_BERNSTEIN_MODEL_HPP

#include <limits>
#include <stdexcept>
#include <utility>

#include "algebra/bernstein_polynomial.hpp"
#include "algebra/covector.hpp"
#include "algebra/operations.hpp"
#include "algebra/sweeper.hpp"
#include "function/declarations.hpp"
#include "function/domain.hpp"
#include "function/function_traits.hpp"
#include "function/polynomial_model_algebra.hpp"
#include "function/polynomial_model_bounding.hpp"
#include "function/polynomial_model_composition.hpp"
#include "function/polynomial_model_evaluation.hpp"
#include "function/polynomial_model_order.hpp"
#include "function/polynomial_model_properties.hpp"
#include "function/polynomial_model_reconditioning.hpp"
#include "function/polynomial_model_relations.hpp"
#include "function/validated_polynomial_model_detail.hpp"
#include "numeric/dyadic.hpp"

namespace Ariadne {

namespace BernsteinModelDetail {

//! \brief Pull a unit-chart control tensor back to centered monomials.
//! \details All transformations use the original validated coefficient type.
template<class C>
MultivariatePolynomial<C> centered_monomial(const MultivariateBernsteinPolynomial<C>& polynomial) {
    const auto pr = polynomial.precision();
    const auto dimension = polynomial.argument_size();
    const auto monomial = polynomial.to_monomial();
    if (dimension == 0u) {
        return monomial;
    }
    using Monomial = MultivariatePolynomial<C>;
    const C half(0.5_x, pr);
    Vector<Monomial> coordinates(dimension, Monomial::constant(dimension, C(0u, pr)));
    for (SizeType axis = 0u; axis != dimension; ++axis) {
        coordinates.set(axis, Monomial::coordinate(dimension, axis, C(0u, pr)) * half + half);
    }
    return compose(monomial, coordinates);
}

//! \brief Transform centered monomials to unit-chart Bernstein controls.
//! \details Substitute s = 2*u - 1; no model sweeping or remainder manipulation.
template<class C>
MultivariateBernsteinPolynomial<C> from_centered_monomial(const MultivariatePolynomial<C>& centered) {
    const auto pr = centered.zero_coefficient().precision();
    const auto dimension = centered.argument_size();
    using Monomial = MultivariatePolynomial<C>;
    using Representation = MultivariateBernsteinPolynomial<C>;
    if (dimension == 0u) {
        return Representation::from_monomial(centered);
    }
    const C chart_scale(2u, pr);
    const C chart_offset(-1, pr);
    Vector<Monomial> coordinates(dimension, Monomial::constant(dimension, C(0u, pr)));
    for (SizeType axis = 0u; axis != dimension; ++axis) {
        coordinates.set(axis, Monomial::coordinate(dimension, axis, C(0u, pr)) * chart_scale + chart_offset);
    }
    return Representation::from_monomial(compose(centered, coordinates));
}

} // namespace BernsteinModelDetail

//! \brief A native Bernstein control tensor and a certified uniform remainder.
//! \details The Function chart is [-1,1]^n; the stored Algebra polynomial
//! is on [0,1]^n, with u=(s+1)/2. Coefficient uncertainty is retained in
//! the original coefficient family. The uniform error is separate.
template<class P, class C>
class BernsteinModel
    : public DispatchConcreteGenericAlgebraNumberOperations<
          BernsteinModel<P, C>, typename FunctionModelTraits<P, typename C::PrecisionType>::NumericType, Number<P>> {
  public:
    using Paradigm = P;
    using CoefficientType = C;
    using PrecisionType = typename C::PrecisionType;
    using ErrorPrecisionType = PrecisionType;
    using Traits = FunctionModelTraits<P, PrecisionType>;
    using RawFloatType = typename Traits::RawFloatType;
    using NumericType = typename Traits::NumericType;
    using ValidatedNumericType = NumericType;
    using GenericNumericType = typename Traits::GenericNumericType;
    using ValueType = typename Traits::ValueType;
    using ScalarFunctionType = ValidatedScalarMultivariateFunction;
    using VectorFunctionType = ValidatedVectorMultivariateFunction;
    using ApproximateNumericType = FloatApproximation<PrecisionType>;
    using RangeType = typename Traits::RangeType;
    using NormType = typename Traits::NormType;
    using ErrorType = typename Traits::ErrorType;
    using CodomainType = IntervalDomainType;
    using PropertiesType = Sweeper<RawFloatType>;
    using PolynomialType = MultivariateBernsteinPolynomial<C>;
    using CharacteristicsType = Tuple<SizeType, PropertiesType>;

    static_assert(Same<P, ValidatedTag> && (Same<C, NumericType> || Same<C, UpperInterval<RawFloatType>>),
                  "Only validated Bounds and Interval coefficient backends are implemented.");

  private:
    using NativeCoefficient = ValidatedPolynomialModelDetail::NativeCoefficient<C, RawFloatType>;
    PolynomialType _polynomial;
    ErrorType _error;
    PropertiesType _properties;

    //! \brief Validate a stored coefficient without changing its precision.
    static void _check_coefficient(const C& value, PrecisionType pr) {
        NativeCoefficient::check_coefficient(value, pr, "Bernstein coefficient endpoints require matching precision.",
            "Bernstein model requires finite ordered bounds at matching precision.");
    }

    //! \brief Reject incompatible normalized dimensions and native precisions.
    void _check_compatible(const BernsteinModel& other) const {
        if (argument_size() != other.argument_size() || !(precision() == other.precision())) {
            throw std::invalid_argument("Bernstein model arithmetic requires matching dimension and precision.");
        }
    }

    //! \brief Validate scalar arithmetic operands before using the native kernel.
    void _check_scalar(const NumericType& value) const {
        NativeCoefficient::check_value(value, precision(), "Bernstein model requires finite ordered bounds at matching precision.");
    }

    //! \brief Construct an unsimplified result, preserving the stored policy.
    //! \details Explicit degree changes and sweeps must not recursively apply
    //! the automatic policy.
    BernsteinModel _result(PolynomialType polynomial, const ErrorType& error) const {
        return BernsteinModel(std::move(polynomial), error, _properties);
    }

    //! \brief Apply the stored policy once to an arithmetic result.
    BernsteinModel _arithmetic_result(PolynomialType polynomial, const ErrorType& error) const {
        auto result = _result(std::move(polynomial), error);
        result.sweep();
        return result;
    }

    //! \brief Visit dense controls in storage order, including a nullary constant.
    template<class Visitor>
    void _visit_indexed_coefficients(Visitor visitor) const {
        for (SizeType offset = 0u; offset != _polynomial.number_of_terms(); ++offset) {
            MultiIndex index = MultiIndex::zero(argument_size());
            SizeType remaining = offset;
            for (SizeType axis = 0u; axis != argument_size(); ++axis) {
                const SizeType extent = static_cast<SizeType>(_polynomial.degree(axis)) + 1u;
                index[axis] = static_cast<DegreeType>(remaining % extent);
                remaining /= extent;
            }
            visitor(index, _polynomial[index]);
        }
    }

    //! \brief Visit each native coefficient without exposing mutable storage.
    template<class Visitor>
    void _visit_coefficients(Visitor visitor) const {
        _visit_indexed_coefficients([&](const MultiIndex&, const C& value) { visitor(value); });
    }

    //! \brief Validate all native controls.
    void _check_coefficients() const {
        _visit_coefficients([this](const C& value) { _check_coefficient(value, precision()); });
    }

    //! \brief Check dimensions and precision, optionally certifying normalized containment.
    void _check_point(const Vector<NumericType>& point, bool check_domain) const {
        NativeCoefficient::check_point(point, argument_size(), precision(), check_domain,
            "Bernstein evaluation requires matching dimension and precision.",
            "Bernstein model requires finite ordered bounds at matching precision.",
            "Bernstein evaluation outside the normalized box.");
    }

    //! \brief Map native Function arguments once to the Algebra chart.
    Vector<C> _unit_point(const Vector<NumericType>& point) const {
        const NumericType one(1u, precision());
        Vector<C> unit_point(argument_size(), C(0u, precision()));
        for (SizeType axis = 0u; axis != argument_size(); ++axis) {
            unit_point.set(axis, NativeCoefficient::native(hlf(point[axis] + one)));
        }
        return unit_point;
    }

    //! \brief Evaluate only after checking the actual Function chart argument.
    NumericType _evaluate(const Vector<NumericType>& point, bool check_domain = true) const {
        _check_point(point, check_domain);
        const NumericType value = NativeCoefficient::bounds(evaluate(_polynomial, _unit_point(point)));
        return value + NumericType(-_error.raw(), _error.raw());
    }

    //! \brief Evaluate the native polynomial gradient, without sweeping or differentiating the remainder.
    Covector<NumericType> _polynomial_gradient(const Vector<NumericType>& point) const {
        const auto native = _unit_point(point);
        Covector<NumericType> result(argument_size(), precision());
        for (SizeType axis = 0u; axis != argument_size(); ++axis) {
            result[axis] = hlf(NativeCoefficient::bounds(evaluate(derivative(_polynomial, axis), native)));
        }
        return result;
    }

    //! \brief Restrict the control tensor to a previously checked Function subbox.
    //! \details Map the exact subbox endpoints outward at model precision.
    //! No remainder is charged and no sweeping is applied by the pullback.
    PolynomialType _restricted_polynomial(const Box<Interval<RawFloatType>>& subbox) const {
        const auto pr = precision();
        const NumericType one(1u, pr);
        Vector<C> offset(argument_size(), C(0u, pr));
        Vector<C> scale(argument_size(), C(0u, pr));
        for (SizeType axis = 0u; axis != argument_size(); ++axis) {
            const NumericType lower(NumericType(subbox[axis].lower_bound()), pr);
            const NumericType upper(NumericType(subbox[axis].upper_bound()), pr);
            offset.set(axis, NativeCoefficient::native(hlf(lower + one)));
            if (subbox[axis].lower_bound() != subbox[axis].upper_bound()) {
                scale.set(axis, NativeCoefficient::native(hlf(upper - lower)));
            }
        }
        return _polynomial.affine_restrict(offset, scale);
    }

  public:
    //! \brief Construct a zero model at the selected native precision.
    BernsteinModel(SizeType dimension, PropertiesType properties)
        : _polynomial(dimension, properties.precision()), _error(0u, properties.precision()),
          _properties(std::move(properties)) {}

    //! \brief Adopt native control coefficients and an independently certified remainder.
    BernsteinModel(PolynomialType polynomial, ErrorType error, PropertiesType properties)
        : _polynomial(std::move(polynomial)), _error(std::move(error)), _properties(std::move(properties)) {
        if (!(_polynomial.precision() == _properties.precision())) {
            throw std::invalid_argument("Bernstein polynomial and policy require matching precision.");
        }
        NativeCoefficient::check_error(_error, precision(), "Bernstein model requires a finite nonnegative error at matching precision.");
        _check_coefficients();
    }

    //! \brief Construct a zero model with the supplied dimension and policy.
    static BernsteinModel zero(SizeType dimension, PropertiesType properties) {
        return BernsteinModel(dimension, std::move(properties));
    }

    //! \brief Construct a constant enclosure with zero uniform remainder.
    static BernsteinModel constant(SizeType dimension, const NumericType& value, PropertiesType properties) {
        const auto pr = properties.precision();
        NativeCoefficient::check_value(value, pr, "Bernstein model requires finite ordered bounds at matching precision.");
        return BernsteinModel(PolynomialType::constant(MultiIndex::zero(dimension), NativeCoefficient::native(value)),
                              ErrorType(0u, pr), std::move(properties));
    }

    //! \brief Enclose a generic validated number at the native working precision.
    template<class N>
        requires Same<N, GenericNumericType>
    static BernsteinModel constant(SizeType dimension, const N& value, PropertiesType properties) {
        const NumericType enclosure(value, properties.precision());
        return constant(dimension, enclosure, std::move(properties));
    }

    //! \brief Construct a zero polynomial with unit uniform remainder.
    static BernsteinModel unit_ball(SizeType dimension, PropertiesType properties) {
        const ErrorType error(1u, properties.precision());
        return zero(dimension, std::move(properties)).create_ball(error);
    }

    //! \brief Construct a Function coordinate s_i=2*u_i-1 using native control points.
    static BernsteinModel coordinate(SizeType dimension, SizeType index, PropertiesType properties) {
        if (index >= dimension) {
            throw std::invalid_argument("Bernstein coordinate index out of range.");
        }
        const auto pr = properties.precision();
        PolynomialType polynomial(MultiIndex::unit(dimension, index), pr);
        polynomial.set_coefficient(MultiIndex::zero(dimension), C(-1, pr));
        polynomial.set_coefficient(MultiIndex::unit(dimension, index), C(1u, pr));
        return BernsteinModel(std::move(polynomial), ErrorType(0u, pr), std::move(properties));
    }

    //! \brief Construct an affine map from the Function chart to a DP physical interval.
    static BernsteinModel scaling(SizeType dimension, SizeType index, const IntervalDomainType& interval,
                                  PropertiesType properties) {
        if (index >= dimension || !is_finite(interval.lower_bound()) ||
            !is_finite(interval.upper_bound()) || !(interval.lower_bound() <= interval.upper_bound())) {
            throw std::invalid_argument("Bernstein scaling requires a valid coordinate and finite ordered interval.");
        }
        const auto pr = properties.precision();
        // On the Bernstein chart the affine control points are the physical
        // endpoints themselves. Lift their exact dyadics directly, avoiding
        // midpoint/half-width cancellation and intermediate DP arithmetic.
        const NumericType lower(Dyadic(interval.lower_bound()), pr);
        if (interval.lower_bound() == interval.upper_bound()) {
            return constant(dimension, lower, std::move(properties));
        }
        const NumericType upper(Dyadic(interval.upper_bound()), pr);
        PolynomialType polynomial(MultiIndex::unit(dimension, index), pr);
        polynomial.set_coefficient(MultiIndex::zero(dimension), NativeCoefficient::native(lower));
        polynomial.set_coefficient(MultiIndex::unit(dimension, index), NativeCoefficient::native(upper));
        return BernsteinModel(std::move(polynomial), ErrorType(0u, pr), std::move(properties));
    }

    //! \brief Construct homogeneous zero models, including empty output.
    static Vector<BernsteinModel> zeros(SizeType count, SizeType dimension, PropertiesType properties) {
        return Vector<BernsteinModel>(count, zero(dimension, properties));
    }

    //! \brief Construct homogeneous native constants.
    static Vector<BernsteinModel> constants(SizeType dimension, const Vector<NumericType>& values,
                                           PropertiesType properties) {
        return PolynomialModelConstructionDetail::generate(values.size(), zero(dimension, properties),
            [&](SizeType i) { return constant(dimension, values[i], properties); });
    }

    //! \brief Construct all Function normalized coordinates.
    static Vector<BernsteinModel> coordinates(SizeType dimension, PropertiesType properties) {
        return PolynomialModelConstructionDetail::generate(dimension, zero(dimension, properties),
            [&](SizeType i) { return coordinate(dimension, i, properties); });
    }

    //! \brief Construct native coordinatewise maps to the exact DP physical box.
    static Vector<BernsteinModel> scalings(const BoxDomainType& box, PropertiesType properties) {
        return PolynomialModelConstructionDetail::generate(box.size(), zero(box.size(), properties),
            [&](SizeType i) { return scaling(box.size(), i, box[i], properties); });
    }

    //! \brief Construct a compatible zero.
    BernsteinModel create_zero() const { return zero(argument_size(), _properties); }
    //! \brief Create a compatible zero from a model prototype.
    BernsteinModel create() const { return create_zero(); }
    //! \brief Construct a compatible constant.
    BernsteinModel create_constant(const NumericType& value) const {
        return constant(argument_size(), value, _properties);
    }
    //! \brief Enclose a generic validated number at the current model precision.
    template<class N>
        requires Same<N, GenericNumericType>
    BernsteinModel create_constant(const N& value) const {
        return create_constant(NumericType(value, precision()));
    }
    //! \brief Lift an exact integer at the model's actual precision.
    template<BuiltinIntegral N>
    BernsteinModel create_constant(N value) const {
        return create_constant(NumericType(value, precision()));
    }
    //! \brief Construct a compatible coordinate.
    BernsteinModel create_coordinate(SizeType index) const {
        return coordinate(argument_size(), index, _properties);
    }
    //! \brief Construct a compatible pure uniform remainder.
    BernsteinModel create_ball(const ErrorType& error) const {
        auto result = create_zero();
        result.set_error(error);
        return result;
    }

    //! \brief Assign a constant while retaining normalized domain and policy.
    BernsteinModel& operator=(const NumericType& value) {
        return *this = create_constant(value);
    }

    //! \brief Assign a generic constant at the native precision.
    template<class N>
        requires Same<N, GenericNumericType>
    BernsteinModel& operator=(const N& value) {
        return *this = create_constant(value);
    }

    //! \brief Reset the model to zero, retaining domain and policy.
    void clear() { *this = create_zero(); }

    //! \brief Exchange the complete native representation, error and policy.
    void swap(BernsteinModel& other) {
        using std::swap;
        swap(_polynomial, other._polynomial);
        swap(_error, other._error);
        swap(_properties, other._properties);
    }

    //! \brief Compare native numerical representations, not semantic policy equality.
    friend Bool same(const BernsteinModel& left, const BernsteinModel& right) {
        if (left.precision() != right.precision() || left._error.raw() != right._error.raw() ||
            left.argument_size() != right.argument_size() ||
            !(left._polynomial.degrees() == right._polynomial.degrees())) {
            return false;
        }
        Bool equal = true;
        left._visit_indexed_coefficients([&](const MultiIndex& index, const C& value) {
            equal = equal && same(value, right._polynomial[index]);
        });
        return equal;
    }

    //! \brief Return the dimension of the normalized box.
    SizeType argument_size() const { return _polynomial.argument_size(); }
    //! \brief Return the total representation degree.
    DegreeType degree() const { return _polynomial.degree(); }
    //! \brief Return the dense control tensor cardinality, including zeros.
    SizeType number_of_terms() const { return _polynomial.number_of_terms(); }
    //! \brief Return the native numerical precision.
    PrecisionType precision() const { return _polynomial.precision(); }
    //! \brief Return the Function normalized domain.
    UnitBox domain() const { return UnitBox(argument_size()); }
    //! \brief Return the stored sweeping policy.
    PropertiesType properties() const { return _properties; }
    //! \brief Preserve dimension and policy for compatible construction.
    CharacteristicsType characteristics() const { return std::make_pair(argument_size(), _properties); }
    //! \brief Inspect native Bernstein storage on [0,1]^n.
    const PolynomialType& polynomial() const { return _polynomial; }

    //! \brief Explicit monomial enclosure on the Function chart [-1,1]^n.
    //! \details Convert only a temporary polynomial. Retain the native
    //! coefficient arithmetic until the scalar Bounds export boundary.
    //! The separate uniform remainder is not included here.
    Expansion<MultiIndex, NumericType> monomial_expansion_enclosure() const {
        const auto monomial = BernsteinModelDetail::centered_monomial(_polynomial);
        Expansion<MultiIndex, NumericType> result(argument_size(), precision());
        for (auto term: monomial.expansion()) {
            result.append(term.index(), NativeCoefficient::bounds(C(term.coefficient())));
        }
        return result;
    }

    //! \brief Read a native control coefficient.
    C operator[](const MultiIndex& index) const { return _polynomial[index]; }
    //! \brief Replace a control coefficient at matching native precision.
    void set_coefficient(const MultiIndex& index, const C& value) {
        _check_coefficient(value, precision());
        _polynomial.set_coefficient(index, value);
    }
    //! \brief Return the separate uniform remainder.
    const ErrorType& error() const { return _error; }
    //! \brief Replace the uniform remainder with a certified compatible error.
    void set_error(const ErrorType& error) {
        NativeCoefficient::check_error(error, precision(), "Bernstein model requires a finite nonnegative error at matching precision.");
        _error = error;
    }

    //! \brief Explicitly discard the uniform remainder, changing the represented enclosure.
    BernsteinModel& clobber() {
        set_error(ErrorType(0u, precision()));
        return *this;
    }

    //! \brief Change the sweeping policy without changing the represented enclosure.
    void set_properties(const PropertiesType& properties) {
        if (!(properties.precision() == precision())) {
            throw std::invalid_argument("Bernstein sweeping policy requires matching precision.");
        }
        _properties = properties;
    }

    //! \brief Elevate the native tensor degrees without adding a uniform error.
    //! \details Outward rounding is retained in the new control coefficients.
    BernsteinModel& elevate_degree(const MultiIndex& target_degrees) {
        if (target_degrees.size() != argument_size()) {
            throw std::invalid_argument("Bernstein elevation requires matching dimension.");
        }
        for (SizeType axis = 0u; axis != argument_size(); ++axis) {
            if (target_degrees[axis] < _polynomial.degree(axis)) {
                throw std::invalid_argument("Bernstein elevation cannot decrease an axis degree.");
            }
        }
        *this = _result(_polynomial.elevate_degree(target_degrees), _error);
        return *this;
    }

    //! \brief Reduce native tensor degrees and charge the certified final residual once.
    //! \details Control indices are not sparse monomial or Chebyshev modes.
    //! Use Algebra's degree reduction and residual certificate, not deletion
    //! of controls whose index exceeds a total-degree limit.
    BernsteinModel& reduce_degree(const MultiIndex& target_degrees) {
        if (target_degrees.size() != argument_size()) {
            throw std::invalid_argument("Bernstein reduction requires matching dimension.");
        }
        for (SizeType axis = 0u; axis != argument_size(); ++axis) {
            if (target_degrees[axis] > _polynomial.degree(axis)) {
                throw std::invalid_argument("Bernstein reduction cannot increase an axis degree.");
            }
        }
        if (target_degrees == _polynomial.degrees()) {
            return *this;
        }
        auto candidate = _polynomial.reduce_degree(target_degrees);
        const ErrorType error = _error + ErrorType(candidate.second.raw());
        *this = _result(std::move(candidate.first), error);
        return *this;
    }

    //! \brief Reduce one native tensor axis, retaining all other degrees.
    BernsteinModel& reduce_degree(SizeType axis, DegreeType target_degree) {
        if (axis >= argument_size()) {
            throw std::invalid_argument("Bernstein reduction axis out of range.");
        }
        MultiIndex target = _polynomial.degrees();
        target[axis] = target_degree;
        return reduce_degree(target);
    }

    //! \brief Enforce a total representation degree cap by native reduction.
    //! \details Choose a deterministic componentwise target by decrementing
    //! the largest remaining axis degree (lowest axis wins ties). This is
    //! not a claim of optimal approximation or a per-axis degree cap.
    BernsteinModel& truncate(DegreeType maximum_degree) {
        if (degree() <= maximum_degree) {
            return *this;
        }
        MultiIndex target = _polynomial.degrees();
        SizeType total = degree();
        while (total > maximum_degree) {
            SizeType selected = 0u;
            for (SizeType axis = 1u; axis != argument_size(); ++axis) {
                if (target[axis] > target[selected]) {
                    selected = axis;
                }
            }
            target[selected] = static_cast<DegreeType>(target[selected] - 1u);
            --total;
        }
        return reduce_degree(target);
    }

    //! \brief Zero controls of magnitude at most cutoff, retaining tensor degrees.
    //! \details The nonnegative Bernstein basis functions form a partition
    //! of unity, so the maximum discarded magnitude bounds the whole
    //! residual. Charge that bound once, in addition to the existing error.
    BernsteinModel& sweep(const RawFloatType& cutoff) {
        if (!(cutoff.precision() == precision()) || !is_finite(cutoff) || !(cutoff >= 0)) {
            throw std::invalid_argument("Bernstein sweeping requires a finite nonnegative cutoff at matching precision.");
        }
        auto polynomial = _polynomial;
        const auto charge = polynomial.sweep(mag(NativeCoefficient::native(NumericType(cutoff))));
        const ErrorType error = _error + ErrorType(charge.raw());
        *this = _result(std::move(polynomial), error);
        return *this;
    }

    //! \brief Apply a compatible policy once without replacing the stored policy.
    //! \details Mandatory total-degree reduction precedes optional removal.
    //! Absolute thresholds are strict; relative thresholds use the native
    //! polynomial sup norm. A budget limits the sum of the mandatory residual
    //! and the maximum discarded control magnitude, not the existing error.
    //! Sparse mode-index-dependent policies have no implicit Bernstein meaning.
    BernsteinModel& sweep(const PropertiesType& properties) {
        if (!(properties.precision() == precision())) {
            throw std::invalid_argument("Bernstein sweeping policy requires matching precision.");
        }
        const auto* policy = properties.raw_const_pointer();
        if (dynamic_cast<const TrivialSweeper<RawFloatType>*>(policy) ||
            dynamic_cast<const NullSweeper<RawFloatType>*>(policy)) {
            return *this;
        }
        const auto cap = properties.hard_degree_cap();
        const auto threshold = properties.absolute_sweep_threshold();
        const auto budget = properties.ordinary_sweep_budget();
        const auto* relative = dynamic_cast<const RelativeThresholdSweeper<RawFloatType>*>(policy);
        if ((!cap && !threshold && !budget && !relative) ||
            (threshold && budget) || (relative && (threshold || budget))) {
            throw std::invalid_argument("Sweeping policy has no supported native Bernstein interpretation.");
        }
        const auto check_parameter = [this](const RawFloatType& value) {
            if (!(value.precision() == precision()) || !is_finite(value) || !(value >= 0)) {
                throw std::invalid_argument("Invalid native Bernstein sweeping parameter.");
            }
        };
        if (threshold) { check_parameter(*threshold); }
        if (budget) { check_parameter(*budget); }
        if (relative) { check_parameter(relative->relative_sweep_threshold()); }

        // Track the charge of this invocation separately from the original
        // remainder. Commit the candidate only after all checks succeed.
        auto candidate = *this;
        candidate._error = ErrorType(0u, precision());
        if (cap) {
            candidate.truncate(*cap);
        }
        if (threshold || budget || relative) {
            const auto polynomial_norm = candidate._polynomial.sup_norm();
            RawFloatType cutoff(0u, precision());
            candidate._visit_coefficients([&](const C& coefficient) {
                const auto magnitude = mag(coefficient);
                const auto& raw = magnitude.raw();
                bool discard = false;
                if (threshold) {
                    discard = raw < *threshold;
                } else if (budget) {
                    const ErrorType charge = candidate._error + ErrorType(raw);
                    discard = charge.raw() <= *budget;
                } else {
                    discard = relative->discard(raw, polynomial_norm.raw());
                }
                if (discard && raw > cutoff) {
                    cutoff = raw;
                }
            });
            // The selected set is a magnitude prefix. Algebra's inclusive
            // sweep at its largest selected magnitude charges its max once.
            if (cutoff > 0) {
                candidate.sweep(cutoff);
            }
        }
        candidate.set_error(_error + candidate._error);
        *this = std::move(candidate);
        return *this;
    }

    //! \brief Apply the stored policy.
    BernsteinModel& sweep() { return sweep(_properties); }
    //! \brief Apply the stored policy.
    BernsteinModel& simplify() { return sweep(); }
    //! \brief Apply an explicit policy without replacing the stored policy.
    BernsteinModel& simplify(const PropertiesType& properties) { return sweep(properties); }

    //! \brief Bound the polynomial and remainder using the native control tensor.
    NormType norm() const {
        const NormType polynomial_norm(UpperBound<RawFloatType>(_polynomial.sup_norm().raw()));
        return polynomial_norm + NormType(UpperBound<RawFloatType>(_error.raw()));
    }
    //! \brief Representable centre of the certified native control hull.
    //! \details The first Bernstein control is not a constant-mode coefficient.
    RawFloatType average() const {
        return NumericType(cast_singleton(range())).value();
    }
    //! \brief Centre used by the shared normed algebra, not point evaluation.
    ValueType value() const { return average(); }
    //! \brief Outward radius about exactly the same representable centre.
    //! \details Include coefficient uncertainty and the uniform remainder.
    NormType radius() const {
        const NumericType enclosure(cast_singleton(range()));
        const RawFloatType centre = enclosure.value();
        const RawFloatType lower_distance = sub(up, centre, enclosure.lower_raw());
        const RawFloatType upper_distance = sub(up, enclosure.upper_raw(), centre);
        return NormType(UpperBound<RawFloatType>(max(lower_distance, upper_distance)));
    }

    //! \brief Report a certified enclosure for normed-algebra diagnostics.
    friend OutputStream& operator<<(OutputStream& os, const BernsteinModel& model) {
        return os << "BernsteinModel(range=" << model.range() << ", error=" << model._error << ")";
    }

    //! \brief Return the common series tolerance hint at native precision.
    RawFloatType tolerance() const {
        return PolynomialModelPropertiesDetail::tolerance(_properties);
    }

    //! \brief Bound the magnitude of all represented functions.
    friend NormType norm(const BernsteinModel& model) { return model.norm(); }
    //! \brief Bound the magnitude of all represented functions.
    friend NormType mag(const BernsteinModel& model) { return model.norm(); }

    //! \brief Return a certified convex-hull enclosure, adding the remainder once.
    RangeType range() const {
        const NumericType enclosure = NativeCoefficient::bounds(_polynomial.range());
        return make_interval(enclosure + NumericType(-_error.raw(), _error.raw()));
    }
    //! \brief Select a certified full-domain bound independently of the stored basis.
    RangeType range(BoundingMethod method, SizeType subdivision_depth = 0u) const {
        const Box<Interval<RawFloatType>> full(argument_size(), Interval<RawFloatType>(-1, 1, precision()));
        return range(full, method, subdivision_depth);
    }

    //! \brief Bound the same native model on a normalized subbox.
    RangeType range(const Box<Interval<RawFloatType>>& subbox, BoundingMethod method,
                    SizeType subdivision_depth = 0u) const {
        BoundingDetail::check(method, subdivision_depth);
        const Bool full = BoundingDetail::check_subbox(subbox, argument_size());
        const auto enclose = [&](const PolynomialType& polynomial) -> RangeType {
            if (method == BoundingMethod::Bernstein) {
                return BoundingDetail::bernstein_control_range(polynomial, _error, subdivision_depth);
            }
            const auto monomial = BernsteinModelDetail::centered_monomial(polynomial);
            if (method == BoundingMethod::Taylor) {
                return BoundingDetail::taylor_range<C>(monomial.expansion(), _error);
            }
            const auto chebyshev = MultivariateChebyshevPolynomial<C>::from_monomial(monomial);
            return BoundingDetail::chebyshev_range<C>(chebyshev.expansion(), _error);
        };
        return full ? enclose(_polynomial) : enclose(_restricted_polynomial(subbox));
    }

    //! \brief Intersect independent full-domain certificates.
    RangeType range(const BoundingPolicy& policy, SizeType subdivision_depth = 0u) const {
        return BoundingDetail::evaluate_policy(policy, subdivision_depth,
            [this](BoundingMethod method, SizeType depth) { return this->range(method, depth); });
    }

    //! \brief Intersect independent subbox certificates.
    RangeType range(const Box<Interval<RawFloatType>>& subbox, const BoundingPolicy& policy,
                    SizeType subdivision_depth = 0u) const {
        return BoundingDetail::evaluate_policy(policy, subdivision_depth,
            [this, &subbox](BoundingMethod method, SizeType depth) { return this->range(subbox, method, depth); });
    }

    //! \brief Return the outward DP domain-facing codomain.
    CodomainType codomain() const { return BoundingDetail::model_codomain(range()); }

    //! \brief Evaluate the stored polynomial approximately in the native Bernstein basis.
    //! \details Like the existing approximate Taylor and Chebyshev paths,
    //! this is not a certified enclosure and does not include the uniform
    //! value remainder. Retain the promoted arithmetic result type.
    friend auto evaluate(const BernsteinModel& model, const Vector<ApproximateNumericType>& point)
        -> ArithmeticType<CoefficientType, ApproximateNumericType> {
        if (point.size() != model.argument_size() ||
            !(point.zero_element().precision() == model.precision())) {
            throw std::invalid_argument("Approximate Bernstein evaluation requires matching dimension and precision.");
        }
        const auto pr = model.precision();
        const ApproximateNumericType one(1u, pr);
        const ApproximateNumericType half(0.5_x, pr);
        Vector<ApproximateNumericType> unit_point(model.argument_size(), ApproximateNumericType(0u, pr));
        for (SizeType i = 0u; i != point.size(); ++i) {
            if (!(point[i].precision() == pr) || !is_finite(point[i].raw())) {
                throw std::invalid_argument("Approximate Bernstein evaluation requires finite native arguments.");
            }
            unit_point.set(i, (point[i] + one) * half);
        }
        return evaluate(model._polynomial, unit_point);
    }

    //! \brief Evaluate on a native Bounds point or subbox of the Function chart.
    friend NumericType evaluate(const BernsteinModel& model, const Vector<NumericType>& point) {
        return model._evaluate(point);
    }
    //! \brief Evaluate with the same checked native semantics.
    NumericType operator()(const Vector<NumericType>& point) const { return _evaluate(point); }


    //! \brief Evaluate after independent certification of actual normalized arguments.
    //! \details Outward physical normalization may widen an argument beyond
    //! the unit box; this does not certify arbitrary extrapolation.
    friend NumericType unchecked_evaluate(const BernsteinModel& model, const Vector<NumericType>& point) {
        return model._evaluate(point, false);
    }

    //! \brief Restrict to a normalized subbox and reparameterize on [-1,1]^n.
    //! \details The certified exact pullback preserves the uniform error and
    //! policy without spending another sweeping budget.
    BernsteinModel restriction(const Box<Interval<RawFloatType>>& subbox) const {
        if (BoundingDetail::check_subbox(subbox, argument_size())) {
            return *this;
        }
        return _result(_restricted_polynomial(subbox), _error);
    }

    //! \brief Restrict the model to a normalized subbox.
    friend BernsteinModel restriction(const BernsteinModel& model, const Box<Interval<RawFloatType>>& subbox) {
        return model.restriction(subbox);
    }

    //! \brief Restrict one coordinate to its lower, middle or upper half.
    friend BernsteinModel split(const BernsteinModel& model, SizeType index, SplitPart part) {
        if (index >= model.argument_size()) {
            throw std::invalid_argument("Bernstein split requires a valid coordinate.");
        }
        switch (part) {
            case SplitPart::LOWER:
            case SplitPart::MIDDLE:
            case SplitPart::UPPER:
                break;
            default:
                throw std::invalid_argument("Unknown Bernstein split part.");
        }
        using Axis = Interval<RawFloatType>;
        const Box<Axis> full(model.argument_size(), Axis(-1, 1, model.precision()));
        return model.restriction(full.split(index, part));
    }

    //! \brief Return both half-box pullbacks.
    friend Pair<BernsteinModel, BernsteinModel> split(const BernsteinModel& model, SizeType index) {
        return make_pair(split(model, index, SplitPart::LOWER), split(model, index, SplitPart::UPPER));
    }

    //! \brief Insert independent unused variables with representation degree zero.
    //! \details Copy native controls without coefficient arithmetic or sweeping.
    friend BernsteinModel embed(SizeType before, const BernsteinModel& model, SizeType after) {
        constexpr SizeType limit = std::numeric_limits<SizeType>::max();
        const SizeType source_dimension = model.argument_size();
        if (before > limit - source_dimension || after > limit - before - source_dimension) {
            throw std::invalid_argument("Bernstein embedding dimension overflows.");
        }
        if (before == 0u && after == 0u) {
            return model;
        }
        const SizeType dimension = before + source_dimension + after;
        MultiIndex degrees = MultiIndex::zero(dimension);
        for (SizeType axis = 0u; axis != source_dimension; ++axis) {
            degrees[before + axis] = model._polynomial.degree(axis);
        }
        PolynomialType polynomial(degrees, model.precision());
        model._visit_indexed_coefficients([&](const MultiIndex& index, const C& value) {
            MultiIndex target = MultiIndex::zero(dimension);
            for (SizeType axis = 0u; axis != source_dimension; ++axis) {
                target[before + axis] = index[axis];
            }
            polynomial.set_coefficient(target, value);
        });
        return model._result(std::move(polynomial), model._error);
    }

    //! \brief Represent the uniform remainder by a new independent normalized coordinate.
    //! \details The two control faces enclose p-e and p+e, respectively.
    //! A zero error only requires an unused degree-zero axis. No sweeping
    //! or change of coefficient family is performed.
    friend BernsteinModel embed_error(const BernsteinModel& model) {
        const SizeType dimension = model.argument_size();
        if (dimension == std::numeric_limits<SizeType>::max()) {
            throw std::invalid_argument("Invalid error embedding dimension.");
        }
        if (model._error.raw() == 0) {
            return embed(0u, model, 1u);
        }
        const auto pr = model.precision();
        const C error_coefficient = NativeCoefficient::native(NumericType(model._error.raw()));
        MultiIndex degrees = MultiIndex::zero(dimension + 1u);
        for (SizeType axis = 0u; axis != dimension; ++axis) {
            degrees[axis] = model._polynomial.degree(axis);
        }
        degrees[dimension] = 1u;
        PolynomialType polynomial(degrees, pr);
        model._visit_indexed_coefficients([&](const MultiIndex& index, const C& value) {
            MultiIndex target = MultiIndex::zero(dimension + 1u);
            for (SizeType axis = 0u; axis != dimension; ++axis) {
                target[axis] = index[axis];
            }
            polynomial.set_coefficient(target, value - error_coefficient);
            target[dimension] = 1u;
            polynomial.set_coefficient(target, value + error_coefficient);
        });
        return model._result(std::move(polynomial), ErrorType(0u, pr));
    }

    //! \brief Abstract selected variables into a certified uniform remainder.
    //! \details Reduce all discarded axes to degree zero using Algebra's
    //! native final-residual certificate, then remove those degree-zero axes
    //! structurally. A control index is not a sparse mode index: deleting
    //! nonzero indices would not implement variable abstraction.
    friend BernsteinModel discard_variables(const BernsteinModel& model, const Array<SizeType>& axes) {
        const SizeType dimension = model.argument_size();
        PolynomialModelReconditioningDetail::check_discarded_axes(dimension, axes);
        if (axes.empty()) {
            return model;
        }
        const auto kept = complement(dimension, axes);
        MultiIndex target_degrees = model._polynomial.degrees();
        for (SizeType axis: axes) {
            target_degrees[axis] = 0u;
        }
        auto reduced = model;
        reduced.reduce_degree(target_degrees);
        MultiIndex degrees = MultiIndex::zero(kept.size());
        for (SizeType axis = 0u; axis != kept.size(); ++axis) {
            degrees[axis] = target_degrees[kept[axis]];
        }
        PolynomialType polynomial(degrees, model.precision());
        reduced._visit_indexed_coefficients([&](const MultiIndex& index, const C& value) {
            MultiIndex target = MultiIndex::zero(kept.size());
            for (SizeType axis = 0u; axis != kept.size(); ++axis) {
                target[axis] = index[kept[axis]];
            }
            polynomial.set_coefficient(target, value);
        });
        return model._result(std::move(polynomial), reduced._error);
    }

    //! \brief Substitute a certified constant coordinate, reducing argument dimension.
    //! \details Reuse the native composition kernel and its final policy application.
    BernsteinModel checked_partial_evaluate(SizeType index, const NumericType& value) const {
        if (index >= argument_size()) {
            throw std::invalid_argument("Bernstein partial evaluation index out of range.");
        }
        _check_scalar(value);
        if (value.lower_raw() < -1 || value.upper_raw() > 1) {
            throw std::invalid_argument("Bernstein partial evaluation outside the normalized box.");
        }
        const auto prototype = zero(argument_size() - 1u, _properties);
        Vector<BernsteinModel> arguments(argument_size(), prototype);
        for (SizeType axis = 0u; axis != argument_size(); ++axis) {
            arguments.set(axis, axis == index ? prototype.create_constant(value)
                                             : prototype.create_coordinate(axis < index ? axis : axis - 1u));
        }
        return checked_compose(arguments);
    }

    //! \brief Substitute one normalized coordinate with the checked native semantics.
    friend BernsteinModel partial_evaluate(const BernsteinModel& model, SizeType index, const NumericType& value) {
        return model.checked_partial_evaluate(index, value);
    }

    //! \brief Differentiate only the stored polynomial in Function coordinates.
    BernsteinModel polynomial_derivative(SizeType index) const {
        if (index >= argument_size()) {
            throw std::invalid_argument("Polynomial derivative requires a valid coordinate.");
        }
        return _arithmetic_result(derivative(_polynomial, index) * C(0.5_x, precision()), ErrorType(0u, precision()));
    }

    //! \brief Require an exact polynomial before certifying a function derivative.
    void require_exact_polynomial() const {
        if (_error.raw() != 0) {
            throw std::invalid_argument("Checked derivative requires zero uniform remainder.");
        }
        _visit_coefficients([](const C& coefficient) {
            const auto enclosure = NativeCoefficient::bounds(coefficient);
            if (!is_finite(enclosure.lower_raw()) || enclosure.lower_raw() != enclosure.upper_raw()) {
                throw std::invalid_argument("Checked derivative requires finite singleton coefficients.");
            }
        });
    }

    //! \brief Differentiate a model determining an exact polynomial.
    BernsteinModel checked_derivative(SizeType index) const {
        require_exact_polynomial();
        return polynomial_derivative(index);
    }

    //! \brief Polynomial-only derivative, not a certificate for an arbitrary remainder.
    friend BernsteinModel derivative(const BernsteinModel& model, SizeType index) {
        return model.polynomial_derivative(index);
    }

    //! \brief Evaluate the polynomial gradient after independent domain certification.
    //! \details Does not certify the derivative of an arbitrary value remainder.
    Covector<NumericType> unchecked_polynomial_gradient(const Vector<NumericType>& point) const {
        _check_point(point, false);
        return _polynomial_gradient(point);
    }

    //! \brief Evaluate the stored polynomial gradient on the normalized box.
    Covector<NumericType> polynomial_gradient(const Vector<NumericType>& point) const {
        _check_point(point, true);
        return _polynomial_gradient(point);
    }

    //! \brief Enclose the gradient only when the model determines an exact polynomial.
    Covector<NumericType> checked_gradient(const Vector<NumericType>& point) const {
        require_exact_polynomial();
        return polynomial_gradient(point);
    }

    //! \brief Legacy polynomial-part gradient, not a derivative of the unknown remainder.
    friend Covector<NumericType> gradient(const BernsteinModel& model, const Vector<NumericType>& point) {
        return model.polynomial_gradient(point);
    }

    //! \brief Integrate from the Function zero face, corresponding to u_i=1/2.
    //! \details Algebra's primitive is anchored at u_i=0. Subtract its
    //! pullback to u_i=1/2 and multiply by two for the chart Jacobian.
    //! The original uniform error bounds the integral on paths of length
    //! at most one. Apply the policy only after the complete primitive.
    friend BernsteinModel antiderivative(const BernsteinModel& model, SizeType index) {
        if (index >= model.argument_size()) {
            throw std::invalid_argument("Antiderivative requires a valid coordinate.");
        }
        const auto pr = model.precision();
        const auto primitive = antiderivative(model._polynomial, index);
        Vector<C> offset(model.argument_size(), C(0u, pr));
        Vector<C> scale(model.argument_size(), C(1u, pr));
        offset.set(index, C(0.5_x, pr));
        scale.set(index, C(0u, pr));
        const auto anchor = primitive.affine_restrict(offset, scale);
        return model._arithmetic_result((primitive - anchor) * C(2u, pr), model._error);
    }

    //! \brief Substitute native polynomial parts after certification of the inner domain.
    //! \details The caller must establish that both the inner polynomial values
    //! and the represented function values are in [-1,1]^n. The outer tensor
    //! is on [0,1]^n, so substitute (q_i+1)/2 and bound each perturbation by
    //! e_i/2 times the native unit-chart partial derivative sup norm.
    //! Never differentiate the arbitrary outer uniform remainder. Apply the
    //! outer policy once, after the complete native polynomial substitution.
    friend BernsteinModel unchecked_compose(const BernsteinModel& outer, const Vector<BernsteinModel>& inner) {
        if (inner.size() != outer.argument_size()) {
            throw std::invalid_argument("Bernstein composition requires the outer argument dimension.");
        }
        const auto prototype = inner.zero_element();
        const auto pr = outer.precision();
        if (!(prototype.precision() == pr)) {
            throw std::invalid_argument("Bernstein composition requires matching precision.");
        }
        const SizeType dimension = prototype.argument_size();
        Vector<PolynomialType> polynomials(inner.size(), PolynomialType(dimension, pr));
        const C one(1u, pr);
        const C half(0.5_x, pr);
        ErrorType error = outer.error();
        for (SizeType i = 0u; i != inner.size(); ++i) {
            const BernsteinModel& component = inner[i];
            if (component.argument_size() != dimension || !(component.precision() == pr)) {
                throw std::invalid_argument("Bernstein composition requires matching inner dimensions and precision.");
            }
            polynomials.set(i, (component.polynomial() + one) * half);
            if (component.error().raw() != 0 && outer._polynomial.degree(i) != 0u) {
                const ErrorType unit_error = component.error() * mag(half);
                error += unit_error * derivative(outer._polynomial, i).sup_norm();
            }
        }
        return outer._arithmetic_result(compose(outer._polynomial, polynomials), error);
    }

    //! \brief Compose after the shared normalized domain check with independent bounding.
    template<class Arguments>
    BernsteinModel checked_compose(const Arguments& inner, const std::optional<BoundingSelection>& method = std::nullopt,
                                    SizeType subdivision_depth = 0u) const {
        return unchecked_compose(*this, NormalizedCompositionDetail::checked_arguments(*this, inner, method, subdivision_depth));
    }

    //! \brief Ordinary checked composition using native Bernstein certificates.
    friend BernsteinModel compose(const BernsteinModel& outer, const Vector<BernsteinModel>& inner) {
        return outer.checked_compose(inner);
    }

    //! \brief Prove containment using the shared sufficient certificate.
    friend Bool refines(const BernsteinModel& x, const BernsteinModel& y) {
        return PolynomialModelRelationsDetail::proves_refines(x, y);
    }

    //! \brief Prove compatibility; failure to prove is not incompatibility.
    friend Bool consistent(const BernsteinModel& x, const BernsteinModel& y) {
        return PolynomialModelRelationsDetail::proves_consistent(x, y);
    }

    //! \brief Prove incompatibility at the normalized origin (unit chart midpoint).
    //! \details A zero control index is a corner, not the value at the origin.
    friend Bool inconsistent(const BernsteinModel& x, const BernsteinModel& y) {
        PolynomialModelRelationsDetail::check_compatible(x, y);
        const Vector<ValidatedNumericType> origin(x.argument_size(), ValidatedNumericType(0u, x.precision()));
        return inconsistent(evaluate(x, origin), evaluate(y, origin));
    }

    //! \brief Enclose every common function without promising an exact intersection.
    friend BernsteinModel refinement(const BernsteinModel& x, const BernsteinModel& y) {
        return PolynomialModelRelationsDetail::common_refinement(x, y);
    }

    //! \brief Enclose pointwise absolute value using the shared certified order kernel.
    friend BernsteinModel abs(const BernsteinModel& model) {
        return PolynomialModelOrderDetail::absolute(model);
    }
    //! \brief Enclose the pointwise minimum in native Bernstein storage.
    friend BernsteinModel min(const BernsteinModel& x, const BernsteinModel& y) {
        return PolynomialModelOrderDetail::select(Min{}, x, y);
    }
    //! \brief Enclose the pointwise maximum in native Bernstein storage.
    friend BernsteinModel max(const BernsteinModel& x, const BernsteinModel& y) {
        return PolynomialModelOrderDetail::select(Max{}, x, y);
    }
    //! \brief Compare with a native scalar at the model precision.
    friend BernsteinModel min(const BernsteinModel& x, const NumericType& y) {
        return min(x, x.create_constant(y));
    }
    friend BernsteinModel min(const NumericType& x, const BernsteinModel& y) {
        return min(y.create_constant(x), y);
    }
    friend BernsteinModel max(const BernsteinModel& x, const NumericType& y) {
        return max(x, x.create_constant(y));
    }
    friend BernsteinModel max(const NumericType& x, const BernsteinModel& y) {
        return max(y.create_constant(x), y);
    }

    //! \brief Select a branch against a generic scalar at the model precision.
    template<class N>
        requires Same<N, GenericNumericType>
    friend BernsteinModel min(const BernsteinModel& x, const N& y) { return min(x, NumericType(y, x.precision())); }
    //! \brief Select a branch against a generic scalar at the model precision.
    template<class N>
        requires Same<N, GenericNumericType>
    friend BernsteinModel min(const N& x, const BernsteinModel& y) { return min(NumericType(x, y.precision()), y); }
    //! \brief Select a branch against a generic scalar at the model precision.
    template<class N>
        requires Same<N, GenericNumericType>
    friend BernsteinModel max(const BernsteinModel& x, const N& y) { return max(x, NumericType(y, x.precision())); }
    //! \brief Select a branch against a generic scalar at the model precision.
    template<class N>
        requires Same<N, GenericNumericType>
    friend BernsteinModel max(const N& x, const BernsteinModel& y) { return max(NumericType(x, y.precision()), y); }

    //! \brief Preserve the native model under unary positive.
    friend BernsteinModel operator+(const BernsteinModel& model) { return model; }
    //! \brief Negate the native control tensor, preserving the symmetric remainder.
    friend BernsteinModel operator-(const BernsteinModel& model) {
        return model._result(-model._polynomial, model._error);
    }
    //! \brief Add native tensors after degree alignment, accumulating independent errors.
    friend BernsteinModel operator+(const BernsteinModel& left, const BernsteinModel& right) {
        left._check_compatible(right);
        return left._arithmetic_result(left._polynomial + right._polynomial, left._error + right._error);
    }
    //! \brief Subtract native tensors, accumulating independent errors.
    friend BernsteinModel operator-(const BernsteinModel& left, const BernsteinModel& right) {
        left._check_compatible(right);
        return left._arithmetic_result(left._polynomial - right._polynomial, left._error + right._error);
    }
    //! \brief Multiply native control tensors and certify the uniform product remainder.
    friend BernsteinModel operator*(const BernsteinModel& left, const BernsteinModel& right) {
        left._check_compatible(right);
        const ErrorType error = ValidatedPolynomialModelDetail::product_error(
            left._error, left._polynomial.sup_norm(), right._error, right._polynomial.sup_norm());
        return left._arithmetic_result(left._polynomial * right._polynomial, error);
    }

    //! \brief Add a native scalar enclosure without changing the tensor degree.
    friend BernsteinModel operator+(const BernsteinModel& model, const NumericType& value) {
        model._check_scalar(value);
        return model._arithmetic_result(model._polynomial + NativeCoefficient::native(value), model._error);
    }
    //! \brief Add a native scalar enclosure.
    friend BernsteinModel operator+(const NumericType& value, const BernsteinModel& model) { return model + value; }
    //! \brief Subtract a native scalar enclosure.
    friend BernsteinModel operator-(const BernsteinModel& model, const NumericType& value) {
        model._check_scalar(value);
        return model._arithmetic_result(model._polynomial - NativeCoefficient::native(value), model._error);
    }
    //! \brief Subtract a native model from a scalar enclosure.
    friend BernsteinModel operator-(const NumericType& value, const BernsteinModel& model) {
        model._check_scalar(value);
        return model._arithmetic_result(NativeCoefficient::native(value) - model._polynomial, model._error);
    }
    //! \brief Multiply by a native scalar enclosure, charging its full magnitude.
    friend BernsteinModel operator*(const BernsteinModel& model, const NumericType& value) {
        model._check_scalar(value);
        return model._arithmetic_result(model._polynomial * NativeCoefficient::native(value), model._error * mag(value));
    }
    //! \brief Multiply by a native scalar enclosure.
    friend BernsteinModel operator*(const NumericType& value, const BernsteinModel& model) { return model * value; }
    //! \brief Divide by a finite scalar enclosure excluding zero.
    friend BernsteinModel operator/(const BernsteinModel& model, const NumericType& value) {
        model._check_scalar(value);
        if (value.lower_raw() <= 0 && value.upper_raw() >= 0) {
            throw std::invalid_argument("Bernstein scalar divisor contains zero.");
        }
        return model * rec(value);
    }

    //! \brief In-place addition via the same certified arithmetic.
    friend BernsteinModel& operator+=(BernsteinModel& model, const BernsteinModel& other) { return model = model + other; }
    //! \brief In-place subtraction via the same certified arithmetic.
    friend BernsteinModel& operator-=(BernsteinModel& model, const BernsteinModel& other) { return model = model - other; }
    //! \brief In-place product, including self-aliasing.
    friend BernsteinModel& operator*=(BernsteinModel& model, const BernsteinModel& other) { return model = model * other; }
    //! \brief In-place scalar addition.
    friend BernsteinModel& operator+=(BernsteinModel& model, const NumericType& value) { return model = model + value; }
    //! \brief In-place scalar subtraction.
    friend BernsteinModel& operator-=(BernsteinModel& model, const NumericType& value) { return model = model - value; }
    //! \brief In-place scalar multiplication.
    friend BernsteinModel& operator*=(BernsteinModel& model, const NumericType& value) { return model = model * value; }
    //! \brief In-place scalar division.
    friend BernsteinModel& operator/=(BernsteinModel& model, const NumericType& value) { return model = model / value; }

    //! \brief Named algebra operations expose the same native arithmetic to Algebra's type erasure.
    friend BernsteinModel nul(const BernsteinModel& model) { return model.create_zero(); }
    //! \brief Forward unary positive to the native operator.
    friend BernsteinModel pos(const BernsteinModel& model) { return +model; }
    //! \brief Forward negation to the native operator.
    friend BernsteinModel neg(const BernsteinModel& model) { return -model; }
    //! \brief Forward addition to the native operator.
    friend BernsteinModel add(const BernsteinModel& x, const BernsteinModel& y) { return x + y; }
    //! \brief Forward subtraction to the native operator.
    friend BernsteinModel sub(const BernsteinModel& x, const BernsteinModel& y) { return x - y; }
    //! \brief Forward multiplication to the native operator.
    friend BernsteinModel mul(const BernsteinModel& x, const BernsteinModel& y) { return x * y; }
    //! \brief Forward addition to the native scalar operator.
    friend BernsteinModel add(const BernsteinModel& x, const NumericType& y) { return x + y; }
    //! \brief Forward addition to the native scalar operator.
    friend BernsteinModel add(const NumericType& x, const BernsteinModel& y) { return x + y; }
    //! \brief Forward subtraction to the native scalar operator.
    friend BernsteinModel sub(const BernsteinModel& x, const NumericType& y) { return x - y; }
    //! \brief Forward subtraction to the native scalar operator.
    friend BernsteinModel sub(const NumericType& x, const BernsteinModel& y) { return x - y; }
    //! \brief Forward multiplication to the native scalar operator.
    friend BernsteinModel mul(const BernsteinModel& x, const NumericType& y) { return x * y; }
    //! \brief Forward multiplication to the native scalar operator.
    friend BernsteinModel mul(const NumericType& x, const BernsteinModel& y) { return x * y; }
    //! \brief Forward division, preserving the native domain check.
    friend BernsteinModel div(const BernsteinModel& x, const NumericType& y) { return x / y; }
    //! \brief Forward division to the native operator.
    friend BernsteinModel div(const NumericType& x, const BernsteinModel& y) { return x / y; }
    //! \brief Forward division to the native operator.
    friend BernsteinModel div(const BernsteinModel& x, const BernsteinModel& y) { return x / y; }

    //! \brief Ordinary reciprocal using the existing certified normed-algebra kernel.
    friend BernsteinModel rec(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Rec{}, model);
    }
    //! \brief Ordinary division after checking dimension and native precision.
    friend BernsteinModel operator/(const BernsteinModel& numerator, const BernsteinModel& denominator) {
        numerator._check_compatible(denominator);
        return numerator * rec(denominator);
    }
    //! \brief Ordinary scalar numerator division at native precision.
    friend BernsteinModel operator/(const NumericType& numerator, const BernsteinModel& denominator) {
        denominator._check_scalar(numerator);
        return numerator * rec(denominator);
    }
    //! \brief In-place model division through the same certified reciprocal.
    friend BernsteinModel& operator/=(BernsteinModel& model, const BernsteinModel& other) { return model = model / other; }

    //! \brief Halve using an exact native dyadic scalar.
    friend BernsteinModel hlf(const BernsteinModel& model) {
        return model * NumericType(0.5_x, model.precision());
    }
    //! \brief Square with the same certified product remainder.
    friend BernsteinModel sqr(const BernsteinModel& model) { return model * model; }
    //! \brief Raise to a nonnegative integer power using the shared graded-algebra kernel.
    friend BernsteinModel pow(const BernsteinModel& model, Nat exponent) {
        return GradedAlgebraOperations<BernsteinModel>::apply(Pow{}, model, exponent);
    }
    //! \brief Signed integer power, using the certified ordinary reciprocal.
    //! \details Avoid negating the minimum representable signed exponent.
    friend BernsteinModel pow(const BernsteinModel& model, Int exponent) {
        if (exponent >= 0) {
            return pow(model, static_cast<Nat>(exponent));
        }
        const Nat magnitude = static_cast<Nat>(-(exponent + 1)) + 1u;
        return pow(rec(model), magnitude);
    }

    //! \brief Ordinary sqrt using the common certified normed-algebra kernel.
    friend BernsteinModel sqrt(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Sqrt{}, model);
    }
    //! \brief Ordinary exp using the common certified normed-algebra kernel.
    friend BernsteinModel exp(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Exp{}, model);
    }
    //! \brief Ordinary log using the common certified normed-algebra kernel.
    friend BernsteinModel log(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Log{}, model);
    }
    //! \brief Ordinary sin using the common certified normed-algebra kernel.
    friend BernsteinModel sin(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Sin{}, model);
    }
    //! \brief Ordinary cos using the common certified normed-algebra kernel.
    friend BernsteinModel cos(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Cos{}, model);
    }
    //! \brief Ordinary tan using the common certified normed-algebra kernel.
    friend BernsteinModel tan(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Tan{}, model);
    }
    //! \brief Ordinary tanh using the common certified normed-algebra kernel.
    friend BernsteinModel tanh(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Tanh{}, model);
    }
    //! \brief Ordinary asin using the common certified normed-algebra kernel.
    friend BernsteinModel asin(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Asin{}, model);
    }
    //! \brief Ordinary acos using the common certified normed-algebra kernel.
    friend BernsteinModel acos(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Acos{}, model);
    }
    //! \brief Ordinary atan using the common certified normed-algebra kernel.
    friend BernsteinModel atan(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Atan{}, model);
    }
    //! \brief Ordinary sigmoid using the common certified normed-algebra kernel.
    friend BernsteinModel sigmoid(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Sigmoid{}, model);
    }
    //! \brief Ordinary softplus using the common certified normed-algebra kernel.
    friend BernsteinModel softplus(const BernsteinModel& model) {
        return NormedAlgebraOperations<BernsteinModel>::apply(Softplus{}, model);
    }

};

//! \brief Evaluate native Bernstein components, retaining the selected scalar result type.
template<class P, class C, class X>
    requires (Same<X, typename BernsteinModel<P, C>::ValidatedNumericType> ||
              Same<X, typename BernsteinModel<P, C>::ApproximateNumericType>)
auto evaluate(const Vector<BernsteinModel<P, C>>& models, const Vector<X>& point) {
    return PolynomialModelEvaluationDetail::vector_evaluate(models, [&](const BernsteinModel<P, C>& model) {
        return evaluate(model, point);
    });
}

//! \brief Componentwise substitution, including typed empty outputs.
template<class P, class C>
Vector<BernsteinModel<P, C>> partial_evaluate(const Vector<BernsteinModel<P, C>>& models, SizeType index,
                                             const typename BernsteinModel<P, C>::NumericType& value) {
    return NormalizedCompositionDetail::vector_partial_evaluate(models, index, value);
}

//! \brief Embed native vector components on a larger independent domain.
template<class P, class C>
Vector<BernsteinModel<P, C>> embed(SizeType before, const Vector<BernsteinModel<P, C>>& models, SizeType after) {
    return NormalizedCompositionDetail::vector_embed(before, models, after);
}

//! \brief Restrict native vector components to a half-box.
template<class P, class C>
Vector<BernsteinModel<P, C>> split(const Vector<BernsteinModel<P, C>>& models, SizeType index, SplitPart part) {
    return NormalizedCompositionDetail::vector_split(models, index, part);
}

//! \brief Combine vectors on disjoint independent domains.
template<class P, class C>
Vector<BernsteinModel<P, C>> combine(const Vector<BernsteinModel<P, C>>& left,
                                    const Vector<BernsteinModel<P, C>>& right) {
    return NormalizedCompositionDetail::vector_combine(left, right);
}

//! \brief Give each vector component its own independent error coordinate.
template<class P, class C>
Vector<BernsteinModel<P, C>> embed_error(const Vector<BernsteinModel<P, C>>& models) {
    return PolynomialModelReconditioningDetail::vector_embed_error(models);
}

//! \brief Abstract selected variables consistently in all vector components.
template<class P, class C>
Vector<BernsteinModel<P, C>> discard_variables(const Vector<BernsteinModel<P, C>>& models,
                                               const Array<SizeType>& axes) {
    return PolynomialModelReconditioningDetail::vector_discard_variables(models, axes);
}

//! \brief Compose native vector outputs with a single common inner-domain check.
//! \details A typed empty output preserves the source dimension and precision.
template<class P, class C>
Vector<BernsteinModel<P, C>> compose(const Vector<BernsteinModel<P, C>>& outer,
                                     const Vector<BernsteinModel<P, C>>& inner) {
    if (outer.size() == 0u) {
        const auto prototype = outer.zero_element();
        NormalizedCompositionDetail::checked_arguments(prototype, inner, std::nullopt, 0u);
        return NormalizedCompositionDetail::unchecked_vector_compose(outer, inner);
    }
    return checked_compose_vector(outer, inner);
}

//! \brief Use the common operator-tag adapter with native Bernstein arithmetic.
template<class P, class C>
struct AlgebraOperations<BernsteinModel<P, C>> : PolynomialModelAlgebraOperations<BernsteinModel<P, C>> {};

//! \brief Validated Bernstein model with native Bounds coefficients.
template<class F>
using ValidatedBoundsBernsteinModel = BernsteinModel<ValidatedTag, Bounds<F>>;
using ValidatedBoundsBernsteinModelDP = ValidatedBoundsBernsteinModel<FloatDP>;
using ValidatedBoundsBernsteinModelMP = ValidatedBoundsBernsteinModel<FloatMP>;

//! \brief Validated Bernstein model with native directed Interval coefficients.
template<class F>
using ValidatedIntervalBernsteinModel = BernsteinModel<ValidatedTag, UpperInterval<F>>;
using ValidatedIntervalBernsteinModelDP = ValidatedIntervalBernsteinModel<FloatDP>;
using ValidatedIntervalBernsteinModelMP = ValidatedIntervalBernsteinModel<FloatMP>;

} // namespace Ariadne

#endif // ARIADNE_BERNSTEIN_MODEL_HPP
