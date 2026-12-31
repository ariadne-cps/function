/***************************************************************************
 *            function/taylor_model.tpl.hpp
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

/** @file function/taylor_model.tpl.hpp
 *  @brief Template implementations for Taylor models.
 */

#include <algorithm>
#include <iomanip>
#include <limits>
#include <optional>
#include <stdexcept>
#include <tuple>
#include <typeinfo>
#include <vector>

#include "algebra/algebra_operations.tpl.hpp"
#include "algebra/bernstein_polynomial.hpp"
#include "algebra/covector.hpp"
#include "algebra/differential.hpp"
#include "algebra/evaluate.tpl.hpp"
#include "algebra/expansion.hpp"
#include "algebra/expansion.inl.hpp"
#include "algebra/matrix.hpp"
#include "algebra/series.hpp"
#include "algebra/sweeping_diagnostics.hpp"
#include "algebra/vector.hpp"
#include "function/function.hpp"
#include "function/polynomial_model_bounding.hpp"
#include "function/polynomial_model_order.hpp"
#include "function/polynomial_model_reconditioning.hpp"
#include "function/polynomial_model_relations.hpp"
#include "function/taylor_composition_evidence.hpp"
#include "function/taylor_model.hpp"
#include "function/taylor_multiplication_control.hpp"
#include "numeric/numeric.hpp"
#include "numeric/rounding.hpp"
#include "utility/exceptions.hpp"

#define VOLATILE ;
#include "algebra/vector.hpp"
#include "function/function_mixin.hpp"

#include "algebra/multi_index-noaliasing.hpp"

namespace Ariadne {

typedef IntegralConstant<Int, 0> Zero;
typedef IntegralConstant<Int, 1> One;

template<class F>
F UnknownError<F>::raw() const {
    return F(0u, this->precision());
}
template<class F>
typename F::PrecisionType UnknownError<F>::precision() const {
    if constexpr (Same<F, FloatMP>) {
        return MultiplePrecision(64_bits);
    } else {
        return typename F::PrecisionType();
    }
}
template<class F>
UnknownError<F>::operator PositiveApproximation<F>() const {
    return PositiveApproximation<F>(0u, this->precision());
}

template<class F>
UnknownError<F> nul(UnknownError<F>) { return UnknownError<F>(); }
template<class F>
UnknownError<F> mag(UnknownError<F>) { return UnknownError<F>(); }
template<class F>
UnknownError<F> operator+(UnknownError<F>, UnknownError<F>) { return UnknownError<F>(); }
template<class F>
UnknownError<F> operator*(UnknownError<F>, UnknownError<F>) { return UnknownError<F>(); }
/** @brief Add the operand in place. */
template<class F>
UnknownError<F>& operator+=(UnknownError<F>& e, const UnknownError<F>&) { return e; }
/** @brief Multiply by the operand in place. */
template<class F>
UnknownError<F>& operator*=(UnknownError<F>& e, const UnknownError<F>&) { return e; }

/** @brief Return the sum or unary positive value. */
template<class F>
UnknownError<F> operator+(UnknownError<F>, const PositiveApproximation<F>&) { return UnknownError<F>(); }
/** @brief Add the operand in place. */
template<class F>
UnknownError<F>& operator+=(UnknownError<F>& e, const PositiveApproximation<F>&) { return e; }
/** @brief Multiply by the operand in place. */
template<class F>
UnknownError<F>& operator*=(UnknownError<F>& e, const PositiveApproximation<F>&) { return e; }
/** @brief Write the value to the output stream. */
template<class F>
OutputStream& operator<<(OutputStream& os, const UnknownError<F>&) { return os << "???"; }
/** @brief Add the operand in place. */
template<class F>
UnknownError<F>& operator+=(UnknownError<F>& e, const ExactDouble&) { return e; }

/** @brief Return the additive zero with the operand characteristics. */
template<class F>
const ZeroError<F>& nul(const ZeroError<F>& e) { return e; }
/** @brief Return the sum or unary positive value. */
template<class F>
const PositiveUpperBound<F>& operator+(const PositiveUpperBound<F>& r, const ZeroError<F>&) { return r; }
/** @brief Add the operand in place. */
template<class F>
PositiveUpperBound<F>& operator+=(PositiveUpperBound<F>&, const ZeroError<F>&) {}
/** @brief Add the operand in place. */
template<class F>
ZeroError<F>& operator+=(ZeroError<F>&, const ZeroError<F>&) {}

/** @brief Compute the product of the first two operands plus the third. */
template<class F>
Bounds<F> fma(const Bounds<F>& x1, const Bounds<F>& x2, Bounds<F> y) { return x1 * x2 + y; }
/** @brief Divide by the operand in place. */
template<class F>
Bounds<F>& operator/=(Bounds<F>& x, TwoExp y) { return x *= Dyadic(rec(y)); }

/** @brief Divide by the operand in place. */
template<class F>
Approximation<F>& operator/=(Approximation<F>& x, TwoExp y) { return x /= Dyadic(y); }
/** @brief Compute the product of the first two operands plus the third. */
template<class F>
Approximation<F> fma(const Approximation<F>& x, const Approximation<F>& y, Approximation<F> z) {
    z._a = fma(near, x._a, y._a, z._a);
    return std::move(z);
}
/** @brief Return an enclosure enlarged by the supplied symmetric error. */
template<class F>
Approximation<F> pm(UnknownError<F> e) { return Approximation<F>(e.precision()); }

/** @brief Divide by the operand in place. */
template<class F>
UpperInterval<F>& operator/=(UpperInterval<F>& ivl1, const ValidatedNumber& y2) {
    return ivl1 = ivl1 / y2;
}
/** @brief Divide by the operand in place. */
template<class F>
UpperInterval<F>& operator/=(UpperInterval<F>& ivl1, const Dyadic& w2) {
    return ivl1 = ivl1 / w2;
}

// namespace {
//  Operations for Interval<UpperBound<F>> coefficients
/** @brief Convert to the singleton representation. */
template<class X>
const X& cast_singleton(const X& x) { return x; }
/** @brief Convert to the singleton representation. */
template<class F>
Bounds<F> cast_singleton(const Interval<UpperBound<F>>& ivl) {
    return Bounds<F>(ivl.lower_bound(), ivl.upper_bound());
}

/** @brief Return the sum or unary positive value. */
template<class F>
ApproximateInterval<F> operator+(const ApproximateInterval<F>& x1, const ApproximateInterval<F>& x2) {
    return ApproximateInterval<F>(x1.lower_bound() + x2.lower_bound(), x1.upper_bound() + x2.upper_bound());
}
/** @brief Return the difference or additive inverse. */
template<class F>
ApproximateInterval<F> operator-(const ApproximateInterval<F>& x1, const ApproximateInterval<F>& x2) {
    return ApproximateInterval<F>(x1.lower_bound() - x2.upper_bound(), x1.upper_bound() - x2.lower_bound());
}
/** @brief Return the product. */
template<class F>
ApproximateInterval<F> operator*(const ApproximateInterval<F>& x1, const ApproximateInterval<F>& x2) {
    Bounds<F> b1(x1.lower_bound().raw(), x1.upper_bound().raw());
    Bounds<F> b2(x2.lower_bound().raw(), x2.upper_bound().raw());
    return make_interval(b1 * b2);
}

/** @brief Return the sum or unary positive value. */
template<class F>
ApproximateInterval<F> operator+(ApproximateInterval<F> x1, const Approximation<F>& x2) {
    return ApproximateInterval<F>(x1.lower_bound() + x2, x1.upper_bound() + x2);
}
/** @brief Return the difference or additive inverse. */
template<class F>
ApproximateInterval<F> operator-(ApproximateInterval<F> x1, const Approximation<F>& x2) {
    return ApproximateInterval<F>(x1.lower_bound() - x2, x1.upper_bound() - x2);
}
/** @brief Return the product. */
template<class F>
ApproximateInterval<F> operator*(ApproximateInterval<F> x1, const Approximation<F>& x2) {
    if (x2.raw() >= 0) {
        return ApproximateInterval<F>(x1.lower_bound() * x2, x1.upper_bound() * x2);
    } else {
        return ApproximateInterval<F>(x1.upper_bound() * x2, x1.lower_bound() * x2);
    }
}
/** @brief Return the sum or unary positive value. */
template<class F>
ApproximateInterval<F> operator+(const Approximation<F>& x1, ApproximateInterval<F> x2) {
    return ApproximateInterval<F>(x1 + x2.lower_bound(), x1 + x2.upper_bound());
}
/** @brief Return the difference or additive inverse. */
template<class F>
ApproximateInterval<F> operator-(const Approximation<F>& x1, ApproximateInterval<F> x2) {
    return ApproximateInterval<F>(x1 - x2.upper_bound(), x1 - x2.lower_bound());
}
/** @brief Return the product. */
template<class F>
ApproximateInterval<F> operator*(const Approximation<F>& x1, ApproximateInterval<F> x2) {
    return x2 * x1;
}
/*
template<class F> ApproximateInterval<F> operator+(UpperInterval<F> x1, Approximation<F> const& x2) {
    return ApproximateInterval<F>(x1.lower_bound()+x2,x1.upper_bound()+x2); }
template<class F> ApproximateInterval<F> operator-(UpperInterval<F> x1, Approximation<F> const& x2) {
    return ApproximateInterval<F>(x1.lower_bound()-x2,x1.upper_bound()-x2); }
*/
/** @brief Return the product. */
template<class F>
ApproximateInterval<F> operator*(const UpperInterval<F>& x1, const Approximation<F>& x2) {
    if (x2.raw() >= 0) {
        return ApproximateInterval<F>(x1.lower_bound() * x2, x1.upper_bound() * x2);
    } else {
        return ApproximateInterval<F>(x1.upper_bound() * x2, x1.lower_bound() * x2);
    }
}
/*
template<class F> ApproximateInterval<F> operator+(Approximation<F> const& x1, UpperInterval<F> x2) {
    return ApproximateInterval<F>(x1+x2.lower_bound(),x1+x2.upper_bound()); }
template<class F> ApproximateInterval<F> operator-(Approximation<F> const& x1, UpperInterval<F> x2) {
    return ApproximateInterval<F>(x1-x2.upper_bound(),x1-x2.lower_bound()); }
*/
/** @brief Return the product. */
template<class F>
ApproximateInterval<F> operator*(const Approximation<F>& x1, const UpperInterval<F>& x2) {
    return x2 * x1;
}

/** @brief Return the product. */
template<class F>
ApproximateInterval<F> operator*(const UpperInterval<F>& x1, const ApproximateInterval<F>& x2) {
    return ApproximateInterval<F>(x1) * x2;
}
/** @brief Return the product. */
template<class F>
ApproximateInterval<F> operator*(const ApproximateInterval<F>& x1, const UpperInterval<F>& x2) {
    return x1 * ApproximateInterval<F>(x2);
}

//} // namespace

/** @brief Return an upper bound on the absolute value. */
template<class F>
PositiveUpperBound<F> mag(const Interval<UpperBound<F>>& ivl) {
    return cast_positive(max(-ivl.lower_bound(), ivl.upper_bound()));
}
/** @brief Return an upper bound on the absolute value. */
template<class F>
PositiveApproximation<F> mag(const Interval<Approximation<F>>& ivl) {
    return cast_positive(max(-ivl.lower_bound(), ivl.upper_bound()));
}

/** @brief Return the maximum of the operands. */
template<class F>
ValidatedIntervalTaylorModel<F> max(const ValidatedIntervalTaylorModel<F>& x1, const Bounds<F>& x2);
/** @brief Return the maximum of the operands. */
template<class F>
ValidatedIntervalTaylorModel<F> max(const Bounds<F>& x1, const ValidatedIntervalTaylorModel<F>& x2);
/** @brief Return the minimum of the operands. */
template<class F>
ValidatedIntervalTaylorModel<F> min(const ValidatedIntervalTaylorModel<F>& x1, const Bounds<F>& x2);
template<class F>
ValidatedIntervalTaylorModel<F> max(const Bounds<F>& x1, const ValidatedIntervalTaylorModel<F>& x2);

/** @brief Test whether the first operand is less than the second. */
inline Bool operator<(const MultiIndex& a1, const MultiIndex& a2) {
    return reverse_lexicographic_less(a1, a2);
}

namespace TaylorModelDetail {

/** @brief Convert the interval to the requested endpoint representation. */
using Ariadne::convert_interval;

inline const ExactDouble MACHINE_EPSILON(2.2204460492503131e-16);

/** @brief Convert the interval to the requested endpoint representation. */
inline const Interval<FloatDPUpperBound>& convert_interval(const Interval<FloatDPUpperBound>& ivl, DoublePrecision) {
    return ivl;
}
/** @brief Convert the interval to the requested endpoint representation. */
inline Interval<FloatDPUpperBound> convert_interval(const Interval<FloatMPUpperBound>& ivl, DoublePrecision pr) {
    return Interval<FloatDPUpperBound>(FloatDP(ivl.lower_bound().raw(), down, pr), FloatDP(ivl.upper_bound().raw(), up, pr));
}

/** @brief Convert the interval to the requested endpoint representation. */
inline const Interval<FloatDPApproximation>& convert_interval(const Interval<FloatDPApproximation>& ivl, DoublePrecision) {
    return ivl;
}
/** @brief Convert the interval to the requested endpoint representation. */
inline Interval<FloatDPApproximation> convert_interval(const Interval<FloatMPApproximation>& ivl, DoublePrecision pr) {
    return Interval<FloatDPApproximation>(FloatDP(ivl.lower_bound().raw(), near, pr), FloatDP(ivl.upper_bound().raw(), near, pr));
}

/** @brief Test whether the representation is identically zero. */
template<class FLT>
Bool is_same_as_zero(const Approximation<FLT>& xa) { return xa.raw() == 0; }
/** @brief Test whether the representation is identically zero. */
template<class FLT>
Bool is_same_as_zero(const Bounds<FLT>& xb) { return xb.lower_raw() == 0 && xb.upper_raw() == 0; }
/** @brief Test whether the representation is identically zero. */
template<class FLT>
Bool is_same_as_zero(FLT const& xv) { return xv == 0; }
/** @brief Test whether the representation is identically zero. */
template<class FLT>
Bool is_same_as_zero(const UpperInterval<FLT>& xv) { return xv.lower_bound().raw() == 0 && xv.upper_bound().raw() == 0; }

} // namespace TaylorModelDetail

/** @brief Create a model with default value and compatible characteristics. */
template<class F>
F create_default() {
    if constexpr (Same<F, FloatDP>) {
        return FloatDP(dp);
    } else if constexpr (Same<F, FloatDP>) {
        return FloatDP(dp);
    } else if constexpr (Same<F, FloatDPError>) {
        return FloatDPError(dp);
    } else if constexpr (Same<F, FloatMP>) {
        return FloatMP(FloatMP::get_default_precision());
    } else if constexpr (Same<F, FloatMP>) {
        return FloatMP(FloatMP::get_default_precision());
    } else if constexpr (Same<F, FloatMPError>) {
        return FloatMPError(FloatMP::get_default_precision());
    } else if constexpr (Same<F, Interval<FloatDPUpperBound>>) {
        return FloatDPUpperInterval(0, 0);
    } else {
        abort();
    }
}

template<class P, class F>
TaylorModel<P, F>::TaylorModel(SizeType as, SweeperType swp)
    : _expansion(as, swp.precision()), _error(swp.precision()), _sweeper(swp) {
}

template<class P, class F>
TaylorModel<P, F>::TaylorModel(const Expansion<MultiIndex, CoefficientType>& f, const ErrorType& e, SweeperType swp)
    : _expansion(f), _error(e), _sweeper(swp) {
    this->cleanup();
}

template<class P, class F>
TaylorModel<P, F>::TaylorModel(const Expansion<MultiIndex, RawFloatType>& f, const RawFloatType& e, SweeperType swp)
    //    : TaylorModel(reinterpret_cast<Expansion<MultiIndex,CoefficientType>const&>(f),reinterpret_cast<ErrorType const&>(e),swp)
    : TaylorModel(static_cast<Expansion<MultiIndex, CoefficientType>>(f), static_cast<ErrorType>(e), swp) {
}

template<class P, class F>
TaylorModel<P, F>::TaylorModel(const Expansion<MultiIndex, ExactDouble>& f, const ExactDouble& e, SweeperType swp)
    : TaylorModel(Expansion<MultiIndex, CoefficientType>(Expansion<MultiIndex, Dyadic>(f), swp.precision()), ErrorType(Dyadic(e), swp.precision()), swp) {
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::scaling(SizeType as, SizeType j, const IntervalDomainType& codom, SweeperType swp) {
    TaylorModel<P, F> r(as, swp);
    if constexpr (Same<P, ValidatedTag> && ARawFloat<F>) {
        if (is_finite(codom.lower_bound()) && is_finite(codom.upper_bound())) {
            // The normalized coordinate is the exact affine map of the
            // domain endpoints. Interval::radius() instead bounds distances
            // from a rounded midpoint; it is not the exact half-width.
            const Dyadic lower(codom.lower_bound());
            const Dyadic upper(codom.upper_bound());
            ARIADNE_PRECONDITION(lower <= upper);
            const Dyadic midpoint = hlf(lower + upper);
            const Dyadic half_width = hlf(upper - lower);
            const F c(midpoint, near, r.precision());
            const F w(half_width, near, r.precision());
            r.set_gradient(j, w);
            if (c != 0) {
                r.set_value(c);
            }
            // Sum the exact coefficient residuals before rounding upward.
            // This bounds the affine error over the entire unit box.
            const Dyadic error = abs(midpoint - Dyadic(c)) +
                                 abs(half_width - Dyadic(w));
            r.error() = ErrorType(F(error, up, r.precision()));
            return r;
        }
    }
    auto ivl = TaylorModelDetail::convert_interval(codom, r.precision());
    r.set_gradient(j, 1);
    r *= ivl.radius();
    r += static_cast<NumericType>(ivl.midpoint());
    return r;
}

template<class P, class F>
auto TaylorModel<P, F>::constant(SizeType as, const NumericType& c, SweeperType swp) -> TaylorModel<P, F> {
    TaylorModel<P, F> r(as, swp);
    r.set_value(CoefficientType(1, r.precision()));
    r *= c;
    return r;
}
template<class P, class F>
auto TaylorModel<P, F>::constant(SizeType as, const GenericNumericType& c, SweeperType swp) -> TaylorModel<P, F> {
    TaylorModel<P, F> r(as, swp);
    r.set_value(CoefficientType(1, r.precision()));
    r *= c;
    return r;
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::create() const {
    return TaylorModel<P, F>(this->argument_size(), this->_sweeper);
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::create_zero() const {
    return TaylorModel<P, F>(this->argument_size(), this->_sweeper);
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::create_constant(NumericType c) const {
    return TaylorModel<P, F>::constant(this->argument_size(), c, this->_sweeper);
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::create_constant(GenericNumericType c) const {
    return this->create_constant(NumericType(c, this->precision()));
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::create_coordinate(SizeType j) const {
    ARIADNE_PRECONDITION(j < this->argument_size());
    TaylorModel<P, F> r(this->argument_size(), this->_sweeper);
    CoefficientType o(1, this->precision());
    r._expansion.append(MultiIndex::unit(this->argument_size(), j), o);
    return r;
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::create_ball(ErrorType e) const {
    ARIADNE_PRECONDITION(e.raw() >= 0);
    TaylorModel<P, F> r(this->argument_size(), this->_sweeper);
    r._error = e;
    return r;
}

template<class P, class F>
Void TaylorModel<P, F>::swap(TaylorModel<P, F>& tm) {
    this->_expansion.swap(tm._expansion);
    std::swap(this->_error, tm._error);
    std::swap(this->_sweeper, tm._sweeper);
}

template<class P, class F>
Void TaylorModel<P, F>::clear() {
    this->_expansion.clear();
    this->_error = 0u;
}

template<class P, class F>
DegreeType TaylorModel<P, F>::degree() const {
    DegreeType deg = 0u;
    for (auto iter = this->begin(); iter != this->end(); ++iter) {
        deg = std::max(deg, iter->index().degree());
    }
    return deg;
}

/** @brief Set the err. */
template<class F>
UpperInterval<F> set_err(const UpperInterval<F>& x, Error<F>&) {
    return x;
}

/** @brief Set the err. */
template<class F>
F set_err(const Bounds<F>& x, Error<F>& e) {
    e += x.error();
    return x.value();
}

/** @brief Set the err. */
template<class F>
const Approximation<F>& set_err(const Approximation<F>& x, UnknownError<F>&) {
    return x;
}

template<class P, class F>
TaylorModel<P, F>& TaylorModel<P, F>::operator=(const NumericType& c) {
    this->clear();
    CoefficientType m = set_err(c, this->_error);
    if (not TaylorModelDetail::is_same_as_zero(m)) {
        this->_expansion.append(MultiIndex::zero(this->argument_size()), m);
    }
    return *this;
}

template<class P, class F>
TaylorModel<P, F>& TaylorModel<P, F>::operator=(const GenericNumericType& c) {
    return *this = NumericType(c, this->precision());
}

namespace TaylorModelDetail { // Shared implementation of Taylor arithmetic

/** @brief Approximate centre accompanied by validated lower and upper bounds. */
template<class F>
struct ValidatedApproximation {
    Bounds<F> _v;
    Approximation<F> _a;
    /** @brief Construct a \c ValidatedApproximation from x. */
    ValidatedApproximation(const Bounds<F>& x) : _v(x), _a(x) {}
    /** @brief Convert to const bounds< f > &. */
    operator const Bounds<F>&() const { return _v; }
    /** @brief Return the lower bound. */
    LowerBound<F> lower_bound() const { return _v.lower_bound(); }
    /** @brief Return the middle value. */
    Approximation<F> middle() const { return _a; }
    /** @brief Return the upper bound. */
    UpperBound<F> upper_bound() const { return _v.upper_bound(); }
    /** @brief Return the underlying lower-endpoint representation. */
    const F& lower_raw() const { return _v.lower_raw(); }
    /** @brief Return the underlying middle-value representation. */
    const F& middle_raw() const { return _a.raw(); }
    /** @brief Return the underlying upper-endpoint representation. */
    const F& upper_raw() const { return _v.upper_raw(); }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const ValidatedApproximation<F>& x) {
        return os << "{" << x._v.lower_bound() << ":" << x._a << ":" << x._v.upper_bound() << "}";
    }
};
/** @brief Construct validated approximation from the supplied arguments. */
template<class F>
const Approximation<F>& make_validated_approximation(const Approximation<F>& x) { return x; }
/** @brief Construct validated approximation from the supplied arguments. */
template<class F>
ValidatedApproximation<F> make_validated_approximation(const Bounds<F>& x) { return ValidatedApproximation<F>(x); }

/** @brief Convert to the rounded representation. */
template<ARawFloat F>
Rounded<F> cast_rounded(const F& x) { return Rounded<F>(x); }

/** @brief Reject nonfinite coefficient arithmetic rather than return an invalid centre. */
template<ARawFloat F>
inline Void check_coefficient_roundoff(const F& centre, const F& error) {
    if (!is_finite(centre) || !is_finite(error)) {
        throw std::overflow_error("Nonfinite Taylor coefficient or rounding-error bound");
    }
}

/** @brief Accumulate a single nearest-rounded operation's error under upward rounding. */
template<ARawFloat F>
inline Void accumulate_point_roundoff(const F& centre, const F& upper,
                                      const F& negative_lower, Error<F>& e) {
    const F error = add(rounded, e.raw(), hlf(add(rounded, negative_lower, upper)));
    check_coefficient_roundoff(centre, error);
    e.raw() = error;
}

/** @brief Accumulate the radius of a directed interval about the actual centre.
 *  @details Requires upward rounding. For an interval-valued operand the
 *  computed centre need not be the midpoint of the directed endpoints.
 */
template<ARawFloat F>
inline Void accumulate_interval_roundoff(const F& centre, const F& upper,
                                         const F& negative_lower, Error<F>& e) {
    const F above = sub(rounded, upper, centre);
    const F below = add(rounded, negative_lower, centre);
    const F error = add(rounded, e.raw(), above < below ? below : above);
    check_coefficient_roundoff(centre, error);
    e.raw() = error;
}

/** @brief Return the sum of the operands and account for rounding error. */
template<class F>
F add_err(const F& x1, const F& x2, Error<F>& e) {
    RoundingSession<F> rounding;
    rounding.set(near);
    const F centre = add(rounded, x1, x2);
    rounding.set(up);
    accumulate_point_roundoff(centre, add(rounded, x1, x2),
                              add(rounded, -x1, -x2), e);
    return centre;
}

/** @brief Return the sum of the operands and account for rounding error. */
template<class F>
F add_err(const F& x, const ValidatedApproximation<F>& c, Error<F>& e) {
    RoundingSession<F> rounding;
    rounding.set(near);
    const F centre = add(rounded, x, c.middle_raw());
    rounding.set(up);
    accumulate_interval_roundoff(centre, add(rounded, x, c.upper_raw()),
                                 add(rounded, -x, -c.lower_raw()), e);
    return centre;
}

/** @brief Return the sum of the operands and account for rounding error. */
template<class F>
F add_err(const F& x, const Bounds<F>& c, Error<F>& e) {
    return add_err(x, ValidatedApproximation<F>(c), e);
}

/** @brief Return the sum of the operands and account for rounding error. */
template<class F>
Bounds<F> add_err(const Bounds<F>& x1, const Bounds<F>& x2, Error<F>&) {
    return add(x1, x2);
}

/** @brief Return the sum of the operands and account for rounding error. */
template<class F>
UpperInterval<F> add_err(const UpperInterval<F>& x1, const UpperInterval<F>& x2, Error<F>&) {
    return add(x1, x2);
}

/** @brief Return the sum of the operands and account for rounding error. */
template<class F>
UpperInterval<F> add_err(const UpperInterval<F>& x1, Nat n2, Error<F>&) {
    return add(x1, n2);
}

/** @brief Return the sum of the operands and account for rounding error. */
template<class F>
Approximation<F> add_err(const Approximation<F>& x1, const Approximation<F>& x2, UnknownError<F>&) {
    return add(x1, x2);
}

/** @brief Return the difference of the operands and account for rounding error. */
template<class F>
F sub_err(const F& x1, const F& x2, Error<F>& e) {
    Rounded<F> mx1 = -x1;
    RoundingSession<F> rounding;
    rounding.set(near);
    F r(cast_rounded(x1) - cast_rounded(x2));
    rounding.set(up);
    Rounded<F> u = cast_rounded(x1) - cast_rounded(x2);
    Rounded<F> ml = mx1 + cast_rounded(x2);
    Rounded<F> re(e.raw());
    re += hlf(u + ml);
    e = Error<F>(re.raw());
    return r;
}

/** @brief Return the difference of the operands and account for rounding error. */
template<class F>
Bounds<F> sub_err(const Bounds<F>& x1, const Bounds<F>& x2, Error<F>&) {
    return sub(x1, x2);
}

/** @brief Return the difference of the operands and account for rounding error. */
template<class F>
UpperInterval<F> sub_err(const UpperInterval<F>& x1, const UpperInterval<F>& x2, Error<F>&) {
    return sub(x1, x2);
}

/** @brief Return the difference of the operands and account for rounding error. */
template<class F>
UpperInterval<F> sub_err(const UpperInterval<F>& x1, Nat n2, Error<F>&) {
    return sub(x1, n2);
}

/** @brief Return the difference of the operands and account for rounding error. */
template<class F>
Approximation<F> sub_err(const Approximation<F>& x1, const Approximation<F>& x2, UnknownError<F>&) {
    return sub(x1, x2);
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
F mul_err(const F& x1, const F& x2, Error<F>& e) {
    RoundingSession<F> rounding;
    rounding.set(near);
    const F centre = mul(rounded, x1, x2);
    rounding.set(up);
    accumulate_point_roundoff(centre, mul(rounded, x1, x2),
                              mul(rounded, -x1, x2), e);
    return centre;
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
F mul_err(const F& x, const ValidatedApproximation<F>& c, Error<F>& e) {
    RoundingSession<F> rounding;
    rounding.set(near);
    const F centre = mul(rounded, x, c.middle_raw());
    rounding.set(up);
    const Bool nonnegative = x >= 0;
    const F& upper = nonnegative ? c.upper_raw() : c.lower_raw();
    const F& lower = nonnegative ? c.lower_raw() : c.upper_raw();
    accumulate_interval_roundoff(centre, mul(rounded, x, upper),
                                 mul(rounded, x, -lower), e);
    return centre;
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
F mul_err(const F& x, const Bounds<F>& c, Error<F>& e) {
    return mul_err(x, ValidatedApproximation<F>(c), e);
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
F mul_err(const F& x1, Nat n2, Error<F>& e) {
    return mul_err(x1, F(n2, x1.precision()), e);
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
Bounds<F> mul_err(const Bounds<F>& x1, const Bounds<F>& x2, Error<F>&) {
    return mul(x1, x2);
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
Bounds<F> mul_err(const Bounds<F>& x1, const ValidatedApproximation<F>& x2, Error<F>&) {
    return mul(x1, static_cast<Bounds<F>>(x2));
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
Bounds<F> mul_err(const Bounds<F>& x1, const Nat& n2, Error<F>&) {
    return mul(x1, n2);
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
UpperInterval<F> mul_err(const UpperInterval<F>& x1, const UpperInterval<F>& x2, Error<F>&) {
    return mul(x1, x2);
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
UpperInterval<F> mul_err(const UpperInterval<F>& x1, Nat n2, Error<F>&) {
    return mul(x1, n2);
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
Approximation<F> mul_err(const Approximation<F>& x1, const Approximation<F>& x2, UnknownError<F>&) {
    return mul(x1, x2);
}

/** @brief Return the product of the operands and account for rounding error. */
template<class F>
Approximation<F> mul_err(const Approximation<F>& x1, Nat n2, UnknownError<F>& e) {
    return mul_err(x1, Approximation<F>(n2, x1.precision()), e);
}

/** @brief Return the quotient of the operands and account for rounding error. */
template<class F>
F div_err(const F& x1, const F& x2, Error<F>& e) {
    Rounded<F> mx1 = -x1;
    RoundingSession<F> rounding;
    rounding.set(near);
    F r(cast_rounded(x1) / cast_rounded(x2));
    rounding.set(up);
    Rounded<F> u = cast_rounded(x1) / cast_rounded(x2);
    Rounded<F> ml = mx1 / x2;
    Rounded<F> re(e.raw());
    re += (u + ml) / 2;
    e = Error<F>(re.raw());
    return r;
}

/** @brief Return the quotient of the operands and account for rounding error. */
template<class F>
F div_err(const F& x1, Nat n2, Error<F>& e) {
    return div_err(x1, F(n2, x1.precision()), e);
}

/** @brief Return the quotient of the operands and account for rounding error. */
template<class F>
Bounds<F> div_err(const Bounds<F>& x1, const Bounds<F>& x2, Error<F>&) {
    return div(x1, x2);
}

/** @brief Return the quotient of the operands and account for rounding error. */
template<class F>
Bounds<F> div_err(const Bounds<F>& x1, Nat n2, Error<F>&) {
    return div(x1, n2);
}

/** @brief Return the quotient of the operands and account for rounding error. */
template<class F>
UpperInterval<F> div_err(const UpperInterval<F>& x1, const UpperInterval<F>& x2, Error<F>&) {
    return div(x1, x2);
}

/** @brief Return the quotient of the operands and account for rounding error. */
template<class F>
UpperInterval<F> div_err(const UpperInterval<F>& x1, Nat n2, Error<F>&) {
    return div(x1, n2);
}

/** @brief Return the quotient of the operands and account for rounding error. */
template<class F>
Approximation<F> div_err(const Approximation<F>& x1, const Approximation<F>& x2, UnknownError<F>&) {
    return div(x1, x2);
}

/** @brief Return the quotient of the operands and account for rounding error. */
template<class F>
Approximation<F> div_err(const Approximation<F>& x1, Nat n2, UnknownError<F>& e) {
    return div_err(x1, Approximation<F>(n2, x1.precision()), e);
}

/** @brief Compute the product of the first two operands plus the third and account for rounding error. */
template<class F>
F fma_err(const F& x, const F& y, F z, Error<F>& e) {
    RoundingSession<F> rounding;
    rounding.set(near);
    // CurrentRoundingMode dispatches to the genuinely fused raw operation.
    const F centre = fma(rounded, x, y, z);
    rounding.set(up);
    accumulate_point_roundoff(centre, fma(rounded, x, y, z),
                              fma(rounded, x, -y, -z), e);
    return centre;
}

/** @brief Compute the product of the first two operands plus the third and account for rounding error. */
template<class F>
F fma_err(const ValidatedApproximation<F>& c, const F& x, F y, Error<F>& e) {
    RoundingSession<F> rounding;
    rounding.set(near);
    const F centre = fma(rounded, x, c.middle_raw(), y);
    rounding.set(up);
    const Bool nonnegative = x >= 0;
    const F& upper = nonnegative ? c.upper_raw() : c.lower_raw();
    const F& lower = nonnegative ? c.lower_raw() : c.upper_raw();
    accumulate_interval_roundoff(centre, fma(rounded, x, upper, y),
                                 fma(rounded, x, -lower, -y), e);
    return centre;
}

/** @brief Compute the product of the first two operands plus the third and account for rounding error. */
template<class F>
F fma_err(const Bounds<F>& c, const F& x, F y, Error<F>& e) {
    return fma_err(ValidatedApproximation<F>(c), x, y, e);
}

/** @brief Compute the product of the first two operands plus the third and account for rounding error. */
template<class F>
Bounds<F> fma_err(const Bounds<F>& x, const Bounds<F>& y, Bounds<F> z, Error<F>&) {
    return fma(x, y, z);
}

/** @brief Compute the product of the first two operands plus the third and account for rounding error. */
template<class F>
UpperInterval<F> fma_err(const UpperInterval<F>& x, const UpperInterval<F>& y, UpperInterval<F> z, Error<F>&) {
    return fma(x, y, z);
}

/** @brief Compute the product of the first two operands plus the third and account for rounding error. */
template<class F>
Bounds<F> fma_err(const ValidatedApproximation<F>& x, const Bounds<F>& y, Bounds<F> z, Error<F>&) {
    return fma(static_cast<Bounds<F>>(x), y, z);
}

/** @brief Compute the product of the first two operands plus the third and account for rounding error. */
template<class F>
Approximation<F> fma_err(const Approximation<F>& x, const Approximation<F>& y, Approximation<F> z, UnknownError<F>&) {
    return fma(x, y, z);
}

/** @brief Apply the operation to the sparse polynomial expansion. */
template<class V, class OP>
inline decltype(auto) _sparse_apply(OP const& op_err, V& r) {
    auto e = r.error();
    e = nul(e);
    for (auto iter = r.begin(); iter != r.end(); ++iter) {
        iter->coefficient() = op_err(iter->coefficient(), e);
    }
    r.error() += e;
}

/** @brief Apply the operation to the sparse polynomial expansion. */
template<class V, class OP>
inline Void _sparse_apply(OP const& op_err, V& r, const V& x, const V& y) {
    auto e = r.error();
    e = nul(e); // The maximum accumulated error
    auto xiter = x.begin();
    auto yiter = y.begin();
    while (xiter != x.end() && yiter != y.end()) {
        if (xiter->index() < yiter->index()) {
            auto xv = xiter->coefficient();
            r._append(xiter->index(), op_err(xv, Zero{}, e));
            ++xiter;
        } else if (yiter->index() < xiter->index()) {
            auto yv = yiter->coefficient();
            r._append(yiter->index(), op_err(Zero{}, yv, e));
            ++yiter;
        } else {
            auto xv = xiter->coefficient();
            auto yv = yiter->coefficient();
            r._append(xiter->index(), op_err(xv, yv, e));
            ++xiter;
            ++yiter;
        }
    }
    while (xiter != x.end()) {
        auto xv = xiter->coefficient();
        r._append(xiter->index(), op_err(xv, Zero{}, e));
        ++xiter;
    }
    while (yiter != y.end()) {
        auto yv = yiter->coefficient();
        r._append(yiter->index(), op_err(Zero{}, yv, e));
        ++yiter;
    }
    r.error() += e;
}

/** @brief Return the sum of the operands. */
template<class X>
const X& add(const X& x, Zero) { return x; }
/** @brief Return the sum of the operands. */
template<class X>
const X& add(Zero, const X& x) { return x; }
/** @brief Return the difference of the operands. */
template<class X>
const X& sub(const X& x, Zero) { return x; }
/** @brief Return the difference of the operands. */
template<class X>
X sub(Zero, const X& x) { return neg(x); }
/** @brief Return the product of the operands. */
template<class X>
Zero mul(const X&, Zero) { return Zero{}; }
/** @brief Return the product of the operands. */
template<class X>
Zero mul(Zero, const X&) { return Zero{}; }

/** @brief Negation kernel carrying a rounding-error bound. */
struct NegErr {
    /** @brief Apply the callable to the supplied arguments. */
    template<class V, class E>
    decltype(auto) operator()(V&& v, E&) const { return neg(std::forward<V>(v)); }
};
/** @brief Addition kernel carrying a rounding-error bound. */
struct AddErr {
    /** @brief Apply the callable to the supplied arguments. */
    template<class V, class E>
    inline V operator()(const V& xv, const V& yv, E& e) const { return add_err(xv, yv, e); }
    /** @brief Apply the callable to the supplied arguments. */
    template<class V, class E>
    inline const V& operator()(const V& xv, Zero, E&) const { return xv; }
    /** @brief Apply the callable to the supplied arguments. */
    template<class V, class E>
    inline const V& operator()(Zero, const V& yv, E&) const { return yv; }
};
/** @brief Subtraction kernel carrying a rounding-error bound. */
struct SubErr {
    /** @brief Apply the callable to the supplied arguments. */
    template<class V, class E>
    inline V operator()(const V& xv, const V& yv, E& e) const { return sub_err(xv, yv, e); }
    /** @brief Apply the callable to the supplied arguments. */
    template<class V, class E>
    inline const V& operator()(const V& xv, Zero, E&) const { return xv; }
    /** @brief Apply the callable to the supplied arguments. */
    template<class V, class E>
    inline V operator()(Zero, const V& yv, E&) const { return neg(yv); }
};
/** @brief Multiplication kernel carrying a rounding-error bound. */
struct MulErr {
    /** @brief Apply the callable to the supplied arguments. */
    template<class VX, class VY, class E>
    inline decltype(auto) operator()(VX const& xv, VY const& yv, E& e) const { return mul_err(xv, yv, e); }
    /** @brief Apply the callable to the supplied arguments. */
    template<class V, class E>
    inline Zero operator()(const V&, Zero, E&) const { return Zero{}; }
    /** @brief Apply the callable to the supplied arguments. */
    template<class V, class E>
    inline Zero operator()(Zero, const V&, E&) const { return Zero{}; }
};
/** @brief Multiply-add kernel carrying a rounding-error bound. */
struct FmaErr {
    /** @brief Apply the callable to the supplied arguments. */
    template<class C, class VX, class VY, class E>
    inline decltype(auto) operator()(const C& c, VX const& xv, VY const& yv, E& e) const { return fma_err(c, xv, yv, e); }
    /** @brief Apply the callable to the supplied arguments. */
    template<class C, class V, class E>
    inline V operator()(const C& c, const V& xv, Zero, E& e) const { return mul_err(c, xv, e); }
    /** @brief Apply the callable to the supplied arguments. */
    template<class C, class V, class E>
    inline const V& operator()(const C&, Zero, const V& yv, E&) const { return yv; }
};

// Inplace negation
/** @brief Return the additive inverse. */
template<class P, class F>
Void _neg(TaylorModel<P, F>& r) {
    _sparse_apply(NegErr(), r);
}

//! \brief Perform coefficient arithmetic once and optionally capture its fixed charge.
//! \details The caller has already propagated the inherited radius. A scalar
//! operation has no sweep here. Only native point coefficients are recorded.
template<class P, class F, class Magnitude, class Operation>
Void finish_scalar_remainder(TaylorModel<P, F>& result, const Magnitude& magnitude, const Operation& operation) {
    if constexpr (Same<P, ValidatedTag> && ARawFloat<F>) {
        if (auto* composition_diagnostics = TaylorCompositionDetail::collector(result.precision())) {
            if (composition_diagnostics->scalar_remainder_samples != nullptr) {
                using NativePrecision = typename F::PrecisionType;
                using Radius = typename TaylorModel<P, F>::ErrorType;
                using Evidence = TaylorCompositionDetail::ScalarRemainderEvidence<NativePrecision>;
                const Radius inherited = result.error();
                operation();
                std::optional<Evidence> sample;
                if constexpr (Same<Magnitude, One>) {
                    sample = Evidence::capture(Radius(1u, result.precision()), inherited, result.error());
                } else if constexpr (requires { Radius(magnitude); }) {
                    sample = Evidence::capture(Radius(magnitude), inherited, result.error());
                }
                composition_diagnostics->scalar_remainder_samples->push_back(std::move(sample));
                return;
            }
        }
    }
    operation();
}

/** @brief Scale the stored coefficients by the supplied scalar. */
template<class P, class F>
Void _scal(TaylorModel<P, F>& r, const TwoExp& c) {
    if (c.exponent() == 0) {
        finish_scalar_remainder(r, One{}, [] {});
        return;
    }
    const Error<F> magnitude(c);
    r.error() *= magnitude;
    finish_scalar_remainder(r, magnitude, [&] {
        _sparse_apply(std::bind(MulErr(), std::placeholders::_1, c, std::placeholders::_2), r);
    });
}

/** @brief Scale the stored coefficients by the supplied scalar. */
template<class P, class F, class C>
Void _scal(TaylorModel<P, F>& r, const C& c) {
    const auto magnitude = mag(c);
    r.error() *= magnitude;
    finish_scalar_remainder(r, magnitude, [&] {
        _sparse_apply(std::bind(MulErr(), std::placeholders::_1, c, std::placeholders::_2), r);
    });
}

/*
template<class F> Void _scal(TaylorModel<ValidatedTag,F>& r, const Bounds<F>& c) {
    ARIADNE_ASSERT_MSG(is_finite(c.lower_bound().raw()) && is_finite(c.upper_bound().raw()),"scal(tm,c): tm="<<r<<", c="<<c);
    ValidatedApproximation<F> clmu=c;
    r.error()*=mag(c);
    _sparse_apply(SMulErr{clmu},r);
}
*/

/** @brief Increment the constant coefficient by the supplied scalar. */
template<class P, class F>
inline Void _incr(TaylorModel<P, F>& r, const MultiIndex& a) {
    for (typename TaylorModel<P, F>::Iterator iter = r.begin(); iter != r.end(); ++iter) {
        iter->index() += a;
    }
}

/** @brief Increment the constant coefficient by the supplied scalar. */
template<class P, class F>
inline Void _incr(TaylorModel<P, F>& r, SizeType j) {
    for (typename TaylorModel<P, F>::Iterator iter = r.begin(); iter != r.end(); ++iter) {
        ++iter->index()[j];
    }
}

/** @brief Accumulate the supplied value. */
template<class P, class F, class C>
inline Void _acc(TaylorModel<P, F>& r, const C& c) {
    using CoefficientType = typename TaylorModel<P, F>::CoefficientType;
    using ErrorType = typename TaylorModel<P, F>::ErrorType;

    finish_scalar_remainder(r, One{}, [&] {
        if (is_same_as_zero(c)) {
            return;
        }
        if (r.expansion().empty() || r.expansion().back().index().degree() > 0) {
            CoefficientType rv = set_err(c, r.error());
            r.expansion().append(MultiIndex(r.argument_size()), rv);
        } else {
            UniformReference<CoefficientType> rv = (r.end() - 1)->coefficient();
            ErrorType& re = r.error();
            rv = add_err(rv, c, re);
        }
    });
}

//! \brief Built-in policies with the audited additive coefficient-charge contract.
//! \details Preserve the narrow capture guard for both additive and FMA kernels.
template<class F>
bool supports_local_remainder_capture(const Sweeper<F>& policy) {
    const auto& kind = typeid(*policy.raw_const_pointer());
    return kind == typeid(TrivialSweeper<F>) || kind == typeid(NullSweeper<F>) ||
           kind == typeid(ThresholdSweeper<F>) || kind == typeid(GradedSweeper<F>) ||
           kind == typeid(GradedThresholdSweeper<F>) ||
           (kind == typeid(GradedPolicySweeper<F>) && !policy.ordinary_sweep_budget());
}

//! \brief Finish the ordinary sum/difference and optionally record its fixed charge.
//! \details Preserve the existing order: coefficient roundoff, addition of
//! the rounded input-error sum, sweep. Capture uses that actual stored sum.
template<class P, class F>
Void finish_additive_remainder(TaylorModel<P, F>& result, const TaylorModel<P, F>& left,
                               const TaylorModel<P, F>& right) {
    const auto inherited = left.error() + right.error();
    result.error() += inherited;
    result.sweep();
    if constexpr (Same<P, ValidatedTag> && ARawFloat<F>) {
        if (auto* composition_diagnostics = TaylorCompositionDetail::collector(result.precision())) {
            if (composition_diagnostics->additive_remainder_samples != nullptr) {
                using NativePrecision = typename F::PrecisionType;
                std::optional<TaylorCompositionDetail::AdditiveRemainderEvidence<NativePrecision>> sample;
                if (left.precision() == result.precision() && right.precision() == result.precision() &&
                    supports_local_remainder_capture(result.sweeper())) {
                    sample = TaylorCompositionDetail::AdditiveRemainderEvidence<NativePrecision>::capture(
                        inherited, result.error());
                }
                composition_diagnostics->additive_remainder_samples->push_back(std::move(sample));
            }
        }
    }
}

// Compute r=x+y, assuming r is empty.
// Use a rounding mode change every iteration, as this appears to be faster
//   than using two loops
// Use opposite rounding to compute difference of upward and downward roundings,
//   as this seems to be marginally faster than changing the rounding mode
/** @brief Return the sum of the operands. */
template<class P, class F>
inline TaylorModel<P, F> _add(const TaylorModel<P, F>& x, const TaylorModel<P, F>& y) {
    // ARIADNE_PRECONDITION(x.sweeper()==y.sweeper());
    TaylorModel<P, F> r(x.argument_size(), x.sweeper());
    _sparse_apply(AddErr(), r, x, y);
    finish_additive_remainder(r, x, y);
    return r;
}

/** @brief Return the difference of the operands. */
template<class P, class F>
inline TaylorModel<P, F> _sub(const TaylorModel<P, F>& x, const TaylorModel<P, F>& y) {
    TaylorModel<P, F> r(x.argument_size(), x.sweeper());
    _sparse_apply(SubErr(), r, x, y);
    finish_additive_remainder(r, x, y);
    // Error constructors and upward-rounded error addition preserve nonnegativity.
    return r;
}

/** @brief Accumulate the scalar multiple of the supplied model. */
template<class P, class F>
inline Void _sma(TaylorModel<P, F>& r, const TaylorModel<P, F>& x, const typename TaylorModel<P, F>::NumericType& c, const TaylorModel<P, F>& y) {
    typedef typename F::PrecisionType PR;
    using namespace std::placeholders;

    if constexpr (Same<decltype(c), FloatBounds<PR>>) {
        ARIADNE_DEBUG_ASSERT_MSG(c.lower_bound().raw() <= c.upper_bound().raw(), c);
        ARIADNE_DEBUG_ASSERT_MSG(x.error().raw() >= 0, "x=" << x);
        ARIADNE_DEBUG_ASSERT_MSG(y.error().raw() >= 0, "y=" << y);
    }

    auto clmu = make_validated_approximation(c);
    _sparse_apply(std::bind(FmaErr(), clmu, _1, _2, _3));
    //    _sparse_apply(SFmaErr<decltype(clmu)>{clmu},r,x,y);
    r.error() += (x.error() * mag(c) + y.error());
    ARIADNE_DEBUG_ASSERT_MSG(r.error().raw() >= 0, r);
}

// Compute r+=x*y
// Compute monomial-by-monomial in y
// Avoid changing rounding mode
/** @brief Reusable indexed workspace for dense accumulation of Taylor coefficients. */
template<class C>
struct TaylorDenseAccumulatorWorkspace {
    std::vector<SizeType> slot_to_touched;
    std::vector<SizeType> touched_slots;
    std::vector<C> touched_coefficients;

    /** @brief Prepare reusable workspace for the supplied dimensions. */
    Void prepare(SizeType requested_slots, SizeType expected_occupied) {
        const SizeType unused = std::numeric_limits<SizeType>::max();
        if (slot_to_touched.size() < requested_slots) {
            slot_to_touched.resize(requested_slots, unused);
        }
        touched_slots.clear();
        touched_coefficients.clear();
        if (touched_slots.capacity() < expected_occupied) {
            touched_slots.reserve(expected_occupied);
        }
        if (touched_coefficients.capacity() < expected_occupied) {
            touched_coefficients.reserve(expected_occupied);
        }
    }

    /** @brief Reset the accumulator entries used by the preceding operation. */
    Void reset_used_slots() {
        const SizeType unused = std::numeric_limits<SizeType>::max();
        for (SizeType slot: touched_slots) {
            slot_to_touched[slot] = unused;
        }
    }
};

/** @brief Degree cutoff independent of the accumulated coefficient magnitude. */
inline std::optional<SizeType> hard_degree_cutoff(const Sweeper<FloatDP>& handle) {
    const auto cap = handle.hard_degree_cap();
    if (cap) {
        return static_cast<SizeType>(*cap);
    }
    return std::nullopt;
}

/** @brief Plan for a certified absolute tail and an order-preserving retained pair traversal. */
struct TaylorEarlyTailPlan {
    bool active = false;
    SizeType cutoff = 0u;
    SizeType retained_pairs = 0u;
    SizeType omitted_seed_terms = 0u;
    FloatDP tail{0u, dp};
    std::vector<SizeType> x_degrees;
    std::vector<std::vector<SizeType>> retained_y;
};

/** @brief Build an early-cutoff plan, or leave full aggregation selected.
 *  @details The omitted seed and all omitted exact products are
 *  enclosed by a single upward-rounded absolute coefficient sum.
 *  Only retained pairs enter the existing nearest and roundoff passes.
 */
template<class M>
TaylorEarlyTailPlan make_early_tail_plan(const M& seed, const M& x, const M& y,
                                         SizeType x_degree, SizeType y_degree,
                                         SizeType cutoff) {
    TaylorEarlyTailPlan plan;
    // Bound the degree-indexed selection table. For exceptionally large
    // lookup spaces keep the existing full convolution.
    constexpr SizeType maximum_lookup_entries = 1u << 20;
    const SizeType lookup_rows = std::min(x_degree, cutoff) + 1u;
    if (y.number_of_terms() == 0u ||
        lookup_rows > maximum_lookup_entries / y.number_of_terms()) {
        return plan;
    }

    RoundingSession<FloatDP> rounding;
    rounding.set(up);
    const FloatDP zero(0u, dp);
    std::vector<SizeType> x_count(x_degree + 1u, 0u);
    std::vector<SizeType> y_count(y_degree + 1u, 0u);
    std::vector<FloatDP> x_mass(x_degree + 1u, zero);
    std::vector<FloatDP> y_mass(y_degree + 1u, zero);
    std::vector<SizeType> y_degrees;
    plan.x_degrees.reserve(x.number_of_terms());
    y_degrees.reserve(y.number_of_terms());
    const auto magnitude = [](const FloatDP& value) {
        return value < 0 ? -value : value;
    };
    const auto histogram = [&](const M& operand, std::vector<SizeType>& counts,
                               std::vector<FloatDP>& masses, std::vector<SizeType>& degrees) {
        for (auto iter = operand.begin(); iter != operand.end(); ++iter) {
            const SizeType term_degree = iter->index().degree();
            const FloatDP coefficient = iter->coefficient();
            if (!is_finite(coefficient)) {
                return false;
            }
            ++counts[term_degree];
            masses[term_degree] = add(rounded, masses[term_degree], magnitude(coefficient));
            degrees.push_back(term_degree);
        }
        return true;
    };
    if (!histogram(x, x_count, x_mass, plan.x_degrees) ||
        !histogram(y, y_count, y_mass, y_degrees)) {
        return TaylorEarlyTailPlan{};
    }
    for (SizeType i = y_degree; i != 0u; --i) {
        y_count[i - 1u] += y_count[i];
        y_mass[i - 1u] = add(rounded, y_mass[i - 1u], y_mass[i]);
    }
    SizeType omitted = 0u;
    FloatDP tail = zero;
    for (SizeType i = 0u; i <= x_degree; ++i) {
        const SizeType first = i > cutoff ? 0u : cutoff - i + 1u;
        if (first > y_degree) {
            continue;
        }
        omitted += x_count[i] * y_count[first];
        if (x_mass[i] != 0 && y_mass[first] != 0) {
            tail = add(rounded, tail, mul(rounded, x_mass[i], y_mass[first]));
        }
    }
    if (omitted == 0u) {
        return TaylorEarlyTailPlan{};
    }
    for (auto iter = seed.begin(); iter != seed.end(); ++iter) {
        const FloatDP coefficient = iter->coefficient();
        if (!is_finite(coefficient)) {
            return TaylorEarlyTailPlan{};
        }
        if (iter->index().degree() > cutoff) {
            ++plan.omitted_seed_terms;
            tail = add(rounded, tail, magnitude(coefficient));
        }
    }
    if (!is_finite(tail)) {
        // Preserve the full product's cancellation and overflow handling.
        return TaylorEarlyTailPlan{};
    }

    plan.cutoff = cutoff;
    plan.retained_pairs = x.number_of_terms() * y.number_of_terms() - omitted;
    plan.tail = tail;
    plan.retained_y.resize(lookup_rows);
    for (SizeType i = 0u; i < lookup_rows; ++i) {
        if (x_count[i] == 0u) {
            continue;
        }
        auto& eligible = plan.retained_y[i];
        for (SizeType j = 0u; j < y_degrees.size(); ++j) {
            if (y_degrees[j] <= cutoff - i) {
                eligible.push_back(j);
            }
        }
    }
    plan.active = true;
    return plan;
}

/** @brief Compact reverse-lex rank of bounded-total-degree multi-indices.
 *  @details Use a bounded binomial-count table and an additive mixed-radix
 *  key. The key is not used as an allocation size. Reject overflowing keys
 *  and oversized tables; retain the ordinary sparse fallback in that case.
 */
class TaylorCompactRank {
    SizeType _arguments = 0u;
    SizeType _cutoff = 0u;
    SizeType _radix = 1u;
    std::vector<SizeType> _counts;

    SizeType count(SizeType variables, SizeType remaining) const {
        return _counts[variables * (_cutoff + 1u) + remaining];
    }

  public:
    /** @brief Prepare a rank space of at most the existing dense slot limit. */
    std::optional<SizeType> prepare(SizeType arguments, SizeType cutoff, SizeType limit) {
        _counts.clear();
        // Keep both table size and the additive encoding representable.
        if (cutoff >= limit || arguments >= limit ||
            arguments + 1u > limit / (cutoff + 1u)) {
            return std::nullopt;
        }
        const SizeType radix = cutoff + 1u;
        SizeType key_space = 1u;
        for (SizeType j = 0u; j != arguments; ++j) {
            if (key_space > std::numeric_limits<SizeType>::max() / radix) {
                return std::nullopt;
            }
            key_space *= radix;
        }
        _arguments = arguments;
        _cutoff = cutoff;
        _radix = radix;
        _counts.assign((arguments + 1u) * radix, 1u);
        // C(k+d,d) = C(k-1+d,d) + C(k+d-1,d-1).
        // Saturation is used only to reject a workspace, never to rank.
        for (SizeType k = 1u; k <= arguments; ++k) {
            for (SizeType d = 1u; d <= cutoff; ++d) {
                const SizeType a = count(k - 1u, d);
                const SizeType b = count(k, d - 1u);
                if (a > limit - b) {
                    _counts.clear();
                    return std::nullopt;
                }
                _counts[k * radix + d] = a + b;
            }
        }
        return count(arguments, cutoff);
    }

    /** @brief Map a valid additive radix key to an order-compatible slot. */
    SizeType rank(SizeType key) const {
        SizeType stride = 1u;
        for (SizeType j = 1u; j < _arguments; ++j) {
            stride *= _radix;
        }
        SizeType remaining = _cutoff;
        SizeType slot = 0u;
        for (SizeType k = _arguments; k != 0u; --k) {
            const SizeType exponent = key / stride;
            key %= stride;
            slot += count(k, remaining) - count(k, remaining - exponent);
            remaining -= exponent;
            stride /= _radix;
        }
        return slot;
    }

    /** @brief Decode a compact slot, highest variable first. */
    void unrank(SizeType slot, MultiIndex& index) const {
        SizeType remaining = _cutoff;
        for (SizeType k = _arguments; k != 0u; --k) {
            SizeType exponent = 0u;
            while (exponent < remaining && slot >= count(k - 1u, remaining - exponent)) {
                slot -= count(k - 1u, remaining - exponent);
                ++exponent;
            }
            index[k - 1u] = static_cast<DegreeType>(exponent);
            remaining -= exponent;
        }
    }
};

/** @brief Accumulate the product in place. */
template<class P, class F>
inline Void _ifma(TaylorModel<P, F>& r, const TaylorModel<P, F>& x, const TaylorModel<P, F>& y) {
    using CoefficientType = typename TaylorModel<P, F>::CoefficientType;
    using ErrorType = typename TaylorModel<P, F>::ErrorType;
    const SizeType as = r.argument_size();
    ErrorType product_roundoff = nul(r.error());
    using PR = typename TaylorModel<P, F>::PrecisionType;
    TaylorCompositionDetail::Diagnostics<PR>* composition_diagnostics = nullptr;
    std::optional<ErrorType> recorded_seed;
    if constexpr (Same<P, ValidatedTag> && ARawFloat<F>) {
        composition_diagnostics = TaylorCompositionDetail::collector(r.precision());
        if (composition_diagnostics != nullptr && composition_diagnostics->fma_remainder_samples != nullptr && &r != &x && &r != &y) {
            // Keep the same narrow policy guard as the additive kernel.
            if (x.precision() == r.precision() && y.precision() == r.precision() &&
                supports_local_remainder_capture(r.sweeper())) {
                recorded_seed.emplace(r.error());
            }
        }
    }

    // Use a collision-free mixed-radix rank for the observed
    // multi-index range.  Only the slot-to-touched map is dense;
    // coefficients and indices are stored only for occupied slots.
    unsigned long long maximum_degree = 0u;
    for (auto iter = r.begin(); iter != r.end(); ++iter) {
        maximum_degree = std::max(
            maximum_degree,
            static_cast<unsigned long long>(iter->index().degree()));
    }
    unsigned long long x_degree = 0u;
    for (auto iter = x.begin(); iter != x.end(); ++iter) {
        x_degree = std::max(
            x_degree,
            static_cast<unsigned long long>(iter->index().degree()));
    }
    unsigned long long y_degree = 0u;
    for (auto iter = y.begin(); iter != y.end(); ++iter) {
        y_degree = std::max(
            y_degree,
            static_cast<unsigned long long>(iter->index().degree()));
    }
    maximum_degree = std::max(maximum_degree, x_degree + y_degree);

    static_assert(std::numeric_limits<SizeType>::max() >
                  2ull * std::numeric_limits<DegreeType>::max() + 1ull);
    SizeType base = static_cast<SizeType>(maximum_degree + 1u);
    // Bound the allocation before multiplying the radices. A valid early
    // tail plan may need a much smaller rank space than the full product.
    constexpr SizeType maximum_dense_slots = 1u << 20;
    const auto dense_slots = [as](SizeType radix) -> std::optional<SizeType> {
        SizeType count = 1u;
        for (SizeType j = 0u; j != as; ++j) {
            if (count > maximum_dense_slots / radix) {
                return std::nullopt;
            }
            count *= radix;
        }
        return count;
    };
    auto slots = dense_slots(base);

    constexpr SizeType maximum_direct_pairs = 4u;
    const SizeType x_terms = x.number_of_terms();
    const SizeType y_terms = y.number_of_terms();
    const Bool direct_product = x_terms == 0u || y_terms == 0u ||
                                (x_terms <= maximum_direct_pairs &&
                                 y_terms <= maximum_direct_pairs / x_terms);
    TaylorEarlyTailPlan early;
    TaylorCompactRank compact_rank;
    bool compact = false;
    if constexpr (Same<P, ValidatedTag> && Same<CoefficientType, FloatDP>) {
        if (!direct_product) {
            const auto cutoff = hard_degree_cutoff(r.sweeper());
            if (early_degree_cutoff_enabled && cutoff && maximum_degree > *cutoff) {
                const SizeType retained_base = *cutoff + 1u;
                auto retained_slots = dense_slots(retained_base);
                const bool needs_compact = !retained_slots && !slots;
                if (needs_compact) {
                    retained_slots = compact_rank.prepare(as, *cutoff, maximum_dense_slots);
                }
                if (retained_slots) {
                    early = make_early_tail_plan(r, x, y, static_cast<SizeType>(x_degree),
                                                 static_cast<SizeType>(y_degree), *cutoff);
                    if (early.active) {
                        base = retained_base;
                        slots = retained_slots;
                        compact = needs_compact;
                    }
                }
            }
            // When early cutoff is disabled, rank the entire product
            // if it fits: never use the retained degree for a full product.
            // Keep the production dispatch unchanged when cutoff is enabled.
            if (!slots && cutoff && (maximum_degree <= *cutoff || !early_degree_cutoff_enabled)) {
                slots = compact_rank.prepare(as, static_cast<SizeType>(maximum_degree), maximum_dense_slots);
                compact = slots.has_value();
            }
        }
    }

    if (!slots) {
        // Sparse full-product fallback: preserve the production
        // semantics (complete aggregation followed by one final
        // sweep) without allocating the exponential dense rank map.
        TaylorModel<P, F> accumulated(as, r.sweeper());
        const SizeType product_terms =
            x.number_of_terms() * y.number_of_terms();
        accumulated.expansion().reserve(
            r.number_of_terms() + product_terms);

        for (auto riter = r.begin(); riter != r.end(); ++riter) {
            accumulated._append(
                riter->index(), riter->coefficient());
        }

        MultiIndex product_index(as);
        for (auto xiter = x.begin(); xiter != x.end(); ++xiter) {
            UniformConstReference<MultiIndex> xa = xiter->index();
            UniformConstReference<CoefficientType> xv =
                xiter->coefficient();
            for (auto yiter = y.begin(); yiter != y.end(); ++yiter) {
                UniformConstReference<MultiIndex> ya = yiter->index();
                UniformConstReference<CoefficientType> yv =
                    yiter->coefficient();
                product_index = xa + ya;
                accumulated._append(
                    product_index,
                    mul_err(xv, yv, product_roundoff));
            }
        }
        accumulated.error() = r.error() + product_roundoff;
        accumulated.sort();
        accumulated.unique();
        accumulated.sweep();
        r.expansion().swap(accumulated.expansion());
        r.error() = accumulated.error();
    } else {
        const SizeType slot_count = *slots;
        const SizeType unused = std::numeric_limits<SizeType>::max();
        const SizeType total_pairs = x_terms * y_terms;
        const SizeType processed_pairs = early.active ? early.retained_pairs : total_pairs;
        const SizeType expected_occupied =
            static_cast<SizeType>(std::min<unsigned long long>(
                slot_count,
                static_cast<unsigned long long>(
                    r.number_of_terms() + processed_pairs)));
        static thread_local TaylorDenseAccumulatorWorkspace<CoefficientType> workspace;
        workspace.prepare(slot_count, expected_occupied);
        // Restore the reusable map even when coefficient arithmetic fails.
        struct WorkspaceReset {
            TaylorDenseAccumulatorWorkspace<CoefficientType>& workspace;
            ~WorkspaceReset() { workspace.reset_used_slots(); }
        } reset{workspace};
        auto& slot_to_touched = workspace.slot_to_touched;
        auto& touched_slots = workspace.touched_slots;
        auto& touched_coefficients = workspace.touched_coefficients;

        auto rank_index = [&](const MultiIndexData& index) {
            SizeType slot = 0u;
            SizeType stride = 1u;
            for (SizeType j = 0u; j != as; ++j) {
                slot += static_cast<SizeType>(index[j]) * stride;
                stride *= base;
            }
            return slot;
        };

        const auto accumulator_slot = [&](SizeType key) {
            return compact ? compact_rank.rank(key) : key;
        };

        auto accumulate = [&](const MultiIndexData& index,
                              const CoefficientType& value) {
            const SizeType slot = accumulator_slot(rank_index(index));
            SizeType& touched = slot_to_touched[slot];
            if (touched == unused) {
                touched = touched_slots.size();
                touched_slots.push_back(slot);
                touched_coefficients.emplace_back(value);
            } else {
                touched_coefficients[touched] = add_err(
                    touched_coefficients[touched], value, product_roundoff);
            }
        };

        for (auto riter = r.begin(); riter != r.end(); ++riter) {
            if (!early.active || riter->index().degree() <= early.cutoff) {
                accumulate(riter->index(), riter->coefficient());
            }
        }

        // For very small products the preparation and replay of the
        // two-pass accumulator cost more than a few rounding sessions.
        // Retain the same dense rank, pair order and error operations,
        // but calculate each pair directly, without temporary arrays.

        if (direct_product) {
            if (x_terms != 0u && y_terms != 0u) {
                for (auto xiter = x.begin(); xiter != x.end(); ++xiter) {
                    const SizeType x_slot = rank_index(xiter->index());
                    const CoefficientType xv = xiter->coefficient();
                    for (auto yiter = y.begin(); yiter != y.end(); ++yiter) {
                        const CoefficientType yv = yiter->coefficient();
                        const SizeType slot = x_slot + rank_index(yiter->index());
                        SizeType& touched = slot_to_touched[slot];
                        const CoefficientType* prior = touched == unused
                                                         ? nullptr
                                                         : &touched_coefficients[touched];
                        CoefficientType value = prior == nullptr
                                                  ? mul_err(xv, yv, product_roundoff)
                                                  : fma_err(xv, yv, *prior, product_roundoff);
                        if (touched == unused) {
                            touched = touched_slots.size();
                            touched_slots.push_back(slot);
                            touched_coefficients.emplace_back(value);
                        } else {
                            touched_coefficients[touched] = value;
                        }
                    }
                }
            }
        } else {
            std::vector<SizeType> x_slots;
            std::vector<SizeType> y_slots;
            x_slots.reserve(x.number_of_terms());
            y_slots.reserve(y.number_of_terms());

            // An omitted operand index need not fit the smaller radix.
            // Its placeholder is never used: visit_pairs only visits
            // products whose combined total degree is within the cutoff.
            for (auto xiter = x.begin(); xiter != x.end(); ++xiter) {
                x_slots.push_back(early.active && xiter->index().degree() > early.cutoff
                                      ? 0u
                                      : rank_index(xiter->index()));
            }
            for (auto yiter = y.begin(); yiter != y.end(); ++yiter) {
                y_slots.push_back(early.active && yiter->index().degree() > early.cutoff
                                      ? 0u
                                      : rank_index(yiter->index()));
            }

            if constexpr (ARawFloat<CoefficientType>) {
                // Read each operand coefficient once, in expansion order. Unary
                // negation is exact for raw floats. Keep the two signs available
                // throughout both passes, without changing the order of pairs.
                std::vector<CoefficientType> x_coefficients;
                std::vector<CoefficientType> y_coefficients;
                std::vector<CoefficientType> negative_x_coefficients;
                std::vector<CoefficientType> negative_y_coefficients;
                x_coefficients.reserve(x_slots.size());
                y_coefficients.reserve(y_slots.size());
                negative_x_coefficients.reserve(x_slots.size());
                negative_y_coefficients.reserve(y_slots.size());
                for (auto xiter = x.begin(); xiter != x.end(); ++xiter) {
                    x_coefficients.emplace_back(xiter->coefficient());
                    negative_x_coefficients.emplace_back(-x_coefficients.back());
                }
                for (auto yiter = y.begin(); yiter != y.end(); ++yiter) {
                    y_coefficients.emplace_back(yiter->coefficient());
                    negative_y_coefficients.emplace_back(-y_coefficients.back());
                }
                // Batch rounding-mode changes across the whole dense product.
                // The nearest pass computes exactly the same centre coefficients
                // as mul_err/fma_err.  For collision updates we retain the
                // pre-update accumulator value needed by fma_err's error bound.
                const SizeType product_pairs = processed_pairs;
                // Both passes visit precisely the same original-order subsequence.
                const auto visit_pairs = [&](const auto& operation) {
                    if (early.active) {
                        for (SizeType xi = 0u; xi != x_coefficients.size(); ++xi) {
                            const SizeType term_degree = early.x_degrees[xi];
                            if (term_degree >= early.retained_y.size()) {
                                continue;
                            }
                            for (SizeType yi: early.retained_y[term_degree]) {
                                operation(xi, yi);
                            }
                        }
                    } else {
                        for (SizeType xi = 0u; xi != x_coefficients.size(); ++xi) {
                            for (SizeType yi = 0u; yi != y_coefficients.size(); ++yi) {
                                operation(xi, yi);
                            }
                        }
                    }
                };
                std::vector<unsigned char> collision_flags;
                std::vector<CoefficientType> collision_priors;
                collision_flags.reserve(product_pairs);
                collision_priors.reserve(product_pairs);

                RoundingSession<CoefficientType> rounding;
                rounding.set(near);
                visit_pairs([&](SizeType xi, SizeType yi) {
                    const CoefficientType& xv = x_coefficients[xi];
                    const CoefficientType& yv = y_coefficients[yi];
                    const SizeType slot = accumulator_slot(x_slots[xi] + y_slots[yi]);
                    SizeType& touched = slot_to_touched[slot];
                    if (touched == unused) {
                        collision_flags.push_back(0u);
                        CoefficientType product = mul(rounded, xv, yv);
                        touched = touched_slots.size();
                        touched_slots.push_back(slot);
                        touched_coefficients.emplace_back(product);
                    } else {
                        collision_flags.push_back(1u);
                        collision_priors.push_back(touched_coefficients[touched]);
                        touched_coefficients[touched] = fma(
                            rounded, xv, yv, touched_coefficients[touched]);
                    }
                });
                rounding.set(up);
                SizeType pair_index = 0u;
                SizeType collision_index = 0u;
                visit_pairs([&](SizeType xi, SizeType yi) {
                    const CoefficientType& xv = x_coefficients[xi];
                    const CoefficientType& mxv = negative_x_coefficients[xi];
                    const CoefficientType& yv = y_coefficients[yi];
                    if (collision_flags[pair_index] == 0u) {
                        CoefficientType u = mul(rounded, xv, yv);
                        CoefficientType ml = mul(rounded, mxv, yv);
                        product_roundoff.raw() = add(
                            rounded, product_roundoff.raw(),
                            hlf(add(rounded, ml, u)));
                    } else {
                        const CoefficientType& prior =
                            collision_priors[collision_index++];
                        const CoefficientType& myv = negative_y_coefficients[yi];
                        CoefficientType mprior = -prior;
                        CoefficientType u = fma(rounded, xv, yv, prior);
                        CoefficientType ml = fma(rounded, xv, myv, mprior);
                        product_roundoff.raw() = add(
                            rounded, product_roundoff.raw(),
                            hlf(add(rounded, ml, u)));
                    }
                    ++pair_index;
                });
            } else {
                SizeType xi = 0u;
                for (auto xiter = x.begin(); xiter != x.end(); ++xiter, ++xi) {
                    UniformConstReference<CoefficientType> xv = xiter->coefficient();
                    SizeType yi = 0u;
                    for (auto yiter = y.begin(); yiter != y.end(); ++yiter, ++yi) {
                        UniformConstReference<CoefficientType> yv = yiter->coefficient();
                        const SizeType slot = x_slots[xi] + y_slots[yi];
                        SizeType& touched = slot_to_touched[slot];
                        if (touched == unused) {
                            CoefficientType product =
                                mul_err(xv, yv, product_roundoff);
                            touched = touched_slots.size();
                            touched_slots.push_back(slot);
                            touched_coefficients.emplace_back(product);
                        } else {
                            touched_coefficients[touched] = fma_err(
                                xv, yv, touched_coefficients[touched], product_roundoff);
                        }
                    }
                }
            }
        }

        // Both ranks are order-compatible with Ariadne's reverse
        // lexicographic order: higher variable indices are more
        // significant, and larger exponents come first.
        // Sorting integer slots therefore replaces MultiIndex comparison.
        std::sort(touched_slots.begin(), touched_slots.end(),
                  std::greater<SizeType>());

        TaylorModel<P, F> accumulated(as, r.sweeper());
        accumulated.expansion().reserve(touched_slots.size());
        MultiIndex output_index(as);
        if constexpr (ARawFloat<CoefficientType>) {
            if (!is_finite(product_roundoff.raw())) {
                throw std::overflow_error("Nonfinite Taylor product rounding-error bound");
            }
        }
        for (SizeType slot: touched_slots) {
            if constexpr (ARawFloat<CoefficientType>) {
                check_coefficient_roundoff(
                    touched_coefficients[slot_to_touched[slot]], product_roundoff.raw());
            }
            if (compact) {
                compact_rank.unrank(slot, output_index);
            } else {
                SizeType encoded = slot;
                for (SizeType j = 0u; j != as; ++j) {
                    output_index[j] = static_cast<DegreeType>(encoded % base);
                    encoded /= base;
                }
            }
            accumulated._append(
                output_index,
                touched_coefficients[slot_to_touched[slot]]);
        }
        accumulated.error() = r.error() + product_roundoff;
        bool swept_with_budget = false;
        if constexpr (Same<P, ValidatedTag> && Same<CoefficientType, FloatDP>) {
            if (early.active) {
                // The early tail is not yet charged. A budgeted policy
                // consumes it together with the ordinary sweep, exactly once.
                swept_with_budget = r.sweeper().try_sweep_budgeted_early_tail(accumulated.expansion(), accumulated.error(), early.tail);
                if (!swept_with_budget) {
                    accumulated.error() += ErrorType(early.tail);
                }
                if (auto* diagnostics = SweepingDetail::collector(early.tail.precision())) {
                    diagnostics->record(SweepingDetail::Reason::EarlyCutoff, ErrorType(early.tail),
                                        early.omitted_seed_terms, total_pairs - early.retained_pairs);
                }
            }
        }
        if (!swept_with_budget) {
            accumulated.sweep();
        }
        r.expansion().swap(accumulated.expansion());
        r.error() = accumulated.error();
    }
    ErrorType xs = nul(r.error());
    for (auto xiter = x.begin(); xiter != x.end(); ++xiter) {
        xs += mag(xiter->coefficient());
    }
    ErrorType ys = nul(r.error());
    for (auto yiter = y.begin(); yiter != y.end(); ++yiter) {
        ys += mag(yiter->coefficient());
    }
    ErrorType& re = r.error();
    const ErrorType& xe = x.error();
    const ErrorType& ye = y.error();
    // Capture the coefficient-only boundary before adding either propagated
    // input charge. Do not re-evaluate the coefficients or invoke a second sweep.
    std::optional<TaylorCompositionDetail::FmaRemainderEvidence<PR>> remainder_sample;
    if constexpr (Same<P, ValidatedTag> && ARawFloat<F>) {
        if (recorded_seed) {
            remainder_sample = TaylorCompositionDetail::FmaRemainderEvidence<PR>::capture(
                *recorded_seed, re, xs, ys);
        }
    }
    // Preserve the order of the certified additions. Replay uses this same
    // propagation kernel, not an independently implemented error formula.
    const auto [cross_charge, linear_charge] =
        TaylorCompositionDetail::propagate_fma_remainder(re, xs, ys, xe, ye);
    if constexpr (Same<P, ValidatedTag> && ARawFloat<F>) {
        if (composition_diagnostics != nullptr) {
            composition_diagnostics->record_fma(product_roundoff, cross_charge, linear_charge);
            if (composition_diagnostics->fma_remainder_samples != nullptr) {
                composition_diagnostics->fma_remainder_samples->push_back(std::move(remainder_sample));
            }
        }
    }
    return;
}

/** @brief Compute the product of the first two operands plus the third. */
template<class P, class F>
inline TaylorModel<P, F> _fma(const TaylorModel<P, F>& x, const TaylorModel<P, F>& y, TaylorModel<P, F> z) {
    ARIADNE_PRECONDITION(x.argument_size() == y.argument_size());
    // ARIADNE_PRECONDITION(x.sweeper()==y.sweeper());
    _ifma(z, x, y);
    return z;
}

/** @brief Return the product of the operands. */
template<class P, class F>
inline TaylorModel<P, F> _mul(const TaylorModel<P, F>& x, const TaylorModel<P, F>& y) {
    ARIADNE_PRECONDITION(x.argument_size() == y.argument_size());
    // ARIADNE_PRECONDITION(x.sweeper()==y.sweeper());
    TaylorModel<P, F> r(x.argument_size(), x.sweeper());
    _ifma(r, x, y);
    return r;
}

} // namespace TaylorModelDetail

///////////////////////////////////////////////////////////////////////////////

/*
template<class P, class F> struct AlgebraOperations<TaylorModel<P,F>>
    : NormedAlgebraOperations<TaylorModel<P,F>>
{
    typedef TaylorModel<P,F> ModelType;
    typedef typename TaylorModel<P,F>::NumericType NumericType;
    typedef typename ModelType::RangeType RangeType;
  public:
    using NormedAlgebraOperations<TaylorModel<P,F>>::apply;
    static ModelType apply(Nul, ModelType const& x) {
        return ModelType(x.argument_size(),x.sweeper()); }
    static ModelType apply(Pos, ModelType x) {
        return x; }
    static ModelType apply(Neg, ModelType x) {
        x.imul(NumericType(-1)); return x; }
    static ModelType apply(Add, ModelType const& x, ModelType const& y) {
        auto r=x; r.isma(NumericType(+1),y); return r; }
    static ModelType apply(Sub, ModelType const& x, ModelType const& y) {
        auto r=x; r.isma(NumericType(-1),y); return r; }
    static ModelType apply(Mul, ModelType const& x, ModelType const& y) {
        auto r=nul(x); r.ifma(x,y); return r; }
    static ModelType apply(Add, ModelType x, NumericType const& c) {
        x.iadd(c); return x; }
    static ModelType apply(Mul, ModelType x, NumericType const& c) {
        x.imul(c); return x; }
    static ModelType apply(Max, ModelType const& x, ModelType const& y);
    static ModelType apply(Min, ModelType const& x, ModelType const& y);
// TODO: Should be able to automatically generate these operations
    static ModelType apply(Max, ModelType const& x, NumericType const& c);
    static ModelType apply(Min, ModelType const& x, NumericType const& c);
    static ModelType apply(Max, NumericType const& c, ModelType const& x);
    static ModelType apply(Min, NumericType const& c, ModelType const& x);
    static ModelType apply(Abs, ModelType const& x);
};
*/

template<class P, class F>
auto AlgebraOperations<TaylorModel<P, F>>::apply(Nul, const ModelType& x) -> ModelType {
    return ModelType(x.argument_size(), x.sweeper());
}
template<class P, class F>
auto AlgebraOperations<TaylorModel<P, F>>::apply(Pos, ModelType x) -> ModelType {
    return x;
}
template<class P, class F>
auto AlgebraOperations<TaylorModel<P, F>>::apply(Neg, ModelType x) -> ModelType {
    TaylorModelDetail::_neg(x);
    return x;
}
template<class P, class F>
auto AlgebraOperations<TaylorModel<P, F>>::apply(Add, const ModelType& x, const ModelType& y) -> ModelType {
    return TaylorModelDetail::_add(x, y);
}
template<class P, class F>
auto AlgebraOperations<TaylorModel<P, F>>::apply(Sub, const ModelType& x, const ModelType& y) -> ModelType {
    return TaylorModelDetail::_sub(x, y);
}
template<class P, class F>
auto AlgebraOperations<TaylorModel<P, F>>::apply(Mul, const ModelType& x, const ModelType& y) -> ModelType {
    return TaylorModelDetail::_mul(x, y);
}
template<class P, class F>
auto AlgebraOperations<TaylorModel<P, F>>::apply(Add, ModelType x, const NumericType& c) -> ModelType {
    TaylorModelDetail::_acc(x, c);
    return x;
}
template<class P, class F>
auto AlgebraOperations<TaylorModel<P, F>>::apply(Mul, ModelType x, const NumericType& c) -> ModelType {
    TaylorModelDetail::_scal(x, c);
    return x;
}

template<class P, class F>
auto AlgebraOperations<TaylorModel<P, F>>::apply(Pow, const ModelType& x, Int exponent) -> ModelType {
    using Base = NormedAlgebraOperations<ModelType>;
    if (exponent >= 0) {
        return Base::apply(Pow{}, x, Nat(exponent));
    }
    // Compute the unsigned magnitude without negating the minimum signed integer.
    const Nat magnitude = Nat(-(exponent + 1)) + 1u;
    if (magnitude == 1u) {
        return Base::apply(Rec{}, x);
    }
    const auto powered = Base::apply(Pow{}, x, magnitude);
    try {
        return Base::apply(Rec{}, powered);
    } catch (const DivideByZeroException&) {
        // Multiplication can widen the norm enclosure across zero even when
        // the original model is strictly signed. Certify the reciprocal on
        // the original argument before applying the same positive-power kernel.
        return Base::apply(Pow{}, Base::apply(Rec{}, x), magnitude);
    }
}

// TODO: Should be able to automatically generate these operations
/*
template<class P, class F> auto AlgebraOperations<P,F>::apply(Max, ModelType const& x, ModelType const& y) -> ModelType;
template<class P, class F> auto AlgebraOperations<P,F>::apply(Min, ModelType const& x, ModelType const& y) -> ModelType;

template<class P, class F> auto AlgebraOperations<P,F>::apply(Max, ModelType const& x, NumericType const& c) -> ModelType;
template<class P, class F> auto AlgebraOperations<P,F>::apply(Min, ModelType const& x, NumericType const& c) -> ModelType;
template<class P, class F> auto AlgebraOperations<P,F>::apply(Max, NumericType const& c, ModelType const& x) -> ModelType;
template<class P, class F> auto AlgebraOperations<P,F>::apply(Min, NumericType const& c, ModelType const& x) -> ModelType;
template<class P, class F> auto AlgebraOperations<P,F>::apply(Abs, ModelType const& x) -> ModelType;
*/

///////////////////////////////////////////////////////////////////////////////

// Truncation and error control

template<class P, class F>
TaylorModel<P, F>& TaylorModel<P, F>::sort() {
    this->_expansion.sort();
    return *this;
}

template<class P, class F>
TaylorModel<P, F>& TaylorModel<P, F>::unique() {
    typename TaylorModel<P, F>::ConstIterator advanced = this->begin();
    typename TaylorModel<P, F>::ConstIterator end = this->end();
    typename TaylorModel<P, F>::Iterator current = this->begin();
    ErrorType e = nul(this->error());
    while (advanced != end) {
        current->index() = advanced->index();
        CoefficientType rv = advanced->coefficient();
        ++advanced;
        while (advanced != end && advanced->index() == current->index()) {
            UniformConstReference<CoefficientType> xv = advanced->coefficient();
            rv = TaylorModelDetail::add_err(rv, xv, e);
            ++advanced;
        }
        current->coefficient() = rv;
        ++current;
    }
    this->error() += e;
    this->_expansion.resize(static_cast<SizeType>(current - this->begin()));

    return *this;
}

template<class P, class F>
TaylorModel<P, F>& TaylorModel<P, F>::sweep() {
    this->_sweeper.sweep(this->_expansion, this->_error);
    return *this;
}

template<class P, class F>
TaylorModel<P, F>& TaylorModel<P, F>::sweep(const SweeperType& sweeper) {
    sweeper.sweep(this->_expansion, this->_error);
    return *this;
}

template<class P, class F>
TaylorModel<P, F>& TaylorModel<P, F>::simplify() {
    return this->sweep();
}

template<class P, class F>
TaylorModel<P, F>& TaylorModel<P, F>::simplify(const SweeperType& sweeper) {
    return this->sweep(sweeper);
}

template<class P, class F>
TaylorModel<P, F>& TaylorModel<P, F>::cleanup() {
    this->sort();
    this->unique();
    this->sweep();
    return *this;
}

template<class P, class F>
TaylorModel<P, F>& TaylorModel<P, F>::clobber() {
    this->_error = 0u;
    return *this;
}

///////////////////////////////////////////////////////////////////////////////

// Accuracy control

template<class P, class F>
auto TaylorModel<P, F>::tolerance() const -> RawFloatType {
    return PolynomialModelPropertiesDetail::tolerance(this->_sweeper);
}

//////////////////////////////////////////////////////////////////////////////

// Basic function operators (domain, range, evaluate)

template<class P, class F>
UnitBox TaylorModel<P, F>::domain() const {
    return UnitBox(this->argument_size(), UnitInterval());
}

template<class P, class F>
auto TaylorModel<P, F>::codomain() const -> CodomainType {
    if constexpr (Same<P, ValidatedTag>) {
        RangeType rng = this->range();
        return BoundingDetail::model_codomain(rng);
    } else {
        throw std::runtime_error("Codomain only available for a Validated TaylorModel.");
    }
}

// Preserve the ordinary Taylor range algorithm through the shared quadratic kernel.
template<class P, class F>
auto TaylorModel<P, F>::range() const -> RangeType {
    if constexpr (Same<P, ValidatedTag>) {
        return BoundingDetail::taylor_range<CoefficientType>(this->expansion(), this->error());
    } else {
        throw std::runtime_error("Range only available for a Validated TaylorModel.");
    }
}

template<class P, class F>
auto TaylorModel<P, F>::range(BoundingMethod method, SizeType subdivision_depth) const -> RangeType
    requires Same<P, ValidatedTag>
{
    BoundingDetail::check(method, subdivision_depth);
    if (method == BoundingMethod::Taylor) {
        return this->range();
    }
    if (method == BoundingMethod::Chebyshev) {
        return BoundingDetail::chebyshev_range_from_monomials<CoefficientType>(this->expansion(), this->error());
    }
    const auto pr = this->precision();
    const Box<Interval<RawFloatType>> full(this->argument_size(), Interval<RawFloatType>(-1, 1, pr));
    return this->range(full, method, subdivision_depth);
}

template<class P, class F>
Bool TaylorModel<P, F>::_check_subbox(const Box<Interval<RawFloatType>>& subbox) const
    requires Same<P, ValidatedTag>
{
    return BoundingDetail::check_subbox(subbox, this->argument_size());
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::_restriction(const Box<Interval<RawFloatType>>& subbox) const
    requires Same<P, ValidatedTag>
{
    // Use outward coefficients. Model arithmetic accounts for any sweeping
    // and rounding; composition carries the original uniform remainder.
    const auto pr = this->precision();
    const SizeType dimension = this->argument_size();
    using Bound = ValidatedNumericType;
    const auto numeric = [](const Bound& value) -> NumericType {
        if constexpr (Same<NumericType, Bound>) {
            return value;
        } else {
            return NumericType(make_interval(value));
        }
    };
    Vector<TaylorModel<P, F>> coordinates(dimension, this->create_zero());
    for (SizeType i = 0u; i != dimension; ++i) {
        const Bound lower(Bound(subbox[i].lower_bound()), pr);
        const Bound upper(Bound(subbox[i].upper_bound()), pr);
        const Bound midpoint = hlf(lower + upper);
        const Bound half_width = hlf(upper - lower);
        coordinates[i] = this->create_coordinate(i) * numeric(half_width) + numeric(midpoint);
    }
    // The exact affine image is inside the unit box by _check_subbox.
    // Its rounded model may enclose points outside that box; rechecking
    // that overestimate would unnecessarily reject a valid restriction.
    return unchecked_compose(*this, coordinates);
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::restriction(const Box<Interval<RawFloatType>>& subbox) const
    requires Same<P, ValidatedTag>
{
    return this->_check_subbox(subbox) ? *this : this->_restriction(subbox);
}

template<class P, class F>
auto TaylorModel<P, F>::range(const Box<Interval<RawFloatType>>& subbox, BoundingMethod method,
                              SizeType subdivision_depth) const -> RangeType
    requires Same<P, ValidatedTag>
{
    BoundingDetail::check(method, subdivision_depth);
    const Bool full = this->_check_subbox(subbox);
    if (method == BoundingMethod::Bernstein) {
        return this->_bernstein_range(subbox, subdivision_depth);
    }
    return full ? this->range(method) : this->_restriction(subbox).range(method);
}

template<class P, class F>
auto TaylorModel<P, F>::_bernstein_range(const Box<Interval<RawFloatType>>& subbox, SizeType subdivision_depth) const -> RangeType
    requires Same<P, ValidatedTag>
{
    using BoundCoefficient = ValidatedNumericType;
    const auto pr = this->precision();
    Expansion<MultiIndex, BoundCoefficient> centered_expansion(this->argument_size(), pr);
    for (auto iter = this->begin(); iter != this->end(); ++iter) {
        const CoefficientType coefficient = iter->coefficient();
        centered_expansion.append(iter->index(), BoundCoefficient(cast_singleton(coefficient)));
    }
    return BoundingDetail::bernstein_range(centered_expansion, subbox, this->error(), subdivision_depth);
}

//////////////////////////////////////////////////////////////////////////////

// ExactTag functions (max, min, abs, neg) and arithmetical functions (sqr, pow)

template<class P, class F>
TaylorModel<P, F> AlgebraOperations<TaylorModel<P, F>>::apply(Max, const TaylorModel<P, F>& x, const TaylorModel<P, F>& y) {
    if constexpr (Same<P, ValidatedTag>) {
        return PolynomialModelOrderDetail::select(Max{}, x, y);
    } else {
        throw std::runtime_error("Maximum only available for a Validated TaylorModel.");
    }
}

template<class P, class F>
TaylorModel<P, F> AlgebraOperations<TaylorModel<P, F>>::apply(Min, const TaylorModel<P, F>& x, const TaylorModel<P, F>& y) {
    if constexpr (Same<P, ValidatedTag>) {
        return PolynomialModelOrderDetail::select(Min{}, x, y);
    } else {
        throw std::runtime_error("Minimum only available for a Validated TaylorModel.");
    }
}

template<class P, class F>
TaylorModel<P, F> AlgebraOperations<TaylorModel<P, F>>::apply(Abs, const TaylorModel<P, F>& x) {
    if constexpr (Same<P, ValidatedTag>) {
        return PolynomialModelOrderDetail::absolute(x);
    } else {
        throw std::runtime_error("Absolute value only available for a Validated TaylorModel.");
    }
}

template<class P, class F>
TaylorModel<P, F> AlgebraOperations<TaylorModel<P, F>>::apply(Tanh, const TaylorModel<P, F>& x) {
    if constexpr (Same<P, ValidatedTag>) {
        typedef typename ModelType::RangeType RangeType;
        RangeType xr = x.range();

        auto fallback = [&x]() {
            ModelType result = x.create();
            result.error() = typename ModelType::ErrorType(1u, x.precision());
            return result;
        };

        if (definitely(xr.lower_bound() >= 0)) {
            ModelType e = exp(-2 * x);
            ModelType denominator = 1 + e;
            // Match the convergence condition used by the reciprocal series.
            if (decide(cast_exact(denominator.radius()) < abs(cast_exact(denominator.average())))) {
                return (1 - e) / denominator;
            }
            return fallback();
        }
        if (definitely(xr.upper_bound() <= 0)) {
            ModelType e = exp(2 * x);
            ModelType denominator = 1 + e;
            // Match the convergence condition used by the reciprocal series.
            if (decide(cast_exact(denominator.radius()) < abs(cast_exact(denominator.average())))) {
                return (e - 1) / denominator;
            }
            return fallback();
        }
        return fallback();
    } else {
        const Tanh op;
        ModelType result = NormedAlgebraOperations<ModelType>::apply(op, x);
        if (result.degree() != 0u || x.degree() == 0u) {
            return result;
        }
        // A scalar-image fallback loses all variable dependence in an
        // approximate model. Retry on half the range and reconstruct with
        // the double-angle identity when the reciprocal series converges.
        const ModelType half = NormedAlgebraOperations<ModelType>::apply(op, x / 2);
        if (half.degree() == 0u) {
            return result;
        }
        const ModelType denominator = 1 + sqr(half);
        if (decide(cast_exact(denominator.radius()) < abs(cast_exact(denominator.average())))) {
            return (2 * half) / denominator;
        }
        return result;
    }
}

template<class P, class F>
TaylorModel<P, F> AlgebraOperations<TaylorModel<P, F>>::apply(Max op, const TaylorModel<P, F>& x, const NumericType& c) {
    if constexpr (Same<P, ValidatedTag>) {
        return apply(op, x, x.create_constant(c));
    } else {
        throw std::runtime_error("Maximum only available for a Validated TaylorModel.");
    }
}
template<class P, class F>
TaylorModel<P, F> AlgebraOperations<TaylorModel<P, F>>::apply(Min op, const TaylorModel<P, F>& x, const NumericType& c) {
    if constexpr (Same<P, ValidatedTag>) {
        return apply(op, x, x.create_constant(c));
    } else {
        throw std::runtime_error("Minimum only available for a Validated TaylorModel.");
    }
}
template<class P, class F>
TaylorModel<P, F> AlgebraOperations<TaylorModel<P, F>>::apply(Max op, const NumericType& c, const TaylorModel<P, F>& x) {
    if constexpr (Same<P, ValidatedTag>) {
        return apply(op, x.create_constant(c), x);
    } else {
        throw std::runtime_error("Maximum only available for a Validated TaylorModel.");
    }
}
template<class P, class F>
TaylorModel<P, F> AlgebraOperations<TaylorModel<P, F>>::apply(Min op, const NumericType& c, const TaylorModel<P, F>& x) {
    if constexpr (Same<P, ValidatedTag>) {
        return apply(op, x.create_constant(c), x);
    } else {
        throw std::runtime_error("Minimum only available for a Validated TaylorModel.");
    }
}

//////////////////////////////////////////////////////////////////////////////

// Arithmetical functions (sqr, pow)

/** @brief Return the square. */
template<class P, class F>
TaylorModel<P, F> sqr(const TaylorModel<P, F>& x) {
    return x * x;
}

/** @brief Raise the value to the specified power. */
template<class P, class F>
TaylorModel<P, F> pow(const TaylorModel<P, F>& x, Int n) {
    TaylorModel<P, F> r = x.create_constant(1);
    TaylorModel<P, F> p(x);
    while (n) {
        if (n % 2) {
            r = r * p;
        }
        p = sqr(p);
        n /= 2;
    }
    return r;
}

//////////////////////////////////////////////////////////////////////////////

// Composition with power series

template<class X>
class Series;
// Compose using the Taylor formula with a constant truncation error. This method
// is usually better than _compose1 since there is no blow-up of the trunction
// error.
/** @brief Compose the outer object with the inner object. */
template<class P, class F>
TaylorModel<P, F>
    compose(const AnalyticFunction& fn, const TaylorModel<P, F>& tm) {
    using CoefficientType = typename TaylorModel<P, F>::CoefficientType;
    using ErrorType = typename TaylorModel<P, F>::ErrorType;

    static const DegreeType MAX_DEGREE = 20;
    static const ExactDouble MAX_TRUNCATION_ERROR = TaylorModelDetail::MACHINE_EPSILON;
    const SweeperInterface<F>& sweeper = tm.sweeper();

    // Ordinary sweeping constraints and legacy series hints are distinct.
    const auto threshold_hint = sweeper.series_threshold_hint();
    const F max_truncation_error = threshold_hint ? *threshold_hint : F(MAX_TRUNCATION_ERROR, sweeper.precision());
    const DegreeType max_degree = sweeper.series_degree_hint().value_or(MAX_DEGREE);

    // std::cerr<<"max_truncation_error="<<max_truncation_error<<"\nmax_degree="<<(uint)max_degree<<"\n";

    DegreeType d = max_degree;
    CoefficientType c = tm.value();
    FloatDPBounds r = cast_singleton(tm.range());
    Series<FloatDPBounds> centre_series = fn.series(c);
    Series<FloatDPBounds> range_series = fn.series(r);
    // std::cerr<<"c="<<c<<"\nr="<<r<<"\n";
    // std::cerr<<"cs="<<centre_series<<"\nrs="<<range_series<<"\n";

    ErrorType se = mag(range_series[d] - centre_series[d]);
    ErrorType e = mag(r - c);
    ErrorType p = pow(e, d);
    // std::cerr<<"se="<<se<<"\ne="<<e<<"\np="<<p<<"\n";
    //  FIXME: Here we assume the dth derivative of f is monotone increasing
    ErrorType truncation_error = se * p;
    // std::cerr<<"truncation_error="<<truncation_error<<"\n\n";
    if (truncation_error.raw() > max_truncation_error) {
        ARIADNE_WARN("Truncation error estimate " << truncation_error
                                                  << " is greater than maximum allowable truncation error " << max_truncation_error);
    }

    TaylorModel<P, F> x = tm - c;
    TaylorModel<P, F> res(tm.argument_size(), tm.sweeper());
    res += centre_series[d];
    for (DegreeType i = 0; i != d; ++i) {
        res = centre_series[d - i - 1u] + x * res;
        // Don't sweep here...
    }
    res += FloatDPBounds(-truncation_error, +truncation_error);
    return res;
}

///////////////////////////////////////////////////////////////////////////////

// Algebraic and trancendental functions are implemented using generic Algebra code

///////////////////////////////////////////////////////////////////////////////

// Inplace operators manipulating the error term

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::_embed_error(const TaylorModel<P, F>& tm) {
    if constexpr (Same<ErrorType, UnknownError<F>>) {
        return tm;
    } else {
        const SizeType as = tm.argument_size();
        if (as == std::numeric_limits<SizeType>::max()) {
            throw std::invalid_argument("Invalid error embedding dimension.");
        }
        TaylorModel<P, F> rtm(as + 1u, tm.sweeper());
        PolynomialModelReconditioningDetail::embed_error_terms(tm.expansion(),
                                                               static_cast<CoefficientType>(tm.error().raw()), rtm.expansion());
        return rtm;
    }
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::_discard_variables(const TaylorModel<P, F>& tm, const Array<SizeType>& discarded_variables) {
    if (discarded_variables.empty()) {
        return tm;
    }
    const SizeType dimension = tm.argument_size();
    PolynomialModelReconditioningDetail::check_discarded_axes(dimension, discarded_variables);
    TaylorModel<P, F> rtm(dimension - discarded_variables.size(), tm.sweeper());
    ErrorType error = mag(tm.error());
    PolynomialModelReconditioningDetail::discard_terms(tm.expansion(), discarded_variables, rtm.expansion(), error);
    rtm.error() += error;
    return rtm;
}

///////////////////////////////////////////////////////////////////////////////

// Differentiation operators

template<class P, class F>
Void TaylorModel<P, F>::antidifferentiate(SizeType k) {
    TaylorModel<P, F>& x = *this;
    ARIADNE_PRECONDITION(k < x.argument_size());

    ErrorType e = nul(this->error());
    for (typename TaylorModel<P, F>::Iterator xiter = x.begin(); xiter != x.end(); ++xiter) {
        UniformConstReference<MultiIndex> xa = xiter->index();
        UniformReference<CoefficientType> xv = xiter->coefficient();
        xa[k] += 1;
        Nat c = xa[k];
        xv = TaylorModelDetail::div_err(xv, c, e);
    }
    x.error() += e;
}

/** @brief Return an antiderivative with respect to the selected argument. */
template<class P, class F>
TaylorModel<P, F> antiderivative(const TaylorModel<P, F>& x, SizeType k) {
    TaylorModel<P, F> r(x);
    r.antidifferentiate(k);
    return r;
}

// Compute derivative inplace by computing term-by-term, switching the rounding mode
// Note that since some terms may be eliminated, requiring two iterators.
template<class P, class F>
Void TaylorModel<P, F>::differentiate(SizeType k) {
    const TaylorModel<P, F>& x = *this;
    ARIADNE_PRECONDITION(k < x.argument_size());
    // This kernel differentiates only the stored polynomial. A uniform
    // input error supplies no bound on its derivative.
    this->clobber();

    TaylorModel<P, F>& r = *this;
    ErrorType& re = r.error();
    typename TaylorModel<P, F>::Iterator riter = r.begin();
    for (typename TaylorModel<P, F>::ConstIterator xiter = x.begin(); xiter != x.end(); ++xiter) {
        UniformConstReference<MultiIndex> xa = xiter->index();
        UniformConstReference<CoefficientType> xv = xiter->coefficient();
        Nat c = xa[k];
        if (c != 0) {
            UniformReference<MultiIndex> ra = riter->index();
            UniformReference<CoefficientType> rv = riter->coefficient();
            ra = xa;
            ra[k] -= 1;
            rv = TaylorModelDetail::mul_err(xv, c, re);
            ++riter;
        }
    }

    r.expansion().resize(static_cast<SizeType>(riter - r.begin()));
}

/** @brief Return the derivative with respect to the selected argument. */
template<class P, class F>
TaylorModel<P, F> derivative(const TaylorModel<P, F>& x, SizeType k) {
    TaylorModel<P, F> rx = x;
    rx.differentiate(k);
    return rx;

    ARIADNE_ASSERT(k < x.argument_size());
    using CoefficientType = typename TaylorModel<P, F>::CoefficientType;

    MultiIndex ra(x.argument_size());
    CoefficientType rv;
    Nat c;

    TaylorModel<P, F> r(x.argument_size(), x.sweeper());
    typename TaylorModel<P, F>::ErrorType& re = r.error();
    for (typename TaylorModel<P, F>::Iterator xiter = x.begin(); xiter != x.end(); ++xiter) {
        UniformConstReference<MultiIndex> xa = xiter->index();
        UniformConstReference<CoefficientType> xv = xiter->coefficient();
        c = xa[k];
        if (c != 0) {
            ra = xa;
            ra[k] -= 1;
            rv = TaylorModelDetail::mul_err(xv, c, re);
            r._append(ra, rv);
        }
    }

    return r;
}

///////////////////////////////////////////////////////////////////////////////

// Scalar function operators (evaluate, split, unscale, embed)
// and predicates (refines)

template<class P, class F>
auto TaylorModel<P, F>::_evaluate(const TaylorModel<P, F>& tm, const Vector<IntervalNumericType>& x) -> ArithmeticType<CoefficientType, IntervalNumericType> {
    return horner_evaluate(tm.expansion(), x) + pm(tm.error());
}

template<class P, class F>
auto TaylorModel<P, F>::_evaluate(const TaylorModel<P, F>& tm, const Vector<ValidatedNumericType>& x) -> ArithmeticType<CoefficientType, ValidatedNumericType> {
    if constexpr (Same<NumericType, ValidatedNumericType>) {
        return horner_evaluate(tm.expansion(), x) + pm(tm.error());
    } else {
        return horner_evaluate(tm.expansion(), Vector<NumericType>(x)) + pm(tm.error());
    }
}

template<class P, class F>
auto TaylorModel<P, F>::_evaluate(const TaylorModel<P, F>& tm, const Vector<ApproximateNumericType>& x) -> ArithmeticType<CoefficientType, ApproximateNumericType> {
    return horner_evaluate(tm.expansion(), x);
}

template<class P, class F>
auto TaylorModel<P, F>::_gradient(const TaylorModel<P, F>& tm, const Vector<NumericType>& x) -> Covector<NumericType> {
    Vector<Differential<NumericType>> dx = Differential<NumericType>::variables(1u, x);
    Differential<NumericType> df = horner_evaluate(tm.expansion(), dx) + static_cast<NumericType>(pm(tm.error()));
    return gradient(df);
}

namespace TaylorCompositionDetail {

//! \brief Local capture state for the existing generic Horner evaluator.
//! \details All numeric operations still use the ordinary Taylor kernels.
//! The temporary registers carry only a dependency slot in addition to
//! their model. No persistent metadata is added to TaylorModel.
template<class F>
struct HornerTraceContext {
    using Model = ValidatedTaylorModel<F>;
    using NativePrecision = typename F::PrecisionType;
    using Trace = RemainderTrace<NativePrecision>;
    using Slot = typename Trace::Slot;

    Model zero_model;
    Trace trace;
    Slot zero_slot;
    Diagnostics<NativePrecision> diagnostics;
    std::vector<std::optional<ScalarRemainderEvidence<NativePrecision>>> scalar_samples;
    std::vector<std::optional<AdditiveRemainderEvidence<NativePrecision>>> additive_samples;
    std::vector<std::optional<FmaRemainderEvidence<NativePrecision>>> fma_samples;

    explicit HornerTraceContext(const Vector<Model>& arguments)
        : zero_model(arguments.zero_element()),
          trace(zero_model.precision(), arguments.size()),
          zero_slot(trace.append_constant(zero_model.error())),
          diagnostics(zero_model.precision()) {
        diagnostics.scalar_remainder_samples = &scalar_samples;
        diagnostics.additive_remainder_samples = &additive_samples;
        diagnostics.fma_remainder_samples = &fma_samples;
    }

    //! \brief Consume exactly one expected record, or mark the operation unsupported.
    template<class Evidence>
    std::optional<Evidence> take(std::vector<std::optional<Evidence>>& expected) {
        const auto count = scalar_samples.size() + additive_samples.size() + fma_samples.size();
        std::optional<Evidence> sample;
        if (count == 1u && expected.size() == 1u) {
            sample = std::move(expected.front());
        }
        scalar_samples.clear();
        additive_samples.clear();
        fma_samples.clear();
        return sample;
    }
};

//! \brief Adapter for the register operations of horner_evaluate.
//! \details Copying a register copies its slot; assigning a coefficient
//! replaces the dependency with a constant. Only the existing model
//! operation is performed at each arithmetic step.
template<class F>
class TracedHornerRegister {
    using Context = HornerTraceContext<F>;
    using Model = typename Context::Model;
    using Slot = typename Context::Slot;
    Context* _context;
    Model _model;
    Slot _slot;

  public:
    using CharacteristicsType = std::tuple<Context*>;

    explicit TracedHornerRegister(Context* context)
        : _context(context), _model(context->zero_model), _slot(context->zero_slot) {}
    TracedHornerRegister(Context* context, Model model, Slot slot)
        : _context(context), _model(std::move(model)), _slot(slot) {}

    CharacteristicsType characteristics() const { return CharacteristicsType(_context); }
    const Model& model() const { return _model; }
    Slot slot() const { return _slot; }

    TracedHornerRegister& operator=(const F& coefficient) {
        _model = coefficient;
        _slot = _context->trace.append_constant(_model.error());
        return *this;
    }

    friend TracedHornerRegister operator*(const F& coefficient, const TracedHornerRegister& operand) {
        auto* context = operand._context;
        Model result = coefficient * operand._model;
        const auto sample = context->take(context->scalar_samples);
        const auto slot = context->trace.append_scalar(operand._slot, sample);
        return TracedHornerRegister(context, std::move(result), slot);
    }

    friend TracedHornerRegister operator+(const TracedHornerRegister& left, const TracedHornerRegister& right) {
        auto* context = left._context;
        Model result = left._model + right._model;
        const auto sample = context->take(context->additive_samples);
        const auto slot = context->trace.append_additive(left._slot, right._slot, sample);
        return TracedHornerRegister(context, std::move(result), slot);
    }

    friend TracedHornerRegister operator*(const TracedHornerRegister& left, const TracedHornerRegister& right) {
        auto* context = left._context;
        Model result = left._model * right._model;
        const auto sample = context->take(context->fma_samples);
        const auto slot = context->trace.append_fma(context->zero_slot, left._slot, right._slot, sample);
        return TracedHornerRegister(context, std::move(result), slot);
    }
};

//! \brief Internal evidence for a normalized polynomial evaluation.
//! \details Not yet an owning composition certificate: the input
//! polynomials and the normalized chart must be bound by the caller.
template<class F>
struct TracedHornerEvaluation {
    using NativePrecision = typename F::PrecisionType;
    ValidatedTaylorModel<F> model;
    RemainderTrace<NativePrecision> trace;
    typename RemainderTrace<NativePrecision>::Slot output;
};

//! \brief Evaluate the existing multivariate Horner algorithm once,
//! automatically attaching local evidence to its actual register dependencies.
//! \details This is the polynomial evaluation only, before adding the outer
//! model remainder. Physical domain checks and normalization are separate.
template<class F>
TracedHornerEvaluation<F> evaluate_traced_horner(const ValidatedTaylorModel<F>& outer,
                                                 const Vector<ValidatedTaylorModel<F>>& arguments) {
    using Register = TracedHornerRegister<F>;
    HornerTraceContext<F> context(arguments);
    if (outer.argument_size() != arguments.size() || outer.precision() != context.trace.precision()) {
        throw std::invalid_argument("Traced Horner evaluation requires matching dimensions and precision");
    }
    for (SizeType i = 0u; i != arguments.size(); ++i) {
        if (arguments[i].precision() != context.trace.precision() ||
            arguments[i].argument_size() != context.zero_model.argument_size()) {
            throw std::invalid_argument("Traced Horner evaluation requires homogeneous input models");
        }
    }
    Vector<Register> registers(arguments.size(), Register(&context));
    for (SizeType i = 0u; i != arguments.size(); ++i) {
        registers.set(i, Register(&context, arguments[i], i));
    }
    const Scope<typename F::PrecisionType> scope(&context.diagnostics);
    const auto evaluated = horner_evaluate(outer.expansion(), registers);
    return {evaluated.model(), std::move(context.trace), evaluated.slot()};
}

//! \brief Complete the ordinary polynomial evaluation with the outer remainder.
//! \details Used both by ordinary composition and by a certified radius replay.
//! No second polynomial substitution is performed.
template<class M>
M add_outer_remainder(const M& evaluated, const typename M::ErrorType& outer_error) {
    return evaluated + pm(outer_error);
}

//! \brief Remainder trace of one ordinary physical-to-unit normalization.
template<class PR>
struct NormalizationRemainderTrace {
    RemainderTrace<PR> trace;
    typename RemainderTrace<PR>::Slot output;
};

//! \brief Normalize a previously certified physical component once, retaining
//! the scalar transfers from the existing unscale kernel.
//! \details Singleton axes are structurally zero after physical containment
//! has been established. They must never be treated as arbitrary projections
//! of an uncertified nonconstant or nonzero-radius physical argument.
template<class F>
NormalizationRemainderTrace<typename F::PrecisionType>
    normalize_with_remainder_evidence(ValidatedTaylorModel<F>& model, const IntervalDomainType& axis) {
    using NativePrecision = typename F::PrecisionType;
    RemainderTrace<NativePrecision> trace(model.precision(), 1u);
    if (axis.lower_bound() == axis.upper_bound()) {
        model.unscale(axis);
        const auto output = trace.append_constant(model.error());
        return {std::move(trace), output};
    }
    Diagnostics<NativePrecision> normalization_diagnostics(model.precision());
    std::vector<std::optional<ScalarRemainderEvidence<NativePrecision>>> samples;
    normalization_diagnostics.scalar_remainder_samples = &samples;
    {
        const Scope<NativePrecision> scope(&normalization_diagnostics);
        model.unscale(axis);
    }
    // Finite nondegenerate axes use the existing translation and scaling.
    // Do not guess missing transfers if that numerical path changes.
    typename RemainderTrace<NativePrecision>::Slot output = 0u;
    if (samples.size() == 2u) {
        for (const auto& sample: samples) {
            output = trace.append_scalar(output, sample);
        }
    } else {
        output = trace.append_scalar(output, std::nullopt);
    }
    return {std::move(trace), output};
}

//! \brief Own fixed vector composition operands and their certified remainder traces.
//! \details Scalar and vector compositions use this same implementation.
//! Check the common input chart once, normalize each physical input once,
//! and retain one native Horner trace per output. Replay accepts only radii;
//! a missing certificate in any output prevents returning a partial vector.
template<class F>
class VectorCompositionEvidence {
  public:
    using Model = ValidatedTaylorModel<F>;
    using NativePrecision = typename F::PrecisionType;
    using Radius = FloatError<NativePrecision>;

  private:
    Vector<Model> _outer;
    Vector<Model> _arguments;
    std::optional<BoundingSelection> _bounding;
    SizeType _subdivision_depth;
    std::optional<BoxDomainType> _physical_domain;
    std::vector<NormalizationRemainderTrace<NativePrecision>> _normalization;
    std::vector<TracedHornerEvaluation<F>> _evaluated;
    Vector<Model> _result;

    static void require_supported_outer(const Vector<Model>& outer) {
        if (outer.size() == 0u || outer[0u].argument_size() == 0u) {
            throw std::invalid_argument("Structural empty or zero-arity composition does not require a remainder trace");
        }
        const Model& prototype = outer[0u];
        for (SizeType i = 0u; i != outer.size(); ++i) {
            const Model& component = outer[i];
            if (component.argument_size() != prototype.argument_size() ||
                component.precision() != prototype.precision() ||
                !valid_remainder_radius(component.error(), prototype.precision())) {
                throw std::invalid_argument("Composition evidence requires homogeneous outer models and finite native radii");
            }
        }
    }

    VectorCompositionEvidence(const Vector<Model>& outer, const Vector<Model>& arguments,
                              const std::optional<BoundingSelection>& bounding, SizeType subdivision_depth,
                              const std::optional<BoxDomainType>& physical_domain)
        : _outer(outer), _arguments(arguments), _bounding(bounding),
          _subdivision_depth(subdivision_depth), _physical_domain(physical_domain),
          _result(outer.size(), arguments.zero_element()) {
        require_supported_outer(outer);
        const Model& prototype = outer[0u];
        if (_physical_domain) {
            NormalizedCompositionDetail::check_physical_arguments(prototype, *_physical_domain, arguments,
                                                                  _bounding, _subdivision_depth);
        } else {
            NormalizedCompositionDetail::checked_arguments(prototype, arguments, _bounding, _subdivision_depth);
        }
        auto normalized = arguments;
        if (_physical_domain) {
            _normalization.reserve(arguments.size());
            for (SizeType i = 0u; i != arguments.size(); ++i) {
                Model component = arguments[i];
                _normalization.push_back(normalize_with_remainder_evidence(component, (*_physical_domain)[i]));
                normalized.set(i, component);
            }
        }
        _evaluated.reserve(outer.size());
        for (SizeType i = 0u; i != outer.size(); ++i) {
            _evaluated.push_back(evaluate_traced_horner(outer[i], normalized));
            _result.set(i, add_outer_remainder(_evaluated.back().model, outer[i].error()));
        }
    }

  public:
    //! \brief Capture all output traces after one normalized containment check.
    static VectorCompositionEvidence capture(const Vector<Model>& outer, const Vector<Model>& arguments,
                                             const std::optional<BoundingSelection>& bounding = std::nullopt,
                                             SizeType subdivision_depth = 0u) {
        return VectorCompositionEvidence(outer, arguments, bounding, subdivision_depth, std::nullopt);
    }

    //! \brief Capture one physical normalization shared across all outputs.
    static VectorCompositionEvidence capture_physical(
        const Vector<Model>& outer, const BoxDomainType& domain, const Vector<Model>& arguments,
        const std::optional<BoundingSelection>& bounding = std::nullopt, SizeType subdivision_depth = 0u) {
        return VectorCompositionEvidence(outer, arguments, bounding, subdivision_depth, domain);
    }

    NativePrecision precision() const { return _outer[0u].precision(); }
    const Vector<Model>& result() const { return _result; }

    //! \brief Recheck the common domain and replay all outputs atomically.
    std::optional<Vector<Model>> replay(const std::vector<Radius>& inner_errors,
                                        const std::vector<Radius>& outer_errors) const {
        if (inner_errors.size() != _arguments.size() || outer_errors.size() != _outer.size()) {
            return std::nullopt;
        }
        for (const auto& radius: inner_errors) {
            if (!valid_remainder_radius(radius, precision()))
                return std::nullopt;
        }
        for (const auto& radius: outer_errors) {
            if (!valid_remainder_radius(radius, precision()))
                return std::nullopt;
        }
        auto arguments = _arguments;
        for (SizeType i = 0u; i != arguments.size(); ++i) {
            Model argument = _arguments[i];
            argument.set_error(inner_errors[i]);
            arguments.set(i, argument);
        }
        try {
            if (_physical_domain) {
                NormalizedCompositionDetail::check_physical_arguments(_outer[0u], *_physical_domain, arguments,
                                                                      _bounding, _subdivision_depth);
            } else {
                NormalizedCompositionDetail::checked_arguments(_outer[0u], arguments, _bounding, _subdivision_depth);
            }
        } catch (const std::invalid_argument&) {
            return std::nullopt;
        }
        std::vector<Radius> normalized_errors;
        if (_physical_domain) {
            normalized_errors.reserve(inner_errors.size());
            for (SizeType i = 0u; i != inner_errors.size(); ++i) {
                const auto& normalization = _normalization[i];
                const auto normalized = normalization.trace.replay({inner_errors[i]}, normalization.output);
                if (!normalized)
                    return std::nullopt;
                normalized_errors.push_back(*normalized);
            }
        }
        const auto& inputs = _physical_domain ? normalized_errors : inner_errors;
        Vector<Model> result(_outer.size(), _result.zero_element());
        for (SizeType i = 0u; i != _outer.size(); ++i) {
            const auto& evaluated = _evaluated[i];
            const auto radius = evaluated.trace.replay(inputs, evaluated.output);
            if (!radius)
                return std::nullopt;
            auto model = evaluated.model;
            model.set_error(*radius);
            auto component = add_outer_remainder(model, outer_errors[i]);
            if (!valid_remainder_radius(component.error(), precision()))
                return std::nullopt;
            result.set(i, component);
        }
        return result;
    }
};

//! \brief Scalar convenience interface to the same owning composition evidence.
//! \details No independent scalar capture, normalization or replay algorithm.
template<class F>
class NormalizedCompositionEvidence {
  public:
    using Model = ValidatedTaylorModel<F>;
    using NativePrecision = typename F::PrecisionType;
    using Radius = FloatError<NativePrecision>;

  private:
    VectorCompositionEvidence<F> _evidence;

    explicit NormalizedCompositionEvidence(VectorCompositionEvidence<F> evidence)
        : _evidence(std::move(evidence)) {}

  public:
    static NormalizedCompositionEvidence capture(const Model& outer, const Vector<Model>& arguments,
                                                 const std::optional<BoundingSelection>& bounding = std::nullopt,
                                                 SizeType subdivision_depth = 0u) {
        return NormalizedCompositionEvidence(VectorCompositionEvidence<F>::capture(
            Vector<Model>{outer}, arguments, bounding, subdivision_depth));
    }

    static NormalizedCompositionEvidence capture_physical(
        const Model& outer, const BoxDomainType& domain, const Vector<Model>& arguments,
        const std::optional<BoundingSelection>& bounding = std::nullopt, SizeType subdivision_depth = 0u) {
        return NormalizedCompositionEvidence(VectorCompositionEvidence<F>::capture_physical(
            Vector<Model>{outer}, domain, arguments, bounding, subdivision_depth));
    }

    NativePrecision precision() const { return _evidence.precision(); }
    const Model& result() const { return _evidence.result()[0u]; }

    std::optional<Model> replay(const std::vector<Radius>& inner_errors, const Radius& outer_error) const {
        const auto result = _evidence.replay(inner_errors, {outer_error});
        if (!result)
            return std::nullopt;
        return (*result)[0u];
    }
};

} // namespace TaylorCompositionDetail

template<class P, class F>
TaylorModel<P, F>
    TaylorModel<P, F>::_compose(const TaylorModel<P, F>& x, const Vector<TaylorModel<P, F>>& y) {
    if (x.argument_size() == 0u && y.size() == 0u) {
        // There is no Horner substitution to perform. Lift the constant
        // structurally, preserving its coefficients, error and sweeper.
        const SizeType source_dimension = y.zero_element().argument_size();
        return source_dimension == 0u ? x : embed(0u, x, source_dimension);
    }
    if constexpr (Same<P, ValidatedTag> && ARawFloat<F>) {
        if (auto* diagnostics = TaylorCompositionDetail::collector(x.precision())) {
            for (SizeType i = 0u; i != y.size(); ++i) {
                diagnostics->record_input(y[i].error());
            }
            // In scaled composition these inputs have already been
            // unscaled. Evaluation error excludes the outer scalar
            // remainder and includes the propagated input errors.
            const auto evaluation = horner_evaluate(x.expansion(), y);
            auto result = TaylorCompositionDetail::add_outer_remainder(evaluation, x.error());
            diagnostics->record_composition(x.error(), evaluation.error(), result.error());
            return result;
        }
    }
    return TaylorCompositionDetail::add_outer_remainder(horner_evaluate(x.expansion(), y), x.error());
}

template<class P, class F>
Void TaylorModel<P, F>::unscale(const IntervalDomainType& codom) {
    // Scale tv so that the interval ivl maps into [-1,1]
    // The result is given by  (tv-c)*s where c is the centre
    // and s the reciprocal of the radius of ivl

    // If the radius of ivl is less than a constant, then
    // there are three possible policies. We can either map to zero or to
    // everything, or map a constant to zero and other models to everything.
    // The motivation for mapping to zero is that the domain is
    // restricted to the point and this is
    // The motivation for mapping to everything is that any function on the
    // resulting interval should be independent of the unneeded component
    TaylorModel<P, F>& tm = *this;
    auto ivl = TaylorModelDetail::convert_interval(codom, this->precision());
    ARIADNE_PRECONDITION_MSG(decide(ivl.lower_bound() <= ivl.upper_bound()), "Cannot unscale TaylorModel<P,F> " << tm << " from empty interval " << ivl);

    if (codom.lower_bound() == codom.upper_bound()) {
        tm = 0;
        // Uncomment out line below to make unscaling to a singleton interval undefined
        // tm.clear(); tm.set_error(+inf);
    } else {
        if constexpr (Same<P, ValidatedTag> && ARawFloat<F>) {
            if (is_finite(codom.lower_bound()) && is_finite(codom.upper_bound())) {
                const Dyadic lower(codom.lower_bound());
                const Dyadic upper(codom.upper_bound());
                const Dyadic midpoint = hlf(lower + upper);
                const Dyadic half_width = hlf(upper - lower);
                // Enclose the exact inverse affine map, not an inverse
                // of a radius measured from an approximate midpoint.
                tm -= NumericType(midpoint, this->precision());
                tm *= NumericType(Dyadic(1) / half_width, this->precision());
                return;
            }
        }
        auto c = ivl.centre();
        auto s = rec(ivl.radius());
        tm -= c;
        tm *= s;
    }
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::_compose(const Unscaling& u, const TaylorModel<P, F>& y) {
    TaylorModel<P, F> r = y;
    r.unscale(u.domain());
    return r;
}

/** @brief Cache of successive powers of an argument for model evaluation. */
template<class T>
class Powers {
  public:
    /** @brief Construct a \c Powers from t. */
    explicit Powers(const T& t) {
        _values.push_back(t * 0 + 1);
        _values.push_back(t);
    }
    /** @brief Construct a \c Powers from z, t. */
    explicit Powers(const T& z, const T& t) {
        _values.push_back(z);
        _values.push_back(t);
    }
    /** @brief Return the selected element or component. */
    const T& operator[](SizeType i) const {
        while (_values.size() <= i) {
            _values.push_back(_values[1] * _values.back());
        }
        return _values[i];
    }

  private:
    mutable std::vector<T> _values;
};

/** @brief Cache of successive powers of an argument for model evaluation. */
template<class F>
class Powers<Bounds<F>> {
    typedef Bounds<F> T;

  public:
    /** @brief Construct a \c Powers from t. */
    explicit Powers(const T& t) {
        _values.push_back(T(1, t.precision()));
        _values.push_back(t);
    }
    /** @brief Construct a \c Powers from z, t. */
    explicit Powers(const T& z, const T& t) {
        _values.push_back(z);
        _values.push_back(t);
    }
    /** @brief Return the selected element or component. */
    const T& operator[](SizeType i) const {
        while (_values.size() <= i) {
            if (_values.size() % 2 == 0) {
                _values.push_back(sqr(_values[_values.size() / 2]));
            } else {
                _values.push_back(_values[1] * _values.back());
            }
        }
        return _values[i];
    }

  private:
    mutable std::vector<T> _values;
};

template<class P, class F>
TaylorModel<P, F>
    TaylorModel<P, F>::_partial_evaluate(const TaylorModel<P, F>& x, SizeType k, NumericType c) {
    const SizeType as = x.argument_size();
    ARIADNE_PRECONDITION(k < as);
    if constexpr (Same<P, ValidatedTag>) {
        // The generic substitution also constructs uniformly precise
        // coefficients. Reject incompatible values before creating any
        // coordinate models, rather than relying on a container assertion.
        if (c.precision() != x.precision()) {
            throw std::invalid_argument("Partial evaluation requires the model's working precision.");
        }
        // At an exact unit endpoint the eliminated monomial factor is
        // exactly +/-1. No polynomial products or coordinate models are
        // needed. Use the existing certified coefficient merge and sweeper.
        // Bounds already exposes raw endpoints; Interval uses the existing
        // native-precision endpoint adapter.
        const auto& enclosure = cast_singleton(c);
        const auto& lower = enclosure.lower_raw();
        const auto& upper = enclosure.upper_raw();
        // Establish singleton membership before testing its sign.
        // On the unit domain, a lower endpoint of +1 already implies
        // an upper endpoint of +1; do not test that implication twice.
        if (lower == upper && (lower == 1 || lower == -1)) {
            const bool left = lower == -1;
            TaylorModel<P, F> evaluation(as - 1u, x.sweeper());
            MultiIndex reduced(as - 1u);
            bool finite = true;
            for (auto term = x.begin(); term != x.end(); ++term) {
                CoefficientType coefficient = term->coefficient();
                if constexpr (ARawFloat<F>) {
                    finite = is_finite(coefficient);
                } else {
                    const auto& bounds = cast_singleton(coefficient);
                    finite = is_finite(bounds.lower_raw()) && is_finite(bounds.upper_raw());
                }
                if (!finite) {
                    break;
                }
                const auto index = term->index();
                for (SizeType i = 0u, j = 0u; i != as; ++i) {
                    if (i != k) {
                        reduced[j++] = index[i];
                    }
                }
                const DegreeType power = index[k];
                if (left && power % 2 != 0) {
                    coefficient = -coefficient;
                }
                evaluation._append(reduced, coefficient);
            }
            if (finite) {
                // cleanup sorts the projected indices, adds coincident
                // coefficients with roundoff accounting, and sweeps once.
                // Attach the original uniform remainder exactly once.
                evaluation.cleanup();
                auto result = TaylorCompositionDetail::add_outer_remainder(evaluation, x.error());
                if constexpr (ARawFloat<F>) {
                    if (auto* diagnostics = TaylorCompositionDetail::collector(x.precision())) {
                        // Exact coordinates and the constant have zero
                        // input error. The section requires no FMAs.
                        diagnostics->record_composition(x.error(), evaluation.error(), result.error());
                    }
                }
                return result;
            }
        }
    }
    // Preserve the generic substitution for interior, uncertain or
    // nonfinite inputs at the model's working precision.
    Vector<TaylorModel<P, F>> y(as, TaylorModel<P, F>(as - 1u, x.sweeper()));
    for (SizeType i = 0; i != k; ++i) {
        y[i] = TaylorModel<P, F>::coordinate(as - 1u, i, x.sweeper());
    }
    y[k] = TaylorModel<P, F>::constant(as - 1u, c, x.sweeper());
    for (SizeType i = k + 1; i != as; ++i) {
        y[i] = TaylorModel<P, F>::coordinate(as - 1u, i - 1u, x.sweeper());
    }
    // The supplied value must lie in the unit interval; either the
    // checked normalized entry or the physical caller establishes this.
    return unchecked_compose(x, y);
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::_embed(SizeType as1, const TaylorModel<P, F>& tm2, SizeType as3) {
    // Embedding is a structural operation: inserting zero exponents
    // preserves the ordered coefficients and the error. The expansion
    // constructor calls cleanup(), which would spend a fresh sweeping
    // budget and may enlarge a previously certified range.
    TaylorModel<P, F> result(as1 + tm2.argument_size() + as3, tm2.sweeper());
    result._expansion = embed(as1, tm2.expansion(), as3);
    result._error = tm2.error();
    return result;
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::_split(const TaylorModel<P, F>& tm, SizeType k, SplitPart h) {
    const DegreeType deg = tm.degree();
    const SizeType as = tm.argument_size();
    SweeperType swp = tm.sweeper();

    TaylorModel<P, F> r(tm);

    // Divide all coefficients by 2^a[k]
    // This can be done exactly
    for (typename TaylorModel<P, F>::Iterator iter = r.begin(); iter != r.end(); ++iter) {
        const DegreeType ak = iter->index()[k];
        UniformReference<CoefficientType> c = iter->coefficient();
        c /= Ariadne::exp2(ak);
    }

    if (h == SplitPart::MIDDLE) {
        return r;
    }
    Int tr = (h == SplitPart::UPPER ? +1 : -1);

    // Replace x[k] with x[k]+tr

    // Split variables by degree in x[k]
    Array<TaylorModel<P, F>> ary(deg + 1u, TaylorModel<P, F>(as, swp));
    for (typename TaylorModel<P, F>::ConstIterator iter = r.begin(); iter != r.end(); ++iter) {
        MultiIndex a = iter->index();
        UniformConstReference<CoefficientType> c = iter->coefficient();
        DegreeType ak = a[k];
        a[k] = 0u;
        ary[ak].expansion().append(a, c);
    }

    ErrorType re = r.error();
    r.clear();
    r.set_error(re);

    for (DegreeType i = 0; i <= deg; ++i) {
        for (DegreeType j = i; j <= deg; ++j) {
            Int sf = bin(j, i);
            if (tr == -1 && (j - i) % 2 == 1) {
                sf = -sf;
            }
            r += ary[j] * sf;
            for (typename TaylorModel<P, F>::Iterator iter = ary[j].begin(); iter != ary[j].end(); ++iter) {
                ++iter->index()[k];
            }
        }
    }

    return r;
}

///////////////////////////////////////////////////////////////////////////////

// Banach algebra operations

/** @brief Return the quotient. */
template<class F>
TaylorModel<ValidatedTag, UpperInterval<F>> operator/(const TaylorModel<ValidatedTag, UpperInterval<F>>& x1, const F& x2) {
    return x1 / UpperInterval<F>(x2);
}
/** @brief Divide by the operand in place. */
template<class F>
TaylorModel<ValidatedTag, UpperInterval<F>>& operator/=(TaylorModel<ValidatedTag, UpperInterval<F>>& x1, const F& x2) {
    return x1 /= UpperInterval<F>(x2);
}
/** @brief Return the difference or additive inverse. */
template<class F>
TaylorModel<ValidatedTag, UpperInterval<F>> operator-(TaylorModel<ValidatedTag, UpperInterval<F>> x1, const F& x2) {
    return x1 - UpperInterval<F>(x2);
}

template<class P, class F>
auto TaylorModel<P, F>::average() const -> ValueType {
    return cast_exact(cast_singleton((*this)[MultiIndex::zero(this->argument_size())]));
}

template<class P, class F>
auto TaylorModel<P, F>::radius() const -> NormType {
    return BoundingDetail::model_radius(*this, this->expansion());
}

template<class P, class F>
auto TaylorModel<P, F>::norm() const -> NormType {
    NormType r(0u, this->precision());
    for (ConstIterator iter = this->begin(); iter != this->end(); ++iter) {
        r += mag(iter->coefficient());
    }
    if constexpr (Same<P, ValidatedTag>) {
        r += NormType(UpperBound<RawFloatType>(this->error().raw()));
    } else {
        r += this->error();
    }
    return r;
}

/** @brief Return the norm. */
template<class P, class F>
typename TaylorModel<P, F>::NormType norm(const TaylorModel<P, F>& tm) {
    return tm.norm();
}

template<class P, class F>
Bool TaylorModel<P, F>::_refines(const TaylorModel<P, F>& tm1, const TaylorModel<P, F>& tm2) {
    if constexpr (Same<P, ValidatedTag>) {
        return PolynomialModelRelationsDetail::proves_refines(tm1, tm2);
    } else {
        ARIADNE_PRECONDITION(tm1.argument_size() == tm2.argument_size());
        TaylorModel<P, F> d = tm2;
        d.error() = 0u;
        d -= tm1;
        return d.norm().raw() <= tm2.error().raw();
    }
}

template<class P, class F>
Bool TaylorModel<P, F>::_consistent(const TaylorModel<P, F>& tm1, const TaylorModel<P, F>& tm2) {
    if constexpr (Same<P, ValidatedTag>) {
        return PolynomialModelRelationsDetail::proves_consistent(tm1, tm2);
    } else {
        ARIADNE_PRECONDITION(tm1.argument_size() == tm2.argument_size());
        return true;
    }
}

template<class P, class F>
Bool TaylorModel<P, F>::_inconsistent(const TaylorModel<P, F>& tm1, const TaylorModel<P, F>& tm2) {
    ARIADNE_PRECONDITION(tm1.argument_size() == tm2.argument_size());
    if constexpr (Same<P, ValidatedTag>) {
        PolynomialModelRelationsDetail::check_compatible(tm1, tm2);
        // At the normalized origin only the constant coefficient survives.
        // Its full enclosure, not its midpoint, is needed for a proof of
        // inconsistency. Bounds arithmetic also accounts for endpoint rounding.
        const auto origin_index = MultiIndex::zero(tm1.argument_size());
        const ValidatedNumericType first = ValidatedNumericType(cast_singleton(tm1[origin_index])) + ValidatedNumericType(-tm1.error(), +tm1.error());
        const ValidatedNumericType second = ValidatedNumericType(cast_singleton(tm2[origin_index])) + ValidatedNumericType(-tm2.error(), +tm2.error());
        return inconsistent(first, second);
    } else {
        return (mag(tm1.value() - tm2.value()).raw() > (tm1.error() + tm2.error()).raw());
    }
}

/** @brief Test whether the enclosures cannot represent a common value. */
template<class F>
inline Bool inconsistent(const UpperInterval<F>& x1, const UpperInterval<F>& x2) {
    return definitely(disjoint(x1, x2));
}

template<class P, class F>
TaylorModel<P, F> TaylorModel<P, F>::_refinement(const TaylorModel<P, F>& x, const TaylorModel<P, F>& y) {
    if constexpr (Same<P, ValidatedTag>) {
        return PolynomialModelRelationsDetail::common_refinement(x, y);
    } else {
        throw std::runtime_error("Refinement is unavailable for approximate Taylor models.");
    }
}

///////////////////////////////////////////////////////////////////////////////

// Input/output operators

template<class P, class F>
OutputStream& TaylorModel<P, F>::str(OutputStream& os) const {
    const TaylorModel<P, F>& tm = *this;

    // Set the variable names to be 'parameter' s0,s1,..
    Array<StringType> variable_names(tm.argument_size());
    for (SizeType j = 0; j != tm.argument_size(); ++j) {
        StringStream sstr;
        sstr << 's' << j;
        variable_names[j] = sstr.str();
    }

    // os << "TaylorModel<P,F>";
    os << "TM[" << tm.argument_size() << "](";
    Expansion<MultiIndex, CoefficientType> e = tm.expansion();
    e.sort(GradedIndexLess());
    e._write(os, variable_names);
    return os << "+/-" << tm.error() << ")";
}

template<class P, class F>
OutputStream& TaylorModel<P, F>::repr(OutputStream& os) const {
    return this->str(os);
}

///////////////////////////////////////////////////////////////////////////////

// Vector-valued named constructors

template<class P, class F>
Vector<TaylorModel<P, F>> TaylorModel<P, F>::zeros(SizeType rs, SizeType as, SweeperType swp) {
    Vector<TaylorModel<P, F>> result(rs, TaylorModel<P, F>::zero(as, swp));
    return result;
}

template<class P, class F>
Vector<TaylorModel<P, F>> TaylorModel<P, F>::constants(SizeType as, const Vector<NumericType>& c, SweeperType swp) {
    return PolynomialModelConstructionDetail::generate(c.size(), TaylorModel<P, F>::zero(as, swp),
                                                       [&](SizeType i) { return TaylorModel<P, F>::constant(as, c[i], swp); });
}

template<class P, class F>
Vector<TaylorModel<P, F>> TaylorModel<P, F>::coordinates(SizeType as, SweeperType swp) {
    return PolynomialModelConstructionDetail::generate(as, TaylorModel<P, F>::zero(as, swp),
                                                       [&](SizeType i) { return TaylorModel<P, F>::coordinate(as, i, swp); });
}

template<class P, class F>
Vector<TaylorModel<P, F>> TaylorModel<P, F>::scalings(const BoxDomainType& d, SweeperType swp) {
    return PolynomialModelConstructionDetail::generate(d.size(), TaylorModel<P, F>::zero(d.size(), swp),
                                                       [&](SizeType i) { return TaylorModel<P, F>::scaling(d.size(), i, d[i], swp); });
}

///////////////////////////////////////////////////////////////////////////////

// Jacobian matrices

// Compute the Jacobian over an arbitrary domain
/** @brief Return the matrix of first partial derivatives. */
template<class F>
Matrix<Bounds<F>>
    jacobian(const Vector<TaylorModel<ValidatedTag, F>>& f, const Vector<Bounds<F>>& x) {
    Vector<Differential<Bounds<F>>> dx = Differential<Bounds<F>>::variables(1u, x);
    Vector<Differential<Bounds<F>>> df(f.size(), x.size(), 1u);
    for (SizeType i = 0; i != f.size(); ++i) {
        df[i] = evaluate(f[i].expansion(), dx);
    }
    Matrix<Bounds<F>> J = jacobian(df);
    return J;
}

// Compute the Jacobian over an arbitrary domain
/** @brief Return the matrix of first partial derivatives. */
template<class F>
Matrix<Bounds<F>>
    jacobian(const Vector<TaylorModel<ValidatedTag, F>>& f, const Vector<Bounds<F>>& x, const Array<SizeType>& p) {
    Vector<Differential<Bounds<F>>> dx(x.size(), x.size(), 1u);
    for (SizeType j = 0; j != x.size(); ++j) {
        dx[j] = Differential<Bounds<F>>::constant(p.size(), 1u, x[j]);
    }
    for (SizeType k = 0; k != p.size(); ++k) {
        SizeType j = p[k];
        dx[j] = Differential<Bounds<F>>::variable(p.size(), 1u, x[j], k);
    }
    Vector<Differential<Bounds<F>>> df(f.size());
    for (SizeType i = 0; i != f.size(); ++i) {
        df[i] = evaluate(f[i].expansion(), dx);
    }
    Matrix<Bounds<F>> J = jacobian(df);
    return J;
}

// Compute the Jacobian at the origin
/** @brief Return the Jacobian value at the supplied argument. */
template<class P, class F>
Matrix<F>
    jacobian_value(const Vector<TaylorModel<P, F>>& f) {
    using CoefficientType = typename TaylorModel<P, F>::CoefficientType;
    SizeType rs = f.size();
    SizeType as = f.zero_element().argument_size();
    Matrix<CoefficientType> J(rs, as);
    MultiIndex a(as);
    for (SizeType i = 0; i != rs; ++i) {
        for (SizeType j = 0; j != as; ++j) {
            a[j] = 1;
            const CoefficientType x = f[i][a];
            J[i][j] = x;
            a[j] = 0;
        }
    }
    return J;
}

// Compute the Jacobian at the origin with respect to the variables args.
/** @brief Return the Jacobian value at the supplied argument. */
template<class P, class F>
Matrix<F>
    jacobian_value(const Vector<TaylorModel<P, F>>& f, const Array<SizeType>& p) {
    using CoefficientType = typename TaylorModel<P, F>::CoefficientType;
    const SizeType rs = f.size();
    const SizeType as = f.zero_element().argument_size();
    const SizeType ps = p.size();
    Matrix<CoefficientType> J(rs, ps);
    MultiIndex a(as);
    for (SizeType i = 0; i != rs; ++i) {
        for (SizeType k = 0; k != ps; ++k) {
            SizeType j = p[k];
            a[j] = 1;
            const CoefficientType x = f[i][a];
            J[i][k] = x;
            a[j] = 0;
        }
    }
    return J;
}

// Compute the Jacobian over the unit domain
/** @brief Enclose the Jacobian over the supplied argument set. */
template<class P, class F>
Matrix<typename TaylorModel<P, F>::RangeType>
    jacobian_range(const Vector<TaylorModel<P, F>>& f) {
    using CoefficientType = typename TaylorModel<P, F>::CoefficientType;
    using RangeType = typename TaylorModel<P, F>::RangeType;
    SizeType rs = f.size();
    SizeType as = f.zero_element().argument_size();
    Matrix<RangeType> J(rs, as);
    for (SizeType i = 0; i != rs; ++i) {
        for (typename TaylorModel<P, F>::ConstIterator iter = f[i].begin(); iter != f[i].end(); ++iter) {
            UniformConstReference<MultiIndex> a = iter->index();
            for (SizeType k = 0; k != as; ++k) {
                const Nat c = a[k];
                if (c > 0) {
                    UniformConstReference<CoefficientType> x = iter->coefficient();
                    if (a.degree() == 1) {
                        J[i][k] += x;
                    } else {
                        J[i][k] += RangeType(-1, 1) * x * c;
                    }
                }
            }
        }
    }
    return J;
}

// Compute the Jacobian over the unit domain, with respect to the variables p.
/** @brief Enclose the Jacobian over the supplied argument set. */
template<class P, class F>
Matrix<typename TaylorModel<P, F>::RangeType>
    jacobian_range(const Vector<TaylorModel<P, F>>& f, const Array<SizeType>& p) {
    using CoefficientType = typename TaylorModel<P, F>::CoefficientType;
    using RangeType = typename TaylorModel<P, F>::RangeType;
    SizeType rs = f.size();
    SizeType ps = p.size();
    Matrix<RangeType> J(rs, ps);
    for (SizeType i = 0; i != rs; ++i) {
        for (typename TaylorModel<P, F>::ConstIterator iter = f[i].begin(); iter != f[i].end(); ++iter) {
            UniformConstReference<MultiIndex> a = iter->index();
            for (SizeType k = 0; k != ps; ++k) {
                SizeType j = p[k];
                const Nat c = a[j];
                if (c > 0) {
                    UniformConstReference<CoefficientType> x = iter->coefficient();
                    if (a.degree() == 1) {
                        J[i][k] += x;
                    } else {
                        J[i][k] += RangeType(-1, 1) * x * c;
                    }
                }
            }
        }
    }
    return J;
}

/** @brief Return the value parts of the polynomial coefficients. */
template<class F>
TaylorModel<ValidatedTag, F> value_coefficients(const TaylorModel<ValidatedTag, Bounds<F>>& tm) {
    TaylorModel<ValidatedTag, F> r(tm.argument_size(), tm.sweeper());
    auto& e = r.error();

    for (auto term: tm.expansion()) {
        F c = set_err(term.coefficient(), e);
        r.expansion().append(term.index(), c);
    }
    e += tm.error();
    return r;
}

/** @brief Return the coefficients in their exact representation. */
template<class F>
TaylorModel<ValidatedTag, Bounds<F>> exact_coefficients(const TaylorModel<ValidatedTag, Bounds<F>>& tm) {
    TaylorModel<ValidatedTag, Bounds<F>> r(tm.argument_size(), tm.sweeper());
    auto& e = r.error();

    for (auto term: tm.expansion()) {
        F c = set_err(term.coefficient(), e);
        r.expansion().append(term.index(), c);
    }
    e += tm.error();
    return r;
}

} // namespace Ariadne

