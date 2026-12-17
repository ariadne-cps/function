/***************************************************************************
 *            function/taylor_series.hpp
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

/*! @file function/taylor_series.hpp
 *  \brief ApproximateTag power series in one variable on a is_bounded domain with a dense
 *  representation as a floating-point polynomial plus an error bound.
 */

#ifndef ARIADNE_TAYLOR_SERIES_HPP
#define ARIADNE_TAYLOR_SERIES_HPP

#include <vector>

#include "algebra/series.hpp"
#include "function/domain.hpp"
#include "numeric/numeric.hpp"
#include "utility/container.hpp"

namespace Ariadne {

class AnalyticFunction;

// A univariate Taylor function for computing power series expansions
// The difference between this and the Series class is that a TaylorSeries
// uses floating-point coefficients and an interval remainder, and is only
// valid on a subdomain, while a Series class uses arbitrary coefficients
// and is valid within the entire radius of convergence
template<class X>
class TaylorSeries;

/** @brief Univariate series with a bounded truncation degree. */
template<>
class TaylorSeries<FloatDPBounds> {
    IntervalDomainType _domain;
    Array<FloatDP> _expansion;
    FloatDPError _error;

  public:
    /** @brief Construct a \c TaylorSeries from dom, deg. */
    TaylorSeries(const IntervalDomainType& dom, DegreeType deg) : _domain(dom), _expansion(deg + 1u, FloatDP(dp)), _error(0u, dp) {}

    /** @brief Construct a \c TaylorSeries from domain, centre, degree, function. */
    TaylorSeries(const IntervalDomainType& domain, const FloatDP& centre, DegreeType degree,
                 const AnalyticFunction& function);

    /** @brief Construct a \c TaylorSeries from unary_operator, domain, centre, degree. */
    template<class OP>
    TaylorSeries(OP unary_operator, const IntervalDomainType& domain, const FloatDP& centre, DegreeType degree);

    /** @brief Return the polynomial or expansion degree. */
    DegreeType degree() const { return static_cast<DegreeType>(_expansion.size() - 1u); }
    /** @brief Return the selected element or component. */
    const FloatDP& operator[](DegreeType i) const { return _expansion[i]; }
    /** @brief Return the coefficient expansion. */
    Array<FloatDP> expansion() const { return _expansion; }
    /** @brief Return the error bound. */
    FloatDPError error() const { return _error; }
    /** @brief Remove terms according to the configured sweeping policy. */
    Void sweep(FloatDP threshold);

    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream&, const TaylorSeries<FloatDPBounds>&);
};

template<class OP>
inline TaylorSeries<FloatDPBounds>::TaylorSeries(OP unary_operator, const IntervalDomainType& domain, const FloatDP& centre, DegreeType degree)
    : _domain(domain), _expansion(degree + 1u, FloatDP(dp)), _error(0u, dp) {
    Series<FloatDPBounds> centre_series = Series<FloatDPBounds>(unary_operator, FloatDPBounds(centre));
    Series<FloatDPBounds> range_series = Series<FloatDPBounds>(unary_operator, FloatDPBounds(cast_singleton(domain)));
    for (DegreeType i = 0; i != degree; ++i) {
        this->_expansion[i] = centre_series[i].value();
        this->_error += mag(centre_series[i] - this->_expansion[i]);
    }
    DegreeType d = degree;
    this->_expansion[d] = range_series[d].value();
    this->_error += mag(range_series[d] - this->_expansion[d]);
}

inline Void TaylorSeries<FloatDPBounds>::sweep(FloatDP threshold) {
    for (DegreeType i = 0; i <= degree(); ++i) {
        if (definitely(mag(_expansion[i]) <= threshold)) {
            _error += mag(_expansion[i]);
            _expansion[i] = 0;
        }
    }
}

/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const TaylorSeries<FloatDPBounds>& ts) {
    return os << "TS(" << ts._expansion << "+/-" << ts._error << ")";
}

//! \brief Stateless operators with audited globally smooth real Taylor recurrences.
//! \details Extend only after checking the Algebra recurrence and the domain
//! regularity requirements. In particular, singular operators need additional
//! domain validation; a callable Series constructor alone is not sufficient.
template<class OP>
concept CertifiedTaylorSeriesOperator = Same<OP, Tanh> || Same<OP, Atan>
    || Same<OP, Exp> || Same<OP, Sin> || Same<OP, Cos> || Same<OP, Sqr>;

//! \brief Certified univariate Taylor series in powers of x-centre.
//! \details Each stored coefficient encloses the exact Taylor coefficient;
//! the independent symmetric remainder bounds only the truncation error.
//! This additive API does not change TaylorSeries or TaylorModel behaviour.
template<class PR>
class ValidatedTaylorSeries {
  public:
    using Raw = RawFloat<PR>;
    using Coefficient = FloatBounds<PR>;
    using ErrorType = Error<Raw>;

  private:
    Coefficient _domain;
    Raw _centre;
    std::vector<Coefficient> _coefficients;
    ErrorType _error;

    //! \brief Bound |f^(order)/order!| on a covering binary partition.
    //! \details Every leaf is a closed interval; a rounded midpoint that
    //! cannot split the interval leaves the entire interval covered.
    template<CertifiedTaylorSeriesOperator OP>
    static Raw _derivative_bound(OP op, const Coefficient& domain, DegreeType order, SizeType depth) {
        if (depth != 0u && domain.lower_raw() < domain.upper_raw()) {
            const Raw midpoint = domain.value();
            if (domain.lower_raw() < midpoint && midpoint < domain.upper_raw()) {
                const Raw left = _derivative_bound(op, Coefficient(domain.lower_raw(), midpoint), order, depth - 1u);
                const Raw right = _derivative_bound(op, Coefficient(midpoint, domain.upper_raw()), order, depth - 1u);
                return max(left, right);
            }
        }
        // Interval evaluation of the audited Algebra recurrence encloses
        // the normalized derivative at every possible centre in this leaf.
        const Series<Coefficient> series{op, domain};
        const Coefficient derivative = series[order];
        ARIADNE_PRECONDITION(is_finite(derivative.lower_raw()) && is_finite(derivative.upper_raw()));
        ARIADNE_PRECONDITION(derivative.lower_raw() <= derivative.upper_raw());
        return mag(derivative).raw();
    }

  public:
    //! \brief Construct a Taylor polynomial and certified Lagrange remainder.
    //! \param op Stateless elementary operator with an audited recurrence.
    //! \param domain Finite ordered input interval at the working precision.
    //! \param centre Exact expansion point in domain, at the same precision.
    //! \param degree Degree of the Taylor polynomial (0 through 32).
    //! \param certificate_depth Binary partition depth (0 through 8).
    //! \details At most 2^certificate_depth leaf derivative enclosures are
    //! evaluated. The partition tightens the derivative bound, not the
    //! polynomial representation. Reject nonfinite radii/certificates.
    template<CertifiedTaylorSeriesOperator OP>
    ValidatedTaylorSeries(OP op, const Coefficient& domain, const Raw& centre,
                          DegreeType degree, SizeType certificate_depth = 4u)
        : _domain(domain), _centre(centre), _error(0u, domain.precision()) {
        ARIADNE_PRECONDITION(is_finite(domain.lower_raw()) && is_finite(domain.upper_raw()));
        ARIADNE_PRECONDITION(is_finite(centre) && centre.precision() == domain.precision());
        ARIADNE_PRECONDITION(domain.lower_raw() <= centre && centre <= domain.upper_raw());
        ARIADNE_PRECONDITION(degree <= 32u && certificate_depth <= 8u);
        const Series<Coefficient> series{op, Coefficient(centre)};
        _coefficients.reserve(static_cast<SizeType>(degree) + 1u);
        for (DegreeType k = 0u; k <= degree; ++k) {
            const Coefficient coefficient = series[k];
            ARIADNE_PRECONDITION(is_finite(coefficient.lower_raw()) && is_finite(coefficient.upper_raw()));
            ARIADNE_PRECONDITION(coefficient.lower_raw() <= coefficient.upper_raw());
            _coefficients.push_back(coefficient);
        }
        const Raw radius = mag(domain - Coefficient(centre)).raw();
        ARIADNE_PRECONDITION(is_finite(radius));
        if (radius == 0) {
            return;
        }
        const DegreeType order = degree + 1u;
        const Raw derivative_bound = _derivative_bound(op, domain, order, certificate_depth);
        ARIADNE_PRECONDITION(is_finite(derivative_bound));
        const Coefficient remainder = Coefficient(derivative_bound) * pow(Coefficient(radius), Nat(order));
        ARIADNE_PRECONDITION(is_finite(remainder.upper_raw()));
        _error = ErrorType(remainder.upper_raw());
    }

    //! \brief Return the domain of the uniform certificate.
    const Coefficient& domain() const { return _domain; }
    //! \brief Return the exact centre of the power basis.
    const Raw& centre() const { return _centre; }
    //! \brief Return the requested polynomial degree.
    DegreeType degree() const { return static_cast<DegreeType>(_coefficients.size() - 1u); }
    //! \brief Return the interval coefficients in ascending order.
    const std::vector<Coefficient>& coefficients() const { return _coefficients; }
    //! \brief Return the uniform truncation error, excluding coefficient widths.
    const ErrorType& error() const { return _error; }

    //! \brief Enclose the represented function on any interval contained in the certified domain.
    //! \details Horner arithmetic includes coefficient uncertainty; add
    //! the uniform truncation remainder exactly once.
    Coefficient evaluate(const Coefficient& argument) const {
        ARIADNE_PRECONDITION(_domain.lower_raw() <= argument.lower_raw()
                             && argument.lower_raw() <= argument.upper_raw()
                             && argument.upper_raw() <= _domain.upper_raw());
        ARIADNE_PRECONDITION(argument.precision() == _domain.precision());
        const Coefficient displacement = argument - Coefficient(_centre);
        Coefficient result = _coefficients.back();
        for (SizeType k = _coefficients.size() - 1u; k != 0u; --k) {
            result = result * displacement + _coefficients[k - 1u];
        }
        return result + Coefficient(-_error.raw(), _error.raw());
    }
};

//! \brief Construct a certified Taylor series with the precision deduced from its domain.
//! \details The operator selects coefficient generation, not the result type.
template<CertifiedTaylorSeriesOperator OP, class F>
auto validated_taylor_approximation(OP op, const Bounds<F>& domain, const F& centre,
                                   DegreeType degree, SizeType certificate_depth = 4u)
    -> ValidatedTaylorSeries<typename F::PrecisionType> {
    return ValidatedTaylorSeries<typename F::PrecisionType>(op, domain, centre, degree, certificate_depth);
}

} // namespace Ariadne

#endif // ARIADNE_TAYLOR_SERIES_HPP
