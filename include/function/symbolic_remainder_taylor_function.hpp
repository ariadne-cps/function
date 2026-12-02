/***************************************************************************
 *            function/symbolic_remainder_taylor_function.hpp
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

/** @file function/symbolic_remainder_taylor_function.hpp
 *  @brief Vector Taylor function enclosures with a correlated symbolic remainder.
 */

#ifndef ARIADNE_SYMBOLIC_REMAINDER_TAYLOR_FUNCTION_HPP
#define ARIADNE_SYMBOLIC_REMAINDER_TAYLOR_FUNCTION_HPP

#include "function/taylor_function.hpp"
#include "geometry/affine_remainder.hpp"

namespace Ariadne {

//! \ingroup FunctionModelSubModule
//! \brief Enclose a vector function on a physical box by a polynomial plus an affine remainder.
//! \details Represents the pointwise inclusion
//! \f$f(s)\in p(s)+\mathcal R,\ s\in D\f$,
//! where p is a vector Taylor function with point coefficients and
//! zero scalar errors, and R is an AffineRemainder in output space.
//! The generator coefficients are shared across outputs at a fixed
//! argument; no constancy or differentiability in s is assumed.
//! Unlike a conventional vector Taylor model, the stored remainder
//! is not replaced by its coordinate hull during linear propagation.
//! All newly generated scalar errors are transferred into R exactly
//! once. No derivative bound on an unknown Taylor remainder is implied.
//! \par Reference
//! X. Chen and S. Sankaranarayanan, Decomposed Reachability Analysis
//! for Nonlinear Systems, RTSS 2016, Section III.
template<class PR>
class SymbolicRemainderTaylorFunction {
  public:
    using Raw = Float<PR>; //!< Point coefficient type.
    using Bounds = FloatBounds<PR>; //!< Validated scalar type.
    using Polynomial = ValidatedVectorMultivariateTaylorFunctionModel<Raw>; //!< Existing scaled vector Taylor patch.
    using Remainder = AffineRemainder<PR>; //!< Correlated output-space enclosure.
    using RangeType = typename Polynomial::RangeType; //!< Coordinate range enclosure.

    //! \brief Construct from a conventional Taylor function and independent extra remainder.
    //! \details Transfer all scalar errors in the supplied function to
    //! the symbolic remainder before setting the stored scalar errors
    //! to zero. The input function and remainder are not modified.
    //! \pre The output dimension and arithmetic precisions agree.
    SymbolicRemainderTaylorFunction(const Polynomial& function, const Remainder& remainder)
        : _polynomial(function), _remainder(remainder) {
        ARIADNE_PRECONDITION(function.result_size() == remainder.dimension());
        ARIADNE_PRECONDITION(function.precision() == remainder.precision());
        _absorb_scalar_errors();
    }

    //! \brief Convert an ordinary vector Taylor function without losing its error enclosure.
    static SymbolicRemainderTaylorFunction from_taylor_function(const Polynomial& function) {
        return SymbolicRemainderTaylorFunction(function, Remainder(function.result_size(), function.precision()));
    }

    //! \brief Physical argument domain; the polynomial uses the existing internal scaling.
    BoxDomainType domain() const { return _polynomial.domain(); }
    //! \brief Number of independent physical arguments.
    SizeType argument_size() const { return _polynomial.argument_size(); }
    //! \brief Number of output coordinates.
    SizeType result_size() const { return _polynomial.result_size(); }
    //! \brief Common working precision.
    PR precision() const { return _polynomial.precision(); }

    //! \brief Read-only polynomial part with zero scalar errors.
    const Polynomial& polynomial_part() const { return _polynomial; }
    //! \brief Read-only correlated output remainder.
    const Remainder& symbolic_remainder() const { return _remainder; }

    //! \brief Convert to a conventional vector Taylor function enclosure.
    //! \details Add the coordinate hull of R as independent interval
    //! constants using validated Taylor arithmetic. Any resulting
    //! coefficient rounding is included by that arithmetic. This
    //! operation does not modify the stored polynomial or remainder.
    Polynomial materialize() const {
        Polynomial result(_polynomial);
        const auto box = _remainder.bounding_box();
        const Raw zero(0u, precision());
        for (SizeType i = 0u; i != result_size(); ++i) {
            const Bounds interval = cast_singleton(box[i]);
            if (interval.lower_raw() != zero || interval.upper_raw() != zero) {
                result.model(i) += interval;
            }
        }
        return result;
    }

    //! \brief Coordinate enclosure of the full function range on its domain.
    //! \details Correlations remain stored in the wrapper.
    RangeType range() const { return materialize().range(); }

    //! \brief Validated coordinate evaluation at physical interval arguments.
    //! \details Domain checking is delegated to the existing Taylor patch.
    Vector<Bounds> evaluate(const Vector<Bounds>& arguments) const {
        ARIADNE_PRECONDITION(arguments.size() == argument_size());
        ARIADNE_PRECONDITION(arguments.zero_element().precision() == precision());
        const Vector<Bounds> polynomial_values = _polynomial(arguments);
        const auto box = _remainder.bounding_box();
        Vector<Bounds> result(polynomial_values);
        for (SizeType i = 0u; i != result_size(); ++i) {
            result[i] = polynomial_values[i] + cast_singleton(box[i]);
        }
        return result;
    }

    //! \brief Enclose the restriction to a physical subdomain.
    //! \details Keep the old symbolic remainder; absorb only the new
    //! scalar errors produced by polynomial rescaling and restriction.
    SymbolicRemainderTaylorFunction restriction(const BoxDomainType& subdomain) const {
        Polynomial restricted(_polynomial);
        restricted.restrict(subdomain);
        return SymbolicRemainderTaylorFunction(restricted, _remainder);
    }

    //! \brief Standard free-function form of physical domain restriction.
    friend SymbolicRemainderTaylorFunction restriction(const SymbolicRemainderTaylorFunction& f,
                                                       const BoxDomainType& subdomain) {
        return f.restriction(subdomain);
    }

    //! \brief Apply an output-space interval matrix, retaining correlations in R.
    //! \details The result encloses L*f(s) for every point matrix L
    //! in the supplied bounds matrix. The polynomial arithmetic may
    //! create new independent scalar errors; these are absorbed once
    //! by the constructor. The previous R is mapped without boxing.
    SymbolicRemainderTaylorFunction linear_image(const Matrix<Bounds>& matrix) const {
        ARIADNE_PRECONDITION(matrix.column_size() == result_size());
        ARIADNE_PRECONDITION(matrix.zero_element().precision() == precision());
        const Remainder mapped_remainder = _remainder.linear_image(matrix);
        Polynomial mapped(matrix.row_size(), domain(), _polynomial.properties());
        for (SizeType i = 0u; i != matrix.row_size(); ++i) {
            for (SizeType j = 0u; j != matrix.column_size(); ++j) {
                mapped.model(i) += _polynomial.model(j) * matrix[i][j];
            }
        }
        return SymbolicRemainderTaylorFunction(mapped, mapped_remainder);
    }

    //! \brief Apply an exact floating-point output-space matrix.
    SymbolicRemainderTaylorFunction linear_image(const Matrix<Raw>& matrix) const {
        ARIADNE_PRECONDITION(matrix.zero_element().precision() == precision());
        Matrix<Bounds> enclosed(matrix.row_size(), matrix.column_size(), Bounds(0u, precision()));
        for (SizeType i = 0u; i != matrix.row_size(); ++i) {
            for (SizeType j = 0u; j != matrix.column_size(); ++j) {
                enclosed[i][j] = Bounds(matrix[i][j]);
            }
        }
        return linear_image(enclosed);
    }

    //! \brief Bound the explicit remainder generator count by sound compression.
    //! \details A zero budget retains only the coordinate residual.
    //! The polynomial is unchanged; the policy is owned by Geometry.
    void reduce_remainder(SizeType max_generators) { _remainder.reduce(max_generators); }

  private:
    Polynomial _polynomial;
    Remainder _remainder;

    //! \brief Transfer scalar error boxes to independent symbolic generators.
    //! \details Copy each radius before resetting the scalar errors.
    //! The radius is already an outward bound at the working precision.
    //! Do not discard errors or add an already transferred error twice.
    void _absorb_scalar_errors() {
        const PR pr = precision();
        const Raw zero(0u, pr);
        Vector<Bounds> local(result_size(), Bounds(0u, pr));
        bool nonzero = false;
        for (SizeType i = 0u; i != result_size(); ++i) {
            const Raw radius = _polynomial.model(i).error().raw();
            ARIADNE_PRECONDITION(is_finite(radius) && radius >= zero && radius.precision() == pr);
            if (radius != zero) {
                local[i] = Bounds(neg(radius), radius);
                nonzero = true;
            }
        }
        if (nonzero) {
            _remainder = _remainder.minkowski_sum(Remainder::from_bounds(local));
            _polynomial.clobber();
        }
    }
};

//! \brief Double-precision vector Taylor function with a symbolic remainder.
using SymbolicRemainderTaylorFunctionDP = SymbolicRemainderTaylorFunction<DoublePrecision>;
//! \brief Multiple-precision vector Taylor function with a symbolic remainder.
using SymbolicRemainderTaylorFunctionMP = SymbolicRemainderTaylorFunction<MultiplePrecision>;

} // namespace Ariadne

#endif // ARIADNE_SYMBOLIC_REMAINDER_TAYLOR_FUNCTION_HPP
