/***************************************************************************
 *            function/taylor_remainder_policy.hpp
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

/** @file function/taylor_remainder_policy.hpp
 *  @brief Static remainder policies for validated vector Taylor functions.
 */

#ifndef ARIADNE_TAYLOR_REMAINDER_POLICY_HPP
#define ARIADNE_TAYLOR_REMAINDER_POLICY_HPP

#include <type_traits>
#include <utility>

#include "function/taylor_function.hpp"
#include "geometry/affine_remainder.hpp"

namespace Ariadne {

namespace TaylorRemainderDetail {
template<class F>
class SymbolicTaylorFunction;
} // namespace TaylorRemainderDetail

//! \brief Select the original independent scalar-error Taylor function.
//! \details The selected type is exactly the historical vector Taylor
//! function, not a wrapper or a derived class. No runtime state is added.
struct IntervalRemainderPolicy {
    template<class F>
    using Function = ValidatedVectorMultivariateTaylorFunctionModel<F>;
};

//! \brief Select correlated symbolic errors with a finite generator budget.
//! \details The policy is independent of the integrator and reconditioner.
//! Its budget counts explicit generator columns, not time steps. A zero
//! budget is a symbolic calculation with axis compression, not the
//! original interval implementation.
struct SymbolicRemainderPolicy {
    explicit SymbolicRemainderPolicy(SizeType budget) : max_generators(budget) {}

    SizeType max_generators; //!< Maximum explicit generator count.

    template<class F>
    using Function = TaylorRemainderDetail::SymbolicTaylorFunction<F>;
};

//! \brief Family of validated vector Taylor functions selected at compile time.
//! \details The default is identical to
//! ValidatedVectorMultivariateTaylorFunctionModel<F>. The historical alias
//! remains unchanged to preserve template argument deduction and bindings.
//! Selecting a policy does not introduce a runtime branch into the
//! existing interval arithmetic.
template<class F, class RemainderPolicy = IntervalRemainderPolicy>
using ValidatedVectorTaylorFunction = typename RemainderPolicy::template Function<F>;

namespace TaylorRemainderDetail {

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
template<class F>
class SymbolicTaylorFunction {
  public:
    using Raw = F; //!< Point coefficient type.
    using PR = typename Raw::PrecisionType; //!< Working precision type.
    static_assert(std::is_same_v<Raw, Float<PR>>, "Symbolic remainder requires point floating coefficients");
    using Bounds = FloatBounds<PR>; //!< Validated scalar type.
    using Polynomial = ValidatedVectorMultivariateTaylorFunctionModel<Raw>; //!< Existing scaled vector Taylor patch.
    using Remainder = AffineRemainder<PR>; //!< Correlated output-space enclosure.
    using RangeType = typename Polynomial::RangeType; //!< Coordinate range enclosure.

    //! \brief Construct from a conventional Taylor function and independent extra remainder.
    //! \details Transfer all scalar errors in the supplied function to
    //! the symbolic remainder before setting the stored scalar errors
    //! to zero. The input function and remainder are not modified.
    //! \pre The output dimension and arithmetic precisions agree.
    SymbolicTaylorFunction(Polynomial function, Remainder remainder, SymbolicRemainderPolicy policy)
        : _polynomial(std::move(function)), _remainder(std::move(remainder)), _policy(policy) {
        ARIADNE_PRECONDITION(_polynomial.result_size() == _remainder.dimension());
        ARIADNE_PRECONDITION(_polynomial.precision() == _remainder.precision());
        _absorb_scalar_errors();
        _remainder.reduce(_policy.max_generators);
    }

    //! \brief Convert an ordinary vector Taylor function without losing its error enclosure.
    static SymbolicTaylorFunction from_taylor_function(Polynomial function, SymbolicRemainderPolicy policy) {
        Remainder remainder(function.result_size(), function.precision());
        return SymbolicTaylorFunction(std::move(function), std::move(remainder), policy);
    }

    //! \brief Create the identity on the physical domain using the existing factory.
    static SymbolicTaylorFunction identity(const BoxDomainType& domain,
                                          typename Polynomial::PropertiesType properties,
                                          SymbolicRemainderPolicy policy) {
        return from_taylor_function(Polynomial::identity(domain, properties), policy);
    }

    //! \brief Create a constant enclosure using the existing Taylor arithmetic.
    static SymbolicTaylorFunction constant(const BoxDomainType& domain,
                                          const Vector<Bounds>& values,
                                          typename Polynomial::PropertiesType properties,
                                          SymbolicRemainderPolicy policy) {
        return from_taylor_function(Polynomial::constant(domain, values, properties), policy);
    }

    //! \brief Physical argument domain; the polynomial uses the existing internal scaling.
    BoxDomainType domain() const { return _polynomial.domain(); }
    //! \brief Number of independent physical arguments.
    SizeType argument_size() const { return _polynomial.argument_size(); }
    //! \brief Number of output coordinates.
    SizeType result_size() const { return _polynomial.result_size(); }
    //! \brief Common working precision.
    PR precision() const { return _polynomial.precision(); }
    //! \brief Existing scalar Taylor accuracy control (including the sweeper).
    typename Polynomial::PropertiesType properties() const { return _polynomial.properties(); }
    //! \brief Configured symbolic remainder policy.
    SymbolicRemainderPolicy remainder_policy() const { return _policy; }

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

    //! \brief Same call syntax as the conventional vector Taylor function.
    Vector<Bounds> operator()(const Vector<Bounds>& arguments) const {
        return evaluate(arguments);
    }

    //! \brief Enclose the restriction to a physical subdomain.
    //! \details Keep the old symbolic remainder; absorb only the new
    //! scalar errors produced by polynomial rescaling and restriction.
    SymbolicTaylorFunction restriction(const BoxDomainType& subdomain) const {
        Polynomial restricted(_polynomial);
        restricted.restrict(subdomain);
        return SymbolicTaylorFunction(std::move(restricted), _remainder, _policy);
    }

    //! \brief Standard free-function form of physical domain restriction.
    friend SymbolicTaylorFunction restriction(const SymbolicTaylorFunction& f,
                                                       const BoxDomainType& subdomain) {
        return f.restriction(subdomain);
    }

    //! \brief Apply an output-space interval matrix, retaining correlations in R.
    //! \details The result encloses L*f(s) for every point matrix L
    //! in the supplied bounds matrix. The polynomial arithmetic may
    //! create new independent scalar errors; these are absorbed once
    //! by the constructor. The previous R is mapped without boxing.
    SymbolicTaylorFunction linear_image(const Matrix<Bounds>& matrix) const {
        ARIADNE_PRECONDITION(matrix.column_size() == result_size());
        ARIADNE_PRECONDITION(matrix.zero_element().precision() == precision());
        // Use the same matrix/Taylor multiplication as the interval policy.
        return SymbolicTaylorFunction(matrix * _polynomial, _remainder.linear_image(matrix), _policy);
    }

    //! \brief Apply an exact floating-point output-space matrix.
    SymbolicTaylorFunction linear_image(const Matrix<Raw>& matrix) const {
        ARIADNE_PRECONDITION(matrix.zero_element().precision() == precision());
        Matrix<Bounds> enclosed(matrix.row_size(), matrix.column_size(), Bounds(0u, precision()));
        for (SizeType i = 0u; i != matrix.row_size(); ++i) {
            for (SizeType j = 0u; j != matrix.column_size(); ++j) {
                enclosed[i][j] = Bounds(matrix[i][j]);
            }
        }
        return linear_image(enclosed);
    }

    //! \brief Same matrix multiplication syntax as the conventional Taylor patch.
    friend SymbolicTaylorFunction operator*(const Matrix<Bounds>& matrix, const SymbolicTaylorFunction& f) {
        return f.linear_image(matrix);
    }

    //! \brief Fix a physical argument; use the existing polynomial partial evaluation.
    friend SymbolicTaylorFunction partial_evaluate(const SymbolicTaylorFunction& f,
                                                   SizeType argument, const Bounds& value) {
        return SymbolicTaylorFunction(partial_evaluate(f._polynomial, argument, value),
                                      f._remainder, f._policy);
    }

    //! \brief Split the physical domain, preserving the old remainder on both halves.
    friend Pair<SymbolicTaylorFunction, SymbolicTaylorFunction> split(const SymbolicTaylorFunction& f,
                                                                       SizeType argument) {
        auto parts = split(f._polynomial, argument);
        return make_pair(SymbolicTaylorFunction(std::move(parts.first), f._remainder, f._policy),
                         SymbolicTaylorFunction(std::move(parts.second), f._remainder, f._policy));
    }

    //! \brief Enclose the sum using the existing polynomial addition.
    //! \details The remainder coefficients of the two operands are treated as
    //! independent. The smaller budget is retained to respect both policies.
    friend SymbolicTaylorFunction operator+(const SymbolicTaylorFunction& a, const SymbolicTaylorFunction& b) {
        ARIADNE_PRECONDITION(a.domain() == b.domain());
        ARIADNE_PRECONDITION(a.result_size() == b.result_size() && a.precision() == b.precision());
        const auto budget = a._policy.max_generators < b._policy.max_generators
                                ? a._policy.max_generators : b._policy.max_generators;
        return SymbolicTaylorFunction(a._polynomial + b._polynomial,
                                      a._remainder.minkowski_sum(b._remainder), SymbolicRemainderPolicy(budget));
    }

    //! \brief Change the budget and soundly compress the current remainder.
    //! \details The polynomial is unchanged. The Geometry reduction is
    //! applied to every new symbolic result as well as this explicit update.
    void reduce_remainder(SizeType max_generators) {
        _remainder.reduce(max_generators);
        _policy.max_generators = max_generators;
    }

  private:
    Polynomial _polynomial;
    Remainder _remainder;
    SymbolicRemainderPolicy _policy;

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

} // namespace TaylorRemainderDetail

//! \brief Select the interval policy at a construction boundary.
//! \details Returns the original type by value. Ordinary interval
//! code does not need to call this function at all.
template<class F>
ValidatedVectorTaylorFunction<F, IntervalRemainderPolicy>
make_taylor_function_with_remainder(ValidatedVectorMultivariateTaylorFunctionModel<F> function,
                                   IntervalRemainderPolicy) {
    return function;
}

//! \brief Select symbolic tracking at a construction boundary.
//! \details Reuse the supplied Taylor patch; transfer its scalar
//! errors into correlated storage and enforce the configured budget.
template<class F>
ValidatedVectorTaylorFunction<F, SymbolicRemainderPolicy>
make_taylor_function_with_remainder(ValidatedVectorMultivariateTaylorFunctionModel<F> function,
                                   SymbolicRemainderPolicy policy) {
    return ValidatedVectorTaylorFunction<F, SymbolicRemainderPolicy>::from_taylor_function(std::move(function), policy);
}

} // namespace Ariadne

#endif // ARIADNE_TAYLOR_REMAINDER_POLICY_HPP
