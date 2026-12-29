/***************************************************************************
 *            function/polynomial_model_algebra.hpp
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

/** @file function/polynomial_model_algebra.hpp
 *  @brief Shared operator-tag forwarding for validated polynomial models.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_ALGEBRA_HPP
#define ARIADNE_POLYNOMIAL_MODEL_ALGEBRA_HPP

#include "algebra/operations.hpp"

namespace Ariadne {

//! \brief Operator-tag adapter for the native model; no independent numerical algorithms.
//! \details Ordinary smooth operations are inherited from the same
//! NormedAlgebraOperations used by the model's free functions.
template<class M>
struct PolynomialModelAlgebraOperations : NormedAlgebraOperations<M> {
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

} // namespace Ariadne

#endif // ARIADNE_POLYNOMIAL_MODEL_ALGEBRA_HPP
