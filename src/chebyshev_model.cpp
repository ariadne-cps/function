/***************************************************************************
 *            chebyshev_model.cpp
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

#include "function/chebyshev_model.hpp"

#include "algebra/algebra_operations.tpl.hpp"

namespace Ariadne {

// Instantiate only the ordinary analytic operations used by these backends.
// The native model arithmetic and the certified normed-series implementation
// are shared; no conversion to a Taylor model is involved.
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Rec, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Sqrt, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Exp, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Log, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Sin, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Cos, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Tan, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Tanh, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Asin, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Acos, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Atan, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Sigmoid, const ValidatedBoundsChebyshevModelDP&);
template ValidatedBoundsChebyshevModelDP NormedAlgebraOperations<ValidatedBoundsChebyshevModelDP>::apply(Softplus, const ValidatedBoundsChebyshevModelDP&);

template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Rec, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Sqrt, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Exp, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Log, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Sin, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Cos, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Tan, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Tanh, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Asin, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Acos, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Atan, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Sigmoid, const ValidatedBoundsChebyshevModelMP&);
template ValidatedBoundsChebyshevModelMP NormedAlgebraOperations<ValidatedBoundsChebyshevModelMP>::apply(Softplus, const ValidatedBoundsChebyshevModelMP&);

template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Rec, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Sqrt, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Exp, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Log, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Sin, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Cos, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Tan, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Tanh, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Asin, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Acos, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Atan, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Sigmoid, const ValidatedIntervalChebyshevModelDP&);
template ValidatedIntervalChebyshevModelDP NormedAlgebraOperations<ValidatedIntervalChebyshevModelDP>::apply(Softplus, const ValidatedIntervalChebyshevModelDP&);

template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Rec, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Sqrt, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Exp, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Log, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Sin, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Cos, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Tan, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Tanh, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Asin, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Acos, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Atan, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Sigmoid, const ValidatedIntervalChebyshevModelMP&);
template ValidatedIntervalChebyshevModelMP NormedAlgebraOperations<ValidatedIntervalChebyshevModelMP>::apply(Softplus, const ValidatedIntervalChebyshevModelMP&);

} // namespace Ariadne
