/***************************************************************************
 *            bernstein_model.cpp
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

#include "function/bernstein_model.hpp"

#include "algebra/algebra_operations.tpl.hpp"

namespace Ariadne {

// Instantiate only the ordinary analytic operations used by these backends.
// The native model arithmetic and the certified normed-series implementation
// are shared; no conversion to a Taylor model is involved.
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Rec, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Sqrt, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Exp, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Log, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Sin, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Cos, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Tan, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Tanh, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Asin, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Acos, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Atan, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Sigmoid, const ValidatedBoundsBernsteinModelDP&);
template ValidatedBoundsBernsteinModelDP NormedAlgebraOperations<ValidatedBoundsBernsteinModelDP>::apply(Softplus, const ValidatedBoundsBernsteinModelDP&);

template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Rec, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Sqrt, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Exp, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Log, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Sin, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Cos, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Tan, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Tanh, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Asin, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Acos, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Atan, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Sigmoid, const ValidatedBoundsBernsteinModelMP&);
template ValidatedBoundsBernsteinModelMP NormedAlgebraOperations<ValidatedBoundsBernsteinModelMP>::apply(Softplus, const ValidatedBoundsBernsteinModelMP&);

template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Rec, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Sqrt, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Exp, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Log, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Sin, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Cos, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Tan, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Tanh, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Asin, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Acos, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Atan, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Sigmoid, const ValidatedIntervalBernsteinModelDP&);
template ValidatedIntervalBernsteinModelDP NormedAlgebraOperations<ValidatedIntervalBernsteinModelDP>::apply(Softplus, const ValidatedIntervalBernsteinModelDP&);

template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Rec, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Sqrt, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Exp, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Log, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Sin, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Cos, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Tan, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Tanh, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Asin, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Acos, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Atan, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Sigmoid, const ValidatedIntervalBernsteinModelMP&);
template ValidatedIntervalBernsteinModelMP NormedAlgebraOperations<ValidatedIntervalBernsteinModelMP>::apply(Softplus, const ValidatedIntervalBernsteinModelMP&);

} // namespace Ariadne
