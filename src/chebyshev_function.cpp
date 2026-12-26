/***************************************************************************
 *            chebyshev_function.cpp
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

#include "algebra/algebra.hpp"
#include "algebra/differential.hpp"
#include "algebra/evaluate.hpp"
#include "algebra/matrix.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/vector.hpp"
#include "function/function.hpp"
#include "function/function_mixin.hpp"
#include "function/function_patch.hpp"
#include "function/functional.hpp"
#include "function/scaled_function_patch.hpp"
#include "function/taylor_model.hpp"
#include "function/function_mixin.tpl.hpp"
#include "numeric/numeric.hpp"
#include "function/scaled_function_patch.tpl.hpp"
#include "function/taylor_model.tpl.hpp"
#include "scaled_function_patch_instantiation.hpp"

namespace Ariadne {

// Supply the same 23 scalar and 23 vector virtual call definitions as
// the existing Taylor patch instantiations. No separate evaluation kernel.
ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS(ValidatedBoundsChebyshevModelDP)
ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS(ValidatedBoundsChebyshevModelMP)
ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS(ValidatedIntervalChebyshevModelDP)
ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS(ValidatedIntervalChebyshevModelMP)

#undef ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS
#undef ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL
#undef ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL

} // namespace Ariadne
