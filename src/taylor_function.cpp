/***************************************************************************
 *            taylor_function.cpp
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

#include "function/taylor_function.hpp"

#include <iomanip>
#include <iostream>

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
#include "function_mixin.tpl.hpp"
#include "numeric/numeric.hpp"
#include "scaled_function_patch.tpl.hpp"
#include "scaled_function_patch_instantiation.hpp"
#include "taylor_model.tpl.hpp"
#include "utility/exceptions.hpp"
#include "utility/macros.hpp"

#define VOLATILE ;

namespace Ariadne {

ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS(ValidatedTaylorModelDP)
template class ScaledFunctionPatchFactory<ValidatedTaylorModelDP>;

ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS(ValidatedBoundsTaylorModelDP)
template class ScaledFunctionPatchFactory<ValidatedBoundsTaylorModelDP>;

ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS(ValidatedTaylorModelMP)
template class ScaledFunctionPatchFactory<ValidatedTaylorModelMP>;

ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS(ValidatedBoundsTaylorModelMP)
template class ScaledFunctionPatchFactory<ValidatedBoundsTaylorModelMP>;

#undef ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS
#undef ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL
#undef ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL

FunctionModelFactoryInterface<ValidatedTag, DoublePrecision>* make_taylor_function_factory(const Sweeper<FloatDP>& sweeper) {
    return new TaylorFunctionFactory(sweeper);
}
FunctionModelFactoryInterface<ValidatedTag, DoublePrecision>* make_taylor_function_factory() {
    return make_taylor_function_factory(Sweeper<FloatDP>());
}
FunctionPatchFactoryInterface<ValidatedTag>* make_taylor_function_patch_factory(const Sweeper<FloatDP>& sweeper) {
    return new TaylorFunctionFactory(sweeper);
}
FunctionPatchFactoryInterface<ValidatedTag>* make_taylor_function_patch_factory(const Sweeper<FloatMP>& sweeper) {
    return new ScaledFunctionPatchFactory<ValidatedTaylorModelMP>(sweeper);
}
FunctionPatchFactoryInterface<ValidatedTag>* make_taylor_function_patch_factory() {
    return make_taylor_function_patch_factory(Sweeper<FloatDP>());
}

} // namespace Ariadne
