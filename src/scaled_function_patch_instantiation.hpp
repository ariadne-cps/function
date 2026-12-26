/***************************************************************************
 *            scaled_function_patch_instantiation.hpp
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

// Private shared explicit-instantiation list for the validated patch ABI.
// Include in a translation unit with the FunctionMixin template definitions.
#ifndef ARIADNE_SCALED_FUNCTION_PATCH_INSTANTIATION_HPP
#define ARIADNE_SCALED_FUNCTION_PATCH_INSTANTIATION_HPP

// FunctionMixin::_call is defined out-of-line. Instantiate only those virtual
// members required by the exported patch vtables. Instantiating the whole class
// also materializes unrelated virtuals and triggers premature instantiation.
#define ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(F, ...)                                                               \
    template auto FunctionMixin<                                                                                             \
        F, ValidatedTag, RealScalar(RealVector),                                                                             \
        ScalarFunctionModelInterface<ValidatedTag, RealVector, typename F::PrecisionType, typename F::ErrorPrecisionType>>:: \
        _call(Vector<__VA_ARGS__> const&) const -> Scalar<__VA_ARGS__>;
#define ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(F, ...)                                                               \
    template auto FunctionMixin<                                                                                             \
        F, ValidatedTag, RealVector(RealVector),                                                                             \
        VectorFunctionModelInterface<ValidatedTag, RealVector, typename F::PrecisionType, typename F::ErrorPrecisionType>>:: \
        _call(Vector<__VA_ARGS__> const&) const -> Vector<__VA_ARGS__>;

#define ARIADNE_INSTANTIATE_VALIDATED_FUNCTION_MIXIN_CALLS(M)                                                                     \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, ApproximateNumber)                                     \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, FloatDPApproximation)                                  \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, FloatMPApproximation)                                  \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, Differential<FloatDPApproximation>)                    \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, Differential<FloatMPApproximation>)                    \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, TaylorModel<ApproximateTag, FloatDP>)                  \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, TaylorModel<ApproximateTag, FloatMP>)                  \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, Formula<ApproximateNumber>)                            \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, ElementaryAlgebra<ApproximateNumber>)                  \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, ValidatedNumber)                                       \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, FloatDPBounds)                                         \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, FloatMPBounds)                                         \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, Differential<FloatDPBounds>)                           \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, Differential<FloatMPBounds>)                           \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatDP>)                    \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatMP>)                    \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatDPBounds>)              \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatMPBounds>)              \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatDPUpperInterval>)       \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatMPUpperInterval>)       \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, Formula<ValidatedNumber>)                              \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, ElementaryAlgebra<ValidatedNumber>)                    \
    ARIADNE_INSTANTIATE_SCALAR_FUNCTION_MIXIN_CALL(ScaledFunctionPatch<M>, ValidatedScalarMultivariateFunction)                   \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, ApproximateNumber)                               \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, FloatDPApproximation)                            \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, FloatMPApproximation)                            \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, Differential<FloatDPApproximation>)              \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, Differential<FloatMPApproximation>)              \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, TaylorModel<ApproximateTag, FloatDP>)            \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, TaylorModel<ApproximateTag, FloatMP>)            \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, Formula<ApproximateNumber>)                      \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, ElementaryAlgebra<ApproximateNumber>)            \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, ValidatedNumber)                                 \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, FloatDPBounds)                                   \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, FloatMPBounds)                                   \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, Differential<FloatDPBounds>)                     \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, Differential<FloatMPBounds>)                     \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatDP>)              \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatMP>)              \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatDPBounds>)        \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatMPBounds>)        \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatDPUpperInterval>) \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, TaylorModel<ValidatedTag, FloatMPUpperInterval>) \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, Formula<ValidatedNumber>)                        \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, ElementaryAlgebra<ValidatedNumber>)              \
    ARIADNE_INSTANTIATE_VECTOR_FUNCTION_MIXIN_CALL(VectorScaledFunctionPatch<M>, ValidatedScalarMultivariateFunction)

#endif // ARIADNE_SCALED_FUNCTION_PATCH_INSTANTIATION_HPP
