/***************************************************************************
 *            probe_taylor_patch_instantiation.cpp
 *
 *  Copyright 2026 Luca Geretti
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

/** @file tests/probe_taylor_patch_instantiation.cpp
 *  @brief Opt-in construction and native evaluation probes for physical Taylor variants.
 *  @details Each target selects one paradigm, precision and result shape. It is
 *  deliberately not registered as a unit test or built by the default target.
 *  Compilation and linking diagnostics are evidence of the current support,
 *  not an expectation that unsupported variants must remain unsupported.
 */

#include "algebra/polynomial.hpp"
#include "algebra/polynomial.tpl.hpp"
#include "function/taylor_function.hpp"
// The interval specialization is set-valued, not a single-valued function mixin.
#include "function/taylor_multifunction.hpp"

int main() {
    using namespace Ariadne;
#ifdef ARIADNE_PATCH_PROBE_MP
    using F = FloatMP;
    const MultiplePrecision precision(128u);
    const Sweeper<F> properties = ThresholdSweeper<F>(precision, F(Ariadne::exp2(-64), precision));
#else
    using F = FloatDP;
    const auto precision = dp;
    const Sweeper<F> properties = ThresholdSweeper<F>(precision, 1e-8);
#endif
#ifdef ARIADNE_PATCH_PROBE_APPROXIMATE
    using M = ApproximateTaylorModel<F>;
#else
    using M = ValidatedIntervalTaylorModel<F>;
#endif
    using X = typename M::NumericType;
    const BoxDomainType domain{
        { 2, 6},
        {-1, 1}
    };
    const Vector<X> argument{X(5u, precision), X(-0.5_x, precision)};
#ifdef ARIADNE_PATCH_PROBE_VECTOR
    const auto patch = VectorScaledFunctionPatch<M>::identity(domain, properties);
#else
    const auto patch = ScalarScaledFunctionPatch<M>::coordinate(domain, 0u, properties);
#endif
#ifdef ARIADNE_PATCH_PROBE_APPROXIMATE
    static_cast<void>(evaluate(patch, argument));
#else
    using B = FloatBounds<typename M::PrecisionType>;
    const Vector<B> bounds_argument{B(5u, precision), B(-0.5_x, precision)};
    const Vector<B> outside{B(7u, precision), B(0u, precision)};
    const Vector<B> wrong_size{B(5u, precision)};
    const auto native_result = evaluate(patch, argument);
    const auto bounds_result = evaluate(patch, bounds_argument);
    const auto called_result = patch(bounds_argument);
#ifdef ARIADNE_PATCH_PROBE_VECTOR
    const auto jacobian = patch.checked_jacobian(bounds_argument);
    for (SizeType i = 0u; i != 2u; ++i) {
        if (!refines(bounds_argument[i], cast_singleton(native_result[i])) ||
            !refines(bounds_argument[i], cast_singleton(bounds_result[i])) ||
            !refines(bounds_argument[i], cast_singleton(called_result[i]))) {
            return 1;
        }
        for (SizeType j = 0u; j != 2u; ++j) {
            if (!refines(B(i == j ? 1u : 0u, precision), jacobian[i][j])) {
                return 2;
            }
        }
    }
#else
    if (!refines(bounds_argument[0u], cast_singleton(native_result)) ||
        !refines(bounds_argument[0u], cast_singleton(bounds_result)) ||
        !refines(bounds_argument[0u], cast_singleton(called_result))) {
        return 1;
    }
    const auto grad = patch.checked_gradient(bounds_argument);
    if (!refines(B(1u, precision), grad[0u]) || !refines(B(0u, precision), grad[1u])) {
        return 2;
    }
#endif
    for (const auto& invalid : {outside, wrong_size}) {
        try {
            static_cast<void>(evaluate(patch, invalid));
            return 3;
        } catch (const DomainException&) {
            // Expected: native evaluation rejects a point outside the exact domain.
        }
    }
#endif
    return 0;
}
