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

#include "algebra/polynomial.tpl.hpp"
#include "function/taylor_function.hpp"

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
    static_cast<void>(evaluate(patch, argument));
    return 0;
}
