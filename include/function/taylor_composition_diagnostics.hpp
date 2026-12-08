/***************************************************************************
 *            function/taylor_composition_diagnostics.hpp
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

/** @file function/taylor_composition_diagnostics.hpp
 *  @brief Opt-in Taylor composition error telemetry.
 */
#ifndef ARIADNE_TAYLOR_COMPOSITION_DIAGNOSTICS_HPP
#define ARIADNE_TAYLOR_COMPOSITION_DIAGNOSTICS_HPP

#include <cstddef>
#include <utility>
#include <vector>

#include "numeric/float_error.hpp"

namespace Ariadne::TaylorCompositionDetail {

//! \brief Certified scalar error boundaries for one output of a composition.
template<class PR>
struct ScalarCompositionSample {
    FloatError<PR> outer_error;
    FloatError<PR> evaluation_error;
    FloatError<PR> result_error;
};

//! \brief One ordinary symbolic vector composition, in physical coordinates.
//! \details Input bounds refer to the lifted arguments. Transported bounds
//! exclude new scalar errors and generator compression. Scalar records and
//! term counts follow the outer model's component order.
template<class PR>
struct SymbolicCompositionSample {
    using Interval = std::pair<Float<PR>, Float<PR>>;
    std::vector<ScalarCompositionSample<PR>> scalars;
    std::vector<Interval> input_bounds;
    std::vector<Interval> transported_bounds;
    std::vector<Interval> result_bounds;
    std::vector<std::size_t> terms;
};

//! \brief Scalar composition bounds and intermediate FMA workload.
//! \details Maxima are individual error radii, not a decomposition of
//! a common final error. FMA charges are cumulative, not propagated
//! contributions at the end of the composition.
template<class PR>
struct Diagnostics {
    FloatError<PR> input_error_max;
    FloatError<PR> outer_error_max;
    FloatError<PR> evaluation_error_max;
    FloatError<PR> result_error_max;
    FloatError<PR> fma_product_roundoff;
    FloatError<PR> fma_propagated_charge;
    std::size_t compositions = 0u;
    std::size_t fmas = 0u;
    std::size_t precision_mismatches = 0u;
    bool capture_symbolic = false;
    std::vector<SymbolicCompositionSample<PR>> symbolic_samples;
    std::vector<ScalarCompositionSample<PR>>* scalar_samples = nullptr;

    explicit Diagnostics(PR precision)
        : input_error_max(0u, precision), outer_error_max(0u, precision),
          evaluation_error_max(0u, precision), result_error_max(0u, precision),
          fma_product_roundoff(0u, precision), fma_propagated_charge(0u, precision) {}

    PR precision() const { return result_error_max.precision(); }

    static void update_max(FloatError<PR>& target, const FloatError<PR>& value) {
        if (target.raw() < value.raw()) {
            target = value;
        }
    }

    void record_input(const FloatError<PR>& error) { update_max(input_error_max, error); }

    void record_composition(const FloatError<PR>& outer, const FloatError<PR>& evaluation,
                            const FloatError<PR>& result) {
        update_max(outer_error_max, outer);
        update_max(evaluation_error_max, evaluation);
        update_max(result_error_max, result);
        ++compositions;
        if (scalar_samples != nullptr) {
            scalar_samples->push_back({outer, evaluation, result});
        }
    }

    void record_fma(const FloatError<PR>& roundoff, const FloatError<PR>& cross,
                    const FloatError<PR>& linear) {
        fma_product_roundoff += roundoff;
        fma_propagated_charge += cross;
        fma_propagated_charge += linear;
        ++fmas;
    }
};

//! \brief Capture scalar output records only during the selected vector evaluation.
template<class PR>
class ScopedScalarSamples {
    Diagnostics<PR>& _diagnostics;
    std::vector<ScalarCompositionSample<PR>>* _previous;

  public:
    ScopedScalarSamples(Diagnostics<PR>& diagnostics, std::vector<ScalarCompositionSample<PR>>& samples)
        : _diagnostics(diagnostics), _previous(diagnostics.scalar_samples) {
        _diagnostics.scalar_samples = &samples;
    }
    ~ScopedScalarSamples() { _diagnostics.scalar_samples = _previous; }
    ScopedScalarSamples(const ScopedScalarSamples&) = delete;
    ScopedScalarSamples& operator=(const ScopedScalarSamples&) = delete;
};

//! \brief Thread-local collector; no changes to the Taylor model representation.
template<class PR>
inline thread_local Diagnostics<PR>* active = nullptr;

template<class PR>
class Scope {
    Diagnostics<PR>* _previous;

  public:
    explicit Scope(Diagnostics<PR>* diagnostics) : _previous(active<PR>) { active<PR> = diagnostics; }
    ~Scope() { active<PR> = _previous; }
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;
};

//! \brief Do not mix different working precisions.
template<class PR>
Diagnostics<PR>* collector(PR precision) {
    auto* result = active<PR>;
    if (result != nullptr && result->precision() != precision) {
        ++result->precision_mismatches;
        return nullptr;
    }
    return result;
}

} // namespace Ariadne::TaylorCompositionDetail

#endif
