/***************************************************************************
 *            function/taylor_multiplication_profile.hpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Function. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file function/taylor_multiplication_profile.hpp
 *  @brief Opt-in thread-local profiling of Taylor model multiply-accumulate.
 */
#ifndef ARIADNE_TAYLOR_MULTIPLICATION_PROFILE_HPP
#define ARIADNE_TAYLOR_MULTIPLICATION_PROFILE_HPP

#include <array>
#include <chrono>
#include <cstddef>

namespace Ariadne {

//! \brief Inclusive timing categories of the native Taylor product.
enum class TaylorMultiplicationStage : std::size_t {
    DenseProduct,
    SparseProduct,
    DegreeScan,
    DenseSetup,
    DenseNearest,
    DenseRoundoff,
    DenseCombined,
    DenseMaterialize,
    SparseGenerate,
    SparseAggregate,
    Sweep,
    Remainder,
    Count
};

//! \brief Invocation count and integral clock duration.
//! \details Convert to seconds outside numerical rounding sessions.
struct TaylorMultiplicationMeasurement {
    std::size_t calls = 0u;
    std::chrono::steady_clock::duration elapsed{};
    double seconds() const noexcept {
        return std::chrono::duration<double>(elapsed).count();
    }
};

//! \brief Diagnostic-only statistics for dense DP products with a hard degree cutoff.
//! \details All three floating-point sums are rounded upward. They are
//! aggregated across products for comparison, not propagated error bounds.
struct TaylorTruncationMeasurement {
    std::size_t calls = 0u;
    std::size_t calls_with_tail = 0u;
    std::size_t total_pairs = 0u;
    std::size_t omitted_pairs = 0u;
    std::size_t seed_tail_terms = 0u;
    std::size_t aggregate_tail_terms = 0u;
    std::size_t zero_aggregate_nonzero_candidate_calls = 0u;
    double candidate_tail_upper = 0.0;
    double aggregate_tail_upper = 0.0;
    double full_roundoff_upper = 0.0;
};

//! \brief Caller-owned collection for one thread.
struct TaylorMultiplicationProfile {
    static constexpr std::size_t stage_count = static_cast<std::size_t>(TaylorMultiplicationStage::Count);
    std::array<TaylorMultiplicationMeasurement, stage_count> measurements{};
    std::size_t dense_pairs = 0u;
    std::size_t sparse_pairs = 0u;
    TaylorTruncationMeasurement graded_tail{};
    std::size_t early_calls = 0u;
    std::size_t early_omitted_pairs = 0u;
    //! \brief Read one stage's cumulative measurement.
    const TaylorMultiplicationMeasurement& measurement(TaylorMultiplicationStage stage) const noexcept {
        return measurements[static_cast<std::size_t>(stage)];
    }
};

//! \brief Install a collection on the current thread and restore the preceding scope.
//! \details Null disables profiling. Do not share mutable collections across threads.
class ScopedTaylorMultiplicationProfile {
    inline static thread_local TaylorMultiplicationProfile* _active = nullptr;
    TaylorMultiplicationProfile* _previous;
  public:
    explicit ScopedTaylorMultiplicationProfile(TaylorMultiplicationProfile* collection) noexcept
        : _previous(_active) { _active = collection; }
    ~ScopedTaylorMultiplicationProfile() { _active = _previous; }
    ScopedTaylorMultiplicationProfile(const ScopedTaylorMultiplicationProfile&) = delete;
    ScopedTaylorMultiplicationProfile& operator=(const ScopedTaylorMultiplicationProfile&) = delete;
    //! \brief Return the active collection, or null when disabled.
    static TaylorMultiplicationProfile* current() noexcept { return _active; }
};

//! \brief Temporary experiment selector, independent of profiling.
//! \details Disabled by default; remove after the early-cutoff experiment.
class ScopedTaylorEarlyTruncation {
    inline static thread_local bool _active = false;
    bool _previous;
  public:
    explicit ScopedTaylorEarlyTruncation(bool enabled) noexcept
        : _previous(_active) { _active = enabled; }
    ~ScopedTaylorEarlyTruncation() { _active = _previous; }
    ScopedTaylorEarlyTruncation(const ScopedTaylorEarlyTruncation&) = delete;
    ScopedTaylorEarlyTruncation& operator=(const ScopedTaylorEarlyTruncation&) = delete;
    static bool enabled() noexcept { return _active; }
};

namespace TaylorModelDetail {

//! \brief Exception-safe timer with an optional early stop.
//! \details No clock read when disabled; accumulate integral ticks only.
class TaylorMultiplicationTimer {
    using Clock = std::chrono::steady_clock;
    TaylorMultiplicationProfile* _collection;
    TaylorMultiplicationStage _stage;
    Clock::time_point _start{};
  public:
    explicit TaylorMultiplicationTimer(TaylorMultiplicationStage stage) noexcept
        : _collection(ScopedTaylorMultiplicationProfile::current()), _stage(stage) {
        if (_collection != nullptr) {
            _start = Clock::now();
        }
    }
    ~TaylorMultiplicationTimer() { stop(); }
    TaylorMultiplicationTimer(const TaylorMultiplicationTimer&) = delete;
    TaylorMultiplicationTimer& operator=(const TaylorMultiplicationTimer&) = delete;
    void classify(TaylorMultiplicationStage stage) noexcept { _stage = stage; }
    void stop() noexcept {
        if (_collection != nullptr) {
            auto& record = _collection->measurements[static_cast<std::size_t>(_stage)];
            ++record.calls;
            record.elapsed += Clock::now() - _start;
            _collection = nullptr;
        }
    }
};

} // namespace TaylorModelDetail
} // namespace Ariadne

#endif // ARIADNE_TAYLOR_MULTIPLICATION_PROFILE_HPP
