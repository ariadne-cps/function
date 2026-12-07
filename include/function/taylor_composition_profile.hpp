/***************************************************************************
 *            function/taylor_composition_profile.hpp
 *
 *  Copyright  2026  Luca Geretti
 ****************************************************************************/

/** @file function/taylor_composition_profile.hpp
 *  @brief Temporary opt-in diagnostics of symbolic Taylor composition.
 */
#ifndef ARIADNE_TAYLOR_COMPOSITION_PROFILE_HPP
#define ARIADNE_TAYLOR_COMPOSITION_PROFILE_HPP

#include <array>
#include <chrono>
#include <cstddef>

namespace Ariadne::TaylorCompositionDetail {

//! \brief Inclusive composition phases; sweeping is nested in polynomial work.
enum class Phase : std::size_t {
    Total,
    Segment,
    Polynomial,
    Gradient,
    GeneratorTransport,
    Assembly,
    ScalarErrors,
    Reduction,
    Sweeping,
    Count
};

//! \brief Actual product accumulator dispatch (not an estimate from degree).
enum class ProductPath : std::size_t { Direct,
                                       Dense,
                                       DenseCutoff,
                                       Compact,
                                       CompactCutoff,
                                       Sparse,
                                       Count };

//! \brief Per-round measurements; argument groups are 7, 8, and other.
struct Profile {
    struct Measurement {
        std::size_t calls = 0u;
        double seconds = 0.0;
    };
    struct ProductMeasurement : Measurement {
        std::size_t possible_pairs = 0u;
        std::size_t visited_pairs = 0u;
    };
    static constexpr std::size_t phase_count = static_cast<std::size_t>(Phase::Count);
    static constexpr std::size_t path_count = static_cast<std::size_t>(ProductPath::Count);
    std::array<Measurement, phase_count> phases{};
    std::array<std::size_t, phase_count> depth{};
    std::array<std::array<ProductMeasurement, path_count>, 3u> products{};
};

//! \brief One thread-local pointer defined in the Function library.
Profile*& active_profile() noexcept;

//! \brief Install a caller-owned collection and restore the previous one.
class ScopedProfile {
    Profile* _previous;

  public:
    explicit ScopedProfile(Profile* profile) noexcept : _previous(active_profile()) {
        active_profile() = profile;
    }
    ~ScopedProfile() { active_profile() = _previous; }
    ScopedProfile(const ScopedProfile&) = delete;
    ScopedProfile& operator=(const ScopedProfile&) = delete;
};

//! \brief Count a phase only inside symbolic composition; no nested duplication.
class PhaseTimer {
    using Clock = std::chrono::steady_clock;
    Profile* _profile;
    Phase _phase;
    Clock::time_point _start{};
    bool _running = false;
    bool _outermost = false;

    void start() noexcept {
        if (_profile == nullptr) {
            return;
        }
        if (_phase != Phase::Total && _profile->depth[static_cast<std::size_t>(Phase::Total)] == 0u) {
            return;
        }
        if (_phase == Phase::Sweeping && _profile->depth[static_cast<std::size_t>(Phase::Polynomial)] == 0u) {
            return;
        }
        _running = true;
        auto& depth = _profile->depth[static_cast<std::size_t>(_phase)];
        _outermost = depth++ == 0u;
        if (_outermost) {
            _start = Clock::now();
        }
    }

  public:
    explicit PhaseTimer(Phase phase) noexcept : _profile(active_profile()), _phase(phase) { start(); }
    ~PhaseTimer() { stop(); }
    PhaseTimer(const PhaseTimer&) = delete;
    PhaseTimer& operator=(const PhaseTimer&) = delete;
    void stop() noexcept {
        if (!_running) {
            return;
        }
        const auto index = static_cast<std::size_t>(_phase);
        --_profile->depth[index];
        if (_outermost) {
            auto& record = _profile->phases[index];
            ++record.calls;
            record.seconds += std::chrono::duration<double>(Clock::now() - _start).count();
        }
        _running = false;
    }
    void switch_to(Phase phase) noexcept {
        stop();
        _phase = phase;
        start();
    }
};

//! \brief Inclusive product time, with actual path and pair-count diagnostics.
//! \details Active only within the polynomial part of symbolic composition.
class ProductTimer {
    using Clock = std::chrono::steady_clock;
    Profile* _profile;
    Profile::ProductMeasurement* _record = nullptr;
    Clock::time_point _start{};

  public:
    ProductTimer() noexcept : _profile(active_profile()) {
        if (_profile != nullptr && _profile->depth[static_cast<std::size_t>(Phase::Polynomial)] != 0u) {
            _start = Clock::now();
        } else {
            _profile = nullptr;
        }
    }
    ~ProductTimer() {
        if (_record != nullptr) {
            _record->seconds += std::chrono::duration<double>(Clock::now() - _start).count();
        }
    }
    ProductTimer(const ProductTimer&) = delete;
    ProductTimer& operator=(const ProductTimer&) = delete;
    void dispatch(ProductPath path, std::size_t arguments, std::size_t possible, std::size_t visited) noexcept {
        if (_profile == nullptr) {
            return;
        }
        const std::size_t group = arguments == 7u ? 0u : (arguments == 8u ? 1u : 2u);
        _record = &_profile->products[group][static_cast<std::size_t>(path)];
        ++_record->calls;
        _record->possible_pairs += possible;
        _record->visited_pairs += visited;
    }
};

//! \brief Stable labels for diagnostic output.
inline const char* phase_name(Phase phase) noexcept {
    switch (phase) {
        case Phase::Total:
            return "total";
        case Phase::Segment:
            return "segment";
        case Phase::Polynomial:
            return "polynomial";
        case Phase::Gradient:
            return "gradient";
        case Phase::GeneratorTransport:
            return "generator-transport";
        case Phase::Assembly:
            return "assembly";
        case Phase::ScalarErrors:
            return "scalar-errors";
        case Phase::Reduction:
            return "reduction";
        case Phase::Sweeping:
            return "sweeping";
        default:
            return "unknown";
    }
}

//! \brief Stable labels for actual accumulator paths.
inline const char* path_name(ProductPath path) noexcept {
    switch (path) {
        case ProductPath::Direct:
            return "direct";
        case ProductPath::Dense:
            return "dense";
        case ProductPath::DenseCutoff:
            return "dense-cutoff";
        case ProductPath::Compact:
            return "compact";
        case ProductPath::CompactCutoff:
            return "compact-cutoff";
        case ProductPath::Sparse:
            return "sparse";
        default:
            return "unknown";
    }
}

} // namespace Ariadne::TaylorCompositionDetail

#endif // ARIADNE_TAYLOR_COMPOSITION_PROFILE_HPP
