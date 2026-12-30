/***************************************************************************
 *            benchmark_residual_certificate.cpp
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

/** @file benchmark_residual_certificate.cpp
 *  @brief Isolate interval dependency in nonsmooth approximation certificates.
 *  @details The approximant and its coefficients are fixed. Compare interval
 *  evaluation with a certified Bernstein control hull on the same closed
 *  binary cover. No production certificate or approximation is replaced.
 */

#include "function/bernstein_model.hpp"
#include "native_model_benchmark.hpp"

namespace {
using namespace Ariadne;
using namespace Ariadne::NativeModelBenchmarkDetail;
namespace Bench = Ariadne::Benchmarking;
namespace Detail = Ariadne::PolynomialApproximationDetail;

//! \brief Cover the unit interval while subdividing the same control tensor.
template<class F, class Image>
F hull_residual(const MultivariateBernsteinPolynomial<Bounds<F>>& polynomial,
                const Bounds<F>& unit, SizeType depth, const Image& image) {
    using B = Bounds<F>;
    const auto pr = unit.precision();
    if (depth != 0u) {
        const F midpoint = unit.value();
        if (unit.lower_raw() < midpoint && midpoint < unit.upper_raw()) {
            const auto children = polynomial.subdivide(0u, B(0.5_x, pr));
            const F left = hull_residual(children.first, B(unit.lower_raw(), midpoint), depth - 1u, image);
            const F right = hull_residual(children.second, B(midpoint, unit.upper_raw()), depth - 1u, image);
            return max(left, right);
        }
    }
    const B residual = image(unit) - polynomial.range();
    Detail::check_finite_bounds(residual);
    return mag(residual).raw();
}

//! \brief Compare certificate costs and widths without altering the source.
template<class F, class OP, class Source, class Convert, class Evaluate>
void compare(const std::string& name, const std::string& backend, const std::string& method,
             OP op, const Bounds<F>& physical, const Source& source, Convert convert, Evaluate evaluate_source,
             DegreeType grade, SizeType depth, const Bench::Runner& runner, Bench::Report& timings,
             Bench::Table& quality) {
    using B = Bounds<F>;
    const auto pr = physical.precision();
    const B unit(0u, 1u, pr);
    // Identical physical mapping to the production sampled Bernstein route.
    const B lower_half = hlf(B(physical.lower_raw()));
    const B upper_half = hlf(B(physical.upper_raw()));
    const B midpoint = lower_half + upper_half;
    const B radius = upper_half - lower_half;
    const auto image = [&](const B& cell) {
        return op(Detail::restrict_to_domain(midpoint + radius * (B(2u, pr)*cell - B(1u, pr)), physical));
    };
    const auto interval = [&] {
        return Detail::certify_interval_residual(unit, depth, [&](const B& cell) {
            return image(cell) - evaluate_source(source.polynomial, cell);
        });
    };
    const auto controls = convert(source.polynomial);
    const auto hull = [&] { return hull_residual(controls, unit, depth, image); };
    const auto converted_hull = [&] {
        const auto temporary = convert(source.polynomial);
        return hull_residual(temporary, unit, depth, image);
    };
    const auto baseline = interval().raw();
    const auto improved = hull();
    // Independent point residuals give a diagnostic lower bound on
    // the true uniform error. They do not prove either upper bound.
    F sampled_lower(0u, pr);
    for (unsigned k = 0u; k <= 64u; ++k) {
        const B point = B(k, pr) / B(64u, pr);
        const B residual = image(point) - evaluate_source(source.polynomial, point);
        const F lower = max(F(0u, pr), max(residual.lower_raw(), -residual.upper_raw()));
        sampled_lower = max(sampled_lower, lower);
    }
    if (sampled_lower > source.remainder.raw() || sampled_lower > baseline || sampled_lower > improved) {
        throw std::runtime_error("Certificate excludes an independently evaluated point residual: " + name + "/" + method);
    }
    const std::string label = std::to_string(static_cast<unsigned int>(grade)) + "/" + std::to_string(depth);
    measure(runner, timings, name, backend, method, label, "interval-cover", interval);
    measure(runner, timings, name, backend, method, label, "controls+cover", converted_hull);
    measure(runner, timings, name, backend, method, label, "prepared-controls/cover", hull);
    quality.add_row({name, backend, method, label,
                     shown(source.remainder.raw()), shown(baseline), shown(improved),
                     shown(min(baseline, improved)), shown(sampled_lower),
                     std::to_string(controls.number_of_terms())});
}

template<class F, class OP>
void workload(const std::string& name, const std::string& backend, OP op, const Bounds<F>& physical,
              const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using B = Bounds<F>;
    const auto pr = physical.precision();
    for (const DegreeType grade: {DegreeType(4u), DegreeType(8u), DegreeType(16u)}) {
        for (const SizeType depth: {SizeType(2u), SizeType(6u), SizeType(8u)}) {
            const auto chebyshev = certified_chebyshev_interpolation(op, physical, grade, depth);
            compare(name, backend, "Chebyshev", op, physical, chebyshev,
                [](const auto& polynomial) {
                    return BernsteinModelDetail::from_centered_monomial(polynomial.to_monomial());
                },
                [&](const auto& polynomial, const B& cell) {
                    return evaluate(polynomial, Vector<B>{B(2u, pr)*cell - B(1u, pr)});
                }, grade, depth, runner, timings, quality);
            const auto bernstein = certified_bernstein_sampling(op, physical, grade, depth);
            compare(name, backend, "Bernstein", op, physical, bernstein,
                [](const auto& polynomial) { return polynomial; },
                [](const auto& polynomial, const B& cell) { return evaluate(polynomial, Vector<B>{cell}); },
                grade, depth, runner, timings, quality);
        }
    }
}

template<class F>
void campaign(const std::string& backend, typename F::PrecisionType pr,
              const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using B = Bounds<F>;
    workload("abs/cusp", backend, Abs{}, B(-1, 1, pr), runner, timings, quality);
    workload("sqrt/endpoint", backend, Sqrt{}, B(0u, 1u, pr), runner, timings, quality);
    workload("cbrt/crossing", backend, Detail::IntegerRoot{3}, B(-1, 1, pr), runner, timings, quality);
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
        // 3 precisions * 3 workloads * 2 approximants * 3 grades * 3 depths * 3 stages.
        const Bench::Runner runner(command_line, 486u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u};
        Bench::Report timings("Nonsmooth residual certificate dependency diagnostic", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Precision"}, {"Approximation"}, {"Grade/Depth"}, {"Stage"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("Bounds DP53/MP53/MP128 | fixed scalar approximant | same dyadic cover | 7 samples");
        Bench::Table quality({{"Workload"}, {"Precision"}, {"Approximation"}, {"Grade/Depth"},
                              {"Production remainder"}, {"Interval cover"}, {"Control hull"},
                              {"Best of both"}, {"Sampled lower"}, {"Controls"}}, style);
        campaign<FloatDP>("DP53", dp, runner, timings, quality);
        campaign<FloatMP>("MP53", MultiplePrecision(53u), runner, timings, quality);
        campaign<FloatMP>("MP128", MultiplePrecision(128u), runner, timings, quality);
        timings.print();
        LOGGING_PRINTLN("Uniform residual certificates and sampled error lower diagnostics (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_residual_certificate: " << error.what())
        return 1;
    }
}
