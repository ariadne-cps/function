/***************************************************************************
 *            benchmark_residual_certificate_cost.cpp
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

/** @file benchmark_residual_certificate_cost.cpp
 *  @brief Measure complete production residual certificates at equal certified accuracy.
 *  @details Includes Taylor singular residuals and compares the legacy interval
 *  cover, temporary Bernstein conversion, prepared control hull, and complete
 *  scalar approximation certificate. No model composition or CI timing.
 */

#include "function/bernstein_model.hpp"
#include "native_model_benchmark.hpp"

namespace {
using namespace Ariadne;
using namespace Ariadne::NativeModelBenchmarkDetail;
namespace Bench = Ariadne::Benchmarking;
namespace Detail = Ariadne::PolynomialApproximationDetail;

template<class F>
Bounds<F> physical_unit(const Bounds<F>& domain, const Bounds<F>& unit) {
    using B = Bounds<F>;
    const auto pr = domain.precision();
    const B lower_half = hlf(B(domain.lower_raw()));
    const B upper_half = hlf(B(domain.upper_raw()));
    const B midpoint = lower_half + upper_half;
    const B halfwidth = upper_half - lower_half;
    return Detail::restrict_to_domain(midpoint + halfwidth * (B(2u, pr) * unit - B(1u, pr)), domain);
}

template<class F>
void add_quality(const std::string& workload, const std::string& backend, const std::string& method,
                 DegreeType grade, SizeType depth, const Error<F>& legacy,
                 const std::optional<F>& hull, const Error<F>& production, Bench::Table& quality) {
    const auto pr = production.raw().precision();
    const auto hit = [&](unsigned bits) {
        const Bounds<F> budget = Bounds<F>(1u, pr) / Bounds<F>(1u << bits, pr);
        return production.raw() <= budget.upper_raw() ? "hit" : "miss";
    };
    quality.add_row({workload, backend, method, std::to_string(static_cast<unsigned int>(grade)),
                     std::to_string(depth), shown(legacy.raw()), hull ? shown(*hull) : "n/a",
                     shown(production.raw()), hit(2u), hit(4u), hit(6u), hit(8u)});
}

//! \brief Measure the singular Taylor residual path with the same polynomial and centre.
template<class F, class OP>
void taylor_case(const std::string& workload, const std::string& backend, OP op,
                 const Bounds<F>& domain, const F& centre, DegreeType grade, SizeType depth,
                 const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using B = Bounds<F>;
    const auto pr = domain.precision();
    std::string stage = "setup";
    try {
        if constexpr (Same<OP, Abs>) {
            // Absolute value retains its existing exact branch-specific Taylor certificate.
            stage = "analytic Taylor absolute-value certificate";
            const auto production = certified_taylor_truncation_error(op, domain, centre, grade, depth);
            const Error<F> not_applicable(F(0u, pr));
            measure(runner, timings, workload, backend, "Taylor", std::to_string(grade) + "/" + std::to_string(depth),
                    "production-analytic", [&] { return certified_taylor_truncation_error(op, domain, centre, grade, depth); });
            quality.add_row({workload, backend, "Taylor", std::to_string(grade), std::to_string(depth),
                             "analytic", "n/a", shown(production.raw()), "n/a", "n/a", "n/a", "n/a"});
        } else {
            stage = "Taylor series generation";
            const auto series = Detail::make_taylor_series(op, B(centre));
            const auto evaluate_series = [&](const B& cell) {
                const B displacement = cell - B(centre);
                B value = series[grade];
                for (DegreeType k = grade; k != 0u; --k) {
                    value = series[k - 1u] + displacement * value;
                }
                return value;
            };
            const auto legacy = [&] {
                const auto timed_series = Detail::make_taylor_series(op, B(centre));
                return Detail::certify_interval_residual(domain, depth, [&](const B& cell) {
                    const B displacement = cell - B(centre);
                    B value = timed_series[grade];
                    for (DegreeType k = grade; k != 0u; --k) {
                        value = timed_series[k - 1u] + displacement * value;
                    }
                    return op(cell) - value;
                });
            };
            stage = "legacy interval residual";
            const auto baseline = Detail::certify_interval_residual(domain, depth, [&](const B& cell) {
                return op(cell) - evaluate_series(cell);
            });
            stage = "Taylor-to-Bernstein conversion";
            const auto controls = Detail::taylor_residual_controls(series, domain, centre, grade);
            if (!controls) {
                throw std::runtime_error("Taylor control conversion unavailable: " + workload);
            }
            const auto image = [&](const B& unit) { return op(physical_unit(domain, unit)); };
            const auto hull = [&] { return Detail::bernstein_residual_bound(*controls, depth, image); };
            const auto convert_and_hull = [&] {
                const auto timed_series = Detail::make_taylor_series(op, B(centre));
                const auto temporary = Detail::taylor_residual_controls(timed_series, domain, centre, grade);
                if (!temporary) {
                    throw std::runtime_error("Taylor control conversion unavailable during timing: " + workload);
                }
                return Detail::bernstein_residual_bound(*temporary, depth, image);
            };
            const auto production = certified_taylor_truncation_error(op, domain, centre, grade, depth);
            stage = "prepared Bernstein control hull";
            const auto candidate = hull();
            const bool uses_hull = Same<OP, Sqrt> && depth == 0u;
            if (!candidate || production.raw() > baseline.raw() ||
                (uses_hull && production.raw() > *candidate) ||
                (!uses_hull && production.raw() != baseline.raw())) {
                throw std::runtime_error("Taylor production certificate does not follow its operator/depth policy: " + workload);
            }
            const std::string label = std::to_string(static_cast<unsigned int>(grade)) + "/" + std::to_string(depth);
            measure(runner, timings, workload, backend, "Taylor", label, "legacy-interval-cover", legacy);
            measure(runner, timings, workload, backend, "Taylor", label, "hull-convert-cover", convert_and_hull);
            measure(runner, timings, workload, backend, "Taylor", label, "hull-prepared-cover", hull);
            measure(runner, timings, workload, backend, "Taylor", label, "production-full", [&] {
                return certified_taylor_truncation_error(op, domain, centre, grade, depth);
            });
            add_quality(workload, backend, "Taylor", grade, depth, baseline, candidate, production, quality);
        }
    } catch (const std::exception& error) {
        throw std::runtime_error(workload + "/Taylor/" + backend + "/" +
                                 std::to_string(static_cast<unsigned int>(grade)) + "/" + std::to_string(depth) +
                                 " at " + stage + ": " + error.what());
    }
}

//! \brief Measure Chebyshev interpolation and both residual certificate paths.
template<class F, class OP>
void chebyshev_case(const std::string& workload, const std::string& backend, OP op,
                    const Bounds<F>& domain, DegreeType grade, SizeType depth,
                    const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using B = Bounds<F>;
    const auto pr = domain.precision();
    std::string stage = "Chebyshev interpolation";
    try {
        // All residual paths use the same normalized unit chart [0,1].
        // The Chebyshev polynomial itself is evaluated after mapping u to 2u-1.
        const B unit(0u, 1u, pr);
        const auto source = certified_chebyshev_interpolation(op, domain, grade, depth);
        const auto image = [&](const B& unit) { return op(physical_unit(domain, unit)); };
        const auto evaluate_source = [&](const B& unit) {
            return evaluate(source.polynomial, Vector<B>{B(2u, pr) * unit - B(1u, pr)});
        };
        const auto legacy = [&] {
            return Detail::certify_interval_residual(unit, depth, [&](const B& unit) {
                return image(unit) - evaluate_source(unit);
            });
        };
        const auto controls = BernsteinModelDetail::from_centered_monomial(source.polynomial.to_monomial());
        const auto hull = [&] { return Detail::bernstein_residual_bound(controls, depth, image); };
        const auto convert_and_hull = [&] {
            const auto temporary = BernsteinModelDetail::from_centered_monomial(source.polynomial.to_monomial());
            return Detail::bernstein_residual_bound(temporary, depth, image);
        };
        stage = "legacy interval residual";
        const auto baseline = legacy();
        stage = "prepared Bernstein control hull";
        const auto candidate = hull();
        if (!candidate || source.remainder.raw() > baseline.raw() || source.remainder.raw() > *candidate) {
            throw std::runtime_error("Chebyshev production certificate is not the minimum valid bound: " + workload);
        }
        const std::string label = std::to_string(static_cast<unsigned int>(grade)) + "/" + std::to_string(depth);
        measure(runner, timings, workload, backend, "Chebyshev", label, "legacy-interval-cover", legacy);
        measure(runner, timings, workload, backend, "Chebyshev", label, "hull-convert-cover", convert_and_hull);
        measure(runner, timings, workload, backend, "Chebyshev", label, "hull-prepared-cover", hull);
        measure(runner, timings, workload, backend, "Chebyshev", label, "production-full", [&] {
            return certified_chebyshev_interpolation(op, domain, grade, depth);
        });
        add_quality(workload, backend, "Chebyshev", grade, depth, baseline, candidate, source.remainder, quality);
    } catch (const std::exception& error) {
        throw std::runtime_error(workload + "/Chebyshev/" + backend + "/" +
                                 std::to_string(static_cast<unsigned int>(grade)) + "/" + std::to_string(depth) +
                                 " at " + stage + ": " + error.what());
    }
}

//! \brief Measure direct Bernstein sampling and its native residual certificate.
template<class F, class OP>
void bernstein_case(const std::string& workload, const std::string& backend, OP op,
                    const Bounds<F>& domain, DegreeType grade, SizeType depth,
                    const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using B = Bounds<F>;
    const auto pr = domain.precision();
    std::string stage = "Bernstein sampling";
    try {
        const B unit(0u, 1u, pr);
        const auto source = certified_bernstein_sampling(op, domain, grade, depth);
        const auto image = [&](const B& cell) { return op(physical_unit(domain, cell)); };
        const auto evaluate_source = [&](const B& cell) {
            return evaluate(source.polynomial, Vector<B>{cell});
        };
        const auto legacy = [&] {
            return Detail::certify_interval_residual(unit, depth, [&](const B& cell) {
                return image(cell) - evaluate_source(cell);
            });
        };
        const auto controls = source.polynomial;
        const auto hull = [&] { return Detail::bernstein_residual_bound(controls, depth, image); };
        stage = "legacy interval residual";
        const auto baseline = legacy();
        stage = "prepared Bernstein control hull";
        const auto candidate = hull();
        if (!candidate || source.remainder.raw() > baseline.raw() || source.remainder.raw() > *candidate) {
            throw std::runtime_error("Bernstein production certificate is not the minimum valid bound: " + workload);
        }
        const std::string label = std::to_string(static_cast<unsigned int>(grade)) + "/" + std::to_string(depth);
        measure(runner, timings, workload, backend, "Bernstein", label, "legacy-interval-cover", legacy);
        measure(runner, timings, workload, backend, "Bernstein", label, "hull-prepared-cover", hull);
        measure(runner, timings, workload, backend, "Bernstein", label, "production-full", [&] {
            return certified_bernstein_sampling(op, domain, grade, depth);
        });
        add_quality(workload, backend, "Bernstein", grade, depth, baseline, candidate, source.remainder, quality);
    } catch (const std::exception& error) {
        throw std::runtime_error(workload + "/Bernstein/" + backend + "/" +
                                 std::to_string(static_cast<unsigned int>(grade)) + "/" + std::to_string(depth) +
                                 " at " + stage + ": " + error.what());
    }
}

template<class F>
void campaign(const std::string& backend, typename F::PrecisionType pr,
              const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using B = Bounds<F>;
    const B symmetric(-1, 1, pr);
    const B unit(0u, 1u, pr);
    const F centre(0.5_x, pr);
    for (const DegreeType grade: {DegreeType(4u), DegreeType(8u), DegreeType(16u)}) {
        for (const SizeType depth: {SizeType(2u), SizeType(6u), SizeType(8u)}) {
            taylor_case("abs/cusp", backend, Abs{}, symmetric, centre, grade, depth, runner, timings, quality);
            chebyshev_case("abs/cusp", backend, Abs{}, symmetric, grade, depth, runner, timings, quality);
            bernstein_case("abs/cusp", backend, Abs{}, symmetric, grade, depth, runner, timings, quality);

            taylor_case("sqrt/endpoint", backend, Sqrt{}, unit, centre, grade, depth, runner, timings, quality);
            chebyshev_case("sqrt/endpoint", backend, Sqrt{}, unit, grade, depth, runner, timings, quality);
            bernstein_case("sqrt/endpoint", backend, Sqrt{}, unit, grade, depth, runner, timings, quality);

            taylor_case("cbrt/crossing", backend, Detail::IntegerRoot{3}, symmetric, centre, grade, depth, runner, timings, quality);
            chebyshev_case("cbrt/crossing", backend, Detail::IntegerRoot{3}, symmetric, grade, depth, runner, timings, quality);
            bernstein_case("cbrt/crossing", backend, Detail::IntegerRoot{3}, symmetric, grade, depth, runner, timings, quality);
        }
        // Taylor-only probes cover the unsplit case and the library's
        // default certificate depth. They determine when its control hull
        // is worth retaining; Chebyshev/Bernstein use the common 2,6,8 grid.
        for (const SizeType depth: {SizeType(0u), SizeType(4u)}) {
            taylor_case("abs/cusp", backend, Abs{}, symmetric, centre, grade, depth, runner, timings, quality);
            taylor_case("sqrt/endpoint", backend, Sqrt{}, unit, centre, grade, depth, runner, timings, quality);
            taylor_case("cbrt/crossing", backend, Detail::IntegerRoot{3}, symmetric, centre, grade, depth, runner, timings, quality);
        }
    }
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
        // 243 common candidates plus 54 Taylor-only depth probes.
        // At most four timing stages per candidate (972 total).
        const Bench::Runner runner(command_line, 972u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u};
        Bench::Report timings("Complete residual certificate production cost", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Precision"}, {"Approximation"}, {"Grade/Depth"}, {"Stage"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("Bounds DP53/MP53/MP128 | grades 4,8,16 | Chebyshev/Bernstein depths 2,6,8 | Taylor depths 0,2,4,6,8 | 7 samples");
        Bench::Table quality({{"Workload"}, {"Precision"}, {"Approximation"}, {"Grade"}, {"Depth"}, {"Legacy interval"}, {"Bernstein hull"}, {"Production remainder"}, {"2^-2"}, {"2^-4"}, {"2^-6"}, {"2^-8"}}, style);
        campaign<FloatDP>("DP53", dp, runner, timings, quality);
        campaign<FloatMP>("MP53", MultiplePrecision(53u), runner, timings, quality);
        campaign<FloatMP>("MP128", MultiplePrecision(128u), runner, timings, quality);
        timings.print();
        LOGGING_PRINTLN("Complete scalar residual certificate costs and achieved budgets (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_residual_certificate_cost: " << error.what())
        return 1;
    }
}
