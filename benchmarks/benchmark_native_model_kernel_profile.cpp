/***************************************************************************
 *            benchmark_native_model_kernel_profile.cpp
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

/** @file benchmark_native_model_kernel_profile.cpp
 *  @brief Isolate native composition and representative model product costs.
 */

#include "native_model_benchmark.hpp"

namespace {
using namespace Ariadne;
using namespace Ariadne::NativeModelBenchmarkDetail;
namespace Bench = Ariadne::Benchmarking;
using B = FloatDPBounds;

//! \brief Compare complete Clenshaw composition and its actual scalar source.
//! \details Microbenchmarks on the resulting dense model and the original
//! sparse inner model are representative operations, not instrumented
//! timings of each intermediate Clenshaw step.
template<class M, bool ProfilePolynomial>
void campaign(const std::string& backend, const Bench::Runner& runner,
              Bench::Report& timings, Bench::Table& quality) {
    using S = ScaledFunctionPatch<M>;
    for (const SizeType dimension: {SizeType(2u), SizeType(4u)}) {
        BoxDomainType domain(dimension, IntervalDomainType(-1, 1));
        for (SizeType i = 1u; i < dimension; i += 2u) {
            domain[i] = IntervalDomainType(-0.5_x, 1.5_x);
        }
        const std::string workload = "tanh/d" + std::to_string(dimension);
        for (const DegreeType grade: {DegreeType(4u), DegreeType(8u), DegreeType(12u), DegreeType(14u)}) {
            const auto grade_label = std::to_string(static_cast<unsigned int>(grade));
            const auto argument = coupled_argument<M>(domain, dp, grade);
            const M& sparse = argument.model();
            const auto bound = [&] {
                return PolynomialApproximationDetail::argument_range(sparse, BoundingMethod::Bernstein, 0u);
            };
            const B inner = bound();
            const auto interpolate = [&] {
                return certified_chebyshev_interpolation(Tanh{}, inner, grade, 4u);
            };
            const auto scalar = interpolate();
            const auto compose = [&] {
                return PolynomialApproximationDetail::chebyshev_on_certified_range(scalar, sparse, inner);
            };
            const auto full = [&] {
                return approximate(Tanh{}, argument, ApproximationMethod::Chebyshev,
                                   grade, 4u, BoundingMethod::Bernstein, 0u);
            };
            const M dense = compose();
            const S complete = full();
            if (!(complete.domain() == domain) || complete.precision() != dp ||
                dense.degree() > grade || !same(dense, complete.model())) {
                throw std::runtime_error("Separated composition differs from the public approximation");
            }
            const B range(cast_singleton(complete.range(BoundingMethod::Native)));
            check_point_overlap(Tanh{}, complete, workload + "/" + backend + "/" + grade_label, range);

            const auto product_ds = [&] { return dense * sparse; };
            const auto product_sd = [&] { return sparse * dense; };
            const M product = product_ds();
            if (product.degree() > grade || product.precision() != dp) {
                throw std::runtime_error("Unexpected product degree or precision");
            }
            const auto sum = [&] { return dense + sparse; };
            const auto time = [&](const std::string& stage, const auto& operation) {
                measure(runner, timings, workload, backend, "Chebyshev", grade_label, stage, operation);
            };
            time("input-bound", bound);
            time("scalar-interpolation", interpolate);
            time("compose-prepared", compose);
            time("full-approximation", full);
            time("model-product/dense-sparse", product_ds);
            time("model-product/sparse-dense", product_sd);
            time("model-addition", sum);

            std::string raw_degree = "-", raw_terms = "-";
            if constexpr (ProfilePolynomial) {
                // Match the native ChebyshevModel product exactly. Time the
                // raw polynomial product and its error bound independently,
                // then measure sweep on a fresh prebuilt unswept model.
                const auto raw_product = [&] { return dense.polynomial() * sparse.polynomial(); };
                const auto product_error = [&]() -> typename M::ErrorType {
                    return dense.error() * sparse.polynomial().sup_norm() +
                           sparse.error() * dense.polynomial().sup_norm() +
                           dense.error() * sparse.error();
                };
                const auto raw = raw_product();
                const M unswept(raw, product_error(), dense.properties());
                M candidate = unswept;
                candidate.sweep();
                if (!same(candidate, product)) {
                    throw std::runtime_error("Separated raw product and sweep differ from native product");
                }
                raw_degree = std::to_string(static_cast<unsigned int>(unswept.degree()));
                raw_terms = std::to_string(unswept.number_of_nonzeros());
                time("polynomial-product/dense-sparse", raw_product);
                time("product-error-propagation", product_error);
                const std::string stage = "sweep-prepared-product";
                const auto samples = runner.run(workload + "/" + backend + "/" + grade_label + "/" + stage,
                    7u, [&] { candidate = unswept; },
                    [&] { candidate.sweep(); Bench::keep_alive(candidate); },
                    [&] {
                        if (!same(candidate, product)) {
                            throw std::runtime_error("Prepared sweep changed product representation");
                        }
                    }, 1.0);
                timings.add_row({workload, backend, "Chebyshev", grade_label, stage}, Bench::summarize(samples));
            }
            quality.add_row({workload, backend, grade_label,
                             std::to_string(static_cast<unsigned int>(sparse.degree())),
                             std::to_string(sparse.number_of_nonzeros()),
                             std::to_string(static_cast<unsigned int>(dense.degree())),
                             std::to_string(dense.number_of_nonzeros()),
                             raw_degree, raw_terms,
                             std::to_string(static_cast<unsigned int>(product.degree())),
                             std::to_string(product.number_of_nonzeros()),
                             shown(inner.lower_raw()), shown(inner.upper_raw()),
                             shown(scalar.remainder.raw()), shown(midpoint_accuracy(complete).upper_raw()),
                             shown(midpoint_accuracy(S(domain, product)).upper_raw())});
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
        // Preserve complete table rows independently of terminal width or pipes.
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
        // 16 configurations * 7 common rows + 8 Chebyshev * 3 diagnostic rows.
        const Bench::Runner runner(command_line, 136u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u, 3u};
        Bench::Report timings("Native model composition and product kernel profile", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Storage"}, {"Approximation"}, {"Grade"}, {"Stage"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("Bounds DP | Chebyshev approximation | Bernstein/0 input | 7 samples");
        Bench::Table quality({{"Workload"}, {"Storage"}, {"Grade"}, {"Sparse degree"}, {"Sparse terms"},
                              {"Dense degree"}, {"Dense terms"}, {"Raw degree"}, {"Raw terms"},
                              {"Product degree"}, {"Product terms"}, {"Inner lower"}, {"Inner upper"},
                              {"Scalar bound"}, {"Model midpoint error"}, {"Product midpoint error"}}, style);
        campaign<ValidatedBoundsTaylorModelDP, false>("Taylor/DP", runner, timings, quality);
        campaign<ValidatedBoundsChebyshevModelDP, true>("Chebyshev/DP", runner, timings, quality);
        timings.print();
        LOGGING_PRINTLN("Native model and product characteristics (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_native_model_kernel_profile: " << error.what())
        return 1;
    }
}
