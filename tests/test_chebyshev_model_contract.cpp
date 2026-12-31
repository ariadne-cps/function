/***************************************************************************
 *            test_chebyshev_model_contract.cpp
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

/** @file tests/test_chebyshev_model_contract.cpp
 *  @brief Run the common normalized polynomial-model contract on Chebyshev models.
 */

#include "algebra/algebra.hpp"
#include "function/chebyshev_model.hpp"
#include "polynomial_model_contract.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_chebyshev_model_contract");
    using BoundsDPContract = TestPolynomialModelContract<ValidatedBoundsChebyshevModelDP>;
    auto bounds_dp_contract = Ariadne::Testing::fixture_variant<BoundsDPContract>(
        ariadne_test_suite, "chebyshev-bounds-dp", [](Ariadne::Testing::Context& context) {
            const auto precision = dp;
            return BoundsDPContract(context, ThresholdSweeper<FloatDP>(precision, 1e-8),
                                    ThresholdSweeper<FloatDP>(precision, 0.125));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_arithmetic_and_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_composition_and_domain);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_remainder);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_elementary_functions);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_lifecycle);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_vector_construction);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_order_and_relations);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_reconditioning);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_normalized_gradient);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_model_bounds);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_accuracy_control);
    using BoundsDPNumericContract = TestPolynomialModelNumericContract<ValidatedBoundsChebyshevModelDP>;
    auto bounds_dp_numeric = Ariadne::Testing::fixture_variant<BoundsDPNumericContract>(
        ariadne_test_suite, "chebyshev-numeric-bounds-dp", [](Ariadne::Testing::Context& context) {
            const auto precision = dp;
            return BoundsDPNumericContract(context, ThresholdSweeper<FloatDP>(precision, 1e-8));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_numeric, test_validated_coefficient_uncertainty);
    using BoundsMPContract = TestPolynomialModelContract<ValidatedBoundsChebyshevModelMP>;
    auto bounds_mp_contract = Ariadne::Testing::fixture_variant<BoundsMPContract>(
        ariadne_test_suite, "chebyshev-bounds-mp", [](Ariadne::Testing::Context& context) {
            const auto precision = MultiplePrecision(128u);
            return BoundsMPContract(context, ThresholdSweeper<FloatMP>(precision, FloatMP(Ariadne::exp2(-64), precision)),
                                    ThresholdSweeper<FloatMP>(precision, FloatMP(0.125_x, precision)));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_arithmetic_and_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_composition_and_domain);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_remainder);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_elementary_functions);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_lifecycle);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_vector_construction);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_order_and_relations);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_reconditioning);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_normalized_gradient);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_model_bounds);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_accuracy_control);
    using BoundsMPNumericContract = TestPolynomialModelNumericContract<ValidatedBoundsChebyshevModelMP>;
    auto bounds_mp_numeric = Ariadne::Testing::fixture_variant<BoundsMPNumericContract>(
        ariadne_test_suite, "chebyshev-numeric-bounds-mp", [](Ariadne::Testing::Context& context) {
            const auto precision = MultiplePrecision(128u);
            return BoundsMPNumericContract(context, ThresholdSweeper<FloatMP>(precision, FloatMP(Ariadne::exp2(-64), precision)));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_numeric, test_validated_coefficient_uncertainty);
    using IntervalDPContract = TestPolynomialModelContract<ValidatedIntervalChebyshevModelDP>;
    auto interval_dp_contract = Ariadne::Testing::fixture_variant<IntervalDPContract>(
        ariadne_test_suite, "chebyshev-interval-dp", [](Ariadne::Testing::Context& context) {
            const auto precision = dp;
            return IntervalDPContract(context, ThresholdSweeper<FloatDP>(precision, 1e-8),
                                      ThresholdSweeper<FloatDP>(precision, 0.125));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_arithmetic_and_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_composition_and_domain);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_remainder);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_elementary_functions);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_lifecycle);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_vector_construction);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_order_and_relations);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_reconditioning);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_normalized_gradient);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_model_bounds);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_accuracy_control);
    using IntervalDPNumericContract = TestPolynomialModelNumericContract<ValidatedIntervalChebyshevModelDP>;
    auto interval_dp_numeric = Ariadne::Testing::fixture_variant<IntervalDPNumericContract>(
        ariadne_test_suite, "chebyshev-numeric-interval-dp", [](Ariadne::Testing::Context& context) {
            const auto precision = dp;
            return IntervalDPNumericContract(context, ThresholdSweeper<FloatDP>(precision, 1e-8));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_numeric, test_validated_coefficient_uncertainty);
    using IntervalMPContract = TestPolynomialModelContract<ValidatedIntervalChebyshevModelMP>;
    auto interval_mp_contract = Ariadne::Testing::fixture_variant<IntervalMPContract>(
        ariadne_test_suite, "chebyshev-interval-mp", [](Ariadne::Testing::Context& context) {
            const auto precision = MultiplePrecision(128u);
            return IntervalMPContract(context, ThresholdSweeper<FloatMP>(precision, FloatMP(Ariadne::exp2(-64), precision)),
                                      ThresholdSweeper<FloatMP>(precision, FloatMP(0.125_x, precision)));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_arithmetic_and_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_composition_and_domain);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_remainder);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_elementary_functions);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_lifecycle);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_vector_construction);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_order_and_relations);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_reconditioning);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_normalized_gradient);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_model_bounds);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_accuracy_control);
    using IntervalMPNumericContract = TestPolynomialModelNumericContract<ValidatedIntervalChebyshevModelMP>;
    auto interval_mp_numeric = Ariadne::Testing::fixture_variant<IntervalMPNumericContract>(
        ariadne_test_suite, "chebyshev-numeric-interval-mp", [](Ariadne::Testing::Context& context) {
            const auto precision = MultiplePrecision(128u);
            return IntervalMPNumericContract(context, ThresholdSweeper<FloatMP>(precision, FloatMP(Ariadne::exp2(-64), precision)));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_numeric, test_validated_coefficient_uncertainty);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
