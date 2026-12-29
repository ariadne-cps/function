/***************************************************************************
 *            test_bernstein_function_contract.cpp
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

/** @file tests/test_bernstein_function_contract.cpp
 *  @brief Run the common physical function-model contracts on Bernstein patches.
 *  @details Use the exact independent-control quality limit for the uncertain
 *  affine example, retaining the shared mathematical containment requirements.
 */

#include "algebra/algebra.hpp"
#include "function/bernstein_model.hpp"
#include "function/scaled_function_patch.hpp"
#include "polynomial_function_model_contract.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

template<class M>
using BernsteinFunctionContract = TestPolynomialFunctionModelContract<
    ScaledFunctionPatch<M>, VectorScaledFunctionPatch<M>, AffineUncertaintyQuality::IndependentBernsteinControls>;

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_bernstein_function_contract");
    auto bounds_dp_contract = Ariadne::Testing::fixture_variant<BernsteinFunctionContract<ValidatedBoundsBernsteinModelDP>>(
        ariadne_test_suite, "bernstein-bounds-dp", [](Ariadne::Testing::Context& context) {
            return BernsteinFunctionContract<ValidatedBoundsBernsteinModelDP>(context, TrivialSweeper<FloatDP>(dp));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_scalar_physical_domain);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_physical_restriction);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_vector_structure);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_composition_and_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_factory_creation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_physical_jacobian);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_factory_domains);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_patch_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_direct_factory);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_normalized_representation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_polynomial_export);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_erased_factory);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_function_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_named_generic_export);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_uncertain_generic_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp_contract, test_physical_coefficient_uncertainty);
    auto bounds_mp_contract = Ariadne::Testing::fixture_variant<BernsteinFunctionContract<ValidatedBoundsBernsteinModelMP>>(
        ariadne_test_suite, "bernstein-bounds-mp", [](Ariadne::Testing::Context& context) {
            return BernsteinFunctionContract<ValidatedBoundsBernsteinModelMP>(context, TrivialSweeper<FloatMP>(MultiplePrecision(128u)));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_scalar_physical_domain);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_physical_restriction);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_vector_structure);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_composition_and_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_factory_creation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_physical_jacobian);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_factory_domains);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_patch_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_direct_factory);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_normalized_representation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_polynomial_export);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_erased_factory);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_function_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_named_generic_export);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_uncertain_generic_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp_contract, test_physical_coefficient_uncertainty);
    auto interval_dp_contract = Ariadne::Testing::fixture_variant<BernsteinFunctionContract<ValidatedIntervalBernsteinModelDP>>(
        ariadne_test_suite, "bernstein-interval-dp", [](Ariadne::Testing::Context& context) {
            return BernsteinFunctionContract<ValidatedIntervalBernsteinModelDP>(context, TrivialSweeper<FloatDP>(dp));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_scalar_physical_domain);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_physical_restriction);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_vector_structure);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_composition_and_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_factory_creation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_physical_jacobian);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_factory_domains);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_patch_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_direct_factory);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_normalized_representation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_polynomial_export);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_erased_factory);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_function_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_named_generic_export);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_uncertain_generic_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp_contract, test_physical_coefficient_uncertainty);
    auto interval_mp_contract = Ariadne::Testing::fixture_variant<BernsteinFunctionContract<ValidatedIntervalBernsteinModelMP>>(
        ariadne_test_suite, "bernstein-interval-mp", [](Ariadne::Testing::Context& context) {
            return BernsteinFunctionContract<ValidatedIntervalBernsteinModelMP>(context, TrivialSweeper<FloatMP>(MultiplePrecision(128u)));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_scalar_physical_domain);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_physical_restriction);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_vector_structure);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_composition_and_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_factory_creation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_physical_jacobian);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_factory_domains);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_patch_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_direct_factory);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_normalized_representation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_polynomial_export);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_erased_factory);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_function_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_named_generic_export);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_uncertain_generic_conversion);
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp_contract, test_physical_coefficient_uncertainty);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
