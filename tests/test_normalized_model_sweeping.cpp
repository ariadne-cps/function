/***************************************************************************
 *            test_normalized_model_sweeping.cpp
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

/** @file tests/test_normalized_model_sweeping.cpp
 *  @brief Qualify the numerical sweeping contract separately from Python bindings.
 */

#include "function/polynomial_approximation.hpp"
#include "function/taylor_model.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestNormalizedModelSweeping : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    //! \brief Check one-off and persistent policies, and certified approximation.
    template<class M>
    void check(typename M::PrecisionType pr) {
        using F = typename M::RawFloatType;
        using B = typename M::ValidatedNumericType;
        const Sweeper<F> grade1 = GradedSweeper<F>(pr, 1u);
        const Sweeper<F> grade4 = GradedSweeper<F>(pr, 4u);
        const M x = M::coordinate(1u, 0u, grade4);
        const M half = PolynomialApproximationDetail::model_constant(x, B(0.5_x, pr));
        const M polynomial = x * x + half * x;
        ARIADNE_TESTING_EXPECT_EQUAL(polynomial.degree(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(polynomial.error().raw(), F(0u, pr));

        const auto evaluate_bounds = [&](const M& model, const B& point) -> B {
            const auto value = evaluate(model, Vector<B>{point});
            if constexpr (Same<decltype(value), const B>) {
                return value;
            } else {
                return cast_singleton(value);
            }
        };
        const auto verify = [&](const M& candidate) {
            for (const F& point: {F(-1, pr), F(-0.5_x, pr), F(0u, pr), F(0.5_x, pr), F(1u, pr)}) {
                const B sample(point);
                ARIADNE_TESTING_PROVE(refines(sqr(sample) + sample * B(0.5_x, pr),
                                              evaluate_bounds(candidate, sample)));
            }
        };

        M once = polynomial;
        once.sweep(grade1);
        ARIADNE_TESTING_PROVE(once.degree() <= 1u);
        ARIADNE_TESTING_PROVE(once.error().raw() >= F(1u, pr));
        verify(once);
        ARIADNE_TESTING_EXPECT_EQUAL((once * once).degree(), 2u);

        M persistent = polynomial;
        persistent.set_sweeper(grade1);
        persistent.sweep();
        ARIADNE_TESTING_PROVE(persistent.degree() <= 1u);
        ARIADNE_TESTING_PROVE(persistent.error().raw() >= F(1u, pr));
        ARIADNE_TESTING_PROVE((persistent * persistent).degree() <= 1u);
        verify(persistent);
        ARIADNE_TESTING_EXPECT_EQUAL(polynomial.degree(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(polynomial.error().raw(), F(0u, pr));

        M small = PolynomialApproximationDetail::model_constant(x, B(0.0625_x, pr)) * x;
        const Sweeper<F> threshold = ThresholdSweeper<F>(pr, F(0.125_x, pr));
        small.set_sweeper(threshold);
        small.sweep();
        ARIADNE_TESTING_EXPECT_EQUAL(small.degree(), 0u);
        ARIADNE_TESTING_PROVE(small.error().raw() >= F(0.0625_x, pr));

        const M argument = M::coordinate(1u, 0u, grade1);
        for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev}) {
            const M result = approximate(Exp{}, argument, method, 4u, 0u);
            ARIADNE_TESTING_PROVE(result.degree() <= 1u);
            for (const F& point: {F(-1, pr), F(0u, pr), F(1u, pr)}) {
                const B sample(point);
                ARIADNE_TESTING_PROVE(refines(exp(sample), evaluate_bounds(result, sample)));
            }
        }
    }

    void test_raw_mp() { check<ValidatedTaylorModelMP>(MultiplePrecision(128u)); }
    void test_bounds_dp() { check<ValidatedBoundsTaylorModelDP>(dp); }
    void test_bounds_mp() { check<ValidatedBoundsTaylorModelMP>(MultiplePrecision(128u)); }
    void test_interval_dp() { check<ValidatedIntervalTaylorModelDP>(dp); }
    void test_interval_mp() { check<ValidatedIntervalTaylorModelMP>(MultiplePrecision(128u)); }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_normalized_model_sweeping");
    ARIADNE_TESTING_ADD_TEST(TestNormalizedModelSweeping, test_raw_mp);
    ARIADNE_TESTING_ADD_TEST(TestNormalizedModelSweeping, test_bounds_dp);
    ARIADNE_TESTING_ADD_TEST(TestNormalizedModelSweeping, test_bounds_mp);
    ARIADNE_TESTING_ADD_TEST(TestNormalizedModelSweeping, test_interval_dp);
    ARIADNE_TESTING_ADD_TEST(TestNormalizedModelSweeping, test_interval_mp);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
