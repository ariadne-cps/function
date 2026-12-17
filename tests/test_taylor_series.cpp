/***************************************************************************
 *            test_taylor_series.cpp
 *
 *  Copyright  2026  Luca Geretti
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

#include <sstream>

#include "algebra/series.hpp"
#include "function/taylor_series.hpp"
#include "numeric/numeric.hpp"

#include "ariadne-testing.hpp"
using namespace Ariadne;

class TestTaylorSeries : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;
    //! \brief Exercise the certified Taylor construction in both precisions.
    Void test_validated_tanh_taylor_approximation() {
        const auto check = [this]<class PR>(PR precision) {
            using Raw = RawFloat<PR>;
            using Bound = FloatBounds<PR>;
            using Approx = ValidatedTaylorSeries<PR>;
            const Bound symmetric(-0.5_x, 0.5_x, precision);
            const Raw zero(0, precision);
            const Approx degree_two(Tanh{}, symmetric, zero, 2u);
            const Approx degree_eight(Tanh{}, symmetric, zero, 8u);
            ARIADNE_TESTING_EXPECT_EQUAL(degree_eight.degree(), 8u);
            ARIADNE_TESTING_EXPECT_EQUAL(degree_eight.coefficients().size(), 9u);
            const auto& coefficients = degree_eight.coefficients();
            for (SizeType k = 0u; k <= 8u; k += 2u) {
                ARIADNE_TESTING_EXPECT_SAME(coefficients[k], Bound(0, precision));
            }
            ARIADNE_TESTING_EXPECT_SAME(coefficients[1u], Bound(1, precision));
            ARIADNE_TESTING_PROVE(refines(Bound(Dyadic(-1) / Dyadic(3), precision), coefficients[3u]));
            ARIADNE_TESTING_PROVE(refines(Bound(Dyadic(2) / Dyadic(15), precision), coefficients[5u]));
            ARIADNE_TESTING_PROVE(refines(Bound(Dyadic(-17) / Dyadic(315), precision), coefficients[7u]));
            ARIADNE_TESTING_PROVE(degree_eight.error().raw() < degree_two.error().raw());
            ARIADNE_TESTING_PROVE(degree_eight.error().raw() < Raw(0.001953125_x, precision));
            const Bound crossing(-0.5_x, 1, precision);
            const Raw centre(0.25_x, precision);
            const Approx coarse(Tanh{}, crossing, centre, 2u);
            const Approx fine(Tanh{}, crossing, centre, 8u);
            const Approx unsplit(Tanh{}, crossing, centre, 8u, 0u);
            ARIADNE_TESTING_PROVE(fine.error().raw() < coarse.error().raw());
            ARIADNE_TESTING_PROVE(fine.error().raw() < Raw(0.015625_x, precision));
            ARIADNE_TESTING_PROVE(fine.error().raw() < unsplit.error().raw());
            for (const Raw& point: {Raw(-0.5_x, precision), Raw(-0.25_x, precision),
                                    zero, centre, Raw(0.5_x, precision), Raw(1, precision)}) {
                const Bound argument(point);
                ARIADNE_TESTING_PROVE(refines(tanh(argument), fine.evaluate(argument)));
            }
            const Bound subinterval(-0.25_x, 0.5_x, precision);
            ARIADNE_TESTING_PROVE(refines(tanh(subinterval), fine.evaluate(subinterval)));
            // A singleton has no truncation error, including for nonzero centres.
            const Approx singleton(Tanh{}, Bound(centre), centre, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.error().raw(), zero);
            ARIADNE_TESTING_EXPECT_SAME(singleton.evaluate(Bound(centre)), tanh(Bound(centre)));
            // Positive and negative saturated regions use the same certificate.
            for (const Int sign: {-1, 1}) {
                const Raw lower(sign < 0 ? -3 : 2, precision);
                const Raw upper(sign < 0 ? -2 : 3, precision);
                const Raw middle(sign < 0 ? -2.5_x : 2.5_x, precision);
                const Approx saturated(Tanh{}, Bound(lower, upper), middle, 8u);
                ARIADNE_TESTING_PROVE(saturated.error().raw() < Raw(0.015625_x, precision));
                ARIADNE_TESTING_PROVE(refines(tanh(Bound(lower)), saturated.evaluate(Bound(lower))));
                ARIADNE_TESTING_PROVE(refines(tanh(Bound(upper)), saturated.evaluate(Bound(upper))));
            }
            ARIADNE_TESTING_EXPECT_EXCEPTION(Approx(Tanh{}, crossing, Raw(2, precision), 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(Approx(Tanh{}, crossing, centre, 33u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(Approx(Tanh{}, crossing, centre, 2u, 9u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(fine.evaluate(Bound(-1, 0, precision)));
        };
        check(DoublePrecision());
        check(MultiplePrecision(128_bits));
    }

    //! \brief Verify the common approximation API with independent analytic coefficients.
    Void test_validated_taylor_approximation_operators() {
        const auto check = [this]<class PR>(PR precision) {
            using Raw = RawFloat<PR>;
            using Bound = FloatBounds<PR>;
            using Approx = ValidatedTaylorSeries<PR>;
            const Raw zero(0, precision);
            const Bound domain(-0.5_x, 0.5_x, precision);
            const auto atan_series = validated_taylor_approximation(Atan{}, domain, zero, 8u);
            const auto exp_series = validated_taylor_approximation(Exp{}, domain, zero, 8u);
            const auto sin_series = validated_taylor_approximation(Sin{}, domain, zero, 8u);
            const auto cos_series = validated_taylor_approximation(Cos{}, domain, zero, 8u);
            const auto square_series = validated_taylor_approximation(Sqr{}, domain, zero, 2u);
            static_assert(Same<decltype(atan_series), const Approx>);
            static_assert(Same<decltype(exp_series), const Approx>);
            static_assert(Same<decltype(sin_series), const Approx>);
            static_assert(Same<decltype(cos_series), const Approx>);
            static_assert(!CertifiedTaylorSeriesOperator<Log>);
            static_assert(!CertifiedTaylorSeriesOperator<Tan>);
            static_assert(!CertifiedTaylorSeriesOperator<Asin>);
            const auto rational = [precision](Int numerator, Int denominator) {
                return Bound(Dyadic(numerator) / Dyadic(denominator), precision);
            };
            for (SizeType k = 0u; k <= 8u; k += 2u) {
                ARIADNE_TESTING_EXPECT_SAME(atan_series.coefficients()[k], Bound(0, precision));
                ARIADNE_TESTING_EXPECT_SAME(sin_series.coefficients()[k], Bound(0, precision));
            }
            for (SizeType k = 1u; k < 8u; k += 2u) {
                ARIADNE_TESTING_EXPECT_SAME(cos_series.coefficients()[k], Bound(0, precision));
            }
            ARIADNE_TESTING_EXPECT_SAME(atan_series.coefficients()[1u], Bound(1, precision));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 3), atan_series.coefficients()[3u]));
            ARIADNE_TESTING_PROVE(refines(rational(1, 5), atan_series.coefficients()[5u]));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 7), atan_series.coefficients()[7u]));
            ARIADNE_TESTING_EXPECT_SAME(exp_series.coefficients()[0u], Bound(1, precision));
            ARIADNE_TESTING_EXPECT_SAME(exp_series.coefficients()[1u], Bound(1, precision));
            ARIADNE_TESTING_PROVE(refines(rational(1, 720), exp_series.coefficients()[6u]));
            ARIADNE_TESTING_PROVE(refines(rational(1, 40320), exp_series.coefficients()[8u]));
            ARIADNE_TESTING_EXPECT_SAME(sin_series.coefficients()[1u], Bound(1, precision));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 6), sin_series.coefficients()[3u]));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 5040), sin_series.coefficients()[7u]));
            ARIADNE_TESTING_EXPECT_SAME(cos_series.coefficients()[0u], Bound(1, precision));
            ARIADNE_TESTING_EXPECT_SAME(cos_series.coefficients()[2u], Bound(-0.5_x, precision));
            ARIADNE_TESTING_PROVE(refines(rational(1, 40320), cos_series.coefficients()[8u]));
            ARIADNE_TESTING_EXPECT_EQUAL(square_series.error().raw(), zero);
            ARIADNE_TESTING_EXPECT_SAME(square_series.coefficients()[2u], Bound(1, precision));

            // Independently evaluate each scalar function at exact points.
            // These are diagnostics, not the proof of the uniform certificate.
            for (const Raw& point: {Raw(-0.5_x, precision), Raw(-0.25_x, precision),
                                    zero, Raw(0.25_x, precision), Raw(0.5_x, precision)}) {
                const Bound argument(point);
                ARIADNE_TESTING_PROVE(refines(atan(argument), atan_series.evaluate(argument)));
                ARIADNE_TESTING_PROVE(refines(exp(argument), exp_series.evaluate(argument)));
                ARIADNE_TESTING_PROVE(refines(sin(argument), sin_series.evaluate(argument)));
                ARIADNE_TESTING_PROVE(refines(cos(argument), cos_series.evaluate(argument)));
                ARIADNE_TESTING_EXPECT_SAME(square_series.evaluate(argument), sqr(argument));
            }
            const auto atan_low = validated_taylor_approximation(Atan{}, domain, zero, 2u);
            const auto exp_low = validated_taylor_approximation(Exp{}, domain, zero, 2u);
            const auto sin_low = validated_taylor_approximation(Sin{}, domain, zero, 2u);
            const auto cos_low = validated_taylor_approximation(Cos{}, domain, zero, 2u);
            ARIADNE_TESTING_PROVE(atan_series.error().raw() < atan_low.error().raw());
            ARIADNE_TESTING_PROVE(exp_series.error().raw() < exp_low.error().raw());
            ARIADNE_TESTING_PROVE(sin_series.error().raw() < sin_low.error().raw());
            ARIADNE_TESTING_PROVE(cos_series.error().raw() < cos_low.error().raw());

            // Nonzero centres and radii greater than one must retain the
            // radius^(n+1) factor in the Lagrange certificate.
            const Raw centre(0.25_x, precision);
            const Bound wide(-1, 2, precision);
            const auto wide_exp = validated_taylor_approximation(Exp{}, wide, centre, 8u);
            const auto wide_atan = validated_taylor_approximation(Atan{}, wide, centre, 8u);
            ARIADNE_TESTING_PROVE(refines(exp(Bound(2, precision)), wide_exp.evaluate(Bound(2, precision))));
            ARIADNE_TESTING_PROVE(refines(atan(Bound(-1, precision)), wide_atan.evaluate(Bound(-1, precision))));
            const auto singleton = validated_taylor_approximation(Cos{}, Bound(centre), centre, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.error().raw(), zero);
            ARIADNE_TESTING_EXPECT_SAME(singleton.evaluate(Bound(centre)), cos(Bound(centre)));
        };
        check(DoublePrecision());
        check(MultiplePrecision(128_bits));
    }

    Void test_polynomial_series() {
        IntervalDomainType domain(-1, 1);
        TaylorSeries<FloatDPBounds> empty_series(domain, 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_series.degree(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_series.expansion().size(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_series.error().raw(), FloatDP(0, dp));
        TaylorSeries<FloatDPBounds> square(Sqr(), domain, FloatDP(0, dp), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(square.degree(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(square[0u], FloatDP(0, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(square[1u], FloatDP(0, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(square[2u], FloatDP(1, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(square.error().raw(), FloatDP(0, dp));
        square.sweep(FloatDP(0, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(square[2u], FloatDP(1, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(square.error().raw(), FloatDP(0, dp));
        square.sweep(FloatDP(1, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(square[2u], FloatDP(0, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(square.error().raw(), FloatDP(1, dp));
        TaylorSeries<FloatDPBounds> constant(Sqr(), IntervalDomainType(2, 2), FloatDP(2, dp), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(constant[0u], FloatDP(4, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(constant.error().raw(), FloatDP(0, dp));
        std::ostringstream text;
        text << square;
        ARIADNE_TESTING_PROVE(text.str().find("TS(") == 0u);
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_taylor_series");
    ARIADNE_TESTING_ADD_TEST(TestTaylorSeries, test_polynomial_series);
    ARIADNE_TESTING_ADD_TEST(TestTaylorSeries, test_validated_tanh_taylor_approximation);
    ARIADNE_TESTING_ADD_TEST(TestTaylorSeries, test_validated_taylor_approximation_operators);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
