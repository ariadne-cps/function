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
            using Approx = ValidatedTanhTaylorApproximation<PR>;
            const Bound symmetric(-0.5_x, 0.5_x, precision);
            const Raw zero(0, precision);
            const Approx degree_two(symmetric, zero, 2u);
            const Approx degree_eight(symmetric, zero, 8u);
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
            const Approx coarse(crossing, centre, 2u);
            const Approx fine(crossing, centre, 8u);
            const Approx unsplit(crossing, centre, 8u, 0u);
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
            const Approx singleton(Bound(centre), centre, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.error().raw(), zero);
            ARIADNE_TESTING_EXPECT_SAME(singleton.evaluate(Bound(centre)), tanh(Bound(centre)));
            // Positive and negative saturated regions use the same certificate.
            for (const Int sign: {-1, 1}) {
                const Raw lower(sign < 0 ? -3 : 2, precision);
                const Raw upper(sign < 0 ? -2 : 3, precision);
                const Raw middle(sign < 0 ? -2.5_x : 2.5_x, precision);
                const Approx saturated(Bound(lower, upper), middle, 8u);
                ARIADNE_TESTING_PROVE(saturated.error().raw() < Raw(0.015625_x, precision));
                ARIADNE_TESTING_PROVE(refines(tanh(Bound(lower)), saturated.evaluate(Bound(lower))));
                ARIADNE_TESTING_PROVE(refines(tanh(Bound(upper)), saturated.evaluate(Bound(upper))));
            }
            ARIADNE_TESTING_EXPECT_EXCEPTION(Approx(crossing, Raw(2, precision), 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(Approx(crossing, centre, 33u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(Approx(crossing, centre, 2u, 9u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(fine.evaluate(Bound(-1, 0, precision)));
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
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
