/***************************************************************************
 *            test_bernstein_model.cpp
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

/** @file test_bernstein_model.cpp
 *  @brief Native Bernstein model storage, chart and uniform remainder.
 */

#include "function/bernstein_model.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestBernsteinModel : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    //! \brief Verify the chart, native coefficients and separate remainder in all validated backends.
    void test_native_representation() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = Bounds<F>;
            using Poly = typename M::PolynomialType;
            using E = typename M::ErrorType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(2u, 0u, policy);
            const M y = M::coordinate(2u, 1u, policy);
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            static_assert(Same<typename Poly::NumericType, C>);
            static_assert(Same<decltype(evaluate(x, point)), B>);
            ARIADNE_TESTING_EXPECT_SAME((x[MultiIndex{0u, 0u}]), C(-1, pr));
            ARIADNE_TESTING_EXPECT_SAME((x[MultiIndex{1u, 0u}]), C(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x, point), B(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(y, point), B(-0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(x.range()), B(-1, 1, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(x.domain().dimension(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(x.number_of_terms(), 2u);
            ARIADNE_TESTING_PROVE(x.precision() == pr);
            const M product(x.polynomial() * y.polynomial(), E(0.125_x, pr), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(product, point), B(-0.25_x, 0.0_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(product.range()), B(-1.125_x, 1.125_x, pr));
            const auto product_norm = product.norm();
            ARIADNE_TESTING_EXPECT_EQUAL(product_norm.raw(), F(1.125_x, pr));
            const M square(x.polynomial() * x.polynomial(), E(0u, pr), policy);
            ARIADNE_TESTING_EXPECT_SAME((square[MultiIndex{1u, 0u}]), C(-1, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(square, point), B(0.25_x, pr));
            const M uncertain = x.create_constant(B(2, 3, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(uncertain, point), B(2, 3, pr));
            ARIADNE_TESTING_EXPECT_SAME((uncertain[MultiIndex{0u, 0u}]), C(2, 3, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(uncertain.error().raw(), F(0u, pr));
            const M scaled = M::scaling(2u, 0u, IntervalDomainType(2, 6), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(scaled, point), B(5u, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(scaled.range()), B(2, 6, pr));
            // Adjacent DP endpoints need not have a representable DP midpoint.
            const FloatDP lo(1u, dp);
            const FloatDP hi(0x1.0000000000001p0_x, dp);
            const M narrow = M::scaling(1u, 0u, IntervalDomainType(lo, hi), policy);
            ARIADNE_TESTING_EXPECT_SAME((narrow[MultiIndex{0u}]), C(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME((narrow[MultiIndex{1u}]), C(0x1.0000000000001p0_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(narrow.range()), B(1.0_x, 0x1.0000000000001p0_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(narrow, Vector<B>{B(-1, pr)}), B(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(narrow, Vector<B>{B(1u, pr)}), B(0x1.0000000000001p0_x, pr));
            const M singleton = M::scaling(2u, 0u, IntervalDomainType(3, 3), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(singleton, point), B(3u, pr));
            const M nullary = M::constant(0u, B(2u, pr), policy).create_ball(E(0.25_x, pr));
            const Vector<B> empty_point(0u, B(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(nullary, empty_point), B(-0.25_x, 0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(nullary.range()), B(-0.25_x, 0.25_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(M::coordinate(2u, 2u, policy));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(x, Vector<B>{B(0u, pr)}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(x, Vector<B>{B(-2, pr), B(0u, pr)}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(M::constant(1u, B(2, 1, pr), policy));
            M edited = x;
            edited.set_coefficient(MultiIndex{1u, 0u}, C(3u, pr));
            ARIADNE_TESTING_EXPECT_SAME((x[MultiIndex{1u, 0u}]), C(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(edited, point), B(2u, pr));
            if constexpr (Same<F, FloatMP>) {
                const auto other_precision = MultiplePrecision(256u);
                const Sweeper<F> other_policy = TrivialSweeper<F>(other_precision);
                ARIADNE_TESTING_EXPECT_EXCEPTION(M(Poly(2u, pr), E(0u, pr), other_policy));
                ARIADNE_TESTING_EXPECT_EXCEPTION(M(Poly(2u, pr), E(0u, other_precision), policy));
                ARIADNE_TESTING_EXPECT_EXCEPTION(x.create_constant(B(1u, other_precision)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(x, Vector<B>{B(0u, other_precision), B(0u, other_precision)}));
                ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(nullary, Vector<B>(0u, B(0u, other_precision))));
            }
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_bernstein_model");
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_native_representation);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
