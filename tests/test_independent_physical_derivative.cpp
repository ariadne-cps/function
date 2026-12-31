/***************************************************************************
 *            test_independent_physical_derivative.cpp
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

/** @file tests/test_independent_physical_derivative.cpp
 *  @brief Qualify independent physical value and derivative certificates.
 */

#include "algebra/algebra.hpp"
#include "function/chebyshev_model.hpp"
#include "function/polynomial_approximation.hpp"
#include "function/scaled_function_patch.hpp"
#include "function/taylor_model.hpp"
#include "function/taylor_multifunction.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

//! \brief A common semantic regression for the eight active validated backends.
//! \details Derive the exact inner polynomial, not an enclosure of a
//! transcendental value. Certify the known analytic outer derivative separately.
template<class M>
class TestIndependentPhysicalDerivative : public Testing::ContextFixture {
    using F = typename M::RawFloatType;
    using B = Bounds<F>;
    using S = ScaledFunctionPatch<M>;
    using PR = typename M::PrecisionType;
    PR _precision;

    //! \brief Construct an exact dyadic argument on each physical chart.
    S argument(const BoxDomainType& domain) const {
        const Sweeper<F> policy = GradedSweeper<F>(_precision, 8u);
        const S x = S::coordinate(domain, 0u, policy);
        const S y = S::coordinate(domain, 1u, policy);
        return (x + y + x * y) / B(8u, _precision);
    }

    //! \brief Check enclosure at independent physical points and exclude vacuous bounds.
    template<class Reference>
    void check_points(const S& patch, const Reference& reference, bool child) {
        const auto pr = _precision;
        const B native(cast_singleton(patch.range()));
        for (unsigned sample = 0u; sample != 3u; ++sample) {
            const B x = child ? B(-1, pr) + B(sample, pr) / B(2u, pr)
                              : B(-1, pr) + B(sample, pr);
            const B y = B(-0.5_x, pr) + B(sample, pr);
            const Vector<B> point{x, y};
            const B u = (x + y + x * y) / B(8u, pr);
            const B expected = reference(u, y);
            const auto evaluation = patch(point);
            const B actual = [&]() -> B {
                if constexpr (Same<decltype(evaluation), const B>) {
                    return evaluation;
                } else {
                    return B(cast_singleton(evaluation));
                }
            }();
            ARIADNE_TESTING_PROVE(refines(expected, actual));
            ARIADNE_TESTING_PROVE(refines(expected, native));
            const B width = B(actual.upper_raw()) - B(actual.lower_raw());
            ARIADNE_TESTING_PROVE(width.upper_raw() < F(0.125_x, pr));
        }
    }

    //! \brief Exercise independently certified derivatives and their restrictions.
    template<class OP, class OuterDerivative, class Reference>
    void check_workload(OP op, const OuterDerivative& outer_derivative,
                        const Reference& derivative_reference) {
        const auto pr = _precision;
        const BoxDomainType parent{
            {    -1,     1},
            {-0.5_x, 1.5_x}
        };
        const BoxDomainType child{
            {    -1,     0},
            {-0.5_x, 1.5_x}
        };
        const S u_parent = argument(parent);
        const S u_child = argument(child);
        const auto value_reference = [&](const B& u, const B&) -> B { return op(u); };
        const auto chain_reference = [&](const B& u, const B& y) -> B {
            return derivative_reference(u) * (B(1u, pr) + y) / B(8u, pr);
        };
        for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev}) {
            const auto build_value = [&](const S& u) {
                return approximate(op, u, method, 4u, 4u, BoundingMethod::Bernstein, 0u);
            };
            const auto build_derivative = [&](const S& u) -> S {
                const S factor = checked_derivative(u, 0u);
                return outer_derivative(u, method) * factor;
            };
            const S value_parent = build_value(u_parent);
            const S value_child = build_value(u_child);
            const S derivative_parent = build_derivative(u_parent);
            const S derivative_child = build_derivative(u_child);
            const S restricted_derivative = restriction(derivative_parent, child);
            // Neither value enclosure has a certified derivative merely
            // because it has a certified uniform value remainder.
            ARIADNE_TESTING_PROVE(value_parent.error().raw() > F(0u, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(checked_derivative(value_parent, 0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(checked_derivative(value_child, 0u));
            ARIADNE_TESTING_EXPECT_EQUAL(value_parent.domain(), parent);
            ARIADNE_TESTING_EXPECT_EQUAL(value_child.domain(), child);
            ARIADNE_TESTING_EXPECT_EQUAL(derivative_parent.domain(), parent);
            ARIADNE_TESTING_EXPECT_EQUAL(derivative_child.domain(), child);
            ARIADNE_TESTING_EXPECT_EQUAL(restricted_derivative.domain(), child);
            for (const S* patch: {&value_parent, &value_child, &derivative_parent,
                                  &derivative_child, &restricted_derivative}) {
                ARIADNE_TESTING_PROVE(patch->precision() == pr);
                ARIADNE_TESTING_PROVE(patch->degree() <= 8u);
            }
            check_points(value_parent, value_reference, false);
            check_points(value_child, value_reference, true);
            check_points(derivative_parent, chain_reference, false);
            check_points(derivative_child, chain_reference, true);
            check_points(restricted_derivative, chain_reference, true);
        }
    }

  public:
    //! \brief Use one selected native precision per fixture.
    TestIndependentPhysicalDerivative(Testing::Context& context, PR precision)
        : Testing::ContextFixture(context), _precision(precision) {}

    //! \brief exp'(u)=exp(u), sin'(u)=cos(u).
    void test_exp_and_sin() {
        const auto outer = [](auto op) {
            return [op](const S& u, ApproximationMethod method) {
                return approximate(op, u, method, 6u, 4u, BoundingMethod::Bernstein, 0u);
            };
        };
        check_workload(Exp{}, outer(Exp{}), Exp{});
        check_workload(Sin{}, outer(Cos{}), Cos{});
    }

    //! \brief Certify tanh' independently via the analytic identity 1-tanh^2.
    //! \details The auxiliary tanh is newly constructed for the derivative,
    //! at a different degree from the value model. Squaring propagates its
    //! validated value error; no derivative of that error is taken.
    void test_tanh() {
        const auto outer = [this](const S& u, ApproximationMethod method) {
            const S t = approximate(Tanh{}, u, method, 6u, 4u, BoundingMethod::Bernstein, 0u);
            const S one = S::constant(u.domain(), B(1u, _precision), u.properties());
            return one - t * t;
        };
        const auto reference = [this](const B& u) -> B {
            const B t = tanh(u);
            return B(1u, _precision) - sqr(t);
        };
        check_workload(Tanh{}, outer, reference);
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_independent_physical_derivative");
    auto taylor_bounds_dp = Ariadne::Testing::fixture_variant<TestIndependentPhysicalDerivative<ValidatedBoundsTaylorModelDP>>(
        ariadne_test_suite, "taylor-bounds-dp", [](Ariadne::Testing::Context& context) {
            return TestIndependentPhysicalDerivative<ValidatedBoundsTaylorModelDP>(context, dp);
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(taylor_bounds_dp, test_exp_and_sin);
    ARIADNE_TESTING_ADD_VARIANT_TEST(taylor_bounds_dp, test_tanh);
    auto taylor_bounds_mp = Ariadne::Testing::fixture_variant<TestIndependentPhysicalDerivative<ValidatedBoundsTaylorModelMP>>(
        ariadne_test_suite, "taylor-bounds-mp", [](Ariadne::Testing::Context& context) {
            return TestIndependentPhysicalDerivative<ValidatedBoundsTaylorModelMP>(context, MultiplePrecision(128u));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(taylor_bounds_mp, test_exp_and_sin);
    ARIADNE_TESTING_ADD_VARIANT_TEST(taylor_bounds_mp, test_tanh);
    auto chebyshev_bounds_dp = Ariadne::Testing::fixture_variant<TestIndependentPhysicalDerivative<ValidatedBoundsChebyshevModelDP>>(
        ariadne_test_suite, "chebyshev-bounds-dp", [](Ariadne::Testing::Context& context) {
            return TestIndependentPhysicalDerivative<ValidatedBoundsChebyshevModelDP>(context, dp);
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(chebyshev_bounds_dp, test_exp_and_sin);
    ARIADNE_TESTING_ADD_VARIANT_TEST(chebyshev_bounds_dp, test_tanh);
    auto chebyshev_bounds_mp = Ariadne::Testing::fixture_variant<TestIndependentPhysicalDerivative<ValidatedBoundsChebyshevModelMP>>(
        ariadne_test_suite, "chebyshev-bounds-mp", [](Ariadne::Testing::Context& context) {
            return TestIndependentPhysicalDerivative<ValidatedBoundsChebyshevModelMP>(context, MultiplePrecision(128u));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(chebyshev_bounds_mp, test_exp_and_sin);
    ARIADNE_TESTING_ADD_VARIANT_TEST(chebyshev_bounds_mp, test_tanh);
    auto taylor_interval_dp = Ariadne::Testing::fixture_variant<TestIndependentPhysicalDerivative<ValidatedIntervalTaylorModelDP>>(
        ariadne_test_suite, "taylor-interval-dp", [](Ariadne::Testing::Context& context) {
            return TestIndependentPhysicalDerivative<ValidatedIntervalTaylorModelDP>(context, dp);
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(taylor_interval_dp, test_exp_and_sin);
    ARIADNE_TESTING_ADD_VARIANT_TEST(taylor_interval_dp, test_tanh);
    auto taylor_interval_mp = Ariadne::Testing::fixture_variant<TestIndependentPhysicalDerivative<ValidatedIntervalTaylorModelMP>>(
        ariadne_test_suite, "taylor-interval-mp", [](Ariadne::Testing::Context& context) {
            return TestIndependentPhysicalDerivative<ValidatedIntervalTaylorModelMP>(context, MultiplePrecision(128u));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(taylor_interval_mp, test_exp_and_sin);
    ARIADNE_TESTING_ADD_VARIANT_TEST(taylor_interval_mp, test_tanh);
    auto chebyshev_interval_dp = Ariadne::Testing::fixture_variant<TestIndependentPhysicalDerivative<ValidatedIntervalChebyshevModelDP>>(
        ariadne_test_suite, "chebyshev-interval-dp", [](Ariadne::Testing::Context& context) {
            return TestIndependentPhysicalDerivative<ValidatedIntervalChebyshevModelDP>(context, dp);
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(chebyshev_interval_dp, test_exp_and_sin);
    ARIADNE_TESTING_ADD_VARIANT_TEST(chebyshev_interval_dp, test_tanh);
    auto chebyshev_interval_mp = Ariadne::Testing::fixture_variant<TestIndependentPhysicalDerivative<ValidatedIntervalChebyshevModelMP>>(
        ariadne_test_suite, "chebyshev-interval-mp", [](Ariadne::Testing::Context& context) {
            return TestIndependentPhysicalDerivative<ValidatedIntervalChebyshevModelMP>(context, MultiplePrecision(128u));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(chebyshev_interval_mp, test_exp_and_sin);
    ARIADNE_TESTING_ADD_VARIANT_TEST(chebyshev_interval_mp, test_tanh);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
