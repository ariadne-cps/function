/***************************************************************************
 *            test_polynomial_approximation.cpp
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

#include "algebra/polynomial.hpp"
#include "algebra/polynomial.tpl.hpp"
#include "algebra/series.hpp"
#include "function/chebyshev_model.hpp"
#include "function/polynomial_approximation.hpp"
#include "function/polynomial_model_conversion.hpp"
#include "function/taylor_function.hpp"
#include "function/taylor_model.hpp"
#include "function/taylor_multifunction.hpp"
#include "numeric/numeric.hpp"

#include "ariadne-function.hpp"
#include "ariadne-testing.hpp"
using namespace Ariadne;

class TestPolynomialApproximation : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    //! \brief Independent analytic coefficients and uniform truncation certificates.
    Void test_taylor_certificate() {
        const auto check = [this]<class PR>(PR precision) {
            using Raw = RawFloat<PR>;
            using Bound = FloatBounds<PR>;
            const Raw zero(0, precision);
            const Bound symmetric(-0.5_x, 0.5_x, precision);
            const auto rational = [precision](Int numerator, Int denominator) {
                return Bound(Dyadic(numerator) / Dyadic(denominator), precision);
            };
            const Series<Bound> t{Tanh{}, Bound(zero)};
            const Series<Bound> a{Atan{}, Bound(zero)};
            const Series<Bound> logistic{Sigmoid{}, Bound(zero)};
            const Series<Bound> softplus_series{Softplus{}, Bound(zero)};
            const Series<Bound> e{Exp{}, Bound(zero)};
            const Series<Bound> s{Sin{}, Bound(zero)};
            const Series<Bound> c{Cos{}, Bound(zero)};
            const Series<Bound> q{Sqr{}, Bound(zero)};
            // Materialize the coefficients before assertions; extending a
            // lazy Series can invalidate references into its storage.
            t.coefficients(8u);
            a.coefficients(8u);
            logistic.coefficients(8u);
            softplus_series.coefficients(8u);
            e.coefficients(8u);
            s.coefficients(8u);
            c.coefficients(8u);
            q.coefficients(2u);
            // Numeric's interval sine is evaluated as cos(x-pi/2).
            // The enclosure of pi can widen even the value at zero.
            // Test the analytic parity and a tight absolute width bound,
            // not an unsupported requirement of exact singleton storage.
            const Bound exact_zero(zero);
            const Raw trig_tolerance = pow(Bound(0.5_x, precision), Nat(48u)).upper_raw();
            for (DegreeType k = 0u; k <= 8u; k += 2u) {
                ARIADNE_TESTING_EXPECT_SAME(t[k], Bound(0, precision));
                ARIADNE_TESTING_EXPECT_SAME(a[k], Bound(0, precision));
                ARIADNE_TESTING_PROVE(refines(exact_zero, s[k]));
                ARIADNE_TESTING_PROVE(mag(s[k]).raw() <= trig_tolerance);
            }
            for (DegreeType k = 1u; k < 8u; k += 2u) {
                ARIADNE_TESTING_PROVE(refines(exact_zero, c[k]));
                ARIADNE_TESTING_PROVE(mag(c[k]).raw() <= trig_tolerance);
            }
            ARIADNE_TESTING_EXPECT_SAME(t[1u], Bound(1, precision));
            ARIADNE_TESTING_EXPECT_SAME(a[1u], Bound(1, precision));
            ARIADNE_TESTING_EXPECT_SAME(e[0u], Bound(1, precision));
            ARIADNE_TESTING_EXPECT_SAME(e[1u], Bound(1, precision));
            ARIADNE_TESTING_EXPECT_SAME(s[1u], Bound(1, precision));
            ARIADNE_TESTING_EXPECT_SAME(c[0u], Bound(1, precision));
            ARIADNE_TESTING_EXPECT_SAME(c[2u], Bound(-0.5_x, precision));
            ARIADNE_TESTING_EXPECT_SAME(q[2u], Bound(1, precision));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 3), t[3u]));
            ARIADNE_TESTING_PROVE(refines(rational(2, 15), t[5u]));
            ARIADNE_TESTING_PROVE(refines(rational(-17, 315), t[7u]));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 3), a[3u]));
            ARIADNE_TESTING_PROVE(refines(rational(1, 5), a[5u]));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 7), a[7u]));
            ARIADNE_TESTING_PROVE(refines(rational(1, 720), e[6u]));
            ARIADNE_TESTING_PROVE(refines(rational(1, 40320), e[8u]));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 6), s[3u]));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 5040), s[7u]));
            ARIADNE_TESTING_PROVE(refines(rational(1, 40320), c[8u]));
            // Independent coefficients from sigmoid(t)=1/2+t/4-t^3/48+...
            // and softplus'(t)=sigmoid(t).
            ARIADNE_TESTING_PROVE(refines(Bound(0.5_x, precision), logistic[0u]));
            ARIADNE_TESTING_PROVE(refines(Bound(0.25_x, precision), logistic[1u]));
            ARIADNE_TESTING_PROVE(refines(exact_zero, logistic[2u]));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 48), logistic[3u]));
            ARIADNE_TESTING_PROVE(refines(rational(1, 480), logistic[5u]));
            ARIADNE_TESTING_PROVE(refines(log(Bound(2, precision)), softplus_series[0u]));
            ARIADNE_TESTING_PROVE(refines(Bound(0.5_x, precision), softplus_series[1u]));
            ARIADNE_TESTING_PROVE(refines(Bound(0.125_x, precision), softplus_series[2u]));
            ARIADNE_TESTING_PROVE(refines(exact_zero, softplus_series[3u]));
            ARIADNE_TESTING_PROVE(refines(rational(-1, 192), softplus_series[4u]));
            ARIADNE_TESTING_PROVE(refines(rational(1, 2880), softplus_series[6u]));
            const auto check_decreasing = [&]<class OP>(OP op) {
                const auto coarse = certified_taylor_truncation_error(op, symmetric, zero, 2u);
                const auto fine = certified_taylor_truncation_error(op, symmetric, zero, 8u);
                ARIADNE_TESTING_PROVE(fine.raw() < coarse.raw());
                return fine;
            };
            const auto symmetric_error = check_decreasing(Tanh{});
            check_decreasing(Atan{});
            check_decreasing(Sigmoid{});
            check_decreasing(Softplus{});
            check_decreasing(Exp{});
            check_decreasing(Sin{});
            check_decreasing(Cos{});
            ARIADNE_TESTING_PROVE(symmetric_error.raw() < Raw(0.001953125_x, precision));
            const Bound crossing(-0.5_x, 1, precision);
            const Raw centre(0.25_x, precision);
            const auto coarse = certified_taylor_truncation_error(Tanh{}, crossing, centre, 2u);
            const auto fine = certified_taylor_truncation_error(Tanh{}, crossing, centre, 8u);
            const auto unsplit = certified_taylor_truncation_error(Tanh{}, crossing, centre, 8u, 0u);
            ARIADNE_TESTING_PROVE(fine.raw() < coarse.raw());
            ARIADNE_TESTING_PROVE(fine.raw() < Raw(0.015625_x, precision));
            ARIADNE_TESTING_PROVE(fine.raw() < unsplit.raw());
            const auto square_error = certified_taylor_truncation_error(Sqr{}, symmetric, zero, 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(square_error.raw(), zero);
            const auto singleton = certified_taylor_truncation_error(Tanh{}, Bound(centre), centre, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.raw(), zero);
            ARIADNE_TESTING_EXPECT_EQUAL(certified_taylor_truncation_error(Sigmoid{}, Bound(centre), centre, 0u).raw(), zero);
            ARIADNE_TESTING_EXPECT_EQUAL(certified_taylor_truncation_error(Softplus{}, Bound(centre), centre, 0u).raw(), zero);
            const auto singleton_cos = certified_taylor_truncation_error(Cos{}, Bound(centre), centre, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton_cos.raw(), zero);
            for (const Int sign: {-1, 1}) {
                const Raw lower(sign < 0 ? -3 : 2, precision);
                const Raw upper(sign < 0 ? -2 : 3, precision);
                const Raw middle(sign < 0 ? -2.5_x : 2.5_x, precision);
                const auto saturated = certified_taylor_truncation_error(Tanh{}, Bound(lower, upper), middle, 8u);
                ARIADNE_TESTING_PROVE(saturated.raw() < Raw(0.015625_x, precision));
            }
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(Tanh{}, crossing, Raw(2, precision), 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(Tanh{}, crossing, centre, 33u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(Tanh{}, crossing, centre, 2u, 9u));
        };
        check(DoublePrecision());
        check(MultiplePrecision(128_bits));
        static_assert(CertifiedTaylorOperator<Log>);
        static_assert(CertifiedTaylorOperator<Rec>);
        static_assert(CertifiedTaylorOperator<Tan>);
        static_assert(CertifiedTaylorOperator<Asin>);
        static_assert(CertifiedTaylorOperator<Acos>);
    }

    //! \brief Validate interpolation coefficients and the independent analytic remainder.
    Void test_chebyshev_interpolation() {
        const auto check = [this]<class PR>(PR precision) {
            using Raw = RawFloat<PR>;
            using Bound = FloatBounds<PR>;
            const Bound asymmetric(-0.5_x, 1, precision);
            const Bound midpoint(0.25_x, precision);
            const Bound radius(0.75_x, precision);
            const auto square = certified_chebyshev_interpolation(Sqr{}, asymmetric, 2u);
            ARIADNE_TESTING_EXPECT_SAME(square.domain, asymmetric);
            ARIADNE_TESTING_EXPECT_EQUAL(square.remainder.raw(), Raw(0, precision));
            ARIADNE_TESTING_EXPECT_EQUAL(square.polynomial.degree(), 2u);
            // (1/4 + 3t/4)^2 = 11/32 + 3/8 T_1(t) + 9/32 T_2(t).
            ARIADNE_TESTING_PROVE(refines(Bound(0.34375_x, precision), square.polynomial[MultiIndex{0u}]));
            ARIADNE_TESTING_PROVE(refines(Bound(0.375_x, precision), square.polynomial[MultiIndex{1u}]));
            ARIADNE_TESTING_PROVE(refines(Bound(0.28125_x, precision), square.polynomial[MultiIndex{2u}]));
            // Even and odd node counts, including the supported maximum:
            // oversampling an exact quadratic must retain its three analytic
            // coefficients and enclose zero in every higher mode. This also
            // exercises all quadrant/reflection cases in the DCT phase table.
            const Raw width_limit = pow(Bound(0.5_x, precision), Nat(30u)).upper_raw();
            for (const DegreeType requested_degree: {DegreeType{3u}, DegreeType{32u}}) {
                const auto interpolated = certified_chebyshev_interpolation(Sqr{}, asymmetric, requested_degree, 0u);
                ARIADNE_TESTING_EXPECT_EQUAL(interpolated.remainder.raw(), Raw(0, precision));
                for (DegreeType k = 0u; k <= requested_degree; ++k) {
                    const Bound coefficient = interpolated.polynomial[MultiIndex{k}];
                    const Bound expected(k == 0u ? 0.34375_x : k == 1u ? 0.375_x
                                                           : k == 2u   ? 0.28125_x
                                                                       : 0.0_x,
                                         precision);
                    ARIADNE_TESTING_PROVE(refines(expected, coefficient));
                    ARIADNE_TESTING_PROVE((Bound(coefficient.upper_raw()) - Bound(coefficient.lower_raw())).upper_raw() <= width_limit);
                }
            }
            const auto monomial = square.polynomial.to_monomial();
            const auto check_operator = [&]<class OP>(OP op) {
                const auto coarse = certified_chebyshev_interpolation(op, asymmetric, 2u);
                const auto fine = certified_chebyshev_interpolation(op, asymmetric, 8u);
                ARIADNE_TESTING_PROVE(fine.remainder.raw() <= coarse.remainder.raw());
                for (const Raw& t: {Raw(-1, precision), Raw(-0.5_x, precision), Raw(0, precision),
                                    Raw(0.5_x, precision), Raw(1, precision)}) {
                    const Vector<Bound> point{Bound(t)};
                    const Bound expected = op(midpoint + radius * Bound(t));
                    const Bound actual = evaluate(fine.polynomial, point) + Bound(-fine.remainder.raw(), fine.remainder.raw());
                    ARIADNE_TESTING_PROVE(refines(expected, actual));
                }
            };
            for (const Raw& t: {Raw(-1, precision), Raw(-0.5_x, precision), Raw(0, precision),
                                Raw(0.5_x, precision), Raw(1, precision)}) {
                const Vector<Bound> point{Bound(t)};
                ARIADNE_TESTING_PROVE(refines(sqr(midpoint + radius * Bound(t)), evaluate(monomial, point)));
            }
            check_operator(Tanh{});
            check_operator(Atan{});
            check_operator(Sigmoid{});
            check_operator(Softplus{});
            check_operator(Exp{});
            check_operator(Sin{});
            check_operator(Cos{});
            check_operator(Sqr{});

            const Bound symmetric(-0.5_x, 0.5_x, precision);
            const auto interpolant = certified_chebyshev_interpolation(Exp{}, symmetric, 8u);
            const auto taylor = certified_taylor_truncation_error(Exp{}, symmetric, Raw(0, precision), 8u);
            const Bound scaled = Bound(taylor.raw()) * pow(Bound(0.5_x, precision), Nat(8u));
            ARIADNE_TESTING_PROVE(interpolant.remainder.raw() <= scaled.upper_raw());

            const Bound singleton_domain(0.25_x, precision);
            const auto singleton = certified_chebyshev_interpolation(Tanh{}, singleton_domain, 8u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.polynomial.degree(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.remainder.raw(), Raw(0, precision));
            ARIADNE_TESTING_PROVE(refines(tanh(singleton_domain), evaluate(singleton.polynomial, Vector<Bound>{Bound(1, precision)})));

            const Bound wide(-1, 2, precision);
            const auto wide_interpolant = certified_chebyshev_interpolation(Exp{}, wide, 8u);
            const Bound wide_enclosure = evaluate(wide_interpolant.polynomial, Vector<Bound>{Bound(1, precision)}) + Bound(-wide_interpolant.remainder.raw(), wide_interpolant.remainder.raw());
            ARIADNE_TESTING_PROVE(refines(exp(Bound(2, precision)), wide_enclosure));
            const auto constant = certified_chebyshev_interpolation(Sqr{}, asymmetric, 0u);
            const Bound constant_enclosure = evaluate(constant.polynomial, Vector<Bound>{Bound(-1, precision)}) + Bound(-constant.remainder.raw(), constant.remainder.raw());
            ARIADNE_TESTING_PROVE(refines(Bound(0.25_x, precision), constant_enclosure));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_chebyshev_interpolation(Exp{}, asymmetric, 33u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_chebyshev_interpolation(Exp{}, asymmetric, 2u, 9u));
        };
        check(DoublePrecision());
        check(MultiplePrecision(128_bits));
    }

    //! \brief Check composition using the native validated model interface.
    Void test_model_composition() {
        const auto check = [this]<class M>(typename M::PrecisionType precision) {
            using Raw = typename M::RawFloatType;
            using Bound = typename M::ValidatedNumericType;
            using ModelError = typename M::ErrorType;
            const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
            const M unit = M::coordinate(1u, 0u, sweeper);
            const auto constant = [&](const Bound& value) {
                return PolynomialApproximationDetail::model_constant(unit, value);
            };
            const auto argument_for = [&](const Bound& domain) {
                const Bound midpoint(domain.value());
                const Bound half_width = (Bound(domain.upper_raw()) - Bound(domain.lower_raw())) / 2;
                return constant(midpoint) + unit * constant(half_width);
            };
            // Evaluation already returns Bounds for point and Bounds
            // coefficients; only the UpperInterval result needs conversion.
            const auto evaluate_bounds = [](const M& model, const Vector<Bound>& point) -> Bound {
                const auto value = evaluate(model, point);
                if constexpr (Same<decltype(value), const Bound>) {
                    return value;
                } else {
                    return Bound(cast_singleton(value));
                }
            };
            const auto at = [&](const M& model, const Bound& domain, const Bound& point) -> Bound {
                const Bound midpoint(domain.value());
                const Bound half_width = (Bound(domain.upper_raw()) - Bound(domain.lower_raw())) / 2;
                const Bound normalized = half_width.upper_raw() == 0
                                           ? Bound(0, precision)
                                           : (point - midpoint) / half_width;
                return evaluate_bounds(model, Vector<Bound>{normalized});
            };
            const Raw zero(0, precision);
            const Bound symmetric(-0.5_x, 0.5_x, precision);
            const M symmetric_argument = argument_for(symmetric);
            const M saved_argument = symmetric_argument;
            const auto check_operator = [&]<class OP>(OP op, const auto& direct) {
                // Higher-order certificates are checked separately; this matrix exercises native composition.
                const auto result = validated_taylor_approximation(op, symmetric_argument, zero, 4u, 1u);
                static_assert(Same<decltype(result), const M>);
                ARIADNE_TESTING_EXPECT_EQUAL(result.argument_size(), 1u);
                for (const Raw& point: {Raw(-0.5_x, precision), Raw(-0.25_x, precision),
                                        zero, Raw(0.25_x, precision), Raw(0.5_x, precision)}) {
                    const Bound x(point);
                    const Bound expected = direct(x);
                    const Bound actual = at(result, symmetric, x);
                    ARIADNE_TESTING_PROVE(refines(expected, actual));
                }
            };
            check_operator(Tanh{}, [](const Bound& x) { return tanh(x); });
            check_operator(Atan{}, [](const Bound& x) { return atan(x); });
            check_operator(Sigmoid{}, [](const Bound& x) { return sigmoid(x); });
            check_operator(Softplus{}, [](const Bound& x) { return softplus(x); });
            check_operator(Exp{}, [](const Bound& x) { return exp(x); });
            check_operator(Sin{}, [](const Bound& x) { return sin(x); });
            check_operator(Cos{}, [](const Bound& x) { return cos(x); });
            check_operator(Sqr{}, [](const Bound& x) { return sqr(x); });
            ARIADNE_TESTING_PROVE(same(symmetric_argument, saved_argument));

            const Bound crossing(-0.5_x, 1, precision);
            const Raw centre(0.25_x, precision);
            const M argument = argument_for(crossing);
            const M fine = validated_taylor_approximation(Tanh{}, argument, centre, 8u);
            const M coarse = validated_taylor_approximation(Tanh{}, argument, centre, 2u);
            ARIADNE_TESTING_PROVE(fine.error().raw() < coarse.error().raw());
            ARIADNE_TESTING_PROVE(fine.error().raw() < Raw(0.015625_x, precision));
            for (const Raw& point: {Raw(-0.5_x, precision), Raw(-0.25_x, precision),
                                    zero, centre, Raw(0.5_x, precision), Raw(1, precision)}) {
                const Bound x(point);
                ARIADNE_TESTING_PROVE(refines(tanh(x), at(fine, crossing, x)));
            }
            const Bound subinterval(-0.25_x, 0.5_x, precision);
            ARIADNE_TESTING_PROVE(refines(tanh(subinterval), at(fine, crossing, subinterval)));

            const Bound wide(-1, 2, precision);
            const M wide_argument = argument_for(wide);
            const M wide_exp = validated_taylor_approximation(Exp{}, wide_argument, centre, 8u);
            const M wide_atan = validated_taylor_approximation(Atan{}, wide_argument, centre, 8u);
            ARIADNE_TESTING_PROVE(refines(exp(Bound(2, precision)), at(wide_exp, wide, Bound(2, precision))));
            ARIADNE_TESTING_PROVE(refines(atan(Bound(-1, precision)), at(wide_atan, wide, Bound(-1, precision))));
            for (const Int sign: {-1, 1}) {
                const Raw lower(sign < 0 ? -3 : 2, precision);
                const Raw upper(sign < 0 ? -2 : 3, precision);
                const Raw middle(sign < 0 ? -2.5_x : 2.5_x, precision);
                const Bound saturated_domain(lower, upper);
                const M saturated = validated_taylor_approximation(Tanh{}, argument_for(saturated_domain), middle, 8u);
                ARIADNE_TESTING_PROVE(refines(tanh(Bound(lower)), at(saturated, saturated_domain, Bound(lower))));
                ARIADNE_TESTING_PROVE(refines(tanh(Bound(upper)), at(saturated, saturated_domain, Bound(upper))));
            }

            const Bound singleton_domain(centre);
            const M singleton_argument = argument_for(singleton_domain);
            const M singleton_tanh = validated_taylor_approximation(Tanh{}, singleton_argument, centre, 0u);
            const M singleton_cos = validated_taylor_approximation(Cos{}, singleton_argument, centre, 0u);
            ARIADNE_TESTING_PROVE(refines(tanh(singleton_domain), at(singleton_tanh, singleton_domain, singleton_domain)));
            ARIADNE_TESTING_PROVE(refines(cos(singleton_domain), at(singleton_cos, singleton_domain, singleton_domain)));

            // Multivariate inner model with independent uniform error.
            const M t0 = M::coordinate(2u, 0u, sweeper);
            const M t1 = M::coordinate(2u, 1u, sweeper);
            M uncertain = t0 * PolynomialApproximationDetail::model_constant(t0, Bound(0.25_x, precision)) + t1 * PolynomialApproximationDetail::model_constant(t1, Bound(0.125_x, precision));
            uncertain.set_error(ModelError(Raw(0.125_x, precision)));
            const M before = uncertain;
            const M composed = validated_taylor_approximation(Tanh{}, uncertain, zero, 8u);
            const Vector<Bound> point{Bound(1, precision), Bound(-1, precision)};
            const Bound input(0, 0.25_x, precision);
            const Bound actual = evaluate_bounds(composed, point);
            ARIADNE_TESTING_PROVE(refines(tanh(input), actual));
            ARIADNE_TESTING_PROVE(same(uncertain, before));
            ARIADNE_TESTING_EXPECT_EQUAL(composed.argument_size(), 2u);
            ARIADNE_TESTING_EXPECT_EXCEPTION(validated_taylor_approximation(Tanh{}, argument, Raw(2, precision), 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(validated_taylor_approximation(Tanh{}, argument, centre, 33u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(validated_taylor_approximation(Tanh{}, argument, centre, 2u, 9u));
        };
        check.template operator()<ValidatedTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsTaylorModelDP>(dp);
        check.template operator()<ValidatedIntervalTaylorModelDP>(dp);
        const MultiplePrecision precision(128_bits);
        check.template operator()<ValidatedTaylorModelMP>(precision);
        check.template operator()<ValidatedBoundsTaylorModelMP>(precision);
        check.template operator()<ValidatedIntervalTaylorModelMP>(precision);
    }

    //! \brief Compose the outer certificate using only the native model contract.
    Void test_chebyshev_model_composition() {
        const auto check = [this]<class M>(typename M::PrecisionType precision, const auto& with_sources) {
            using Raw = typename M::RawFloatType;
            using Bound = typename M::ValidatedNumericType;
            using ModelError = typename M::ErrorType;
            using namespace PolynomialApproximationDetail;
            const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
            const M unit = M::coordinate(1u, 0u, sweeper);
            const auto constant_model = [&](const Bound& value) {
                return model_constant(unit, value);
            };
            const auto evaluate_bounds = [](const M& model, const Vector<Bound>& point) -> Bound {
                const auto value = evaluate(model, point);
                if constexpr (Same<decltype(value), const Bound>) {
                    return value;
                } else {
                    return Bound(cast_singleton(value));
                }
            };
            const Bound domain(-0.5_x, 1, precision);
            const M argument = constant_model(Bound(0.25_x, precision)) + unit * constant_model(Bound(0.75_x, precision));
            const M saved = argument;
            const auto check_operator = [&]<class OP>(OP op, const auto& source) {
                const auto result = compose_certified_chebyshev(source, argument);
                static_assert(Same<decltype(result), const M>);
                ARIADNE_TESTING_EXPECT_EQUAL(result.argument_size(), 1u);
                for (const Raw& t: {Raw(-1, precision), Raw(-0.5_x, precision), Raw(0, precision),
                                    Raw(0.5_x, precision), Raw(1, precision)}) {
                    const Bound expected = op(Bound(0.25_x, precision) + Bound(0.75_x, precision) * Bound(t));
                    const Bound actual = evaluate_bounds(result, Vector<Bound>{Bound(t)});
                    ARIADNE_TESTING_PROVE(refines(expected, actual));
                }
            };
            with_sources(check_operator);
            ARIADNE_TESTING_PROVE(same(argument, saved));

            // Independently certified approximation reused on a strict subdomain.
            const auto source = certified_chebyshev_interpolation(Sqr{}, domain, 2u);
            const M narrower = constant_model(Bound(0.25_x, precision)) + unit * constant_model(Bound(0.25_x, precision));
            const M square = compose_certified_chebyshev(source, narrower);
            const Raw tolerance = pow(Bound(0.5_x, precision), Nat(30u)).upper_raw();
            for (const Raw& t: {Raw(-1, precision), Raw(0, precision), Raw(1, precision)}) {
                const Bound expected = sqr(Bound(0.25_x, precision) + Bound(0.25_x, precision) * Bound(t));
                const Bound actual = evaluate_bounds(square, Vector<Bound>{Bound(t)});
                ARIADNE_TESTING_PROVE(refines(expected, actual));
                ARIADNE_TESTING_PROVE((Bound(actual.upper_raw()) - Bound(actual.lower_raw())).upper_raw() <= tolerance);
            }
            // A nonzero inner remainder is part of the domain precondition.
            M outside_argument = argument;
            outside_argument.set_error(ModelError(Raw(0.125_x, precision)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose_certified_chebyshev(source, outside_argument));

            // Multivariate inner model plus independent uniform remainder.
            const M t0 = M::coordinate(2u, 0u, sweeper);
            const M t1 = M::coordinate(2u, 1u, sweeper);
            M uncertain = t0 * model_constant(t0, Bound(0.25_x, precision)) + t1 * model_constant(t1, Bound(0.125_x, precision));
            uncertain.set_error(ModelError(Raw(0.125_x, precision)));
            const M uncertain_before = uncertain;
            const M composed = validated_chebyshev_approximation(Tanh{}, uncertain, 4u);
            const Vector<Bound> point{Bound(1, precision), Bound(-1, precision)};
            ARIADNE_TESTING_PROVE(refines(tanh(Bound(0, 0.25_x, precision)), evaluate_bounds(composed, point)));
            ARIADNE_TESTING_EXPECT_EQUAL(composed.argument_size(), 2u);
            ARIADNE_TESTING_PROVE(same(uncertain, uncertain_before));

            const M singleton_argument = constant_model(Bound(0.25_x, precision));
            const M singleton = validated_chebyshev_approximation(Sqr{}, singleton_argument, 8u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.degree(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.error().raw(), Raw(0, precision));
            ARIADNE_TESTING_PROVE(refines(Bound(0.0625_x, precision), evaluate_bounds(singleton, Vector<Bound>{Bound(1, precision)})));
            const M constant_approximation = validated_chebyshev_approximation(Sqr{}, argument, 0u);
            ARIADNE_TESTING_PROVE(refines(Bound(1, precision), evaluate_bounds(constant_approximation, Vector<Bound>{Bound(1, precision)})));
            ARIADNE_TESTING_EXPECT_EXCEPTION(validated_chebyshev_approximation(Exp{}, argument, 33u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(validated_chebyshev_approximation(Exp{}, argument, 2u, 9u));
        };
        // The scalar interpolant depends on the interval and numeric precision,
        // not on the coefficient storage of the inner model. Certify it once
        // per precision and exercise every native composition with that source.
        // The direct construction path is separately checked by test_approximation_dispatch.
        const auto check_precision = [&]<class PR>(PR precision) {
            using B = FloatBounds<PR>;
            const B domain(-0.5_x, 1, precision);
            const auto tanh_source = certified_chebyshev_interpolation(Tanh{}, domain, 2u, 1u);
            const auto atan_source = certified_chebyshev_interpolation(Atan{}, domain, 2u, 1u);
            const auto sigmoid_source = certified_chebyshev_interpolation(Sigmoid{}, domain, 2u, 1u);
            const auto softplus_source = certified_chebyshev_interpolation(Softplus{}, domain, 2u, 1u);
            const auto exp_source = certified_chebyshev_interpolation(Exp{}, domain, 2u, 1u);
            const auto sin_source = certified_chebyshev_interpolation(Sin{}, domain, 2u, 1u);
            const auto cos_source = certified_chebyshev_interpolation(Cos{}, domain, 2u, 1u);
            const auto square_source = certified_chebyshev_interpolation(Sqr{}, domain, 2u, 1u);
            const auto with_sources = [&](const auto& apply) {
                apply(Tanh{}, tanh_source);
                apply(Atan{}, atan_source);
                apply(Sigmoid{}, sigmoid_source);
                apply(Softplus{}, softplus_source);
                apply(Exp{}, exp_source);
                apply(Sin{}, sin_source);
                apply(Cos{}, cos_source);
                apply(Sqr{}, square_source);
            };
            if constexpr (Same<PR, DoublePrecision>) {
                check.template operator()<ValidatedTaylorModelDP>(precision, with_sources);
                check.template operator()<ValidatedBoundsTaylorModelDP>(precision, with_sources);
                check.template operator()<ValidatedIntervalTaylorModelDP>(precision, with_sources);
            } else {
                check.template operator()<ValidatedTaylorModelMP>(precision, with_sources);
                check.template operator()<ValidatedBoundsTaylorModelMP>(precision, with_sources);
                check.template operator()<ValidatedIntervalTaylorModelMP>(precision, with_sources);
            }
        };
        check_precision(DoublePrecision());
        check_precision(MultiplePrecision(128_bits));
    }

    //! \brief Select the approximation algorithm without changing the model representation.
    Void test_approximation_dispatch() {
        const auto check = [this]<class M>(typename M::PrecisionType precision) {
            using Raw = typename M::RawFloatType;
            using Bound = typename M::ValidatedNumericType;
            using ModelError = typename M::ErrorType;
            const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
            const M unit = M::coordinate(1u, 0u, sweeper);
            using PolynomialApproximationDetail::model_constant;
            M argument = model_constant(unit, Bound(0.25_x, precision)) + unit * model_constant(unit, Bound(0.5_x, precision));
            argument.set_error(ModelError(Raw(0.125_x, precision)));
            const M saved = argument;
            const M positive = argument + model_constant(unit, Bound(1, precision));
            const Bound at_origin(0.125_x, 0.375_x, precision);
            const Bound positive_at_origin = 1 + at_origin;
            const Vector<Bound> origin{Bound(0, precision)};
            const Vector<Bound> left_endpoint{Bound(-1, precision)};
            const auto evaluate_bounds = [](const M& model, const Vector<Bound>& point) -> Bound {
                const auto value = evaluate(model, point);
                if constexpr (Same<decltype(value), const Bound>) {
                    return value;
                } else {
                    return Bound(cast_singleton(value));
                }
            };
            const auto check_operator = [&]<class OP>(OP op, const M& input, const Bound& enclosure) {
                // Routing and native-type preservation do not require a high-degree approximation.
                // Keep a nonzero depth and compare against both direct implementations.
                const auto taylor = approximate(op, input, ApproximationMethod::Taylor, 2u, 1u);
                const auto chebyshev = approximate(op, input, ApproximationMethod::Chebyshev, 2u, 1u);
                const auto bernstein = approximate(op, input, ApproximationMethod::Bernstein, 2u, 1u);
                static_assert(Same<decltype(taylor), const M>);
                static_assert(Same<decltype(chebyshev), const M>);
                static_assert(Same<decltype(bernstein), const M>);
                const Bound domain(cast_singleton(input.range()));
                const auto direct_taylor = validated_taylor_approximation(op, input, domain.value(), 2u, 1u);
                const auto direct_chebyshev = validated_chebyshev_approximation(op, input, 2u, 1u);
                const auto direct_bernstein = validated_bernstein_approximation(op, input, 2u, 1u);
                ARIADNE_TESTING_PROVE(same(taylor, direct_taylor));
                ARIADNE_TESTING_PROVE(same(chebyshev, direct_chebyshev));
                ARIADNE_TESTING_PROVE(same(bernstein, direct_bernstein));
                ARIADNE_TESTING_EXPECT_EQUAL(taylor.argument_size(), input.argument_size());
                ARIADNE_TESTING_EXPECT_EQUAL(chebyshev.argument_size(), input.argument_size());
                ARIADNE_TESTING_EXPECT_EQUAL(bernstein.argument_size(), input.argument_size());
                const Bound expected = op(enclosure);
                ARIADNE_TESTING_PROVE(refines(expected, evaluate_bounds(taylor, origin)));
                ARIADNE_TESTING_PROVE(refines(expected, evaluate_bounds(chebyshev, origin)));
                ARIADNE_TESTING_PROVE(refines(expected, evaluate_bounds(bernstein, origin)));
            };
            check_operator(Tanh{}, argument, at_origin);
            check_operator(Atan{}, argument, at_origin);
            check_operator(Sigmoid{}, argument, at_origin);
            check_operator(Softplus{}, argument, at_origin);
            check_operator(Exp{}, argument, at_origin);
            check_operator(Sin{}, argument, at_origin);
            check_operator(Cos{}, argument, at_origin);
            check_operator(Sqr{}, argument, at_origin);
            check_operator(Asin{}, argument, at_origin);
            check_operator(Acos{}, argument, at_origin);
            check_operator(Tan{}, argument, at_origin);
            check_operator(Abs{}, argument, at_origin);
            check_operator(Rec{}, positive, positive_at_origin);
            check_operator(Log{}, positive, positive_at_origin);
            check_operator(Sqrt{}, positive, positive_at_origin);

            const auto check_certified = [&](const Bound& expected, const Vector<Bound>& point, const auto&... operands) {
                for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                    const auto result = approximate(operands..., method, 2u, 1u);
                    static_assert(Same<decltype(result), const M>);
                    ARIADNE_TESTING_EXPECT_EQUAL(result.argument_size(), unit.argument_size());
                    ARIADNE_TESTING_PROVE(refines(expected, evaluate_bounds(result, point)));
                }
            };
            const M negative = -argument;
            const M edge = hlf(model_constant(unit, Bound(1, precision)) + unit);
            check_certified(-at_origin, origin, Min{}, argument, negative);
            check_certified(at_origin, origin, Max{}, argument, negative);
            check_certified(at_origin / positive_at_origin, origin, Div{}, argument, positive);
            check_certified(at_origin / (-positive_at_origin), origin, Div{}, argument, -positive);
            check_certified(at_origin / Bound(2, precision), origin, Div{}, argument,
                            model_constant(unit, Bound(2, precision)));
            check_certified(rec(sqr(positive_at_origin)), origin, Pow{}, positive, -2);
            check_certified(Bound(-1, precision), left_endpoint, Root{}, unit, 3);
            check_certified(Bound(0, precision), left_endpoint, Root{}, edge, 4);
            check_certified(Bound(0, precision), left_endpoint, Sqrt{}, edge);
            check_certified(Bound(0, precision), origin, Abs{}, unit);
            check_certified(asin(Bound(-1, precision)), left_endpoint, Asin{}, unit);
            check_certified(acos(Bound(-1, precision)), left_endpoint, Acos{}, unit);
            ARIADNE_TESTING_PROVE(same(argument, saved));

            const M singleton = model_constant(unit, Bound(0.25_x, precision));
            const M touching = argument + model_constant(unit, Bound(0.375_x, precision));
            const M wrong_dimension = M::coordinate(2u, 0u, sweeper);
            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                const M quotient = approximate(Div{}, argument, positive, method, 4u);
                ARIADNE_TESTING_PROVE(same(quotient, argument * approximate(Rec{}, positive, method, 4u)));
                ARIADNE_TESTING_PROVE(quotient.precision() == precision);
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Div{}, argument, argument, method, 4u));
                // The polynomial part is strictly positive; its remainder reaches zero.
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Div{}, argument, touching, method, 4u));
                // A zero numerator does not make an undefined reciprocal admissible.
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Div{}, unit.create_zero(), touching, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Div{}, wrong_dimension, positive, method, 4u));
                if constexpr (Same<Raw, FloatMP>) {
                    const MultiplePrecision other_precision(192_bits);
                    const Sweeper<Raw> other_sweeper = TrivialSweeper<Raw>(other_precision);
                    const M other = M::coordinate(1u, 0u, other_sweeper);
                    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Div{}, other, positive, method, 4u));
                }
                const M result = approximate(Sqr{}, singleton, method, 0u);
                ARIADNE_TESTING_EXPECT_EQUAL(result.error().raw(), Raw(0, precision));
                ARIADNE_TESTING_PROVE(refines(Bound(0.0625_x, precision),
                                              evaluate_bounds(result, Vector<Bound>{Bound(1, precision)})));
                // The uniform input range, including its error, must satisfy
                // the operation's domain before either certificate is built.
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Rec{}, argument, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Log{}, argument, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Sqrt{}, argument, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Asin{}, unit + unit, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Acos{}, unit + unit, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Tan{}, unit + unit, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Pow{}, argument, -2, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Root{}, unit, 4, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Root{}, unit, -3, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Root{}, positive, 0, method, 4u));
                if (method == ApproximationMethod::Bernstein) {
                    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Exp{}, argument, method, 129u));
                } else {
                    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Exp{}, argument, method, 33u));
                }
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Exp{}, argument, method, 2u, 9u));
            }
            ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Tanh{}, argument, static_cast<ApproximationMethod>(99), 4u));
        };
        check.template operator()<ValidatedTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsTaylorModelDP>(dp);
        check.template operator()<ValidatedIntervalTaylorModelDP>(dp);
        const MultiplePrecision precision(128_bits);
        check.template operator()<ValidatedTaylorModelMP>(precision);
        check.template operator()<ValidatedBoundsTaylorModelMP>(precision);
        check.template operator()<ValidatedIntervalTaylorModelMP>(precision);
        check.template operator()<ValidatedBoundsChebyshevModelDP>(dp);
        check.template operator()<ValidatedBoundsChebyshevModelMP>(precision);
        check.template operator()<ValidatedIntervalChebyshevModelDP>(dp);
        check.template operator()<ValidatedIntervalChebyshevModelMP>(precision);
    }

    //! \brief Select a certified inner bound independently of approximation and stored basis.
    Void test_approximation_bounding_selection() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using B = typename M::ValidatedNumericType;
            using E = typename M::ErrorType;
            using PolynomialApproximationDetail::model_constant;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(1u, 0u, policy);
            // (x^2-1/4)^2+1/8 is strictly positive. Both native bounds
            // lose the dependence; subdivision at +/-1/2 certifies positivity.
            const M argument = sqr(sqr(x) - model_constant(x, B(0.25_x, pr))) +
                               model_constant(x, B(0.125_x, pr));
            const M saved = argument;
            const B native(cast_singleton(argument.range()));
            ARIADNE_TESTING_PROVE(native.lower_raw() <= 0);
            const Vector<B> point{B(0.5_x, pr)};
            const B exact(0.125_x, pr);
            const auto evaluation = [&](const M& model) -> B {
                const auto value = evaluate(model, point);
                if constexpr (Same<decltype(value), const B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            for (const auto approximation: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Log{}, argument, approximation, 2u, 2u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Log{}, argument, approximation, 2u, 2u, std::nullopt));
                for (const BoundingSelection& bounding: {BoundingSelection(BoundingMethod::Bernstein),
                                                         BoundingSelection(BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein})),
                                                         BoundingSelection(BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})),
                                                         BoundingSelection(BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein}))}) {
                    const B selected = PolynomialApproximationDetail::argument_range(argument, bounding, 2u);
                    ARIADNE_TESTING_PROVE(selected.lower_raw() > 0);
                    const M logarithm = approximate(Log{}, argument, approximation, 2u, 2u, bounding, 2u);
                    const M inverse = approximate(Rec{}, argument, approximation, 2u, 2u, bounding, 2u);
                    const M quotient = approximate(Div{}, x, argument, approximation, 2u, 2u, bounding, 2u);
                    const M power = approximate(Pow{}, argument, -1, approximation, 2u, 2u, bounding, 2u);
                    const M root = approximate(Root{}, argument, 2, approximation, 2u, 2u, bounding, 2u);
                    ARIADNE_TESTING_PROVE(refines(log(exact), evaluation(logarithm)));
                    ARIADNE_TESTING_PROVE(refines(rec(exact), evaluation(inverse)));
                    ARIADNE_TESTING_PROVE(refines(B(4u, pr), evaluation(quotient)));
                    ARIADNE_TESTING_PROVE(refines(rec(exact), evaluation(power)));
                    ARIADNE_TESTING_PROVE(refines(sqrt(exact), evaluation(root)));
                    ARIADNE_TESTING_PROVE(logarithm.precision() == pr);
                    ARIADNE_TESTING_PROVE(same(quotient, x * inverse));
                    M unsafe = argument;
                    unsafe.set_error(E(F(0.25_x, pr)));
                    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Log{}, unsafe, approximation, 2u, 2u, bounding, 2u));
                    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Div{}, x.create_zero(), unsafe, approximation, 2u, 2u, bounding, 2u));
                }
                const BoundingPolicy no_bernstein({BoundingMethod::Taylor, BoundingMethod::Chebyshev});
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Exp{}, x, approximation, 2u, 2u, no_bernstein, 1u));
                const BoundingPolicy singleton({BoundingMethod::Taylor});
                ARIADNE_TESTING_PROVE(same(approximate(Exp{}, x, approximation, 2u, 2u, singleton),
                                           approximate(Exp{}, x, approximation, 2u, 2u, BoundingMethod::Taylor)));
                const M ordinary = approximate(Exp{}, x, approximation, 2u, 2u);
                ARIADNE_TESTING_PROVE(same(ordinary, approximate(Exp{}, x, approximation, 2u, 2u, std::nullopt)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Exp{}, x, approximation, 2u, 2u, std::nullopt, 1u));
                ARIADNE_TESTING_PROVE(same(ordinary, approximate(Exp{}, x, approximation, 2u, 2u, std::nullopt)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Exp{}, x, approximation, 2u, 2u, std::nullopt, 1u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Exp{}, x, approximation, 2u, 2u, static_cast<BoundingMethod>(99)));
            }
            ARIADNE_TESTING_PROVE(same(argument, saved));
        };
        check.template operator()<ValidatedTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsTaylorModelDP>(dp);
        check.template operator()<ValidatedIntervalTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsChebyshevModelDP>(dp);
        check.template operator()<ValidatedIntervalChebyshevModelDP>(dp);
        const MultiplePrecision precision(128_bits);
        check.template operator()<ValidatedTaylorModelMP>(precision);
        check.template operator()<ValidatedBoundsTaylorModelMP>(precision);
        check.template operator()<ValidatedIntervalTaylorModelMP>(precision);
        check.template operator()<ValidatedBoundsChebyshevModelMP>(precision);
        check.template operator()<ValidatedIntervalChebyshevModelMP>(precision);
    }

    //! \brief Validate branch domains and native compositions of reciprocal and logarithm.
    Void test_restricted_approximation_domains() {
        const auto check = [this]<class F>(F zero_value) {
            using Bound = Bounds<F>;
            using M = ValidatedTaylorModel<F>;
            const auto pr = zero_value.precision();
            const Sweeper<F> sweeper = TrivialSweeper<F>(pr);
            const M coordinate = M::coordinate(1u, 0u, sweeper);
            M positive = 2 + coordinate / 4;
            positive.set_error(typename M::ErrorType(F(0.125_x, pr)));
            const M negative = -positive;
            const M zero = coordinate.create_zero();
            const M touching = 1 + coordinate;
            const Bound zero_domain(zero_value);
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(Rec{}, zero_domain, zero_value, 0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(Log{}, zero_domain, zero_value, 0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_chebyshev_interpolation(Rec{}, zero_domain, 0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_chebyshev_interpolation(Log{}, zero_domain, 0u));

            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                const M rec_positive = approximate(Rec{}, positive, method, 8u, 2u);
                const M rec_negative = approximate(Rec{}, negative, method, 8u, 2u);
                const M log_positive = approximate(Log{}, positive, method, 8u, 2u);
                for (const F& t: {F(-1, pr), zero_value, F(1, pr)}) {
                    const Vector<Bound> point{Bound(t)};
                    const Bound centre = 2 + Bound(t) / 4;
                    const Bound uncertain = centre + Bound(-0.125_x, 0.125_x, pr);
                    ARIADNE_TESTING_PROVE(refines(rec(uncertain), evaluate(rec_positive, point)));
                    ARIADNE_TESTING_PROVE(refines(rec(-uncertain), evaluate(rec_negative, point)));
                    ARIADNE_TESTING_PROVE(refines(log(uncertain), evaluate(log_positive, point)));
                }
                const M one = coordinate.create_constant(Bound(1, pr));
                const Vector<Bound> origin{zero_domain};
                ARIADNE_TESTING_EXPECT_SAME(evaluate(approximate(Rec{}, one, method, 0u), origin), Bound(1, pr));
                ARIADNE_TESTING_EXPECT_SAME(evaluate(approximate(Log{}, one, method, 0u), origin), zero_domain);
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Rec{}, coordinate, method, 8u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Rec{}, touching, method, 8u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Log{}, touching, method, 8u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Log{}, negative, method, 8u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Log{}, zero, method, 0u));
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Certified square roots at a singular endpoint and on a regular domain.
    Void test_square_root_approximations() {
        const auto check = [this]<class F>(F zero_value) {
            using Bound = Bounds<F>;
            using M = ValidatedTaylorModel<F>;
            const auto pr = zero_value.precision();
            const F one(1, pr), half(0.5_x, pr);
            const Bound edge_domain(zero_value, one);
            const Sweeper<F> sweeper = TrivialSweeper<F>(pr);
            const M coordinate = M::coordinate(1u, 0u, sweeper);
            const M edge = (1 + coordinate) / 2;
            M uncertain_edge = edge;
            uncertain_edge.set_error(typename M::ErrorType(F(0.125_x, pr)));
            const M regular = 1 + edge;
            const M zero = coordinate.create_zero();
            const Vector<Bound> origin{Bound(zero_value)};
            const Sqrt operation;

            const auto taylor_loose = certified_taylor_truncation_error(operation, edge_domain, half, 4u, 0u);
            const auto taylor_split = certified_taylor_truncation_error(operation, edge_domain, half, 4u, 6u);
            const auto chebyshev_loose = certified_chebyshev_interpolation(operation, edge_domain, 4u, 0u);
            const auto chebyshev_split = certified_chebyshev_interpolation(operation, edge_domain, 4u, 6u);
            ARIADNE_TESTING_PROVE(taylor_split.raw() < taylor_loose.raw());
            ARIADNE_TESTING_PROVE(chebyshev_split.remainder.raw() < chebyshev_loose.remainder.raw());
            ARIADNE_TESTING_PROVE(taylor_split.raw() < one);
            ARIADNE_TESTING_PROVE(chebyshev_split.remainder.raw() < one);
            ARIADNE_TESTING_EXPECT_EQUAL(certified_taylor_truncation_error(operation, edge_domain, zero_value, 0u).raw(), one);
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(operation, edge_domain, zero_value, 1u));

            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                // The scalar certificate above already checks deep subdivision and
                // its improvement in accuracy. Composition checks inclusion, not sharpness.
                const M edge_result = approximate(operation, edge, method, 4u, 2u);
                const M regular_result = approximate(operation, regular, method, 4u, 2u);
                for (const F& root: {zero_value, F(0.25_x, pr), half, F(0.75_x, pr), one}) {
                    const Bound x = sqr(Bound(root));
                    const Vector<Bound> point{2 * x - 1};
                    ARIADNE_TESTING_PROVE(refines(Bound(root), evaluate(edge_result, point)));
                    ARIADNE_TESTING_PROVE(refines(sqrt(1 + x), evaluate(regular_result, point)));
                }
                const M singleton = approximate(operation, zero, method, 8u);
                ARIADNE_TESTING_EXPECT_SAME(evaluate(singleton, origin), Bound(zero_value));
                ARIADNE_TESTING_EXPECT_EQUAL(singleton.error().raw(), zero_value);
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, coordinate, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, -edge, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, uncertain_edge, method, 4u));
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Certify inverse circular functions on their full closed domain.
    Void test_inverse_circular_approximations() {
        const auto check = [this]<class F>(F zero_value) {
            using Bound = Bounds<F>;
            using M = ValidatedTaylorModel<F>;
            const auto pr = zero_value.precision();
            const Sweeper<F> sweeper = TrivialSweeper<F>(pr);
            const M coordinate = M::coordinate(1u, 0u, sweeper);
            const M regular = coordinate / 2;
            M uncertain = coordinate;
            uncertain.set_error(typename M::ErrorType(F(0.125_x, pr)));
            const F minus_one(-1, pr), plus_one(1, pr), outside(1.125_x, pr);
            const Bound full(minus_one, plus_one);
            const Bound invalid(outside);
            const Vector<Bound> origin{Bound(zero_value)};

            const auto check_operator = [&](auto op) {
                ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(op, invalid, outside, 0u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(certified_chebyshev_interpolation(op, invalid, 0u));
                for (const F& endpoint: {minus_one, plus_one}) {
                    ARIADNE_TESTING_EXPECT_EQUAL(certified_taylor_truncation_error(op, Bound(endpoint), endpoint, 8u).raw(), zero_value);
                    ARIADNE_TESTING_EXPECT_EQUAL(certified_chebyshev_interpolation(op, Bound(endpoint), 8u).remainder.raw(), zero_value);
                    ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(op, full, endpoint, 1u));
                    const M constant = validated_taylor_approximation(op, coordinate, endpoint, 0u);
                    ARIADNE_TESTING_PROVE(refines(op(full), evaluate(constant, origin)));
                }
                for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                    // Both branches retain a subdivided certificate. The singular
                    // residual mechanism is separately qualified with deep subdivision.
                    const M full_result = approximate(op, coordinate, method, 8u, 2u);
                    const M regular_result = approximate(op, regular, method, 8u, 2u);
                    for (const F& sample: {minus_one, F(-0.5_x, pr), zero_value, F(0.5_x, pr), plus_one}) {
                        const Bound x(sample);
                        const Vector<Bound> point{x};
                        ARIADNE_TESTING_PROVE(refines(op(x), evaluate(full_result, point)));
                        ARIADNE_TESTING_PROVE(refines(op(x / 2), evaluate(regular_result, point)));
                    }
                    for (const F& endpoint: {minus_one, plus_one}) {
                        const M constant = coordinate.create_constant(Bound(endpoint));
                        const M singleton = approximate(op, constant, method, 8u);
                        ARIADNE_TESTING_PROVE(refines(op(Bound(endpoint)), evaluate(singleton, origin)));
                    }
                    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(op, uncertain, method, 4u));
                }
            };
            check_operator(Asin{});
            check_operator(Acos{});
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Certify tangent on individual branches and reject intervals containing a pole.
    Void test_tangent_approximations() {
        const auto check = [this]<class F>(F zero_value) {
            using Bound = Bounds<F>;
            using M = ValidatedTaylorModel<F>;
            const auto pr = zero_value.precision();
            const Sweeper<F> sweeper = TrivialSweeper<F>(pr);
            const M coordinate = M::coordinate(1u, 0u, sweeper);
            const Bound pole = hlf(acos(Bound(-1, pr)));
            const F near_pole(1.5_x, pr);
            M uncertain = coordinate.create_constant(Bound(near_pole));
            uncertain.set_error(typename M::ErrorType(F(0.125_x, pr)));
            const Tan operation;

            for (const Bound& crossing: {pole, -pole, Bound(1, 2, pr), Bound(-2, -1, pr)}) {
                ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(operation, crossing, crossing.value(), 0u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(certified_chebyshev_interpolation(operation, crossing, 0u));
            }
            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                for (const F& centre: {F(-2.5_x, pr), zero_value, F(2.5_x, pr)}) {
                    const M argument = coordinate.create_constant(Bound(centre)) + coordinate / 2;
                    const M result = approximate(operation, argument, method, 8u, 2u);
                    for (const F& t: {F(-1, pr), zero_value, F(1, pr)}) {
                        const Bound sample(t);
                        const Vector<Bound> point{sample};
                        ARIADNE_TESTING_PROVE(refines(tan(Bound(centre) + sample / 2), evaluate(result, point)));
                    }
                }
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, uncertain, method, 4u));
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Certify absolute value on signed, crossing, and singleton intervals.
    Void test_absolute_value_approximations() {
        const auto check = [this]<class F>(F zero_value) {
            using Bound = Bounds<F>;
            using M = ValidatedTaylorModel<F>;
            const auto pr = zero_value.precision();
            const Sweeper<F> sweeper = TrivialSweeper<F>(pr);
            const M coordinate = M::coordinate(1u, 0u, sweeper);
            const M edge = (1 + coordinate) / 2;
            const F one(1, pr), two(2, pr), half(0.5_x, pr), eighth(0.125_x, pr);
            const Bound asymmetric(-one, two);
            const Abs operation;

            ARIADNE_TESTING_EXPECT_EQUAL(certified_taylor_truncation_error(operation, asymmetric, zero_value, 0u).raw(), two);
            ARIADNE_TESTING_EXPECT_EQUAL(certified_taylor_truncation_error(operation, asymmetric, half, 4u).raw(), two);
            ARIADNE_TESTING_EXPECT_EQUAL(certified_taylor_truncation_error(operation, asymmetric, -half, 4u).raw(), F(4, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(operation, asymmetric, zero_value, 1u));
            for (const Bound& signed_interval: {Bound(zero_value, one), Bound(-one, zero_value)}) {
                const auto taylor = certified_taylor_truncation_error(operation, signed_interval, signed_interval.value(), 4u);
                const auto chebyshev = certified_chebyshev_interpolation(operation, signed_interval, 4u);
                ARIADNE_TESTING_EXPECT_EQUAL(taylor.raw(), zero_value);
                ARIADNE_TESTING_EXPECT_EQUAL(chebyshev.remainder.raw(), zero_value);
                ARIADNE_TESTING_EXPECT_EQUAL(certified_chebyshev_interpolation(operation, signed_interval, 0u).remainder.raw(), half);
            }
            const Bound symmetric(-one, one);
            const auto coarse = certified_chebyshev_interpolation(operation, symmetric, 4u, 0u);
            const auto fine = certified_chebyshev_interpolation(operation, symmetric, 4u, 6u);
            ARIADNE_TESTING_PROVE(fine.remainder.raw() < coarse.remainder.raw());
            ARIADNE_TESTING_PROVE(fine.remainder.raw() < half);

            M uncertain_edge = edge;
            uncertain_edge.set_error(typename M::ErrorType(eighth));
            const Vector<Bound> origin{Bound(zero_value)};
            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                // The coarse/fine scalar comparison above owns the deep-cover
                // accuracy contract; these models exercise composition and input error.
                const M cusp = approximate(operation, coordinate, method, 4u, 2u);
                const M uncertain = approximate(operation, uncertain_edge, method, 4u, 2u);
                for (const F& sample: {-one, -half, zero_value, half, one}) {
                    const Bound x(sample);
                    const Vector<Bound> point{x};
                    ARIADNE_TESTING_PROVE(refines(operation(x), evaluate(cusp, point)));
                    ARIADNE_TESTING_PROVE(refines(operation((1 + x) / 2 + Bound(-eighth, eighth)), evaluate(uncertain, point)));
                }
                const M singleton = approximate(operation, coordinate.create_zero(), method, 4u);
                ARIADNE_TESTING_EXPECT_SAME(evaluate(singleton, origin), Bound(zero_value));
                ARIADNE_TESTING_EXPECT_EQUAL(singleton.error().raw(), zero_value);
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Certify pointwise minimum and maximum of overlapping and ordered models.
    Void test_lattice_approximations() {
        const auto check = [this]<class F>(F zero_value) {
            using Bound = Bounds<F>;
            using M = ValidatedTaylorModel<F>;
            const auto pr = zero_value.precision();
            const Sweeper<F> sweeper = TrivialSweeper<F>(pr);
            const M coordinate = M::coordinate(1u, 0u, sweeper);
            const M left = coordinate / 2;
            M right = (1 - coordinate) / 4;
            const F eighth(0.125_x, pr);
            right.set_error(typename M::ErrorType(eighth));
            const M ordered_right = left + 1;
            const Vector<Bound> origin{Bound(zero_value)};
            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                for (const DegreeType approximation_degree: {DegreeType{0u}, DegreeType{4u}}) {
                    // Min/max exercise the absolute-value certificate through
                    // lattice composition. A four-cell cover suffices for inclusion.
                    const M minimum = approximate(Min{}, left, right, method, approximation_degree, 2u);
                    const M maximum = approximate(Max{}, left, right, method, approximation_degree, 2u);
                    for (const F& sample: {F(-1, pr), F(-0.5_x, pr), zero_value, F(0.5_x, pr), F(1, pr)}) {
                        const Bound x(sample);
                        const Vector<Bound> point{x};
                        const Bound left_value = x / 2;
                        const Bound right_value = (1 - x) / 4 + Bound(-eighth, eighth);
                        ARIADNE_TESTING_PROVE(refines(min(left_value, right_value), evaluate(minimum, point)));
                        ARIADNE_TESTING_PROVE(refines(max(left_value, right_value), evaluate(maximum, point)));
                    }
                }
                const M ordered_minimum = approximate(Min{}, left, ordered_right, method, 4u);
                const M ordered_maximum = approximate(Max{}, left, ordered_right, method, 4u);
                ARIADNE_TESTING_EXPECT_SAME(evaluate(ordered_minimum, origin), Bound(zero_value));
                ARIADNE_TESTING_EXPECT_SAME(evaluate(ordered_maximum, origin), Bound(1, pr));
                ARIADNE_TESTING_EXPECT_EQUAL(ordered_minimum.error().raw(), zero_value);
                ARIADNE_TESTING_EXPECT_EQUAL(ordered_maximum.error().raw(), zero_value);
                if (method == ApproximationMethod::Bernstein) {
                    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Min{}, left, right, method, 129u));
                } else {
                    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Min{}, left, right, method, 33u));
                }
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Certify integer powers on signed and crossing ranges.
    Void test_integer_power_approximations() {
        const auto check = [this]<class F>(F zero_value) {
            using Bound = Bounds<F>;
            using M = ValidatedTaylorModel<F>;
            const auto pr = zero_value.precision();
            const Sweeper<F> sweeper = TrivialSweeper<F>(pr);
            const M coordinate = M::coordinate(1u, 0u, sweeper);
            const M positive = 2 + coordinate / 2;
            const M negative = -positive;
            const M touching = 1 + coordinate;
            const M zero = coordinate.create_zero();
            M uncertain = coordinate.create_constant(Bound(0.125_x, pr));
            uncertain.set_error(typename M::ErrorType(F(0.25_x, pr)));
            const Int minimum_exponent = std::numeric_limits<Int>::min();
            const Bound width = pow(Bound(0.5_x, pr), Nat(std::numeric_limits<Int>::digits));
            const M near_one = 1 + (1 + coordinate) * coordinate.create_constant(width);
            const Vector<Bound> origin{Bound(zero_value)};
            const Pow operation;

            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                const M cubic = approximate(operation, coordinate, 3, method, 3u);
                const M inverse_square = approximate(operation, positive, -2, method, 6u);
                const M inverse_cube = approximate(operation, negative, -3, method, 6u);
                // Preserve the minimum signed exponent and its independent reference;
                // there is no accuracy requirement tied to a 64-cell cover.
                const M extreme = approximate(operation, near_one, minimum_exponent, method, 4u, 2u);
                for (const F& sample: {F(-1, pr), F(-0.5_x, pr), zero_value, F(0.5_x, pr), F(1, pr)}) {
                    const Bound x(sample);
                    const Vector<Bound> point{x};
                    const Bound large_exponent_reference = exp(Bound(minimum_exponent, pr) * log(1 + (1 + x) * width));
                    ARIADNE_TESTING_PROVE(refines(pow(x, 3), evaluate(cubic, point)));
                    ARIADNE_TESTING_PROVE(refines(rec(sqr(2 + x / 2)), evaluate(inverse_square, point)));
                    ARIADNE_TESTING_PROVE(refines(rec(pow(-2 - x / 2, 3)), evaluate(inverse_cube, point)));
                    ARIADNE_TESTING_PROVE(refines(large_exponent_reference, evaluate(extreme, point)));
                }
                const M constant_one = approximate(operation, zero, 0, method, 5u);
                const M minus_one = coordinate.create_constant(Bound(-1, pr));
                const M extreme_singleton = approximate(operation, minus_one, minimum_exponent, method, 32u);
                ARIADNE_TESTING_EXPECT_SAME(evaluate(constant_one, origin), Bound(1, pr));
                ARIADNE_TESTING_EXPECT_SAME(evaluate(extreme_singleton, origin), Bound(1, pr));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, coordinate, -2, method, 6u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, touching, -2, method, 6u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, uncertain, -2, method, 6u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, zero, -2, method, 0u));
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Certify integer roots on their real branches, including the boundary zero.
    Void test_integer_root_approximations() {
        const auto check = [this]<class F>(F zero_value) {
            using Bound = Bounds<F>;
            using M = ValidatedTaylorModel<F>;
            const auto pr = zero_value.precision();
            const Sweeper<F> sweeper = TrivialSweeper<F>(pr);
            const M coordinate = M::coordinate(1u, 0u, sweeper);
            const M cube = coordinate * coordinate * coordinate;
            const M edge = (1 + coordinate) / 2;
            const M zero = coordinate.create_zero();
            M uncertain = coordinate.create_constant(Bound(0.125_x, pr));
            uncertain.set_error(typename M::ErrorType(F(0.25_x, pr)));
            const Vector<Bound> origin{Bound(zero_value)};
            const Root operation;

            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                // Keep the high-degree nonlinear composition and singular/signed
                // branches, without repeating deep covers for inclusion-only checks.
                const M cube_root = approximate(operation, cube, 3, method, 6u, 2u);
                const M fourth_root = approximate(operation, edge, 4, method, 6u, 2u);
                const M inverse_cube_root = approximate(operation, coordinate - 8, -3, method, 6u, 2u);
                for (const F& sample: {F(-1, pr), F(-0.5_x, pr), zero_value, F(0.5_x, pr), F(1, pr)}) {
                    const Bound x(sample);
                    ARIADNE_TESTING_PROVE(refines(x, evaluate(cube_root, Vector<Bound>{x})));
                }
                for (const F& sample: {zero_value, F(0.5_x, pr), F(1, pr)}) {
                    const Bound x(sample);
                    const Vector<Bound> point{2 * sqr(sqr(x)) - 1};
                    ARIADNE_TESTING_PROVE(refines(x, evaluate(fourth_root, point)));
                }
                ARIADNE_TESTING_PROVE(refines(Bound(-0.5_x, pr), evaluate(inverse_cube_root, origin)));
                const M zero_root = approximate(operation, zero, 3, method, 8u);
                ARIADNE_TESTING_EXPECT_SAME(evaluate(zero_root, origin), Bound(zero_value));
                ARIADNE_TESTING_EXPECT_EQUAL(zero_root.error().raw(), zero_value);
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, coordinate, 4, method, 6u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, uncertain, 4, method, 6u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, uncertain, -3, method, 6u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, edge, -4, method, 0u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(operation, edge, 0, method, 0u));
            }
        };
        check(FloatDP(0, dp));
        check(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Physical dispatch delegates to the same normalized model kernel.
    Void test_physical_approximation_dispatch() {
        const auto check = [this]<class M>(typename M::RawFloatType zero_value) {
            using F = typename M::RawFloatType;
            using X = Bounds<F>;
            using S = ScaledFunctionPatch<M>;
            using N = typename S::NumericType;
            const auto pr = zero_value.precision();
            const Sweeper<F> sweeper = TrivialSweeper<F>(pr);
            const BoxDomainType domain{
                {2, 6}
            };
            const BoxDomainType other_domain{
                {3, 7}
            };
            const S coordinate = S::coordinate(domain, 0u, sweeper);
            S argument = (coordinate - N(4u, pr)) / N(4u, pr);
            argument.set_error(Error<F>(F(0.125_x, pr)));
            const S positive = argument + N(2u, pr);
            const S other = S::coordinate(other_domain, 0u, sweeper);
            const Vector<X> centre{X(4u, pr)};
            const auto evaluate_bounds = [&centre](const S& patch) -> X {
                const auto value = evaluate(patch, centre);
                if constexpr (Same<decltype(value), const X>) {
                    return value;
                } else {
                    return X(cast_singleton(value));
                }
            };
            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                const auto exp_model = approximate(Exp{}, argument, method, 4u);
                const auto normalized = approximate(Exp{}, argument.model(), method, 4u);
                ARIADNE_TESTING_PROVE(exp_model.domain() == domain);
                ARIADNE_TESTING_PROVE(same(exp_model.model(), normalized));
                ARIADNE_TESTING_PROVE(exp_model.precision() == pr);
                ARIADNE_TESTING_PROVE(refines(exp(X(-0.125_x, 0.125_x, pr)), evaluate_bounds(exp_model)));
                const auto minimum = approximate(Min{}, argument, -argument, method, 4u, 1u);
                ARIADNE_TESTING_PROVE(minimum.domain() == domain);
                ARIADNE_TESTING_PROVE(minimum.precision() == pr);
                ARIADNE_TESTING_PROVE(refines(X(-0.125_x, 0u, pr), evaluate_bounds(minimum)));
                const auto quotient = approximate(Div{}, argument, positive, method, 4u, 1u);
                const auto normalized_quotient = approximate(Div{}, argument.model(), positive.model(), method, 4u, 1u);
                ARIADNE_TESTING_PROVE(quotient.domain() == domain);
                ARIADNE_TESTING_PROVE(quotient.precision() == pr);
                ARIADNE_TESTING_PROVE(same(quotient.model(), normalized_quotient));
                ARIADNE_TESTING_PROVE(refines(X(-0.125_x, 0.125_x, pr) / X(1.875_x, 2.125_x, pr), evaluate_bounds(quotient)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Div{}, argument, other, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Div{}, positive, argument, method, 4u));
                const auto power = approximate(Pow{}, positive, -2, method, 4u, 1u);
                ARIADNE_TESTING_PROVE(power.domain() == domain);
                ARIADNE_TESTING_PROVE(power.precision() == pr);
                ARIADNE_TESTING_PROVE(refines(rec(sqr(X(1.875_x, 2.125_x, pr))), evaluate_bounds(power)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Min{}, argument, other, method, 4u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Log{}, argument, method, 4u));
            }
            ARIADNE_TESTING_EXPECT_EQUAL(argument.error().raw(), F(0.125_x, pr));
        };
        check.template operator()<ValidatedTaylorModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedTaylorModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedBoundsTaylorModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsTaylorModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalTaylorModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalTaylorModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Exercise independent construction, approximation and bounding end to end.
    Void test_configured_approximation() {
        const auto taylor_preset = PolynomialModelConfiguration::taylor();
        ARIADNE_TESTING_EXPECT_EQUAL(taylor_preset.approximation_method(), ApproximationMethod::Taylor);
        ARIADNE_TESTING_EXPECT_EQUAL(taylor_preset.polynomial_basis(), PolynomialBasis::Taylor);
        ARIADNE_TESTING_EXPECT_EQUAL(std::get<BoundingMethod>(taylor_preset.bounding_selection()), BoundingMethod::Taylor);
        const auto chebyshev_preset = PolynomialModelConfiguration::chebyshev();
        ARIADNE_TESTING_EXPECT_EQUAL(chebyshev_preset.approximation_method(), ApproximationMethod::Chebyshev);
        ARIADNE_TESTING_EXPECT_EQUAL(chebyshev_preset.polynomial_basis(), PolynomialBasis::Chebyshev);
        ARIADNE_TESTING_EXPECT_EQUAL(std::get<BoundingMethod>(chebyshev_preset.bounding_selection()), BoundingMethod::Chebyshev);
        const auto bernstein_preset = PolynomialModelConfiguration::bernstein();
        ARIADNE_TESTING_EXPECT_EQUAL(bernstein_preset.approximation_method(), ApproximationMethod::Bernstein);
        ARIADNE_TESTING_EXPECT_EQUAL(bernstein_preset.polynomial_basis(), PolynomialBasis::Bernstein);
        ARIADNE_TESTING_EXPECT_EQUAL(std::get<BoundingMethod>(bernstein_preset.bounding_selection()), BoundingMethod::Bernstein);
        const auto check = [this]<class F, class C>(typename F::PrecisionType pr) {
            using B = Bounds<F>;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const BoxDomainType domain{
                {-1, 1}
            };
            const BoxDomainType child{
                {0, 0.5_x}
            };
            const Vector<B> point{B(0.5_x, pr)};
            const auto as_bounds = [](const auto& value) -> B {
                if constexpr (Same<std::remove_cvref_t<decltype(value)>, B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            for (const auto basis: {PolynomialBasis::Taylor, PolynomialBasis::Chebyshev, PolynomialBasis::Bernstein}) {
                for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                    for (const auto bounding: {BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein}) {
                        const SizeType subdivision_depth = bounding == BoundingMethod::Bernstein ? 1u : 0u;
                        const PolynomialModelConfiguration configuration(method, basis, bounding, subdivision_depth);
                        const ConfiguredPolynomialModelFactory<C> factory(configuration, policy);
                        factory.create_coordinate(domain, 0u, [&](const auto& coordinate) {
                            using S = std::remove_cvref_t<decltype(coordinate)>;
                            using M = typename S::ModelType;
                            using N = typename S::NumericType;
                            const S argument = sqr(coordinate) + N(2u, pr);
                            const auto enclosure = configured_range(argument, configuration);
                            ARIADNE_TESTING_EXPECT_SAME(enclosure, argument.range(bounding, subdivision_depth));
                            ARIADNE_TESTING_EXPECT_SAME(configured_range(argument, child, configuration),
                                                        argument.range(child, bounding, subdivision_depth));
                            ARIADNE_TESTING_EXPECT_SAME(configured_range(argument.model(), configuration),
                                                        argument.model().range(bounding, subdivision_depth));
                            const S result = approximate(Log{}, argument, configuration, 3u, 2u);
                            const S explicit_result = approximate(Log{}, argument, method, 3u, 2u, bounding, subdivision_depth);
                            const M normalized = approximate(Log{}, argument.model(), configuration, 3u, 2u);
                            ARIADNE_TESTING_PROVE(same(result.model(), explicit_result.model()));
                            ARIADNE_TESTING_PROVE(same(result.model(), normalized));
                            ARIADNE_TESTING_PROVE(result.precision() == pr);
                            ARIADNE_TESTING_PROVE(result.domain() == domain);
                            ARIADNE_TESTING_PROVE(refines(log(B(2.25_x, pr)), as_bounds(evaluate(result, point))));
                            const auto opposite = basis == PolynomialBasis::Taylor ? PolynomialBasis::Chebyshev : PolynomialBasis::Taylor;
                            const PolynomialModelConfiguration mismatch(method, opposite, bounding, subdivision_depth);
                            ARIADNE_TESTING_EXPECT_EXCEPTION(configured_range(argument, mismatch));
                            ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Log{}, argument, mismatch, 3u));
                        });
                    }
                    const BoundingPolicy intersection({BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein});
                    const PolynomialModelConfiguration configuration(method, basis, intersection, 1u);
                    const ConfiguredPolynomialModelFactory<C> factory(configuration, policy);
                    factory.create_coordinate(domain, 0u, [&](const auto& coordinate) {
                        using S = std::remove_cvref_t<decltype(coordinate)>;
                        using N = typename S::NumericType;
                        const S positive = coordinate + N(2u, pr);
                        const auto power = approximate(Pow{}, positive, -2, configuration, 3u, 2u);
                        const auto root = approximate(Root{}, positive, 2, configuration, 3u, 2u);
                        const auto quotient = approximate(Div{}, coordinate, positive, configuration, 3u, 2u);
                        const auto minimum = approximate(Min{}, coordinate, positive, configuration, 3u, 2u);
                        ARIADNE_TESTING_PROVE(same(power.model(), approximate(Pow{}, positive, -2, method, 3u, 2u, intersection, 1u).model()));
                        ARIADNE_TESTING_PROVE(same(root.model(), approximate(Root{}, positive, 2, method, 3u, 2u, intersection, 1u).model()));
                        ARIADNE_TESTING_PROVE(same(quotient.model(), approximate(Div{}, coordinate, positive, method, 3u, 2u, intersection, 1u).model()));
                        ARIADNE_TESTING_PROVE(same(minimum.model(), approximate(Min{}, coordinate, positive, method, 3u, 2u, intersection, 1u).model()));
                        ARIADNE_TESTING_EXPECT_SAME(configured_range(positive, configuration), positive.range(intersection, 1u));
                        ARIADNE_TESTING_EXPECT_EXCEPTION(approximate(Log{}, coordinate, configuration, 3u, 2u));
                    });
                }
                const PolynomialModelConfiguration configuration(ApproximationMethod::Taylor, basis, BoundingMethod::Chebyshev);
                const ConfiguredPolynomialModelFactory<C> factory(configuration, policy);
                factory.create_identity(domain, [&](const auto& identity) {
                    const auto enclosure = configured_range(identity, configuration);
                    ARIADNE_TESTING_EXPECT_EQUAL(enclosure.dimension(), 1u);
                    // Keep the owning box alive while the assertion reads its component.
                    const auto explicit_enclosure = identity.range(BoundingMethod::Chebyshev);
                    ARIADNE_TESTING_EXPECT_SAME(enclosure[0], explicit_enclosure[0]);
                    ARIADNE_TESTING_EXPECT_SAME(enclosure[0], UpperInterval<F>(-1, 1, pr));
                });
                factory.create_zeros(0u, domain, [&](const auto& empty) {
                    ARIADNE_TESTING_EXPECT_EQUAL(configured_range(empty, child, configuration).dimension(), 0u);
                });
            }
        };
        check.template operator()<FloatDP, Bounds<FloatDP>>(dp);
        check.template operator()<FloatDP, UpperInterval<FloatDP>>(dp);
        check.template operator()<FloatMP, Bounds<FloatMP>>(MultiplePrecision(128u));
        check.template operator()<FloatMP, UpperInterval<FloatMP>>(MultiplePrecision(128u));
    }

    //! \brief Reconfigure a physical patch after each explicit certified basis change.
    //! \details The full static matrix is already exercised by test_configured_approximation.
    //! Here the source basis selects the approximation and the third basis selects bounding;
    //! the converted patch must retain its physical chart, precision and uniform remainder.
    Void test_configured_basis_transition() {
        const auto check = [this]<class F, class C>(typename F::PrecisionType pr) {
            using B = Bounds<F>;
            using T = TaylorModel<ValidatedTag, C>;
            using H = ChebyshevModel<ValidatedTag, C>;
            using R = BernsteinModel<ValidatedTag, C>;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const BoxDomainType domain{
                {2, 6}
            };
            const Vector<B> point{B(5u, pr)};
            const B expected_argument(2.375_x, 2.625_x, pr);
            const Error<F> remainder(F(0.125_x, pr));
            const auto as_bounds = [](const auto& value) -> B {
                if constexpr (Same<std::remove_cvref_t<decltype(value)>, B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            const auto make_patch = [&]<class M>() {
                using N = typename M::NumericType;
                M model = M::coordinate(1u, 0u, policy) + N(2u, pr);
                model.set_error(remainder);
                return ScaledFunctionPatch<M>(domain, model);
            };
            const auto taylor = make_patch.template operator()<T>();
            const auto chebyshev = make_patch.template operator()<H>();
            const auto bernstein = make_patch.template operator()<R>();
            const auto verify = [&](const auto& source, const auto& converted,
                                    PolynomialBasis source_basis, PolynomialBasis target_basis,
                                    ApproximationMethod method, BoundingMethod bounding) {
                using S = std::remove_cvref_t<decltype(converted)>;
                const SizeType depth = bounding == BoundingMethod::Bernstein ? 1u : 0u;
                const PolynomialModelConfiguration configuration(method, target_basis, bounding, depth);
                const PolynomialModelConfiguration old_configuration(method, source_basis, bounding, depth);
                ARIADNE_TESTING_PROVE(source.domain() == domain);
                ARIADNE_TESTING_PROVE(converted.domain() == domain);
                ARIADNE_TESTING_PROVE(converted.precision() == pr);
                ARIADNE_TESTING_EXPECT_EQUAL(converted.model().error().raw(), remainder.raw());
                ARIADNE_TESTING_PROVE(refines(expected_argument, as_bounds(evaluate(converted, point))));
                ARIADNE_TESTING_EXPECT_EXCEPTION(configured_range(converted, old_configuration));
                ARIADNE_TESTING_EXPECT_EXCEPTION(configured_range(source, configuration));
                ARIADNE_TESTING_EXPECT_SAME(configured_range(converted, configuration), converted.range(bounding, depth));
                const S result = approximate(Log{}, converted, configuration, 3u, 2u);
                const S explicit_result = approximate(Log{}, converted, method, 3u, 2u, bounding, depth);
                ARIADNE_TESTING_PROVE(same(result.model(), explicit_result.model()));
                ARIADNE_TESTING_PROVE(result.domain() == domain);
                ARIADNE_TESTING_PROVE(result.precision() == pr);
                ARIADNE_TESTING_PROVE(refines(log(expected_argument), as_bounds(evaluate(result, point))));
                // The original patch remains usable under its own storage configuration.
                ARIADNE_TESTING_EXPECT_EQUAL(source.model().error().raw(), remainder.raw());
                ARIADNE_TESTING_PROVE(refines(expected_argument, as_bounds(evaluate(source, point))));
                ARIADNE_TESTING_EXPECT_SAME(configured_range(source, old_configuration), source.range(bounding, depth));
            };
            verify(taylor, to_chebyshev_patch(taylor), PolynomialBasis::Taylor, PolynomialBasis::Chebyshev,
                   ApproximationMethod::Taylor, BoundingMethod::Bernstein);
            verify(taylor, to_bernstein_patch(taylor), PolynomialBasis::Taylor, PolynomialBasis::Bernstein,
                   ApproximationMethod::Taylor, BoundingMethod::Chebyshev);
            verify(chebyshev, to_taylor_patch(chebyshev), PolynomialBasis::Chebyshev, PolynomialBasis::Taylor,
                   ApproximationMethod::Chebyshev, BoundingMethod::Bernstein);
            verify(chebyshev, to_bernstein_patch(chebyshev), PolynomialBasis::Chebyshev, PolynomialBasis::Bernstein,
                   ApproximationMethod::Chebyshev, BoundingMethod::Taylor);
            verify(bernstein, to_taylor_patch(bernstein), PolynomialBasis::Bernstein, PolynomialBasis::Taylor,
                   ApproximationMethod::Bernstein, BoundingMethod::Chebyshev);
            verify(bernstein, to_chebyshev_patch(bernstein), PolynomialBasis::Bernstein, PolynomialBasis::Chebyshev,
                   ApproximationMethod::Bernstein, BoundingMethod::Taylor);
        };
        check.template operator()<FloatDP, Bounds<FloatDP>>(dp);
        check.template operator()<FloatDP, UpperInterval<FloatDP>>(dp);
        check.template operator()<FloatMP, Bounds<FloatMP>>(MultiplePrecision(128u));
        check.template operator()<FloatMP, UpperInterval<FloatMP>>(MultiplePrecision(128u));
    }

    //! \brief Compose in the selected basis without losing the explicit inner-domain certificate.
    Void test_configured_composition() {
        const auto check = [this]<class F, class C>(typename F::PrecisionType pr) {
            using B = Bounds<F>;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const BoxDomainType outer_domain{
                {2, 6}
            };
            const BoxDomainType inner_domain{
                {10, 14}
            };
            const Vector<B> point{B(13u, pr)};
            const Vector<B> normalized_point{B(0.5_x, pr)};
            const auto as_bounds = [](const auto& value) -> B {
                if constexpr (Same<std::remove_cvref_t<decltype(value)>, B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            for (const auto basis: {PolynomialBasis::Taylor, PolynomialBasis::Chebyshev, PolynomialBasis::Bernstein}) {
                const PolynomialModelConfiguration configuration(
                    ApproximationMethod::Taylor, basis, BoundingMethod::Bernstein, 2u);
                const ConfiguredPolynomialModelFactory<C> factory(configuration, policy);
                factory.dispatch([&](auto tag) {
                    using M = typename decltype(tag)::type;
                    using S = ScaledFunctionPatch<M>;
                    using V = VectorScaledFunctionPatch<M>;
                    using N = typename M::NumericType;
                    const auto check_point_value = [&](const auto& value, const B& expected) {
                        const B actual = as_bounds(value);
                        if (basis == PolynomialBasis::Bernstein) {
                            // Dense control arithmetic rounds during de Casteljau evaluation;
                            // require the exact mathematical value to be enclosed, not identical.
                            ARIADNE_TESTING_PROVE(refines(expected, actual));
                        } else {
                            ARIADNE_TESTING_EXPECT_SAME(actual, expected);
                        }
                    };
                    const M x = M::coordinate(1u, 0u, policy);
                    const M inside = hlf(sqr(x + N(0.5_x, pr))) - N(1u, pr);
                    const Vector<M> input{inside};
                    const auto scalar = configured_compose(x, input, configuration);
                    check_point_value(evaluate(scalar, normalized_point), B(-0.5_x, pr));
                    ARIADNE_TESTING_PROVE(same(scalar, x.checked_compose(input, BoundingMethod::Bernstein, 2u)));
                    const Vector<M> outputs{x, sqr(x)};
                    const auto vector = configured_compose(outputs, input, configuration);
                    check_point_value(evaluate(vector.get(0u), normalized_point), B(-0.5_x, pr));
                    check_point_value(evaluate(vector.get(1u), normalized_point), B(0.25_x, pr));
                    const auto empty = configured_compose(Vector<M>(0u, x), input, configuration);
                    ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
                    ARIADNE_TESTING_EXPECT_EQUAL(empty.zero_element().argument_size(), 1u);
                    ARIADNE_TESTING_PROVE(empty.zero_element().precision() == pr);
                    M outside = inside;
                    outside.set_error(Error<F>(F(0.125_x, pr)));
                    const Vector<M> invalid{outside};
                    ARIADNE_TESTING_EXPECT_EXCEPTION(configured_compose(x, invalid, configuration));
                    ARIADNE_TESTING_EXPECT_EXCEPTION(configured_compose(outputs, invalid, configuration));
                    ARIADNE_TESTING_EXPECT_EXCEPTION(configured_compose(Vector<M>(0u, x), invalid, configuration));

                    // The inner physical value is 4+2*inside. At x=13 it is 3.
                    // The outer and inner physical domains are deliberately different.
                    const S physical_input(inner_domain, inside * N(2u, pr) + N(4u, pr));
                    const V inner(inner_domain, Vector<M>{physical_input.model()});
                    const S outer = S::coordinate(outer_domain, 0u, policy);
                    const auto result = configured_compose(outer, inner, configuration);
                    ARIADNE_TESTING_PROVE(result.domain() == inner_domain);
                    ARIADNE_TESTING_PROVE(result.precision() == pr);
                    check_point_value(evaluate(result, point), B(3u, pr));
                    const auto identity = configured_compose(V::identity(outer_domain, policy), inner, configuration);
                    ARIADNE_TESTING_PROVE(identity.domain() == inner_domain);
                    const auto values = evaluate(identity, point);
                    check_point_value(values.get(0u), B(3u, pr));
                    const auto empty_patch = configured_compose(V(0u, outer_domain, policy), inner, configuration);
                    ARIADNE_TESTING_EXPECT_EQUAL(empty_patch.result_size(), 0u);
                    ARIADNE_TESTING_PROVE(empty_patch.domain() == inner_domain);
                    ARIADNE_TESTING_PROVE(empty_patch.precision() == pr);
                    const V invalid_inner(inner_domain, Vector<M>{outside * N(2u, pr) + N(4u, pr)});
                    ARIADNE_TESTING_EXPECT_EXCEPTION(configured_compose(outer, invalid_inner, configuration));
                    const auto other_basis = basis == PolynomialBasis::Taylor ? PolynomialBasis::Chebyshev : PolynomialBasis::Taylor;
                    const PolynomialModelConfiguration mismatch(ApproximationMethod::Taylor, other_basis, BoundingMethod::Bernstein, 2u);
                    ARIADNE_TESTING_EXPECT_EXCEPTION(configured_compose(outer, inner, mismatch));
                    if constexpr (Same<F, FloatMP>) {
                        const Sweeper<F> wrong = TrivialSweeper<F>(MultiplePrecision(256u));
                        const Vector<M> wrong_precision{M::coordinate(1u, 0u, wrong)};
                        ARIADNE_TESTING_EXPECT_EXCEPTION(configured_compose(x, wrong_precision, configuration));
                    }
                });
            }
        };
        check.template operator()<FloatDP, Bounds<FloatDP>>(dp);
        check.template operator()<FloatDP, UpperInterval<FloatDP>>(dp);
        check.template operator()<FloatMP, Bounds<FloatMP>>(MultiplePrecision(128u));
        check.template operator()<FloatMP, UpperInterval<FloatMP>>(MultiplePrecision(128u));
    }

    //! \brief Preserve the exact-square and swept-remainder regression.
    Void test_polynomial_model() {
        using M = ValidatedTaylorModelDP;
        const SweeperDP sweeper = TrivialSweeper<FloatDP>(dp);
        const M zero = M::zero(1u, sweeper);
        ARIADNE_TESTING_EXPECT_EQUAL(zero.error().raw(), FloatDP(0, dp));
        const M unit = M::coordinate(1u, 0u, sweeper);
        M square = validated_taylor_approximation(Sqr{}, unit, FloatDP(0, dp), 2u);
        const M& exact_square = square;
        ARIADNE_TESTING_EXPECT_EQUAL(exact_square.degree(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(exact_square[MultiIndex{0}], FloatDP(0, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(exact_square[MultiIndex{1}], FloatDP(0, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(exact_square[MultiIndex{2}], FloatDP(1, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(exact_square.error().raw(), FloatDP(0, dp));
        square.sweep(ThresholdSweeper<FloatDP>(dp, FloatDP(0, dp)));
        ARIADNE_TESTING_EXPECT_EQUAL(exact_square[MultiIndex{2}], FloatDP(1, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(exact_square.error().raw(), FloatDP(0, dp));
        // Native sweep uses a strict threshold; exercise removal above it.
        square.sweep(ThresholdSweeper<FloatDP>(dp, FloatDP(2, dp)));
        ARIADNE_TESTING_EXPECT_EQUAL(exact_square[MultiIndex{2}], FloatDP(0, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(exact_square.error().raw(), FloatDP(1, dp));
        const M constant_argument = M::constant(1u, FloatDPBounds(2, dp), sweeper);
        const M constant_square = validated_taylor_approximation(Sqr{}, constant_argument, FloatDP(2, dp), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(constant_square[MultiIndex{0}], FloatDP(4, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(constant_square.error().raw(), FloatDP(0, dp));
    }
    //! \brief Exercise the refined scalar residual through native model composition.
    //! \details One singular operator across the three approximation methods
    //! and the three stored bases, with Bounds and Interval at DP and MP128.
    //! The high-degree scalar quality regression is kept separate.
    Void test_configured_singular_residual_parity() {
        const auto check = [this]<class F, class C>(typename F::PrecisionType pr) {
            using B = Bounds<F>;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const BoxDomainType domain{
                {0, 1}
            };
            const auto as_bounds = [](const auto& value) -> B {
                if constexpr (Same<std::remove_cvref_t<decltype(value)>, B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            for (const auto basis: {PolynomialBasis::Taylor, PolynomialBasis::Chebyshev, PolynomialBasis::Bernstein}) {
                for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
                    const PolynomialModelConfiguration configuration(method, basis, BoundingMethod::Bernstein);
                    const ConfiguredPolynomialModelFactory<C> factory(configuration, policy);
                    factory.create_coordinate(domain, 0u, [&](const auto& coordinate) {
                        using S = std::remove_cvref_t<decltype(coordinate)>;
                        using M = typename S::ModelType;
                        using N = typename S::NumericType;
                        using E = typename M::ErrorType;
                        static_assert(Same<typename M::CoefficientType, C>);
                        const S coarse = approximate(Sqrt{}, coordinate, configuration, 4u, 0u);
                        const S fine = approximate(Sqrt{}, coordinate, configuration, 4u, 6u);
                        ARIADNE_TESTING_PROVE(fine.domain() == domain);
                        ARIADNE_TESTING_PROVE(fine.precision() == pr);
                        ARIADNE_TESTING_PROVE(fine.model().error().raw().precision() == pr);
                        ARIADNE_TESTING_PROVE(fine.model().error().raw() < coarse.model().error().raw());
                        // Only the uniform error should change when the
                        // certificate cover is refined at fixed degree.
                        M coarse_polynomial = coarse.model();
                        M fine_polynomial = fine.model();
                        coarse_polynomial.set_error(E(0u, pr));
                        fine_polynomial.set_error(E(0u, pr));
                        ARIADNE_TESTING_PROVE(same(coarse_polynomial, fine_polynomial));
                        for (ExactDouble sample: {0.0_x, 0.25_x, 0.5_x, 0.75_x, 1.0_x}) {
                            const B x(sample, pr);
                            ARIADNE_TESTING_PROVE(refines(sqrt(x), as_bounds(evaluate(fine, Vector<B>{x}))));
                        }
                        // A nonzero inner remainder is part of the complete
                        // certified range [0,1], not an additional outer
                        // scalar error to discard or a reason to clip input.
                        S uncertain = coordinate * N(0.5_x, pr) + N(0.25_x, pr);
                        uncertain.set_error(E(0.25_x, pr));
                        const S propagated = approximate(Sqrt{}, uncertain, configuration, 4u, 2u);
                        for (ExactDouble sample: {0.0_x, 0.5_x, 1.0_x}) {
                            const B x(sample, pr);
                            const B input = x * B(0.5_x, pr) + B(0u, 0.5_x, pr);
                            ARIADNE_TESTING_PROVE(refines(sqrt(input), as_bounds(evaluate(propagated, Vector<B>{x}))));
                        }
                        ARIADNE_TESTING_EXPECT_EQUAL(uncertain.model().error().raw(), F(0.25_x, pr));
                        ARIADNE_TESTING_EXPECT_EQUAL(coordinate.model().error().raw(), F(0u, pr));
                        ARIADNE_TESTING_PROVE(propagated.domain() == domain);
                        ARIADNE_TESTING_PROVE(propagated.precision() == pr);
                    });
                }
            }
        };
        check.template operator()<FloatDP, Bounds<FloatDP>>(dp);
        check.template operator()<FloatDP, UpperInterval<FloatDP>>(dp);
        check.template operator()<FloatMP, Bounds<FloatMP>>(MultiplePrecision(128u));
        check.template operator()<FloatMP, UpperInterval<FloatMP>>(MultiplePrecision(128u));
    }

    //! \brief Retain the Taylor polynomial and refine only its singular residual.
    Void test_taylor_singular_residual_quality() {
        const auto check = [this]<class PR>(PR precision) {
            using F = RawFloat<PR>;
            using B = FloatBounds<PR>;
            namespace Detail = PolynomialApproximationDetail;
            const auto verify = [&](auto op, const B& domain, const F& centre,
                                    DegreeType grade, SizeType depth, bool strict_improvement) {
                const auto series = Detail::make_taylor_series(op, B(centre));
                const auto polynomial_at = [&](const B& point) {
                    const B displacement = point - B(centre);
                    B value = series[grade];
                    for (DegreeType k = grade; k != 0u; --k) {
                        value = series[k - 1u] + displacement * value;
                    }
                    return value;
                };
                // Recompute the legacy physical-cover residual independently.
                const auto previous = Detail::certify_interval_residual(domain, depth, [&](const B& cell) {
                    return op(cell) - polynomial_at(cell);
                });
                const auto current = certified_taylor_truncation_error(op, domain, centre, grade, depth);
                ARIADNE_TESTING_PROVE(current.raw().precision() == precision);
                ARIADNE_TESTING_PROVE(current.raw() <= previous.raw());
                if (strict_improvement) {
                    ARIADNE_TESTING_PROVE(current.raw() < previous.raw());
                } else {
                    // Only depth-zero square root uses the hull in production;
                    // all other tested singular Taylor cases retain the baseline.
                    ARIADNE_TESTING_EXPECT_EQUAL(current.raw(), previous.raw());
                }
                const auto controls = Detail::taylor_residual_controls(series, domain, centre, grade);
                ARIADNE_TESTING_PROVE(controls.has_value());
                if (!controls) {
                    return;
                }
                for (ExactDouble sample: {0.0_x, 0.125_x, 0.25_x, 0.5_x, 0.75_x, 0.875_x, 1.0_x}) {
                    const B unit(sample, precision);
                    const B point = B(domain.lower_raw()) + (B(domain.upper_raw()) - B(domain.lower_raw())) * unit;
                    const B value = polynomial_at(point);
                    const B transformed = evaluate(*controls, Vector<B>{unit});
                    // The two interval evaluations enclose the same exact
                    // polynomial; neither coefficient enclosure must refine the other.
                    ARIADNE_TESTING_PROVE(value.lower_raw() <= transformed.upper_raw());
                    ARIADNE_TESTING_PROVE(transformed.lower_raw() <= value.upper_raw());
                    const F error = current.raw();
                    ARIADNE_TESTING_PROVE(refines(op(point), value + B(-error, error)));
                }
            };
            const B positive(0u, 1u, precision);
            const B symmetric(-1, 1, precision);
            verify(Sqrt{}, positive, F(0.5_x, precision), 4u, 0u, true);
            verify(Sqrt{}, positive, F(0.75_x, precision), 8u, 4u, false);
            verify(Asin{}, symmetric, F(0u, precision), 8u, 4u, false);
            verify(Acos{}, symmetric, F(0.25_x, precision), 4u, 4u, false);
            verify(Detail::IntegerRoot{3}, symmetric, F(0.5_x, precision), 4u, 0u, false);
            verify(Detail::IntegerRoot{3}, symmetric, F(0.5_x, precision), 4u, 4u, false);
            verify(Detail::IntegerRoot{3}, symmetric, F(-0.5_x, precision), 4u, 4u, false);
            ARIADNE_TESTING_EXPECT_EQUAL(certified_taylor_truncation_error(Sqrt{}, positive,
                                                                           F(0u, precision), 0u)
                                             .raw(),
                                         F(1u, precision));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_taylor_truncation_error(Sqrt{}, positive,
                                                                               F(0u, precision), 1u));
        };
        check(dp);
        check(MultiplePrecision(128u));
    }

    //! \brief Independently qualify the shared residual kernel on an exact polynomial.
    //! \details For p(u)=u(1-u) the degree-two Bernstein controls are
    //! (0,1/2,0), and the exact maximum is 1/4 at u=1/2.
    //! One half split attains that maximum; the minimum rule must keep
    //! a tighter independent baseline when the unsplit hull is looser.
    Void test_residual_control_hull_contract() {
        const auto check = [this]<class PR>(PR precision) {
            using F = RawFloat<PR>;
            using B = FloatBounds<PR>;
            namespace Detail = PolynomialApproximationDetail;
            MultivariateBernsteinPolynomial<B> controls(MultiIndex{2u}, precision);
            controls.set_coefficient(MultiIndex{0u}, B(0u, precision));
            controls.set_coefficient(MultiIndex{1u}, B(0.5_x, precision));
            controls.set_coefficient(MultiIndex{2u}, B(0u, precision));
            const auto zero_image = [&](const B&) { return B(0u, precision); };
            const Error<F> baseline(F(0.375_x, precision));
            const auto unsplit = Detail::bernstein_residual_bound(controls, 0u, zero_image);
            const auto split = Detail::bernstein_residual_bound(controls, 1u, zero_image);
            ARIADNE_TESTING_PROVE(unsplit.has_value());
            ARIADNE_TESTING_PROVE(split.has_value());
            if (!unsplit || !split) {
                return;
            }
            ARIADNE_TESTING_EXPECT_EQUAL(*unsplit, F(0.5_x, precision));
            ARIADNE_TESTING_EXPECT_EQUAL(*split, F(0.25_x, precision));
            ARIADNE_TESTING_PROVE(unsplit->precision() == precision);
            ARIADNE_TESTING_PROVE(split->precision() == precision);
            const auto retained = Detail::refine_residual_certificate(baseline, controls, 0u, zero_image);
            const auto tightened = Detail::refine_residual_certificate(baseline, controls, 1u, zero_image);
            ARIADNE_TESTING_EXPECT_EQUAL(retained.raw(), baseline.raw());
            ARIADNE_TESTING_EXPECT_EQUAL(tightened.raw(), F(0.25_x, precision));
            ARIADNE_TESTING_PROVE(tightened.raw().precision() == precision);
            ARIADNE_TESTING_EXPECT_SAME(controls[MultiIndex{0u}], B(0u, precision));
            ARIADNE_TESTING_EXPECT_SAME(controls[MultiIndex{1u}], B(0.5_x, precision));
            ARIADNE_TESTING_EXPECT_SAME(controls[MultiIndex{2u}], B(0u, precision));
        };
        check(dp);
        // A nondefault MP bit count specifically tests precision propagation,
        // rather than duplicating the full MP128 functional matrix.
        check(MultiplePrecision(80u));
    }

    //! \brief Regression on certificate quality, not merely sampled inclusion.
    Void test_nonsmooth_residual_quality() {
        const auto check = [this]<class PR>(PR precision) {
            using F = RawFloat<PR>;
            using B = FloatBounds<PR>;
            const B domain(-1, 1, precision);
            const auto coarse = certified_chebyshev_interpolation(Abs{}, domain, 16u, 2u);
            const auto fine = certified_chebyshev_interpolation(Abs{}, domain, 16u, 6u);
            const auto deep = certified_chebyshev_interpolation(Abs{}, domain, 16u, 8u);
            const auto sampled_coarse = certified_bernstein_sampling(Abs{}, domain, 16u, 2u);
            const auto sampled = certified_bernstein_sampling(Abs{}, domain, 16u, 8u);
            ARIADNE_TESTING_PROVE(fine.remainder.raw() < F(0.125_x, precision));
            ARIADNE_TESTING_PROVE(deep.remainder.raw() < F(0.0625_x, precision));
            ARIADNE_TESTING_PROVE(sampled.remainder.raw() < F(0.25_x, precision));
            ARIADNE_TESTING_PROVE(deep.remainder.raw() <= fine.remainder.raw());
            ARIADNE_TESTING_PROVE(fine.remainder.raw() <= coarse.remainder.raw());
            ARIADNE_TESTING_PROVE(sampled.remainder.raw() <= sampled_coarse.remainder.raw());
            for (DegreeType k = 0u; k <= 16u; ++k) {
                const MultiIndex index{k};
                ARIADNE_TESTING_EXPECT_SAME(coarse.polynomial[index], deep.polynomial[index]);
                ARIADNE_TESTING_EXPECT_SAME(sampled_coarse.polynomial[index], sampled.polynomial[index]);
            }
            const B unit_domain(0u, 1u, precision);
            const auto root = certified_chebyshev_interpolation(Sqrt{}, unit_domain, 16u, 8u);
            ARIADNE_TESTING_PROVE(root.remainder.raw() < F(0.0625_x, precision));
            const auto cube = certified_chebyshev_interpolation(PolynomialApproximationDetail::IntegerRoot{3}, domain, 16u, 8u);
            ARIADNE_TESTING_PROVE(cube.remainder.raw() < F(0.25_x, precision));
            for (ExactDouble sample: {0.0_x, 0.125_x, 0.25_x, 0.5_x, 0.75_x, 0.875_x, 1.0_x}) {
                const B unit(sample, precision);
                const B centered = B(2u, precision) * unit - B(1u, precision);
                const auto enclose = [&](const auto& source, const B& coordinate) {
                    const auto e = source.remainder.raw();
                    return evaluate(source.polynomial, Vector<B>{coordinate}) + B(-e, e);
                };
                ARIADNE_TESTING_PROVE(refines(abs(centered), enclose(deep, centered)));
                ARIADNE_TESTING_PROVE(refines(abs(centered), enclose(sampled, unit)));
                ARIADNE_TESTING_PROVE(refines(sqrt(unit), enclose(root, centered)));
                ARIADNE_TESTING_PROVE(refines(PolynomialApproximationDetail::IntegerRoot{3}(centered), enclose(cube, centered)));
            }
            ARIADNE_TESTING_PROVE(deep.remainder.raw().precision() == precision);
            ARIADNE_TESTING_PROVE(sampled.remainder.raw().precision() == precision);
        };
        check(dp);
        check(MultiplePrecision(128u));
    }

    //! \brief Independently qualify native sampled controls and the uniform analytic certificate.
    Void test_bernstein_sampling_certificate() {
        const auto check = [this]<class PR>(PR precision) {
            using F = RawFloat<PR>;
            using B = FloatBounds<PR>;
            const B domain(-1, 1, precision);
            const auto square = certified_bernstein_sampling(Sqr{}, domain, 4u);
            ARIADNE_TESTING_EXPECT_EQUAL(square.polynomial.degree(), 4u);
            ARIADNE_TESTING_EXPECT_EQUAL(square.polynomial.number_of_terms(), 5u);
            ARIADNE_TESTING_EXPECT_SAME(square.polynomial[MultiIndex{0u}], B(1u, precision));
            ARIADNE_TESTING_EXPECT_SAME(square.polynomial[MultiIndex{1u}], B(0.25_x, precision));
            ARIADNE_TESTING_EXPECT_SAME(square.polynomial[MultiIndex{2u}], B(0u, precision));
            ARIADNE_TESTING_EXPECT_SAME(square.polynomial[MultiIndex{3u}], B(0.25_x, precision));
            ARIADNE_TESTING_EXPECT_SAME(square.polynomial[MultiIndex{4u}], B(1u, precision));
            ARIADNE_TESTING_EXPECT_EQUAL(square.remainder.raw(), F(0.25_x, precision));
            const auto finer = certified_bernstein_sampling(Sqr{}, domain, 8u);
            ARIADNE_TESTING_EXPECT_EQUAL(finer.remainder.raw(), F(0.125_x, precision));
            const auto enclosure = [&](const auto& source, const B& unit) {
                const auto error = source.remainder.raw();
                return evaluate(source.polynomial, Vector<B>{unit}) + B(-error, error);
            };
            for (ExactDouble sample: {0.0_x, 0.25_x, 0.5_x, 0.75_x, 1.0_x}) {
                const B unit(sample, precision);
                const B physical = B(2u, precision) * unit - B(1u, precision);
                ARIADNE_TESTING_PROVE(refines(sqr(physical), enclosure(square, unit)));
                ARIADNE_TESTING_PROVE(refines(sqr(physical), enclosure(finer, unit)));
            }
            const B positive(2u, 6u, precision);
            const auto affine = certified_bernstein_sampling(Abs{}, positive, 4u);
            ARIADNE_TESTING_EXPECT_EQUAL(affine.remainder.raw(), F(0u, precision));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(affine, B(0.75_x, precision)), B(5u, precision));
            const auto rational_nodes = certified_bernstein_sampling(Sqr{}, B(0u, 1u, precision), 3u);
            ARIADNE_TESTING_PROVE(refines(B(Rational(1, 9), precision), rational_nodes.polynomial[MultiIndex{1u}]));
            ARIADNE_TESTING_PROVE(refines(B(Rational(4, 9), precision), rational_nodes.polynomial[MultiIndex{2u}]));
            const auto cusp = certified_bernstein_sampling(Abs{}, domain, 4u, 4u);
            const auto root = certified_bernstein_sampling(Sqrt{}, B(0u, 1u, precision), 4u, 4u);
            for (ExactDouble sample: {0.0_x, 0.25_x, 1.0_x}) {
                const B unit(sample, precision);
                ARIADNE_TESTING_PROVE(refines(abs(B(2u, precision) * unit - B(1u, precision)), enclosure(cusp, unit)));
                ARIADNE_TESTING_PROVE(refines(sqrt(unit), enclosure(root, unit)));
            }
            const auto singleton = certified_bernstein_sampling(Rec{}, B(2u, precision), 8u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.polynomial.degree(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.remainder.raw(), F(0u, precision));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(singleton, B(0u, precision)), B(0.5_x, precision));
            const auto constant = certified_bernstein_sampling(Sqr{}, positive, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(constant.polynomial.degree(), 0u);
            ARIADNE_TESTING_PROVE(refines(B(4u, 36u, precision), enclosure(constant, B(0u, precision))));
            ARIADNE_TESTING_PROVE(square.polynomial.precision() == precision);
            ARIADNE_TESTING_PROVE(square.remainder.raw().precision() == precision);
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_bernstein_sampling(Rec{}, domain, 4u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_bernstein_sampling(Sqrt{}, domain, 4u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_bernstein_sampling(Sqr{}, domain, 129u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(certified_bernstein_sampling(Sqr{}, domain, 4u, 9u));
        };
        check(dp);
        check(MultiplePrecision(128u));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_polynomial_approximation");
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_taylor_certificate);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_chebyshev_interpolation);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_model_composition);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_chebyshev_model_composition);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_approximation_dispatch);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_approximation_bounding_selection);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_restricted_approximation_domains);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_square_root_approximations);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_inverse_circular_approximations);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_tangent_approximations);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_absolute_value_approximations);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_lattice_approximations);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_integer_power_approximations);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_integer_root_approximations);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_physical_approximation_dispatch);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_configured_approximation);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_configured_basis_transition);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_configured_composition);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_polynomial_model);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_bernstein_sampling_certificate);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_nonsmooth_residual_quality);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_residual_control_hull_contract);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_taylor_singular_residual_quality);
    ARIADNE_TESTING_ADD_TEST(TestPolynomialApproximation, test_configured_singular_residual_parity);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
