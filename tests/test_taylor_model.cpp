/***************************************************************************
 *            test_taylor_model.cpp
 *
 *  Copyright  2008-20  Pieter Collins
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

#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>

#include "algebra/differential.hpp"
#include "algebra/matrix.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/vector.hpp"
#include "function/function.hpp"
#include "function/taylor_model.hpp"
#include "function/taylor_model.tpl.hpp"
#include "numeric/numeric.hpp"
#include "polynomial_model_contract.hpp"

#include "ariadne-testing.hpp"

using std::cerr;
using std::cout;
using std::endl;
using namespace Ariadne;

extern template Ariadne::Nat Ariadne::Error<Ariadne::FloatDP>::output_places;
extern template Ariadne::Nat Ariadne::Error<Ariadne::FloatMP>::output_places;

template<class T>
concept HasClobber = requires(T& t) { t.clobber(); };

template<class T>
void do_clobber(T& t) {
    if constexpr (HasClobber<T>) {
        t = t.clobber();
    }
}

template<class T, class = decltype(declval<T>().norm())>
decltype(declval<T>().norm()) norm(T& t, int = 0) { return t.norm(); }
template<class T>
T norm(const T& t) { return t; }

inline Vector<Dyadic> v(Nat n, Nat i) { return Vector<Dyadic>::unit(n, i); }
template<class F>
ValidatedTaylorModel<F> ctm(Nat m, double c, Sweeper<F> swp) {
    typedef typename F::PrecisionType PR;
    return ValidatedTaylorModel<F>::constant(m, Float<PR>(c), swp);
}
template<class F>
ValidatedTaylorModel<F> ctm(Nat m, Sweeper<F> swp) {
    typedef typename F::PrecisionType PR;
    return ValidatedTaylorModel<F>::constant(m, Float<PR>(1.0_x), swp);
}
// template<class F> ValidatedTaylorModel<F> tm(Nat m, Nat i, Sweeper swp) { return ValidatedTaylorModelType::coordinate(m,i,swp); }

// Allow addition and multiplication by double
template<class F, SameAs<double> D>
ValidatedTaylorModel<F> operator+(D d, ValidatedTaylorModel<F> tm) {
    typedef typename F::PrecisionType PR;
    return Float<PR>(d) + tm;
}
template<class F, SameAs<double> D>
ValidatedTaylorModel<F> operator-(D d, ValidatedTaylorModel<F> tm) {
    typedef typename F::PrecisionType PR;
    return Float<PR>(d) - tm;
}
template<class F, SameAs<double> D>
ValidatedTaylorModel<F> operator*(D d, ValidatedTaylorModel<F> tm) {
    typedef typename F::PrecisionType PR;
    return Float<PR>(d) * tm;
}

// Allow carat for power
template<class F>
ValidatedTaylorModel<F> operator^(ValidatedTaylorModel<F> tm, Nat m) { return pow(tm, m); }
template<class F>
ValidatedTaylorModel<F> clobber(ValidatedTaylorModel<F> tm) {
    tm.clobber();
    return tm;
}

template<class A>
void display_difference(const A& res, const A& exp) {
    auto tol = exp.error();
    const_cast<A&>(exp).clobber();
    auto dif = res - exp;
    auto err = norm(dif);
    std::cerr << "\nres=" << res << "\nexp=" << exp << "\ndif=" << dif << "\nerr=" << err << "\ntol=" << tol << "\n";
}

template<class F>
class TestTaylorModel : public Ariadne::Testing::ContextFixture {
    typedef PrecisionType<F> PR;
    typedef MultiIndex MI;
    typedef Expansion<MI, F> E;
    typedef MultivariatePolynomial<F> P;
    typedef ValidatedTaylorModel<F> T;
    typedef Expansion<MI, F> ExpansionType;

  public:
    typedef TaylorModel<ValidatedTag, UpperInterval<F>> IntervalTaylorModelType;
    typedef TaylorModel<ValidatedTag, F> ValidatedTaylorModelType;
    typedef TaylorModel<ApproximateTag, F> ApproximateTaylorModelType;
    typedef F FloatType;

  public:
    Sweeper<F> swp;
    PR pr;
    ValidatedTaylorModelType x0, x1, x2, r, o;

  public:
    TestTaylorModel(Ariadne::Testing::Context& context, Sweeper<F> swp);

  public:
    Void test_concept();
    void set_up() {
        Float<PR>::set_output_places(18);
        FloatBounds<PR>::set_output_places(18);
    }
    Void test_constructors();
    Void test_approximate_limitations();
    Void test_exact_expansion_constructor();
    Void test_native_expansion_access();
    Void test_assign();
    Void test_predicates();
    Void test_approximation();
    Void test_unscale();
    Void test_evaluate();
    Void test_arithmetic();
    Void test_interval_arithmetic();
    Void test_range();
    Void test_bernstein_range();
    Void test_bernstein_subbox_range();
    Void test_bernstein_subdivision_range();
    Void test_functions();
    Void test_rescale();
    Void test_restrict();
    Void test_refinement();
    Void test_split();
    Void test_antiderivative();
    Void test_derivative_contract();
    Void test_normalized_affine_calculus();
    Void test_compose();
    Void test_fma_remainder_evidence();
    Void test_additive_remainder_evidence();
    Void test_scalar_remainder_evidence();
    Void test_remainder_trace();
    Void test_traced_horner_evaluation();
    Void test_normalized_composition_evidence();
    Void test_physical_composition_evidence();
    Void test_vector_composition_evidence();
    Void test_rounded_composition_evidence();
    Void test_recondition();
    Void test_dense_roundoff_cache();
    Void test_exact_coefficient_roundoff();
    Void test_early_degree_cutoff();
};

template<class F>
TestTaylorModel<F>::TestTaylorModel(Ariadne::Testing::Context& context, Sweeper<F> sweeper)
    : Ariadne::Testing::ContextFixture(context), swp(sweeper), pr(sweeper.precision()), x0(ValidatedTaylorModelType::coordinate(2, 0, swp)), x1(ValidatedTaylorModelType::coordinate(2, 1, swp)), x2(ValidatedTaylorModelType::zero(2, swp)), r(ValidatedTaylorModelType::unit_ball(2, swp)), o(ValidatedTaylorModelType::constant(2, Dyadic(1), swp)) {
}

template<class F>
Void TestTaylorModel<F>::test_concept() {
    const Float<PR> f = {0, pr};
    const FloatBounds<PR> i;
    const Vector<Float<PR>> vf;
    const Vector<FloatBounds<PR>> vi;
    const ValidatedTaylorModelType t(0, swp);
    ValidatedTaylorModelType tr(0, swp);

    tr = t + f;
    tr = t - f;
    tr = t * f;
    tr = t / f;
    tr = f + t;
    tr = f - t;
    tr = f * t;
    tr = f / t;
    tr = t + i;
    tr = t - i;
    tr = t * i;
    tr = t / i;
    tr = i + t;
    tr = i - t;
    tr = i * t;
    tr = i / t;
    tr = t + t;
    tr = t - t;
    tr = t * t;
    tr = t / t;

    tr += f;
    tr -= f;
    tr *= f;
    tr /= f;
    tr += i;
    tr -= i;
    tr *= i;
    tr /= i;
    tr += t;
    tr -= t;

    tr = exp(t);
    tr = log(t);
    tr = sqrt(t);
    tr = sin(t);
    tr = cos(t);
    tr = tan(t);
    tr = tanh(t);
    // tr=asin(t); tr=acos(t); tr=atan(t);

    tr.sweep();
    tr.clobber();

    evaluate(t, vi);
    t.domain();
    t.range();
    t.expansion();
    t.error();
}

template<class F>
Void TestTaylorModel<F>::test_constructors() {
    [[maybe_unused]] ExpansionType raw_expansion({
                                                     {{0, 0},  1.0_x},
                                                     {{1, 0},  2.0_x},
                                                     {{0, 1},  3.0_x},
                                                     {{2, 0},  4.0_x},
                                                     {{1, 1},  5.0_x},
                                                     {{0, 2},  6.0_x},
                                                     {{3, 0},  7.0_x},
                                                     {{2, 1},  8.0_x},
                                                     {{1, 2},  9.0_x},
                                                     {{0, 3}, 10.0_x}
    },
                                                 pr);
    [[maybe_unused]] F raw_error(0.25_x, pr);
    [[maybe_unused]] ExpansionType expansion(raw_expansion);
    [[maybe_unused]] FloatError<PR> error(raw_error);

    [[maybe_unused]] ValidatedTaylorModelType tv(raw_expansion, raw_error, swp);
    ARIADNE_TESTING_INSPECT("tv.expansion()", tv.expansion());
    ARIADNE_TESTING_INSPECT("tv.error()", tv.error());
    ARIADNE_TESTING_EXPECT_EQUAL(tv.value().precision(), swp.precision());

    ARIADNE_TESTING_EXPECT_EQUAL(tv.value(), 1.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(tv.error().raw(), 0.25_x);
    ARIADNE_TESTING_EXPECT_EQUAL(tv.norm().raw(), 55.25_x);

    ARIADNE_TESTING_EXPECT_EQUAL((tv[{0, 0}]), 1.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL((tv[{1, 0}]), 2.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL((tv[{0, 1}]), 3.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL((tv[{2, 1}]), 8.0_x);
}

template<class F>
Void TestTaylorModel<F>::test_approximate_limitations() {
    using A = ApproximateTaylorModel<F>;
    using X = typename A::ApproximateNumericType;
    const auto coordinate_model = A::coordinate(1u, 0u, swp);
    const auto shifted = coordinate_model + X(2u, pr);
    // These are reference implementation limitations, not cross-basis promises.
    ARIADNE_TESTING_EXPECT_EXCEPTION(coordinate_model.range());
    ARIADNE_TESTING_EXPECT_EXCEPTION(coordinate_model.codomain());
    ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(coordinate_model, shifted));
    ARIADNE_TESTING_EXPECT_EQUAL(evaluate(shifted, Vector<X>{X(0.5_x, pr)}).raw(), F(2.5_x, pr));
}

template<class F>
Void TestTaylorModel<F>::test_exact_expansion_constructor() {
    using M = ValidatedTaylorModelType;
    using X = typename M::NumericType;
    const Expansion<MultiIndex, ExactDouble> exact_expansion({
        {{0, 0},  2.0_x},
        {{1, 0},  3.0_x},
        {{0, 2}, -1.0_x}
    });
    const M model(exact_expansion, 0.125_x, swp);
    ARIADNE_TESTING_EXPECT_EQUAL(model.precision(), pr);
    ARIADNE_TESTING_EXPECT_EQUAL(model.degree(), 2u);
    ARIADNE_TESTING_EXPECT_EQUAL(model.number_of_nonzeros(), 3u);
    ARIADNE_TESTING_EXPECT_EQUAL(model.error().raw(), F(0.125_x, pr));
    const Vector<X> argument{X(0.5_x, pr), X(-0.5_x, pr)};
    const X expected(3.125_x, 3.375_x, pr);
    ARIADNE_TESTING_PROVE(refines(expected, evaluate(model, argument)));
    ARIADNE_TESTING_PROVE(refines(evaluate(model, argument), expected));
}

template<class F>
Void TestTaylorModel<F>::test_native_expansion_access() {
    using M = ValidatedTaylorModelType;
    using C = typename M::CoefficientType;
    using X = typename M::NumericType;
    const Expansion<MultiIndex, F> raw_expansion({
                                                     {{0, 0},  2.0_x},
                                                     {{1, 0},  3.0_x},
                                                     {{0, 2}, -1.0_x}
    },
                                                 pr);
    const Expansion<MultiIndex, C> native_expansion(raw_expansion);
    const F raw_error(0.125_x, pr);
    const typename M::ErrorType model_error(raw_error);
    const M raw_model(raw_expansion, raw_error, swp);
    M model(native_expansion, model_error, swp);
    const Vector<X> argument{X(0.5_x, pr), X(-0.5_x, pr)};
    const X original_value(3.125_x, 3.375_x, pr);
    ARIADNE_TESTING_EXPECT_EQUAL(model.argument_size(), 2u);
    ARIADNE_TESTING_EXPECT_EQUAL(model.degree(), 2u);
    ARIADNE_TESTING_EXPECT_EQUAL(model.number_of_terms(), 3u);
    ARIADNE_TESTING_EXPECT_EQUAL(model.number_of_nonzeros(), 3u);
    ARIADNE_TESTING_EXPECT_EQUAL(model.value(), 2.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(model.average(), 2.0_x);
    ARIADNE_TESTING_EXPECT_EQUAL(model.error().raw(), raw_error);
    ARIADNE_TESTING_PROVE(refines(original_value, evaluate(raw_model, argument)));
    ARIADNE_TESTING_PROVE(refines(original_value, evaluate(model, argument)));
    const MultiIndex quadratic_index{0, 2};
    const MultiIndex linear_index{1, 0};
    const M& read_only = model;
    ARIADNE_TESTING_EXPECT_EQUAL(F(read_only[quadratic_index]), F(-1, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(F(read_only[linear_index]), F(3u, pr));
    SizeType term_count = 0u;
    for (auto iter = read_only.begin(); iter != read_only.end(); ++iter) {
        ARIADNE_TESTING_EXPECT_EQUAL(F(iter->coefficient()), F(raw_model[iter->index()]));
        ++term_count;
    }
    ARIADNE_TESTING_EXPECT_EQUAL(term_count, 3u);
    model.set_value(C(4u, pr));
    model.set_gradient(0u, C(2u, pr));
    model[quadratic_index] = C(-2, pr);
    const X changed_value(4.375_x, 4.625_x, pr);
    ARIADNE_TESTING_PROVE(refines(changed_value, evaluate(model, argument)));
    ARIADNE_TESTING_PROVE(refines(evaluate(model, argument), changed_value));
    ARIADNE_TESTING_EXPECT_EQUAL(model.error().raw(), raw_error);
    ARIADNE_TESTING_PROVE(refines(evaluate(raw_model, argument), original_value));
    model.expansion().set(quadratic_index, C(-1, pr));
    ARIADNE_TESTING_PROVE(refines(X(4.625_x, 4.875_x, pr), evaluate(model, argument)));
    const M empty(2u, swp);
    ARIADNE_TESTING_EXPECT_EQUAL(empty.degree(), 0u);
    ARIADNE_TESTING_EXPECT_EQUAL(empty.number_of_nonzeros(), 0u);
}

template<class F>
Void TestTaylorModel<F>::test_assign() {
    [[maybe_unused]] ValidatedTaylorModelType tv(1u, swp);
    ARIADNE_TESTING_EXPECT_NO_THROW(tv = Bounds<F>(1, 3, pr));
    ARIADNE_TESTING_EXPECT_EQUAL((tv[{0}]), 2);
    ARIADNE_TESTING_EXPECT_SAME(tv.error(), 1);
    ARIADNE_TESTING_EXPECT_NO_THROW(tv = Bounds<F>(5, pr));
    ARIADNE_TESTING_EXPECT_EQUAL((tv[{0}]), 5);
    ARIADNE_TESTING_EXPECT_SAME(tv.error(), 0);
}

template<class F>
Void TestTaylorModel<F>::test_predicates() {
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, 1 + x0 + (x0 ^ 2) / 2 + (x0 ^ 3) / 4, 1 + x0 + (x0 ^ 2) / 2 + r / 4);
    ARIADNE_TESTING_EXPECT_NOT_BINARY_PREDICATE(refines, 1 + x0 + (x0 ^ 2) / 2 + (x0 ^ 3) / 6 + r / 1048576, 1 + x0 + (x0 ^ 2) / 2 + r / 6);

    [[maybe_unused]] ValidatedTaylorModelType tv1(1 + 2 * x0 + 3 * (x0 ^ 2) + r * 3 / 4);
    [[maybe_unused]] ValidatedTaylorModelType tv2(1 + x0 * 7 / 4 + (x0 ^ 2) * 13 / 4 + r / 4);
    [[maybe_unused]] ValidatedTaylorModelType tv3(o * 9 / 8 + x0 * 7 / 4 + (x0 ^ 2) * 13 / 4 + r / 4);
    [[maybe_unused]] ValidatedTaylorModelType tv4(1 + x0 * 9 / 4 + (x0 ^ 2) * 3 - (x0 ^ 4) / 4 + r / 4);

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, tv1, tv1);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, tv2, tv1);
    ARIADNE_TESTING_EXPECT_NOT_BINARY_PREDICATE(refines, tv3, tv1);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, tv4, tv1);

    Float<PR> h(Dyadic(0.5_x), pr);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(consistent, 1 + 2 * x0 + 3 * x1 + r * 3 / 4, 1 + 2 * x0 + 3 * x1 + r * 3 / 4);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(consistent, 1 + r * 3 / 4, 2 + r / 4);
    ARIADNE_TESTING_EXPECT_NOT_BINARY_PREDICATE(consistent, x0 - (x0 ^ 3) * 2 / 3 + r / (3.0_x + pow(h, 20)), x2);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(inconsistent, 1 - 2 * (x0 ^ 2), r * 7 / 8);
    ARIADNE_TESTING_EXPECT_NOT_BINARY_PREDICATE(inconsistent, 1 + 2 * x0 + 3 * x1 + r * 3 / 4, 1 + 2 * x0 + 3 * x1 + r * 3 / 4);
    ARIADNE_TESTING_EXPECT_NOT_BINARY_PREDICATE(inconsistent, 1 + r * 3 / 4, 2 + r / 4);

    if (not refines(1 - (x0 ^ 2) / 2, r / 2)) {
        ARIADNE_TESTING_NOTE("refines(ValidatedTaylorModelType,ValidatedTaylorModelType) may return false even if the first model refines the second.");
    }

    if (not consistent(x0 - (x0 ^ 3) * 2 / 3 + r / 3, x2)) {
        ARIADNE_TESTING_NOTE("consistent(ValidatedTaylorModelType,ValidatedTaylorModelType) may return false even if models are consistent with representing the same function.");
    }

    if (not inconsistent(x0 - (x0 ^ 3) * 2 / 3 + r / 4, x2)) {
        ARIADNE_TESTING_NOTE("inconsistent(ValidatedTaylorModelType,ValidatedTaylorModelType) may return false even if models are consistent with representing the same function.");
    }
}

template<class F>
Void TestTaylorModel<F>::test_approximation() {
    [[maybe_unused]] ValidatedTaylorModelType tv2({
                                                      {{0, 0}, 1.0_x},
                                                      {{1, 0}, 2.0_x},
                                                      {{0, 1}, 3.0_x}
    },
                                                  0.25_x, swp);
}

template<class F>
Void TestTaylorModel<F>::test_unscale() {
    ExactIntervalType is_singleton(1.0_x, 1.0_x);
    if (unscale(3 * o, is_singleton).codomain() != is_singleton) {
        ARIADNE_TESTING_NOTE("Unscaling over singleton domain does not yield constant");
    }
}

template<class F>
Void TestTaylorModel<F>::test_evaluate() {
    Vector<FloatBounds<PR>> iv = {
        { 0.25_x,  0.5_x},
        {-0.75_x, -0.5_x}
    };
    ValidatedTaylorModelType tv = 1 + 2 * x0 + 3 * x1 + 4 * (x0 ^ 2) + 5 * (x0 * x1) + 6 * (x1 ^ 2) + r / 2;
    ARIADNE_TESTING_EXPECT_EQUAL(evaluate(tv, iv), FloatBounds<PR>(-1, 1));
}

template<class F>
Void TestTaylorModel<F>::test_arithmetic() {
    // Operations which can be performed exactly with floating-point arithmetic.
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) +
                                    (-3),
                                ValidatedTaylorModelType({{{0}, -2.0_x}, {{1}, -2.0_x}, {{2}, 3.0_x}}, 0.75_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) -
                                    (-3),
                                ValidatedTaylorModelType({{{0}, 4.0_x}, {{1}, -2.0_x}, {{2}, 3.0_x}}, 0.75_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) *
                                    (-3),
                                ValidatedTaylorModelType({{{0}, -3.0_x}, {{1}, 6.0_x}, {{2}, -9.0_x}}, 2.25_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) /
                                    (-4),
                                ValidatedTaylorModelType({{{0}, -0.25_x}, {{1}, 0.5_x}, {{2}, -0.75_x}}, 0.1875_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) +
                                    FloatBounds<PR>(-1, 2, pr),
                                ValidatedTaylorModelType({{{0}, 1.5_x}, {{1}, -2.0_x}, {{2}, 3.0_x}}, 2.25_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) -
                                    FloatBounds<PR>(-1, 2, pr),
                                ValidatedTaylorModelType({{{0}, 0.5_x}, {{1}, -2.0_x}, {{2}, 3.0_x}}, 2.25_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) *
                                    FloatBounds<PR>(-1, 2, pr),
                                ValidatedTaylorModelType({{{0}, 0.5_x}, {{1}, -1.0_x}, {{2}, 1.5_x}}, 10.5_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) /
                                    FloatBounds<PR>(0.25_x, 2.0_x, pr),
                                ValidatedTaylorModelType({{{0}, 2.25_x}, {{1}, -4.5_x}, {{2}, 6.75_x}}, 13.5_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(+ValidatedTaylorModelType({
                                                              {{0},  1.0_x},
                                                              {{1}, -2.0_x},
                                                              {{2},  3.0_x}
    },
                                                          0.75_x, swp),
                                ValidatedTaylorModelType({{{0}, 1.0_x}, {{1}, -2.0_x}, {{2}, 3.0_x}}, 0.75_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(-ValidatedTaylorModelType({
                                                              {{0},  1.0_x},
                                                              {{1}, -2.0_x},
                                                              {{2},  3.0_x}
    },
                                                          0.75_x, swp),
                                ValidatedTaylorModelType({{{0}, -1.0_x}, {{1}, 2.0_x}, {{2}, -3.0_x}}, 0.75_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) +
                                    ValidatedTaylorModelType({{{0}, 3.0_x}, {{1}, 2.0_x}, {{2}, -4.0_x}}, 0.5_x, swp),
                                ValidatedTaylorModelType({{{0}, 4.0_x}, {{1}, 0.0_x}, {{2}, -1.0_x}}, 1.25_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) -
                                    ValidatedTaylorModelType({{{0}, 3.0_x}, {{1}, 2.0_x}, {{2}, -4.0_x}}, 0.5_x, swp),
                                ValidatedTaylorModelType({{{0}, -2.0_x}, {{1}, -4.0_x}, {{2}, 7.0_x}}, 1.25_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0}, 0.0_x},
                                                             {{1}, 0.0_x},
                                                             {{2}, 3.0_x}
    },
                                                         0.75_x, swp) *
                                    ValidatedTaylorModelType({{{0}, 3.0_x}, {{1}, 2.0_x}, {{2}, -4.0_x}}, 0.5_x, swp),
                                ValidatedTaylorModelType({{{0}, 0.0_x}, {{1}, 0.0_x}, {{2}, 9.0_x}, {{3}, 6.0_x}, {{4}, -12.0_x}}, 8.625_x, swp));
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  1.0_x},
                                                             {{1}, -2.0_x},
                                                             {{2},  3.0_x}
    },
                                                         0.75_x, swp) *
                                    ValidatedTaylorModelType({{{0}, 3.0_x}, {{1}, 2.0_x}, {{2}, -4.0_x}}, 0.5_x, swp),
                                ValidatedTaylorModelType({{{0}, 3.0_x}, {{1}, -4.0_x}, {{2}, 1.0_x}, {{3}, 14.0_x}, {{4}, -12.0_x}}, 10.125_x, swp));

    ARIADNE_TESTING_EXPECT_SAME(1 - 2 * x0 + 3 * (x0 ^ 2) + r * 3 / 4, ValidatedTaylorModelType({
                                                                                                    {{0, 0},  1.0_x},
                                                                                                    {{1, 0}, -2.0_x},
                                                                                                    {{2, 0},  3.0_x}
    },
                                                                                                0.75_x, swp));
    [[maybe_unused]] ValidatedTaylorModelType t(1 - 2 * x0 + 3 * (x0 ^ 2) + r * 3 / 4);
    ARIADNE_TESTING_EXPECT_SAME(t, ValidatedTaylorModelType({
                                                                {{0, 0},  1.0_x},
                                                                {{1, 0}, -2.0_x},
                                                                {{2, 0},  3.0_x}
    },
                                                            0.75_x, swp));

    // Reciprocal of a constant
    ARIADNE_TESTING_EXPECT_SAME(rec(o * 4), o / 4);

    ARIADNE_TESTING_EXPECT_SAME((1 - 2 * x0 + 3 * x1) * (3 + 2 * x0 - 4 * x1), 3 - 4 * x0 + 5 * x1 - 4 * (x0 ^ 2) + 14 * (x0 * x1) - 12 * (x1 ^ 2));
    ARIADNE_TESTING_EXPECT_SAME(sqr(t), t * t);
    ARIADNE_TESTING_EXPECT_SAME(pow(t, 0), o);
    ARIADNE_TESTING_EXPECT_SAME(pow(t, 1), t);
    ARIADNE_TESTING_EXPECT_SAME(pow(t, 2), t * t);
    ARIADNE_TESTING_EXPECT_SAME(pow(t, 3), t * t * t);

    F inf_ = F::inf(pr);
    [[maybe_unused]] ValidatedTaylorModelType tm_inf(Expansion<MultiIndex, FloatType>(2, pr), +inf_, swp);
    [[maybe_unused]] ValidatedTaylorModelType tm_zero_times_inf(0 * tm_inf);
    if (is_nan(tm_zero_times_inf.error().raw())) {
        ARIADNE_TESTING_NOTE("Multiplying 0+/-inf by 0 yields 0+/-NaN");
    } else if (tm_zero_times_inf.error().raw() == +inf_) {
        ARIADNE_TESTING_NOTE("Multiplying 0+/-inf by 0 yields 0+/-inf");
    } else if (tm_zero_times_inf.error().raw() == 0.0_x) {
        ARIADNE_TESTING_NOTE("Multiplying 0+/-inf by 0 yields 0+/-0");
    }

    // Regression test for multiplication
    //   (5+7*x+11*x^2±2) * (13+17*x+19*x^2±3) = (65+176*x+357*x^2+320*x^3+209*x^4 ± 69 ± 98 ± 6)
    //        = (65+176*x+357*x^2+320*x^3+209*x^4 ± 173)
    //        = (65+176*x+357*x^2) ± 529 ± 173
    //        = (65+176*x+357*x^2) ± 702
    GradedSweeper<F> gswp4(pr, 4);
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  5.0_x},
                                                             {{1},  7.0_x},
                                                             {{2}, 11.0_x}
    },
                                                         2.0_x, gswp4) *
                                    ValidatedTaylorModelType({{{0}, 13.0_x}, {{1}, 17.0_x}, {{2}, 19.0_x}}, 3.0_x, gswp4),
                                ValidatedTaylorModelType({{{0}, 65.0_x}, {{1}, 176.0_x}, {{2}, 357.0_x}, {{3}, 320.0_x}, {{4}, 209.0_x}}, 173.0_x, gswp4));
    GradedSweeper<F> gswp2(pr, 2);
    ARIADNE_TESTING_EXPECT_SAME(ValidatedTaylorModelType({
                                                             {{0},  5.0_x},
                                                             {{1},  7.0_x},
                                                             {{2}, 11.0_x}
    },
                                                         2.0_x, gswp2) *
                                    ValidatedTaylorModelType({{{0}, 13.0_x}, {{1}, 17.0_x}, {{2}, 19.0_x}}, 3.0_x, gswp2),
                                ValidatedTaylorModelType({{{0}, 65.0_x}, {{1}, 176.0_x}, {{2}, 357.0_x}}, 702.0_x, gswp2));
}

template<class F>
Void TestTaylorModel<F>::test_interval_arithmetic() {
    IntervalTaylorModelType xi0 = IntervalTaylorModelType::coordinate(2, 0, swp);
    IntervalTaylorModelType xi1 = IntervalTaylorModelType::coordinate(2, 1, swp);
    IntervalTaylorModelType ri = IntervalTaylorModelType::unit_ball(2, swp);
    IntervalTaylorModelType oi = IntervalTaylorModelType::constant(2, 1, swp);

    typedef typename IntervalTaylorModelType::CoefficientType CoefficientType;
    typedef typename IntervalTaylorModelType::ErrorType ErrorType;

    CoefficientType c(-1, 2, pr);
    CoefficientType d1(2, 3, pr);
    CoefficientType d2(5, 7, pr);

    auto rd1 = rec(d1);
    auto rd2 = rec(d2);

    InitializerList<DegreeType> i0 = {0}, i1 = {1}, i2 = {2}, i3 = {3};
    CoefficientType a0(1, pr), a1(-2, pr), a2(3, pr);
    CoefficientType b0(4, pr), b1(-2, pr), b2(3, pr), b3(5, pr);

    [[maybe_unused]] ErrorType e(pr);
    IntervalTaylorModelType tm1({
                                    {i0, a0},
                                    {i1, a1},
                                    {i2, a2}
    },
                                e, swp);
    ARIADNE_TESTING_INSPECT("tm1", tm1);
    IntervalTaylorModelType tm1pc = tm1 + c;
    ARIADNE_TESTING_INSPECT("tm1pc", tm1pc);

    ARIADNE_TESTING_EXPECT_SAME(IntervalTaylorModelType({
                                                            {i0, a0},
                                                            {i1, a1},
                                                            {i2, a2}
    },
                                                        e, swp) +
                                    c,
                                IntervalTaylorModelType({{i0, a0 + c}, {i1, a1}, {i2, a2}}, e, swp));
    ARIADNE_TESTING_EXPECT_SAME(IntervalTaylorModelType({
                                                            {i0, a0},
                                                            {i1, a1},
                                                            {i2, a2}
    },
                                                        e, swp) -
                                    c,
                                IntervalTaylorModelType({{i0, a0 - c}, {i1, a1}, {i2, a2}}, e, swp));
    ARIADNE_TESTING_EXPECT_SAME(c - IntervalTaylorModelType({
                                                                {i0, a0},
                                                                {i1, a1},
                                                                {i2, a2}
    },
                                                            e, swp),
                                IntervalTaylorModelType({{i0, c - a0}, {i1, -a1}, {i2, -a2}}, e, swp));
    ARIADNE_TESTING_EXPECT_SAME(IntervalTaylorModelType({
                                                            {i0, a0},
                                                            {i1, a1},
                                                            {i2, a2}
    },
                                                        e, swp) *
                                    c,
                                IntervalTaylorModelType({{i0, a0 * c}, {i1, a1 * c}, {i2, a2 * c}}, e, swp));
    ARIADNE_TESTING_EXPECT_SAME(IntervalTaylorModelType({
                                                            {i0, a0},
                                                            {i1, a1},
                                                            {i2, a2}
    },
                                                        e, swp) /
                                    d1,
                                IntervalTaylorModelType({{i0, a0 * rd1}, {i1, a1 * rd1}, {i2, a2 * rd1}}, e, swp));
    ARIADNE_TESTING_EXPECT_SAME(IntervalTaylorModelType({
                                                            {i0, a0},
                                                            {i1, a1},
                                                            {i2, a2}
    },
                                                        e, swp) /
                                    d2,
                                IntervalTaylorModelType({{i0, a0 * rd2}, {i1, a1 * rd2}, {i2, a2 * rd2}}, e, swp));

    ARIADNE_TESTING_EXPECT_SAME(IntervalTaylorModelType({
                                                            {i0, a0},
                                                            {i1, a1},
                                                            {i2, a2}
    },
                                                        e, swp) +
                                    IntervalTaylorModelType({{i0, b0}, {i1, b1}}, e, swp),
                                IntervalTaylorModelType({{i0, a0 + b0}, {i1, a1 + b1}, {i2, a2}}, e, swp));
    ARIADNE_TESTING_EXPECT_SAME(IntervalTaylorModelType({
                                                            {i0, a0},
                                                            {i1, a1}
    },
                                                        e, swp) -
                                    IntervalTaylorModelType({{i0, b0}, {i1, b1}, {i2, b2}}, e, swp),
                                IntervalTaylorModelType({{i0, a0 - b0}, {i1, a1 - b1}, {i2, -b2}}, e, swp));
    ARIADNE_TESTING_EXPECT_SAME(IntervalTaylorModelType({
                                                            {i0, a0},
                                                            {i1, a1},
                                                            {i2, a2}
    },
                                                        e, swp) *
                                    IntervalTaylorModelType({{i0, b0}, {i1, b1}}, e, swp),
                                IntervalTaylorModelType({{i0, a0 * b0}, {i1, a0 * b1 + a1 * b0}, {i2, a1 * b1 + a2 * b0}, {i3, a2 * b1}}, e, swp));

    [[maybe_unused]] IntervalTaylorModelType ti(1 - 2 * xi0 + 3 * (xi0 ^ 2) + ri * 3 / 4);
    ARIADNE_TESTING_EXPECT_SAME(ti, IntervalTaylorModelType({
                                                                {{0, 0},  1.0_x},
                                                                {{1, 0}, -2.0_x},
                                                                {{2, 0},  3.0_x}
    },
                                                            0.75_x, swp));
    // Reciprocal of a constant
    ARIADNE_TESTING_EXPECT_SAME(rec(oi * 4), oi / 4);

    //    ARIADNE_TESTING_EXPECT_SAME((1-2*x0+3*x1)*(3+2*x0-4*x1), 3-4*x0+5*x1-4*(x0^2)+14*(x0*x1)-12*(x1^2));
    ARIADNE_TESTING_EXPECT_SAME(sqr(ti), ti * ti);
    ARIADNE_TESTING_EXPECT_SAME(pow(ti, 0), oi);
    ARIADNE_TESTING_EXPECT_SAME(pow(ti, 1), ti);
    ARIADNE_TESTING_EXPECT_SAME(pow(ti, 2), ti * ti);
    ARIADNE_TESTING_EXPECT_SAME(pow(ti, 3), ti * ti * ti);
}

template<class F>
Void TestTaylorModel<F>::test_range() {
    typedef Interval<Float<PR>> ExactRangeType;

    // Test range of cubic, which should be exact
    ValidatedTaylorModelType t1 = x0 * x0 * x0 + x0;
    ARIADNE_TESTING_EXPECT_SAME(t1.range(), ExactRangeType(-2, +2, pr));

    // x^2+x = (x+1/2)^2-1/4; Range [-0.25_x,+2.0_x]
    //  Test range of quadratic, which could be exact, but need not be
    ValidatedTaylorModelType t2 = x0 * x0 + x0;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, t2.range(), ExactRangeType(-2, +2, pr));
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, ExactRangeType(-0.25_x, +2, pr), t2.range());
    if (cast_exact_interval(t2.range()) != ExactRangeType(-0.25_x, 2.0_x, pr)) {
        ARIADNE_TESTING_NOTE("ValidatedTaylorModelType::range() not exact for quadratic functions.");
    }

    // Structural embedding must not consume a new sweeping budget.
    // Two individually affordable terms cannot both be removed by one
    // sweep. A second sweep would remove the survivor.
    const Sweeper<F> budget = ErrorBudgetSweeper<F>(pr, 6u, F(0.125_x, pr));
    ValidatedTaylorModelType original(2u, budget);
    original._append(MultiIndex{1, 0}, F(0.09375_x, pr));
    original._append(MultiIndex{0, 1}, F(0.09375_x, pr));
    original.sweep();
    ARIADNE_TESTING_EXPECT_EQUAL(original.number_of_terms(), 1u);
    ARIADNE_TESTING_EXPECT_EQUAL(original.error().raw(), F(0.09375_x, pr));
    SweepingDetail::Diagnostics<PR> diagnostics(pr);
    const auto embedded = [&] {
        const SweepingDetail::Scope<PR> scope(&diagnostics);
        return embed(1u, original, 2u);
    }();
    ARIADNE_TESTING_EXPECT_EQUAL(embedded.argument_size(), 5u);
    ARIADNE_TESTING_EXPECT_EQUAL(embedded.number_of_terms(), 1u);
    ARIADNE_TESTING_EXPECT_EQUAL(embedded.error().raw(), original.error().raw());
    ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.sweeps, 0u);
    ARIADNE_TESTING_EXPECT_SAME(embedded.range(), original.range());
    const MultiIndex old_index = original.begin()->index();
    MultiIndex new_index(5u);
    for (SizeType i = 0u; i != 2u; ++i) {
        new_index[i + 1u] = old_index[i];
    }
    ARIADNE_TESTING_EXPECT_EQUAL(embedded.begin()->index(), new_index);
    ARIADNE_TESTING_EXPECT_EQUAL(F(embedded.begin()->coefficient()), F(original.begin()->coefficient()));
}

//! \brief Exercise certified Bernstein bounds for all three validated coefficient types.
template<class F>
Void TestTaylorModel<F>::test_bernstein_range() {
    using A = FloatBounds<PR>;
    const auto check = [&]<class M>() {
        using C = typename M::CoefficientType;
        using N = typename M::NumericType;
        using R = typename M::RangeType;
        using ModelError = typename M::ErrorType;
        const ModelError remainder(F(0.125_x, pr));
        const auto check_constant = [&](SizeType dimension) {
            M constant_model = M::constant(dimension, N(2u, pr), swp);
            constant_model.set_error(remainder);
            ARIADNE_TESTING_EXPECT_SAME(constant_model.range(BoundingMethod::Bernstein), R(1.875_x, 2.125_x, pr));
            M zero_model(dimension, swp);
            zero_model.set_error(remainder);
            ARIADNE_TESTING_EXPECT_SAME(zero_model.range(BoundingMethod::Bernstein), R(-0.125_x, 0.125_x, pr));
        };
        check_constant(0u);
        check_constant(2u);

        // Independent exact endpoints for 1+2*t0-t1 and the uniform remainder.
        M affine(2u, swp);
        // _append requires reverse-lexicographic order (last coordinate first).
        affine._append(MultiIndex{0, 1}, C(-1, pr));
        affine._append(MultiIndex{1, 0}, C(2u, pr));
        affine._append(MultiIndex{0, 0}, C(1u, pr));
        affine.set_error(remainder);
        const auto affine_range = affine.range(BoundingMethod::Bernstein);
        ARIADNE_TESTING_EXPECT_SAME(affine_range, R(-2.125_x, 4.125_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(affine.error().raw(), F(0.125_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(affine.number_of_terms(), 3u);
        const Vector<A> point{A(0.5_x, pr), A(-0.25_x, pr)};
        ARIADNE_TESTING_PROVE(refines(cast_singleton(evaluate(affine, point)), cast_singleton(affine_range)));

        // The polynomial 1-t^2 has an interior maximum. Its degree-two
        // Bernstein controls are 0,2,0; the hull need not be the exact range.
        M quadratic(1u, swp);
        quadratic._append(MultiIndex{2}, C(-1, pr));
        quadratic._append(MultiIndex{0}, C(1u, pr));
        quadratic.set_error(remainder);
        ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Bernstein), R(-0.125_x, 2.125_x, pr));
        ARIADNE_TESTING_PROVE(refines(R(-0.125_x, 1.125_x, pr), quadratic.range(BoundingMethod::Bernstein)));

        // Mixed monomial: both coordinate pullbacks must be applied.
        M mixed(2u, swp);
        mixed._append(MultiIndex{1, 1}, C(1u, pr));
        mixed.set_error(remainder);
        ARIADNE_TESTING_EXPECT_SAME(mixed.range(BoundingMethod::Bernstein), R(-1.125_x, 1.125_x, pr));

        // t^3+t^2 = 8*u^3-8*u^2+2*u has Bernstein controls
        // 0, 2/3, -4/3, 2. Non-dyadic weights require outward rounding.
        M cubic(1u, swp);
        cubic._append(MultiIndex{3}, C(1u, pr));
        cubic._append(MultiIndex{2}, C(1u, pr));
        cubic.set_error(remainder);
        const auto cubic_range = cubic.range(BoundingMethod::Bernstein);
        ARIADNE_TESTING_PROVE(refines(R(-0.125_x, 2.125_x, pr), cubic_range));
        ARIADNE_TESTING_PROVE(refines(cubic_range, R(-1.5_x, 2.25_x, pr)));

        if constexpr (not Same<C, F>) {
            // Non-singleton coefficient [2,3], including both signs of t.
            M uncertain(1u, swp);
            uncertain._append(MultiIndex{1}, C(2, 3, pr));
            uncertain._append(MultiIndex{0}, C(1u, pr));
            uncertain.set_error(remainder);
            const auto uncertain_range = uncertain.range(BoundingMethod::Bernstein);
            ARIADNE_TESTING_PROVE(refines(R(-2.125_x, 4.125_x, pr), uncertain_range));
            ARIADNE_TESTING_PROVE(refines(cast_singleton(evaluate(uncertain, Vector<A>{A(-0.5_x, pr)})), cast_singleton(uncertain_range)));
            ARIADNE_TESTING_PROVE(refines(cast_singleton(evaluate(uncertain, Vector<A>{A(0.5_x, pr)})), cast_singleton(uncertain_range)));
            M uncertain_constant(0u, swp);
            uncertain_constant._append(MultiIndex::zero(0u), C(2, 3, pr));
            uncertain_constant.set_error(remainder);
            ARIADNE_TESTING_EXPECT_SAME(uncertain_constant.range(BoundingMethod::Bernstein), R(1.875_x, 3.125_x, pr));
        }
    };
    check.template operator()<ValidatedTaylorModel<F>>();
    check.template operator()<ValidatedBoundsTaylorModel<F>>();
    check.template operator()<ValidatedIntervalTaylorModel<F>>();
}

//! \brief Check the affine pullback of a normalized subbox independently of model restriction.
template<class F>
Void TestTaylorModel<F>::test_bernstein_subbox_range() {
    using ExactAxis = Interval<F>;
    using ExactSubbox = Box<ExactAxis>;
    using PointBounds = FloatBounds<PR>;
    const auto check = [&]<class M>() {
        using Coefficient = typename M::CoefficientType;
        using ModelRange = typename M::RangeType;
        using ModelError = typename M::ErrorType;
        const ModelError remainder(F(0.125_x, pr));
        const ExactSubbox full(2u, ExactAxis(-1, 1, pr));
        const ExactSubbox asymmetric{ExactAxis(-0.5_x, 0.25_x, pr), ExactAxis(0.25_x, 0.75_x, pr)};
        const ExactSubbox degenerate{ExactAxis(0.25_x, 0.25_x, pr), ExactAxis(-0.5_x, 0.75_x, pr)};
        M affine(2u, swp);
        affine._append(MultiIndex{0, 1}, Coefficient(-1, pr));
        affine._append(MultiIndex{1, 0}, Coefficient(2u, pr));
        affine._append(MultiIndex{0, 0}, Coefficient(1u, pr));
        affine.set_error(remainder);
        const auto original_range = affine.range(BoundingMethod::Bernstein);
        ARIADNE_TESTING_EXPECT_SAME(affine.range(full, BoundingMethod::Bernstein), original_range);
        ARIADNE_TESTING_EXPECT_SAME(affine.range(asymmetric, BoundingMethod::Bernstein), ModelRange(-0.875_x, 1.375_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(affine.range(degenerate, BoundingMethod::Bernstein), ModelRange(0.625_x, 2.125_x, pr));
        const M unchanged = affine.restriction(full);
        ARIADNE_TESTING_PROVE(same(unchanged, affine));
        const M restricted = affine.restriction(asymmetric);
        ARIADNE_TESTING_EXPECT_SAME(restricted.range(), affine.range(asymmetric, BoundingMethod::Taylor));
        const Vector<PointBounds> centre{PointBounds(0, pr), PointBounds(0, pr)};
        const PointBounds restricted_centre = cast_singleton(evaluate(restricted, centre));
        ARIADNE_TESTING_PROVE(refines(PointBounds(0.125_x, 0.375_x, pr), restricted_centre));
        const M fixed_axis = affine.restriction(degenerate);
        const PointBounds fixed_centre = cast_singleton(evaluate(fixed_axis, centre));
        ARIADNE_TESTING_PROVE(refines(PointBounds(1.25_x, 1.5_x, pr), fixed_centre));
        ARIADNE_TESTING_EXPECT_EQUAL(affine.error().raw(), F(0.125_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(affine.number_of_terms(), 3u);
        ARIADNE_TESTING_EXPECT_SAME(affine.range(BoundingMethod::Bernstein), original_range);

        M mixed(2u, swp);
        mixed._append(MultiIndex{1, 1}, Coefficient(1u, pr));
        mixed.set_error(remainder);
        ARIADNE_TESTING_EXPECT_SAME(mixed.range(asymmetric, BoundingMethod::Bernstein), ModelRange(-0.5_x, 0.3125_x, pr));
        const ExactSubbox singleton{ExactAxis(0.25_x, 0.25_x, pr), ExactAxis(-0.5_x, -0.5_x, pr)};
        ARIADNE_TESTING_EXPECT_SAME(mixed.range(singleton, BoundingMethod::Bernstein), ModelRange(-0.25_x, 0u, pr));
        const Vector<PointBounds> argument{PointBounds(0.25_x, pr), PointBounds(-0.5_x, pr)};
        // The identity cast_singleton overload returns a reference for Bounds.
        // Materialize the operands before the lazy assertion destroys any temporaries.
        const PointBounds bernstein_point_range = cast_singleton(mixed.range(singleton, BoundingMethod::Bernstein));
        const PointBounds evaluated_point_range = cast_singleton(evaluate(mixed, argument));
        ARIADNE_TESTING_EXPECT_SAME(bernstein_point_range, evaluated_point_range);

        M constant_model(0u, swp);
        constant_model._append(MultiIndex::zero(0u), Coefficient(2u, pr));
        constant_model.set_error(remainder);
        const ExactSubbox no_arguments(0u, ExactAxis(-1, 1, pr));
        ARIADNE_TESTING_EXPECT_SAME(constant_model.range(no_arguments, BoundingMethod::Bernstein), ModelRange(1.875_x, 2.125_x, pr));
        const ExactSubbox wrong_dimension(1u, ExactAxis(-1, 1, pr));
        const ExactSubbox outside{ExactAxis(-1, 1, pr), ExactAxis(0u, 1.25_x, pr)};
        ARIADNE_TESTING_EXPECT_EXCEPTION(affine.range(wrong_dimension, BoundingMethod::Bernstein));
        ARIADNE_TESTING_EXPECT_EXCEPTION(affine.range(outside, BoundingMethod::Bernstein));
        ARIADNE_TESTING_EXPECT_EXCEPTION(affine.restriction(wrong_dimension));
        ARIADNE_TESTING_EXPECT_EXCEPTION(affine.restriction(outside));
        ARIADNE_TESTING_EXPECT_EXCEPTION(affine.restriction(ExactSubbox(2u, ExactAxis(1, -1, pr))));
        ARIADNE_TESTING_EXPECT_EXCEPTION(affine.range(ExactSubbox(2u, ExactAxis(1, -1, pr)), BoundingMethod::Bernstein));

        if constexpr (Same<F, FloatMP>) {
            // This dyadic endpoint is representable at 256 bits, but not at
            // the 128-bit model precision. Nearest rounding would lose it.
            const MultiplePrecision endpoint_precision(256u);
            const F endpoint = add(near, F(0.25_x, endpoint_precision), F(Ariadne::exp2(-160), endpoint_precision));
            const ExactSubbox fine_point(1u, ExactAxis(endpoint, endpoint));
            const M coordinate_model = M::coordinate(1u, 0u, swp);
            const auto enclosure = cast_singleton(coordinate_model.range(fine_point, BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_EQUAL(enclosure.precision(), pr);
            ARIADNE_TESTING_PROVE(refines(PointBounds(endpoint), enclosure));
            const M restricted_point = coordinate_model.restriction(fine_point);
            const PointBounds restricted_enclosure = cast_singleton(restricted_point.range());
            ARIADNE_TESTING_PROVE(refines(PointBounds(endpoint), restricted_enclosure));
        }

        if constexpr (not Same<Coefficient, F>) {
            M uncertain(1u, swp);
            uncertain._append(MultiIndex{1}, Coefficient(2, 3, pr));
            uncertain._append(MultiIndex{0}, Coefficient(1u, pr));
            uncertain.set_error(remainder);
            const ExactSubbox interval_box(1u, ExactAxis(-0.5_x, 0.25_x, pr));
            const auto enclosure = uncertain.range(interval_box, BoundingMethod::Bernstein);
            ARIADNE_TESTING_PROVE(refines(ModelRange(-0.625_x, 1.875_x, pr), enclosure));
            const Vector<PointBounds> left_point{PointBounds(-0.5_x, pr)};
            const Vector<PointBounds> right_point{PointBounds(0.25_x, pr)};
            ARIADNE_TESTING_PROVE(refines(cast_singleton(evaluate(uncertain, left_point)), cast_singleton(enclosure)));
            ARIADNE_TESTING_PROVE(refines(cast_singleton(evaluate(uncertain, right_point)), cast_singleton(enclosure)));
        }
    };
    check.template operator()<ValidatedTaylorModel<F>>();
    check.template operator()<ValidatedBoundsTaylorModel<F>>();
    check.template operator()<ValidatedIntervalTaylorModel<F>>();
}

//! \brief Verify native Bernstein subdivision, analytic enclosures and preservation of the model.
template<class F>
Void TestTaylorModel<F>::test_bernstein_subdivision_range() {
    using ExactAxis = Interval<F>;
    using ExactSubbox = Box<ExactAxis>;
    const auto check = [&]<class M>() {
        using Coefficient = typename M::CoefficientType;
        using ModelRange = typename M::RangeType;
        using ModelError = typename M::ErrorType;
        const ModelError remainder(F(0.125_x, pr));
        M quadratic(1u, swp);
        quadratic._append(MultiIndex{2}, Coefficient(1u, pr));
        quadratic.set_error(remainder);
        ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Bernstein, 0u), quadratic.range(BoundingMethod::Bernstein));
        ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Bernstein, 0u), ModelRange(-1.125_x, 1.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Bernstein, 1u), ModelRange(-0.125_x, 1.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Bernstein, 2u), ModelRange(-0.125_x, 1.125_x, pr));
        const ExactSubbox centered_box(1u, ExactAxis(-0.5_x, 0.5_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(quadratic.range(centered_box, BoundingMethod::Bernstein, 0u), quadratic.range(centered_box, BoundingMethod::Bernstein));
        ARIADNE_TESTING_EXPECT_SAME(quadratic.range(centered_box, BoundingMethod::Bernstein, 1u), ModelRange(-0.125_x, 0.375_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Taylor), quadratic.range());
        ARIADNE_TESTING_EXPECT_SAME(quadratic.range((BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein})), 1u), ModelRange(-0.125_x, 1.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(quadratic.range(centered_box, (BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein})), 1u), ModelRange(-0.125_x, 0.375_x, pr));
        ARIADNE_TESTING_PROVE(refines(quadratic.range(centered_box, (BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein})), 1u),
                                      quadratic.range(centered_box, BoundingMethod::Taylor)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(BoundingMethod::Taylor, 1u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(centered_box, BoundingMethod::Taylor, 1u));
        ARIADNE_TESTING_EXPECT_EQUAL(quadratic.error().raw(), F(0.125_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(quadratic.number_of_terms(), 1u);

        // t0^2+t1^2: one split tightens only one axis, two split both.
        M sum_of_squares(2u, swp);
        sum_of_squares._append(MultiIndex{0, 2}, Coefficient(1u, pr));
        sum_of_squares._append(MultiIndex{2, 0}, Coefficient(1u, pr));
        sum_of_squares.set_error(remainder);
        ARIADNE_TESTING_EXPECT_SAME(sum_of_squares.range(BoundingMethod::Bernstein, 0u), ModelRange(-2.125_x, 2.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(sum_of_squares.range(BoundingMethod::Bernstein, 1u), ModelRange(-1.125_x, 2.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(sum_of_squares.range(BoundingMethod::Bernstein, 2u), ModelRange(-0.125_x, 2.125_x, pr));
        const ExactSubbox one_degenerate{ExactAxis(0.5_x, 0.5_x, pr), ExactAxis(-1, 1, pr)};
        ARIADNE_TESTING_EXPECT_SAME(sum_of_squares.range(one_degenerate, BoundingMethod::Bernstein, 1u), ModelRange(0.125_x, 1.375_x, pr));
        const ExactSubbox singleton(2u, ExactAxis(0.5_x, 0.5_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(sum_of_squares.range(singleton, BoundingMethod::Bernstein, 4u), ModelRange(0.375_x, 0.625_x, pr));

        M constant_model(0u, swp);
        constant_model._append(MultiIndex::zero(0u), Coefficient(2u, pr));
        constant_model.set_error(remainder);
        ARIADNE_TESTING_EXPECT_SAME(constant_model.range(BoundingMethod::Bernstein, 3u), ModelRange(1.875_x, 2.125_x, pr));
        const M zero_model(2u, swp);
        ARIADNE_TESTING_EXPECT_SAME(zero_model.range(BoundingMethod::Bernstein, 3u), ModelRange(0, 0, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(ExactSubbox(2u, ExactAxis(-1, 1, pr)), BoundingMethod::Bernstein, 1u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(ExactSubbox(1u, ExactAxis(-1, 2, pr)), BoundingMethod::Bernstein, 1u));

        // Non-dyadic basis conversion weights must not invalidate monotonicity.
        M cubic(1u, swp);
        cubic._append(MultiIndex{3}, Coefficient(1u, pr));
        cubic._append(MultiIndex{2}, Coefficient(1u, pr));
        cubic.set_error(remainder);
        const auto initial_range = cubic.range(BoundingMethod::Bernstein, 0u);
        const auto first_range = cubic.range(BoundingMethod::Bernstein, 1u);
        const auto second_range = cubic.range(BoundingMethod::Bernstein, 2u);
        ARIADNE_TESTING_PROVE(refines(first_range, initial_range));
        ARIADNE_TESTING_PROVE(refines(second_range, first_range));
        ARIADNE_TESTING_PROVE(refines(ModelRange(-0.125_x, 2.125_x, pr), second_range));

        if constexpr (not Same<Coefficient, F>) {
            M uncertain(1u, swp);
            uncertain._append(MultiIndex{2}, Coefficient(2, 3, pr));
            uncertain.set_error(remainder);
            const auto unsplit_range = uncertain.range(BoundingMethod::Bernstein, 0u);
            const auto split_range = uncertain.range(BoundingMethod::Bernstein, 2u);
            ARIADNE_TESTING_PROVE(refines(split_range, unsplit_range));
            ARIADNE_TESTING_PROVE(refines(ModelRange(-0.125_x, 3.125_x, pr), split_range));
        }
    };
    check.template operator()<ValidatedTaylorModel<F>>();
    check.template operator()<ValidatedBoundsTaylorModel<F>>();
    check.template operator()<ValidatedIntervalTaylorModel<F>>();
}

template<class F>
Void TestTaylorModel<F>::test_functions() {
    ValidatedTaylorModelType x = ValidatedTaylorModelType::coordinate(1, 0, swp);
    ValidatedTaylorModelType hx = x / 2;
    ValidatedTaylorModelType ophx = 1 + x / 2;
    FloatBounds<PR> e(-1, +1, pr);
    FloatError<PR>::set_output_places(8);

    ARIADNE_TESTING_INSPECT("exp(x)", exp(x));
    ARIADNE_TESTING_INSPECT("sin(x)", sin(x));
    ARIADNE_TESTING_INSPECT("cos(x)", cos(x));
    ARIADNE_TESTING_INSPECT("x.tolerance()", x.tolerance());

    // Validated tanh must remain bounded and must not form a reciprocal whose
    // Taylor enclosure spuriously contains zero on a wide cross-zero input.
    ValidatedTaylorModelType wide_tanh = tanh(4 * x);
    auto unit_interval = decltype(wide_tanh.range()){UnitInterval()};
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, wide_tanh.range(), unit_interval);

    // On one-sided ranges use the sign-stable exponential identity rather
    // than the dependency-prone exp(2*x) quotient.
    ValidatedTaylorModelType positive_tanh = tanh(4 + x);
    ValidatedTaylorModelType negative_tanh = tanh(-4 + x);
    ARIADNE_TESTING_PROVE(definitely(positive_tanh.range().lower_bound() >= 0));
    ARIADNE_TESTING_PROVE(definitely(negative_tanh.range().upper_bound() <= 0));

    const ExactDouble LAXITY = 128;
    // Threshold based on sweeper characteristics
    const Float<PR> threshold = Float<PR>(x.tolerance());
    const FloatBounds<PR> tolerance = threshold * FloatBounds<PR>(-1, +1, pr) * LAXITY;

    // exp, sin and cos have error bound e^N/N!*(1+1/N), where e is bound for |x|, N is the first term omitted
    // ErrorTag bound for rec is e^(N-1); log is e^(N-1)/N; sqrt is ???, where e is bound for |x-1|

    // Functions based on their natural defining points with variable dependence 1.0_x
    ValidatedTaylorModelType expected_exp_x = 1 + x + (x ^ 2) / 2 + (x ^ 3) / 6 + (x ^ 4) / 24 + (x ^ 5) / 120 + (x ^ 6) / 720 + (x ^ 7) / 5040 + (x ^ 8) / 40320 + (x ^ 9) / 362880 + (x ^ 10) / 3628800 + (x ^ 11) / 39916800 + (x ^ 12) / 479001600 + e / 5782233600;
    ValidatedTaylorModelType expected_sin_x = x - (x ^ 3) / 6 + (x ^ 5) / 120 - (x ^ 7) / 5040 + (x ^ 9) / 362880 - (x ^ 11) / 39916800 + e / 5782233600;
    ValidatedTaylorModelType expected_cos_x = 1 - (x ^ 2) / 2 + (x ^ 4) / 24 - (x ^ 6) / 720 + (x ^ 8) / 40320 - (x ^ 10) / 3628800 + (x ^ 12) / 479001600 + e / 81366405120;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, exp(x), expected_exp_x + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, sin(x), expected_sin_x + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, cos(x), expected_cos_x + tolerance);

    // Functions based on their natural defining points with variable dependence 0.5_x
    // ValidatedTaylorModelType expected_exp_hx = 1+hx+(hx^2)/2+(hx^3)/6+(hx^4)/24+(hx^5)/120+(hx^6)/720+(hx^7)/5040+e/128/4410+tol;
    ValidatedTaylorModelType expected_exp_hx = 1 + x / 2 + (x ^ 2) / 8 + (x ^ 3) / 48 + (x ^ 4) / 384 + (x ^ 5) / 3840 + (x ^ 6) / 46080 + (x ^ 7) / 645120 + (x ^ 8) / 10321920 + (x ^ 9) / 185794560 + (x ^ 10) / 3715891200 + e / 2048 / 36590400;
    ValidatedTaylorModelType expected_sin_hx = x / 2 - (x ^ 3) / 48 + (x ^ 5) / 3840 - (x ^ 7) / 645120 + (x ^ 9) / 185794560 + e / 2048 / 36590400;
    ValidatedTaylorModelType expected_cos_hx = 1 - (x ^ 2) / 8 + (x ^ 4) / 384 - (x ^ 6) / 46080 + (x ^ 8) / 10321920 - (x ^ 10) / 3715891200 + e / 4096 / 5748019200 * 13;
    // Uncomment the last line so that expected_cos_hx contains error term base on x^8 term rather than x^7 term.
    // ValidatedTaylorModelType expected_cos_hx = 1-(hx^2)/2+(hx^4)/24-(hx^6)/720+e/256/35840+tol;

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, exp(hx), expected_exp_hx + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, sin(hx), expected_sin_hx + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, cos(hx), expected_cos_hx + tolerance);

    // Series for sqrt(1+x) is
    // 1, 1/2, -1/8, 1/16, -5/128, 7/256, -21/1024, 33/2048, -273/16384, 35/2048, -357/20480
    // Series for sqrt(1+x/2) is
    // 1, 1/4, -1/32, 1/128, -5/2048, 7/8192, -21/65536, 33/262144, 429/8388608, 715/33554432, 2431/268435456
    ValidatedTaylorModelType expected_rec_ophx = 1 - x / 2 + (x ^ 2) / 4 - (x ^ 3) / 8 + (x ^ 4) / 16 - (x ^ 5) / 32 + (x ^ 6) / 64 - (x ^ 7) / 128 + (x ^ 8) / 256 - (x ^ 9) / 512 + (x ^ 10) / 1024 + e / 1024;
    ValidatedTaylorModelType expected_rec_ophx_coarse_error = 1 - x / 2 + (x ^ 2) / 4 - (x ^ 3) / 8 + (x ^ 4) / 16 - (x ^ 5) / 32 + (x ^ 6) / 64 - (x ^ 7) / 128 + (x ^ 8) / 256 - (x ^ 9) / 512 + (x ^ 10) / 1024 + e / 1024 * 2;
    ValidatedTaylorModelType expected_sqrt_ophx = 1 + x / 4 - (x ^ 2) / 32 + (x ^ 3) / 128 - (x ^ 4) * 5 / 2048 + (x ^ 5) * 7 / 8192 - (x ^ 6) * 21 / 65536 + (x ^ 7) * 33 / 262144 - (x ^ 8) * 429 / 8388608 + (x ^ 9) * 715 / 33554432 + e * 2431 / 268435456;
    ValidatedTaylorModelType expected_sqrt_ophx_coarse_error = 1 + x / 4 - (x ^ 2) / 32 + (x ^ 3) / 128 - (x ^ 4) * 5 / 2048 + (x ^ 5) * 7 / 8192 - (x ^ 6) * 21 / 65536 + (x ^ 7) * 33 / 262144 - (x ^ 8) * 429 / 8388608 + (x ^ 9) * 715 / 33554432 + e * 2431 / 268435456 * 2;
    ValidatedTaylorModelType expected_log_ophx = x / 2 - (x ^ 2) / 4 / 2 + (x ^ 3) / 8 / 3 - (x ^ 4) / 16 / 4 + (x ^ 5) / 32 / 5 - (x ^ 6) / 64 / 6 + (x ^ 7) / 128 / 7 - (x ^ 8) / 256 / 8 + (x ^ 9) / 512 / 9 - (x ^ 10) / 1024 / 10 + e / 1024 / 10;
    ValidatedTaylorModelType expected_log_ophx_coarse_error = x / 2 - (x ^ 2) / 4 / 2 + (x ^ 3) / 8 / 3 - (x ^ 4) / 16 / 4 + (x ^ 5) / 32 / 5 - (x ^ 6) / 64 / 6 + (x ^ 7) / 128 / 7 - (x ^ 8) / 256 / 8 + (x ^ 9) / 512 / 9 - (x ^ 10) / 1024 / 10 + e / 1024 / 10;
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, rec(ophx), expected_rec_ophx_coarse_error + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, sqrt(ophx), expected_sqrt_ophx_coarse_error + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, log(ophx), expected_log_ophx_coarse_error + tolerance);

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, sqrt(ophx) * sqrt(ophx), ophx + tolerance * 2);

    // Doubling formulae
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, exp(2 * x), (expected_exp_x ^ 2) + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, sin(2 * x), 2 * expected_sin_x * expected_cos_x + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, cos(2 * x), 2 * (expected_cos_x ^ 2) - 1 + tolerance);

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, 3 * rec(3 * ophx), expected_rec_ophx_coarse_error + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, sqrt(9 * ophx) / 3, expected_sqrt_ophx_coarse_error + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, log(3 * ophx), expected_log_ophx_coarse_error + log(Float<PR>(3, pr)) + tolerance);

    Nat rn = 3;
    Float<PR> c(2, pr);
    Float<PR> frn(rn, pr);
    ARIADNE_TESTING_INSPECT("c", c);
    ARIADNE_TESTING_INSPECT("frn", frn);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, exp(hx), expected_exp_hx + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, exp(c + frn * hx), exp(c) * pow(expected_exp_hx, rn) + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, sin(c + hx), sin(c) * expected_cos_hx + cos(c) * expected_sin_hx + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, cos(c + hx), cos(c) * expected_cos_hx - sin(c) * expected_sin_hx + tolerance);

    c = Float<PR>(10, pr);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, sin(c + hx), sin(c) * expected_cos_hx + cos(c) * expected_sin_hx + tolerance);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, cos(c + hx), cos(c) * expected_cos_hx - sin(c) * expected_sin_hx + tolerance);

    // Test exponential based at log2; exp(log(2)+x/2)=2*exp(x/2)
    Float<PR> log2_apprx(0.693147_pr, pr);
    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, exp(log2_apprx + x / 2), 2 * (1 + hx + (hx ^ 2) / 2 + (hx ^ 3) / 6 + (hx ^ 4) / 24 + (hx ^ 5) / 120 + (hx ^ 6) / 720) + e * 6 / 100000);
}

template<class F>
Void TestTaylorModel<F>::test_rescale() {
    using M = ValidatedTaylorModel<F>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const ExactIntervalType domain(3e-16_pr, 1.0_x);
    const Dyadic lower(domain.lower_bound());
    const Dyadic upper(domain.upper_bound());
    const Dyadic midpoint = hlf(lower + upper);
    const Dyadic half_width = hlf(upper - lower);

    const M scaled = M::scaling(1u, 0u, domain, exact_sweeper);
    Dyadic c = midpoint;
    Dyadic w = half_width;
    for (auto iter = scaled.begin(); iter != scaled.end(); ++iter) {
        const F coefficient = iter->coefficient();
        const SizeType degree = iter->index().degree();
        ARIADNE_TESTING_PROVE(degree <= 1u);
        if (degree == 0u) {
            c = c - Dyadic(coefficient);
            ARIADNE_TESTING_EXPECT_EQUAL(coefficient, F(midpoint, near, pr));
        } else if (degree == 1u) {
            w = w - Dyadic(coefficient);
            ARIADNE_TESTING_EXPECT_EQUAL(coefficient, F(half_width, near, pr));
        }
    }
    const Dyadic required = abs(c) + abs(w);
    ARIADNE_TESTING_PROVE(required <= Dyadic(scaled.error().raw()));
    ARIADNE_TESTING_EXPECT_EQUAL(scaled.error().raw(), F(required, up, pr));

    // The inverse map has generally non-dyadic coefficients. Use exact
    // rational arithmetic, independently of the validated implementation.
    const M inverse = unscale(M::coordinate(1u, 0u, exact_sweeper), domain);
    Rational inverse_c = -midpoint / half_width;
    Rational inverse_w = Dyadic(1) / half_width;
    for (auto iter = inverse.begin(); iter != inverse.end(); ++iter) {
        const F coefficient = iter->coefficient();
        const SizeType degree = iter->index().degree();
        ARIADNE_TESTING_PROVE(degree <= 1u);
        if (degree == 0u) {
            inverse_c = inverse_c - Rational(Dyadic(coefficient));
        } else if (degree == 1u) {
            inverse_w = inverse_w - Rational(Dyadic(coefficient));
        }
    }
    ARIADNE_TESTING_PROVE(abs(inverse_c) + abs(inverse_w) <=
                          Rational(Dyadic(inverse.error().raw())));
}

template<class F>
Void TestTaylorModel<F>::test_restrict() {
}

template<class F>
Void TestTaylorModel<F>::test_refinement() {
    ValidatedTaylorModelType x = ValidatedTaylorModelType::coordinate(2, 0, swp);
    ValidatedTaylorModelType y = ValidatedTaylorModelType::coordinate(2, 1, swp);
    ValidatedTaylorModelType e = ValidatedTaylorModelType::unit_ball(2, swp);

    ARIADNE_TESTING_EXPECT_BINARY_PREDICATE(refines, 1 + x + (x ^ 2) / 2 + (x ^ 3) / 4, 1 + x + (x ^ 2) / 2 + e / 4);
    ARIADNE_TESTING_EXPECT_NOT_BINARY_PREDICATE(refines, 1 + x + (x ^ 2) / 2 + (x ^ 3) / 6 + e / static_cast<Dyadic>(Ariadne::exp2(31)), 1 + x + (x ^ 2) / 2 + e / 6);

    // Test the common-function enclosure, rather than a particular
    // coefficientwise result (which is not valid for a uniform remainder).
    const auto check_overlap = [this](const ValidatedTaylorModelType& first, const ValidatedTaylorModelType& second) {
        const auto combined = refinement(first, second);
        using B = FloatBounds<PR>;
        for (ExactDouble sample: {-1.0_x, -0.5_x, 0.0_x, 0.5_x, 1.0_x}) {
            const Vector<B> point{B(sample, pr), B(0u, pr)};
            const B left = evaluate(first, point);
            const B right = evaluate(second, point);
            ARIADNE_TESTING_PROVE(!inconsistent(left, right));
            ARIADNE_TESTING_PROVE(refines(refinement(left, right), evaluate(combined, point)));
        }
    };
    check_overlap(1 - x * 3 / 4 + (x ^ 3) * 3 + (x ^ 4) * 13 / 4 + e / 2,
                  1 + (x ^ 2) / 4 + (x ^ 3) * 2 + (x ^ 4) * 3 + e);
    if (Same<F, FloatDP>) {
        check_overlap(0.66666666666666663_pr * x + e / 2, 1.19999999999999996_pr * x + e / 4);
    }
}

template<class F>
Void TestTaylorModel<F>::test_split() {
    ValidatedTaylorModelType x = ValidatedTaylorModelType::coordinate(2, 0, swp);
    ValidatedTaylorModelType y = ValidatedTaylorModelType::coordinate(2, 1, swp);
    ValidatedTaylorModelType z = ValidatedTaylorModelType::zero(2, swp);
    ValidatedTaylorModelType t = 1 + 3 * x + 2 * y - 5 * x * x - 7 * x * y + 11 * y * y;
    ValidatedTaylorModelType es1 = -1.75_x + 4 * x + 5.5_x * y - 1.25_x * x * x - 3.5_x * x * y + 11 * y * y;
    ValidatedTaylorModelType es2 = 1 + 1.5_x * x + 2 * y - 1.25_x * x * x - 3.5_x * x * y + 11 * y * y;
    ValidatedTaylorModelType es3 = 1.25_x - 1 * x - 1.5_x * y - 1.25_x * x * x - 3.5_x * x * y + 11 * y * y;

    ARIADNE_TESTING_INSPECT("t", t);
    ARIADNE_TESTING_EXPECT_SAME(split(t, 0, SplitPart::LOWER), es1);
    ARIADNE_TESTING_EXPECT_SAME(split(t, 0, SplitPart::MIDDLE), es2);
    ARIADNE_TESTING_EXPECT_SAME(split(t, 0, SplitPart::UPPER), es3);
}

template<class F>
Void TestTaylorModel<F>::test_antiderivative() {
    FloatBounds<PR> unit_interval(-1, +1, pr);
    ValidatedTaylorModelType tm = ValidatedTaylorModelType::constant(2, 1, swp);
    ValidatedTaylorModelType atm = antiderivative(tm, 1);

    ARIADNE_TESTING_EXPECT_SAME(antiderivative(2 * o, 0), 2 * x0);
    ARIADNE_TESTING_EXPECT_SAME(antiderivative(2 * o, 1), 2 * x1);
    ARIADNE_TESTING_EXPECT_SAME(antiderivative(3 * x0, 0), (x0 ^ 2) * 3 / 2);
    ARIADNE_TESTING_EXPECT_SAME(antiderivative(2 * o + 3 * x0, 0), x0 * 2 + (x0 ^ 2) * 3 / 2);
    ARIADNE_TESTING_EXPECT_SAME(antiderivative((x0 ^ 2) * 15 / 2, 0), (x0 ^ 3) * 5 / 2);
    ARIADNE_TESTING_EXPECT_SAME(antiderivative((x0 ^ 2) * (x1 ^ 4) * 15 / 2, 0), (x0 ^ 3) * (x1 ^ 4) * 5 / 2);
    ARIADNE_TESTING_EXPECT_SAME(antiderivative((x0 ^ 2) * (x1 ^ 4) * 15 / 2, 1), (x0 ^ 2) * (x1 ^ 5) * 3 / 2);

    if constexpr (Same<F, FloatDP>) {
        ValidatedTaylorModelType x = ValidatedTaylorModelType::coordinate(1, 0, swp);
        ValidatedTaylorModelType e = ValidatedTaylorModelType::zero(1, swp) + FloatBounds<PR>(-1, +1, pr);
        ARIADNE_TESTING_EXPECT_SAME(antiderivative(2 * x * x, 0), 0.66666666666666663_pr * x * x * x + 5.5511151231257827021e-17_pr * e);
        ARIADNE_TESTING_EXPECT_SAME(antiderivative(2 * x * x + e, 0), 0.66666666666666663_pr * x * x * x + 1.0000000000000002_pr * e);
        ARIADNE_TESTING_EXPECT_SAME(antiderivative(2 * (x ^ 2), 0), Float<PR>(0.66666666666666663_pr, pr) * (x ^ 3) + Float<PR>(5.5511151231257827021e-17_pr, pr) * e);
        ARIADNE_TESTING_EXPECT_SAME(antiderivative(2 * (x ^ 2) + e, 0), Float<PR>(0.66666666666666663_pr, pr) * (x ^ 3) + Float<PR>(1.0000000000000002_pr, pr) * e);

        // Regression test
        ValidatedTaylorModelType t1({
                                        {{0, 0}, 1.0_x},
                                        {{1, 0}, 2.0_x},
                                        {{0, 1}, 3.0_x},
                                        {{2, 0}, 4.0_x},
                                        {{1, 1}, 5.0_x},
                                        {{0, 2}, 6.0_x}
        },
                                    0.0_x, swp);
        ValidatedTaylorModelType at1({
                                         {{1, 0},                  1.0_x},
                                         {{2, 0},                  1.0_x},
                                         {{1, 1},                  3.0_x},
                                         {{3, 0}, 1.33333333333333333_pr},
                                         {{2, 1},                  2.5_x},
                                         {{1, 2},                  6.0_x}
        },
                                     1.1102230246251565404e-16_pr, swp);
        ARIADNE_TESTING_EXPECT_SAME(antiderivative(t1, 0), at1);
    }
}

//! \brief Exercise affine domain operations with an independent uniform remainder.
template<class F>
Void TestTaylorModel<F>::test_normalized_affine_calculus() {
    using B = FloatBounds<PR>;
    using Axis = Interval<F>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const auto check = [&]<class M>() {
        using N = typename M::NumericType;
        const M x = M::coordinate(2u, 0u, exact_sweeper);
        const M y = M::coordinate(2u, 1u, exact_sweeper);
        M model = x + M::constant(2u, N(0.5_x, pr), exact_sweeper) * y;
        model.set_error(Error<F>(F(0.125_x, pr)));
        const M saved = model;
        const auto verify = [&](const M& candidate, const Vector<B>& point, const B& expected) {
            ARIADNE_TESTING_EXPECT_EQUAL(candidate.argument_size(), point.size());
            const B enclosure = cast_singleton(evaluate(candidate, point));
            ARIADNE_TESTING_PROVE(refines(expected, enclosure));
        };
        const B zero(0u, pr);
        const B half(0.5_x, pr);
        const B minus_half(-0.5_x, pr);
        const B left(-1, pr);
        const B right(1u, pr);
        const B quarter(0.25_x, pr);

        const M fixed = model.checked_partial_evaluate(1u, half);
        verify(fixed, Vector<B>{quarter}, B(0.375_x, 0.625_x, pr));
        const M uncertain = model.checked_partial_evaluate(1u, B(-0.5_x, 0.5_x, pr));
        verify(uncertain, Vector<B>{quarter}, B(-0.125_x, 0.625_x, pr));

        // Several distinct monomials project onto the same index.
        // Check both endpoint signs and both choices of eliminated axis,
        // with an independent nonzero inherited uniform remainder.
        M collision = x + y + x * y + y * y + x * y * y;
        collision.set_error(Error<F>(F(0.125_x, pr)));
        const M collision_saved = collision;
        const M at_right = collision.checked_partial_evaluate(1u, right);
        verify(at_right, Vector<B>{quarter}, B(2.625_x, 2.875_x, pr));
        verify(collision.checked_partial_evaluate(1u, left), Vector<B>{quarter}, B(0.125_x, 0.375_x, pr));
        verify(collision.checked_partial_evaluate(0u, right), Vector<B>{quarter}, B(1.5_x, 1.75_x, pr));
        verify(collision.checked_partial_evaluate(0u, left), Vector<B>{quarter}, B(-1.125_x, -0.875_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(at_right.precision(), pr);
        ARIADNE_TESTING_PROVE(same(collision, collision_saved));

        // Neither uncertainty in the substituted value nor uncertainty
        // in a stored coefficient may be silently discarded.
        verify(model.checked_partial_evaluate(1u, B(0.5_x, 1u, pr)),
               Vector<B>{quarter}, B(0.375_x, 0.875_x, pr));
        verify(model.checked_partial_evaluate(1u, B(-1, -0.5_x, pr)),
               Vector<B>{quarter}, B(-0.375_x, 0.125_x, pr));
        const B coefficient_interval(0.25_x, 0.5_x, pr);
        const N coefficient_value = [&]() -> N {
            if constexpr (Same<N, B>) {
                return coefficient_interval;
            } else {
                return N(make_interval(coefficient_interval));
            }
        }();
        const M uncertain_coefficient = x * y * coefficient_value;
        verify(uncertain_coefficient.checked_partial_evaluate(1u, right),
               Vector<B>{quarter}, B(0.0625_x, 0.125_x, pr));
        verify(uncertain_coefficient.checked_partial_evaluate(1u, left),
               Vector<B>{quarter}, B(-0.125_x, -0.0625_x, pr));

        const M z = M::coordinate(1u, 0u, exact_sweeper);
        M univariate = z + z * z;
        univariate.set_error(Error<F>(F(0.125_x, pr)));
        const Vector<B> no_arguments(0u, zero);
        verify(univariate.checked_partial_evaluate(0u, right), no_arguments, B(1.875_x, 2.125_x, pr));
        verify(univariate.checked_partial_evaluate(0u, left), no_arguments, B(-0.125_x, 0.125_x, pr));

        const M tiny = M::constant(1u, N(1u, pr), exact_sweeper) +
                       M::constant(1u, N(0x1p-200_x, pr), exact_sweeper) * z;
        verify(tiny.checked_partial_evaluate(0u, right), no_arguments, B(1u, pr) + B(0x1p-200_x, pr));

        // Compare the guarded fallback with the original coordinate
        // substitution, without imposing a new policy for exceptional
        // inputs or accepting an unexpected success after a rejection.
        const auto check_generic_section = [&](const M& outer, const N& value, bool nonfinite_input = false) {
            const auto reference = [&]() {
                Vector<M> arguments(1u, M(0u, exact_sweeper));
                arguments[0u] = M::constant(0u, value, exact_sweeper);
                return unchecked_compose(outer, arguments);
            };
            std::optional<M> expected;
            try {
                expected.emplace(reference());
            } catch (const std::exception&) {
                ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(outer, 0u, value));
                return;
            }
            const M actual = partial_evaluate(outer, 0u, value);
            if (!nonfinite_input) {
                ARIADNE_TESTING_PROVE(same(actual, *expected));
                return;
            }

            // The generic algorithm may return NaN for exceptional
            // coefficients. Ordinary equality is nonreflexive on NaN.
            // Compare every stored field, treating matching NaNs solely
            // as matching exceptional outcomes, not valid enclosures.
            const auto same_raw = [](const F& a, const F& b) {
                return a == b || (is_nan(a) && is_nan(b));
            };
            ARIADNE_TESTING_EXPECT_EQUAL(actual.precision(), expected->precision());
            ARIADNE_TESTING_EXPECT_EQUAL(actual.argument_size(), expected->argument_size());
            ARIADNE_TESTING_PROVE(same_raw(actual.error().raw(), expected->error().raw()));
            ARIADNE_TESTING_REQUIRE(actual.number_of_terms() == expected->number_of_terms());
            auto reference_term = expected->begin();
            for (auto term = actual.begin(); term != actual.end(); ++term, ++reference_term) {
                ARIADNE_TESTING_EXPECT_EQUAL(term->index(), reference_term->index());
                using C = typename M::CoefficientType;
                const C actual_coefficient = term->coefficient();
                const C expected_coefficient = reference_term->coefficient();
                const B actual_bounds(cast_singleton(actual_coefficient));
                const B expected_bounds(cast_singleton(expected_coefficient));
                ARIADNE_TESTING_PROVE(same_raw(actual_bounds.lower_raw(), expected_bounds.lower_raw()));
                ARIADNE_TESTING_PROVE(same_raw(actual_bounds.upper_raw(), expected_bounds.upper_raw()));
            }
        };
        check_generic_section(univariate, N(0.5_x, pr));
        if constexpr (Same<F, FloatMP>) {
            // A mixed-precision constant violates the uniform storage
            // contract even on the generic composition path. Exercise
            // rejection before constructing it, at endpoints and inside.
            const MultiplePrecision other(64u);
            for (const B& value: {B(1u, other), B(0.5_x, other)}) {
                const N native_value = [&]() -> N {
                    if constexpr (Same<N, B>) {
                        return value;
                    } else {
                        return N(make_interval(value));
                    }
                }();
                ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, partial_evaluate(univariate, 0u, native_value),
                                                      "requires the model's working precision");
                ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, univariate.checked_partial_evaluate(0u, value),
                                                      "requires the model's working precision");
            }
        }

        // Both interval ends can independently be nonfinite. Use
        // constant coefficients to exercise the guard without adding
        // unrelated polynomial products to the reference computation.
        if constexpr (not Same<typename M::CoefficientType, F>) {
            using C = typename M::CoefficientType;
            for (const B& enclosure: {B(F(1u, pr), F::inf(pr)), B(-F::inf(pr), F(-1, pr))}) {
                const C coefficient = [&]() -> C {
                    if constexpr (Same<C, B>) {
                        return enclosure;
                    } else {
                        return C(make_interval(enclosure));
                    }
                }();
                M nonfinite(1u, exact_sweeper);
                nonfinite.set_value(coefficient);
                check_generic_section(nonfinite, N(1u, pr), true);
            }
        }

        if constexpr (Same<typename M::CoefficientType, F>) {
            M nonfinite(1u, exact_sweeper);
            nonfinite.set_gradient(0u, F::inf(pr));
            check_generic_section(nonfinite, N(1u, pr), true);

            TaylorCompositionDetail::Diagnostics<PR> diagnostics(pr);
            const M profiled = [&] {
                const TaylorCompositionDetail::Scope<PR> scope(&diagnostics);
                return collision.checked_partial_evaluate(1u, right);
            }();
            ARIADNE_TESTING_PROVE(same(profiled, at_right));
            ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.compositions, 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.fmas, 0u);
            if constexpr (Same<F, FloatMP>) {
                TaylorCompositionDetail::Diagnostics<PR> other(MultiplePrecision(64u));
                const TaylorCompositionDetail::Scope<PR> scope(&other);
                ARIADNE_TESTING_PROVE(same(collision.checked_partial_evaluate(1u, right), at_right));
                // The remainder attachment can also consult the collector.
                // Do not assume one lookup for the complete section.
                ARIADNE_TESTING_PROVE(other.precision_mismatches > 0u);
                ARIADNE_TESTING_EXPECT_EQUAL(other.compositions, 0u);
            }
        }

        const M primitive = antiderivative(model, 0u);
        verify(primitive, Vector<B>{right, half}, B(0.625_x, 0.875_x, pr));
        verify(primitive, Vector<B>{left, half}, B(0.125_x, 0.375_x, pr));
        verify(primitive, Vector<B>{zero, half}, zero);

        const M t = M::coordinate(1u, 0u, exact_sweeper);
        const M scale = M::constant(1u, N(0.5_x, pr), exact_sweeper);
        M first = scale * t;
        first.set_error(Error<F>(F(0.0625_x, pr)));
        const M second = -scale * t;
        const M composed = model.checked_compose(Vector<M>{first, second});
        verify(composed, Vector<B>{half}, B(-0.0625_x, 0.3125_x, pr));
        verify(composed, Vector<B>{minus_half}, B(-0.3125_x, 0.0625_x, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.checked_compose(Vector<M>{first}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.checked_compose(Vector<M>{first, y}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.checked_compose(Vector<M>{t + scale, second}));
        ARIADNE_TESTING_EXPECT_EQUAL(first.error().raw(), F(0.0625_x, pr));

        const auto children = split(model, 0u);
        verify(children.first, Vector<B>{zero, half}, B(-0.375_x, -0.125_x, pr));
        verify(children.second, Vector<B>{zero, half}, B(0.625_x, 0.875_x, pr));
        verify(children.first, Vector<B>{right, half}, B(0.125_x, 0.375_x, pr));
        verify(children.second, Vector<B>{left, half}, B(0.125_x, 0.375_x, pr));

        const Box<Axis> full(2u, Axis(-1, 1, pr));
        const Box<Axis> asymmetric{Axis(-0.5_x, 0.25_x, pr), Axis(0.25_x, 0.75_x, pr)};
        const Box<Axis> degenerate{Axis(0.25_x, 0.25_x, pr), Axis(-0.5_x, 0.75_x, pr)};
        const M unchanged = model.restriction(full);
        ARIADNE_TESTING_PROVE(same(unchanged, saved));
        const M restricted = model.restriction(asymmetric);
        verify(restricted, Vector<B>{left, left}, B(-0.5_x, -0.25_x, pr));
        verify(restricted, Vector<B>{right, right}, B(0.5_x, 0.75_x, pr));
        verify(restricted, Vector<B>{zero, zero}, B(0u, 0.25_x, pr));
        const M fixed_axis = model.restriction(degenerate);
        verify(fixed_axis, Vector<B>{left, zero}, B(0.1875_x, 0.4375_x, pr));
        verify(fixed_axis, Vector<B>{right, zero}, B(0.1875_x, 0.4375_x, pr));
        ARIADNE_TESTING_PROVE(same(model, saved));
    };
    check.template operator()<ValidatedTaylorModel<F>>();
    check.template operator()<ValidatedBoundsTaylorModel<F>>();
    check.template operator()<ValidatedIntervalTaylorModel<F>>();
}

template<class F>
Void TestTaylorModel<F>::test_derivative_contract() {
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    using B = FloatBounds<PR>;
    const auto check = [&]<class M>() {
        using C = typename M::CoefficientType;
        const M x = M::coordinate(2u, 0u, exact_sweeper);
        const M y = M::coordinate(2u, 1u, exact_sweeper);
        M model = x * x + x * y;
        const Vector<B> point{B(0.5_x, pr), B(0.25_x, pr)};
        const auto dx = model.checked_derivative(0u);
        const auto dy = model.checked_derivative(1u);
        const B vx = cast_singleton(evaluate(dx, point));
        const B vy = cast_singleton(evaluate(dy, point));
        ARIADNE_TESTING_EXPECT_SAME(vx, B(1.25_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(vy, B(0.5_x, pr));
        const auto grad = model.checked_gradient(point);
        ARIADNE_TESTING_PROVE(refines(B(1.25_x, pr), grad[0u]));
        ARIADNE_TESTING_PROVE(refines(B(0.5_x, pr), grad[1u]));
        const Vector<B> box{B(0.25_x, 0.5_x, pr), B(0u, 0.25_x, pr)};
        const auto grad_box = model.checked_gradient(box);
        ARIADNE_TESTING_PROVE(refines(B(0.5_x, 1.25_x, pr), grad_box[0u]));
        ARIADNE_TESTING_PROVE(refines(B(0.25_x, 0.5_x, pr), grad_box[1u]));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.checked_gradient(Vector<B>{B(0u, pr)}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.polynomial_gradient((Vector<B>{B(2u, pr), B(0u, pr)})));
        model.set_error(Error<F>(F(0.125_x, pr)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.checked_derivative(0u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.checked_gradient(point));
        const auto weak_gradient = model.polynomial_gradient(point);
        ARIADNE_TESTING_PROVE(refines(B(1.25_x, pr), weak_gradient[0u]));
        ARIADNE_TESTING_PROVE(refines(B(0.5_x, pr), weak_gradient[1u]));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.polynomial_derivative(2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.checked_derivative(2u));
        const auto polynomial_dx = model.polynomial_derivative(0u);
        ARIADNE_TESTING_PROVE(same(polynomial_dx, dx));
        ARIADNE_TESTING_EXPECT_EQUAL(model.error().raw(), F(0.125_x, pr));

        M nonfinite(1u, exact_sweeper);
        nonfinite.set_gradient(0u, C(F::inf(pr)));
        ARIADNE_TESTING_EXPECT_EQUAL(nonfinite.error().raw(), F(0u, pr));
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, nonfinite.checked_derivative(0u),
                                              "requires finite singleton coefficients");

        if constexpr (not Same<C, F>) {
            M uncertain(1u, exact_sweeper);
            uncertain._append(MultiIndex{2}, C(2u, 3u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(uncertain.error().raw(), F(0u, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(uncertain.checked_derivative(0u));
            const auto polynomial_d = uncertain.polynomial_derivative(0u);
            const Vector<B> sample{B(0.5_x, pr)};
            const B value = cast_singleton(evaluate(polynomial_d, sample));
            ARIADNE_TESTING_PROVE(refines(B(2u, 3u, pr), value));
            ARIADNE_TESTING_EXPECT_EXCEPTION(uncertain.checked_gradient(sample));
            const auto uncertain_gradient = uncertain.polynomial_gradient(sample);
            ARIADNE_TESTING_PROVE(refines(B(2u, 3u, pr), uncertain_gradient[0u]));
        }
    };
    check.template operator()<ValidatedTaylorModel<F>>();
    check.template operator()<ValidatedBoundsTaylorModel<F>>();
    check.template operator()<ValidatedIntervalTaylorModel<F>>();
}

template<class F>
Void TestTaylorModel<F>::test_rounded_composition_evidence() {
    using Model = ValidatedTaylorModelType;
    using RemainderError = Error<F>;
    using Enclosure = Bounds<F>;
    using Evidence = TaylorCompositionDetail::NormalizedCompositionEvidence<F>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const auto u = Model::coordinate(2u, 0u, exact_sweeper);
    const auto v = Model::coordinate(2u, 1u, exact_sweeper);
    auto outer = u * u + u * v + v / 2;
    const RemainderError outer_radius(F(0.03125_x, pr));
    outer.set_error(outer_radius);
    const auto coordinate = Model::coordinate(1u, 0u, exact_sweeper);
    // Use fixed native coefficients whose products and normalization
    // are not generally exact. The physical chart has inverse radius 1/3.
    const F alpha = (Enclosure(1u, pr) / Enclosure(3u, pr)).lower_raw();
    const F beta = (Enclosure(1u, pr) / Enclosure(5u, pr)).upper_raw();
    const auto physical_left = coordinate * alpha + F(3u, pr);
    const auto physical_right = coordinate * beta + F(1u, pr);
    const BoxDomainType chart{IntervalDomainType(0, 6), IntervalDomainType(-2, 4)};
    const F threshold(0.03125_x, pr);
    const std::vector<Sweeper<F>> policies{
        exact_sweeper,
        Sweeper<F>(NullSweeper<F>(pr)),
        Sweeper<F>(ThresholdSweeper<F>(pr, threshold)),
        Sweeper<F>(GradedSweeper<F>(pr, 1u)),
        Sweeper<F>(GradedThresholdSweeper<F>(pr, 1u, threshold)),
        Sweeper<F>(GradedPolicySweeper<F>(pr, 1u)),
        Sweeper<F>(GradedPolicySweeper<F>(pr, 2u, GradedSweepMode::Threshold, threshold))};
    const RemainderError left_radius(F(0.125_x, pr));
    const RemainderError right_radius(F(0.03125_x, pr));
    for (const auto& policy: policies) {
        auto left_model = physical_left;
        auto right_model = physical_right;
        left_model.set_sweeper(policy);
        right_model.set_sweeper(policy);
        left_model.set_error(RemainderError(F(0.0625_x, pr)));
        right_model.set_error(RemainderError(F(0.125_x, pr)));
        const Vector<Model> arguments{left_model, right_model};
        const auto evidence = Evidence::capture_physical(outer, chart, arguments);
        const auto ordinary = [&](const Model& left, const Model& right) {
            const Vector<Model> normalized{unscale(left, chart[0u]), unscale(right, chart[1u])};
            return unchecked_compose(outer, normalized);
        };
        ARIADNE_TESTING_EXPECT_SAME(evidence.result(), ordinary(left_model, right_model));
        left_model.set_error(left_radius);
        right_model.set_error(right_radius);
        const auto replay = evidence.replay({left_radius, right_radius}, outer_radius);
        ARIADNE_TESTING_REQUIRE(replay.has_value());
        const auto fresh = ordinary(left_model, right_model);
        ARIADNE_TESTING_PROVE(same(replay->expansion(), fresh.expansion()));
        ARIADNE_TESTING_PROVE(TaylorCompositionDetail::valid_remainder_radius(replay->error(), pr));
        // Rounding can change the scalar radius compared with a new
        // substitution. Qualify soundness, not bitwise radius equality.
        for (const Int side: {-1, 0, 1}) {
            const Enclosure point_value(side, pr);
            const Vector<Enclosure> point{point_value};
            const Enclosure observed = cast_singleton(evaluate(*replay, point));
            for (const Int left_sign: {-1, 1}) {
                for (const Int right_sign: {-1, 1}) {
                    const Enclosure a = (point_value * Enclosure(alpha) +
                                         Enclosure(left_sign, pr) * Enclosure(left_radius.raw()) / 2) /
                                        3;
                    const Enclosure b = (point_value * Enclosure(beta) +
                                         Enclosure(right_sign, pr) * Enclosure(right_radius.raw()) / 2) /
                                        3;
                    const Enclosure expected = a * a + a * b + b / 2 + pm(outer_radius) / 2;
                    ARIADNE_TESTING_PROVE(refines(expected, observed));
                }
            }
        }
        // A rejected change of radii cannot poison the owning evidence.
        ARIADNE_TESTING_PROVE(!evidence.replay({RemainderError(4u, pr), right_radius}, outer_radius).has_value());
        const auto repeated = evidence.replay({left_radius, right_radius}, outer_radius);
        ARIADNE_TESTING_REQUIRE(repeated.has_value());
        ARIADNE_TESTING_EXPECT_SAME(*repeated, *replay);
    }

    // A foreign relative policy is not certified by the local transfer
    // contract; keep the ordinary result available but refuse the replay.
    auto left_model = physical_left;
    auto right_model = physical_right;
    const Sweeper<F> relative = RelativeThresholdSweeper<F>(pr, threshold);
    left_model.set_sweeper(relative);
    right_model.set_sweeper(relative);
    const Vector<Model> unsupported_arguments{left_model, right_model};
    const auto unsupported = Evidence::capture_physical(outer, chart, unsupported_arguments);
    const Vector<Model> normalized{unscale(left_model, chart[0u]), unscale(right_model, chart[1u])};
    ARIADNE_TESTING_EXPECT_SAME(unsupported.result(), unchecked_compose(outer, normalized));
    ARIADNE_TESTING_PROVE(!unsupported.replay({left_radius, right_radius}, outer_radius).has_value());
}

template<class F>
Void TestTaylorModel<F>::test_vector_composition_evidence() {
    using Model = ValidatedTaylorModelType;
    using RemainderError = Error<F>;
    using Evidence = TaylorCompositionDetail::VectorCompositionEvidence<F>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const auto u = Model::coordinate(2u, 0u, exact_sweeper);
    const auto v = Model::coordinate(2u, 1u, exact_sweeper);
    auto first = u * v + u / 2;
    auto second = v * v - u;
    first.set_error(RemainderError(F(0.03125_x, pr)));
    second.set_error(RemainderError(F(0.0625_x, pr)));
    const Vector<Model> outputs{first, second};
    const auto coordinate = Model::coordinate(1u, 0u, exact_sweeper);
    auto left_model = coordinate / 4;
    auto right_model = coordinate / 4 + F(0.125_x, pr);
    left_model.set_error(RemainderError(F(0.0625_x, pr)));
    right_model.set_error(RemainderError(F(0.125_x, pr)));
    const Vector<Model> arguments{left_model, right_model};
    auto changed_left = left_model;
    auto changed_right = right_model;
    changed_left.set_error(RemainderError(F(0.125_x, pr)));
    changed_right.set_error(RemainderError(F(0.03125_x, pr)));
    const std::vector<RemainderError> inner_errors{changed_left.error(), changed_right.error()};
    const std::vector<RemainderError> outer_errors{RemainderError(F(0.125_x, pr)), RemainderError(0u, pr)};
    auto changed_first = first;
    auto changed_second = second;
    changed_first.set_error(outer_errors[0u]);
    changed_second.set_error(outer_errors[1u]);
    const Vector<Model> changed_outputs{changed_first, changed_second};
    const Vector<Model> replacement{changed_left, changed_right};

    // Both chart modes share one input vector and return all output models.
    for (const bool physical: {false, true}) {
        const BoxDomainType chart{IntervalDomainType(-2, 2), IntervalDomainType(-1, 3)};
        const auto evidence = physical ? Evidence::capture_physical(outputs, chart, arguments)
                                       : Evidence::capture(outputs, arguments);
        const auto ordinary_arguments = [&](const Vector<Model>& inputs) {
            if (physical) {
                return Vector<Model>{unscale(inputs[0u], chart[0u]), unscale(inputs[1u], chart[1u])};
            }
            return inputs;
        };
        const auto normalized = ordinary_arguments(arguments);
        const auto new_normalized = ordinary_arguments(replacement);
        ARIADNE_TESTING_EXPECT_SAME(evidence.result()[0u], unchecked_compose(first, normalized));
        ARIADNE_TESTING_EXPECT_SAME(evidence.result()[1u], unchecked_compose(second, normalized));
        const auto replay = evidence.replay(inner_errors, outer_errors);
        ARIADNE_TESTING_REQUIRE(replay.has_value());
        const Vector<Model>& result_models = *replay;
        ARIADNE_TESTING_EXPECT_EQUAL(result_models.size(), 2u);
        ARIADNE_TESTING_EXPECT_SAME(result_models[0u], unchecked_compose(changed_first, new_normalized));
        ARIADNE_TESTING_EXPECT_SAME(result_models[1u], unchecked_compose(changed_second, new_normalized));
        ARIADNE_TESTING_PROVE(!evidence.replay(inner_errors, {outer_errors[0u]}).has_value());
        ARIADNE_TESTING_PROVE(!evidence.replay({RemainderError(4u, pr), inner_errors[1u]}, outer_errors).has_value());
        if constexpr (Same<F, FloatMP>) {
            const RemainderError incompatible(0u, MultiplePrecision(64u));
            ARIADNE_TESTING_PROVE(!evidence.replay(inner_errors, {outer_errors[0u], incompatible}).has_value());
        }
    }
    // A constant output can have a valid trace while a nonlinear output
    // uses an unsupported sweep policy. No partial vector may escape.
    const Sweeper<F> budget = ErrorBudgetSweeper<F>(pr, 3u, F(0.25_x, pr));
    left_model.set_sweeper(budget);
    right_model.set_sweeper(budget);
    const Vector<Model> budgeted{left_model, right_model};
    const auto constant_output = Model::constant(2u, F(1u, pr), exact_sweeper);
    const Vector<Model> mixed_outputs{constant_output, first};
    const auto unsupported = Evidence::capture(mixed_outputs, budgeted);
    ARIADNE_TESTING_EXPECT_SAME(unsupported.result()[0u], unchecked_compose(constant_output, budgeted));
    ARIADNE_TESTING_EXPECT_SAME(unsupported.result()[1u], unchecked_compose(first, budgeted));
    ARIADNE_TESTING_PROVE(!unsupported.replay(inner_errors, outer_errors).has_value());
    ARIADNE_TESTING_EXPECT_EXCEPTION(Evidence::capture(Vector<Model>(0u, first), arguments));
}

template<class F>
Void TestTaylorModel<F>::test_physical_composition_evidence() {
    using Model = ValidatedTaylorModelType;
    using RemainderError = Error<F>;
    using Enclosure = Bounds<F>;
    using Evidence = TaylorCompositionDetail::NormalizedCompositionEvidence<F>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const auto first_coordinate = Model::coordinate(2u, 0u, exact_sweeper);
    const auto second_coordinate = Model::coordinate(2u, 1u, exact_sweeper);
    auto outer = first_coordinate * first_coordinate + first_coordinate / 2 + second_coordinate;
    outer.set_error(RemainderError(F(0.03125_x, pr)));
    const auto coordinate = Model::coordinate(1u, 0u, exact_sweeper);
    auto moving = coordinate / 2 + F(4u, pr);
    const auto fixed = Model::constant(1u, F(3u, pr), exact_sweeper);
    moving.set_error(RemainderError(F(0.125_x, pr)));
    const BoxDomainType chart{IntervalDomainType(2, 6), IntervalDomainType(3, 3)};
    const Vector<Model> arguments{moving, fixed};
    const auto ordinary = [&](const Model& outer_model, const Model& moving_model) {
        const Vector<Model> normalized{unscale(moving_model, chart[0u]), unscale(fixed, chart[1u])};
        return unchecked_compose(outer_model, normalized);
    };
    const auto evidence = Evidence::capture_physical(outer, chart, arguments);
    ARIADNE_TESTING_EXPECT_SAME(evidence.result(), ordinary(outer, moving));
    auto replacement = moving;
    replacement.set_error(RemainderError(F(0.25_x, pr)));
    const RemainderError zero_radius(0u, pr);
    const RemainderError outer_radius(F(0.0625_x, pr));
    auto changed_outer = outer;
    changed_outer.set_error(outer_radius);
    const auto replay = evidence.replay({replacement.error(), zero_radius}, outer_radius);
    ARIADNE_TESTING_REQUIRE(replay.has_value());
    ARIADNE_TESTING_EXPECT_SAME(*replay, ordinary(changed_outer, replacement));
    for (const Int side: {-1, 0, 1}) {
        const Enclosure point_value(side, pr);
        const Vector<Enclosure> point{point_value};
        const Enclosure observed = cast_singleton(evaluate(*replay, point));
        for (const Int sign: {-1, 1}) {
            const Enclosure normalized = (point_value / 2 + Enclosure(sign, pr) * Enclosure(replacement.error().raw())) / 2;
            const Enclosure expected = normalized * normalized + normalized / 2 + pm(outer_radius);
            ARIADNE_TESTING_PROVE(refines(expected, observed));
        }
    }
    // Domain failure in a moving coordinate or singleton must not be hidden
    // by the outward normalization or its constant-zero singleton branch.
    ARIADNE_TESTING_PROVE(!evidence.replay({RemainderError(2u, pr), zero_radius}, outer_radius).has_value());
    ARIADNE_TESTING_PROVE(!evidence.replay({replacement.error(), RemainderError(F(0.125_x, pr))}, outer_radius).has_value());
    ARIADNE_TESTING_EXPECT_EXCEPTION(Evidence::capture_physical(outer, BoxDomainType{IntervalDomainType(2, 6)}, arguments));

    // The exact physical boundary is admissible even if the normalized
    // enclosure widens due to the non-dyadic inverse radius 1/3.
    const auto boundary = Model::constant(1u, F(6u, pr), exact_sweeper);
    const auto identity = Model::coordinate(1u, 0u, exact_sweeper);
    const BoxDomainType rounded_chart{IntervalDomainType(0, 6)};
    const Vector<Model> boundary_arguments{boundary};
    const auto boundary_evidence = Evidence::capture_physical(identity, rounded_chart, boundary_arguments);
    const Vector<Model> normalized_boundary{unscale(boundary, rounded_chart[0u])};
    ARIADNE_TESTING_EXPECT_SAME(boundary_evidence.result(), unchecked_compose(identity, normalized_boundary));
    const auto boundary_replay = boundary_evidence.replay({zero_radius}, zero_radius);
    ARIADNE_TESTING_REQUIRE(boundary_replay.has_value());
    const Vector<Enclosure> point{Enclosure(0u, pr)};
    ARIADNE_TESTING_PROVE(refines(Enclosure(1u, pr), cast_singleton(evaluate(*boundary_replay, point))));
    ARIADNE_TESTING_PROVE(!boundary_evidence.replay({RemainderError(F(0.125_x, pr))}, zero_radius).has_value());
}

template<class F>
Void TestTaylorModel<F>::test_normalized_composition_evidence() {
    using Model = ValidatedTaylorModelType;
    using RemainderError = Error<F>;
    using Enclosure = Bounds<F>;
    using Evidence = TaylorCompositionDetail::NormalizedCompositionEvidence<F>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const auto first_coordinate = Model::coordinate(2u, 0u, exact_sweeper);
    const auto second_coordinate = Model::coordinate(2u, 1u, exact_sweeper);
    auto outer = first_coordinate * second_coordinate + first_coordinate / 2;
    outer.set_error(RemainderError(F(0.03125_x, pr)));
    const auto coordinate = Model::coordinate(1u, 0u, exact_sweeper);
    auto left_model = coordinate / 4;
    auto right_model = coordinate / 4 + F(0.125_x, pr);
    left_model.set_error(RemainderError(F(0.0625_x, pr)));
    right_model.set_error(RemainderError(F(0.125_x, pr)));
    const Vector<Model> arguments{left_model, right_model};
    const auto evidence = Evidence::capture(outer, arguments);
    ARIADNE_TESTING_EXPECT_SAME(evidence.result(), outer.checked_compose(arguments));

    // The certificate owns its fixed polynomials, independently of subsequent
    // mutation of the original source objects.
    auto changed_outer = outer;
    const auto new_outer_error = RemainderError(F(0.0625_x, pr));
    changed_outer.set_error(new_outer_error);
    auto new_left = left_model;
    auto new_right = right_model;
    new_left.set_error(RemainderError(F(0.125_x, pr)));
    new_right.set_error(RemainderError(F(0.03125_x, pr)));
    outer = F(0u, pr);
    left_model = F(0u, pr);
    right_model = F(0u, pr);

    const auto replay = evidence.replay({new_left.error(), new_right.error()}, new_outer_error);
    ARIADNE_TESTING_REQUIRE(replay.has_value());
    const Vector<Model> replacement{new_left, new_right};
    ARIADNE_TESTING_EXPECT_SAME(*replay, changed_outer.checked_compose(replacement));
    for (const Int side: {-1, 0, 1}) {
        const Enclosure point_value(side, pr);
        const Vector<Enclosure> point{point_value};
        const Enclosure left_value = cast_singleton(evaluate(new_left, point));
        const Enclosure right_value = cast_singleton(evaluate(new_right, point));
        const Enclosure expected = left_value * right_value + left_value / 2 + pm(new_outer_error);
        const Enclosure observed = cast_singleton(evaluate(*replay, point));
        // Independent interval arithmetic may lose dependency information.
        // Check the concrete extrema of the operand uncertainty instead.
        for (const Int left_sign: {-1, 1}) {
            for (const Int right_sign: {-1, 1}) {
                const Enclosure a = point_value / 4 + Enclosure(left_sign, pr) * Enclosure(new_left.error().raw());
                const Enclosure b = point_value / 4 + Enclosure(0.125_x, pr) +
                                    Enclosure(right_sign, pr) * Enclosure(new_right.error().raw());
                const Enclosure sample = a * b + a / 2 + pm(new_outer_error);
                ARIADNE_TESTING_PROVE(refines(sample, observed));
                ARIADNE_TESTING_PROVE(refines(sample, expected));
            }
        }
    }

    ARIADNE_TESTING_PROVE(!evidence.replay({new_left.error()}, new_outer_error).has_value());
    // Changing only the radius can break the original domain certificate.
    ARIADNE_TESTING_PROVE(!evidence.replay({RemainderError(1u, pr), new_right.error()}, new_outer_error).has_value());
    if constexpr (Same<F, FloatMP>) {
        const RemainderError incompatible(0u, MultiplePrecision(64u));
        ARIADNE_TESTING_PROVE(!evidence.replay({incompatible, new_right.error()}, new_outer_error).has_value());
        ARIADNE_TESTING_PROVE(!evidence.replay({new_left.error(), new_right.error()}, incompatible).has_value());
    }
    const Sweeper<F> budget = ErrorBudgetSweeper<F>(pr, 3u, F(0.25_x, pr));
    new_left.set_sweeper(budget);
    new_right.set_sweeper(budget);
    const Vector<Model> budgeted{new_left, new_right};
    const auto unsupported = Evidence::capture(changed_outer, budgeted);
    ARIADNE_TESTING_EXPECT_SAME(unsupported.result(), changed_outer.checked_compose(budgeted));
    ARIADNE_TESTING_PROVE(!unsupported.replay({new_left.error(), new_right.error()}, new_outer_error).has_value());
}

template<class F>
Void TestTaylorModel<F>::test_traced_horner_evaluation() {
    using Model = ValidatedTaylorModelType;
    using RemainderError = Error<F>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const auto first_coordinate = Model::coordinate(2u, 0u, exact_sweeper);
    const auto second_coordinate = Model::coordinate(2u, 1u, exact_sweeper);
    const auto outer = first_coordinate * first_coordinate * second_coordinate +
                       first_coordinate * second_coordinate + first_coordinate / 2 +
                       second_coordinate + F(0.125_x, pr);
    const auto coordinate = Model::coordinate(1u, 0u, exact_sweeper);
    auto left_model = coordinate / 4;
    auto right_model = coordinate / 2 + F(0.125_x, pr);
    left_model.set_error(RemainderError(F(0.0625_x, pr)));
    right_model.set_error(RemainderError(F(0.125_x, pr)));
    const Vector<Model> arguments{left_model, right_model};
    const auto traced = TaylorCompositionDetail::evaluate_traced_horner(outer, arguments);
    ARIADNE_TESTING_EXPECT_SAME(traced.model, horner_evaluate(outer.expansion(), arguments));
    ARIADNE_TESTING_EXPECT_EQUAL(traced.trace.input_count(), 2u);
    ARIADNE_TESTING_PROVE(traced.trace.size() > 2u);
    const auto original_radius = traced.trace.replay({left_model.error(), right_model.error()}, traced.output);
    ARIADNE_TESTING_REQUIRE(original_radius.has_value());
    ARIADNE_TESTING_EXPECT_EQUAL(original_radius->raw(), traced.model.error().raw());
    for (const auto& radius: {F(0u, pr), F(0.25_x, pr)}) {
        auto new_left = left_model;
        auto new_right = right_model;
        new_left.set_error(RemainderError(radius));
        new_right.set_error(RemainderError(F(0.03125_x, pr)));
        const auto replay = traced.trace.replay({new_left.error(), new_right.error()}, traced.output);
        ARIADNE_TESTING_REQUIRE(replay.has_value());
        auto actual = traced.model;
        actual.set_error(*replay);
        const Vector<Model> replacement{new_left, new_right};
        ARIADNE_TESTING_EXPECT_SAME(actual, horner_evaluate(outer.expansion(), replacement));
    }

    // The evaluator also has an early exit for the zero polynomial.
    const auto zero_outer = Model::zero(2u, exact_sweeper);
    const auto zero_result = TaylorCompositionDetail::evaluate_traced_horner(zero_outer, arguments);
    ARIADNE_TESTING_EXPECT_SAME(zero_result.model, horner_evaluate(zero_outer.expansion(), arguments));
    const auto zero_radius = zero_result.trace.replay({left_model.error(), right_model.error()}, zero_result.output);
    ARIADNE_TESTING_REQUIRE(zero_radius.has_value());
    ARIADNE_TESTING_EXPECT_EQUAL(zero_radius->raw(), F(0u, pr));

    // The ordinary polynomial remains available, but a missing local
    // certificate must block the full replay.
    const Sweeper<F> budget = ErrorBudgetSweeper<F>(pr, 3u, F(0.25_x, pr));
    left_model.set_sweeper(budget);
    right_model.set_sweeper(budget);
    const Vector<Model> budgeted{left_model, right_model};
    const auto unsupported = TaylorCompositionDetail::evaluate_traced_horner(outer, budgeted);
    ARIADNE_TESTING_EXPECT_SAME(unsupported.model, horner_evaluate(outer.expansion(), budgeted));
    ARIADNE_TESTING_PROVE(!unsupported.trace.replay({left_model.error(), right_model.error()}, unsupported.output).has_value());
}

template<class F>
Void TestTaylorModel<F>::test_remainder_trace() {
    using Model = ValidatedTaylorModelType;
    using RemainderError = Error<F>;
    using Enclosure = Bounds<F>;
    using Trace = TaylorCompositionDetail::RemainderTrace<PR>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const auto coordinate = Model::coordinate(1u, 0u, exact_sweeper);
    auto left_model = coordinate / 4;
    auto right_model = coordinate / 2;
    left_model.set_error(RemainderError(F(0.0625_x, pr)));
    right_model.set_error(RemainderError(F(0.125_x, pr)));
    const Enclosure shift(0.125_x, pr);
    const auto operation = [&](const Model& left, const Model& right) {
        auto shifted = left;
        TaylorModelDetail::_acc(shifted, shift);
        auto product = shifted * right;
        return product + left;
    };
    const auto ordinary = operation(left_model, right_model);

    TaylorCompositionDetail::Diagnostics<PR> composition_records(pr);
    std::vector<std::optional<TaylorCompositionDetail::ScalarRemainderEvidence<PR>>> scalar_samples;
    std::vector<std::optional<TaylorCompositionDetail::AdditiveRemainderEvidence<PR>>> additive_samples;
    std::vector<std::optional<TaylorCompositionDetail::FmaRemainderEvidence<PR>>> fma_samples;
    composition_records.scalar_remainder_samples = &scalar_samples;
    composition_records.additive_remainder_samples = &additive_samples;
    composition_records.fma_remainder_samples = &fma_samples;
    const auto recorded = [&] {
        const TaylorCompositionDetail::Scope<PR> scope(&composition_records);
        return operation(left_model, right_model);
    }();
    ARIADNE_TESTING_EXPECT_SAME(recorded, ordinary);
    ARIADNE_TESTING_REQUIRE(scalar_samples.size() == 1u && scalar_samples.front().has_value());
    ARIADNE_TESTING_REQUIRE(additive_samples.size() == 1u && additive_samples.front().has_value());
    ARIADNE_TESTING_REQUIRE(fma_samples.size() == 1u && fma_samples.front().has_value());

    // Bind actual operation records to their dependencies. The same left
    // input contributes both via the product and directly to the final sum.
    // Later composition capture will supply these slots automatically.
    Trace trace(pr, 2u);
    const auto zero_seed = trace.append_constant(RemainderError(0u, pr));
    const auto shifted_slot = trace.append_scalar(0u, scalar_samples.front());
    const auto product_slot = trace.append_fma(zero_seed, shifted_slot, 1u, fma_samples.front());
    const auto output_slot = trace.append_additive(product_slot, 0u, additive_samples.front());
    ARIADNE_TESTING_EXPECT_EQUAL(trace.size(), 6u);
    const auto original_radius = trace.replay({left_model.error(), right_model.error()}, output_slot);
    ARIADNE_TESTING_REQUIRE(original_radius.has_value());
    ARIADNE_TESTING_EXPECT_EQUAL(original_radius->raw(), recorded.error().raw());
    for (const auto& radius: {F(0u, pr), F(0.25_x, pr)}) {
        auto new_left = left_model;
        auto new_right = right_model;
        new_left.set_error(RemainderError(radius));
        new_right.set_error(RemainderError(F(0.03125_x, pr)));
        const auto replay = trace.replay({new_left.error(), new_right.error()}, output_slot);
        ARIADNE_TESTING_REQUIRE(replay.has_value());
        auto actual = recorded;
        actual.set_error(*replay);
        ARIADNE_TESTING_EXPECT_SAME(actual, operation(new_left, new_right));
    }
    ARIADNE_TESTING_PROVE(!trace.replay({left_model.error()}, output_slot).has_value());
    ARIADNE_TESTING_PROVE(!trace.replay({left_model.error(), right_model.error()}, trace.size()).has_value());
    ARIADNE_TESTING_EXPECT_EXCEPTION(trace.append_scalar(trace.size(), scalar_samples.front()));
    ARIADNE_TESTING_EXPECT_EQUAL(trace.size(), 6u);
    if constexpr (Same<F, FloatMP>) {
        const RemainderError incompatible(0u, MultiplePrecision(64u));
        ARIADNE_TESTING_PROVE(!trace.replay({incompatible, right_model.error()}, output_slot).has_value());
        ARIADNE_TESTING_EXPECT_EXCEPTION(trace.append_constant(incompatible));
    }
    // A missing record blocks the entire trace, not just its direct consumers.
    const auto unsupported_slot = trace.append_scalar(0u, std::nullopt);
    ARIADNE_TESTING_PROVE(!trace.replay({left_model.error(), right_model.error()}, unsupported_slot).has_value());
    ARIADNE_TESTING_PROVE(!trace.replay({left_model.error(), right_model.error()}, output_slot).has_value());
}

template<class F>
Void TestTaylorModel<F>::test_scalar_remainder_evidence() {
    using Model = ValidatedTaylorModelType;
    using RemainderError = Error<F>;
    using Enclosure = Bounds<F>;
    using Evidence = TaylorCompositionDetail::ScalarRemainderEvidence<PR>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    auto input_model = Model::coordinate(1u, 0u, exact_sweeper) / 2 + F(0.25_x, pr);
    input_model.set_error(RemainderError(F(0.0625_x, pr)));

    // Include a zero shift, zero scale, signed scale and a non-singleton
    // scalar enclosure as used by rounded physical normalization.
    for (const auto& scalar: {Enclosure(0u, pr), Enclosure(-2, pr),
                              Enclosure(F(0.5_x, pr), F(0.75_x, pr))}) {
        for (const bool scale: {false, true}) {
            const auto operation = [&](Model operand) {
                if (scale)
                    TaylorModelDetail::_scal(operand, scalar);
                else
                    TaylorModelDetail::_acc(operand, scalar);
                return operand;
            };
            const auto ordinary = operation(input_model);
            TaylorCompositionDetail::Diagnostics<PR> composition_records(pr);
            std::vector<std::optional<Evidence>> samples;
            composition_records.scalar_remainder_samples = &samples;
            const auto recorded = [&] {
                const TaylorCompositionDetail::Scope<PR> scope(&composition_records);
                return operation(input_model);
            }();
            ARIADNE_TESTING_EXPECT_SAME(recorded, ordinary);
            ARIADNE_TESTING_REQUIRE(samples.size() == 1u && samples.front().has_value());
            const auto& evidence = *samples.front();
            const RemainderError expected_gain = scale ? RemainderError(mag(scalar)) : RemainderError(1u, pr);
            ARIADNE_TESTING_EXPECT_EQUAL(evidence.gain().raw(), expected_gain.raw());
            for (const auto& radius: {F(0u, pr), F(0.125_x, pr)}) {
                auto replacement = input_model;
                replacement.set_error(RemainderError(radius));
                const auto replay = evidence.apply(replacement.error());
                ARIADNE_TESTING_REQUIRE(replay.has_value());
                auto actual = recorded;
                actual.set_error(*replay);
                ARIADNE_TESTING_EXPECT_SAME(actual, operation(replacement));
                for (const Int side: {-1, 0, 1}) {
                    const Enclosure point_value(side, pr);
                    const Vector<Enclosure> point{point_value};
                    const Enclosure observed = cast_singleton(evaluate(actual, point));
                    const Enclosure original = point_value / 2 + Enclosure(0.25_x, pr) +
                                               Enclosure(-radius, radius);
                    const Enclosure expected = scale ? original * scalar : original + scalar;
                    ARIADNE_TESTING_PROVE(refines(expected, observed));
                }
            }
            if constexpr (Same<F, FloatMP>) {
                const RemainderError incompatible(0u, MultiplePrecision(64u));
                ARIADNE_TESTING_PROVE(!evidence.apply(incompatible).has_value());
            }
        }
    }
    // Exercise the real nondegenerate physical normalization path: the two
    // ordered scalar transfers preserve its original fixed affine map.
    auto physical = input_model;
    const IntervalDomainType physical_axis(-1, 1);
    TaylorCompositionDetail::Diagnostics<PR> composition_records(pr);
    std::vector<std::optional<Evidence>> samples;
    composition_records.scalar_remainder_samples = &samples;
    {
        const TaylorCompositionDetail::Scope<PR> scope(&composition_records);
        physical.unscale(physical_axis);
    }
    ARIADNE_TESTING_REQUIRE(samples.size() == 2u && samples[0].has_value() && samples[1].has_value());
    auto replacement = input_model;
    replacement.set_error(RemainderError(F(0.125_x, pr)));
    const auto shifted = samples[0]->apply(replacement.error());
    ARIADNE_TESTING_REQUIRE(shifted.has_value());
    const auto normalized = samples[1]->apply(*shifted);
    ARIADNE_TESTING_REQUIRE(normalized.has_value());
    physical.set_error(*normalized);
    replacement.unscale(physical_axis);
    ARIADNE_TESTING_EXPECT_SAME(physical, replacement);
}

template<class F>
Void TestTaylorModel<F>::test_additive_remainder_evidence() {
    using Model = ValidatedTaylorModelType;
    using RemainderError = Error<F>;
    using Enclosure = Bounds<F>;
    using Evidence = TaylorCompositionDetail::AdditiveRemainderEvidence<PR>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const auto coordinate = Model::coordinate(1u, 0u, exact_sweeper);
    auto left_model = coordinate / 2 + coordinate * coordinate / 4;
    auto right_model = coordinate / 4 + F(0.125_x, pr);
    left_model.set_error(RemainderError(F(0.0625_x, pr)));
    right_model.set_error(RemainderError(F(0.125_x, pr)));
    for (const bool truncate: {false, true}) {
        auto left_operand = left_model;
        if (truncate)
            left_operand.set_sweeper(GradedSweeper<F>(pr, 1u));
        for (const bool subtract: {false, true}) {
            const auto operation = [subtract](const Model& left, const Model& right) {
                return subtract ? left - right : left + right;
            };
            const auto ordinary = operation(left_operand, right_model);
            TaylorCompositionDetail::Diagnostics<PR> composition_records(pr);
            std::vector<std::optional<Evidence>> samples;
            composition_records.additive_remainder_samples = &samples;
            const auto recorded = [&] {
                const TaylorCompositionDetail::Scope<PR> scope(&composition_records);
                return operation(left_operand, right_model);
            }();
            ARIADNE_TESTING_EXPECT_SAME(recorded, ordinary);
            ARIADNE_TESTING_REQUIRE(samples.size() == 1u && samples.front().has_value());
            const auto& evidence = *samples.front();
            ARIADNE_TESTING_EXPECT_EQUAL(evidence.coefficient_error().raw(), F(truncate ? 0.25_x : 0.0_x, pr));
            for (const auto& radius: {F(0u, pr), F(0.25_x, pr)}) {
                auto new_left = left_operand;
                auto new_right = right_model;
                new_left.set_error(RemainderError(radius));
                new_right.set_error(RemainderError(F(0.03125_x, pr)));
                const auto replay = evidence.apply(new_left.error(), new_right.error());
                ARIADNE_TESTING_REQUIRE(replay.has_value());
                auto actual = recorded;
                actual.set_error(*replay);
                ARIADNE_TESTING_EXPECT_SAME(actual, operation(new_left, new_right));
                for (const Int side: {-1, 0, 1}) {
                    const Enclosure value(side, pr);
                    const Vector<Enclosure> point{value};
                    const Enclosure observed = cast_singleton(evaluate(actual, point));
                    for (const Int left_sign: {-1, 1}) {
                        for (const Int right_sign: {-1, 1}) {
                            const Enclosure left_value = value / 2 + value * value / 4 +
                                                         Enclosure(left_sign, pr) * Enclosure(radius);
                            const Enclosure right_value = value / 4 + Enclosure(0.125_x, pr) +
                                                          Enclosure(right_sign, pr) * Enclosure(0.03125_x, pr);
                            const Enclosure expected = subtract ? left_value - right_value : left_value + right_value;
                            ARIADNE_TESTING_PROVE(refines(expected, observed));
                        }
                    }
                }
            }
            if constexpr (Same<F, FloatMP>) {
                const RemainderError incompatible(0u, MultiplePrecision(64u));
                ARIADNE_TESTING_PROVE(!evidence.apply(incompatible, right_model.error()).has_value());
            }
        }
    }
    // Budget-dependent policy is explicitly unsupported, not silently replayed.
    auto budgeted = left_model;
    budgeted.set_sweeper(ErrorBudgetSweeper<F>(pr, 1u, F(0.25_x, pr)));
    const auto ordinary = budgeted + right_model;
    TaylorCompositionDetail::Diagnostics<PR> composition_records(pr);
    std::vector<std::optional<Evidence>> samples;
    composition_records.additive_remainder_samples = &samples;
    const auto recorded = [&] {
        const TaylorCompositionDetail::Scope<PR> scope(&composition_records);
        return budgeted + right_model;
    }();
    ARIADNE_TESTING_EXPECT_SAME(recorded, ordinary);
    ARIADNE_TESTING_REQUIRE(samples.size() == 1u);
    ARIADNE_TESTING_PROVE(!samples.front().has_value());
    ARIADNE_TESTING_PROVE(!Evidence::capture(RemainderError(F(1u, pr)), RemainderError(F(0u, pr))).has_value());
}

template<class F>
Void TestTaylorModel<F>::test_fma_remainder_evidence() {
    using M = ValidatedTaylorModelType;
    using RemainderError = Error<F>;
    using B = Bounds<F>;
    using Evidence = TaylorCompositionDetail::FmaRemainderEvidence<PR>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const auto coordinate = M::coordinate(1u, 0u, exact_sweeper);
    auto lhs = coordinate / 2 + F(0.125_x, pr);
    auto rhs = coordinate / 2 - F(0.125_x, pr);
    lhs.set_error(RemainderError(F(0.0625_x, pr)));
    rhs.set_error(RemainderError(F(0.125_x, pr)));
    for (const bool truncate: {false, true}) {
        auto seed = coordinate / 4;
        if (truncate)
            seed.set_sweeper(GradedSweeper<F>(pr, 1u));
        seed.set_error(RemainderError(F(0.03125_x, pr)));
        auto unrecorded = seed;
        TaylorModelDetail::_ifma(unrecorded, lhs, rhs);
        auto recorded = seed;
        TaylorCompositionDetail::Diagnostics<PR> diagnostics(pr);
        std::vector<std::optional<Evidence>> samples;
        diagnostics.fma_remainder_samples = &samples;
        {
            const TaylorCompositionDetail::Scope<PR> scope(&diagnostics);
            TaylorModelDetail::_ifma(recorded, lhs, rhs);
        }
        ARIADNE_TESTING_EXPECT_SAME(recorded, unrecorded);
        ARIADNE_TESTING_REQUIRE(samples.size() == 1u && samples.front().has_value());
        const auto& evidence = *samples.front();
        ARIADNE_TESTING_EXPECT_EQUAL(evidence.coefficient_error().raw(), F(truncate ? 0.25_x : 0.0_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(evidence.left_mass().raw(), F(0.625_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(evidence.right_mass().raw(), F(0.625_x, pr));

        for (const auto& radius: {F(0u, pr), F(0.25_x, pr)}) {
            auto a = lhs, b = rhs, z = seed;
            a.set_error(RemainderError(radius));
            b.set_error(RemainderError(F(0.0625_x, pr)));
            z.set_error(RemainderError(F(0.125_x, pr)));
            const auto replay = evidence.apply(z.error(), a.error(), b.error());
            ARIADNE_TESTING_REQUIRE(replay.has_value());
            auto expected = z;
            TaylorModelDetail::_ifma(expected, a, b);
            auto actual = recorded;
            actual.set_error(*replay);
            // These dyadic fixtures have exact local charge arithmetic.
            ARIADNE_TESTING_EXPECT_SAME(actual, expected);
            for (const Int side: {-1, 1}) {
                const B value(side, pr);
                const Vector<B> point{value};
                const B enclosure = cast_singleton(evaluate(actual, point));
                for (const Int i: {-1, 1}) {
                    for (const Int j: {-1, 1}) {
                        for (const Int k: {-1, 1}) {
                            const B exact = value / 4 + B(k, pr) * B(F(0.125_x, pr)) +
                                            (value / 2 + B(0.125_x, pr) + B(i, pr) * B(radius)) *
                                                (value / 2 - B(0.125_x, pr) + B(j, pr) * B(0.0625_x, pr));
                            ARIADNE_TESTING_PROVE(refines(exact, enclosure));
                        }
                    }
                }
            }
        }
        if constexpr (Same<F, FloatMP>) {
            const RemainderError incompatible(0u, MultiplePrecision(64u));
            ARIADNE_TESTING_PROVE(!evidence.apply(incompatible, lhs.error(), rhs.error()).has_value());
        }
    }
    // Unsupported sweep policies must leave an explicit hole in the trace.
    auto budgeted = coordinate;
    budgeted.set_sweeper(ErrorBudgetSweeper<F>(pr, 2u, F(0.25_x, pr)));
    auto expected = budgeted;
    TaylorModelDetail::_ifma(expected, lhs, rhs);
    TaylorCompositionDetail::Diagnostics<PR> diagnostics(pr);
    std::vector<std::optional<Evidence>> samples;
    diagnostics.fma_remainder_samples = &samples;
    {
        const TaylorCompositionDetail::Scope<PR> scope(&diagnostics);
        TaylorModelDetail::_ifma(budgeted, lhs, rhs);
    }
    ARIADNE_TESTING_EXPECT_SAME(budgeted, expected);
    ARIADNE_TESTING_REQUIRE(samples.size() == 1u);
    ARIADNE_TESTING_PROVE(!samples.front().has_value());
}

template<class F>
Void TestTaylorModel<F>::test_compose() {
    ARIADNE_TESTING_EXPECT_SAME(compose(2 - x0 * x0 - x1 / 4, {2 - x0 * x0 - x1 / 4, x0}), -2 - (x0 ^ 4) - (x1 ^ 2) / 16 + 4 * (x0 ^ 2) + x1 - (x0 ^ 2) * x1 / 2 - x0 / 4);

    // The outer error is independent of the Horner evaluation error.
    // For 2*(s +/- 1/8) +/- 1/4, each contributes exactly 1/4.
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    auto inner = ValidatedTaylorModelType::coordinate(1u, 0u, exact_sweeper);
    auto outer = 2 * inner;
    inner.set_error(Error<F>(F(0.125_x, pr)));
    outer.set_error(Error<F>(F(0.25_x, pr)));
    const Vector<ValidatedTaylorModelType> inputs{inner};
    const auto unprofiled = compose(outer, inputs);
    TaylorCompositionDetail::Diagnostics<PR> diagnostics(pr);
    const auto profiled = [&] {
        const TaylorCompositionDetail::Scope<PR> scope(&diagnostics);
        return compose(outer, inputs);
    }();
    ARIADNE_TESTING_EXPECT_SAME(profiled, unprofiled);
    ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.compositions, 1u);
    ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.input_error_max.raw(), F(0.125_x, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.outer_error_max.raw(), F(0.25_x, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.evaluation_error_max.raw(), F(0.25_x, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.result_error_max.raw(), F(0.5_x, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.precision_mismatches, 0u);

    // Checked composition is independent of the selected coefficient type
    // and may use a more precise bounding policy to establish its precondition.
    const auto check_policy = [&]<class M>() {
        using Coefficient = typename M::CoefficientType;
        const M identity = M::coordinate(1u, 0u, exact_sweeper);
        M quartic(1u, exact_sweeper);
        quartic._append(MultiIndex{4}, Coefficient(1u, pr));
        quartic._append(MultiIndex{0}, Coefficient(-0.5_x, pr));
        const Vector<M> input{quartic};
        const BoundingPolicy intersection({BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein});
        const BoundingPolicy no_bernstein({BoundingMethod::Taylor, BoundingMethod::Chebyshev});
        ARIADNE_TESTING_EXPECT_EXCEPTION(identity.checked_compose(input));
        ARIADNE_TESTING_EXPECT_EXCEPTION(identity.checked_compose(input, std::nullopt, 1u));
        for (const BoundingSelection& method: {BoundingSelection(BoundingMethod::Bernstein),
                                               BoundingSelection((BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}))),
                                               BoundingSelection(BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein}))}) {
            const M result = identity.checked_compose(input, method, 2u);
            const M direct = unchecked_compose(identity, input);
            ARIADNE_TESTING_PROVE(same(result, direct));
            const Vector<FloatBounds<PR>> origin{FloatBounds<PR>(0, pr)};
            const FloatBounds<PR> value = cast_singleton(evaluate(result, origin));
            ARIADNE_TESTING_PROVE(refines(FloatBounds<PR>(-0.5_x, pr), value));
            for (const F& endpoint: {F(-1, pr), F(1u, pr)}) {
                const Vector<FloatBounds<PR>> sample{FloatBounds<PR>(endpoint)};
                const FloatBounds<PR> endpoint_value = cast_singleton(evaluate(result, sample));
                ARIADNE_TESTING_PROVE(refines(FloatBounds<PR>(0.5_x, pr), endpoint_value));
            }
        }
        const auto two = M::coordinate(2u, 1u, exact_sweeper);
        const auto fixed = two.checked_partial_evaluate(1u, FloatBounds<PR>(-0.25_x, 0.5_x, pr));
        const Vector<FloatBounds<PR>> fixed_point{FloatBounds<PR>(0, pr)};
        const FloatBounds<PR> fixed_value = cast_singleton(evaluate(fixed, fixed_point));
        ARIADNE_TESTING_PROVE(refines(FloatBounds<PR>(-0.25_x, 0.5_x, pr), fixed_value));
        ARIADNE_TESTING_EXPECT_EXCEPTION(two.checked_partial_evaluate(2u, FloatBounds<PR>(0, pr)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(two.checked_partial_evaluate(1u, FloatBounds<PR>(0.5_x, 1.25_x, pr)));
        const Vector<M> identity_input{identity};
        const M native = identity.checked_compose(identity_input);
        ARIADNE_TESTING_PROVE(same(native, identity.checked_compose(identity_input, std::nullopt)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(identity.checked_compose(identity_input, std::nullopt, 1u));
        ARIADNE_TESTING_PROVE(same(native, unchecked_compose(identity, identity_input)));
        const Vector<M> outside{identity + identity};
        ARIADNE_TESTING_EXPECT_EXCEPTION(identity.checked_compose(outside, (BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein})), 2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(identity.checked_compose(outside, intersection, 2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(identity.checked_compose(identity_input, no_bernstein, 1u));

        M negative = -identity;
        negative.set_error(Error<F>(F(0.125_x, pr)));
        const Vector<M> outputs{identity, negative};
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(outputs, input));
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(outputs, input, std::nullopt, 1u));
        for (const BoundingSelection& method: {BoundingSelection(BoundingMethod::Bernstein),
                                               BoundingSelection((BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}))),
                                               BoundingSelection(BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein}))}) {
            const auto result = checked_compose_vector(outputs, input, method, 2u);
            const auto direct = compose(outputs, input);
            ARIADNE_TESTING_EXPECT_EQUAL(result.size(), 2u);
            ARIADNE_TESTING_PROVE(same(result[0u], direct[0u]));
            ARIADNE_TESTING_PROVE(same(result[1u], direct[1u]));
            const Vector<FloatBounds<PR>> origin{FloatBounds<PR>(0, pr)};
            const FloatBounds<PR> second_value = cast_singleton(evaluate(result[1u], origin));
            ARIADNE_TESTING_PROVE(refines(FloatBounds<PR>(0.375_x, 0.625_x, pr), second_value));
            const Vector<FloatBounds<PR>> right_endpoint{FloatBounds<PR>(1u, pr)};
            const FloatBounds<PR> first_endpoint = cast_singleton(evaluate(result[0u], right_endpoint));
            const FloatBounds<PR> second_endpoint = cast_singleton(evaluate(result[1u], right_endpoint));
            ARIADNE_TESTING_PROVE(refines(FloatBounds<PR>(0.5_x, pr), first_endpoint));
            ARIADNE_TESTING_PROVE(refines(FloatBounds<PR>(-0.625_x, -0.375_x, pr), second_endpoint));
        }
        const auto vector_native = checked_compose_vector(outputs, identity_input);
        ARIADNE_TESTING_PROVE(same(vector_native[0u], native));
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(outputs, outside, (BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein})), 2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(outputs, outside, intersection, 2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(Vector<M>(0u, identity), input));
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(outputs, Vector<M>(0u, identity)));

        M constant(0u, exact_sweeper);
        constant._append(MultiIndex::zero(0u), Coefficient(2u, pr));
        constant.set_error(Error<F>(F(0.125_x, pr)));
        M second_constant = -constant;
        second_constant.set_error(Error<F>(F(0.25_x, pr)));
        const Vector<M> empty_zero(0u, constant.create_zero());
        const Vector<M> empty_line(0u, identity.create_zero());
        const Vector<M> constant_outputs{constant, second_constant};
        for (const auto& method: {std::optional<BoundingSelection>{}, std::optional<BoundingSelection>{BoundingMethod::Bernstein}, std::optional<BoundingSelection>{BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein})}}) {
            const SizeType depth = !method ? 0u : 2u;
            const M unchanged = constant.checked_compose(empty_zero, method, depth);
            ARIADNE_TESTING_PROVE(same(unchanged, constant));
            const M lifted = constant.checked_compose(empty_line, method, depth);
            ARIADNE_TESTING_PROVE(same(lifted, embed(0u, constant, 1u)));
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.argument_size(), 1u);
            const auto composed_constants = checked_compose_vector(constant_outputs, empty_line, method, depth);
            ARIADNE_TESTING_PROVE(same(composed_constants[0u], lifted));
            ARIADNE_TESTING_PROVE(same(composed_constants[1u], embed(0u, second_constant, 1u)));
            ARIADNE_TESTING_EXPECT_EQUAL(composed_constants[1u].error().raw(), F(0.25_x, pr));
            const Vector<FloatBounds<PR>> sample{FloatBounds<PR>(0.5_x, pr)};
            const FloatBounds<PR> value = cast_singleton(evaluate(lifted, sample));
            ARIADNE_TESTING_PROVE(refines(FloatBounds<PR>(1.875_x, 2.125_x, pr), value));
        }
        ARIADNE_TESTING_EXPECT_EXCEPTION(constant.checked_compose(identity_input));
        ARIADNE_TESTING_EXPECT_EXCEPTION(constant.checked_compose(empty_zero, std::nullopt, 1u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(constant.checked_compose(empty_zero, std::nullopt, 1u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(constant_outputs, empty_line, std::nullopt, 1u));
        ARIADNE_TESTING_PROVE(same(constant.checked_compose(empty_line, std::nullopt), embed(0u, constant, 1u)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(constant.checked_compose(empty_zero, no_bernstein, 1u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(constant_outputs, empty_line, no_bernstein, 1u));
        ARIADNE_TESTING_PROVE(same(constant.checked_compose(empty_line, intersection, 2u), embed(0u, constant, 1u)));
        ARIADNE_TESTING_EXPECT_EQUAL(constant.error().raw(), F(0.125_x, pr));
    };
    check_policy.template operator()<ValidatedTaylorModel<F>>();
    check_policy.template operator()<ValidatedBoundsTaylorModel<F>>();
    check_policy.template operator()<ValidatedIntervalTaylorModel<F>>();

    // Check an individual FMA with exact coefficients: x*y has
    // 1/8*1/4 + 1*1/4 + 1*1/8 = 13/32 propagated error.
    auto lhs = ValidatedTaylorModelType::coordinate(1u, 0u, exact_sweeper);
    auto rhs = lhs;
    lhs.set_error(Error<F>(F(0.125_x, pr)));
    rhs.set_error(Error<F>(F(0.25_x, pr)));
    ValidatedTaylorModelType accumulated(1u, exact_sweeper);
    TaylorCompositionDetail::Diagnostics<PR> fma_diagnostics(pr);
    {
        const TaylorCompositionDetail::Scope<PR> scope(&fma_diagnostics);
        TaylorModelDetail::_ifma(accumulated, lhs, rhs);
    }
    ARIADNE_TESTING_EXPECT_EQUAL(fma_diagnostics.fmas, 1u);
    ARIADNE_TESTING_EXPECT_EQUAL(fma_diagnostics.fma_product_roundoff.raw(), F(0u, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(fma_diagnostics.fma_propagated_charge.raw(), F(0.40625_x, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(accumulated.error().raw(), F(0.40625_x, pr));
    ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.compositions, 1u);

    // Regression test from failure in integration routing
    if constexpr (Same<F, FloatDP>) {
        auto id = ValidatedTaylorModelType::coordinates(2, ThresholdSweeper<FloatDP>(double_precision, 1e-10));
        auto s0 = id[0];
        auto s1 = id[1];
        auto x = (0.3750000000000000_pr + 0.1250000000000000_pr * s0 + 0.0292968750000000_pr * s1 + 0.0039062500000000_pr * s0 * s1 + 0.0004577636718750_pr * (s1 ^ 2) - 0.0019531250000000_pr * (s0 ^ 2) * s1 - 0.0003967285156250_pr * s0 * (s1 ^ 2) - 0.0000309944152832_pr * (s1 ^ 3) - 0.0000915527343750_pr * (s0 ^ 2) * (s1 ^ 2) - 0.0000184377034505_pr * s0 * (s1 ^ 3) - 0.0000010803341866_pr * (s1 ^ 4) + 0.0000305175781250_pr * (s0 ^ 3) * (s1 ^ 2) + 0.0000073115030924_pr * (s0 ^ 2) * (s1 ^ 3) + 0.0000007127722104_pr * s0 * (s1 ^ 4) + 0.0000000334111974_pr * (s1 ^ 5) + 0.0000019073486328_pr * (s0 ^ 3) * (s1 ^ 3) + 0.0000005215406418_pr * (s0 ^ 2) * (s1 ^ 4) + 0.0000000533492615_pr * s0 * (s1 ^ 5) + 0.0000000020839555_pr * (s1 ^ 6) - 0.0000004768371582_pr * (s0 ^ 4) * (s1 ^ 3) - 0.0000001241763433_pr * (s0 ^ 3) * (s1 ^ 4) - 0.0000000131704534_pr * (s0 ^ 2) * (s1 ^ 5) - 0.0000000007510809_pr * s0 * (s1 ^ 6) - 0.0000000372529030_pr * (s0 ^ 4) * (s1 ^ 4) - 0.0000000125728548_pr * (s0 ^ 3) * (s1 ^ 5) - 0.0000000017495040_pr * (s0 ^ 2) * (s1 ^ 6) - 0.0000000001205073_pr * s0 * (s1 ^ 7) + 0.0000000074505806_pr * (s0 ^ 5) * (s1 ^ 4) + 0.0000000019790605_pr * (s0 ^ 4) * (s1 ^ 5) + 0.0000000001813735_pr * (s0 ^ 3) * (s1 ^ 6) + 0.0000000006984919_pr * (s0 ^ 5) * (s1 ^ 5) + 0.0000000002758801_pr * (s0 ^ 4) * (s1 ^ 6) - 0.0000000001164153_pr * (s0 ^ 6) * (s1 ^ 5));
        auto y = id;
        y[1] = (y[1] + 1) / 2;

        ARIADNE_TESTING_EXPECT_LESS_EQUAL(compose(x, y).error().raw(), 1e-8_pr);
    }
}

template<class F>
Void TestTaylorModel<F>::test_recondition() {
    [[maybe_unused]] ValidatedTaylorModelType tm1({
                                                      {{0, 0}, 2.0_x},
                                                      {{1, 0}, 3.0_x},
                                                      {{0, 1}, 5.0_x}
    },
                                                  0.5_x, swp);
    [[maybe_unused]] ValidatedTaylorModelType tm2({
                                                      {{0, 0, 1}, 0.5_x},
                                                      {{0, 0, 0}, 2.0_x},
                                                      {{1, 0, 0}, 3.0_x},
                                                      {{0, 1, 0}, 5.0_x}
    },
                                                  0.0_x, swp);
    [[maybe_unused]] ValidatedTaylorModelType tm3({
                                                      {{0}, 2.0_x},
                                                      {{1}, 5.0_x}
    },
                                                  3.5_x, swp);
    ARIADNE_TESTING_EXPECT_SAME(embed_error(tm1), tm2);
    ARIADNE_TESTING_EXPECT_SAME(discard_variables(tm2, {2}), tm1);
    ARIADNE_TESTING_EXPECT_SAME(discard_variables(tm1, {0}), tm3);
}

class TestTaylorModelAdditional : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;
    void test_taylor_model_named_constructors_and_contracts();
    void test_taylor_model_lifecycle_and_accumulation();
    void test_taylor_model_absolute_value_and_refinement();
    void test_approximate_taylor_model_contracts();
    void test_taylor_numeric_and_interval_models();
    void test_taylor_model_signed_integer_power();
    void test_taylor_model_inconsistency_with_coefficient_uncertainty();
    void test_taylor_model_common_function_refinement();
    void test_taylor_model_remaining_contracts();
    void test_taylor_dense_seed_and_empty_discard();
};

Void TestTaylorModelAdditional::test_taylor_model_named_constructors_and_contracts() {
    using M = ValidatedTaylorModelDP;
    const Sweeper<FloatDP> sweeper = ThresholdSweeper<FloatDP>(dp, 1e-12);
    const Vector<FloatDPBounds> point{FloatDPBounds(0.5_x, dp)};
    const auto error = M::error(1u, FloatDPError(0.25_x, dp), sweeper);
    const auto ball = M::ball(1u, FloatDPError(0.25_x, dp), sweeper);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(error, point), FloatDPBounds(-0.25_x, 0.25_x, dp));
    ARIADNE_TESTING_PROVE(same(error, ball));
    const auto constant_two = M::constant(1u, FloatDPBounds(2, dp), sweeper);
    const auto constant_three = M::constant(1u, FloatDPBounds(3, dp), sweeper);
    ARIADNE_TESTING_PROVE(!same(constant_two, constant_three));
    auto uncertain = constant_two;
    uncertain.set_error(FloatDPError(0.25_x, dp));
    ARIADNE_TESTING_PROVE(!same(constant_two, uncertain));
    ARIADNE_TESTING_PROVE(definitely(constant_two < constant_three));
    ARIADNE_TESTING_PROVE(definitely(constant_three > constant_two));
    ARIADNE_TESTING_PROVE(definitely(constant_two < 3));
    ARIADNE_TESTING_PROVE(definitely(constant_two > 1));
    FloatDPError invalid_error(0u, dp);
    invalid_error.raw() = FloatDP(-1, dp);
    ARIADNE_TESTING_EXPECT_EXCEPTION(uncertain.set_error(invalid_error));
    ARIADNE_TESTING_EXPECT_EXCEPTION(uncertain._set_error(FloatDP(-1, dp)));
    uncertain._set_error(FloatDP(0.5_x, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(uncertain.error().raw(), FloatDP(0.5_x, dp));
    uncertain.set_sweeper(ThresholdSweeper<FloatDP>(dp, 0.125));
    ARIADNE_TESTING_EXPECT_EQUAL(uncertain.tolerance(), FloatDP(0.125_x, dp));
    uncertain.set_properties(ThresholdSweeper<FloatDP>(dp, 0.25));
    ARIADNE_TESTING_EXPECT_EQUAL(uncertain.tolerance(), FloatDP(0.25_x, dp));
    const FloatDP epsilon(cast_exact(std::numeric_limits<double>::epsilon()), dp);
    for (const auto& policy: {
             Sweeper<FloatDP>(GradedSweeper<FloatDP>(dp, 3u)),
             Sweeper<FloatDP>(GradedThresholdSweeper<FloatDP>(dp, 3u, FloatDP(0.25_x, dp))),
             Sweeper<FloatDP>(GradedPolicySweeper<FloatDP>(dp, 3u)),
             Sweeper<FloatDP>(GradedPolicySweeper<FloatDP>(dp, 3u, GradedSweepMode::Threshold, FloatDP(0.25_x, dp))),
             Sweeper<FloatDP>(GradedPolicySweeper<FloatDP>(dp, 3u, GradedSweepMode::ErrorBudget, FloatDP(0.25_x, dp))),
             Sweeper<FloatDP>(ErrorBudgetSweeper<FloatDP>(dp, 3u, FloatDP(0.25_x, dp))),
             Sweeper<FloatDP>(AffineSweeper<FloatDP>(dp))}) {
        uncertain.set_properties(policy);
        ARIADNE_TESTING_EXPECT_EQUAL(uncertain.tolerance(), epsilon);
    }
    uncertain.set_properties(ThresholdSweeper<FloatDP>(dp, 0.25));
    const auto scaling = M::scaling(1u, 0u, IntervalDomainType(2, 6), sweeper);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(compose(Unscaling(IntervalDomainType(2, 6)), scaling), point), point[0u]);
    const auto unscaled = compose(VectorUnscaling(BoxDomainType{
                                      {2, 6}
    }),
                                  Vector<M>{scaling});
    ARIADNE_TESTING_EXPECT_SAME(evaluate(unscaled[0u], point), point[0u]);
    ARIADNE_TESTING_EXPECT_EXCEPTION(compose(VectorUnscaling(BoxDomainType{
                                                 {2, 6},
                                                 {0, 2}
    }),
                                             Vector<M>{scaling}));
    using A = ApproximateTaylorModelDP;
    const auto approximate = A::constant(1u, FloatDPApproximation(2, dp), sweeper);
    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate < approximate);
    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate > approximate);
    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate < 1);
    ARIADNE_TESTING_EXPECT_EXCEPTION(approximate > 1);
}

// Model construction, simplification and the constant_two multiplication workspaces.
Void TestTaylorModelAdditional::test_taylor_model_lifecycle_and_accumulation() {
    using M = ValidatedTaylorModelDP;
    const Sweeper<FloatDP> swp = ThresholdSweeper<FloatDP>(dp, 1e-12);
    const auto x = M::coordinate(2u, 0u, swp);
    auto a = x.create_coordinate(1u), b = x.create_constant(3);
    ARIADNE_TESTING_EXPECT_EXCEPTION(x.create_coordinate(2u));
    a.swap(b);
    const Vector<FloatDPBounds> point({0.5_x, -0.25_x}, dp);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(a, point), FloatDPBounds(3, dp));
    ARIADNE_TESTING_EXPECT_SAME(evaluate(b, point), FloatDPBounds(-0.25_x, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(x.domain().dimension(), 2u);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(nul(x), point), FloatDPBounds(0, dp));
    auto small = x + FloatDPBounds(0.0001_dec, dp);
    small.sweep(ThresholdSweeper<FloatDP>(dp, 0.001));
    ARIADNE_TESTING_PROVE(decide(refines(point[0u], evaluate(small, point))));
    small.simplify(ThresholdSweeper<FloatDP>(dp, 0.001));
    std::ostringstream text;
    small.repr(text);
    ARIADNE_TESTING_PROVE(!text.str().empty());
    auto zeros = M::zeros(2u, 2u, swp);
    ARIADNE_TESTING_EXPECT_EQUAL(zeros.size(), 2u);
    ARIADNE_TESTING_EXPECT_EQUAL(zeros[0u].argument_size(), 2u);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(zeros[1u], point), FloatDPBounds(0, dp));
    // Exercise repeated-index compaction, with a surviving term after it.
    M repeated(2u, swp);
    repeated._append(MultiIndex{1, 0}, FloatDP(1, dp));
    repeated._append(MultiIndex{1, 0}, FloatDP(2, dp));
    repeated._append(MultiIndex{0, 0}, FloatDP(4, dp));
    repeated.unique();
    ARIADNE_TESTING_EXPECT_EQUAL(repeated.number_of_terms(), 2u);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(repeated, point), FloatDPBounds(5.5_x, dp));
    for (SizeType dimension: {2u, 14u}) {
        const auto u = M::coordinate(dimension, 0u, swp);
        const auto v = M::coordinate(dimension, dimension - 1u, swp);
        auto result = 3 + u;
        TaylorModelDetail::_ifma(result, 1 + u, 1 + v);
        Vector<FloatDPBounds> argument(dimension, FloatDPBounds(0, dp));
        argument[0u] = FloatDPBounds(0.5_x, dp);
        argument[dimension - 1u] = FloatDPBounds(-0.25_x, dp);
        ARIADNE_TESTING_EXPECT_SAME(evaluate(result, argument), FloatDPBounds(4.625_x, dp));
        // Reuse the workspace, including a previously occupied rank.
        auto product = (1 + u) * (1 + v);
        ARIADNE_TESTING_EXPECT_SAME(evaluate(product, argument), FloatDPBounds(1.125_x, dp));
    }
}

Void TestTaylorModelAdditional::test_taylor_model_absolute_value_and_refinement() {
    using M = ValidatedTaylorModelDP;
    using B = TaylorModel<ValidatedTag, FloatDPBounds>;
    const Sweeper<FloatDP> swp = ThresholdSweeper<FloatDP>(dp, 1e-12);
    const auto x = M::coordinate(1u, 0u, swp);
    const Vector<FloatDPBounds> point{FloatDPBounds(0.5_x, dp)};
    ARIADNE_TESTING_EXPECT_SAME(evaluate(abs(2 + x), point), FloatDPBounds(2.5_x, dp));
    ARIADNE_TESTING_EXPECT_SAME(evaluate(abs(-2 + x), point), FloatDPBounds(1.5_x, dp));
    for (const auto& model: {abs(x), max(x, -x), -min(x, -x)}) {
        for (ExactDouble value: {-0.75_x, 0.0_x, 0.5_x, 1.0_x}) {
            Vector<FloatDPBounds> argument{FloatDPBounds(value, dp)};
            ARIADNE_TESTING_PROVE(decide(refines(FloatDPBounds(abs(FloatDP(value, dp))), evaluate(model, argument))));
        }
    }
    const FloatDPBounds constant_two(2, dp);
    using O = AlgebraOperations<M>;
    ARIADNE_TESTING_EXPECT_SAME(evaluate(O::apply(Max(), x, constant_two), point), constant_two);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(O::apply(Max(), constant_two, x), point), constant_two);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(O::apply(Min(), x, constant_two), point), point[0u]);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(O::apply(Min(), constant_two, x), point), point[0u]);
    ARIADNE_TESTING_EXPECT_THROWS(IntersectionException, refinement(x, x + 4));
    auto uncertain_x = x;
    uncertain_x.set_error(1u);
    auto uncertain_constant = M::constant(1u, FloatDPBounds(0, dp), swp);
    uncertain_constant.set_error(1u);
    ARIADNE_TESTING_PROVE(consistent(refinement(uncertain_x, uncertain_constant), uncertain_x));
    ARIADNE_TESTING_PROVE(consistent(refinement(uncertain_constant, uncertain_x), uncertain_x));
    const auto bx = B::coordinate(1u, 0u, swp);
    auto bx_error = bx;
    bx_error.set_error(1u);
    ARIADNE_TESTING_EXPECT_THROWS(IntersectionException, refinement(bx, bx + 4));
    ARIADNE_TESTING_PROVE(consistent(refinement(bx_error, bx), bx));
    const auto three = M::coordinate(3u, 0u, swp);
    ARIADNE_TESTING_EXPECT_EQUAL(discard_variables(three, {0u, 2u}).argument_size(), 1u);
    ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(three, {2u, 0u}));
    ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(three, {0u, 3u}));
}

Void TestTaylorModelAdditional::test_approximate_taylor_model_contracts() {
    using M = ApproximateTaylorModelDP;
    using O = AlgebraOperations<M>;
    const Sweeper<FloatDP> swp = ThresholdSweeper<FloatDP>(dp, 1e-12);
    const auto x = M::coordinate(1u, 0u, swp);
    const auto y = x + FloatDPApproximation(2, dp);
    ARIADNE_TESTING_EXPECT_EQUAL(norm(y).raw(), FloatDP(3, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(y.radius().raw(), FloatDP(1, dp));
    ARIADNE_TESTING_PROVE(consistent(x, y));
    ARIADNE_TESTING_EXPECT_EXCEPTION(x.codomain());
    ARIADNE_TESTING_EXPECT_EXCEPTION(x.range());
    ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(x, y));
    ARIADNE_TESTING_EXPECT_THROWS(std::runtime_error, O::apply(Abs(), x));
    ARIADNE_TESTING_EXPECT_THROWS(std::runtime_error, O::apply(Max(), x, y));
    ARIADNE_TESTING_EXPECT_THROWS(std::runtime_error, O::apply(Min(), x, y));
    const FloatDPApproximation constant_two(2, dp);
    ARIADNE_TESTING_EXPECT_EXCEPTION(O::apply(Max(), x, constant_two));
    ARIADNE_TESTING_EXPECT_EXCEPTION(O::apply(Max(), constant_two, x));
    ARIADNE_TESTING_EXPECT_EXCEPTION(O::apply(Min(), x, constant_two));
    ARIADNE_TESTING_EXPECT_EXCEPTION(O::apply(Min(), constant_two, x));
    UnknownError<FloatDP> unknown;
    ARIADNE_TESTING_EXPECT_EQUAL(unknown.raw(), FloatDP(0, dp));
    PositiveFloatDPApproximation estimate = unknown;
    ARIADNE_TESTING_EXPECT_EQUAL(estimate.raw(), FloatDP(0, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(pm(unknown).raw(), FloatDP(0, dp));
    std::ostringstream text;
    text << mag(unknown);
    ARIADNE_TESTING_EXPECT_EQUAL(text.str(), "???");
    UnknownError<FloatMP> unknown_mp;
    ARIADNE_TESTING_EXPECT_EQUAL(unknown_mp.precision(), MultiplePrecision(64_bits));
}

Void TestTaylorModelAdditional::test_taylor_numeric_and_interval_models() {
    using B = ValidatedBoundsTaylorModelDP;
    using I = ValidatedIntervalTaylorModelDP;
    using A = ApproximateTaylorModelDP;
    const Sweeper<FloatDP> swp = ThresholdSweeper<FloatDP>(dp, 1e-12);
    const Vector<FloatDPBounds> point{FloatDPBounds(0.5_x, dp)};
    const auto bx = B::coordinate(1u, 0u, swp);
    ARIADNE_TESTING_EXPECT_SAME(evaluate((bx + 1) + (bx + 2), point), FloatDPBounds(4, dp));
    auto bproduct = (bx + 1) * (bx + 2);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(bproduct, point), FloatDPBounds(3.75_x, dp));
    auto bseed = bx + 1;
    TaylorModelDetail::_ifma(bseed, bx + 1, bx + 2);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(bseed, point), FloatDPBounds(5.25_x, dp));
    ARIADNE_TESTING_EXPECT_SAME(evaluate(antiderivative(bx, 0u), point), FloatDPBounds(0.125_x, dp));
    const auto ix = I::coordinate(1u, 0u, swp);
    ARIADNE_TESTING_PROVE(refines(FloatDPUpperInterval(0.125_x, dp), evaluate(antiderivative(ix, 0u), point)));
    ARIADNE_TESTING_PROVE(refines(FloatDPUpperInterval(-1.5_x, dp), evaluate(ix - FloatDP(2, dp), point)));
    ARIADNE_TESTING_EXPECT_THROWS(IntersectionException, refinement(ix, ix + 4));
    auto interval_refinement = refinement(ix, ix);
    ARIADNE_TESTING_PROVE(refines(ix, interval_refinement));
    const auto ax = A::coordinate(1u, 0u, swp);
    const Vector<FloatDPApproximation> approximate_point{FloatDPApproximation(0.5_x, dp)};
    ARIADNE_TESTING_EXPECT_EQUAL(evaluate((ax + 1) + (ax + 2), approximate_point).raw(), FloatDP(4, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(evaluate((ax + 1) - (ax + 2), approximate_point).raw(), FloatDP(-1, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(evaluate((ax + 1) * (ax + 2), approximate_point).raw(), FloatDP(3.75_x, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(evaluate(antiderivative(ax, 0u), approximate_point).raw(), FloatDP(0.125_x, dp));
    // Integer and power-of-two scaling preserve their numeric meanings.
    FloatDPBounds bounds(4, dp);
    bounds /= TwoExp(1);
    ARIADNE_TESTING_EXPECT_SAME(bounds, FloatDPBounds(2, dp));
    FloatDPApproximation approximate(4, dp);
    approximate /= TwoExp(1);
    ARIADNE_TESTING_EXPECT_EQUAL(approximate.raw(), FloatDP(2, dp));
    FloatDPUpperInterval interval(4, dp);
    interval /= Dyadic(2);
    ARIADNE_TESTING_PROVE(same(interval, FloatDPUpperInterval(2, dp)));
    FloatDPApproximateInterval approximate_interval(-1, 1, dp);
    ARIADNE_TESTING_PROVE(same(approximate_interval * FloatDPUpperInterval(2, dp), FloatDPApproximateInterval(-2, 2, dp)));
    const auto local = TaylorModelDetail::convert_interval(approximate_interval, dp);
    ARIADNE_TESTING_PROVE(same(local, approximate_interval));
    const MultiplePrecision mp(128_bits);
    const auto converted = TaylorModelDetail::convert_interval(FloatMPApproximateInterval(-1, 1, mp), dp);
    ARIADNE_TESTING_PROVE(same(converted, approximate_interval));
}

Void TestTaylorModelAdditional::test_taylor_model_common_function_refinement() {
    const auto check = [this]<class M>(const typename M::PropertiesType& sweeper) {
        using B = typename M::ValidatedNumericType;
        using X = typename M::NumericType;
        using Raw = typename M::RawFloatType;
        const auto pr = sweeper.precision();
        const auto s = M::coordinate(1u, 0u, sweeper);
        const auto exact = s * s * s - s;
        auto wide = s.create_zero();
        wide.set_error(typename M::ErrorType(Raw(0.5_x, pr)));
        // |s^3-s| <= 2/(3*sqrt(3)) < 1/2 on the whole unit interval.
        // The coefficientwise legacy algorithm incorrectly rejected it.
        for (const auto& combined: {refinement(exact, wide), refinement(wide, exact)}) {
            ARIADNE_TESTING_EXPECT_EQUAL(combined.precision(), pr);
            for (ExactDouble sample: {-1.0_x, -0.5_x, 0.0_x, 0.5_x, 1.0_x}) {
                const Vector<B> point{B(sample, pr)};
                const B reference = B(sample, pr) * B(sample, pr) * B(sample, pr) - B(sample, pr);
                const B actual(cast_singleton(evaluate(combined, point)));
                ARIADNE_TESTING_PROVE(refines(reference, actual));
            }
        }

        // Parallel nonconstant models require a shifted, narrower remainder.
        auto band = s;
        auto shifted = s + X(1.5_x, pr);
        band.set_error(1u);
        shifted.set_error(1u);
        for (const auto& combined: {refinement(band, shifted), refinement(shifted, band)}) {
            for (ExactDouble sample: {-1.0_x, 0.0_x, 1.0_x}) {
                const Vector<B> point{B(sample, pr)};
                const B reference = B(sample, pr) + B(0.5_x, 1.0_x, pr);
                const B actual(cast_singleton(evaluate(combined, point)));
                ARIADNE_TESTING_PROVE(same(reference, actual));
            }
        }

        // Intersect constant enclosures [1,3] and [2,4] exactly at native precision.
        auto first = s.create_constant(X(2u, pr));
        auto second = s.create_constant(X(3u, pr));
        first.set_error(1u);
        second.set_error(1u);
        const Vector<B> point{B(0u, pr)};
        const B intersection(cast_singleton(evaluate(refinement(first, second), point)));
        ARIADNE_TESTING_PROVE(same(intersection, B(2u, 3u, pr)));
        ARIADNE_TESTING_EXPECT_THROWS(IntersectionException, refinement(first, second + X(4u, pr)));
    };
    const Sweeper<FloatDP> dp_sweeper = TrivialSweeper<FloatDP>(dp);
    const Sweeper<FloatMP> mp_sweeper = TrivialSweeper<FloatMP>(MultiplePrecision(128u));
    check.template operator()<ValidatedTaylorModelDP>(dp_sweeper);
    check.template operator()<ValidatedBoundsTaylorModelDP>(dp_sweeper);
    check.template operator()<ValidatedIntervalTaylorModelDP>(dp_sweeper);
    check.template operator()<ValidatedTaylorModelMP>(mp_sweeper);
    check.template operator()<ValidatedBoundsTaylorModelMP>(mp_sweeper);
    check.template operator()<ValidatedIntervalTaylorModelMP>(mp_sweeper);
}

Void TestTaylorModelAdditional::test_taylor_model_inconsistency_with_coefficient_uncertainty() {
    const auto check = [this]<class M>(const typename M::PropertiesType& sweeper) {
        using C = typename M::CoefficientType;
        const auto pr = sweeper.precision();
        const auto coordinate = M::coordinate(1u, 0u, sweeper);
        auto first = coordinate;
        auto second = coordinate;
        if constexpr (Same<C, typename M::RawFloatType>) {
            first.set_value(C(2u, pr));
            first.set_error(2u);
        } else {
            first.set_value(C(0u, 4u, pr));
        }
        // Both models can represent s. Their origin enclosures touch at 0.
        ARIADNE_TESTING_PROVE(!inconsistent(first, second));
        ARIADNE_TESTING_PROVE(!inconsistent(second, first));
        second.set_value(C(5u, pr));
        ARIADNE_TESTING_PROVE(inconsistent(first, second));
        ARIADNE_TESTING_PROVE(inconsistent(second, first));
        second.set_error(1u);
        // The remainder makes the origin enclosures touch at 4.
        ARIADNE_TESTING_PROVE(!inconsistent(first, second));
        ARIADNE_TESTING_PROVE(!inconsistent(second, first));
    };
    const Sweeper<FloatDP> dp_sweeper = TrivialSweeper<FloatDP>(dp);
    const Sweeper<FloatMP> mp_sweeper = TrivialSweeper<FloatMP>(MultiplePrecision(128u));
    check.template operator()<ValidatedTaylorModelDP>(dp_sweeper);
    check.template operator()<ValidatedBoundsTaylorModelDP>(dp_sweeper);
    check.template operator()<ValidatedIntervalTaylorModelDP>(dp_sweeper);
    check.template operator()<ValidatedTaylorModelMP>(mp_sweeper);
    check.template operator()<ValidatedBoundsTaylorModelMP>(mp_sweeper);
    check.template operator()<ValidatedIntervalTaylorModelMP>(mp_sweeper);
}

Void TestTaylorModelAdditional::test_taylor_model_signed_integer_power() {
    const auto check = [this]<class M>(const typename M::PropertiesType& sweeper) {
        using X = typename M::NumericType;
        using B = FloatBounds<typename M::PrecisionType>;
        const auto pr = sweeper.precision();
        const auto unit = M::coordinate(1u, 0u, sweeper);
        const auto positive = 4 + 2 * unit;
        // The base is enclosed in [2,6], whereas squaring gives the
        // polynomial 16 + 16*s + 4*s^2 with norm radius 20.
        for (const auto& model: {positive, -positive}) {
            const auto inverse_squared = pow(model, Int(-2));
            ARIADNE_TESTING_EXPECT_EQUAL(inverse_squared.precision(), pr);
            const Vector<X> centre{X(0, pr)};
            const Vector<X> left{X(-1, pr)};
            ARIADNE_TESTING_PROVE(refines(B(0.0625_x, pr), cast_singleton(evaluate(inverse_squared, centre))));
            ARIADNE_TESTING_PROVE(refines(B(0.25_x, pr), cast_singleton(evaluate(inverse_squared, left))));
        }
        // A genuine pole must still be rejected.
        ARIADNE_TESTING_EXPECT_THROWS(DivideByZeroException, pow(unit, Int(-2)));
    };
    const Sweeper<FloatDP> dp_sweeper = TrivialSweeper<FloatDP>(dp);
    const Sweeper<FloatMP> mp_sweeper = TrivialSweeper<FloatMP>(MultiplePrecision(128u));
    check.template operator()<ValidatedTaylorModelDP>(dp_sweeper);
    check.template operator()<ValidatedBoundsTaylorModelDP>(dp_sweeper);
    check.template operator()<ValidatedIntervalTaylorModelDP>(dp_sweeper);
    check.template operator()<ValidatedTaylorModelMP>(mp_sweeper);
    check.template operator()<ValidatedBoundsTaylorModelMP>(mp_sweeper);
    check.template operator()<ValidatedIntervalTaylorModelMP>(mp_sweeper);
}

Void TestTaylorModelAdditional::test_taylor_model_remaining_contracts() {
    using M = ValidatedTaylorModelDP;
    const Sweeper<FloatDP> swp = ThresholdSweeper<FloatDP>(dp, 1e-12);
    const auto x = M::coordinate(1u, 0u, swp), xy = M::coordinate(2u, 0u, swp);
    ARIADNE_TESTING_EXPECT_EXCEPTION(x * xy);
    ARIADNE_TESTING_EXPECT_EXCEPTION(refines(x, xy));
    ARIADNE_TESTING_EXPECT_EXCEPTION(consistent(x, xy));
    ARIADNE_TESTING_EXPECT_EXCEPTION(inconsistent(x, xy));
    auto copy = x;
    ARIADNE_TESTING_EXPECT_EXCEPTION(copy.antidifferentiate(1u));
    ARIADNE_TESTING_EXPECT_EXCEPTION(copy.differentiate(1u));
    ARIADNE_TESTING_EXPECT_EXCEPTION(copy.unscale(IntervalDomainType(1, -1)));
    FloatDPError invalid(0u, dp);
    invalid.raw() = FloatDP(-1, dp);
    ARIADNE_TESTING_EXPECT_EXCEPTION(copy.create_ball(invalid));
    const Vector<FloatDPBounds> point{FloatDPBounds(0.5_x, dp)};
    // The exponential enclosure can overestimate a wide one-sided range;
    // tanh must still return a valid enclosure without dividing by zero.
    const auto coarse = M::coordinate(1u, 0u, ThresholdSweeper<FloatDP>(dp, 0.1));
    for (const auto& model: {tanh(2 + 2 * coarse), tanh(-2 + 2 * coarse)}) {
        ARIADNE_TESTING_EXPECT_EQUAL(model.error().raw(), FloatDP(1, dp));
        ARIADNE_TESTING_PROVE(refines(model.range(), FloatDPUpperInterval(-1, 1, dp)));
    }
    const auto two_variables = M::coordinate(2u, 1u, swp);
    ARIADNE_TESTING_EXPECT_SAME(evaluate(partial_evaluate(two_variables, 1u, FloatDPBounds(0.25_x, dp)), point), FloatDPBounds(0.25_x, dp));
}

Void TestTaylorModelAdditional::test_taylor_dense_seed_and_empty_discard() {
    using M = ValidatedTaylorModelDP;
    const Sweeper<FloatDP> swp = ThresholdSweeper<FloatDP>(dp, 1e-12);
    const auto x = M::coordinate(1u, 0u, swp);
    M seed(1u, swp);
    seed._append(MultiIndex{1}, FloatDP(1, dp));
    seed._append(MultiIndex{1}, FloatDP(2, dp));
    seed._append(MultiIndex{0}, FloatDP(4, dp));
    TaylorModelDetail::_ifma(seed, x, M::constant(1u, FloatDPBounds(1, dp), swp));
    ARIADNE_TESTING_EXPECT_SAME(evaluate(seed, Vector<FloatDPBounds>{FloatDPBounds(0.5_x, dp)}), FloatDPBounds(6, dp));
    // Exercise the dense and sparse workspace paths with the same exact product.
    for (const SizeType dimension: {SizeType(1u), SizeType(24u)}) {
        const auto coordinate = M::coordinate(dimension, 0u, swp);
        M actual = coordinate;
        TaylorModelDetail::_ifma(actual, coordinate, coordinate);
        Vector<FloatDPBounds> point(dimension, FloatDPBounds(0.5_x, dp));
        ARIADNE_TESTING_EXPECT_SAME(evaluate(actual, point), FloatDPBounds(0.75_x, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(actual.error().raw(), FloatDP(0, dp));
    }

    ARIADNE_TESTING_PROVE(same(discard_variables(x, {}), x));
    ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(x, 1u, FloatDPBounds(0, dp)));
    const auto first = M::coordinate(2u, 0u, swp);
    const auto partial = partial_evaluate(first, 0u, FloatDPBounds(0.25_x, dp));
    ARIADNE_TESTING_EXPECT_SAME(evaluate(partial, Vector<FloatDPBounds>{FloatDPBounds(0.5_x, dp)}), FloatDPBounds(0.25_x, dp));
    const auto approximate = ApproximateTaylorModelDP::coordinate(1u, 0u, swp);
    const auto approximate_tanh = tanh(approximate);
    for (const auto point_value: {-1.0_x, -0.75_x, -0.5_x, 0.5_x, 0.75_x, 1.0_x}) {
        const FloatDPApproximation input(point_value, dp);
        const Vector<FloatDPApproximation> sample(1u, input);
        const auto evaluated = evaluate(approximate_tanh, sample);
        ARIADNE_TESTING_PROVE(std::abs(evaluated.raw().get_d() - std::tanh(input.raw().get_d())) < 1e-9);
    }
}

// Compare the cached two-pass product with a direct, uncached
// one-variable convolution, using the corrected directed operations and
// the same pair order. The reference does not use the dense workspace.
template<class F>
Void TestTaylorModel<F>::test_dense_roundoff_cache() {
    using M = ValidatedTaylorModel<F>;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const auto compare = [&](const M& lhs, const M& rhs, const M& initial) {
        std::vector<F> coefficients(7u, F(0, pr));
        std::vector<unsigned char> occupied(7u, 0u);
        for (auto iter = initial.begin(); iter != initial.end(); ++iter) {
            const SizeType degree = iter->index().degree();
            coefficients[degree] = iter->coefficient();
            occupied[degree] = 1u;
        }
        Error<F> roundoff = nul(initial.error());
        for (auto liter = lhs.begin(); liter != lhs.end(); ++liter) {
            const F lv = liter->coefficient();
            for (auto riter = rhs.begin(); riter != rhs.end(); ++riter) {
                const F rv = riter->coefficient();
                const SizeType degree = liter->index().degree() + riter->index().degree();
                const F prior = coefficients[degree];
                const Bool collision = occupied[degree] != 0u;
                RoundingSession<F> rounding;
                rounding.set(near);
                if (collision) {
                    coefficients[degree] = fma(rounded, lv, rv, prior);
                } else {
                    coefficients[degree] = mul(rounded, lv, rv);
                    occupied[degree] = 1u;
                }
                rounding.set(up);
                const F upper = collision
                                  ? fma(rounded, lv, rv, prior)
                                  : mul(rounded, lv, rv);
                const F negative_lower = collision
                                           ? fma(rounded, lv, -rv, -prior)
                                           : mul(rounded, -lv, rv);
                roundoff.raw() = add(rounded, roundoff.raw(),
                                     hlf(add(rounded, negative_lower, upper)));
            }
        }
        M expected(1u, exact_sweeper);
        for (SizeType i = coefficients.size(); i != 0u; --i) {
            if (occupied[i - 1u] != 0u) {
                expected._append(MultiIndex{static_cast<DegreeType>(i - 1u)},
                                 coefficients[i - 1u]);
            }
        }
        expected.error() = initial.error() + roundoff;
        expected.sweep();
        Error<F> lhs_norm = nul(initial.error());
        Error<F> rhs_norm = nul(initial.error());
        for (auto iter = lhs.begin(); iter != lhs.end(); ++iter) {
            lhs_norm += mag(iter->coefficient());
        }
        for (auto iter = rhs.begin(); iter != rhs.end(); ++iter) {
            rhs_norm += mag(iter->coefficient());
        }
        expected.error() += lhs.error() * rhs.error();
        expected.error() += lhs_norm * rhs.error() + rhs_norm * lhs.error();

        M actual = initial;
        TaylorModelDetail::_ifma(actual, lhs, rhs);
        ARIADNE_TESTING_PROVE(same(actual, expected));
        ARIADNE_TESTING_EXPECT_EQUAL(actual.error().raw(), expected.error().raw());
        return actual;
    };

    // Mixed signs, several collisions (including seeded terms), and
    // large exponent disparities that force rounding also at MP128.
    M lhs(1u, exact_sweeper);
    lhs._append(MultiIndex{3}, F(-3, pr));
    lhs._append(MultiIndex{1}, F(5, pr));
    lhs._append(MultiIndex{0}, F(Ariadne::exp2(-150), pr));
    M rhs(1u, exact_sweeper);
    rhs._append(MultiIndex{2}, F(7, pr));
    rhs._append(MultiIndex{1}, F(-2, pr));
    rhs._append(MultiIndex{0}, F(3, pr));
    M initial(1u, exact_sweeper);
    initial._append(MultiIndex{2}, F(-1, pr));
    initial._append(MultiIndex{0}, F(2, pr));
    const M zero(1u, exact_sweeper);
    compare(lhs, rhs, initial);
    compare(rhs, lhs, zero);
    compare(zero, rhs, initial);
    compare(lhs, zero, initial);

    // Check both sides of the four-pair crossover, with both operand
    // orders, a nonzero seed, and a genuinely inexact collision.
    M single(1u, exact_sweeper);
    single._append(MultiIndex{1}, F(3, pr));
    M four(1u, exact_sweeper);
    four._append(MultiIndex{4}, F(-2, pr));
    four._append(MultiIndex{3}, F(7, pr));
    four._append(MultiIndex{1}, F(Ariadne::exp2(-150), pr));
    four._append(MultiIndex{0}, F(-5, pr));
    M five(1u, exact_sweeper);
    five._append(MultiIndex{4}, F(-2, pr));
    five._append(MultiIndex{3}, F(7, pr));
    five._append(MultiIndex{2}, F(1, pr));
    five._append(MultiIndex{1}, F(Ariadne::exp2(-150), pr));
    five._append(MultiIndex{0}, F(-5, pr));
    compare(single, four, initial);
    compare(four, single, initial);
    compare(single, five, initial);
    compare(five, single, initial);
    lhs.set_error(1u);
    rhs.set_error(1u);
    initial.set_error(1u);
    compare(lhs, rhs, initial);

    // Independent exact cancellation check.
    const auto coordinate = M::coordinate(1u, 0u, exact_sweeper);
    const auto cancellation = compare(1 + coordinate, 1 - coordinate,
                                      coordinate * coordinate - 1);
    ARIADNE_TESTING_EXPECT_EQUAL(cancellation.error().raw(), F(0, pr));
    ARIADNE_TESTING_EXPECT_SAME(evaluate(cancellation, Vector<Bounds<F>>{Bounds<F>(0.5_x, pr)}),
                                Bounds<F>(0, pr));

    if constexpr (Same<F, FloatDP>) {
        // Compare both implementations near the subnormal and
        // large finite boundaries; the exact oracle is a separate test.
        M tiny(1u, exact_sweeper);
        tiny._append(MultiIndex{1}, F(Ariadne::exp2(-1074), pr));
        M half(1u, exact_sweeper);
        half._append(MultiIndex{0}, F(0.5_x, pr));
        compare(tiny, half, zero);
        M huge(1u, exact_sweeper);
        huge._append(MultiIndex{1}, F(Ariadne::exp2(1022), pr));
        M factor(1u, exact_sweeper);
        factor._append(MultiIndex{0}, F(1.5_x, pr));
        compare(huge, factor, zero);
    }
}

// This test has an independent exact oracle. In particular it must fail
// for the historical staged multiply-add with its half-width bound.
template<class F>
Void TestTaylorModel<F>::test_exact_coefficient_roundoff() {
    using M = ValidatedTaylorModel<F>;
    using namespace TaylorModelDetail;
    const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
    const Int bits = Same<F, FloatDP> ? 53 : 128;
    const Dyadic eps(Ariadne::exp2(1 - bits));
    const F a(Dyadic(1) + eps, pr);
    const F b(Dyadic(1) + Dyadic(4) * eps, pr);
    const F one(1, pr);
    const auto encloses = [&](const F& centre, const Error<F>& error, const Dyadic& exact) {
        ARIADNE_TESTING_PROVE(abs(exact - Dyadic(centre)) <= Dyadic(error.raw()));
    };

    // Demonstrate failure of the old rule using the actual raw arithmetic.
    {
        RoundingSession<F> rounding;
        rounding.set(near);
        const F staged = add(rounded, mul(rounded, a, b), one);
        rounding.set(up);
        const F upper = add(rounded, mul(rounded, a, b), one);
        const F negative_lower = add(rounded, mul(rounded, a, -b), -one);
        const F old_error = hlf(add(rounded, negative_lower, upper));
        const Dyadic exact = Dyadic(a) * Dyadic(b) + Dyadic(one);
        ARIADNE_TESTING_PROVE(abs(exact - Dyadic(staged)) > Dyadic(old_error));
    }

    // Exact point and interval references, including signs and cancellation.
    for (const F& x: {a, -a}) {
        for (const F& y: {b, -b}) {
            for (const F& z: {one, -one}) {
                Error<F> error(F(0, pr));
                const F centre = fma_err(x, y, z, error);
                encloses(centre, error, Dyadic(x) * Dyadic(y) + Dyadic(z));
                Error<F> singleton_error(F(0, pr));
                const F singleton = fma_err(Bounds<F>(y), x, z, singleton_error);
                encloses(singleton, singleton_error, Dyadic(x) * Dyadic(y) + Dyadic(z));
            }
        }
        const F lo(1, pr);
        const F hi(Dyadic(1) + eps, pr);
        const Bounds<F> interval(lo, hi);
        Error<F> sum_error(F(0, pr));
        const F sum = add_err(x, interval, sum_error);
        encloses(sum, sum_error, Dyadic(x) + Dyadic(lo));
        encloses(sum, sum_error, Dyadic(x) + Dyadic(hi));
        Error<F> product_error(F(0, pr));
        const F product = mul_err(x, interval, product_error);
        encloses(product, product_error, Dyadic(x) * Dyadic(lo));
        encloses(product, product_error, Dyadic(x) * Dyadic(hi));
        Error<F> fma_error(F(0, pr));
        const F fused = fma_err(interval, x, one, fma_error);
        encloses(fused, fma_error, Dyadic(x) * Dyadic(lo) + Dyadic(one));
        encloses(fused, fma_error, Dyadic(x) * Dyadic(hi) + Dyadic(one));
    }

    // Independently check the coefficient-residual l1 norm after full
    // aggregation. Exact auxiliary terms force the cached path without
    // giving the faulty constant-coefficient bound any extra slack.
    for (SizeType terms: {SizeType(1), SizeType(5)}) {
        M lhs(1u, exact_sweeper);
        lhs._append(MultiIndex{0}, a);
        M rhs(1u, exact_sweeper);
        for (SizeType degree = terms; degree > 1u; --degree) {
            rhs._append(MultiIndex{static_cast<DegreeType>(degree - 1u)}, one);
        }
        rhs._append(MultiIndex{0}, b);
        M seed(1u, exact_sweeper);
        seed._append(MultiIndex{0}, one);
        std::vector<Dyadic> residual(terms, Dyadic(a));
        residual[0] = Dyadic(a) * Dyadic(b) + Dyadic(one);
        _ifma(seed, lhs, rhs);
        for (auto iter = seed.begin(); iter != seed.end(); ++iter) {
            const SizeType degree = iter->index().degree();
            residual[degree] = residual[degree] - Dyadic(F(iter->coefficient()));
        }
        Dyadic norm(0);
        for (const Dyadic& value: residual) {
            norm = norm + abs(value);
        }
        ARIADNE_TESTING_PROVE(norm <= Dyadic(seed.error().raw()));
    }

    // Sparse fallback uses separate correctly bounded multiply/add steps.
    {
        const SizeType dimension = 21u;
        const MultiIndex index = MultiIndex::unit(dimension, 0u);
        M lhs(dimension, exact_sweeper);
        lhs._append(index, a);
        M rhs(dimension, exact_sweeper);
        rhs._append(MultiIndex::zero(dimension), b);
        M seed(dimension, exact_sweeper);
        seed._append(index, one);
        _ifma(seed, lhs, rhs);
        ARIADNE_TESTING_EXPECT_EQUAL(seed.number_of_terms(), 1u);
        encloses(F(seed.begin()->coefficient()), seed.error(), Dyadic(a) * Dyadic(b) + Dyadic(one));
    }

    if constexpr (Same<F, FloatDP>) {
        const F tiny(Ariadne::exp2(-1074), pr);
        const F half(0.5_x, pr);
        Error<F> error(F(0, pr));
        const F centre = mul_err(tiny, half, error);
        encloses(centre, error, Dyadic(tiny) * Dyadic(half));
        Error<F> fused_error(F(0, pr));
        const F fused = fma_err(tiny, half, tiny, fused_error);
        encloses(fused, fused_error, Dyadic(tiny) * Dyadic(half) + Dyadic(tiny));
        const F huge(Ariadne::exp2(1023), pr);
        const F two_value(2, pr);
        Error<F> overflow_error(F(0, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION(mul_err(huge, two_value, overflow_error));
        // Fusing avoids premature overflow in a representable cancellation.
        Error<F> cancellation_error(F(0, pr));
        const F cancellation = fma_err(huge, two_value, -huge, cancellation_error);
        encloses(cancellation, cancellation_error, Dyadic(huge));
        // A failed cached product must not poison its thread-local workspace.
        M lhs(1u, exact_sweeper);
        lhs._append(MultiIndex{0}, huge);
        M rhs(1u, exact_sweeper);
        for (SizeType degree = 5u; degree > 0u; --degree) {
            rhs._append(MultiIndex{static_cast<DegreeType>(degree - 1u)}, two_value);
        }
        M seed(1u, exact_sweeper);
        ARIADNE_TESTING_EXPECT_EXCEPTION(_ifma(seed, lhs, rhs));
        M safe(1u, exact_sweeper);
        safe._append(MultiIndex{0}, one);
        _ifma(seed, safe, rhs);
        ARIADNE_TESTING_EXPECT_EQUAL(seed.number_of_terms(), 5u);
        ARIADNE_TESTING_EXPECT_EQUAL(seed.error().raw(), F(0, pr));
        for (auto iter = seed.begin(); iter != seed.end(); ++iter) {
            ARIADNE_TESTING_EXPECT_EQUAL(F(iter->coefficient()), two_value);
        }
    }
}

// Independent exact coefficient-residual oracle, not the production degree
// histogram. The univariate and bivariate cases exercise omitted seed terms,
// cancellations, nonzero input errors, retained roundoff and late sweeping.
template<class F>
Void TestTaylorModel<F>::test_early_degree_cutoff() {
    if constexpr (Same<F, FloatDP>) {
        using M = ValidatedTaylorModel<F>;
        const Sweeper<F> exact_sweeper = TrivialSweeper<F>(pr);
        const Sweeper<F> graded = GradedSweeper<F>(pr, 2u);
        const auto check = [&](const M& left, const M& right, const M& initial, SizeType cutoff) {
            M actual = initial;
            TaylorModelDetail::_ifma(actual, left, right);
            // Exact exponent tuples, independent of production radix,
            // workspace dispatch, cutoff histograms and rounding.
            using Exponents = std::vector<SizeType>;
            std::map<Exponents, Dyadic> residual;
            const auto index = [&](const auto& a) {
                Exponents result(initial.argument_size());
                for (SizeType k = 0u; k != result.size(); ++k) {
                    result[k] = static_cast<SizeType>(a[k]);
                }
                return result;
            };
            const auto accumulate_exact = [&](const Exponents& a, const Dyadic& c) {
                residual.try_emplace(a, Dyadic(0)).first->second += c;
            };
            Dyadic lhs_norm(0), rhs_norm(0);
            for (auto i = initial.begin(); i != initial.end(); ++i) {
                accumulate_exact(index(i->index()), Dyadic(F(i->coefficient())));
            }
            for (auto i = left.begin(); i != left.end(); ++i) {
                const Dyadic a(F(i->coefficient()));
                lhs_norm += abs(a);
                for (auto j = right.begin(); j != right.end(); ++j) {
                    auto powers = index(i->index());
                    const auto other = index(j->index());
                    for (SizeType k = 0u; k != powers.size(); ++k) {
                        powers[k] += other[k];
                    }
                    accumulate_exact(powers, a * Dyadic(F(j->coefficient())));
                }
            }
            for (auto j = right.begin(); j != right.end(); ++j) {
                rhs_norm += abs(Dyadic(F(j->coefficient())));
            }
            for (auto i = actual.begin(); i != actual.end(); ++i) {
                ARIADNE_TESTING_PROVE(i->index().degree() <= cutoff);
                accumulate_exact(index(i->index()), -Dyadic(F(i->coefficient())));
            }
            const Dyadic xe(left.error().raw()), ye(right.error().raw());
            Dyadic required = Dyadic(initial.error().raw()) + xe * ye + lhs_norm * ye + rhs_norm * xe;
            for (const auto& entry: residual) {
                required += abs(entry.second);
            }
            ARIADNE_TESTING_PROVE(required <= Dyadic(actual.error().raw()));
            return actual;
        };

        M lhs(1u, exact_sweeper);
        lhs._append(MultiIndex{2}, F(1, pr));
        lhs._append(MultiIndex{1}, F(1, pr));
        lhs.error() = Error<F>(F(0.0625_x, pr));
        M rhs(1u, exact_sweeper);
        rhs._append(MultiIndex{2}, F(-1, pr));
        rhs._append(MultiIndex{1}, F(1, pr));
        rhs._append(MultiIndex{0}, F(1, pr));
        rhs.error() = Error<F>(F(0.03125_x, pr));
        M seed(1u, graded);
        seed._append(MultiIndex{4}, F(1, pr));
        seed.error() = Error<F>(F(0.125_x, pr));
        // Exact full tail cancels. The early absolute bound deliberately
        // charges four units, plus the seed and input-remainder terms.
        const M exact = check(lhs, rhs, seed, 2u);
        ARIADNE_TESTING_EXPECT_EQUAL((exact[{1}]), F(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL((exact[{2}]), F(2, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(exact.error().raw(), F(4.376953125_x, pr));

        M rounded_lhs(1u, exact_sweeper);
        const Dyadic eps(Ariadne::exp2(-52));
        rounded_lhs._append(MultiIndex{2}, F(Dyadic(1) + eps, pr));
        rounded_lhs._append(MultiIndex{1}, F(Dyadic(1) + Dyadic(4) * eps, pr));
        rounded_lhs.error() = lhs.error();
        check(rounded_lhs, rhs, seed, 2u);

        // A non-graded sweeper must keep the high-degree coefficient.
        const M no_cutoff = check(lhs, rhs, M(1u, exact_sweeper), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL((no_cutoff[{4}]), F(-1, pr));

        // (v^2+u+1)(v-u^2+1)+u^3+(17/16)u^2.
        // The u^3 terms cancel; the u^2 terms leave 1/16. The exact
        // pre-aggregation discarded-pair mass at degree two is 4.
        M left(2u, exact_sweeper);
        left._append(MultiIndex{0, 2}, F(1, pr));
        left._append(MultiIndex{1, 0}, F(1, pr));
        left._append(MultiIndex{0, 0}, F(1, pr));
        M right(2u, exact_sweeper);
        right._append(MultiIndex{0, 1}, F(1, pr));
        right._append(MultiIndex{2, 0}, F(-1, pr));
        right._append(MultiIndex{0, 0}, F(1, pr));
        const auto seeded = [&](const Sweeper<F>& sweeper) {
            M result(2u, sweeper);
            result._append(MultiIndex{3, 0}, F(1, pr));
            result._append(MultiIndex{2, 0}, F(1.0625_x, pr));
            return result;
        };
        const M multivariate = check(left, right, seeded(graded), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL((multivariate[{2, 0}]), F(0.0625_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL((multivariate[{1, 1}]), F(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(multivariate.error().raw(), F(4, pr));

        // Magnitude sweeping must take place AFTER retained collisions.
        const Sweeper<F> threshold = GradedThresholdSweeper<F>(pr, 2u, F(0.125_x, pr));
        const M thresholded = check(left, right, seeded(threshold), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL((thresholded[{2, 0}]), F(0, pr));
        ARIADNE_TESTING_EXPECT_EQUAL((thresholded[{1, 1}]), F(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(thresholded.error().raw(), F(4.0625_x, pr));

        const Sweeper<F> affine = AffineSweeper<F>(pr);
        const M linear = check(left, right, seeded(affine), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL((linear[{0, 0}]), F(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL((linear[{1, 0}]), F(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL((linear[{0, 1}]), F(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(linear.error().raw(), F(8.0625_x, pr));

        // CVDP-shaped five-variable product: full degree 16 needs
        // 17^5 slots (>2^20), but the retained degree-two space is 3^5.
        // High exponents on the last axis cannot be ranked with radix 3.
        // The w^16 and u^3 terms cancel against the seed; the absolute
        // early tail nevertheless charges all ten omitted pairs and
        // both omitted seed terms. This distinguishes the new path
        // from the old full sparse convolution.
        M high_left(5u, exact_sweeper);
        high_left._append(MultiIndex{0, 0, 0, 0, 8}, F(1, pr));
        high_left._append(MultiIndex{0, 0, 0, 2, 0}, F(1, pr));
        high_left._append(MultiIndex{1, 0, 0, 0, 0}, F(1, pr));
        high_left._append(MultiIndex{0, 0, 0, 0, 0}, F(1, pr));
        M high_right(5u, exact_sweeper);
        high_right._append(MultiIndex{0, 0, 0, 0, 8}, F(-1, pr));
        high_right._append(MultiIndex{0, 0, 0, 1, 0}, F(1, pr));
        high_right._append(MultiIndex{2, 0, 0, 0, 0}, F(-1, pr));
        high_right._append(MultiIndex{0, 0, 0, 0, 0}, F(1, pr));
        const auto high_seed = [&](const Sweeper<F>& sweeper) {
            M result(5u, sweeper);
            result._append(MultiIndex{0, 0, 0, 0, 16}, F(1, pr));
            result._append(MultiIndex{3, 0, 0, 0, 0}, F(1, pr));
            result._append(MultiIndex{2, 0, 0, 0, 0}, F(1.0625_x, pr));
            return result;
        };
        const M compact = check(high_left, high_right, high_seed(graded), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL((compact[{2, 0, 0, 0, 0}]), F(0.0625_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL((compact[{1, 0, 0, 1, 0}]), F(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL((compact[{0, 0, 0, 2, 0}]), F(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(compact.error().raw(), F(12, pr));
        const M compact_threshold = check(high_left, high_right, high_seed(threshold), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL((compact_threshold[{2, 0, 0, 0, 0}]), F(0, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(compact_threshold.error().raw(), F(12.0625_x, pr));

        // Preserve the full operand norms in the input-remainder terms,
        // including coefficients on indices omitted by the compact rank.
        high_left.error() = lhs.error();
        high_right.error() = rhs.error();
        M uncertain_seed = high_seed(graded);
        uncertain_seed.error() = seed.error();
        const M uncertain = check(high_left, high_right, uncertain_seed, 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(uncertain.error().raw(), F(12.501953125_x, pr));

        // Inexact retained multiplication and collision, with all five
        // axes present in the input. Verify the exact residual, not an
        // equivalence to the full sparse implementation.
        M inexact_left(5u, exact_sweeper);
        inexact_left._append(MultiIndex{0, 0, 0, 0, 8}, F(1, pr));
        inexact_left._append(MultiIndex{0, 0, 1, 0, 0}, F(Dyadic(1) + eps, pr));
        inexact_left._append(MultiIndex{0, 1, 0, 0, 0}, F(-1, pr));
        inexact_left._append(MultiIndex{1, 0, 0, 0, 0}, F(1, pr));
        M inexact_right(5u, exact_sweeper);
        inexact_right._append(MultiIndex{0, 0, 0, 0, 8}, F(-1, pr));
        inexact_right._append(MultiIndex{0, 0, 0, 1, 0}, F(1, pr));
        inexact_right._append(MultiIndex{0, 0, 1, 0, 0}, F(Dyadic(1) + Dyadic(4) * eps, pr));
        inexact_right._append(MultiIndex{2, 0, 0, 0, 0}, F(-1, pr));
        inexact_right._append(MultiIndex{0, 0, 0, 0, 0}, F(1, pr));
        check(inexact_left, inexact_right, high_seed(graded), 2u);
        check(inexact_right, inexact_left, high_seed(graded), 2u);

        // A degree-zero workspace has radix one. No nonconstant
        // operand index may enter its single accumulator slot.
        const Sweeper<F> constant = GradedSweeper<F>(pr, 0u);
        const M constant_product = check(high_left, high_right, high_seed(constant), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL((constant_product[{0, 0, 0, 0, 0}]), F(1, pr));
        // Fifteen omitted pairs, seed coefficient norm 49/16 (zero seed
        // remainder), and input-error charge 4/32 + 4/16 + 1/512.
        ARIADNE_TESTING_EXPECT_EQUAL(constant_product.error().raw(), F(18.439453125_x, pr));

        // Compact ranking: exercise every rank, uniqueness, inverse and
        // reverse-lex ordering independently by enumerating exponent tuples.
        TaylorModelDetail::TaylorCompactRank rank;
        const auto count = rank.prepare(8u, 6u, 1u << 20);
        ARIADNE_TESTING_PROVE(count.has_value());
        if (!count) {
            return;
        }
        ARIADNE_TESTING_EXPECT_EQUAL(*count, 3003u);
        SizeType expected_slot = 0u;
        MultiIndex exponents(8u);
        const auto enumerate = [&](const auto& self, SizeType k, SizeType remaining, SizeType key) -> void {
            if (k == 0u) {
                ARIADNE_TESTING_EXPECT_EQUAL(rank.rank(key), expected_slot);
                MultiIndex decoded(8u);
                rank.unrank(expected_slot, decoded);
                for (SizeType j = 0u; j != 8u; ++j) {
                    ARIADNE_TESTING_EXPECT_EQUAL(decoded[j], exponents[j]);
                }
                ++expected_slot;
                return;
            }
            SizeType stride = 1u;
            for (SizeType j = 1u; j < k; ++j) {
                stride *= 7u;
            }
            for (SizeType e = 0u; e <= remaining; ++e) {
                exponents[k - 1u] = static_cast<DegreeType>(e);
                self(self, k - 1u, remaining - e, key + e * stride);
            }
        };
        enumerate(enumerate, 8u, 6u, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(expected_slot, 3003u);

        // Eight-variable degree-six composition regime. Exact retained
        // collisions and omitted pairs/seed are checked by the existing
        // independent dyadic oracle; also exercise inexact roundoff.
        const Sweeper<F> graded6 = GradedSweeper<F>(pr, 6u);
        const Sweeper<F> threshold6 = GradedThresholdSweeper<F>(pr, 6u, F(0.125_x, pr));
        const MultiIndex a{0, 0, 0, 0, 0, 0, 0, 4};
        const MultiIndex b{0, 0, 0, 0, 0, 0, 2, 0};
        const MultiIndex c{1, 0, 0, 0, 0, 0, 0, 0};
        const MultiIndex z = MultiIndex::zero(8u);
        M compact_left(8u, exact_sweeper), compact_right(8u, exact_sweeper);
        compact_left._append(a, F(1, pr));
        compact_left._append(b, F(1, pr));
        compact_left._append(c, F(1, pr));
        compact_left._append(z, F(1, pr));
        compact_right._append(a, F(-1, pr));
        compact_right._append(b, F(1, pr));
        compact_right._append(c, F(1, pr));
        compact_right._append(z, F(1, pr));
        M compact_seed(8u, graded6);
        compact_seed._append(a + a, F(1, pr));
        const M compact_product = check(compact_left, compact_right, compact_seed, 6u);
        ARIADNE_TESTING_EXPECT_EQUAL(compact_product.error().raw(), F(2, pr));
        SweepingDetail::Diagnostics<typename F::PrecisionType> full_diagnostics(pr);
        const M late_product = [&] {
            const TaylorModelDetail::ScopedEarlyDegreeCutoff full(false);
            const SweepingDetail::Scope<typename F::PrecisionType> scope(&full_diagnostics);
            return check(compact_left, compact_right, compact_seed, 6u);
        }();
        // Full aggregation cancels the degree-eight seed against a*a.
        // The dyadic oracle also verifies the retained coefficients.
        ARIADNE_TESTING_EXPECT_EQUAL(late_product.error().raw(), F(0, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(late_product[b + c], F(2, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(late_product[a + a], F(0, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(full_diagnostics.bucket(SweepingDetail::Reason::EarlyCutoff).pairs, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(full_diagnostics.sweeps, 1u);
        ARIADNE_TESTING_PROVE(TaylorModelDetail::early_degree_cutoff_enabled);
        SweepingDetail::Diagnostics<typename F::PrecisionType> diagnostics(pr);
        const M diagnosed = [&] {
            const SweepingDetail::Scope<typename F::PrecisionType> scope(&diagnostics);
            return check(compact_left, compact_right, compact_seed, 6u);
        }();
        const auto& early = diagnostics.bucket(SweepingDetail::Reason::EarlyCutoff);
        ARIADNE_TESTING_EXPECT_EQUAL(early.charge.raw(), F(2, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(early.terms, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(early.pairs, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.sweeps, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(diagnosed.error().raw(), compact_product.error().raw());
        ARIADNE_TESTING_EXPECT_EQUAL(diagnosed.number_of_terms(), compact_product.number_of_terms());
        auto expected_term = compact_product.begin();
        for (auto term = diagnosed.begin(); term != diagnosed.end(); ++term, ++expected_term) {
            ARIADNE_TESTING_EXPECT_EQUAL(term->index(), expected_term->index());
            ARIADNE_TESTING_EXPECT_EQUAL(F(term->coefficient()), F(expected_term->coefficient()));
        }
        ARIADNE_TESTING_EXPECT_EQUAL(compact_product[b + b], F(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(compact_product[b + c], F(2, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(compact_product[a + b], F(0, pr));
        // Shared budget on the compact early-cutoff path. The exact
        // seed/product cancellation is charged two units by the early
        // bound. The cheapest nonzero retained terms cost one unit each.
        const auto budget_seed = [&](const F& allowance) {
            const Sweeper<F> budget = ErrorBudgetSweeper<F>(pr, 6u, allowance);
            M result(8u, budget);
            result._append(a + a, F(1, pr));
            result.error() = Error<F>(F(0.25_x, pr));
            return result;
        };
        SweepingDetail::Diagnostics<typename F::PrecisionType> budget_diagnostics(pr);
        const M budgeted = [&] {
            const SweepingDetail::Scope<typename F::PrecisionType> scope(&budget_diagnostics);
            return check(compact_left, compact_right, budget_seed(F(2.5_x, pr)), 6u);
        }();
        ARIADNE_TESTING_EXPECT_EQUAL(budgeted.error().raw(), F(2.25_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(budgeted[b + b], F(1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(budget_diagnostics.bucket(SweepingDetail::Reason::EarlyCutoff).charge.raw(), F(2, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(budget_diagnostics.sweep_charge.raw(), F(0, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(budget_diagnostics.budget_sweeps, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(budget_diagnostics.mandatory_budget_exceeded, 0u);
        const auto* actual_budget = dynamic_cast<const ErrorBudgetSweeper<F>*>(budgeted.sweeper().raw_const_pointer());
        ARIADNE_TESTING_PROVE(actual_budget != nullptr);
        if (actual_budget != nullptr) {
            ARIADNE_TESTING_EXPECT_EQUAL(actual_budget->budget(), F(2.5_x, pr));
        }
        const M exhausted = [&] {
            const SweepingDetail::Scope<typename F::PrecisionType> scope(&budget_diagnostics);
            return check(compact_left, compact_right, budget_seed(F(1, pr)), 6u);
        }();
        ARIADNE_TESTING_EXPECT_EQUAL(exhausted.error().raw(), F(2.25_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(budget_diagnostics.mandatory_budget_exceeded, 1u);
        const M spent = check(compact_left, compact_right, budget_seed(F(3, pr)), 6u);
        ARIADNE_TESTING_EXPECT_EQUAL(spent.error().raw(), F(3.25_x, pr));
        const M budgeted_full = [&] {
            const TaylorModelDetail::ScopedEarlyDegreeCutoff full(false);
            return check(compact_left, compact_right, budget_seed(F(2.5_x, pr)), 6u);
        }();
        ARIADNE_TESTING_EXPECT_EQUAL(budgeted_full.error().raw(), F(2.25_x, pr));

        // Compare both implementations against the independent dyadic
        // oracle, including early-tail budget consumption and full sweeping.
        const auto compare_product = [&](const M& actual, const M& expected) {
            ARIADNE_TESTING_EXPECT_EQUAL(actual.error().raw(), expected.error().raw());
            ARIADNE_TESTING_EXPECT_EQUAL(actual.number_of_terms(), expected.number_of_terms());
            if (actual.number_of_terms() != expected.number_of_terms()) {
                return;
            }
            auto reference_term = expected.begin();
            for (auto term = actual.begin(); term != actual.end(); ++term, ++reference_term) {
                ARIADNE_TESTING_EXPECT_EQUAL(term->index(), reference_term->index());
                ARIADNE_TESTING_EXPECT_EQUAL(F(term->coefficient()), F(reference_term->coefficient()));
            }
        };
        for (const F& allowance: {F(1, pr), F(2.5_x, pr), F(3, pr)}) {
            M unified_seed(8u, GradedPolicySweeper<F>(pr, 6u, GradedSweepMode::ErrorBudget, allowance));
            unified_seed._append(a + a, F(1, pr));
            unified_seed.error() = Error<F>(F(0.25_x, pr));
            for (const bool early_enabled: {false, true}) {
                const TaylorModelDetail::ScopedEarlyDegreeCutoff cutoff(early_enabled);
                SweepingDetail::Diagnostics<typename F::PrecisionType> unified_diagnostics(pr), legacy_diagnostics(pr);
                const M unified_product = [&] {
                    const SweepingDetail::Scope<typename F::PrecisionType> scope(&unified_diagnostics);
                    return check(compact_left, compact_right, unified_seed, 6u);
                }();
                const M legacy_product = [&] {
                    const SweepingDetail::Scope<typename F::PrecisionType> scope(&legacy_diagnostics);
                    return check(compact_left, compact_right, budget_seed(allowance), 6u);
                }();
                compare_product(unified_product, legacy_product);
                ARIADNE_TESTING_EXPECT_EQUAL(unified_diagnostics.sweep_charge.raw(), legacy_diagnostics.sweep_charge.raw());
                ARIADNE_TESTING_EXPECT_EQUAL(unified_diagnostics.budget_sweeps, legacy_diagnostics.budget_sweeps);
                ARIADNE_TESTING_EXPECT_EQUAL(unified_diagnostics.mandatory_budget_exceeded, legacy_diagnostics.mandatory_budget_exceeded);
                ARIADNE_TESTING_EXPECT_EQUAL(unified_diagnostics.bucket(SweepingDetail::Reason::EarlyCutoff).charge.raw(),
                                             legacy_diagnostics.bucket(SweepingDetail::Reason::EarlyCutoff).charge.raw());
                ARIADNE_TESTING_EXPECT_EQUAL(unified_diagnostics.bucket(SweepingDetail::Reason::EarlyCutoff).pairs,
                                             legacy_diagnostics.bucket(SweepingDetail::Reason::EarlyCutoff).pairs);
            }
        }
        M unified_degree_seed(8u, GradedPolicySweeper<F>(pr, 6u));
        unified_degree_seed._append(a + a, F(1, pr));
        compare_product(check(compact_left, compact_right, unified_degree_seed, 6u), compact_product);

        compact_left.error() = lhs.error();
        compact_right.error() = rhs.error();
        M threshold_seed(8u, threshold6);
        threshold_seed._append(a + a, F(1, pr));
        threshold_seed._append(b + b, F(-0.9375_x, pr));
        threshold_seed.error() = seed.error();
        const M compact_swept = check(compact_left, compact_right, threshold_seed, 6u);
        ARIADNE_TESTING_EXPECT_EQUAL(compact_swept[b + b], F(0, pr));
        const M late_swept = [&] {
            const TaylorModelDetail::ScopedEarlyDegreeCutoff full(false);
            return check(compact_left, compact_right, threshold_seed, 6u);
        }();
        ARIADNE_TESTING_EXPECT_EQUAL(late_swept[b + b], F(0, pr));
        ARIADNE_TESTING_PROVE(late_swept.error().raw() < compact_swept.error().raw());
        M unified_threshold_seed(8u, GradedPolicySweeper<F>(pr, 6u, GradedSweepMode::Threshold, F(0.125_x, pr)));
        unified_threshold_seed._append(a + a, F(1, pr));
        unified_threshold_seed._append(b + b, F(-0.9375_x, pr));
        unified_threshold_seed.error() = seed.error();
        compare_product(check(compact_left, compact_right, unified_threshold_seed, 6u), compact_swept);
        {
            const TaylorModelDetail::ScopedEarlyDegreeCutoff full(false);
            compare_product(check(compact_left, compact_right, unified_threshold_seed, 6u), late_swept);
        }
        M compact_inexact(8u, exact_sweeper);
        compact_inexact._append(a, F(1, pr));
        compact_inexact._append(b, F(Dyadic(1) + eps, pr));
        compact_inexact._append(c, F(Dyadic(1) + Dyadic(4) * eps, pr));
        compact_inexact._append(z, F(1, pr));
        check(compact_inexact, compact_right, threshold_seed, 6u);
        check(compact_right, compact_inexact, threshold_seed, 6u);

        // Full compact convolution, without degree omission: two cubic
        // operands have full degree six and radix seven in eight axes.
        const MultiIndex cubic{0, 0, 0, 0, 0, 0, 0, 3};
        M full_left(8u, exact_sweeper), full_right(8u, exact_sweeper);
        full_left._append(cubic, F(1, pr));
        full_left._append(c, F(1, pr));
        full_left._append(z, F(1, pr));
        full_right._append(cubic, F(-1, pr));
        full_right._append(b, F(1, pr));
        full_right._append(z, F(1, pr));
        const M full_compact = check(full_left, full_right, M(8u, graded6), 6u);
        ARIADNE_TESTING_EXPECT_EQUAL(full_compact[cubic + cubic], F(-1, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(full_compact.error().raw(), F(0, pr));

        // Unrepresentable additive key: retain full sparse aggregation.
        const SizeType dimension = std::numeric_limits<SizeType>::digits + 1u;
        const MultiIndex unit = MultiIndex::unit(dimension, dimension - 1u);
        MultiIndex squared = unit;
        squared[dimension - 1u] = 2u;
        const MultiIndex origin = MultiIndex::zero(dimension);
        M sparse_left(dimension, exact_sweeper);
        sparse_left._append(squared, F(1, pr));
        sparse_left._append(unit, F(1, pr));
        sparse_left._append(origin, F(1, pr));
        M sparse_right(dimension, exact_sweeper);
        sparse_right._append(squared, F(-1, pr));
        sparse_right._append(origin, F(1, pr));
        const M sparse = check(sparse_left, sparse_right, M(dimension, affine), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(sparse.error().raw(), F(2, pr));
    }
}

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_taylor_model");
    using DPContract = TestPolynomialModelContract<ValidatedTaylorModelDP>;
    using MPContract = TestPolynomialModelContract<ValidatedTaylorModelMP>;
    auto dp_contract = Ariadne::Testing::fixture_variant<DPContract>(
        ariadne_test_suite, "polynomial-contract-dp",
        [](Ariadne::Testing::Context& context) {
            return DPContract(context, ThresholdSweeper<FloatDP>(dp, 1e-8),
                              ThresholdSweeper<FloatDP>(dp, 0.125));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_arithmetic_and_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_composition_and_domain);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_remainder);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_elementary_functions);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_lifecycle);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_vector_construction);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_order_and_relations);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_reconditioning);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_normalized_gradient);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_model_bounds);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_contract, test_accuracy_control);
    auto mp_contract = Ariadne::Testing::fixture_variant<MPContract>(
        ariadne_test_suite, "polynomial-contract-mp",
        [](Ariadne::Testing::Context& context) {
            const MultiplePrecision precision(128u);
            return MPContract(context, ThresholdSweeper<FloatMP>(precision, FloatMP(Ariadne::exp2(-64), precision)),
                              ThresholdSweeper<FloatMP>(precision, FloatMP(0.125_x, precision)));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_arithmetic_and_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_composition_and_domain);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_remainder);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_elementary_functions);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_lifecycle);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_vector_construction);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_order_and_relations);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_reconditioning);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_normalized_gradient);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_model_bounds);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp_contract, test_accuracy_control);
    auto approx_dp = Ariadne::Testing::fixture_variant<TestPolynomialModelNumericContract<ApproximateTaylorModelDP>>(
        ariadne_test_suite, "polynomial-numeric-approx-dp",
        [](Ariadne::Testing::Context& context) {
            const auto precision = dp;
            return TestPolynomialModelNumericContract<ApproximateTaylorModelDP>(
                context, ThresholdSweeper<FloatDP>(precision, 1e-8));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(approx_dp, test_approximate_arithmetic);
    auto approx_mp = Ariadne::Testing::fixture_variant<TestPolynomialModelNumericContract<ApproximateTaylorModelMP>>(
        ariadne_test_suite, "polynomial-numeric-approx-mp",
        [](Ariadne::Testing::Context& context) {
            const auto precision = MultiplePrecision(128u);
            return TestPolynomialModelNumericContract<ApproximateTaylorModelMP>(
                context, ThresholdSweeper<FloatMP>(precision, FloatMP(Ariadne::exp2(-64), precision)));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(approx_mp, test_approximate_arithmetic);
    auto bounds_dp = Ariadne::Testing::fixture_variant<TestPolynomialModelNumericContract<ValidatedBoundsTaylorModelDP>>(
        ariadne_test_suite, "polynomial-numeric-bounds-dp",
        [](Ariadne::Testing::Context& context) {
            const auto precision = dp;
            return TestPolynomialModelNumericContract<ValidatedBoundsTaylorModelDP>(
                context, ThresholdSweeper<FloatDP>(precision, 1e-8));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_dp, test_validated_coefficient_uncertainty);
    auto bounds_mp = Ariadne::Testing::fixture_variant<TestPolynomialModelNumericContract<ValidatedBoundsTaylorModelMP>>(
        ariadne_test_suite, "polynomial-numeric-bounds-mp",
        [](Ariadne::Testing::Context& context) {
            const auto precision = MultiplePrecision(128u);
            return TestPolynomialModelNumericContract<ValidatedBoundsTaylorModelMP>(
                context, ThresholdSweeper<FloatMP>(precision, FloatMP(Ariadne::exp2(-64), precision)));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(bounds_mp, test_validated_coefficient_uncertainty);
    auto interval_dp = Ariadne::Testing::fixture_variant<TestPolynomialModelNumericContract<ValidatedIntervalTaylorModelDP>>(
        ariadne_test_suite, "polynomial-numeric-interval-dp",
        [](Ariadne::Testing::Context& context) {
            const auto precision = dp;
            return TestPolynomialModelNumericContract<ValidatedIntervalTaylorModelDP>(
                context, ThresholdSweeper<FloatDP>(precision, 1e-8));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_dp, test_validated_coefficient_uncertainty);
    auto interval_mp = Ariadne::Testing::fixture_variant<TestPolynomialModelNumericContract<ValidatedIntervalTaylorModelMP>>(
        ariadne_test_suite, "polynomial-numeric-interval-mp",
        [](Ariadne::Testing::Context& context) {
            const auto precision = MultiplePrecision(128u);
            return TestPolynomialModelNumericContract<ValidatedIntervalTaylorModelMP>(
                context, ThresholdSweeper<FloatMP>(precision, FloatMP(Ariadne::exp2(-64), precision)));
        });
    ARIADNE_TESTING_ADD_VARIANT_TEST(interval_mp, test_validated_coefficient_uncertainty);
    ARIADNE_TESTING_ADD_TEST(TestTaylorModelAdditional, test_taylor_model_named_constructors_and_contracts);
    ARIADNE_TESTING_ADD_TEST(TestTaylorModelAdditional, test_taylor_model_lifecycle_and_accumulation);
    ARIADNE_TESTING_ADD_TEST(TestTaylorModelAdditional, test_taylor_model_absolute_value_and_refinement);
    ARIADNE_TESTING_ADD_TEST(TestTaylorModelAdditional, test_approximate_taylor_model_contracts);
    ARIADNE_TESTING_ADD_TEST(TestTaylorModelAdditional, test_taylor_numeric_and_interval_models);
    ARIADNE_TESTING_ADD_TEST(TestTaylorModelAdditional, test_taylor_model_signed_integer_power);
    ARIADNE_TESTING_ADD_TEST(TestTaylorModelAdditional, test_taylor_model_inconsistency_with_coefficient_uncertainty);
    ARIADNE_TESTING_ADD_TEST(TestTaylorModelAdditional, test_taylor_model_common_function_refinement);
    ARIADNE_TESTING_ADD_TEST(TestTaylorModelAdditional, test_taylor_model_remaining_contracts);
    ARIADNE_TESTING_ADD_TEST(TestTaylorModelAdditional, test_taylor_dense_seed_and_empty_discard);
    auto dp_variant = Ariadne::Testing::fixture_variant<TestTaylorModel<FloatDP>>(ariadne_test_suite, "dp", [](Ariadne::Testing::Context& context) { return TestTaylorModel<FloatDP>(context, ThresholdSweeper<FloatDP>(dp, 1e-8)); });
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_constructors);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_approximate_limitations);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_exact_expansion_constructor);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_native_expansion_access);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_assign);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_predicates);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_approximation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_unscale);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_arithmetic);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_interval_arithmetic);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_bernstein_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_bernstein_subbox_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_bernstein_subdivision_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_functions);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_rescale);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_restrict);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_refinement);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_split);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_antiderivative);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_derivative_contract);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_normalized_affine_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_compose);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_fma_remainder_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_additive_remainder_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_scalar_remainder_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_remainder_trace);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_traced_horner_evaluation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_normalized_composition_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_physical_composition_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_vector_composition_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_rounded_composition_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_recondition);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_dense_roundoff_cache);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_exact_coefficient_roundoff);
    ARIADNE_TESTING_ADD_VARIANT_TEST(dp_variant, test_early_degree_cutoff);
    auto mp = Ariadne::Testing::fixture_variant<TestTaylorModel<FloatMP>>(ariadne_test_suite, "mp", [](Ariadne::Testing::Context& context) { return TestTaylorModel<FloatMP>(context, ThresholdSweeper<FloatMP>(MultiplePrecision(128), FloatMP(Ariadne::exp2(-64), MultiplePrecision(128)))); });
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_constructors);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_approximate_limitations);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_exact_expansion_constructor);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_native_expansion_access);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_assign);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_predicates);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_approximation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_unscale);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_arithmetic);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_interval_arithmetic);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_bernstein_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_bernstein_subbox_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_bernstein_subdivision_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_functions);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_rescale);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_restrict);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_refinement);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_split);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_antiderivative);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_derivative_contract);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_normalized_affine_calculus);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_compose);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_fma_remainder_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_additive_remainder_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_scalar_remainder_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_remainder_trace);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_traced_horner_evaluation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_normalized_composition_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_physical_composition_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_vector_composition_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_rounded_composition_evidence);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_recondition);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_dense_roundoff_cache);
    ARIADNE_TESTING_ADD_VARIANT_TEST(mp, test_exact_coefficient_roundoff);
    auto relative = Ariadne::Testing::fixture_variant<TestTaylorModel<FloatMP>>(ariadne_test_suite, "relative", [](Ariadne::Testing::Context& context) { return TestTaylorModel<FloatMP>(context, RelativeThresholdSweeper<FloatMP>(MultiplePrecision(128), FloatMP(Ariadne::exp2(-64), MultiplePrecision(128)))); });
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_constructors);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_assign);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_predicates);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_approximation);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_unscale);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_arithmetic);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_interval_arithmetic);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_range);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_functions);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_rescale);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_restrict);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_refinement);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_split);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_antiderivative);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_compose);
    ARIADNE_TESTING_ADD_VARIANT_TEST(relative, test_recondition);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
