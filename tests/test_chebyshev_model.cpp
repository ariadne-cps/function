/***************************************************************************
 *            test_chebyshev_model.cpp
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

/** @file test_chebyshev_model.cpp
 *  @brief Native Chebyshev model construction and certified arithmetic.
 */

#include "algebra/algebra.hpp"
#include "function/chebyshev_model.hpp"
#include "function/polynomial_model_concepts.hpp"
#include "function/polynomial_model_conversion.hpp"
#include "function/polynomial_model_factory.hpp"
#include "function/scaled_function_patch.hpp"
#include "function/taylor_model.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestChebyshevModel : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    //! \brief Check native tensor storage, uncertainty and checked evaluation.
    void test_native_representation() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelConstruction<M>);
            static_assert(PolynomialModelEvaluation<M>);
            static_assert(PolynomialModelValidatedRange<M>);
            static_assert(PolynomialModelSimplification<M>);

            const M x = M::coordinate(2u, 0u, policy);
            const M y = M::coordinate(2u, 1u, policy);
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            using C = typename M::CoefficientType;
            const M squared = sqr(x);
            static_assert(Same<decltype(squared[MultiIndex{0u, 0u}]), C>);
            static_assert(Same<typename M::PolynomialType::NumericType, C>);
            static_assert(Same<decltype(evaluate(squared, point)), B>);
            ARIADNE_TESTING_EXPECT_SAME((squared[MultiIndex{0u, 0u}]), C(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME((squared[MultiIndex{2u, 0u}]), C(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME((squared[MultiIndex{1u, 0u}]), C(0u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(squared.error().raw(), F(0, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(squared, point), B(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x * y, point), B(-0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x - x, point), B(0u, pr));
            ARIADNE_TESTING_PROVE(refines(B(0, 1, pr), cast_singleton(squared.range())));
            ARIADNE_TESTING_EXPECT_EQUAL(x.domain().dimension(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x.create_zero(), point), B(0u, pr));
            const M uncertain_constant = x.create_constant(B(2, 3, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(uncertain_constant, point), B(2, 3, pr));
            ARIADNE_TESTING_EXPECT_SAME((uncertain_constant[MultiIndex{0u, 0u}]), C(2, 3, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(uncertain_constant.error().raw(), raw_zero);
            const B third(Rational(1, 3), pr);
            const M non_dyadic = x * third;
            ARIADNE_TESTING_PROVE(refines(third * point[0u], evaluate(non_dyadic, point)));
            ARIADNE_TESTING_PROVE(refines(B(-1, 1, pr) * third, cast_singleton(non_dyadic.range())));
            ARIADNE_TESTING_PROVE(non_dyadic.precision() == pr);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x.create_coordinate(1u), point), point[1u]);
            ARIADNE_TESTING_EXPECT_EXCEPTION(M::coordinate(2u, 2u, policy));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(x, Vector<B>{B(0u, pr)}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(x, Vector<B>{B(-2, pr), B(0u, pr)}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x + M::zero(1u, policy));
            if constexpr (Same<F, FloatMP>) {
                const auto other_precision = MultiplePrecision(256u);
                const Sweeper<F> other_policy = TrivialSweeper<F>(other_precision);
                ARIADNE_TESTING_EXPECT_EXCEPTION(x + M::zero(2u, other_policy));
                ARIADNE_TESTING_EXPECT_EXCEPTION(x.create_constant(B(1u, other_precision)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(x, Vector<B>{B(0u, other_precision), B(0u, other_precision)}));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Qualify certified representation changes without sweeping or precision changes.
    void test_certified_basis_conversion() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using C = typename M::CoefficientType;
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using T = TaylorModel<ValidatedTag, C>;
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            const Sweeper<F> restricted = GradedSweeper<F>(pr, 1u);
            const Error<F> error(F(0.125_x, pr));
            Expansion<MultiIndex, C> monomials(2u, pr);
            monomials.append(MultiIndex{0u, 0u}, C(1, 2, pr));
            monomials.append(MultiIndex{2u, 0u}, C(1u, pr));
            monomials.append(MultiIndex{1u, 1u}, C(1u, pr));
            T source(monomials, error, full);
            source.set_properties(restricted);
            const T saved = source;
            const M chebyshev = to_chebyshev_model(source);
            const T roundtrip = to_taylor_model(chebyshev);
            const auto value_at = [](const T& model, const Vector<B>& point) -> B {
                const auto value = evaluate(model, point);
                if constexpr (Same<decltype(value), const B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            for (const auto& point: {
                     Vector<B>{B(0u, pr), B(0u, pr)},
                     Vector<B>{B(1u, pr), B(1u, pr)},
                     Vector<B>{B(-1, pr), B(1u, pr)}
            }) {
                const B reference = B(1, 2, pr) + sqr(point[0u]) + point[0u] * point[1u] + B(-0.125_x, 0.125_x, pr);
                ARIADNE_TESTING_PROVE(refines(reference, evaluate(chebyshev, point)));
                ARIADNE_TESTING_PROVE(refines(reference, value_at(roundtrip, point)));
            }
            ARIADNE_TESTING_EXPECT_SAME((chebyshev[MultiIndex{2u, 0u}]), C(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(chebyshev.degree(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(roundtrip.degree(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(chebyshev.error().raw(), error.raw());
            ARIADNE_TESTING_EXPECT_EQUAL(roundtrip.error().raw(), error.raw());
            ARIADNE_TESTING_PROVE(chebyshev.precision() == pr);
            ARIADNE_TESTING_PROVE(roundtrip.precision() == pr);
            ARIADNE_TESTING_PROVE(chebyshev.properties().hard_degree_cap().has_value());
            ARIADNE_TESTING_PROVE(roundtrip.properties().hard_degree_cap().has_value());
            ARIADNE_TESTING_PROVE(same(source, saved));

            // Independently construct T2: its value at zero is -1, not zero.
            Expansion<MultiIndex, C> modes(1u, pr);
            modes.append(MultiIndex{2u}, C(1u, pr));
            const M native(modes, error, restricted);
            const T taylor = to_taylor_model(native);
            ARIADNE_TESTING_EXPECT_EQUAL(taylor.degree(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(value_at(taylor, Vector<B>{B(0u, pr)}),
                                        B(-1.125_x, -0.875_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(value_at(taylor, Vector<B>{B(1u, pr)}),
                                        B(0.875_x, 1.125_x, pr));
            const auto constant = to_chebyshev_model(T::zero(0u, full));
            ARIADNE_TESTING_EXPECT_EQUAL(constant.argument_size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(to_taylor_model(constant).argument_size(), 0u);
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(dp);
        check.template operator()<ValidatedIntervalChebyshevModelDP>(dp);
        check.template operator()<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(128u));
    }

    //! \brief Check physical and vector basis conversions against independent values.
    void test_physical_basis_conversion() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using C = typename M::CoefficientType;
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using T = TaylorModel<ValidatedTag, C>;
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            const BoxDomainType domain{
                { 2, 6},
                {-3, 1}
            };
            const auto as_bounds = [](const auto& value) -> B {
                if constexpr (Same<std::remove_cvref_t<decltype(value)>, B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            Expansion<MultiIndex, C> monomials(2u, pr);
            monomials.append(MultiIndex{2u, 0u}, C(1u, pr));
            monomials.append(MultiIndex{1u, 1u}, C(2u, pr));
            const Error<F> error(F(0.125_x, pr));
            const T model(monomials, error, full);
            const ScaledFunctionPatch<T> source(domain, model);
            const auto converted = to_chebyshev_patch(source);
            const auto roundtrip = to_taylor_patch(converted);
            const Vector<B> point{B(5u, pr), B(0u, pr)};
            // Both normalized coordinates are 1/2.
            const B expected(0.625_x, 0.875_x, pr);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate(converted, point)), expected);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate(roundtrip, point)), expected);
            ARIADNE_TESTING_PROVE(converted.domain() == domain);
            ARIADNE_TESTING_PROVE(roundtrip.domain() == domain);
            ARIADNE_TESTING_PROVE(converted.precision() == pr);
            ARIADNE_TESTING_PROVE(roundtrip.precision() == pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(converted, Vector<B>{B(7u, pr), B(0u, pr)}));

            const Vector<T> components{model, T::coordinate(2u, 1u, full)};
            const auto normalized = to_chebyshev_model(components);
            ARIADNE_TESTING_EXPECT_EQUAL(normalized.size(), 2u);
            const VectorScaledFunctionPatch<T> vector_source(domain, components);
            const auto vector_converted = to_chebyshev_patch(vector_source);
            const auto vector_roundtrip = to_taylor_patch(vector_converted);
            const auto values = evaluate(vector_converted, point);
            const auto returned = evaluate(vector_roundtrip, point);
            ARIADNE_TESTING_EXPECT_EQUAL(vector_roundtrip.result_size(), 2u);
            ARIADNE_TESTING_PROVE(vector_converted.domain() == domain);
            ARIADNE_TESTING_PROVE(vector_roundtrip.domain() == domain);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(values.get(0u)), expected);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(values.get(1u)), B(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(returned.get(0u)), expected);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(returned.get(1u)), B(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(vector_roundtrip.models().get(0u).error().raw(), error.raw());
            ARIADNE_TESTING_EXPECT_EQUAL(vector_roundtrip.models().get(1u).error().raw(), F(0u, pr));

            const VectorScaledFunctionPatch<T> empty(0u, domain, full);
            const auto empty_chebyshev = to_chebyshev_patch(empty);
            const auto empty_taylor = to_taylor_patch(empty_chebyshev);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_taylor.result_size(), 0u);
            ARIADNE_TESTING_PROVE(empty_chebyshev.domain() == domain);
            ARIADNE_TESTING_PROVE(empty_taylor.domain() == domain);
            ARIADNE_TESTING_PROVE(empty_chebyshev.precision() == pr);
            ARIADNE_TESTING_PROVE(empty_taylor.precision() == pr);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_taylor.models().zero_element().argument_size(), 2u);
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(dp);
        check.template operator()<ValidatedIntervalChebyshevModelDP>(dp);
        check.template operator()<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(128u));
    }

    //! \brief Select a basis independently of approximation, bounding and native arithmetic.
    void test_configured_model_factory() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using C = typename M::CoefficientType;
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using T = TaylorModel<ValidatedTag, C>;
            using R = BernsteinModel<ValidatedTag, C>;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const BoxDomainType domain{
                { 2, 6},
                {-3, 1}
            };
            const Vector<B> point{B(5u, pr), B(0u, pr)};
            const auto as_bounds = [](const auto& value) -> B {
                if constexpr (Same<std::remove_cvref_t<decltype(value)>, B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            for (const auto& configuration: {
                     PolynomialModelConfiguration(ApproximationMethod::Chebyshev, PolynomialBasis::Taylor, BoundingMethod::Bernstein, 1u),
                     PolynomialModelConfiguration(ApproximationMethod::Taylor, PolynomialBasis::Chebyshev, BoundingMethod::Taylor),
                     PolynomialModelConfiguration(ApproximationMethod::Bernstein, PolynomialBasis::Bernstein, BoundingMethod::Bernstein, 1u)}) {
                const ConfiguredPolynomialModelFactory<C> configured(configuration, policy);
                const bool monomial = configuration.polynomial_basis() == PolynomialBasis::Taylor;
                const auto check_model = [&](const auto& model) {
                    using Model = std::remove_cvref_t<decltype(model)>;
                    static_assert(Same<Model, T> || Same<Model, M> || Same<Model, R>);
                    ARIADNE_TESTING_PROVE((Same<Model, T> == monomial));
                    ARIADNE_TESTING_PROVE(model.precision() == pr);
                    ARIADNE_TESTING_EXPECT_EQUAL(model.argument_size(), 2u);
                };
                ARIADNE_TESTING_PROVE(configured.precision() == pr);
                ARIADNE_TESTING_PROVE(configured.configuration().approximation_method() == configuration.approximation_method());
                configured.create_zero_model(2u, check_model);
                configured.create_zero(domain, [&](const auto& patch) {
                    check_model(patch.model());
                    ARIADNE_TESTING_PROVE(patch.domain() == domain);
                    ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate(patch, point)), B(0u, pr));
                });
                const B value = configured.create_coordinate(domain, 0u, [&](const auto& patch) -> B {
                    check_model(patch.model());
                    ARIADNE_TESTING_PROVE(patch.domain() == domain);
                    return as_bounds(evaluate(patch, point));
                });
                ARIADNE_TESTING_EXPECT_SAME(value, B(5u, pr));
                configured.create_identity(domain, [&](const auto& patch) {
                    check_model(patch.models().zero_element());
                    ARIADNE_TESTING_PROVE(patch.domain() == domain);
                    const auto values = evaluate(patch, point);
                    ARIADNE_TESTING_EXPECT_EQUAL(values.size(), 2u);
                    ARIADNE_TESTING_EXPECT_SAME(as_bounds(values.get(0u)), point.get(0u));
                    ARIADNE_TESTING_EXPECT_SAME(as_bounds(values.get(1u)), point.get(1u));
                });
                configured.create_zeros(0u, domain, [&](const auto& patch) {
                    check_model(patch.models().zero_element());
                    ARIADNE_TESTING_PROVE(patch.domain() == domain);
                    ARIADNE_TESTING_EXPECT_EQUAL(patch.result_size(), 0u);
                });
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(dp);
        check.template operator()<ValidatedIntervalChebyshevModelDP>(dp);
        check.template operator()<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(128u));
    }

    //! \brief Check scalar arithmetic and lifecycle independently of the basis.
    void test_scalar_lifecycle() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = Error<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelLifecycle<M>);
            const M x = M::coordinate(1u, 0u, policy);
            const Vector<B> point{B(0.5_x, pr)};
            const B two_value(2u, pr);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x + two_value, point), B(2.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(two_value + x, point), B(2.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x - two_value, point), B(-1.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(two_value - x, point), B(1.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x / two_value, point), B(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x / B(-1, 1, pr));
            M uncertain = x;
            uncertain.set_error(E(F(0.25_x, pr)));
            const M half_model = hlf(uncertain);
            ARIADNE_TESTING_EXPECT_EQUAL(half_model.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(half_model, point), B(0.125_x, 0.375_x, pr));
            const auto saved = uncertain;
            auto created = uncertain.create();
            ARIADNE_TESTING_PROVE(same(uncertain, saved));
            created = two_value;
            uncertain.swap(created);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(uncertain, point), two_value);
            ARIADNE_TESTING_PROVE(same(created, saved));
            created.clear();
            ARIADNE_TESTING_EXPECT_EQUAL(created.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(created, point), B(0u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(created.error().raw(), raw_zero);
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Check physical-patch metadata and controlled mutation of the native constant mode.
    void test_patch_model_metadata() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = Bounds<F>;
            using E = Error<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            static_assert(Same<typename M::ErrorPrecisionType, typename M::PrecisionType>);
            static_assert(Same<typename M::CodomainType, IntervalDomainType>);
            static_assert(Same<typename M::ScalarFunctionType, ValidatedScalarMultivariateFunction>);
            static_assert(Same<typename M::VectorFunctionType, ValidatedVectorMultivariateFunction>);
            const auto x = M::coordinate(1u, 0u, policy);
            auto model = sqr(x);
            const Vector<B> origin{B(0u, pr)};
            ARIADNE_TESTING_EXPECT_EQUAL(model.value(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(model, origin), B(0u, pr));
            model.set_error(E(F(0.125_x, pr)));
            model.set_value(C(2, 3, pr));
            ARIADNE_TESTING_EXPECT_SAME(model[MultiIndex{0u}], C(2, 3, pr));
            ARIADNE_TESTING_EXPECT_SAME(model[MultiIndex{2u}], C(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(model.value(), F(2.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(model.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(model, origin), B(1.375_x, 2.625_x, pr));
            auto polynomial_only = model;
            polynomial_only.clobber();
            ARIADNE_TESTING_EXPECT_EQUAL(polynomial_only.error().raw(), raw_zero);
            ARIADNE_TESTING_PROVE(same(polynomial_only.expansion(), model.expansion()));
            ARIADNE_TESTING_PROVE(polynomial_only.precision() == pr);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(polynomial_only, origin), B(1.5_x, 2.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(model.error().raw(), F(0.125_x, pr));
            const auto ball = M::unit_ball(1u, policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(ball, origin), B(-1, 1, pr));
            ARIADNE_TESTING_EXPECT_SAME(ball.codomain(), IntervalDomainType(-1, 1));
            const auto empty_ball = M::unit_ball(0u, policy);
            ARIADNE_TESTING_EXPECT_SAME(empty_ball.codomain(), IntervalDomainType(-1, 1));
            ARIADNE_TESTING_PROVE(empty_ball.precision() == pr);
            if constexpr (Same<F, FloatMP>) {
                const F non_dp = add(near, F(1u, pr), shft(F(1u, pr), -60));
                const auto singleton = M::constant(0u, B(non_dp), policy);
                const auto codomain = singleton.codomain();
                ARIADNE_TESTING_EXPECT_EQUAL(codomain.lower_bound(), FloatDP(1u, dp));
                ARIADNE_TESTING_EXPECT_EQUAL(codomain.upper_bound(), FloatDP(0x1.0000000000001p0_x, dp));
                ARIADNE_TESTING_EXPECT_EQUAL(singleton.value(), non_dp);
                const auto saved = model;
                ARIADNE_TESTING_EXPECT_EXCEPTION(model.set_value(C(1u, MultiplePrecision(256u))));
                ARIADNE_TESTING_PROVE(same(saved, model));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Check generic constants and native mode adoption required by scaled patches.
    void test_patch_model_construction() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = Bounds<F>;
            using E = Error<F>;
            using G = typename M::GenericNumericType;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const G third{Rational(1, 3)};
            const B third_bounds(third, pr);
            const G uncertain = static_cast<G>(B(2, 3, pr));
            const Vector<B> point{B(0.5_x, pr)};
            const M model = M::coordinate(1u, 0u, policy);
            const auto saved = model;
            const auto constant = M::constant(1u, third, policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(constant, point), third_bounds);
            ARIADNE_TESTING_EXPECT_EQUAL(constant.error().raw(), raw_zero);
            ARIADNE_TESTING_PROVE(constant.precision() == pr);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(model.create_constant(uncertain), point), B(2, 3, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(model.create_constant(2u), point), B(2u, pr));
            auto assigned = model;
            assigned.set_error(E(F(0.125_x, pr)));
            assigned = third;
            ARIADNE_TESTING_EXPECT_SAME(evaluate(assigned, point), third_bounds);
            ARIADNE_TESTING_EXPECT_EQUAL(assigned.degree(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(assigned.error().raw(), raw_zero);
            ARIADNE_TESTING_EXPECT_EQUAL(assigned.argument_size(), 1u);
            ARIADNE_TESTING_PROVE(same(model, saved));

            typename M::ExpansionType modes(1u, pr);
            modes.append(MultiIndex{2u}, C(1u, pr));
            const M native(modes, E(F(0.125_x, pr)), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(native, point), B(-0.625_x, -0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(native[MultiIndex{2u}], C(1u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(native.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(native.degree(), 2u);
            const M roundtrip(native.expansion(), native.error(), native.properties());
            ARIADNE_TESTING_PROVE(same(native, roundtrip));
            // Exercise the common physical patch expansion importer without
            // assuming that native mode indices are monomial exponents.
            static_assert(ScaledFunctionPatchDetail::CanImportExpansion<M, C, E>);
            static_assert(!ScaledFunctionPatchDetail::CanImportExpansion<M, F, F>);
            static_assert(!ScaledFunctionPatchDetail::CanImportExpansion<M, ExactDouble, ExactDouble>);
            const BoxDomainType domain{
                {2, 6}
            };
            const Vector<typename M::ExpansionType> expansions(2u, modes);
            const auto imported = ScaledFunctionPatchDetail::adopt_expansions<M>(
                domain, expansions, policy, [&](SizeType i) { return E(F(i == 0u ? 0.125_x : 0.25_x, pr)); });
            ARIADNE_TESTING_EXPECT_EQUAL(imported.size(), 2u);
            ARIADNE_TESTING_PROVE(same(imported[0u], native));
            const Vector<B> physical{B(5u, pr)};
            ARIADNE_TESTING_EXPECT_SAME(ScaledFunctionPatchDetail::evaluate_physical_unchecked(imported[0u], domain, physical),
                                        B(-0.625_x, -0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(ScaledFunctionPatchDetail::evaluate_physical_unchecked(imported[1u], domain, physical),
                                        B(-0.75_x, -0.25_x, pr));
            const Vector<typename M::ExpansionType> no_expansions(0u, modes);
            const auto no_models = ScaledFunctionPatchDetail::adopt_expansions<M>(
                domain, no_expansions, policy, [&](SizeType) { return E(0u, pr); });
            ARIADNE_TESTING_EXPECT_EQUAL(no_models.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(no_models.zero_element().argument_size(), 1u);
            ARIADNE_TESTING_PROVE(no_models.zero_element().precision() == pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION(ScaledFunctionPatchDetail::adopt_expansions<M>(
                BoxDomainType(0u), expansions, policy, [&](SizeType) { return E(0u, pr); }));
            typename M::ExpansionType empty_modes(0u, pr);
            const M empty(empty_modes, E(F(0.125_x, pr)), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(empty, Vector<B>(0u, pr)), B(-0.125_x, 0.125_x, pr));
            ARIADNE_TESTING_PROVE(empty.precision() == pr);
            auto duplicate = modes;
            duplicate.append(MultiIndex{2u}, C(1u, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(M(duplicate, E(0u, pr), policy));
            if constexpr (Same<F, FloatMP>) {
                const F non_dp = add(near, F(1u, pr), shft(F(1u, pr), -60));
                const G native_number = static_cast<G>(B(non_dp));
                const auto singleton = M::constant(0u, native_number, policy);
                ARIADNE_TESTING_EXPECT_SAME(evaluate(singleton, Vector<B>(0u, pr)), B(non_dp));
                const Sweeper<F> other_policy = TrivialSweeper<F>(MultiplePrecision(256u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(M(modes, E(0u, pr), other_policy));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Evaluate the native polynomial approximately without its value remainder.
    void test_native_approximate_evaluation() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using A = typename M::ApproximateNumericType;
            using B = Bounds<F>;
            using R = ArithmeticType<C, A>;
            using E = Error<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const auto check_value = [&](const R& actual, const F& expected) {
                if constexpr (AnInterval<R>) {
                    ARIADNE_TESTING_EXPECT_EQUAL(actual.lower_bound().raw(), expected);
                    ARIADNE_TESTING_EXPECT_EQUAL(actual.upper_bound().raw(), expected);
                } else {
                    ARIADNE_TESTING_EXPECT_EQUAL(actual.raw(), expected);
                }
                ARIADNE_TESTING_PROVE(actual.precision() == pr);
            };
            typename M::ExpansionType modes(1u, pr);
            modes.append(MultiIndex{2u}, C(1u, pr));
            const M model(modes, E(F(0.125_x, pr)), policy);
            const auto saved = model;
            const Vector<A> point{A(0.5_x, pr)};
            static_assert(Same<decltype(evaluate(model, point)), R>);
            check_value(evaluate(model, point), F(-0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(model, Vector<B>{B(0.5_x, pr)}),
                                        B(-0.625_x, -0.375_x, pr));

            // A physical argument of 5 maps to 1/2 on [2,6].
            const BoxDomainType domain{IntervalDomainType(2, 6)};
            const Vector<A> physical{A(5u, pr)};
            check_value(ScaledFunctionPatchDetail::evaluate_physical_unchecked(model, domain, physical),
                        F(-0.5_x, pr));
            const Vector<M> components{model, M::coordinate(1u, 0u, policy)};
            const auto normalized_values = evaluate(components, point);
            static_assert(Same<std::remove_cvref_t<decltype(normalized_values)>, Vector<R>>);
            ARIADNE_TESTING_EXPECT_EQUAL(normalized_values.size(), 2u);
            check_value(normalized_values[0u], F(-0.5_x, pr));
            check_value(normalized_values[1u], F(0.5_x, pr));
            const Vector<B> bounds_point{B(0.5_x, pr)};
            const auto validated_values = evaluate(components, bounds_point);
            ARIADNE_TESTING_EXPECT_EQUAL(validated_values.size(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(validated_values[0u], B(-0.625_x, -0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(validated_values[1u], B(0.5_x, pr));
            const auto empty_models = M::zeros(0u, 1u, policy);
            const auto empty_validated = evaluate(empty_models, bounds_point);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_validated.size(), 0u);
            ARIADNE_TESTING_PROVE(empty_validated.zero_element().precision() == pr);
            const Vector<B> outside{B(2u, pr)};
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(components, outside));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(empty_models, outside));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(empty_models, Vector<B>(0u, pr)));
            const auto values = ScaledFunctionPatchDetail::evaluate_physical_unchecked(components, domain, physical);
            ARIADNE_TESTING_EXPECT_EQUAL(values.size(), 2u);
            check_value(values[0u], F(-0.5_x, pr));
            check_value(values[1u], F(0.5_x, pr));
            const auto empty = ScaledFunctionPatchDetail::evaluate_physical_unchecked(
                M::zeros(0u, 1u, policy), domain, physical);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
            ARIADNE_TESTING_PROVE(empty.zero_element().precision() == pr);
            const M constant = M::constant(0u, B(2u, pr), policy);
            check_value(evaluate(constant, Vector<A>(0u, pr)), F(2u, pr));
            const auto zero_argument = evaluate(Vector<M>{constant}, Vector<B>(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME(zero_argument[0u], B(2u, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(model, Vector<A>(0u, pr)));
            if constexpr (Same<F, FloatMP>) {
                const Vector<A> incompatible{A(0.5_x, MultiplePrecision(256u))};
                ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(model, incompatible));
            }
            ARIADNE_TESTING_PROVE(same(model, saved));
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Generic scalar arithmetic and the exact physical affine map use native precision.
    void test_patch_model_scalar_arithmetic() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using G = typename M::GenericNumericType;
            using E = typename M::ErrorType;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(1u, 0u, policy);
            const auto saved = x;
            const Vector<B> point{B(0.5_x, pr)};
            const G third{Rational(1, 3)};
            const B third_bounds(third, pr);
            const auto verify = [&](const M& result, const B& reference) {
                ARIADNE_TESTING_PROVE(refines(reference, evaluate(result, point)));
                ARIADNE_TESTING_PROVE(result.precision() == pr);
            };
            verify(x + third, point[0u] + third_bounds);
            verify(third + x, third_bounds + point[0u]);
            verify(x - third, point[0u] - third_bounds);
            verify(third - x, third_bounds - point[0u]);
            verify(x * third, point[0u] * third_bounds);
            verify(third * x, third_bounds * point[0u]);
            verify(x / third, point[0u] / third_bounds);
            verify(third / x.create_constant(2u), third_bounds / B(2u, pr));
            auto updated = x;
            updated += G(2);
            updated -= G(1);
            updated *= G(4);
            updated /= G(2);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(updated, point), B(3u, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(updated /= G(0));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(updated, point), B(3u, pr));

            const IntervalDomainType axis(2, 6);
            const M scaled = M::scaling(1u, 0u, axis, policy);
            const M normalized = unscale(scaled, axis);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(normalized, point), point[0u]);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(scale(x, axis), point), B(5u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(derivative(scaled, 0u) / rad(axis), point), B(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(antiderivative(x, 0u) * rad(axis), point), B(0.25_x, pr));
            auto uncertain = x;
            uncertain.set_error(E(F(0.125_x, pr)));
            const auto collapsed = unscale(uncertain, IntervalDomainType(3, 3));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(collapsed, point), B(0u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(collapsed.error().raw(), raw_zero);
            ARIADNE_TESTING_PROVE(same(x, saved));
            if constexpr (Same<F, FloatMP>) {
                const F non_dp = add(near, F(1u, pr), shft(F(1u, pr), -60));
                const G native_number = static_cast<G>(B(non_dp));
                ARIADNE_TESTING_EXPECT_SAME(evaluate(x.create_zero() + native_number, point), B(non_dp));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Exercise the existing ElementaryAlgebra type erasure with native models.
    void test_elementary_algebra_bridge() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using G = typename M::GenericNumericType;
            using A = ElementaryAlgebra<G>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            static_assert(AnElementaryAlgebraOver<M, G>);
            static_assert(AnElementaryAlgebraOver<M, typename M::NumericType>);
            const M x = M::coordinate(1u, 0u, policy);
            const Vector<B> point{B(0.5_x, pr)};
            const A wrapped(x);
            const auto check_model = [&](const A& result, const B& expected) {
                const M native = result.template extract<M>();
                ARIADNE_TESTING_EXPECT_SAME(evaluate(native, point), expected);
                ARIADNE_TESTING_PROVE(native.precision() == pr);
            };
            check_model(sqr(wrapped) + G(2), B(2.25_x, pr));
            check_model(G(2) - wrapped, B(1.5_x, pr));
            check_model(wrapped * G(2), B(1u, pr));
            check_model(wrapped / G(2), B(0.25_x, pr));
            check_model(min(wrapped, G(2)), B(0.5_x, pr));
            check_model(max(G(2), wrapped), B(2u, pr));
            check_model(wrapped.create_constant(G(3)), B(3u, pr));
            check_model(wrapped.create_zero(), B(0u, pr));
            const auto t = ValidatedScalarUnivariateFunction::coordinate();
            const auto function = sqr(t) + t;
            check_model(function.evaluate(wrapped), B(0.75_x, pr));
            ARIADNE_TESTING_PROVE(same(wrapped.template extract<M>(), x));
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Evaluate ordinary function handles on native normalized and scaled arguments.
    void test_generic_function_model_evaluation() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using G = typename M::GenericNumericType;
            using S = ValidatedScalarMultivariateFunction;
            using V = ValidatedVectorMultivariateFunction;
            using PolynomialModelEvaluationDetail::evaluate_function;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const auto enclosure = [](const auto& value) -> B {
                if constexpr (AnInterval<std::remove_cvref_t<decltype(value)>>) {
                    return B(cast_singleton(value));
                } else {
                    return B(value);
                }
            };
            const auto t = ValidatedScalarUnivariateFunction::coordinate();
            const M normalized = M::coordinate(1u, 0u, policy);
            const M univariate = evaluate_function(sqr(t) + t, normalized);
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(univariate, Vector<B>{B(0.5_x, pr)})), B(0.75_x, pr));
            ARIADNE_TESTING_PROVE(univariate.precision() == pr);

            const BoxDomainType domain{IntervalDomainType(2, 6), IntervalDomainType(-2, 2)};
            const auto arguments = M::scalings(domain, policy);
            const auto x = S::coordinate(2u, 0u);
            const auto y = S::coordinate(2u, 1u);
            const S scalar = sqr(x) + x * y;
            const V vector{x - y, sqr(y)};
            const M result = evaluate_function(scalar, arguments);
            const Vector<M> outputs = evaluate_function(vector, arguments);
            const Vector<B> point{B(0.5_x, pr), B(0.5_x, pr)};
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(result, point)), B(30u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(result.argument_size(), 2u);
            ARIADNE_TESTING_PROVE(result.precision() == pr);
            ARIADNE_TESTING_EXPECT_EQUAL(outputs.size(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(outputs[0u], point)), B(4u, pr));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(outputs[1u], point)), B(1u, pr));
            ARIADNE_TESTING_PROVE(outputs.zero_element().precision() == pr);
            const auto empty = evaluate_function(V::zeros(0u, 2u), arguments);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.zero_element().argument_size(), 2u);
            ARIADNE_TESTING_PROVE(empty.zero_element().precision() == pr);
            const auto constant = evaluate_function(S::constant(0u, G(3)), M::zeros(0u, 0u, policy));
            ARIADNE_TESTING_EXPECT_EQUAL(constant.argument_size(), 0u);
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(constant, Vector<B>(0u, pr))), B(3u, pr));
            ARIADNE_TESTING_PROVE(constant.precision() == pr);
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(arguments[0u], point)), B(5u, pr));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(arguments[1u], point)), B(1u, pr));
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedBoundsTaylorModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsTaylorModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalTaylorModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalTaylorModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Test vector constructors and exact-domain affine scaling at native precision.
    void test_vector_construction() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelVectorConstruction<M>);
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            const auto zeros = M::zeros(3u, 2u, policy);
            ARIADNE_TESTING_EXPECT_EQUAL(zeros.size(), 3u);
            for (SizeType i = 0u; i != zeros.size(); ++i) {
                ARIADNE_TESTING_EXPECT_EQUAL(zeros[i].argument_size(), 2u);
                ARIADNE_TESTING_EXPECT_SAME(evaluate(zeros[i], point), B(0u, pr));
            }
            const auto constants = M::constants(2u, Vector<B>{B(2, 3, pr), B(-1, pr)}, policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(constants[0u], point), B(2, 3, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(constants[1u], point), B(-1, pr));
            const auto coordinates = M::coordinates(2u, policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(coordinates[0u], point), point[0u]);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(coordinates[1u], point), point[1u]);

            const BoxDomainType box{IntervalDomainType(1, 5), IntervalDomainType(-2, 0)};
            const auto affine = M::scalings(box, policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(affine[0u], point), B(4u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(affine[1u], point), B(-1.25_x, pr));
            const M fixed = M::scaling(2u, 1u, IntervalDomainType(3, 3), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(fixed, point), B(3u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(fixed.degree(), 0u);
            const M unswept = M::scaling(2u, 0u, box[0u], GradedSweeper<F>(pr, 0u));
            ARIADNE_TESTING_EXPECT_EQUAL(unswept.degree(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(unswept.error().raw(), raw_zero);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(unswept, point), B(4u, pr));

            // Adjacent DP endpoints have a midpoint that is not DP representable.
            const FloatDP lo(1u, dp);
            const FloatDP hi = add(near, lo, FloatDP(ExactDouble(std::numeric_limits<double>::epsilon()), dp));
            const IntervalDomainType narrow(lo, hi);
            const M lifted = M::scaling(1u, 0u, narrow, policy);
            const Dyadic exact = hlf(Dyadic(lo) + Dyadic(hi));
            ARIADNE_TESTING_PROVE(refines(B(exact, pr), evaluate(lifted, Vector<B>{B(0u, pr)})));
            ARIADNE_TESTING_PROVE(refines(B(Dyadic(lo), pr), evaluate(lifted, Vector<B>{B(-1, pr)})));
            ARIADNE_TESTING_PROVE(refines(B(Dyadic(hi), pr), evaluate(lifted, Vector<B>{B(1u, pr)})));
            ARIADNE_TESTING_PROVE(lifted.precision() == pr);
            if constexpr (Same<F, FloatMP>) {
                ARIADNE_TESTING_EXPECT_SAME(evaluate(lifted, Vector<B>{B(0u, pr)}), B(exact, pr));
                const auto wrong = MultiplePrecision(256u);
                ARIADNE_TESTING_EXPECT_EXCEPTION(M::constants(2u, Vector<B>{B(1u, wrong)}, policy));
            }
            const auto empty = M::zeros(0u, 2u, policy);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.zero_element().argument_size(), 2u);
            ARIADNE_TESTING_PROVE(empty.zero_element().precision() == pr);
            const auto empty_constants = M::constants(2u, Vector<B>(0u, B(pr)), policy);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_constants.zero_element().argument_size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(M::coordinates(0u, policy).size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(M::scalings(BoxDomainType(0u), policy).size(), 0u);
            ARIADNE_TESTING_EXPECT_EXCEPTION(M::scaling(2u, 2u, box[0u], policy));
            ARIADNE_TESTING_EXPECT_EXCEPTION(M::scaling(2u, 0u, IntervalDomainType(2, 1), policy));
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Check powers, tensor composition, domain guards and uniform error propagation.
    void test_composition_and_powers() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = Error<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelComposition<M>);
            const M x = M::coordinate(1u, 0u, policy);
            const Vector<B> point{B(0.5_x, pr)};
            ARIADNE_TESTING_EXPECT_SAME(evaluate(pow(x, 0u), point), B(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(pow(x, 3u), point), B(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(pow(x, 2), point), B(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(pow(x, -1));

            const M a = M::coordinate(2u, 0u, policy);
            const M b = M::coordinate(2u, 1u, policy);
            const M polynomial = sqr(a) + a * b;
            const M half_x = hlf(x);
            const Vector<M> inner{half_x, -half_x};
            const M composed = compose(polynomial, inner);
            ARIADNE_TESTING_EXPECT_EQUAL(composed.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(composed, point), B(0u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(composed.error().raw(), raw_zero);

            M outer = sqr(x);
            outer.set_error(E(F(0.0625_x, pr)));
            M uncertain = half_x;
            uncertain.set_error(E(F(0.125_x, pr)));
            const M result = compose(outer, Vector<M>{uncertain});
            // ||(x^2)'|| <= 2 on [-1,1]; e_outer + 2*e_inner = 5/16.
            ARIADNE_TESTING_EXPECT_EQUAL(result.error().raw(), F(0.3125_x, pr));
            ARIADNE_TESTING_PROVE(refines(B(-0.046875_x, 0.203125_x, pr), evaluate(result, point)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(outer, Vector<M>{x + x}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(outer, inner));

            const M partial = partial_evaluate(polynomial, 1u, B(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(partial.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(partial, point), B(0.375_x, pr));
            const M singleton = partial_evaluate(outer, 0u, B(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(singleton.argument_size(), 0u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(singleton, Vector<B>(0u, B(pr))), B(0.1875_x, 0.3125_x, pr));
            const M lifted = compose(singleton, Vector<M>(0u, x));
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(lifted, point), B(0.1875_x, 0.3125_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(polynomial, 2u, B(0u, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(polynomial, 0u, B(-2, pr)));
            if constexpr (Same<F, FloatMP>) {
                const Sweeper<F> wrong = TrivialSweeper<F>(MultiplePrecision(256u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(compose(outer, Vector<M>{M::zero(1u, wrong)}));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Common vector substitution retains dimension, remainder and native precision.
    void test_vector_partial_evaluation() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using X = typename M::NumericType;
            using E = typename M::ErrorType;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const auto enclosure = [](const auto& value) -> B {
                if constexpr (AnInterval<std::remove_cvref_t<decltype(value)>>) {
                    return B(cast_singleton(value));
                } else {
                    return B(value);
                }
            };
            const M x = M::coordinate(2u, 0u, policy);
            const M y = M::coordinate(2u, 1u, policy);
            auto first = sqr(x) + x * y;
            first.set_error(E(F(0.125_x, pr)));
            const Vector<M> outer{first, y - x};
            const auto result = partial_evaluate(outer, 1u, X(0.25_x, pr));
            const Vector<B> point{B(0.5_x, pr)};
            ARIADNE_TESTING_EXPECT_EQUAL(result.size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(result[0u].argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(result[1u].argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(result[0u], point)), B(0.25_x, 0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(result[1u], point)), B(-0.25_x, pr));
            // Vector substitution must preserve the scalar result, including
            // its native allocation of uncertainty. Taylor's _acc can append
            // a constant via set_err or update it via add_err; those operations
            // need not allocate uncertainty identically across coefficient types.
            const M scalar_result = partial_evaluate(first, 1u, X(0.25_x, pr));
            ARIADNE_TESTING_PROVE(same(result[0u], scalar_result));
            const B constant_with_remainder =
                enclosure(result[0u][MultiIndex{0u}]) + B(-result[0u].error().raw(), result[0u].error().raw());
            if constexpr (Same<M, ChebyshevModel<typename M::Paradigm, typename M::CoefficientType>>) {
                ARIADNE_TESTING_EXPECT_EQUAL(result[0u].error().raw(), F(0.125_x, pr));
                ARIADNE_TESTING_EXPECT_SAME(constant_with_remainder, B(0.375_x, 0.625_x, pr));
            } else {
                ARIADNE_TESTING_EXPECT_SAME(constant_with_remainder, B(-0.125_x, 0.125_x, pr));
            }
            // Independent exact point enclosures, not just agreement with
            // the scalar path: f(t,1/4) = t^2 + t/4 +/- 1/8.
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(result[0u], Vector<B>{B(0u, pr)})),
                                        B(-0.125_x, 0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(result[0u], Vector<B>{B(-0.5_x, pr)})),
                                        B(0u, 0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(result[0u], Vector<B>{B(1u, pr)})),
                                        B(1.125_x, 1.375_x, pr));
            ARIADNE_TESTING_PROVE(result.zero_element().precision() == pr);
            ARIADNE_TESTING_EXPECT_EQUAL(outer[0u].argument_size(), 2u);
            ARIADNE_TESTING_PROVE(same(outer[0u], first));
            const auto constants = partial_evaluate(result, 0u, X(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(constants[0u].argument_size(), 0u);
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(constants[0u], Vector<B>(0u, pr))), B(0.25_x, 0.5_x, pr));

            const auto empty = partial_evaluate(M::zeros(0u, 2u, policy), 1u, X(0u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.zero_element().argument_size(), 1u);
            ARIADNE_TESTING_PROVE(empty.zero_element().precision() == pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(outer, 2u, X(0u, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(M::zeros(0u, 0u, policy), 0u, X(0u, pr)));
            // The physical vector patch also needs independent argument
            // embedding and Cartesian combination without changing basis.
            const auto lifted = embed(1u, outer, 1u);
            const Vector<B> lifted_point{B(-1, pr), B(0.5_x, pr), B(0.25_x, pr), B(1u, pr)};
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.zero_element().argument_size(), 4u);
            ARIADNE_TESTING_PROVE(lifted.zero_element().precision() == pr);
            ARIADNE_TESTING_PROVE(same(lifted[0u], embed(1u, first, 1u)));
            ARIADNE_TESTING_EXPECT_EQUAL(lifted[0u].error().raw(), first.error().raw());
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(lifted[0u], lifted_point)), B(0.25_x, 0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(lifted[1u], lifted_point)), B(-0.25_x, pr));
            const auto right = M::coordinates(1u, policy);
            const auto combined = combine(outer, right);
            const Vector<B> combined_point{B(0.5_x, pr), B(0.25_x, pr), B(-0.5_x, pr)};
            ARIADNE_TESTING_EXPECT_EQUAL(combined.size(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL(combined.zero_element().argument_size(), 3u);
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(combined[0u], combined_point)), B(0.25_x, 0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(combined[1u], combined_point)), B(-0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(combined[2u], combined_point)), B(-0.5_x, pr));
            const auto empty_left = M::zeros(0u, 2u, policy);
            const auto empty_right = M::zeros(0u, 1u, policy);
            const auto empty_lifted = embed(1u, empty_left, 1u);
            const auto empty_combined = combine(empty_left, empty_right);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_lifted.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_lifted.zero_element().argument_size(), 4u);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_combined.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_combined.zero_element().argument_size(), 3u);
            ARIADNE_TESTING_PROVE(empty_combined.zero_element().precision() == pr);
            if constexpr (Same<F, FloatMP>) {
                const Sweeper<F> other_policy = TrivialSweeper<F>(MultiplePrecision(80u));
                const auto other_empty = M::zeros(0u, 1u, other_policy);
                ARIADNE_TESTING_EXPECT_EXCEPTION(combine(empty_left, other_empty));
                ARIADNE_TESTING_EXPECT_EXCEPTION(combine(outer, other_empty));
            }
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(combine(empty_left, right)[0u], combined_point)), B(-0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(combine(outer, empty_right)[0u], combined_point)), B(0.25_x, 0.5_x, pr));
            const auto zero_arity = combine(M::zeros(0u, 0u, policy), right);
            ARIADNE_TESTING_EXPECT_EQUAL(zero_arity.zero_element().argument_size(), 1u);
            ARIADNE_TESTING_PROVE(same(zero_arity[0u], right[0u]));
            ARIADNE_TESTING_PROVE(same(outer[0u], first));
            const auto checked = first.checked_partial_evaluate(1u, B(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(enclosure(evaluate(checked, point)), B(0.25_x, 0.5_x, pr));
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedBoundsTaylorModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsTaylorModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalTaylorModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalTaylorModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Check selectable composition bounds and the shared vector domain certificate.
    void test_checked_composition() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(1u, 0u, policy);
            // 1/2*(x+1/2)^2-1 has image [-1,1/8]. The native coefficient
            // norm cannot certify the lower bound; Bernstein can at depth two.
            const M inside = hlf(sqr(x + B(0.5_x, pr))) - B(1u, pr);
            const Vector<M> input{inside};
            const BoundingPolicy intersection({BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein});
            const Vector<B> point{B(0.5_x, pr)};
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(x, input));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x.checked_compose(input, std::nullopt));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x.checked_compose(input, std::nullopt, 1u));
            for (const BoundingSelection& method: {BoundingSelection(BoundingMethod::Bernstein),
                                                   BoundingSelection((BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein}))),
                                                   BoundingSelection(BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein}))}) {
                const M scalar_result = x.checked_compose(input, method, 2u);
                ARIADNE_TESTING_EXPECT_SAME(evaluate(scalar_result, point), B(-0.5_x, pr));
                const Vector<M> outer{x, sqr(x)};
                const auto vector_result = checked_compose_vector(outer, input, method, 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(vector_result.size(), 2u);
                ARIADNE_TESTING_EXPECT_SAME(evaluate(vector_result[0u], point), B(-0.5_x, pr));
                ARIADNE_TESTING_EXPECT_SAME(evaluate(vector_result[1u], point), B(0.25_x, pr));
                const List<M> sequence{inside};
                ARIADNE_TESTING_PROVE(same(x.checked_compose(sequence, method, 2u), scalar_result));
            }
            M outside = inside;
            outside.set_error(Error<F>(F(0.125_x, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x.checked_compose(Vector<M>{outside}, (BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})), 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x.checked_compose(Vector<M>{outside}, intersection, 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(Vector<M>{x, sqr(x)}, Vector<M>{outside}, intersection, 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(Vector<M>{x, sqr(x)}, Vector<M>{outside}, (BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})), 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x.checked_compose(Vector<M>(0u, x)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(checked_compose_vector(Vector<M>(0u, x), input));

            // Native vector composition uses one certificate, including
            // when only the output prototype carries the outer dimension.
            const Vector<M> outer{x, sqr(x)};
            const Vector<M> valid{hlf(x)};
            const auto native_result = compose(outer, valid);
            const auto ordinary_result = checked_compose_vector(outer, valid, std::nullopt);
            ARIADNE_TESTING_PROVE(same(ordinary_result[0u], native_result[0u]));
            ARIADNE_TESTING_PROVE(same(ordinary_result[1u], native_result[1u]));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x.checked_compose(valid, std::nullopt, 1u));
            ARIADNE_TESTING_EXPECT_EQUAL(native_result.size(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(native_result[0u], point), B(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(native_result[1u], point), B(0.0625_x, pr));
            ARIADNE_TESTING_PROVE(same(native_result[0u], compose(outer[0u], valid)));
            ARIADNE_TESTING_PROVE(same(native_result[1u], compose(outer[1u], valid)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(outer, input));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(outer, Vector<M>{outside}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(outer, Vector<M>(0u, x)));
            const auto empty_outer = M::zeros(0u, 1u, policy);
            const auto inner_coordinate = M::coordinate(2u, 1u, policy);
            const auto empty_result = compose(empty_outer, Vector<M>{inner_coordinate});
            ARIADNE_TESTING_EXPECT_EQUAL(empty_result.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_result.zero_element().argument_size(), 2u);
            ARIADNE_TESTING_PROVE(empty_result.zero_element().precision() == pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(empty_outer, input));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(empty_outer, Vector<M>(0u, x)));

            const M constant_model = M::constant(0u, B(2, 3, pr), policy);
            const M lifted = constant_model.checked_compose(Vector<M>(0u, x), (BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(lifted, point), B(2, 3, pr));
            const auto lifted_vector = compose(Vector<M>{constant_model}, Vector<M>(0u, x));
            ARIADNE_TESTING_EXPECT_EQUAL(lifted_vector[0u].argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(lifted_vector[0u], point), B(2, 3, pr));
            if constexpr (Same<F, FloatMP>) {
                const Sweeper<F> wrong = TrivialSweeper<F>(MultiplePrecision(256u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(compose(empty_outer, Vector<M>{M::coordinate(1u, 0u, wrong)}));
                ARIADNE_TESTING_EXPECT_EXCEPTION(x.checked_compose(Vector<M>{M::coordinate(1u, 0u, wrong)}, (BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})), 2u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(constant_model.checked_compose(Vector<M>(0u, M::zero(1u, wrong))));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Verify native calculus, the zero anchor and the distinction between polynomial and checked differentiation.
    void test_calculus() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = Error<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelCalculus<M>);
            const M x = M::coordinate(2u, 0u, full);
            const M y = M::coordinate(2u, 1u, full);
            const M polynomial = sqr(x) + x * y;
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            const Vector<B> anchor{B(0u, pr), B(-0.25_x, pr)};
            const Vector<B> negative_point{B(-0.5_x, pr), B(-0.25_x, pr)};
            ARIADNE_TESTING_EXPECT_SAME(evaluate(polynomial.checked_derivative(0u), point), B(0.75_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(polynomial.checked_derivative(1u), point), B(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(antiderivative(x * y, 0u), point), B(-0.03125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(antiderivative(x * y, 0u), anchor), B(0u, pr));
            const M cubic_integral = antiderivative(sqr(x), 0u);
            const B exact_sample = B(1u, pr) / B(24u, pr);
            ARIADNE_TESTING_PROVE(refines(exact_sample, evaluate(cubic_integral, point)));
            ARIADNE_TESTING_PROVE(refines(-exact_sample, evaluate(cubic_integral, negative_point)));
            ARIADNE_TESTING_EXPECT_EQUAL(cubic_integral.error().raw(), raw_zero);
            ARIADNE_TESTING_EXPECT_EQUAL(cubic_integral.argument_size(), 2u);
            ARIADNE_TESTING_PROVE(cubic_integral.precision() == pr);

            M uncertain = x;
            uncertain.set_error(E(F(0.125_x, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(uncertain.checked_derivative(0u));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(uncertain.polynomial_derivative(0u), point), B(1u, pr));
            const M integral = antiderivative(uncertain, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(integral.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_PROVE(refines(B(0.0625_x, 0.1875_x, pr), evaluate(integral, point)));
            ARIADNE_TESTING_PROVE(refines(B(0.0625_x, 0.1875_x, pr), evaluate(integral, negative_point)));
            ARIADNE_TESTING_EXPECT_EQUAL(uncertain.error().raw(), F(0.125_x, pr));

            const M coefficient_uncertainty = x * B(2u, 3u, pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION(coefficient_uncertainty.checked_derivative(0u));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(coefficient_uncertainty.polynomial_derivative(0u), point), B(2u, 3u, pr));
            auto limited = x;
            limited.set_properties(GradedSweeper<F>(pr, 1u));
            const M swept_integral = antiderivative(limited, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(swept_integral.degree(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(swept_integral.error().raw(), F(0.25_x, pr));
            ARIADNE_TESTING_PROVE(refines(B(0.125_x, pr), evaluate(swept_integral, point)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(derivative(x, 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x.checked_derivative(2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(antiderivative(x, 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(antiderivative(M::zero(0u, full), 0u));
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Verify native polynomial gradients and the exact-polynomial certificate.
    void test_gradient() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelGradient<M>);
            const M x = M::coordinate(2u, 0u, full);
            const M y = M::coordinate(2u, 1u, full);
            M polynomial = sqr(x) + x * y;
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            const auto result = gradient(polynomial, point);
            ARIADNE_TESTING_EXPECT_EQUAL(result.size(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(result[0u], B(0.75_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(result[1u], B(0.5_x, pr));
            const Vector<B> subbox{B(0.25_x, 0.5_x, pr), B(-0.25_x, 0u, pr)};
            const auto checked = polynomial.checked_gradient(subbox);
            ARIADNE_TESTING_EXPECT_SAME(checked[0u], B(0.25_x, 1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(checked[1u], B(0.25_x, 0.5_x, pr));
            ARIADNE_TESTING_PROVE(checked[0u].precision() == pr);
            ARIADNE_TESTING_PROVE(checked[1u].precision() == pr);

            // A stricter stored policy must not sweep the polynomial derivative.
            polynomial.set_properties(GradedSweeper<F>(pr, 0u));
            const auto unswept = polynomial.checked_gradient(point);
            ARIADNE_TESTING_EXPECT_SAME(unswept[0u], result[0u]);
            ARIADNE_TESTING_EXPECT_SAME(unswept[1u], result[1u]);
            ARIADNE_TESTING_EXPECT_EQUAL(polynomial.degree(), 2u);
            polynomial.set_error(Error<F>(F(0.125_x, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial.checked_gradient(point));
            const auto part = polynomial.polynomial_gradient(point);
            ARIADNE_TESTING_EXPECT_SAME(part[0u], result[0u]);
            ARIADNE_TESTING_EXPECT_SAME(part[1u], result[1u]);
            ARIADNE_TESTING_EXPECT_EQUAL(polynomial.error().raw(), F(0.125_x, pr));
            const M uncertain = x * B(2u, 3u, pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION(uncertain.checked_gradient(point));
            const auto uncertain_part = uncertain.polynomial_gradient(point);
            ARIADNE_TESTING_EXPECT_SAME(uncertain_part[0u], B(2u, 3u, pr));
            ARIADNE_TESTING_EXPECT_SAME(uncertain_part[1u], B(0u, pr));

            const Vector<B> outside{B(1.25_x, pr), B(0u, pr)};
            ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial.polynomial_gradient(outside));
            const auto external = polynomial.unchecked_polynomial_gradient(outside);
            ARIADNE_TESTING_EXPECT_SAME(external[0u], B(2.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(external[1u], B(1.25_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial.unchecked_polynomial_gradient(Vector<B>{B(0u, pr)}));
            const auto empty = M::constant(0u, B(2u, pr), full).checked_gradient(Vector<B>(0u, B(pr)));
            ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
            if constexpr (Same<F, FloatMP>) {
                const auto wrong = MultiplePrecision(256u);
                ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial.polynomial_gradient(Vector<B>(2u, B(0u, wrong))));
                ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial.unchecked_polynomial_gradient(Vector<B>(2u, B(0u, wrong))));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Verify selectable bounds independently of the stored basis and policy.
    void test_selectable_bounding() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using R = typename M::RangeType;
            using Axis = Interval<F>;
            using Subbox = Box<Axis>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelSelectableRange<M>);
            const M x = M::coordinate(1u, 0u, full);
            M quadratic = sqr(x);
            quadratic.set_error(Error<F>(F(0.125_x, pr)));
            const M saved = quadratic;
            const Subbox centred(1u, Axis(-0.5_x, 0.5_x, pr));
            const Subbox singleton(1u, Axis(0.5_x, 0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Chebyshev), quadratic.range());
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Bernstein, 0u), R(-1.125_x, 1.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Bernstein, 1u), R(-0.125_x, 1.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(centred, BoundingMethod::Chebyshev), R(-0.125_x, 0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(centred, (BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})), 1u), R(-0.125_x, 0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(singleton, BoundingMethod::Chebyshev), R(0.125_x, 0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(singleton, BoundingMethod::Bernstein, 3u), R(0.125_x, 0.375_x, pr));
            ARIADNE_TESTING_PROVE(refines(quadratic.range((BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})), 1u), quadratic.range()));
            ARIADNE_TESTING_PROVE(same(quadratic, saved));

            const M a = M::coordinate(2u, 0u, full);
            const M b = M::coordinate(2u, 1u, full);
            const M sum = sqr(a) + sqr(b);
            ARIADNE_TESTING_EXPECT_SAME(sum.range(BoundingMethod::Bernstein, 0u), R(-2, 2, pr));
            ARIADNE_TESTING_EXPECT_SAME(sum.range(BoundingMethod::Bernstein, 1u), R(-1, 2, pr));
            ARIADNE_TESTING_EXPECT_SAME(sum.range(BoundingMethod::Bernstein, 2u), R(0, 2, pr));
            const Subbox degenerate{Axis(0.5_x, 0.5_x, pr), Axis(-1, 1, pr)};
            ARIADNE_TESTING_EXPECT_SAME(sum.range(degenerate, BoundingMethod::Bernstein, 1u), R(0.25_x, 1.25_x, pr));

            M uncertain = sqr(x) * B(2, 3, pr);
            uncertain.set_error(Error<F>(F(0.125_x, pr)));
            const auto initial = uncertain.range(BoundingMethod::Bernstein, 0u);
            const auto split_range = uncertain.range(BoundingMethod::Bernstein, 2u);
            ARIADNE_TESTING_PROVE(refines(split_range, initial));
            ARIADNE_TESTING_PROVE(refines(R(-0.125_x, 3.125_x, pr), split_range));

            const M constant_model = M::constant(0u, B(2, 3, pr), full);
            ARIADNE_TESTING_EXPECT_SAME(constant_model.range((BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})), 2u), R(2, 3, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(BoundingMethod::Chebyshev, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(static_cast<BoundingMethod>(99)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(Subbox(2u, Axis(-1, 1, pr)), BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(Subbox(1u, Axis(-1, 2, pr)), BoundingMethod::Chebyshev));
            if constexpr (Same<F, FloatMP>) {
                const auto fine = MultiplePrecision(256u);
                const F point = div(near, F(1u, fine), F(3u, fine));
                const auto enclosure = cast_singleton(x.range(Subbox(1u, Axis(point, point)), (BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})), 1u));
                ARIADNE_TESTING_PROVE(enclosure.precision() == pr);
                ARIADNE_TESTING_PROVE(refines(B(B(point), pr), enclosure));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Restriction, splitting and embedding preserve native coefficients and error semantics.
    void test_domain_operations() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using R = typename M::RangeType;
            using Axis = Interval<F>;
            using Subbox = Box<Axis>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelDomainOperations<M>);
            const M x = M::coordinate(2u, 0u, full);
            const M y = M::coordinate(2u, 1u, full);
            M model = sqr(x) + x * y + y;
            model.set_error(Error<F>(F(0.125_x, pr)));
            // A stricter stored policy must not spend an extra sweeping
            // budget during a coordinate change or structural embedding.
            model.set_properties(GradedSweeper<F>(pr, 1u));
            const M saved = model;
            const Subbox unit(2u, Axis(-1, 1, pr));
            const Subbox proper{Axis(-0.5_x, 1, pr), Axis(-0.25_x, 0.25_x, pr)};
            const Subbox fixed{Axis(0.5_x, 0.5_x, pr), Axis(-1, 1, pr)};
            const Vector<B> point{B(0.5_x, pr), B(-0.5_x, pr)};
            const M restricted = restriction(model, proper);
            const Vector<B> mapped{B(0.625_x, pr), B(-0.125_x, pr)};
            ARIADNE_TESTING_EXPECT_SAME(evaluate(restricted, point), evaluate(model, mapped));
            ARIADNE_TESTING_EXPECT_EQUAL(restricted.degree(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(restricted.error().raw(), model.error().raw());
            ARIADNE_TESTING_PROVE(restricted.properties().hard_degree_cap().has_value());
            ARIADNE_TESTING_EXPECT_SAME(restricted.range(), model.range(proper, BoundingMethod::Chebyshev));
            ARIADNE_TESTING_PROVE(same(model.restriction(unit), model));
            const M fixed_model = model.restriction(fixed);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(fixed_model, point),
                                        evaluate(model, Vector<B>{B(0.5_x, pr), B(-0.5_x, pr)}));
            ARIADNE_TESTING_EXPECT_EQUAL(fixed_model.error().raw(), model.error().raw());
            ARIADNE_TESTING_EXPECT_EQUAL(fixed_model.degree(), 1u);

            const auto halves = split(model, 0u);
            const M middle = split(model, 0u, SplitPart::MIDDLE);
            const Vector<B> lower_point{B(-0.25_x, pr), point[1u]};
            const Vector<B> upper_point{B(0.75_x, pr), point[1u]};
            const Vector<B> middle_point{B(0.25_x, pr), point[1u]};
            ARIADNE_TESTING_EXPECT_SAME(evaluate(halves.first, point), evaluate(model, lower_point));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(halves.second, point), evaluate(model, upper_point));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(middle, point), evaluate(model, middle_point));
            ARIADNE_TESTING_EXPECT_EQUAL(halves.first.error().raw(), model.error().raw());
            ARIADNE_TESTING_EXPECT_EQUAL(halves.second.error().raw(), model.error().raw());
            ARIADNE_TESTING_EXPECT_EQUAL(middle.error().raw(), model.error().raw());
            const M split_second = split(model, 1u, SplitPart::UPPER);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(split_second, point),
                                        evaluate(model, Vector<B>{point[0u], B(0.25_x, pr)}));

            const M lifted = embed(1u, model, 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.argument_size(), 5u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.degree(), model.degree());
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.number_of_nonzeros(), model.number_of_nonzeros());
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.error().raw(), model.error().raw());
            ARIADNE_TESTING_PROVE(lifted.properties().hard_degree_cap().has_value());
            ARIADNE_TESTING_EXPECT_SAME((lifted[MultiIndex{0u, 1u, 1u, 0u, 0u}]), (model[MultiIndex{1u, 1u}]));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(lifted, Vector<B>{B(-1, pr), point[0u], point[1u], B(1, pr), B(0, pr)}),
                                        evaluate(model, point));
            ARIADNE_TESTING_EXPECT_SAME(lifted.range(), model.range());
            ARIADNE_TESTING_PROVE(same(embed(0u, model, 0u), model));
            ARIADNE_TESTING_PROVE(same(model, saved));

            M constant_model = M::constant(0u, B(2, 3, pr), full);
            constant_model.set_error(Error<F>(F(0.125_x, pr)));
            ARIADNE_TESTING_PROVE(same(constant_model.restriction(Subbox(0u, Axis(-1, 1, pr))), constant_model));
            const M lifted_constant = embed(1u, constant_model, 1u);
            ARIADNE_TESTING_EXPECT_SAME(lifted_constant.range(), R(1.875_x, 3.125_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(split(constant_model, 0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(split(model, 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(split(model, 0u, static_cast<SplitPart>(99)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(model.restriction(Subbox(1u, Axis(-1, 1, pr))));
            ARIADNE_TESTING_EXPECT_EXCEPTION(model.restriction(Subbox(2u, Axis(-1, 2, pr))));
            ARIADNE_TESTING_EXPECT_EXCEPTION(model.restriction(Subbox(2u, Axis(1, -1, pr))));
            if constexpr (Same<F, FloatMP>) {
                const auto fine = MultiplePrecision(256u);
                const F sample = div(near, F(1u, fine), F(3u, fine));
                const M coordinate = M::coordinate(1u, 0u, full);
                const M sample_model = coordinate.restriction(Subbox(1u, Axis(sample, sample)));
                ARIADNE_TESTING_PROVE(sample_model.precision() == pr);
                ARIADNE_TESTING_PROVE(refines(B(B(sample), pr), evaluate(sample_model, Vector<B>{B(0u, pr)})));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Embed the remainder and abstract variables with the shared structural kernel.
    void test_reconditioning() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using C = typename M::CoefficientType;
            const auto pr = raw_zero.precision();
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelReconditioning<M>);
            typename M::PolynomialType native(2u, pr);
            native.set_coefficient(MultiIndex{0u, 0u}, C(2u, pr));
            native.set_coefficient(MultiIndex{2u, 0u}, C(1u, pr));
            native.set_coefficient(MultiIndex{0u, 1u}, C(3u, pr));
            native.set_coefficient(MultiIndex{1u, 1u}, C(-2, pr));
            M model(native, Error<F>(F(0.125_x, pr)), full);
            model.set_properties(GradedSweeper<F>(pr, 0u));
            const M saved = model;
            const M lifted = embed_error(model);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.argument_size(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.error().raw(), raw_zero);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.degree(), 2u);
            ARIADNE_TESTING_EXPECT_SAME((lifted[MultiIndex{0u, 0u, 1u}]), C(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME((lifted[MultiIndex{2u, 0u, 0u}]), C(1u, pr));
            ARIADNE_TESTING_PROVE(lifted.properties().hard_degree_cap().has_value());
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            const Vector<B> uncertain_point{point[0u], point[1u], B(-1, 1, pr)};
            ARIADNE_TESTING_EXPECT_SAME(evaluate(lifted, uncertain_point), evaluate(model, point));
            ARIADNE_TESTING_PROVE(same(discard_variables(lifted, {2u}), model));
            ARIADNE_TESTING_PROVE(same(discard_variables(model, {}), model));

            // T2 is not zero at zero. Abstract it rather than evaluating it at zero.
            const M abstracted = discard_variables(model, {0u});
            ARIADNE_TESTING_EXPECT_EQUAL(abstracted.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(abstracted.error().raw(), F(3.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME((abstracted[MultiIndex{0u}]), C(2u, pr));
            ARIADNE_TESTING_EXPECT_SAME((abstracted[MultiIndex{1u}]), C(3u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(abstracted.degree(), 1u);
            ARIADNE_TESTING_PROVE(refines(evaluate(model, point), evaluate(abstracted, Vector<B>{point[1u]})));
            const M all = discard_variables(model, {0u, 1u});
            ARIADNE_TESTING_EXPECT_EQUAL(all.argument_size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(all.error().raw(), F(6.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(all, Vector<B>(0u, B(pr))), B(-4.125_x, 8.125_x, pr));
            // Mixed terms depending on multiple discarded axes are charged once.
            const M uncertain = M::coordinate(1u, 0u, full) * B(-3, 2, pr);
            const M abstracted_uncertain = discard_variables(uncertain, {0u});
            ARIADNE_TESTING_EXPECT_EQUAL(abstracted_uncertain.error().raw(), F(3u, pr));
            const M zero_dimensional = M::constant(0u, B(2u, pr), full).create_ball(Error<F>(F(0.25_x, pr)));
            const M embedded_constant = embed_error(zero_dimensional);
            ARIADNE_TESTING_EXPECT_EQUAL(embedded_constant.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(embedded_constant, Vector<B>{B(1u, pr)}), B(0.25_x, pr));
            ARIADNE_TESTING_PROVE(same(discard_variables(embedded_constant, {0u}), zero_dimensional));
            ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(model, {1u, 0u}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(model, {0u, 0u}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(model, {2u}));
            ARIADNE_TESTING_PROVE(same(model, saved));
            ARIADNE_TESTING_PROVE(abstracted.precision() == pr);
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Independently certify the exact binary64 legacy absolute approximant.
    void test_absolute_unit_certificate() {
        using M = ValidatedBoundsTaylorModelDP;
        using B = FloatDPBounds;
        const Sweeper<FloatDP> full = TrivialSweeper<FloatDP>(dp);
        const M t = M::coordinate(1u, 0u, full);
        const M square = sqr(t);
        const auto& coefficients = PolynomialModelOrderDetail::absolute_unit_coefficients();
        M residual = t.create_constant(B(Dyadic(coefficients.back()), dp));
        for (SizeType k = coefficients.size() - 1u; k != 0u; --k) {
            residual = residual * square + B(Dyadic(coefficients[k - 1u]), dp);
        }
        residual = residual - t;
        const Box<Interval<FloatDP>> positive{Interval<FloatDP>(0, 1, dp)};
        const B bound(cast_singleton(residual.range(positive, BoundingMethod::Bernstein, 5u)));
        const FloatDP target(Dyadic(PolynomialModelOrderDetail::absolute_unit_error()), dp);
        ARIADNE_TESTING_PROVE(bound.lower_raw() >= -target);
        ARIADNE_TESTING_PROVE(bound.upper_raw() <= target);
    }

    //! \brief Qualify common pointwise order operations in both stored bases.
    void test_ordinary_order_dispatch() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using B = typename M::ValidatedNumericType;
            using X = typename M::NumericType;
            using O = AlgebraOperations<M>;
            using PolynomialModelOrderDetail::native_scalar;
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelOrderOperations<M>);
            const auto scalar = [&](const B& value) { return native_scalar<M>(value); };
            const M x = M::coordinate(1u, 0u, full);
            const M positive = x + scalar(B(2u, pr));
            const M negative = x - scalar(B(2u, pr));
            ARIADNE_TESTING_PROVE(same(abs(positive), positive));
            ARIADNE_TESTING_PROVE(same(abs(negative), -negative));
            ARIADNE_TESTING_PROVE(same(min(positive, negative), negative));
            ARIADNE_TESTING_PROVE(same(max(negative, positive), positive));
            ARIADNE_TESTING_PROVE(same(O::apply(Abs{}, positive), positive));
            const X zero = scalar(B(0u, pr));
            M uncertain = x;
            uncertain.set_error(typename M::ErrorType(F(0.125_x, pr)));
            const M saved = uncertain;
            const M magnitude = abs(uncertain);
            const M low = min(uncertain, -uncertain);
            const M high = max(uncertain, -uncertain);
            const M scalar_min = O::apply(Min{}, uncertain, zero);
            const M scalar_max = O::apply(Max{}, zero, uncertain);
            ARIADNE_TESTING_PROVE(same(O::apply(Max{}, uncertain, -uncertain), high));
            ARIADNE_TESTING_PROVE(same(O::apply(Min{}, uncertain, -uncertain), low));
            const auto value_at = [](const M& model, const Vector<B>& point) -> B {
                const auto value = evaluate(model, point);
                if constexpr (Same<decltype(value), const B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            for (ExactDouble sample: {-1.0_x, -0.5_x, 0.0_x, 0.5_x, 1.0_x}) {
                const Vector<B> point{B(sample, pr)};
                const B input = value_at(uncertain, point);
                ARIADNE_TESTING_PROVE(refines(abs(input), value_at(magnitude, point)));
                ARIADNE_TESTING_PROVE(refines(min(input, -input), value_at(low, point)));
                ARIADNE_TESTING_PROVE(refines(max(input, -input), value_at(high, point)));
                ARIADNE_TESTING_PROVE(refines(min(input, B(0u, pr)), value_at(scalar_min, point)));
                ARIADNE_TESTING_PROVE(refines(max(B(0u, pr), input), value_at(scalar_max, point)));
            }
            ARIADNE_TESTING_PROVE(magnitude.precision() == pr);
            ARIADNE_TESTING_PROVE(same(uncertain, saved));
            ARIADNE_TESTING_EXPECT_EXCEPTION(min(x, M::zero(2u, full)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(max(x, M::zero(2u, full)));
            if constexpr (Same<F, FloatMP>) {
                const M wrong = M::zero(1u, TrivialSweeper<F>(MultiplePrecision(256u)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(min(x, wrong));
                ARIADNE_TESTING_EXPECT_EXCEPTION(max(x, wrong));
            }
        };
        check.template operator()<ValidatedTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsTaylorModelDP>(dp);
        check.template operator()<ValidatedIntervalTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsChebyshevModelDP>(dp);
        check.template operator()<ValidatedIntervalChebyshevModelDP>(dp);
        const MultiplePrecision pr(128u);
        check.template operator()<ValidatedTaylorModelMP>(pr);
        check.template operator()<ValidatedBoundsTaylorModelMP>(pr);
        check.template operator()<ValidatedIntervalTaylorModelMP>(pr);
        check.template operator()<ValidatedBoundsChebyshevModelMP>(pr);
        check.template operator()<ValidatedIntervalChebyshevModelMP>(pr);
    }

    //! \brief Export a physical monomial enclosure without reinterpreting native modes.
    void test_physical_polynomial_export() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using B = typename M::ValidatedNumericType;
            using X = typename M::NumericType;
            using E = typename M::ErrorType;
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            using PolynomialModelOrderDetail::native_scalar;
            const auto scalar = [](const B& value) { return native_scalar<M>(value); };
            const auto as_bounds = [](const auto& value) -> B {
                if constexpr (Same<std::remove_cvref_t<decltype(value)>, B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            const auto physical_value = [&](const auto& polynomial, const Vector<B>& point) {
                Vector<X> native(point.size(), scalar(point.zero_element()));
                for (SizeType i = 0u; i != point.size(); ++i) {
                    native[i] = scalar(point[i]);
                }
                return as_bounds(evaluate(polynomial, native));
            };

            // T2(s)=2*s^2-1; a monomial reinterpretation of its native
            // coefficient would incorrectly give s^2 at the origin.
            const M coordinate = M::coordinate(1u, 0u, full);
            M model = sqr(coordinate) * scalar(B(2u, pr)) - scalar(B(1u, pr));
            model.set_error(E(F(0.125_x, pr)));
            const M saved = model;
            const BoxDomainType domain{
                {2, 6}
            };
            const auto polynomial = ScaledFunctionPatchDetail::physical_polynomial(model, domain);
            ARIADNE_TESTING_EXPECT_SAME(physical_value(polynomial, Vector<B>{B(4u, pr)}), B(-1.125_x, -0.875_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(physical_value(polynomial, Vector<B>{B(5u, pr)}), B(-0.625_x, -0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(physical_value(polynomial, Vector<B>{B(6u, pr)}), B(0.875_x, 1.125_x, pr));
            if constexpr (requires { model.monomial_expansion_enclosure(); }) {
                static_assert(Same<decltype(model.expansion()), const typename M::ExpansionType&>);
                const auto monomial = model.monomial_expansion_enclosure();
                const MultivariatePolynomial<B> normalized(monomial);
                ARIADNE_TESTING_EXPECT_SAME(evaluate(normalized, Vector<B>{B(0u, pr)}), B(-1, pr));
                ARIADNE_TESTING_EXPECT_SAME(as_bounds(model[MultiIndex{2u}]), B(1u, pr));
                ARIADNE_TESTING_EXPECT_EQUAL(monomial.argument_size(), 1u);
            }
            ARIADNE_TESTING_PROVE(same(model, saved));
            ARIADNE_TESTING_PROVE(polynomial.zero_coefficient().precision() == pr);

            const BoxDomainType degenerate{
                {4, 4}
            };
            const auto fixed = ScaledFunctionPatchDetail::physical_polynomial(model, degenerate);
            ARIADNE_TESTING_EXPECT_SAME(physical_value(fixed, Vector<B>{B(4u, pr)}), B(-1.125_x, -0.875_x, pr));

            // Non-dyadic inverse scaling must remain outward at native precision.
            const BoxDomainType non_dyadic{
                {1, 4}
            };
            const auto converted = ScaledFunctionPatchDetail::physical_polynomial(model, non_dyadic);
            const Vector<B> point{B(2u, pr)};
            const B exact_value = B(Rational(-7, 9), pr) + B(-0.125_x, 0.125_x, pr);
            ARIADNE_TESTING_PROVE(refines(exact_value, physical_value(converted, point)));

            const BoxDomainType empty_domain(0u);
            const auto constant = M::constant(0u, scalar(B(3u, pr)), full);
            const auto constant_export = ScaledFunctionPatchDetail::physical_polynomial(constant, empty_domain);
            ARIADNE_TESTING_EXPECT_SAME(physical_value(constant_export, Vector<B>(0u, B(pr))), B(3u, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(ScaledFunctionPatchDetail::physical_polynomial(model, empty_domain));
            const M uncertain = coordinate * scalar(B(2u, 3u, pr));
            const auto uncertain_export = ScaledFunctionPatchDetail::physical_polynomial(uncertain, domain);
            ARIADNE_TESTING_PROVE(refines(B(1u, 1.5_x, pr), physical_value(uncertain_export, Vector<B>{B(5u, pr)})));
        };
        // Raw coefficients keep their uncertainty in the uniform remainder.
        // Test the explicit export path on the enclosure-valued backends.
        check.template operator()<ValidatedBoundsTaylorModelDP>(dp);
        check.template operator()<ValidatedIntervalTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsChebyshevModelDP>(dp);
        check.template operator()<ValidatedIntervalChebyshevModelDP>(dp);
        const MultiplePrecision pr(128u);
        check.template operator()<ValidatedBoundsTaylorModelMP>(pr);
        check.template operator()<ValidatedIntervalTaylorModelMP>(pr);
        check.template operator()<ValidatedBoundsChebyshevModelMP>(pr);
        check.template operator()<ValidatedIntervalChebyshevModelMP>(pr);
    }

    //! \brief Qualify the common physical-coordinate evaluation and gradient kernels.
    //! \details Exercise the actual scaled-patch implementation helpers before
    //! instantiating the remaining legacy polymorphic patch interfaces.
    void test_physical_coordinate_kernels() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using B = typename M::ValidatedNumericType;
            using E = typename M::ErrorType;
            using namespace ScaledFunctionPatchDetail;
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            const BoxDomainType domain{
                { 2, 6},
                {-1, 1}
            };
            const auto coordinates = M::scalings(domain, full);
            const Vector<B> point{B(5u, pr), B(-0.5_x, pr)};
            ARIADNE_TESTING_PROVE(contains_validated_point(domain, point));
            const auto as_bounds = [](const auto& value) -> B {
                if constexpr (Same<std::remove_cvref_t<decltype(value)>, B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            const auto image = evaluate_physical_unchecked(coordinates, domain, point);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(image[0u]), point[0u]);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(image[1u]), point[1u]);

            M model = sqr(M::coordinate(2u, 0u, full)) +
                      M::coordinate(2u, 0u, full) * M::coordinate(2u, 1u, full);
            model.require_exact_polynomial();
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate_physical_unchecked(model, domain, point)), B(0u, pr));
            // Compose the normalized outer model with physical input
            // models on a different source dimension. Check actual point
            // values independently of the scalar composition implementation.
            const M parameter = M::coordinate(1u, 0u, full);
            using N = typename M::NumericType;
            const Vector<M> physical_arguments{parameter * N(2u, pr) + N(4u, pr), hlf(parameter)};
            const Vector<B> source_point{B(0.5_x, pr)};
            const auto composed_scalar = compose_physical_models(model, domain, physical_arguments);
            ARIADNE_TESTING_EXPECT_EQUAL(composed_scalar.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate(composed_scalar, source_point)), B(0.375_x, pr));
            const Vector<M> outer{model, M::coordinate(2u, 1u, full)};
            const auto composed_vector = compose_physical_models(outer, domain, physical_arguments);
            ARIADNE_TESTING_EXPECT_EQUAL(composed_vector.size(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate(composed_vector[0u], source_point)), B(0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate(composed_vector[1u], source_point)), B(0.25_x, pr));
            ARIADNE_TESTING_PROVE(composed_vector.zero_element().precision() == pr);
            const auto empty_composed = compose_physical_models(M::zeros(0u, 2u, full), domain, physical_arguments);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_composed.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_composed.zero_element().argument_size(), 1u);
            ARIADNE_TESTING_PROVE(empty_composed.zero_element().precision() == pr);
            const auto constant_outer = M::constant(0u, N(3u, pr), full);
            const auto lifted = compose_physical_models(constant_outer, BoxDomainType(0u), M::zeros(0u, 1u, full));
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate(lifted, source_point)), B(3u, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose_physical_models(model, domain, M::zeros(0u, 1u, full)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose_physical_models(outer, BoxDomainType(0u), physical_arguments));
            if constexpr (Same<F, FloatMP>) {
                const Sweeper<F> other_policy = TrivialSweeper<F>(MultiplePrecision(80u));
                ARIADNE_TESTING_EXPECT_EXCEPTION(compose_physical_models(model, domain, M::zeros(2u, 1u, other_policy)));
            }
            check_derivative_point(domain, point, pr);
            const auto grad = scaled_polynomial_gradient(model, domain, unscale(point, domain));
            ARIADNE_TESTING_EXPECT_SAME(grad[0u], B(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(grad[1u], B(0.5_x, pr));
            model.set_error(E(F(0.125_x, pr)));
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate_physical_unchecked(model, domain, point)), B(-0.125_x, 0.125_x, pr));
            const auto weak = scaled_polynomial_gradient(model, domain, unscale(point, domain));
            ARIADNE_TESTING_EXPECT_SAME(weak[0u], grad[0u]);
            ARIADNE_TESTING_EXPECT_SAME(weak[1u], grad[1u]);
            ARIADNE_TESTING_EXPECT_EXCEPTION(model.require_exact_polynomial());

            const Vector<B> boundary{B(6u, pr), B(1u, pr)};
            ARIADNE_TESTING_PROVE(contains_validated_point(domain, boundary));
            const auto endpoint = evaluate_physical_unchecked(coordinates, domain, boundary);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(endpoint[0u]), boundary[0u]);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(endpoint[1u]), boundary[1u]);
            // Model evaluation at a certified exact unit-box endpoint may
            // receive an outward-widened enclosure. Only the exact endpoint
            // is certified, not all extrapolated points.
            const Vector<B> widened{B(1u, 1.125_x, pr), B(1u, pr)};
            ARIADNE_TESTING_PROVE(refines(B(1.875_x, 2.125_x, pr), as_bounds(evaluate_normalized(model, widened))));
            const Vector<B> outside{B(7u, pr), B(0u, pr)};
            ARIADNE_TESTING_PROVE(!contains_validated_point(domain, outside));
            ARIADNE_TESTING_EXPECT_EXCEPTION(check_derivative_point(domain, outside, pr));

            const BoxDomainType degenerate{
                { 2, 2},
                {-1, 1}
            };
            const Vector<B> fixed{B(2u, pr), B(0.5_x, pr)};
            const auto degenerate_coordinates = M::scalings(degenerate, full);
            ARIADNE_TESTING_PROVE(contains_validated_point(degenerate, fixed));
            const auto fixed_image = evaluate_physical_unchecked(degenerate_coordinates, degenerate, fixed);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(fixed_image[0u]), fixed[0u]);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(fixed_image[1u]), fixed[1u]);
            ARIADNE_TESTING_EXPECT_EXCEPTION(check_derivative_point(degenerate, fixed, pr));

            const auto empty = evaluate_physical_unchecked(M::zeros(0u, 2u, full), domain, point);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
            ARIADNE_TESTING_PROVE(as_bounds(empty.zero_element()).precision() == pr);
            // Polymorphic callers may explicitly request another precision,
            // including another bit count of the same MP type. Only the
            // interface argument and result cross the precision boundary.
            const auto check_requested = [&]<class Requested>(const Vector<Requested>& requested) {
                using PolynomialModelEvaluationDetail::evaluate_at_native_precision;
                const auto scalar = evaluate_at_native_precision<B>(requested, pr, [&](const Vector<B>& native) -> B {
                    ARIADNE_TESTING_PROVE(native.zero_element().precision() == pr);
                    return as_bounds(evaluate_physical_unchecked(coordinates[0u], domain, native));
                });
                ARIADNE_TESTING_PROVE(scalar.precision() == requested.zero_element().precision());
                ARIADNE_TESTING_PROVE(refines(requested[0u], scalar));
                const auto vector = evaluate_at_native_precision<B>(requested, pr, [&](const Vector<B>& native) {
                    const auto values = evaluate_physical_unchecked(coordinates, domain, native);
                    Vector<B> result(values.size(), B(pr));
                    for (SizeType i = 0u; i != values.size(); ++i) {
                        result.set(i, as_bounds(values[i]));
                    }
                    return result;
                });
                ARIADNE_TESTING_EXPECT_EQUAL(vector.size(), 2u);
                ARIADNE_TESTING_PROVE(vector.zero_element().precision() == requested.zero_element().precision());
                ARIADNE_TESTING_PROVE(refines(requested[0u], vector[0u]));
                ARIADNE_TESTING_PROVE(refines(requested[1u], vector[1u]));
                const auto empty_result = evaluate_at_native_precision<B>(requested, pr, [&](const Vector<B>& native) {
                    const auto values = evaluate_physical_unchecked(M::zeros(0u, 2u, full), domain, native);
                    return Vector<B>(values.size(), as_bounds(values.zero_element()));
                });
                ARIADNE_TESTING_EXPECT_EQUAL(empty_result.size(), 0u);
                ARIADNE_TESTING_PROVE(empty_result.zero_element().precision() == requested.zero_element().precision());
            };
            check_requested(point);
            check_requested(Vector<FloatDPBounds>{FloatDPBounds(5u, dp), FloatDPBounds(-0.5_x, dp)});
            const MultiplePrecision requested_pr(192u);
            const FloatMP fine_point = add(near, FloatMP(5u, requested_pr), shft(FloatMP(1u, requested_pr), -60));
            check_requested(Vector<FloatMPBounds>{FloatMPBounds(fine_point), FloatMPBounds(-0.5_x, requested_pr)});
            const BoxDomainType empty_domain(0u);
            const Vector<B> empty_point(0u, B(pr));
            const auto constant = M::constant(0u, typename M::NumericType(3u, pr), full);
            ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate_physical_unchecked(constant, empty_domain, empty_point)), B(3u, pr));

            if constexpr (Same<F, FloatMP>) {
                // A physical DP domain must not be rounded to the lower
                // working precision before the containment check.
                const MultiplePrecision low(24u);
                const BoxDomainType fine{
                    {1.0000000000009094947017729282379150390625_x,
                     1.000000000001818989403545856475830078125_x}
                };
                const Vector<B> below{B(1u, low)};
                ARIADNE_TESTING_PROVE(!contains_validated_point(fine, below));
            }
        };
        check.template operator()<ValidatedTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsTaylorModelDP>(dp);
        check.template operator()<ValidatedIntervalTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsChebyshevModelDP>(dp);
        check.template operator()<ValidatedIntervalChebyshevModelDP>(dp);
        const MultiplePrecision pr(128u);
        check.template operator()<ValidatedTaylorModelMP>(pr);
        check.template operator()<ValidatedBoundsTaylorModelMP>(pr);
        check.template operator()<ValidatedIntervalTaylorModelMP>(pr);
        check.template operator()<ValidatedBoundsChebyshevModelMP>(pr);
        check.template operator()<ValidatedIntervalChebyshevModelMP>(pr);
    }

    //! \brief Exercise the common ordinary normed-algebra dispatch on native Chebyshev models.
    void test_ordinary_elementary_dispatch() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = GradedThresholdSweeper<F>(pr, 6u, F(0.0009765625_x, pr));
            static_assert(PolynomialModelElementaryFunctions<M>);
            static_assert(PolynomialModelArithmetic<M>);
            const M x = M::coordinate(1u, 0u, policy);
            M small = x * B(0.125_x, pr) + B(0.25_x, pr);
            small.set_error(E(F(0.015625_x, pr)));
            const M positive = small + B(1u, pr);
            const M saved = small;
            const auto check_operator = [&]<class OP>(OP op, const M& input, const M& result) {
                ARIADNE_TESTING_PROVE(result.precision() == pr);
                ARIADNE_TESTING_EXPECT_EQUAL(result.argument_size(), input.argument_size());
                for (ExactDouble sample: {-1.0_x, 0.0_x, 1.0_x}) {
                    const Vector<B> point{B(sample, pr)};
                    ARIADNE_TESTING_PROVE(refines(op(evaluate(input, point)), evaluate(result, point)));
                }
            };
            check_operator(Exp{}, small, exp(small));
            check_operator(Log{}, positive, log(positive));
            check_operator(Sqrt{}, positive, sqrt(positive));
            check_operator(Rec{}, positive, rec(positive));
            check_operator(Sin{}, small, sin(small));
            check_operator(Cos{}, small, cos(small));
            check_operator(Tan{}, small, tan(small));
            check_operator(Tanh{}, small, tanh(small));
            check_operator(Asin{}, small, asin(small));
            check_operator(Acos{}, small, acos(small));
            check_operator(Atan{}, small, atan(small));
            check_operator(Sigmoid{}, small, sigmoid(small));
            check_operator(Softplus{}, small, softplus(small));

            // Bounds radius includes the uncertain constant coefficient.
            // A singleton result at its midpoint would be unsound.
            const M uncertain = x.create_constant(B(2u, 3u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(uncertain.average(), F(2.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(uncertain.radius().raw(), F(0.5_x, pr));
            check_operator(Rec{}, uncertain, rec(uncertain));
            check_operator(Exp{}, uncertain, exp(uncertain));

            const Vector<B> point{B(0.5_x, pr)};
            const M quotient = small / positive;
            ARIADNE_TESTING_PROVE(refines(evaluate(small, point) / evaluate(positive, point), evaluate(quotient, point)));
            ARIADNE_TESTING_PROVE(same(quotient, small * rec(positive)));
            const M scalar_quotient = B(2u, pr) / positive;
            ARIADNE_TESTING_PROVE(refines(B(2u, pr) / evaluate(positive, point), evaluate(scalar_quotient, point)));
            ARIADNE_TESTING_PROVE(refines(rec(sqr(evaluate(positive, point))), evaluate(pow(positive, Int(-2)), point)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(rec(x));
            ARIADNE_TESTING_EXPECT_EXCEPTION(log(x));
            ARIADNE_TESTING_EXPECT_EXCEPTION(sqrt(x));
            ARIADNE_TESTING_EXPECT_EXCEPTION(asin(x + x));
            ARIADNE_TESTING_EXPECT_EXCEPTION(acos(x + x));
            ARIADNE_TESTING_EXPECT_EXCEPTION(tan(x + x));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x.create_zero() / x);
            ARIADNE_TESTING_EXPECT_EXCEPTION(M::coordinate(2u, 0u, policy) / positive);
            if constexpr (Same<F, FloatMP>) {
                const M other = M::coordinate(1u, 0u, TrivialSweeper<F>(MultiplePrecision(256u)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(other / positive);
            }
            const M constant = M::constant(0u, B(1u, pr), policy);
            const Vector<B> empty(0u, B(pr));
            ARIADNE_TESTING_PROVE(refines(exp(B(1u, pr)), evaluate(exp(constant), empty)));
            ARIADNE_TESTING_PROVE(same(small, saved));
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Verify sufficient model relation certificates without changing the native basis.
    void test_validated_relations() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = Error<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelValidatedRelations<M>);
            const M x = M::coordinate(1u, 0u, full);
            M narrow = x;
            M wide = x;
            narrow.set_error(E(F(0.125_x, pr)));
            wide.set_error(E(F(0.25_x, pr)));
            ARIADNE_TESTING_PROVE(refines(narrow, wide));
            ARIADNE_TESTING_PROVE(!refines(wide, narrow));
            ARIADNE_TESTING_PROVE(consistent(narrow, wide));
            ARIADNE_TESTING_PROVE(!inconsistent(narrow, wide));
            ARIADNE_TESTING_PROVE(same(refinement(wide, narrow), narrow));

            M forward = x;
            M backward = -x;
            forward.set_error(E(1u, pr));
            backward.set_error(E(1u, pr));
            ARIADNE_TESTING_PROVE(same(refinement(x.create_zero(), forward), x.create_zero()));
            ARIADNE_TESTING_PROVE(same(refinement(forward, backward), forward));

            M first = x;
            M second = x + B(1.5_x, pr);
            first.set_error(E(F(1u, pr)));
            second.set_error(E(F(1u, pr)));
            ARIADNE_TESTING_PROVE(consistent(first, second));
            ARIADNE_TESTING_PROVE(!inconsistent(first, second));
            for (const M& combined: {refinement(first, second), refinement(second, first)}) {
                for (ExactDouble sample: {-1.0_x, 0.0_x, 1.0_x}) {
                    const Vector<B> point{B(sample, pr)};
                    ARIADNE_TESTING_EXPECT_SAME(evaluate(combined, point), B(sample, pr) + B(0.5_x, 1.0_x, pr));
                }
                ARIADNE_TESTING_PROVE(combined.precision() == pr);
            }
            const M apart = x + B(4u, pr);
            ARIADNE_TESTING_PROVE(inconsistent(x, apart));
            ARIADNE_TESTING_PROVE(!consistent(x, apart));
            ARIADNE_TESTING_EXPECT_THROWS(IntersectionException, refinement(x, apart));

            const M c1 = x.create_constant(B(1, 3, pr));
            const M c2 = x.create_constant(B(2, 4, pr));
            const M disjoint_constant = x.create_constant(B(4, 5, pr));
            ARIADNE_TESTING_PROVE(consistent(c1, c2));
            ARIADNE_TESTING_PROVE(!inconsistent(c1, c2));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(refinement(c1, c2), Vector<B>{B(0u, pr)}), B(2, 3, pr));
            ARIADNE_TESTING_PROVE(same(refinement(c1, c1), c1));
            ARIADNE_TESTING_EXPECT_THROWS(IntersectionException, refinement(c1, disjoint_constant));

            if constexpr (Same<F, FloatDP>) {
                // Outward range rounding may make disjoint constant balls
                // appear to touch. Such overlap is not an existence proof.
                const F one(1u, pr);
                const F next = add(near, one, shft(one, -52));
                M lower = x.create_constant(B(one));
                M upper = x.create_constant(B(next));
                lower.set_error(E(shft(one, -54)));
                upper.set_error(E(shft(one, -54)));
                ARIADNE_TESTING_PROVE(!consistent(lower, upper));

                // Evaluating each large even component at the origin rounds out
                // their distinct small offsets, but subtracting the models cancels it.
                typename M::PolynomialType large_even(1u, pr);
                using Coefficient = typename M::CoefficientType;
                large_even.set_coefficient(MultiIndex{2u}, Coefficient(F(Ariadne::exp2(60), pr)));
                const M large(large_even, E(0u, pr), full);
                const M first_offset = large + B(1u, pr);
                const M second_offset = large + B(2u, pr);
                ARIADNE_TESTING_PROVE(!inconsistent(first_offset, second_offset));
                ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(IntersectionException, refinement(first_offset, second_offset),
                                                      "disjoint certified residual enclosures");
            }

            // A pure T2 has value -1 at the origin, not its constant coefficient 0.
            typename M::PolynomialType poly(1u, pr);
            using C = typename M::CoefficientType;
            poly.set_coefficient(MultiIndex{2u}, C(1u, pr));
            const M even(poly, E(0u, pr), full);
            const M minus_one = x.create_constant(B(-1, pr));
            ARIADNE_TESTING_PROVE(!inconsistent(even, minus_one));
            ARIADNE_TESTING_PROVE(!consistent(even, minus_one));
            ARIADNE_TESTING_PROVE(inconsistent(even, x.create_zero()));
            ARIADNE_TESTING_PROVE(consistent(even, even));
            ARIADNE_TESTING_PROVE(refines(even, even));

            const M zero_dimensional = M::constant(0u, B(1, 2, pr), full);
            ARIADNE_TESTING_PROVE(consistent(zero_dimensional, zero_dimensional));
            ARIADNE_TESTING_PROVE(!inconsistent(zero_dimensional, zero_dimensional));
            ARIADNE_TESTING_EXPECT_EXCEPTION(refines(x, zero_dimensional));
            ARIADNE_TESTING_EXPECT_EXCEPTION(consistent(x, zero_dimensional));
            ARIADNE_TESTING_EXPECT_EXCEPTION(inconsistent(x, zero_dimensional));
            ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(x, zero_dimensional));
            if constexpr (Same<F, FloatMP>) {
                const M wrong = M::zero(1u, TrivialSweeper<F>(MultiplePrecision(256u)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(refines(x, wrong));
                ARIADNE_TESTING_EXPECT_EXCEPTION(consistent(x, wrong));
                ARIADNE_TESTING_EXPECT_EXCEPTION(inconsistent(x, wrong));
                ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(x, wrong));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Check the common certified radius and tolerance contracts on both bases.
    void test_model_bounds_and_tolerance() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using X = typename M::NumericType;
            const auto pr = raw_zero.precision();
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelBounds<M>);
            static_assert(PolynomialModelAccuracyControl<M>);
            const F epsilon(cast_exact(std::numeric_limits<double>::epsilon()), pr);
            M model = M::constant(1u, X(2u, 3u, pr), full);
            ARIADNE_TESTING_EXPECT_EQUAL(model.radius().raw(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(model.norm().raw(), F(3u, pr));
            model = model + M::coordinate(1u, 0u, full) * X(2u, pr);
            model.set_error(Error<F>(F(0.125_x, pr)));
            ARIADNE_TESTING_EXPECT_EQUAL(model.radius().raw(), F(2.625_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(model.norm().raw(), F(5.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(norm(model).raw(), model.norm().raw());
            ARIADNE_TESTING_EXPECT_EQUAL(mag(model).raw(), model.norm().raw());
            ARIADNE_TESTING_EXPECT_EQUAL(model.tolerance(), epsilon);
            const M saved = model;
            model.set_properties(ThresholdSweeper<F>(pr, F(0.125_x, pr)));
            ARIADNE_TESTING_EXPECT_EQUAL(model.tolerance(), F(0.125_x, pr));
            model.set_properties(ThresholdSweeper<F>(pr, F(0.25_x, pr)));
            ARIADNE_TESTING_EXPECT_EQUAL(model.tolerance(), F(0.25_x, pr));
            model.set_properties(GradedSweeper<F>(pr, 1u));
            ARIADNE_TESTING_EXPECT_EQUAL(model.tolerance(), epsilon);
            model.set_properties(ErrorBudgetSweeper<F>(pr, 1u, F(0.25_x, pr)));
            ARIADNE_TESTING_EXPECT_EQUAL(model.tolerance(), epsilon);
            ARIADNE_TESTING_PROVE(same(model, saved));
            ARIADNE_TESTING_PROVE(model.tolerance().precision() == pr);
            const M constant_model = M::constant(0u, X(2u, 3u, pr), full);
            ARIADNE_TESTING_EXPECT_EQUAL(constant_model.radius().raw(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(M::zero(0u, full).radius().raw(), raw_zero);
            ARIADNE_TESTING_EXPECT_EQUAL(M::constant(1u, X(2u, pr), full).radius().raw(), raw_zero);
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedBoundsTaylorModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsTaylorModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalTaylorModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalTaylorModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Exercise the complete scalar/vector polymorphic contract at native precision.
    template<class Model>
    void check_polymorphic_native_patch(typename Model::PrecisionType pr) {
        using ScalarPatch = ScaledFunctionPatch<Model>;
        using VectorPatch = VectorScaledFunctionPatch<Model>;
        using ScalarHandle = ScalarFunctionModelType<Model>;
        using VectorHandle = VectorFunctionModelType<Model>;
        using F = typename Model::RawFloatType;
        using B = Bounds<F>;
        const Sweeper<F> policy = TrivialSweeper<F>(pr);
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        const Model x = Model::coordinate(2u, 0u, policy);
        const Model y = Model::coordinate(2u, 1u, policy);
        Model native = sqr(x) + x * y;
        native.set_error(Error<F>(F(0.125_x, pr)));
        const ScalarPatch scalar(domain, native);
        const VectorPatch vector(domain, Vector<Model>{native, y});
        const Vector<B> point{B(5u, pr), B(0.5_x, pr)};
        const B expected(0.375_x, 0.625_x, pr);

        ARIADNE_TESTING_EXPECT_SAME(scalar(point), expected);
        const auto values = vector(point);
        ARIADNE_TESTING_EXPECT_SAME(values[0u], expected);
        ARIADNE_TESTING_EXPECT_SAME(values[1u], B(0.5_x, pr));
        const ScalarHandle scalar_handle = scalar;
        const VectorHandle vector_handle = vector;
        ARIADNE_TESTING_EXPECT_SAME(scalar_handle(point), expected);
        const auto abstract_values = vector_handle(point);
        ARIADNE_TESTING_EXPECT_SAME(abstract_values[0u], expected);
        ARIADNE_TESTING_EXPECT_SAME(abstract_values[1u], B(0.5_x, pr));
        static_assert(Same<decltype(scalar(point)), B>);
        static_assert(Same<decltype(vector(point)), Vector<B>>);
        const Vector<ValidatedNumber> generic_point{ValidatedNumber(5), ValidatedNumber(0.5_x)};
        const auto generic_scalar = scalar_handle.reference()._unchecked_evaluate(generic_point);
        const auto generic_vector = vector_handle.reference()._unchecked_evaluate(generic_point);
        ARIADNE_TESTING_EXPECT_SAME(B(generic_scalar, pr), expected);
        ARIADNE_TESTING_EXPECT_EQUAL(generic_vector.size(), 2u);
        ARIADNE_TESTING_EXPECT_SAME(B(generic_vector[0u], pr), expected);
        ARIADNE_TESTING_EXPECT_SAME(B(generic_vector[1u], pr), B(0.5_x, pr));

        using A = typename Model::ApproximateNumericType;
        const Vector<A> approximate_point{A(5u, pr), A(0.5_x, pr)};
        const auto approximate_scalar = scalar(approximate_point);
        const auto approximate_vector = vector(approximate_point);
        ARIADNE_TESTING_EXPECT_EQUAL(approximate_vector.size(), 2u);
        if constexpr (AnInterval<typename Model::CoefficientType>) {
            // The concrete API retains the native approximate interval;
            // the erased point-valued approximate API must not pick a midpoint.
            ARIADNE_TESTING_EXPECT_EQUAL(approximate_scalar.lower_bound().raw(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(approximate_scalar.upper_bound().raw(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(approximate_vector[0u].lower_bound().raw(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(approximate_vector[0u].upper_bound().raw(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, scalar_handle.reference()._call(approximate_point));
            ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, vector_handle.reference()._call(approximate_point));
        } else {
            ARIADNE_TESTING_EXPECT_EQUAL(approximate_scalar.raw(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(approximate_vector[0u].raw(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(scalar_handle.reference()._call(approximate_point).raw(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(vector_handle.reference()._call(approximate_point)[0u].raw(), F(0.5_x, pr));
        }
        ARIADNE_TESTING_EXPECT_SAME(scalar_handle.reference()._concrete_unchecked_evaluate(point), expected);
        const MultiplePrecision requested_pr(128u);
        const Vector<FloatMPBounds> requested{FloatMPBounds(5u, requested_pr), FloatMPBounds(0.5_x, requested_pr)};
        const auto foreign_scalar = scalar_handle.reference()._unchecked_evaluate(requested);
        const auto foreign_vector = vector_handle.reference()._unchecked_evaluate(requested);
        ARIADNE_TESTING_EXPECT_SAME(foreign_scalar, FloatMPBounds(0.375_x, 0.625_x, requested_pr));
        ARIADNE_TESTING_EXPECT_SAME(foreign_vector[0u], foreign_scalar);
        ARIADNE_TESTING_EXPECT_SAME(foreign_vector[1u], FloatMPBounds(0.5_x, requested_pr));
        ARIADNE_TESTING_PROVE(foreign_vector.zero_element().precision() == requested_pr);

        // Exercise the DP virtual entry point as well, including MP-to-DP
        // result conversion when the native model uses 192-bit arithmetic.
        const Vector<FloatDPBounds> requested_dp{FloatDPBounds(5u, dp), FloatDPBounds(0.5_x, dp)};
        const auto dp_scalar = scalar_handle.reference()._unchecked_evaluate(requested_dp);
        const auto dp_vector = vector_handle.reference()._unchecked_evaluate(requested_dp);
        ARIADNE_TESTING_EXPECT_SAME(dp_scalar, FloatDPBounds(0.375_x, 0.625_x, dp));
        ARIADNE_TESTING_EXPECT_SAME(dp_vector[0u], dp_scalar);
        ARIADNE_TESTING_EXPECT_SAME(dp_vector[1u], FloatDPBounds(0.5_x, dp));
        ARIADNE_TESTING_PROVE(dp_vector.zero_element().precision() == dp);

        const VectorPatch empty(domain, Model::zeros(0u, 2u, policy));
        const VectorHandle empty_handle = empty;
        const auto empty_result = empty_handle.reference()._unchecked_evaluate(requested);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_result.size(), 0u);
        ARIADNE_TESTING_PROVE(empty_result.zero_element().precision() == requested_pr);
        const auto empty_dp = empty_handle.reference()._unchecked_evaluate(requested_dp);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_dp.size(), 0u);
        ARIADNE_TESTING_PROVE(empty_dp.zero_element().precision() == dp);
        ARIADNE_TESTING_PROVE(scalar.precision() == pr);
        ARIADNE_TESTING_PROVE(vector.precision() == pr);
        ARIADNE_TESTING_PROVE(same(scalar.model(), native));
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, scalar(Vector<B>{B(7u, pr), B(0u, pr)}));
    }

    //! \brief Qualify the actual Bounds DP physical and polymorphic patches.
    void test_polymorphic_bounds_dp_patch() {
        check_polymorphic_native_patch<ValidatedBoundsChebyshevModelDP>(dp);
    }

    //! \brief Qualify the actual Bounds MP patches, including differing MP bit counts.
    void test_polymorphic_bounds_mp_patch() {
        check_polymorphic_native_patch<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(192u));
    }

    //! \brief Exercise the same physical and virtual contracts with interval coefficients.
    void test_polymorphic_interval_dp_patch() {
        check_polymorphic_native_patch<ValidatedIntervalChebyshevModelDP>(dp);
    }

    //! \brief Exercise interval coefficients at native MP and foreign requested precisions.
    void test_polymorphic_interval_mp_patch() {
        check_polymorphic_native_patch<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(192u));
    }

    //! \brief Verify actual factories recovered through native scalar and vector handles.
    template<class M>
    void check_polymorphic_native_factory(typename M::PrecisionType pr) {
        using F = typename M::RawFloatType;
        using B = Bounds<F>;
        using S = ValidatedScalarMultivariateFunction;
        using V = ValidatedVectorMultivariateFunction;
        using ScalarPatch = ScaledFunctionPatch<M>;
        using VectorPatch = VectorScaledFunctionPatch<M>;
        using Factory = FunctionModelFactory<ValidatedTag, typename M::PrecisionType, typename M::ErrorPrecisionType>;
        const Sweeper<F> policy = TrivialSweeper<F>(pr);
        const BoxDomainType domain{
            { 2, 6},
            {-2, 2}
        };
        const Vector<B> point{B(5u, pr), B(1u, pr)};
        const ScalarFunctionModelType<M> seed = ScalarPatch::coordinate(domain, 0u, policy);
        const Factory backend(seed.reference()._factory());
        ARIADNE_TESTING_EXPECT_SAME(backend.create_number(ValidatedNumber(3)), B(3u, pr));
        ARIADNE_TESTING_EXPECT_SAME(backend.create_zero(domain)(point), B(0u, pr));
        ARIADNE_TESTING_EXPECT_SAME(backend.create_constant(domain, ValidatedNumber(7))(point), B(7u, pr));
        ARIADNE_TESTING_EXPECT_SAME(backend.create_coordinate(domain, 1u)(point), point[1u]);
        const auto identity = backend.create_identity(domain);
        ARIADNE_TESTING_EXPECT_EQUAL(identity(point), point);
        ARIADNE_TESTING_PROVE(dynamic_cast<const VectorPatch*>(&identity.reference()) != nullptr);
        ARIADNE_TESTING_PROVE(identity.precision() == pr);
        const auto projection = backend.create_projection(domain, Range(1u, 2u));
        ARIADNE_TESTING_EXPECT_EQUAL(projection(point), Vector<B>{point[1u]});
        const auto constants = backend.create_constants(domain, Vector<ValidatedNumber>{2, 3});
        ARIADNE_TESTING_EXPECT_EQUAL(constants(point), Vector<B>({2, 3}, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(backend.create_zeros(2u, domain)(point), Vector<B>({0, 0}, pr));

        // Construct a nonaffine generic function in the selected native algebra,
        // not in a Taylor patch subsequently converted to Chebyshev.
        const auto x = S::coordinate(2u, 0u);
        const auto y = S::coordinate(2u, 1u);
        const auto scalar = backend.create(domain, sqr(x) + x * y);
        const auto vector = backend.create(domain, V{x - y, sqr(y)});
        ARIADNE_TESTING_EXPECT_SAME(scalar(point), B(30u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(vector(point), Vector<B>({4, 1}, pr));
        ARIADNE_TESTING_PROVE(dynamic_cast<const ScalarPatch*>(&scalar.reference()) != nullptr);
        ARIADNE_TESTING_PROVE(dynamic_cast<const VectorPatch*>(&vector.reference()) != nullptr);
        ARIADNE_TESTING_PROVE(scalar.precision() == pr);
        ARIADNE_TESTING_PROVE(vector.precision() == pr);
        const auto* native = dynamic_cast<const ScalarPatch*>(&scalar.reference());
        ARIADNE_TESTING_PROVE(native != nullptr);
        if (native != nullptr) {
            ARIADNE_TESTING_EXPECT_EQUAL(native->model().degree(), 2u);
        }

        // A factory recovered from an empty vector must keep its native
        // characteristics instead of inspecting a nonexistent component.
        const auto empty = backend.create_zeros(0u, domain);
        ARIADNE_TESTING_EXPECT_EQUAL(empty.result_size(), 0u);
        const auto empty_values = empty(point);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_values.size(), 0u);
        ARIADNE_TESTING_PROVE(empty_values.zero_element().precision() == pr);
        const Factory from_empty(empty.reference()._factory());
        const auto recreated = from_empty.create_identity(domain);
        ARIADNE_TESTING_EXPECT_EQUAL(recreated(point), point);
        ARIADNE_TESTING_PROVE(recreated.precision() == pr);
        ARIADNE_TESTING_PROVE(dynamic_cast<const VectorPatch*>(&recreated.reference()) != nullptr);
        const auto empty_function = from_empty.create(domain, V::zeros(0u, 2u));
        const auto empty_function_values = empty_function(point);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_function_values.size(), 0u);
        ARIADNE_TESTING_PROVE(empty_function_values.zero_element().precision() == pr);
    }

    void test_polymorphic_bounds_dp_factory() {
        check_polymorphic_native_factory<ValidatedBoundsChebyshevModelDP>(dp);
    }
    void test_polymorphic_bounds_mp_factory() {
        check_polymorphic_native_factory<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(192u));
    }
    void test_polymorphic_interval_dp_factory() {
        check_polymorphic_native_factory<ValidatedIntervalChebyshevModelDP>(dp);
    }
    void test_polymorphic_interval_mp_factory() {
        check_polymorphic_native_factory<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(192u));
    }

    //! \brief Exercise native arithmetic, domain maps and calculus via actual model handles.
    //! \details Use exact affine inputs for the legacy derivative contract:
    //! no derivative certificate is inferred from a nonzero uniform error.
    template<class M>
    void check_polymorphic_native_operations(typename M::PrecisionType pr) {
        using F = typename M::RawFloatType;
        using B = Bounds<F>;
        using S = ScalarFunctionModelType<M>;
        using V = VectorFunctionModelType<M>;
        using ScalarPatch = ScaledFunctionPatch<M>;
        using VectorPatch = VectorScaledFunctionPatch<M>;
        using Factory = FunctionModelFactory<ValidatedTag, typename M::PrecisionType, typename M::ErrorPrecisionType>;
        const Sweeper<F> policy = TrivialSweeper<F>(pr);
        const BoxDomainType domain{
            { 2, 6},
            {-2, 2}
        };
        const BoxDomainType small{
            { 3, 5},
            {-1, 1}
        };
        const Vector<B> point{B(3u, pr), B(1u, pr)};
        const Factory backend(new ScaledFunctionPatchFactory<M>(policy));
        const S x = backend.create_coordinate(domain, 0u);
        const S y = backend.create_coordinate(domain, 1u);
        const S scalar = B(2u, pr) * x + y;
        const S difference = x - y;
        const V vector = join(scalar, difference);
        ARIADNE_TESTING_EXPECT_SAME(scalar(point), B(7u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(vector(point), Vector<B>({7, 2}, pr));
        ARIADNE_TESTING_EXPECT_SAME((scalar * difference)(point), B(14u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL((vector + vector)(point), Vector<B>({14, 4}, pr));
        ARIADNE_TESTING_PROVE(dynamic_cast<const ScalarPatch*>(&scalar.reference()) != nullptr);
        ARIADNE_TESTING_PROVE(dynamic_cast<const VectorPatch*>(&vector.reference()) != nullptr);
        ARIADNE_TESTING_EXPECT_EQUAL(scalar.error().raw(), F(0u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(difference.error().raw(), F(0u, pr));

        const S restricted_scalar = restriction(scalar, small);
        const V restricted_vector = restriction(vector, small);
        ARIADNE_TESTING_EXPECT_EQUAL(restricted_scalar.domain(), small);
        ARIADNE_TESTING_EXPECT_EQUAL(restricted_vector.domain(), small);
        ARIADNE_TESTING_EXPECT_SAME(restricted_scalar(point), B(7u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(restricted_vector(point), Vector<B>({7, 2}, pr));
        ARIADNE_TESTING_PROVE(dynamic_cast<const ScalarPatch*>(&restricted_scalar.reference()) != nullptr);
        ARIADNE_TESTING_PROVE(dynamic_cast<const VectorPatch*>(&restricted_vector.reference()) != nullptr);
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, restriction(scalar, BoxDomainType({
                                                                               { 1, 6},
                                                                               {-2, 2}
        })));

        const Vector<B> reduced{B(3u, pr)};
        const S fixed_scalar = partial_evaluate(scalar, 1u, B(1u, pr));
        const V fixed_vector = partial_evaluate(vector, 1u, B(1u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(fixed_scalar.argument_size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(fixed_vector.argument_size(), 1u);
        ARIADNE_TESTING_EXPECT_SAME(fixed_scalar(reduced), B(7u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(fixed_vector(reduced), Vector<B>({7, 2}, pr));

        const BoxDomainType extra{
            {0, 2}
        };
        const Vector<B> lifted_point{B(3u, pr), B(1u, pr), B(0.5_x, pr)};
        const S lifted_scalar = embed(scalar, extra);
        const V lifted_vector = embed(vector, extra);
        ARIADNE_TESTING_EXPECT_EQUAL(lifted_scalar.argument_size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(lifted_vector.argument_size(), 3u);
        ARIADNE_TESTING_EXPECT_SAME(lifted_scalar(lifted_point), B(7u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(lifted_vector(lifted_point), Vector<B>({7, 2}, pr));
        const V extra_identity = backend.create_identity(extra);
        const V combined = combine(vector, extra_identity);
        ARIADNE_TESTING_EXPECT_EQUAL(combined.argument_size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(combined(lifted_point), Vector<B>({7, 2, 0.5_x}, pr));
        const V empty_left = backend.create_zeros(0u, domain);
        const V empty_right = backend.create_zeros(0u, extra);
        const V empty_combined = combine(empty_left, empty_right);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_combined.argument_size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_combined.result_size(), 0u);
        const auto empty_values = empty_combined(lifted_point);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_values.size(), 0u);
        ARIADNE_TESTING_PROVE(empty_values.zero_element().precision() == pr);
        ARIADNE_TESTING_EXPECT_EQUAL(combine(empty_left, extra_identity)(lifted_point), Vector<B>{B(0.5_x, pr)});

        using GenericScalar = ValidatedScalarMultivariateFunction;
        using GenericVector = ValidatedVectorMultivariateFunction;
        const auto gx = GenericScalar::coordinate(2u, 0u);
        const auto gy = GenericScalar::coordinate(2u, 1u);
        const V inner = backend.create_identity(small);
        const S composed_scalar = compose(sqr(gx) + gy, inner);
        const V composed_vector = compose(GenericVector{gx - gy, sqr(gy)}, inner);
        ARIADNE_TESTING_EXPECT_SAME(composed_scalar(point), B(10u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(composed_vector(point), Vector<B>({2, 1}, pr));
        ARIADNE_TESTING_PROVE(dynamic_cast<const ScalarPatch*>(&composed_scalar.reference()) != nullptr);
        ARIADNE_TESTING_PROVE(dynamic_cast<const VectorPatch*>(&composed_vector.reference()) != nullptr);

        const S dx = derivative(scalar, 0u);
        const S dy = derivative(scalar, 1u);
        ARIADNE_TESTING_EXPECT_SAME(dx(point), B(2u, pr));
        ARIADNE_TESTING_EXPECT_SAME(dy(point), B(1u, pr));
        // Integral of 2*x+y and x-y from x=2 to x=3 at y=1.
        const S integral = antiderivative(scalar, 0u, B(2u, pr));
        const V integrated = antiderivative(vector, 0u, B(2u, pr));
        ARIADNE_TESTING_EXPECT_SAME(integral(point), B(6u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(integrated(point), Vector<B>({6, 1.5_x}, pr));
        ARIADNE_TESTING_PROVE(integral.precision() == pr);
        ARIADNE_TESTING_PROVE(integrated.precision() == pr);
        ARIADNE_TESTING_EXPECT_SAME(scalar(point), B(7u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(vector(point), Vector<B>({7, 2}, pr));
    }

    void test_polymorphic_bounds_dp_operations() {
        check_polymorphic_native_operations<ValidatedBoundsChebyshevModelDP>(dp);
    }
    void test_polymorphic_bounds_mp_operations() {
        check_polymorphic_native_operations<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(192u));
    }
    void test_polymorphic_interval_dp_operations() {
        check_polymorphic_native_operations<ValidatedIntervalChebyshevModelDP>(dp);
    }
    void test_polymorphic_interval_mp_operations() {
        check_polymorphic_native_operations<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(192u));
    }

    //! \brief Compose same-native scalar and vector patches through erased handles.
    template<class M>
    void check_polymorphic_native_composition(typename M::PrecisionType pr) {
        using F = typename M::RawFloatType;
        using B = Bounds<F>;
        using S = ScalarFunctionModelType<M>;
        using V = VectorFunctionModelType<M>;
        using ScalarPatch = ScaledFunctionPatch<M>;
        using VectorPatch = VectorScaledFunctionPatch<M>;
        const Sweeper<F> policy = TrivialSweeper<F>(pr);
        const BoxDomainType domain{
            { 2, 6},
            {-2, 2}
        };
        const BoxDomainType source{
            {-1, 1}
        };
        const M x = M::coordinate(2u, 0u, policy);
        const M y = M::coordinate(2u, 1u, policy);
        M native = sqr(x) + x * y;
        native.set_error(Error<F>(F(0.125_x, pr)));
        const ScalarPatch outer_scalar(domain, native);
        const VectorPatch outer_vector(domain, Vector<M>{native, y});
        const M t = M::coordinate(1u, 0u, policy);
        const VectorPatch inner(source, Vector<M>{t + B(4u, pr), t});
        const S scalar_handle = outer_scalar;
        const V vector_handle = outer_vector;
        const V inner_handle = inner;
        const Vector<B> point{B(0.5_x, pr)};
        const B expected(0u, 0.25_x, pr);
        const auto direct_scalar = compose(outer_scalar, inner);
        const auto direct_vector = compose(outer_vector, inner);
        const auto checked_scalar = compose(scalar_handle, inner_handle);
        const auto checked_vector = compose(vector_handle, inner_handle);
        const auto unchecked_scalar = unchecked_compose(scalar_handle, inner_handle);
        const auto unchecked_vector = unchecked_compose(vector_handle, inner_handle);
        const auto check_scalar = [&](const S& result) {
            ARIADNE_TESTING_EXPECT_EQUAL(result.domain(), source);
            ARIADNE_TESTING_PROVE(result.precision() == pr);
            ARIADNE_TESTING_EXPECT_SAME(result(point), expected);
            const auto* patch = dynamic_cast<const ScalarPatch*>(&result.reference());
            ARIADNE_TESTING_PROVE(patch != nullptr);
            if (patch != nullptr) {
                ARIADNE_TESTING_PROVE(same(patch->model(), direct_scalar.model()));
                ARIADNE_TESTING_EXPECT_EQUAL(patch->error().raw(), F(0.125_x, pr));
            }
        };
        const auto check_vector = [&](const V& result) {
            ARIADNE_TESTING_EXPECT_EQUAL(result.domain(), source);
            ARIADNE_TESTING_PROVE(result.precision() == pr);
            const auto values = result(point);
            ARIADNE_TESTING_EXPECT_EQUAL(values.size(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(values[0u], expected);
            ARIADNE_TESTING_EXPECT_SAME(values[1u], B(0.25_x, pr));
            const auto* patch = dynamic_cast<const VectorPatch*>(&result.reference());
            ARIADNE_TESTING_PROVE(patch != nullptr);
            if (patch != nullptr) {
                ARIADNE_TESTING_PROVE(same(patch->model(0u), direct_vector.model(0u)));
                ARIADNE_TESTING_PROVE(same(patch->model(1u), direct_vector.model(1u)));
            }
        };
        check_scalar(checked_scalar);
        check_scalar(unchecked_scalar);
        check_vector(checked_vector);
        check_vector(unchecked_vector);

        // A function reconstructed in the elementary algebra reaches the
        // erased callable, rather than the handle-to-handle compose overload.
        const auto generic_scalar = outer_scalar.function();
        const auto generic_vector = outer_vector.function();
        const auto rebuilt_scalar = PolynomialModelEvaluationDetail::evaluate_function(generic_scalar, inner.models());
        const auto rebuilt_vector = PolynomialModelEvaluationDetail::evaluate_function(generic_vector, inner.models());
        check_scalar(ScalarPatch(source, rebuilt_scalar));
        check_vector(VectorPatch(source, rebuilt_vector));

        const V empty_outer = VectorPatch(domain, M::zeros(0u, 2u, policy));
        const auto check_empty = [&](const V& result) {
            ARIADNE_TESTING_EXPECT_EQUAL(result.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(result.result_size(), 0u);
            const auto values = result(point);
            ARIADNE_TESTING_EXPECT_EQUAL(values.size(), 0u);
            ARIADNE_TESTING_PROVE(values.zero_element().precision() == pr);
            ARIADNE_TESTING_PROVE(dynamic_cast<const VectorPatch*>(&result.reference()) != nullptr);
        };
        check_empty(compose(empty_outer, inner_handle));
        check_empty(unchecked_compose(empty_outer, inner_handle));
        const VectorPatch empty_native(domain, M::zeros(0u, 2u, policy));
        const auto rebuilt_empty = PolynomialModelEvaluationDetail::evaluate_function(empty_native.function(), inner.models());
        check_empty(VectorPatch(source, rebuilt_empty));
        const V outside = VectorPatch(source, Vector<M>{t + B(8u, pr), t});
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, compose(scalar_handle, outside));
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, compose(vector_handle, outside));
        ARIADNE_TESTING_PROVE(same(outer_scalar.model(), native));
        ARIADNE_TESTING_PROVE(same(inner.model(1u), t));
    }

    void test_polymorphic_bounds_dp_composition() {
        check_polymorphic_native_composition<ValidatedBoundsChebyshevModelDP>(dp);
    }
    void test_polymorphic_bounds_mp_composition() {
        check_polymorphic_native_composition<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(192u));
    }
    void test_polymorphic_interval_dp_composition() {
        check_polymorphic_native_composition<ValidatedIntervalChebyshevModelDP>(dp);
    }
    void test_polymorphic_interval_mp_composition() {
        check_polymorphic_native_composition<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(192u));
    }

    //! \brief Exercise validated relations through actual scalar and vector model interfaces.
    //! \details Distinguish an inability to prove refinement from a proof
    //! of incompatibility. Independently check the nontrivial intersection
    //! of two translated polynomial balls, including physical scaling.
    template<class M>
    void check_polymorphic_native_relations(typename M::PrecisionType pr) {
        using F = typename M::RawFloatType;
        using B = Bounds<F>;
        using E = Error<F>;
        using S = ScalarFunctionModelType<M>;
        using V = VectorFunctionModelType<M>;
        using ScalarPatch = ScaledFunctionPatch<M>;
        using VectorPatch = VectorScaledFunctionPatch<M>;
        const Sweeper<F> policy = TrivialSweeper<F>(pr);
        const BoxDomainType domain{
            {2, 6}
        };
        const M x = M::coordinate(1u, 0u, policy);
        M narrow = x;
        M wide = x;
        narrow.set_error(E(F(0.125_x, pr)));
        wide.set_error(E(F(0.25_x, pr)));
        const S narrow_handle = ScalarPatch(domain, narrow);
        const S wide_handle = ScalarPatch(domain, wide);
        ARIADNE_TESTING_PROVE(refines(narrow_handle, wide_handle));
        ARIADNE_TESTING_PROVE(!refines(wide_handle, narrow_handle));
        ARIADNE_TESTING_PROVE(!inconsistent(narrow_handle, wide_handle));
        const S contained = refinement(wide_handle, narrow_handle);
        const auto* contained_patch = dynamic_cast<const ScalarPatch*>(&contained.reference());
        ARIADNE_TESTING_PROVE(contained_patch != nullptr);
        if (contained_patch != nullptr) {
            ARIADNE_TESTING_PROVE(same(contained_patch->model(), narrow));
        }
        const BoxDomainType small{
            {3, 5}
        };
        const S restricted_wide = restriction(wide_handle, small);
        ARIADNE_TESTING_PROVE(refines(narrow_handle, restricted_wide));
        ARIADNE_TESTING_PROVE(!refines(restricted_wide, narrow_handle));
        ARIADNE_TESTING_PROVE(!inconsistent(narrow_handle, restricted_wide));
        ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(narrow_handle, restricted_wide));

        M first = x;
        M second = x + B(1.5_x, pr);
        first.set_error(E(F(1u, pr)));
        second.set_error(E(F(1u, pr)));
        const S a = ScalarPatch(domain, first);
        const S b = ScalarPatch(domain, second);
        ARIADNE_TESTING_PROVE(!refines(a, b));
        ARIADNE_TESTING_PROVE(!refines(b, a));
        ARIADNE_TESTING_PROVE(!inconsistent(a, b));
        for (const S& result: {refinement(a, b), refinement(b, a)}) {
            ARIADNE_TESTING_EXPECT_EQUAL(result.domain(), domain);
            ARIADNE_TESTING_PROVE(result.precision() == pr);
            ARIADNE_TESTING_PROVE(dynamic_cast<const ScalarPatch*>(&result.reference()) != nullptr);
            ARIADNE_TESTING_EXPECT_SAME(result(Vector<B>{B(2u, pr)}), B(-0.5_x, 0u, pr));
            ARIADNE_TESTING_EXPECT_SAME(result(Vector<B>{B(4u, pr)}), B(0.5_x, 1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(result(Vector<B>{B(6u, pr)}), B(1.5_x, 2u, pr));
        }
        const S apart = ScalarPatch(domain, x + B(4u, pr));
        const S exact = ScalarPatch(domain, x);
        ARIADNE_TESTING_PROVE(inconsistent(exact, apart));
        ARIADNE_TESTING_EXPECT_THROWS(IntersectionException, refinement(exact, apart));

        // The vector interface quantifies over all components for refinement
        // and needs only one incompatible component to prove inconsistency.
        const V v1 = VectorPatch(domain, Vector<M>{narrow, first});
        const V v2 = VectorPatch(domain, Vector<M>{wide, first});
        const V v3 = VectorPatch(domain, Vector<M>{wide, second});
        const V v4 = VectorPatch(domain, Vector<M>{narrow, x + B(4u, pr)});
        ARIADNE_TESTING_PROVE(v1.reference()._concrete_refines(v2.reference()));
        ARIADNE_TESTING_PROVE(!v2.reference()._concrete_refines(v1.reference()));
        ARIADNE_TESTING_PROVE(!v1.reference()._concrete_inconsistent(v3.reference()));
        ARIADNE_TESTING_PROVE(v1.reference()._concrete_inconsistent(v4.reference()));
        ARIADNE_TESTING_EXPECT_THROWS(IntersectionException, refinement(v1, v4));
        const V intersection_model = refinement(v1, v3);
        const V virtual_intersection(v1.reference()._concrete_refinement(v3.reference()));
        const Vector<B> centre{B(4u, pr)};
        const Vector<B> expected{B(-0.125_x, 0.125_x, pr), B(0.5_x, 1u, pr)};
        for (const V& result: {intersection_model, virtual_intersection}) {
            // Bounds equality compares possible real values, not the
            // endpoints of an enclosure. Require exact endpoint identity
            // for every component of both refinement paths.
            const auto values = result(centre);
            ARIADNE_TESTING_EXPECT_EQUAL(values.size(), expected.size());
            for (SizeType i = 0u; i != expected.size(); ++i) {
                ARIADNE_TESTING_EXPECT_SAME(values[i], expected[i]);
            }
            ARIADNE_TESTING_PROVE(result.precision() == pr);
            ARIADNE_TESTING_PROVE(dynamic_cast<const VectorPatch*>(&result.reference()) != nullptr);
        }
        const V empty = VectorPatch(domain, M::zeros(0u, 1u, policy));
        ARIADNE_TESTING_PROVE(empty.reference()._concrete_refines(empty.reference()));
        ARIADNE_TESTING_PROVE(!empty.reference()._concrete_inconsistent(empty.reference()));
        const V empty_refined = refinement(empty, empty);
        const V empty_virtual(empty.reference()._concrete_refinement(empty.reference()));
        for (const V& result: {empty_refined, empty_virtual}) {
            ARIADNE_TESTING_EXPECT_EQUAL(result.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(result.result_size(), 0u);
            ARIADNE_TESTING_PROVE(result(centre).zero_element().precision() == pr);
        }
        ARIADNE_TESTING_EXPECT_EXCEPTION(v1.reference()._concrete_refines(empty.reference()));
        ARIADNE_TESTING_EXPECT_EXCEPTION(v1.reference()._concrete_inconsistent(empty.reference()));
        ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(v1, empty));
        if constexpr (Same<F, FloatMP>) {
            const Sweeper<F> other_policy = TrivialSweeper<F>(MultiplePrecision(256u));
            const S wrong = ScalarPatch(domain, M::coordinate(1u, 0u, other_policy));
            ARIADNE_TESTING_EXPECT_EXCEPTION(refines(exact, wrong));
            ARIADNE_TESTING_EXPECT_EXCEPTION(inconsistent(exact, wrong));
            ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(exact, wrong));
        }
        ARIADNE_TESTING_EXPECT_EQUAL(narrow_handle.error().raw(), F(0.125_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(wide_handle.error().raw(), F(0.25_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(a.error().raw(), F(1u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(b.error().raw(), F(1u, pr));
    }

    void test_polymorphic_bounds_dp_relations() {
        check_polymorphic_native_relations<ValidatedBoundsChebyshevModelDP>(dp);
    }
    void test_polymorphic_bounds_mp_relations() {
        check_polymorphic_native_relations<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(192u));
    }
    void test_polymorphic_interval_dp_relations() {
        check_polymorphic_native_relations<ValidatedIntervalChebyshevModelDP>(dp);
    }
    void test_polymorphic_interval_mp_relations() {
        check_polymorphic_native_relations<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(192u));
    }

    //! \brief Recondition physical patches without introducing correlated vector errors.
    //! \details Use both stored bases, exercising the concrete adapters and
    //! the dimension-changing operations on actual polymorphic handles.
    template<class M>
    void check_physical_reconditioning(typename M::PrecisionType pr) {
        using F = typename M::RawFloatType;
        using B = Bounds<F>;
        using E = Error<F>;
        using S = ScalarFunctionModelType<M>;
        using V = VectorFunctionModelType<M>;
        using ScalarPatch = ScaledFunctionPatch<M>;
        using VectorPatch = VectorScaledFunctionPatch<M>;
        const Sweeper<F> policy = TrivialSweeper<F>(pr);
        const BoxDomainType domain{
            { 2, 6},
            {-2, 2}
        };
        const M x = M::coordinate(2u, 0u, policy);
        const M y = M::coordinate(2u, 1u, policy);
        M first = x;
        M second = y;
        first.set_error(E(F(0.125_x, pr)));
        second.set_error(E(F(0.25_x, pr)));
        const ScalarPatch scalar(domain, first);
        const VectorPatch vector(domain, Vector<M>{first, second});
        const auto lifted_scalar = embed_error(scalar);
        const auto lifted_vector = embed_error(vector);
        const BoxDomainType scalar_domain{
            { 2, 6},
            {-2, 2},
            {-1, 1}
        };
        const BoxDomainType vector_domain{
            { 2, 6},
            {-2, 2},
            {-1, 1},
            {-1, 1}
        };
        ARIADNE_TESTING_EXPECT_EQUAL(lifted_scalar.domain(), scalar_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(lifted_vector.domain(), vector_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(lifted_scalar.error().raw(), F(0u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(lifted_vector.model(0u).error().raw(), F(0u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(lifted_vector.model(1u).error().raw(), F(0u, pr));
        const S scalar_handle = lifted_scalar;
        const V vector_handle = lifted_vector;
        const Vector<B> point{B(5u, pr), B(1u, pr)};
        const Vector<B> scalar_point{point[0u], point[1u], B(-1, pr)};
        const Vector<B> vector_point{point[0u], point[1u], B(-1, pr), B(1u, pr)};
        ARIADNE_TESTING_EXPECT_SAME(scalar_handle(scalar_point), B(0.375_x, pr));
        const auto values = vector_handle(vector_point);
        ARIADNE_TESTING_EXPECT_SAME(values[0u], B(0.375_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(values[1u], B(0.75_x, pr));
        const Vector<B> opposite_point{point[0u], point[1u], B(1u, pr), B(-1, pr)};
        const auto opposite = vector_handle(opposite_point);
        ARIADNE_TESTING_EXPECT_SAME(opposite[0u], B(0.625_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(opposite[1u], B(0.25_x, pr));
        const Vector<B> uncertain_point{point[0u], point[1u], B(-1, 1, pr), B(-1, 1, pr)};
        const auto enclosed = vector_handle(uncertain_point);
        ARIADNE_TESTING_EXPECT_SAME(enclosed[0u], B(0.375_x, 0.625_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(enclosed[1u], B(0.25_x, 0.75_x, pr));
        ARIADNE_TESTING_PROVE(same(discard_variables(lifted_scalar, {2u}), scalar));
        ARIADNE_TESTING_PROVE(same(discard_variables(lifted_vector, {2u, 3u}), vector));
        ARIADNE_TESTING_PROVE(same(discard_variables(vector, {}), vector));
        const auto reduced = discard_variables(vector, {0u});
        const BoxDomainType reduced_domain{
            {-2, 2}
        };
        ARIADNE_TESTING_EXPECT_EQUAL(reduced.domain(), reduced_domain);
        const V reduced_handle = reduced;
        const auto reduced_values = reduced_handle(Vector<B>{B(1u, pr)});
        ARIADNE_TESTING_EXPECT_SAME(reduced_values[0u], B(-1.125_x, 1.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(reduced_values[1u], B(0.25_x, 0.75_x, pr));
        const V all = discard_variables(vector, {0u, 1u});
        const auto all_values = all(Vector<B>(0u, B(pr)));
        ARIADNE_TESTING_EXPECT_EQUAL(all.argument_size(), 0u);
        ARIADNE_TESTING_EXPECT_SAME(all_values[0u], B(-1.125_x, 1.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(all_values[1u], B(-1.25_x, 1.25_x, pr));
        const VectorPatch empty(domain, M::zeros(0u, 2u, policy));
        const auto empty_lifted = embed_error(empty);
        const auto empty_reduced = discard_variables(empty, {0u, 1u});
        ARIADNE_TESTING_EXPECT_EQUAL(empty_lifted.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_lifted.result_size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_reduced.argument_size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_reduced.result_size(), 0u);
        const V empty_handle = empty_reduced;
        ARIADNE_TESTING_PROVE(empty_handle(Vector<B>(0u, B(pr))).zero_element().precision() == pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(empty, {2u}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(vector, {1u, 0u}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(scalar, {0u, 0u}));
        ARIADNE_TESTING_PROVE(lifted_vector.precision() == pr);
        ARIADNE_TESTING_PROVE(reduced.precision() == pr);
        ARIADNE_TESTING_PROVE(same(scalar.model(), first));
        ARIADNE_TESTING_PROVE(same(vector.model(1u), second));

        // Invoke the dimension-changing operations on erased handles,
        // not merely evaluate already reconditioned concrete patches.
        const S original_scalar = scalar;
        const V original_vector = vector;
        const S erased_lifted_scalar = embed_error(original_scalar);
        const V erased_lifted_vector = embed_error(original_vector);
        const auto* scalar_native = dynamic_cast<const ScalarPatch*>(&erased_lifted_scalar.reference());
        const auto* vector_native = dynamic_cast<const VectorPatch*>(&erased_lifted_vector.reference());
        ARIADNE_TESTING_PROVE(scalar_native != nullptr);
        ARIADNE_TESTING_PROVE(vector_native != nullptr);
        if (scalar_native != nullptr) {
            ARIADNE_TESTING_PROVE(same(*scalar_native, lifted_scalar));
        }
        if (vector_native != nullptr) {
            ARIADNE_TESTING_PROVE(same(*vector_native, lifted_vector));
        }
        ARIADNE_TESTING_EXPECT_EQUAL(erased_lifted_scalar.domain(), scalar_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(erased_lifted_vector.domain(), vector_domain);
        ARIADNE_TESTING_EXPECT_SAME(erased_lifted_scalar(scalar_point), B(0.375_x, pr));
        const auto erased_opposite = erased_lifted_vector(opposite_point);
        ARIADNE_TESTING_EXPECT_SAME(erased_opposite[0u], B(0.625_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(erased_opposite[1u], B(0.25_x, pr));
        const S restored_scalar = discard_variables(erased_lifted_scalar, {2u});
        const V restored_vector = discard_variables(erased_lifted_vector, {2u, 3u});
        const auto* restored_scalar_native = dynamic_cast<const ScalarPatch*>(&restored_scalar.reference());
        const auto* restored_vector_native = dynamic_cast<const VectorPatch*>(&restored_vector.reference());
        ARIADNE_TESTING_PROVE(restored_scalar_native != nullptr);
        ARIADNE_TESTING_PROVE(restored_vector_native != nullptr);
        if (restored_scalar_native != nullptr) {
            ARIADNE_TESTING_PROVE(same(*restored_scalar_native, scalar));
        }
        if (restored_vector_native != nullptr) {
            ARIADNE_TESTING_PROVE(same(*restored_vector_native, vector));
        }
        const V erased_all = discard_variables(original_vector, {0u, 1u});
        const auto erased_all_values = erased_all(Vector<B>(0u, B(pr)));
        ARIADNE_TESTING_EXPECT_EQUAL(erased_all.argument_size(), 0u);
        ARIADNE_TESTING_EXPECT_SAME(erased_all_values[0u], B(-1.125_x, 1.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(erased_all_values[1u], B(-1.25_x, 1.25_x, pr));
        const V original_empty = empty;
        const V erased_empty_lifted = embed_error(original_empty);
        const V erased_empty_reduced = discard_variables(erased_empty_lifted, {0u, 1u});
        ARIADNE_TESTING_EXPECT_EQUAL(erased_empty_lifted.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(erased_empty_reduced.argument_size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(erased_empty_reduced.result_size(), 0u);
        ARIADNE_TESTING_PROVE(erased_empty_reduced(Vector<B>(0u, B(pr))).zero_element().precision() == pr);
        ARIADNE_TESTING_PROVE(erased_lifted_scalar.precision() == pr);
        ARIADNE_TESTING_PROVE(erased_lifted_vector.precision() == pr);
        ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(original_empty, {2u}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(original_vector, {1u, 0u}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(original_scalar, {0u, 0u}));
        ARIADNE_TESTING_EXPECT_EQUAL(original_scalar.error().raw(), F(0.125_x, pr));
        // Keep the evaluated vector alive across the assertion callback.
        // Indexing a temporary returns a reference to a destroyed element.
        const auto original_values = original_vector(point);
        ARIADNE_TESTING_EXPECT_EQUAL(original_values.size(), 2u);
        ARIADNE_TESTING_EXPECT_SAME(original_values[0u], B(0.375_x, 0.625_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(original_values[1u], B(0.25_x, 0.75_x, pr));
    }

    void test_physical_reconditioning_taylor() {
        check_physical_reconditioning<ValidatedBoundsTaylorModelDP>(dp);
        check_physical_reconditioning<ValidatedBoundsTaylorModelMP>(MultiplePrecision(192u));
    }
    void test_physical_reconditioning_chebyshev() {
        check_physical_reconditioning<ValidatedBoundsChebyshevModelDP>(dp);
        check_physical_reconditioning<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(192u));
        check_physical_reconditioning<ValidatedIntervalChebyshevModelDP>(dp);
        check_physical_reconditioning<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(192u));
    }

    //! \brief Verify selectable physical bounds and native precision through actual handles.
    template<class M>
    void check_polymorphic_selectable_range(typename M::PrecisionType pr) {
        using F = typename M::RawFloatType;
        using B = Bounds<F>;
        using R = typename M::RangeType;
        using S = ScalarFunctionModelType<M>;
        using V = VectorFunctionModelType<M>;
        using ScalarPatch = ScaledFunctionPatch<M>;
        using VectorPatch = VectorScaledFunctionPatch<M>;
        const Sweeper<F> policy = TrivialSweeper<F>(pr);
        const BoxDomainType domain{
            {2, 6}
        };
        const BoxDomainType centred{
            {3, 5}
        };
        const BoxDomainType singleton{
            {5, 5}
        };
        const BoxDomainType outside{
            {1, 5}
        };
        const M x = M::coordinate(1u, 0u, policy);
        M quadratic = sqr(x);
        quadratic.set_error(Error<F>(F(0.125_x, pr)));
        const M shifted = x + B(2u, pr);
        const ScalarPatch scalar(domain, quadratic);
        const VectorPatch vector(domain, Vector<M>{quadratic, shifted});
        const S scalar_handle = scalar;
        const V vector_handle = vector;
        ARIADNE_TESTING_PROVE(scalar_handle.precision() == pr);
        ARIADNE_TESTING_PROVE(vector_handle.precision() == pr);
        ARIADNE_TESTING_EXPECT_SAME(scalar_handle.range(BoundingMethod::Chebyshev), scalar.range());
        ARIADNE_TESTING_EXPECT_SAME(scalar_handle.range(BoundingMethod::Bernstein, 0u), R(-1.125_x, 1.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(scalar_handle.range(BoundingMethod::Bernstein, 1u), R(-0.125_x, 1.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(scalar_handle.range(centred, (BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})), 1u), R(-0.125_x, 0.375_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(scalar_handle.range(singleton, BoundingMethod::Bernstein, 2u), R(0.125_x, 0.375_x, pr));
        const auto check_selection = [&](const auto& method, SizeType depth) {
            const auto actual = vector_handle.range(centred, method, depth);
            const auto direct = vector.range(centred, method, depth);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.dimension(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(actual[0u], scalar_handle.range(centred, method, depth));
            ARIADNE_TESTING_EXPECT_SAME(actual[0u], direct[0u]);
            ARIADNE_TESTING_EXPECT_SAME(actual[1u], direct[1u]);
            ARIADNE_TESTING_EXPECT_SAME(actual[1u], R(1.5_x, 2.5_x, pr));
            ARIADNE_TESTING_PROVE(actual[0u].lower_bound().raw().precision() == pr);
        };
        check_selection(BoundingMethod::Chebyshev, 0u);
        check_selection(BoundingMethod::Bernstein, 1u);
        check_selection(BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein}), 1u);
        const auto full_vector = vector_handle.range(BoundingMethod::Bernstein, 1u);
        ARIADNE_TESTING_EXPECT_SAME(full_vector[0u], R(-0.125_x, 1.125_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(full_vector[1u], R(1u, 3u, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION(scalar_handle.range(outside, BoundingMethod::Bernstein));
        ARIADNE_TESTING_EXPECT_EXCEPTION(vector_handle.range(outside, BoundingMethod::Chebyshev));
        ARIADNE_TESTING_EXPECT_EXCEPTION(scalar_handle.range(BoundingMethod::Chebyshev, 1u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(vector_handle.range(static_cast<BoundingMethod>(99)));

        const V empty = VectorPatch(domain, M::zeros(0u, 1u, policy));
        ARIADNE_TESTING_PROVE(empty.precision() == pr);
        ARIADNE_TESTING_EXPECT_EQUAL(empty.range().dimension(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty.range(centred, (BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein})), 1u).dimension(), 0u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(empty.range(outside, BoundingMethod::Bernstein));
        ARIADNE_TESTING_PROVE(embed_error(empty).precision() == pr);
        ARIADNE_TESTING_PROVE(discard_variables(empty, {0u}).precision() == pr);
        ARIADNE_TESTING_PROVE(same(scalar.model(), quadratic));
        ARIADNE_TESTING_PROVE(same(vector.model(1u), shifted));
    }

    void test_polymorphic_selectable_range_taylor() {
        check_polymorphic_selectable_range<ValidatedBoundsTaylorModelDP>(dp);
        check_polymorphic_selectable_range<ValidatedBoundsTaylorModelMP>(MultiplePrecision(192u));
    }
    void test_polymorphic_selectable_range_chebyshev() {
        check_polymorphic_selectable_range<ValidatedBoundsChebyshevModelDP>(dp);
        check_polymorphic_selectable_range<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(192u));
        check_polymorphic_selectable_range<ValidatedIntervalChebyshevModelDP>(dp);
        check_polymorphic_selectable_range<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(192u));
    }

    //! \brief Split physical vector patches and preserve their typed empty outputs.
    template<class M>
    void check_physical_vector_split(typename M::PrecisionType pr) {
        using F = typename M::RawFloatType;
        using B = Bounds<F>;
        using V = VectorFunctionModelType<M>;
        using Patch = VectorScaledFunctionPatch<M>;
        const Sweeper<F> policy = TrivialSweeper<F>(pr);
        const BoxDomainType domain{
            { 2, 6},
            {-2, 2}
        };
        M x = M::coordinate(2u, 0u, policy);
        M y = M::coordinate(2u, 1u, policy);
        x.set_error(Error<F>(F(0.125_x, pr)));
        y.set_error(Error<F>(F(0.25_x, pr)));
        const Patch parent(domain, Vector<M>{x, y});
        const auto children = split(parent, 0u);
        const BoxDomainType lower{
            { 2, 4},
            {-2, 2}
        };
        const BoxDomainType upper{
            { 4, 6},
            {-2, 2}
        };
        ARIADNE_TESTING_EXPECT_EQUAL(children.first.domain(), lower);
        ARIADNE_TESTING_EXPECT_EQUAL(children.second.domain(), upper);
        const V left = children.first;
        const V right = children.second;
        const auto left_values = left(Vector<B>{B(3u, pr), B(1u, pr)});
        const auto right_values = right(Vector<B>{B(5u, pr), B(1u, pr)});
        ARIADNE_TESTING_EXPECT_EQUAL(left_values.size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(right_values.size(), 2u);
        ARIADNE_TESTING_EXPECT_SAME(left_values[0u], B(-0.625_x, -0.375_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(right_values[0u], B(0.375_x, 0.625_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(left_values[1u], B(0.25_x, 0.75_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(right_values[1u], B(0.25_x, 0.75_x, pr));
        const auto middle = split(parent.models(), 0u, SplitPart::MIDDLE);
        const auto middle_values = evaluate(middle, Vector<B>{B(0.5_x, pr), B(0.5_x, pr)});
        ARIADNE_TESTING_EXPECT_SAME(middle_values[0u], B(0.125_x, 0.375_x, pr));
        ARIADNE_TESTING_EXPECT_SAME(middle_values[1u], B(0.25_x, 0.75_x, pr));
        const Patch empty(domain, M::zeros(0u, 2u, policy));
        const auto empty_children = split(empty, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_children.first.domain(), lower);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_children.second.domain(), upper);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_children.first.result_size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_children.second.result_size(), 0u);
        ARIADNE_TESTING_PROVE(empty_children.first.precision() == pr);
        ARIADNE_TESTING_PROVE(empty_children.second.precision() == pr);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_children.first.models().zero_element().argument_size(), 2u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(split(empty, 2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(split(parent.models(), 0u, static_cast<SplitPart>(99)));
        ARIADNE_TESTING_PROVE(same(parent.model(0u), x));
        ARIADNE_TESTING_PROVE(same(parent.model(1u), y));
    }

    void test_physical_vector_split_taylor() {
        check_physical_vector_split<ValidatedBoundsTaylorModelDP>(dp);
        check_physical_vector_split<ValidatedBoundsTaylorModelMP>(MultiplePrecision(192u));
    }
    void test_physical_vector_split_chebyshev() {
        check_physical_vector_split<ValidatedBoundsChebyshevModelDP>(dp);
        check_physical_vector_split<ValidatedBoundsChebyshevModelMP>(MultiplePrecision(192u));
        check_physical_vector_split<ValidatedIntervalChebyshevModelDP>(dp);
        check_physical_vector_split<ValidatedIntervalChebyshevModelMP>(MultiplePrecision(192u));
    }

    //! \brief Charge independent errors and discarded Chebyshev modes exactly once.
    void test_remainder_and_sweeping() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = Error<F>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            const Sweeper<F> linear = GradedSweeper<F>(pr, 1u);
            M x = M::coordinate(1u, 0u, full);
            M y = M::constant(1u, B(2u, pr), full);
            x.set_error(E(F(0.25_x, pr)));
            y.set_error(E(F(0.125_x, pr)));
            const Vector<B> point{B(0.5_x, pr)};
            const M product = x * y;
            // ||x_poly||=1, ||y_poly||=2: 1/8+1/2+1/32=21/32.
            ARIADNE_TESTING_EXPECT_EQUAL(product.error().raw(), F(0.65625_x, pr));
            const B exact_product = B(0.25_x, 0.75_x, pr) * B(1.875_x, 2.125_x, pr);
            ARIADNE_TESTING_PROVE(refines(exact_product, evaluate(product, point)));
            ARIADNE_TESTING_EXPECT_EQUAL((x * B(2u, pr)).error().raw(), F(0.5_x, pr));

            const M coordinate = M::coordinate(1u, 0u, full);
            const M square = sqr(coordinate);
            auto truncated = square;
            truncated.truncate(1u);
            ARIADNE_TESTING_EXPECT_EQUAL(truncated.degree(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(truncated.error().raw(), F(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(truncated[MultiIndex{0u}], typename M::CoefficientType(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(truncated.range()), B(0, 1, pr));
            auto swept = square;
            swept.sweep(linear);
            ARIADNE_TESTING_EXPECT_EQUAL(swept.degree(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(swept.error().raw(), F(0.5_x, pr));
            ARIADNE_TESTING_PROVE(!swept.properties().hard_degree_cap().has_value());
            auto stored = coordinate;
            stored.set_properties(linear);
            const M limited = stored * stored;
            ARIADNE_TESTING_EXPECT_EQUAL(limited.degree(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(limited.error().raw(), F(0.5_x, pr));
            ARIADNE_TESTING_PROVE(refines(B(0.25_x, pr), evaluate(limited, point)));
            if constexpr (Same<F, FloatMP>) {
                const Sweeper<F> wrong = GradedSweeper<F>(MultiplePrecision(256u), 1u);
                ARIADNE_TESTING_EXPECT_EXCEPTION(swept.sweep(wrong));
                ARIADNE_TESTING_EXPECT_EXCEPTION(swept.set_properties(wrong));
            }
        };
        check.template operator()<ValidatedBoundsChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalChebyshevModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalChebyshevModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_chebyshev_model");
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_native_representation);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_certified_basis_conversion);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_physical_basis_conversion);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_configured_model_factory);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_remainder_and_sweeping);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_scalar_lifecycle);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_patch_model_metadata);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_patch_model_construction);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_native_approximate_evaluation);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_patch_model_scalar_arithmetic);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_elementary_algebra_bridge);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_generic_function_model_evaluation);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_vector_construction);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_composition_and_powers);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_checked_composition);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_vector_partial_evaluation);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_calculus);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_gradient);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_selectable_bounding);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_domain_operations);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_reconditioning);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_model_bounds_and_tolerance);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_validated_relations);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_ordinary_elementary_dispatch);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_absolute_unit_certificate);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_ordinary_order_dispatch);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_physical_coordinate_kernels);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_physical_polynomial_export);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_bounds_dp_patch);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_bounds_mp_patch);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_interval_dp_patch);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_interval_mp_patch);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_bounds_dp_factory);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_bounds_mp_factory);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_interval_dp_factory);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_interval_mp_factory);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_bounds_dp_operations);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_bounds_mp_operations);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_interval_dp_operations);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_interval_mp_operations);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_bounds_dp_composition);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_bounds_mp_composition);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_interval_dp_composition);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_interval_mp_composition);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_bounds_dp_relations);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_bounds_mp_relations);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_interval_dp_relations);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_interval_mp_relations);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_physical_reconditioning_taylor);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_physical_reconditioning_chebyshev);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_selectable_range_taylor);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_polymorphic_selectable_range_chebyshev);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_physical_vector_split_taylor);
    ARIADNE_TESTING_ADD_TEST(TestChebyshevModel, test_physical_vector_split_chebyshev);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
