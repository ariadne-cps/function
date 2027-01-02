/***************************************************************************
 *            test_multifunction.cpp
 *
 *  Copyright  2020  Pieter Collins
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

#include <cassert>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>

#include <fenv.h>

#include "algebra/sweeper.hpp"
#include "function/multifunction.hpp"
#include "function/taylor_multifunction.hpp"
#include "numeric/numeric.hpp"

#include "ariadne-testing.hpp"

using namespace std;
using namespace Ariadne;

// Explicit instantiation must not require operations absent from interval factories.
namespace Ariadne {
template class FunctionModelCreator<ScaledFunctionPatchFactory<ValidatedIntervalTaylorModelDP>, RealVector>;
template class FunctionModelCreator<ScaledFunctionPatchFactory<ValidatedIntervalTaylorModelMP>, RealVector>;
} // namespace Ariadne

template<class Creator>
concept CanCreateZero = requires(Creator& creator) { creator.create_zero(); };
static_assert(CanCreateZero<ScaledFunctionPatchCreator<ValidatedTaylorModelDP>>);
static_assert(!CanCreateZero<ScaledFunctionPatchCreator<ValidatedIntervalTaylorModelDP>>);
static_assert(!CanCreateZero<ScaledFunctionPatchCreator<ValidatedIntervalTaylorModelMP>>);

template<class Model>
concept CanMeasureGenericDistance = requires(const Model& f, const ValidatedScalarMultivariateFunction& g) { distance(f, g); };
static_assert(CanMeasureGenericDistance<ScaledFunctionPatch<ValidatedTaylorModelDP>>);
static_assert(!CanMeasureGenericDistance<ScaledFunctionPatch<ValidatedIntervalTaylorModelDP>>);
static_assert(!CanMeasureGenericDistance<ScaledFunctionPatch<ValidatedIntervalTaylorModelMP>>);

class TestMultifunction : public Ariadne::Testing::ContextFixture {
    using ScalarIntervalFunctionModel = ValidatedIntervalTaylorFunctionModel<FloatMP>;
    using VectorIntervalFunctionModel = ValidatedVectorIntervalTaylorFunctionModel<FloatMP>;
    using UpperInterval = Interval<FloatMPUpperBound>;
    UpperInterval create_zero(const UpperInterval& ivl);

  public:
    using ContextFixture::ContextFixture;
    void set_up() { Dyadic::set_default_writer(DecimalWriter()); }

    Void test_taylor_concept();
    Void test_taylor_evaluate();
    Void test_double_precision_evaluate();
    Void test_function_set();
    Void test_checked_compact_snapshot();
    Void test_multiflow_representation();
    Void test_multiflow_dimensions();
    Void test_curried_domain_metadata();
};

Void TestMultifunction::test_taylor_concept() {
    MultiplePrecision pr(128);
    BoxDomainType dom({
        {-1, +1},
        {-1, +1}
    });
    ThresholdSweeper<FloatMP> swp(pr, 1e-10);
    UpperInterval c(pr);
    ScalarIntervalFunctionModel f(dom, swp);
    Bounds<FloatMP> x(pr);
    ValidatedNumber y;

    +f;
    -f;
    f + f;
    f - f;
    f* f;
    f / f;
    f + c;
    f - c;
    f* c;
    f / c;
    c + f;
    c - f;
    c* f;
    c / f;
    f + x;
    f - x;
    f* x;
    f / x;
    x + f;
    x - f;
    x* f;
    x / f;
    f + y;
    f - y;
    f* y;
    f / y;
    y + f;
    y - f;
    y* f;
    y / f;

    nul(f);
    pos(f);
    neg(f);
    sqr(f);
    rec(f);
    pow(f, 0u);
    pow(f, 0);
    sqrt(f);
    exp(f);
    log(f);
    sin(f);
    cos(f);
    tan(f);
    atan(f);
}

auto TestMultifunction::create_zero(const UpperInterval& ivl) -> UpperInterval {
    ARIADNE_TESTING_NOTE("create_zero(ivl)");
    ARIADNE_TESTING_NOTE("ivl=" << ivl << ", nul(ivl.lower_bound())=" << nul(ivl.lower_bound()));
    return UpperInterval(nul(ivl.lower_bound()), nul(ivl.upper_bound()));
}

Void TestMultifunction::test_taylor_evaluate() {
    MultiplePrecision pr(128);
    BoxDomainType dom({
        {0, 1},
        {1, 3}
    });
    ThresholdSweeper<FloatMP> swp(pr, 1e-10);
    ScalarIntervalFunctionModel x0 = ScalarIntervalFunctionModel::coordinate(dom, 0, swp);
    ScalarIntervalFunctionModel x1 = ScalarIntervalFunctionModel::coordinate(dom, 1, swp);
    UpperInterval one(1, 1, pr);
    UpperInterval c01(3, 5, pr);
    UpperInterval c(7, 11, pr);
    ScalarIntervalFunctionModel xc = ScalarIntervalFunctionModel::constant(dom, c, swp);

    Vector<ValidatedNumber> u({0.75_x, 2.5_x});
    // Vector<ValidatedNumber> u({0.75_x,-0.5_x});
    Vector<FloatMPBounds> v(u, pr);
    Vector<FloatDPBounds> w(u, dp);

    ARIADNE_TESTING_EXPECT_SAME(xc(v), c);
    ARIADNE_TESTING_EXPECT_SAME(x0(v), one * v[0]);
    ARIADNE_TESTING_EXPECT_SAME(x1(v), one * v[1]);
    [[maybe_unused]] ScalarIntervalFunctionModel sf(c01 * x0 * x1 + c);
    ARIADNE_TESTING_EXPECT_SAME(sf(v), c01 * v[0] * v[1] + c);
    // ARIADNE_TESTING_EXPECT_SAME(sf(w), c01*w[0]*w[1]+c);
    ARIADNE_TESTING_INSPECT("sf(w)", sf(w));

    [[maybe_unused]] VectorIntervalFunctionModel vf({c01 * x0 * x1 + c, x0 + x1});
    ARIADNE_TESTING_EXPECT_SAME(vf(v), Box<UpperInterval>({c01 * v[0] * v[1] + c, one * v[0] + v[1]}));
}

Void TestMultifunction::test_double_precision_evaluate() {
    using ScalarDP = ValidatedIntervalTaylorFunctionModel<FloatDP>;
    using VectorDP = ValidatedVectorIntervalTaylorFunctionModel<FloatDP>;
    using IntervalDP = Interval<FloatDPUpperBound>;

    BoxDomainType dom({
        {0, 1},
        {1, 3}
    });
    ThresholdSweeper<FloatDP> swp(dp, 1e-10);
    ScalarDP x0 = ScalarDP::coordinate(dom, 0, swp);
    ScalarDP x1 = ScalarDP::coordinate(dom, 1, swp);
    IntervalDP c01(3, 5, dp);
    IntervalDP c(7, 11, dp);
    IntervalDP one(1, 1, dp);

    Vector<ValidatedNumber> point({0.75_x, 2.5_x});
    Vector<FloatDPBounds> x(point, dp);
    ScalarDP sf(c01 * x0 * x1 + c);
    VectorDP vf({sf, x0 + x1});

    ARIADNE_TESTING_EXPECT_SAME(sf(x), c01 * x[0] * x[1] + c);
    ARIADNE_TESTING_EXPECT_SAME(vf(x), Box<IntervalDP>({c01 * x[0] * x[1] + c, one * x[0] + x[1]}));
}

namespace {

// Deliberately omit a domain contract: being callable and wrapping an
// annotated function set is not sufficient to advertise its validity domain.
struct UnannotatedScalarSetCallable {
    FunctionSet<ValidatedTag, Real(RealVector), CompactSet> underlying;

    CompactSet<ValidatedTag, Real> operator()(const Vector<ValidatedNumber>& x) const {
        return underlying(x);
    }
    friend OutputStream& operator<<(OutputStream& os, const UnannotatedScalarSetCallable& callable) {
        return os << callable.underlying;
    }
};

template<class Interface>
class ScalarSetWithoutDomain : public Interface {
    FunctionSet<ValidatedTag, Real(RealVector), CompactSet> _underlying;

  public:
    explicit ScalarSetWithoutDomain(const FunctionSet<ValidatedTag, Real(RealVector), CompactSet>& underlying)
        : _underlying(underlying) {}
    CompactSet<ValidatedTag, Real> _call(const Vector<ValidatedNumber>& x) const override {
        return _underlying(x);
    }
    OutputStream& _write(OutputStream& os) const override { return os << _underlying; }
};

class CompactMultiflowWithoutDomain : public ValidatedCompactMultiflow::Interface {
    const ValidatedCompactMultiflow::Interface& _underlying;

  public:
    explicit CompactMultiflowWithoutDomain(const ValidatedCompactMultiflow::Interface& underlying)
        : _underlying(underlying) {}
    CompactSet<ValidatedTag, RealVector(Real)> _call(const Vector<ValidatedNumber>& x) const override {
        return _underlying._call(x);
    }
    Function<ValidatedTag, CompactSet<ValidatedTag, RealVector>(RealVector)> _curry() const override {
        return _underlying._curry();
    }
    OutputStream& _write(OutputStream& os) const override { return _underlying._write(os); }
};

} // namespace

Void TestMultifunction::test_function_set() {
    using Ivl = Interval<FloatMPUpperBound>;

    MultiplePrecision pr(128);
    BoxDomainType dom({
        {-1, +1},
        {-1, +1}
    });
    //    BoxDomainType dom({{0,1},{1,3}});
    ThresholdSweeper<FloatMP> swp(pr, 1e-10);
    ScalarIntervalFunctionModel x0 = ScalarIntervalFunctionModel::coordinate(dom, 0, swp);
    ScalarIntervalFunctionModel x1 = ScalarIntervalFunctionModel::coordinate(dom, 1, swp);

    ScalarIntervalFunctionModel sf = Ivl(3, 5, pr) * x0 * x1 + Ivl(7, 11, pr);

    ValidatedIntervalTaylorFunctionSet<FloatMP> fset(sf);
    FunctionSet<ValidatedTag, Real(RealVector), CompactSet> gset(fset);
    CompactSet<ValidatedTag, Real(RealVector)> gfset(fset);
    const Vector<ValidatedNumber> origin{0, 0};
    const CompactSet<ValidatedTag, Real(RealVector)>::Interface& scalar_set_interface = fset;
    ARIADNE_TESTING_PROVE(same(cast_exact_interval(scalar_set_interface._call(origin).bounding_box()), ExactIntervalType(7, 11)));
    const MultifunctionInterface<ValidatedTag, Real(RealVector), CompactSet>& scalar_interface = sf;
    ScaledFunctionPatchFactory<ValidatedIntervalTaylorModelMP> interval_factory(swp);
    ARIADNE_TESTING_EXPECT_EQUAL(interval_factory.properties().precision(), pr);
    const auto scalar_image = gset(origin);
    ARIADNE_TESTING_PROVE(same(cast_exact_interval(scalar_image.bounding_box()), ExactIntervalType(7, 11)));
    using ScalarSet = FunctionSet<ValidatedTag, Real(RealVector), CompactSet>;
    using ScalarMultifunction = ValidatedCompactScalarMultivariateMultifunction;
    const ScalarSet default_set(new ScalarSetWithoutDomain<ScalarSet::Interface>(gset));
    const ScalarMultifunction default_multifunction(new ScalarSetWithoutDomain<ScalarMultifunction::Interface>(gset));
    ARIADNE_TESTING_PROVE(!default_set.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(!default_multifunction.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(same(default_set(origin).bounding_box(), scalar_image.bounding_box()));
    ARIADNE_TESTING_PROVE(same(default_multifunction(origin).bounding_box(), scalar_image.bounding_box()));
    ARIADNE_TESTING_PROVE(same(cast_exact_interval(gfset(origin).bounding_box()), ExactIntervalType(7, 11)));
    ValidatedCompactScalarMultivariateMultifunction multifunction(sf);
    ARIADNE_TESTING_PROVE(multifunction.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(*multifunction.bounded_domain() == dom);
    ARIADNE_TESTING_PROVE(gset.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(gfset.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(*gset.bounded_domain() == dom);
    ARIADNE_TESTING_PROVE(*gfset.bounded_domain() == dom);
    const ValidatedCompactScalarMultivariateMultifunction from_function_set(gset);
    ARIADNE_TESTING_PROVE(from_function_set.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(*from_function_set.bounded_domain() == dom);
    // A callable with no explicit domain metadata must not acquire an
    // invented whole-space or zero-dimensional domain through erasure.
    const UnannotatedScalarSetCallable unannotated{gset};
    const FunctionSet<ValidatedTag, Real(RealVector), CompactSet> unknown_set(unannotated);
    ARIADNE_TESTING_PROVE(!unknown_set.bounded_domain().has_value());
    const ValidatedCompactScalarMultivariateMultifunction unknown_domain(unknown_set);
    ARIADNE_TESTING_PROVE(!unknown_domain.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(same(cast_exact_interval(unknown_domain(origin).bounding_box()), ExactIntervalType(7, 11)));
    ARIADNE_TESTING_PROVE(same(cast_exact_interval(multifunction(origin).bounding_box()), ExactIntervalType(7, 11)));
    VectorIntervalFunctionModel vf{sf, x0 + x1};
    ValidatedCompactVectorMultivariateMultifunction vector_multifunction(vf);
    ARIADNE_TESTING_PROVE(same(vector_multifunction(origin).bounding_box(), vf(origin).bounding_box()));
    ValidatedVectorIntervalTaylorFunctionSet<FloatMP> vfset(vf);
    CompactSet<ValidatedTag, RealVector(RealVector)> vector_set(vfset);
    ARIADNE_TESTING_PROVE(vector_set.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(*vector_set.bounded_domain() == dom);
    const CompactSet<ValidatedTag, RealVector(RealVector)>::Interface& vector_set_interface = vfset;
    ARIADNE_TESTING_PROVE(same(vector_set_interface._call(origin).bounding_box(), vector_set(origin).bounding_box()));
    const MultifunctionInterface<ValidatedTag, RealVector(RealVector), CompactSet>& vector_interface = vf;
    const auto vector_image = vector_set(origin).bounding_box();
    ARIADNE_TESTING_EXPECT_EQUAL(vector_image.dimension(), 2u);
    ARIADNE_TESTING_PROVE(vector_image[0].lower_bound().raw() <= FloatDP(7, dp));
    ARIADNE_TESTING_PROVE(vector_image[0].upper_bound().raw() >= FloatDP(11, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(vector_image[1].lower_bound().raw(), FloatDP(0, dp));
    ARIADNE_TESTING_EXPECT_EQUAL(vector_image[1].upper_bound().raw(), FloatDP(0, dp));
    std::ostringstream text;
    text << gset << gfset << multifunction << vector_set;
    scalar_interface._write(text);
    vector_interface._write(text);
    scalar_set_interface._write(text);
    vector_set_interface._write(text);
    ARIADNE_TESTING_PROVE(text.str().find("FunctionSet(") != String::npos);
}

Void TestMultifunction::test_checked_compact_snapshot() {
    const auto check = [this]<class F>(const Sweeper<F>& swp) {
        using M = ValidatedIntervalTaylorModel<F>;
        using S = ScaledFunctionPatch<M>;
        using Ivl = typename M::NumericType;
        using B = typename M::ValidatedNumericType;
        const auto pr = swp.precision();
        const BoxDomainType dom{
            {2, 6}
        };
        // At x=5 the whole image lies strictly above 5. In MP the
        // gap is deliberately smaller than a DP ulp at this point.
        auto perturbation = Ivl(1, 1, pr);
        const SizeType halvings = Same<F, FloatMP> ? 80u : 3u;
        for (SizeType step_index = 0u; step_index != halvings; ++step_index) {
            perturbation = perturbation / Ivl(2, 2, pr);
        }
        auto scalar = S::coordinate(dom, 0u, swp) + Ivl(1, 2, pr) * perturbation;
        auto vector = join(scalar, -scalar);
        const Vector<ValidatedNumber> sample(1u, ValidatedNumber(5));
        const Vector<B> native_sample(sample, pr);
        const auto scalar_snapshot = make_interval_taylor_compact_multifunction(scalar);
        const auto vector_snapshot = make_interval_taylor_compact_multifunction(vector);
        const CompactSet<ValidatedTag, Real(RealVector)> scalar_set{ValidatedIntervalTaylorFunctionSet<F>(scalar)};
        const CompactSet<ValidatedTag, RealVector(RealVector)> vector_set{ValidatedVectorIntervalTaylorFunctionSet<F>(vector)};
        const auto check_images = [&]() {
            const auto scalar_domain = scalar_snapshot.bounded_domain();
            const auto vector_domain = vector_snapshot.bounded_domain();
            ARIADNE_TESTING_PROVE(scalar_set.bounded_domain().has_value());
            ARIADNE_TESTING_PROVE(vector_set.bounded_domain().has_value());
            ARIADNE_TESTING_PROVE(*scalar_set.bounded_domain() == dom);
            ARIADNE_TESTING_PROVE(*vector_set.bounded_domain() == dom);
            ARIADNE_TESTING_PROVE(scalar_domain.has_value());
            ARIADNE_TESTING_PROVE(vector_domain.has_value());
            ARIADNE_TESTING_PROVE(*scalar_domain == dom);
            ARIADNE_TESTING_PROVE(*vector_domain == dom);
            // Exercise a second layer of type erasure, including the
            // Function specialization used for compact-valued reach maps.
            using SnapshotWrapper = MultifunctionWrapper<ValidatedCompactVectorMultivariateMultifunction,
                                                         ValidatedTag, RealVector(RealVector), CompactSet>;
            const Function<ValidatedTag, CompactSet<ValidatedTag, RealVector>(RealVector)> wrapped_vector(
                std::make_shared<SnapshotWrapper>(vector_snapshot));
            ARIADNE_TESTING_PROVE(wrapped_vector.bounded_domain().has_value());
            ARIADNE_TESTING_PROVE(*wrapped_vector.bounded_domain() == dom);
            const auto scalar_image = scalar_snapshot(sample);
            const auto vector_image = vector_snapshot(sample);
            ARIADNE_TESTING_PROVE(same(scalar_set(sample).bounding_box(), scalar_image.bounding_box()));
            ARIADNE_TESTING_PROVE(same(vector_set(sample).bounding_box(), vector_image.bounding_box()));
            ARIADNE_TESTING_PROVE(scalar_set(sample).separated(ExactIntervalType(0, 5)));
            ARIADNE_TESTING_PROVE(vector_set(sample).separated(ExactBoxType{
                { 0, 5},
                {-6, 0}
            }));
            ARIADNE_TESTING_PROVE(scalar_image.separated(ExactIntervalType(0, 5)));
            ARIADNE_TESTING_PROVE(vector_image.separated(ExactBoxType{
                { 0, 5},
                {-6, 0}
            }));
            ARIADNE_TESTING_PROVE(scalar_image.inside(ExactIntervalType(4, 6)));
            ARIADNE_TESTING_PROVE(vector_image.inside(ExactBoxType{
                { 4,  6},
                {-6, -4}
            }));
            const auto scalar_box = scalar_image.bounding_box();
            const auto vector_box = vector_image.bounding_box();
            ARIADNE_TESTING_EXPECT_EQUAL(vector_box.dimension(), 2u);
            ARIADNE_TESTING_PROVE(same(scalar_box, vector_box[0u]));
            ARIADNE_TESTING_PROVE(same(-scalar_box, vector_box[1u]));
            if constexpr (Same<F, FloatMP>) {
                // The public box rounds outward to DP. The separation
                // proof above must still use the native image, not this box.
                ARIADNE_TESTING_EXPECT_EQUAL(scalar_box.lower_bound().raw(), FloatDP(5, dp));
                ARIADNE_TESTING_PROVE(scalar_box.upper_bound().raw() > FloatDP(5, dp));
            } else {
                ARIADNE_TESTING_PROVE(same(cast_exact_interval(scalar_box), ExactIntervalType(5.125_x, 5.25_x)));
            }
        };
        check_images();

        // Both the legacy typed wrappers and the generic snapshots must
        // reject invalid physical calls. The old typed wrappers bypassed
        // the physical domain check by unscaling directly.
        const ValidatedIntervalTaylorFunctionModel<F> legacy_scalar(scalar);
        const ValidatedVectorIntervalTaylorFunctionModel<F> legacy_vector(vector);
        ARIADNE_TESTING_PROVE(same(legacy_scalar(native_sample), evaluate(scalar, native_sample)));
        ARIADNE_TESTING_PROVE(same(legacy_vector(native_sample), Box<Ivl>(evaluate(vector, native_sample))));
        for (const auto& invalid: {
                 Vector<ValidatedNumber>(1u, ValidatedNumber(7)),
                 Vector<ValidatedNumber>{5, 0}
        }) {
            const Vector<B> invalid_native(invalid, pr);
            ARIADNE_TESTING_EXPECT_THROWS(DomainException, legacy_scalar(invalid_native));
            ARIADNE_TESTING_EXPECT_THROWS(DomainException, legacy_vector(invalid_native));
            ARIADNE_TESTING_EXPECT_THROWS(DomainException, scalar_snapshot(invalid));
            ARIADNE_TESTING_EXPECT_THROWS(DomainException, vector_snapshot(invalid));
            ARIADNE_TESTING_EXPECT_THROWS(DomainException, scalar_set(invalid));
            ARIADNE_TESTING_EXPECT_THROWS(DomainException, vector_set(invalid));
        }

        // Snapshot ownership, including the original domain and precision.
        scalar.model().clear();
        vector[0u] = S::zero(dom, swp);
        vector[1u] = S::zero(dom, swp);
        ARIADNE_TESTING_PROVE(same(evaluate(scalar, native_sample), Ivl(0, 0, pr)));
        ARIADNE_TESTING_PROVE(same(evaluate(vector, native_sample)[0u], Ivl(0, 0, pr)));
        check_images();
    };
    const Sweeper<FloatDP> dp_sweeper = TrivialSweeper<FloatDP>(dp);
    const Sweeper<FloatMP> mp_sweeper = TrivialSweeper<FloatMP>(MultiplePrecision(128u));
    check(dp_sweeper);
    check(mp_sweeper);
}

Void TestMultifunction::test_multiflow_representation() {
    using Ivl = Interval<FloatMPUpperBound>;
    using P = ValidatedTag;

    MultiplePrecision pr(128);
    BoxDomainType dom({
        {-1, +1},
        {-1, +1},
        { 0, +1}
    });
    //    BoxDomainType dom({{0,1},{1,3}});
    ThresholdSweeper<FloatMP> swp(pr, 1e-10);
    ScalarIntervalFunctionModel x0 = ScalarIntervalFunctionModel::coordinate(dom, 0, swp);
    ScalarIntervalFunctionModel x1 = ScalarIntervalFunctionModel::coordinate(dom, 1, swp);
    // The time coordinate follows the two initial-state coordinates.
    ScalarIntervalFunctionModel t = ScalarIntervalFunctionModel::coordinate(dom, 2, swp);

    VectorIntervalFunctionModel vf = {Ivl(3, 5, pr) * x0 * x1 * +Ivl(7, 11, pr), x1 * cos(t)};

    Vector<ValidatedNumber> w0({.375_x, 0.625_x});
    ValidatedNumber s(0.25_x);

    ValidatedIntervalTaylorMultiflow<FloatMP> phi(vf);
    ValidatedIntervalTaylorCurriedTrajectorySet<FloatMP> phi_w0 = phi(w0);
    CompactSet<P, RealVector> phi_w0_s = phi_w0(s);

    //    Function<P,CompactSet<P,RealVector(Real)>(RealVector)> const& phif=phi;
    const ValidatedCompactMultiflow::Interface& phif = phi;
    CompactSet<P, RealVector(Real)> phif_w0 = phif._call(w0);
    CompactSet<P, RealVector> phif_w0_s = phif_w0(s);

    // A multiflow built from a model must use the full (initial state, time)
    // argument, including the distinct time coordinate.
    const auto direct_image = vf(join(w0, s));
    ARIADNE_TESTING_PROVE(same(direct_image.bounding_box(), phi_w0_s.bounding_box()));
    const ValidatedNumber later_time(0.75_x);
    const auto later_image = phi_w0(later_time).bounding_box();
    ARIADNE_TESTING_PROVE(same(phi_w0_s.bounding_box()[0u], later_image[0u]));
    ARIADNE_TESTING_PROVE(phi_w0_s.bounding_box()[1u].lower_bound().raw() > later_image[1u].upper_bound().raw());

    const auto reach = phi.curry();
    const auto erased_reach = phif._curry();
    const ValidatedCompactMultiflow without_domain(std::make_shared<CompactMultiflowWithoutDomain>(phif));
    ARIADNE_TESTING_PROVE(!without_domain.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(same(without_domain(w0)(s).bounding_box(), phi_w0_s.bounding_box()));
    ARIADNE_TESTING_PROVE(phif._bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(*phif._bounded_domain() == remove(dom, 2u));
    ARIADNE_TESTING_PROVE(phif_w0.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(*phif_w0.bounded_domain() == dom[2u]);
    ARIADNE_TESTING_PROVE(erased_reach.bounded_domain().has_value());
    ARIADNE_TESTING_PROVE(*erased_reach.bounded_domain() == dom);
    ARIADNE_TESTING_PROVE(same(reach(join(w0, s)).bounding_box(), phi_w0_s.bounding_box()));
    ARIADNE_TESTING_PROVE(same(erased_reach(join(w0, s)).bounding_box(), phi_w0_s.bounding_box()));
    std::ostringstream flow_text;
    flow_text << phi;
    ARIADNE_TESTING_PROVE(flow_text.str().find("Multiflow(") == 0u);

    ARIADNE_TESTING_INSPECT("phi_w0", phi_w0);
    ARIADNE_TESTING_INSPECT("phif_w0", phif_w0);
    ARIADNE_TESTING_INSPECT("phi_w0_s", phi_w0_s);
    ARIADNE_TESTING_INSPECT("phif_w0_s", phif_w0_s);
}

Void TestMultifunction::test_multiflow_dimensions() {
    using Ivl = Interval<FloatMPUpperBound>;
    MultiplePrecision pr(128);
    ThresholdSweeper<FloatMP> swp(pr, 1e-10);
    BoxDomainType state_domain({
        {-1, 1},
        {-1, 1}
    });
    ScalarIntervalFunctionModel x0 = ScalarIntervalFunctionModel::coordinate(state_domain, 0, swp);
    ScalarIntervalFunctionModel x1 = ScalarIntervalFunctionModel::coordinate(state_domain, 1, swp);

    // A two-dimensional state cannot have a flow model with only two arguments.
    VectorIntervalFunctionModel missing_time({x0, x1});
    bool rejected_missing_time = false;
    try {
        [[maybe_unused]] ValidatedIntervalTaylorMultiflow<FloatMP> invalid(missing_time);
    } catch (const std::exception&) {
        rejected_missing_time = true;
    }
    ARIADNE_TESTING_PROVE(rejected_missing_time);

    // A correctly sized initial state cannot make a model without time a trajectory.
    const ValidatedVectorIntervalTaylorFunctionModel<FloatMP> missing_time_model(missing_time);
    const Vector<ValidatedNumber> initial_state{ValidatedNumber(0.25_x), ValidatedNumber(-0.25_x)};
    ARIADNE_TESTING_EXPECT_THROWS(std::runtime_error,
                                  ValidatedIntervalTaylorCurriedTrajectorySet<FloatMP>(missing_time_model, initial_state));

    BoxDomainType flow_domain({
        {-1, 1},
        {-1, 1},
        { 0, 1}
    });
    ScalarIntervalFunctionModel state0 = ScalarIntervalFunctionModel::coordinate(flow_domain, 0, swp);
    ScalarIntervalFunctionModel state1 = ScalarIntervalFunctionModel::coordinate(flow_domain, 1, swp);
    VectorIntervalFunctionModel valid_model({state0 + Ivl(0, 0, pr), state1});
    ValidatedIntervalTaylorMultiflow<FloatMP> valid(valid_model);

    // A curried trajectory requires exactly one initial value per state variable.
    bool rejected_wrong_state_size = false;
    try {
        [[maybe_unused]] auto invalid = valid(Vector<ValidatedNumber>({0.25_x}));
    } catch (const std::exception&) {
        rejected_wrong_state_size = true;
    }
    ARIADNE_TESTING_PROVE(rejected_wrong_state_size);
}

Void TestMultifunction::test_curried_domain_metadata() {
    const auto check = [this]<class F>(const Sweeper<F>& swp) {
        using M = ValidatedIntervalTaylorModel<F>;
        using S = ScaledFunctionPatch<M>;
        using V = VectorScaledFunctionPatch<M>;
        const BoxDomainType physical_box{
            {2, 6},
            {1, 3}
        };
        const V model{S::coordinate(physical_box, 0u, swp) + S::coordinate(physical_box, 1u, swp)};
        const ValidatedIntervalTaylorMultiflow<F> concrete(model);
        const ValidatedCompactMultiflow flow(std::make_shared<ValidatedIntervalTaylorMultiflow<F>>(concrete));
        ARIADNE_TESTING_PROVE(flow.bounded_domain().has_value());
        ARIADNE_TESTING_PROVE(*flow.bounded_domain() == remove(physical_box, 1u));
        // Use the size-and-value constructor explicitly: a singleton
        // integer brace can select a different constructor across compilers.
        for (const auto& initial_value: {ValidatedNumber(2), ValidatedNumber(4), ValidatedNumber(6)}) {
            const Vector<ValidatedNumber> initial(1u, initial_value);
            ARIADNE_TESTING_EXPECT_EQUAL(initial.size(), 1u);
            const auto trajectory = flow(initial);
            ARIADNE_TESTING_PROVE(trajectory.bounded_domain().has_value());
            ARIADNE_TESTING_PROVE(*trajectory.bounded_domain() == physical_box[1u]);
            const auto reach = concrete.curry();
            for (const auto& time: {ValidatedNumber(1), ValidatedNumber(2), ValidatedNumber(3)}) {
                ARIADNE_TESTING_PROVE(same(trajectory(time).bounding_box(),
                                           reach(join(initial, time)).bounding_box()));
            }
            ARIADNE_TESTING_EXPECT_THROWS(DomainException, trajectory(ValidatedNumber(0)));
        }
        const Vector<ValidatedNumber> outside_state(1u, ValidatedNumber(7));
        ARIADNE_TESTING_EXPECT_EQUAL(outside_state.size(), 1u);
        const auto outside = flow(outside_state);
        ARIADNE_TESTING_PROVE(!outside.bounded_domain().has_value());
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, outside(ValidatedNumber(2)));

        // Check the whole initial-state enclosure, not just its midpoint.
        const ValidatedNumber uncertain(Bounds<F>(5, 7, swp.precision()));
        const Vector<ValidatedNumber> crossing_state(1u, uncertain);
        ARIADNE_TESTING_EXPECT_EQUAL(crossing_state.size(), 1u);
        const auto crossing = flow(crossing_state);
        ARIADNE_TESTING_PROVE(!crossing.bounded_domain().has_value());
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, crossing(ValidatedNumber(2)));
        const ValidatedNumber contained(Bounds<F>(3, 5, swp.precision()));
        const Vector<ValidatedNumber> contained_state(1u, contained);
        ARIADNE_TESTING_EXPECT_EQUAL(contained_state.size(), 1u);
        const auto interval_trajectory = flow(contained_state);
        ARIADNE_TESTING_PROVE(interval_trajectory.bounded_domain().has_value());
        ARIADNE_TESTING_PROVE(*interval_trajectory.bounded_domain() == physical_box[1u]);
    };
    const Sweeper<FloatDP> dp_sweeper = TrivialSweeper<FloatDP>(dp);
    const Sweeper<FloatMP> mp_sweeper = TrivialSweeper<FloatMP>(MultiplePrecision(128u));
    check(dp_sweeper);
    check(mp_sweeper);
}

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_multifunction");
    // test_taylor_concept deliberately remains compile-time only.
    ARIADNE_TESTING_ADD_TEST(TestMultifunction, test_taylor_evaluate);
    ARIADNE_TESTING_ADD_TEST(TestMultifunction, test_double_precision_evaluate);
    ARIADNE_TESTING_ADD_TEST(TestMultifunction, test_function_set);
    ARIADNE_TESTING_ADD_TEST(TestMultifunction, test_checked_compact_snapshot);
    ARIADNE_TESTING_ADD_TEST(TestMultifunction, test_multiflow_representation);
    ARIADNE_TESTING_ADD_TEST(TestMultifunction, test_multiflow_dimensions);
    ARIADNE_TESTING_ADD_TEST(TestMultifunction, test_curried_domain_metadata);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
