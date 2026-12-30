#!/usr/bin/python3

from pyariadne_function import *


def section(title):
    print(f"\n== {title} ==")


def show(label, value):
    print(f"{label}: {value}")


def show_bernstein(label, enclosure, lower, upper, raw, precision):
    # Check independently derived endpoints rather than comparing algorithms.
    show(label, enclosure)
    if enclosure.lower().raw() != raw(exact(lower), precision) or enclosure.upper().raw() != raw(exact(upper), precision):
        raise RuntimeError(label)


def tutorial_bernstein_ranges(dp, sweeper):
    section("Certified Bernstein ranges")
    model_type = ValidatedTaylorModelDP
    scalar_type = ValidatedScalarMultivariateTaylorFunctionModelDP
    t0 = model_type.coordinate(2, 0, sweeper)
    t1 = model_type.coordinate(2, 1, sweeper)
    normalized = t0*t0 + t1*t1
    normalized.set_error(FloatDPError(FloatDP(exact(0.125), dp)))
    normalized_subbox = BoxDomainType([
        {exact(-0.5): exact(0.5)}, {exact(-0.5): exact(0.5)}
    ])

    # The true polynomial range is [0,2]; the uniform error is 1/8.
    # The control hull without subdivision is a valid but coarser enclosure.
    show("normalized.range()", normalized.range())
    for label, enclosure, lower, upper in (
        ("normalized.range(BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2)", normalized.range(BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2), -0.125, 2.125),
        ("normalized.range(subbox, BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2)", normalized.range(normalized_subbox, BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2), -0.125, 0.625),
        ("normalized.range(BoundingMethod.Bernstein)", normalized.range(BoundingMethod.Bernstein), -2.125, 2.125),
        ("normalized.range(BoundingMethod.Bernstein, 1)", normalized.range(BoundingMethod.Bernstein, 1), -1.125, 2.125),
        ("normalized.range(BoundingMethod.Bernstein, 2)", normalized.range(BoundingMethod.Bernstein, subdivision_depth=2), -0.125, 2.125),
        ("normalized.range(subbox, BoundingMethod.Bernstein)", normalized.range(normalized_subbox, BoundingMethod.Bernstein), -0.625, 0.625),
        ("normalized.range(subbox, BoundingMethod.Bernstein, 2)", normalized.range(subbox=normalized_subbox, method=BoundingMethod.Bernstein, subdivision_depth=2), -0.125, 0.625),
    ):
        show_bernstein(label, cast_singleton(enclosure), lower, upper, FloatDP, dp)

    # Physical coordinates are x0=4+2*t0 and x1=-2+t1.
    # The subbox maps to [-1/2,1/2]^2 without restricting the model.
    physical_domain = BoxDomainType([{2: 6}, {-3: -1}])
    physical_subbox = BoxDomainType([{3: 5}, {exact(-2.5): exact(-1.5)}])
    first = scalar_type(physical_domain, normalized)
    second_model = t1*t1
    second_model.set_error(FloatDPError(FloatDP(exact(0.25), dp)))
    second = scalar_type(physical_domain, second_model)
    vector = join(first, second)
    for label, enclosure, lower, upper in (
        ("scalar.range(BoundingMethod.Bernstein)", first.range(BoundingMethod.Bernstein), -2.125, 2.125),
        ("scalar.range(BoundingMethod.Bernstein, 2)", first.range(BoundingMethod.Bernstein, 2), -0.125, 2.125),
        ("scalar.range(subbox, BoundingMethod.Bernstein)", first.range(physical_subbox, BoundingMethod.Bernstein), -0.625, 0.625),
        ("scalar.range(subbox, BoundingMethod.Bernstein, 2)", first.range(physical_subbox, BoundingMethod.Bernstein, 2), -0.125, 0.625),
    ):
        show_bernstein(label, cast_singleton(enclosure), lower, upper, FloatDP, dp)

    # Vector bounds are componentwise, with independent uniform errors.
    vector_unsplit = vector.range(physical_subbox, BoundingMethod.Bernstein)
    vector_split = vector.range(physical_subbox, BoundingMethod.Bernstein, 2)
    for label, enclosure, lower, upper in (
        ("vector.range(subbox, BoundingMethod.Bernstein)[0]", vector_unsplit[0], -0.625, 0.625),
        ("vector.range(subbox, BoundingMethod.Bernstein)[1]", vector_unsplit[1], -0.5, 0.5),
        ("vector.range(subbox, BoundingMethod.Bernstein, 2)[0]", vector_split[0], -0.125, 0.625),
        ("vector.range(subbox, BoundingMethod.Bernstein, 2)[1]", vector_split[1], -0.25, 0.5),
    ):
        show_bernstein(label, cast_singleton(enclosure), lower, upper, FloatDP, dp)

    # Multiple precision: use the existing MP vector bridge. The returned
    # native MP box exposes each component as FloatMPBounds.
    mp_precision = MultiplePrecision(128)
    x0 = EffectiveScalarMultivariateFunction.coordinate(2, 0) - 4
    x1 = EffectiveScalarMultivariateFunction.coordinate(2, 1) + 2
    function = EffectiveVectorMultivariateFunction([x0*x0 + x1*x1, x1*x1])
    mp_model = ValidatedVectorMultivariateTaylorFunctionModelMP(physical_domain, function, mp_precision)
    mp_unsplit = mp_model.range(physical_subbox, BoundingMethod.Bernstein)
    mp_split = mp_model.range(physical_subbox, BoundingMethod.Bernstein, 2)
    for label, enclosure, lower, upper in (
        ("mp_vector.range(subbox, BoundingMethod.Bernstein)[0]", mp_unsplit.coordinate_bounds(0), -1.25, 1.25),
        ("mp_vector.range(subbox, BoundingMethod.Bernstein)[1]", mp_unsplit.coordinate_bounds(1), -0.25, 0.25),
        ("mp_vector.range(subbox, BoundingMethod.Bernstein, 2)[0]", mp_split.coordinate_bounds(0), 0.0, 1.25),
        ("mp_vector.range(subbox, BoundingMethod.Bernstein, 2)[1]", mp_split.coordinate_bounds(1), 0.0, 0.25),
    ):
        show_bernstein(label, enclosure, lower, upper, FloatMP, mp_precision)


def tutorial_certified_approximation(dp, sweeper):
    section("Certified approximation methods")
    model_type = ValidatedTaylorModelDP
    unit = model_type.coordinate(1, 0, sweeper)
    argument = (model_type.constant(1, FloatDPBounds(exact(0.25), dp), sweeper)
                + unit * model_type.constant(1, FloatDPBounds(exact(0.5), dp), sweeper))
    argument.set_error(FloatDPError(FloatDP(exact(0.125), dp)))
    point = FloatDPBoundsVector(1, FloatDPBounds(0, dp))
    input_bounds = FloatDPBounds(exact(0.125), exact(0.375), dp)
    for name, direct in (("tanh", tanh), ("sigmoid", sigmoid), ("softplus", softplus)):
        print(f"{name}:")
        expected = direct(input_bounds)
        taylor = approximate(name, argument, ApproximationMethod.Taylor, 4, certificate_depth=2)
        chebyshev = approximate(name, argument, ApproximationMethod.Chebyshev, 4, certificate_depth=2)
        show("Taylor approximation", taylor)
        show("Chebyshev approximation in Taylor representation", chebyshev)
        for result in (taylor, chebyshev):
            actual = evaluate(result, point)
            if not (actual.lower().raw() <= expected.lower().raw()
                    and actual.upper().raw() >= expected.upper().raw()):
                raise RuntimeError("Certified approximation did not enclose the reference interval")
        show("Taylor range", taylor.range(BoundingMethod.Taylor))
        show("Chebyshev range (Combined)", chebyshev.range(BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2))


def tutorial_physical_taylor_refinement():
    # Physical domains are exact DP boxes even when coefficients and
    # evaluations use MP. Precision-only factories use a trivial sweeper.
    physical_box = BoxDomainType([{2: 6}])
    for name, scalar_type, raw, bounds, error, bounds_vector, precision in (
        ("Raw DP", ValidatedScalarMultivariateTaylorFunctionModelDP,
         FloatDP, FloatDPBounds, FloatDPError, FloatDPBoundsVector, DoublePrecision()),
        ("Raw MP", ValidatedScalarMultivariateTaylorFunctionModelMP,
         FloatMP, FloatMPBounds, FloatMPError, FloatMPBoundsVector, MultiplePrecision(128)),
        ("Bounds DP", ValidatedScalarMultivariateBoundsTaylorFunctionModelDP,
         FloatDP, FloatDPBounds, FloatDPError, FloatDPBoundsVector, DoublePrecision()),
        ("Bounds MP", ValidatedScalarMultivariateBoundsTaylorFunctionModelMP,
         FloatMP, FloatMPBounds, FloatMPError, FloatMPBoundsVector, MultiplePrecision(128)),
    ):
        section(f"Physical refinement and snapshots: {name}")
        coordinate = scalar_type.coordinate(domain=physical_box, index=0, precision=precision)
        normalized = (coordinate - bounds(4, precision)) / bounds(2, precision)
        first_band = scalar_type(normalized)
        second_band = normalized + bounds(exact(1.5), precision)
        first_band.set_error(error(raw(1, precision)))
        second_band.set_error(error(raw(1, precision)))

        # At x=5, s=1/2; intersect [-1/2,3/2] and [1,3].
        # The result encloses all common functions, not necessarily a
        # subset of both inputs in general.
        point = bounds_vector(1, bounds(5, precision))
        combined = refinement(first_band, second_band)
        first_vector = join(first_band, -first_band)
        second_vector = join(second_band, -second_band)
        combined_vector = refinement(first_vector, second_vector)
        show_bernstein("scalar refinement at x=5", combined(point), 1, 1.5, raw, precision)
        combined_values = combined_vector(point)
        show_bernstein("vector refinement[0]", combined_values[0], 1, 1.5, raw, precision)
        show_bernstein("vector refinement[1]", combined_values[1], -1.5, -1, raw, precision)

        # The generic single-valued functions own snapshots of their
        # sources but expose dimensions, not the original physical box.
        scalar_snapshot = first_band.function()
        vector_snapshot = first_vector.function()
        # clobber discards the remainder; unlike simplify it does not
        # preserve the represented enclosure.
        first_band.clobber()
        first_vector.clobber()
        show_bernstein("scalar after clobber", first_band(point), 0.5, 0.5, raw, precision)
        show_bernstein("vector after clobber[0]", first_vector(point)[0], 0.5, 0.5, raw, precision)
        show_bernstein("scalar snapshot", scalar_snapshot(point), -0.5, 1.5, raw, precision)
        snapshot_values = vector_snapshot(point)
        show_bernstein("vector snapshot[0]", snapshot_values[0], -0.5, 1.5, raw, precision)
        show_bernstein("vector snapshot[1]", snapshot_values[1], -1.5, 0.5, raw, precision)


def tutorial_physical_interval_patches():
    physical_box = BoxDomainType([{2: 6}])
    for name, scalar_type, raw, bounds, interval, error, bounds_vector, precision in (
        ("Interval DP", ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         FloatDP, FloatDPBounds, FloatDPUpperInterval, FloatDPError,
         FloatDPBoundsVector, DoublePrecision()),
        ("Interval MP", ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         FloatMP, FloatMPBounds, FloatMPUpperInterval, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128)),
    ):
        section(f"Physical Interval patches: {name}")

        def native(lower, upper):
            return interval(bounds(exact(lower), exact(upper), precision))

        def check(label, actual, lower, upper):
            # cast_singleton is explicit and used only to inspect endpoints;
            # the evaluated multifunction image itself stays UpperInterval.
            if type(actual) is not interval:
                raise RuntimeError("Expected a native Interval result")
            enclosed = cast_singleton(actual)
            show_bernstein(label, enclosed, lower, upper, raw, precision)
            if raw is FloatMP and enclosed.lower().raw().precision().bits() != precision.bits():
                raise RuntimeError("Native MP precision was not retained")

        coordinate = scalar_type.coordinate(physical_box, 0, precision)
        sample = bounds_vector(1, bounds(5, precision))
        native_sample = [native(5, 5)]

        # At x=5, x+[2,3]+[-1/8,1/8] has image [55/8,65/8].
        uncertain = coordinate + native(2, 3)
        uncertain.set_error(error(raw(exact(0.125), precision)))
        vector_patch = join(uncertain, -uncertain)
        check("Bounds argument", uncertain(sample), 6.875, 8.125)
        check("Interval argument", uncertain.evaluate_native(native_sample), 6.875, 8.125)
        # Native vector containers are not registered upstream yet: the
        # Python result is a list of the original UpperInterval elements.
        values = vector_patch(sample)
        check("vector image[0]", values[0], 6.875, 8.125)
        check("vector image[1]", values[1], -8.125, -6.875)

        uncertain.clobber()
        check("after clobber", uncertain(sample), 7, 8)
        check("independent vector image", vector_patch(sample)[0], 6.875, 8.125)

        normalized = (coordinate - native(4, 4)) / native(2, 2)
        quadratic = normalized * normalized
        quadratic.set_error(error(raw(exact(0.125), precision)))
        physical_subbox = BoxDomainType([{3: 5}])
        check("Combined full range", quadratic.range(BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2), -0.125, 1.125)
        check("Combined subbox range",
              quadratic.range(physical_subbox, BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2), -0.125, 0.375)

        # The constant intersection is exact in this example. In general
        # refinement encloses all common total selections.
        first_constant = scalar_type.constant(physical_box, native(0, 4), precision)
        second_constant = scalar_type.constant(physical_box, native(2, 6), precision)
        refined = refinement(first_constant, second_constant)
        check("constant refinement", refined(sample), 2, 4)
        refined_vector = refinement(join(first_constant, -first_constant),
                                    join(second_constant, -second_constant))
        refined_values = refined_vector(sample)
        check("vector refinement[0]", refined_values[0], 2, 4)
        check("vector refinement[1]", refined_values[1], -4, -2)

        # Pointwise contact does not imply a common total selection.
        one = scalar_type.constant(physical_box, native(1, 1), precision)
        endpoint = bounds_vector(1, bounds(6, precision))
        check("pointwise contact at x=6 (first)", normalized(endpoint), 1, 1)
        check("pointwise contact at x=6 (second)", one(endpoint), 1, 1)
        if not inconsistent(normalized, one):
            raise RuntimeError("Expected incompatibility of total selections")


def tutorial_chebyshev_models():
    for label, model_type, scalar_type, raw, bounds, error, bounds_vector, precision in (
        ("Bounds DP", ValidatedBoundsChebyshevModelDP,
         ValidatedScalarMultivariateBoundsChebyshevFunctionModelDP,
         FloatDP, FloatDPBounds, FloatDPError, FloatDPBoundsVector, DoublePrecision()),
        ("Bounds MP", ValidatedBoundsChebyshevModelMP,
         ValidatedScalarMultivariateBoundsChebyshevFunctionModelMP,
         FloatMP, FloatMPBounds, FloatMPError, FloatMPBoundsVector, MultiplePrecision(128)),
        ("Interval DP", ValidatedIntervalChebyshevModelDP,
         ValidatedScalarMultivariateIntervalChebyshevFunctionModelDP,
         FloatDP, FloatDPBounds, FloatDPError, FloatDPBoundsVector, DoublePrecision()),
        ("Interval MP", ValidatedIntervalChebyshevModelMP,
         ValidatedScalarMultivariateIntervalChebyshevFunctionModelMP,
         FloatMP, FloatMPBounds, FloatMPError, FloatMPBoundsVector, MultiplePrecision(128)),
    ):
        section(f"Native Chebyshev models: {label}")

        # In the normalized variable t, t^2 = (T_0(t) + T_2(t))/2.
        t = model_type.coordinate(1, 0, precision)
        quadratic = sqr(t)
        show("T_0 coefficient", quadratic[MultiIndex([0])])
        show("T_2 coefficient", quadratic[MultiIndex([2])])
        normalized_point = bounds_vector(1, bounds(exact(0.5), precision))
        show_bernstein("normalized value", evaluate(quadratic, normalized_point), 0.25, 0.25, raw, precision)

        # On [2,6], t=(x-4)/2. Differentiate only the exact polynomial,
        # before introducing a uniform value remainder.
        domain = BoxDomainType([{2: 6}])
        subbox = BoxDomainType([{3: 5}])
        point = bounds_vector(1, bounds(5, precision))
        exact_patch = scalar_type(domain, quadratic)
        show_bernstein("physical derivative", checked_derivative(exact_patch, 0)(point), 0.5, 0.5, raw, precision)
        quadratic.set_error(error(raw(exact(0.125), precision)))
        patch = scalar_type(domain, quadratic)
        show_bernstein("physical value", patch(point), 0.125, 0.375, raw, precision)

        # Bernstein bounding does not replace the stored Chebyshev model.
        show("native range", patch.range())
        show_bernstein("Bernstein range", cast_singleton(patch.range(BoundingMethod.Bernstein, 1)),
                       -0.125, 1.125, raw, precision)
        show_bernstein("combined subbox range", cast_singleton(patch.range(subbox, BoundingPolicy([BoundingMethod.Chebyshev, BoundingMethod.Bernstein]), 1)),
                       -0.125, 0.375, raw, precision)

        # Restrict both outputs together; the physical point is unchanged.
        pair = join(patch, scalar_type(domain, t))
        _, upper = split(pair, 0)
        image = upper(point)
        show("upper child domain", upper.domain())
        show_bernstein("upper child first value", image[0], 0.125, 0.375, raw, precision)
        show_bernstein("upper child second value", image[1], 0.5, 0.5, raw, precision)


def tutorial_approximation_choices(dp):
    # The stored basis, scalar approximation method and input bounding
    # method are independent: use a native Chebyshev physical patch.
    scalar_type = ValidatedScalarMultivariateBoundsChebyshevFunctionModelDP
    domain = BoxDomainType([{2: 6}])
    x = scalar_type.coordinate(domain, 0, dp)
    t = (x - FloatDPBounds(4, dp)) / FloatDPBounds(2, dp)
    positive = sqr(sqr(t) - FloatDPBounds(exact(0.25), dp)) + FloatDPBounds(exact(0.125), dp)
    section("Independent approximation and input bounding choices")
    # The true input is positive, but the native range loses dependence.
    # Subdivide its Bernstein control hull before log.
    native = cast_singleton(positive.range())
    bernstein = cast_singleton(positive.range(BoundingMethod.Bernstein, 2))
    show("native input range", native)
    show("Bernstein input range", bernstein)
    if native.lower().raw() > FloatDP(0, dp) or bernstein.lower().raw() <= FloatDP(0, dp):
        raise RuntimeError("Expected Bernstein positivity certificate")
    logarithm = approximate("log", positive, ApproximationMethod.Taylor, 2,
                            certificate_depth=2, bounding_method=BoundingMethod.Bernstein,
                            subdivision_depth=2)
    point = FloatDPBoundsVector(1, FloatDPBounds(5, dp))

    def check(label, actual, expected):
        show(label, actual)
        if not (actual.lower().raw() <= expected.lower().raw()
                and actual.upper().raw() >= expected.upper().raw()):
            raise RuntimeError(label)

    check("log with certified positive input", logarithm(point),
          log(FloatDPBounds(exact(0.125), dp)))

    # On [3,4] the new chart has radius 1/2, but dt/dx is still 1/2.
    # A uniform value remainder does not certify its derivative.
    child = BoxDomainType([{3: 4}])
    inner = restriction(t, child)
    factor = checked_derivative(inner, 0)
    value = approximate("exp", inner, ApproximationMethod.Chebyshev, 4,
                        certificate_depth=4, bounding_method=BoundingMethod.Bernstein)
    outer_derivative = approximate("exp", inner, ApproximationMethod.Taylor, 6,
                                   certificate_depth=4, bounding_method=BoundingMethod.Bernstein)
    derivative_model = outer_derivative * factor
    child_point = FloatDPBoundsVector(1, FloatDPBounds(exact(3.5), dp))
    expected = exp(FloatDPBounds(exact(-0.25), dp))
    show_bernstein("physical inner derivative", factor(child_point), 0.5, 0.5, FloatDP, dp)
    check("independent value enclosure", value(child_point), expected)
    check("independent derivative enclosure", derivative_model(child_point),
          expected / FloatDPBounds(2, dp))
    if value.domain() != child or derivative_model.domain() != child:
        raise RuntimeError("Independent physical derivative domain mismatch")


def tutorial_configured_polynomial_models(dp):
    section("Configured polynomial model construction")
    configuration = PolynomialModelConfiguration(
        ApproximationMethod.Taylor, PolynomialBasis.Chebyshev,
        BoundingMethod.Bernstein, 2)
    factory = ConfiguredPolynomialModelFactoryBoundsDP(configuration, dp)
    domain = BoxDomainType([{2: 6}])
    x = factory.create_coordinate(domain, 0)
    t = (x - FloatDPBounds(4, dp)) / FloatDPBounds(2, dp)
    positive = sqr(sqr(t) - FloatDPBounds(exact(0.25), dp)) + FloatDPBounds(exact(0.125), dp)
    certified = cast_singleton(configured_range(positive, configuration))
    if certified.lower().raw() <= FloatDP(0, dp):
        raise RuntimeError("Configured range did not certify positivity")
    point = FloatDPBoundsVector(1, FloatDPBounds(5, dp))
    logarithm = approximate("log", positive, configuration, 2, certificate_depth=2)
    actual = logarithm(point)
    expected = log(FloatDPBounds(exact(0.125), dp))
    show("configured logarithm", actual)
    if actual.lower().raw() > expected.lower().raw() or actual.upper().raw() < expected.upper().raw():
        raise RuntimeError("Configured logarithm enclosure failed")
    # Change storage explicitly, without changing domain or precision.
    monomial = to_taylor_patch(t)
    restored = to_chebyshev_patch(monomial)
    show_bernstein("converted coordinate", restored(point), 0.5, 0.5, FloatDP, dp)
    # DoublePrecision is a fixed-precision tag; bits() belongs to MultiplePrecision.
    if restored.domain() != domain or type(restored.precision()) is not type(dp):
        raise RuntimeError("Basis conversion metadata mismatch")



def tutorial_bernstein_models(dp):
    section("Native Bernstein approximation and preset")
    model_type = ValidatedBoundsBernsteinModelDP
    x = model_type.coordinate(1, 0, dp)
    positive = x + FloatDPBounds(2, dp)
    point = FloatDPBoundsVector(1, FloatDPBounds(0, dp))
    expected = exp(FloatDPBounds(2, dp))

    bernstein_configuration = PolynomialModelConfiguration.bernstein()
    direct = approximate("exp", positive, bernstein_configuration, 4,
                         certificate_depth=2)
    direct_value = evaluate(direct, point)
    show("direct Bernstein approximation at x=0", direct_value)
    show("direct Bernstein degree", direct.degree())
    show("direct Bernstein controls", direct.number_of_controls())
    if (direct_value.lower().raw() > expected.lower().raw() or
            direct_value.upper().raw() < expected.upper().raw()):
        raise RuntimeError("Direct Bernstein approximation did not enclose exp(2)")

    # The approximation method and stored basis are independent choices.
    mixed_configuration = PolynomialModelConfiguration(
        ApproximationMethod.Chebyshev, PolynomialBasis.Bernstein,
        BoundingMethod.Bernstein)
    chebyshev_in_bernstein = approximate(
        "exp", positive, mixed_configuration, 4, certificate_depth=2)
    mixed_value = evaluate(chebyshev_in_bernstein, point)
    show("Chebyshev approximation stored in Bernstein basis", mixed_value)
    if (mixed_value.lower().raw() > expected.lower().raw() or
            mixed_value.upper().raw() < expected.upper().raw()):
        raise RuntimeError("Chebyshev-in-Bernstein approximation did not enclose exp(2)")


def tutorial_function():
    dp = DoublePrecision()

    section("Effective functions")

    x0 = EffectiveScalarMultivariateFunction.coordinate(2, 0)
    x1 = EffectiveScalarMultivariateFunction.coordinate(2, 1)
    f = sqrt(sqr(x0) + sqr(x1))
    g = EffectiveVectorMultivariateFunction([x0 + x1, x0 * x1])

    show("f", f)
    show("g", g)

    approximate_point = FloatDPApproximationVector([3, 4], dp)
    bounded_point = FloatDPBoundsVector([3, 4], dp)

    show("f(approximate_point)", f(approximate_point))
    show("f(bounded_point)", f(bounded_point))
    show("g(approximate_point)", g(approximate_point))
    show("g(bounded_point)", evaluate(g, bounded_point))

    show("derivative(f,0)", derivative(f, 0))

    identity2 = EffectiveVectorMultivariateFunction.identity(2)
    show("compose(f,identity2)", compose(f, identity2))
    show("join(f,g)", join(f, g))

    section("Taylor function models")

    domain = BoxDomainType([{-1: +1}, {-1: +1}])
    sweeper = ThresholdSweeperDP(dp, 1e-8)

    tx = ValidatedScalarMultivariateTaylorFunctionModelDP.coordinate(
        domain, 0, sweeper
    )
    ty = ValidatedScalarMultivariateTaylorFunctionModelDP.coordinate(
        domain, 1, sweeper
    )
    tidentity = ValidatedVectorMultivariateTaylorFunctionModelDP.identity(
        domain, sweeper
    )

    tf = 1 + 2*tx + 3*tx*ty + sqr(tx)
    tv = ValidatedVectorMultivariateTaylorFunctionModelDP([tx + ty, tx*ty])

    show("domain", tf.domain())
    show("codomain", tf.codomain())
    show("range", tf.range())
    show("tf", tf)
    show("tv", tv)

    show("derivative(tf,0)", derivative(tf, 0))
    show("antiderivative(tf,0)", antiderivative(tf, 0))

    subdomain = BoxDomainType([
        {exact(-0.5): exact(0.5)},
        {exact(-0.25): exact(0.25)},
    ])
    show("restriction(tf,subdomain)", restriction(tf, subdomain))

    outer_domain = tidentity.codomain()
    polynomial_function = sqr(x0) + x1
    outer_model = ValidatedScalarMultivariateTaylorFunctionModelDP(
        outer_domain, polynomial_function, sweeper
    )

    show(
        "compose(polynomial_function,tidentity)",
        compose(polynomial_function, tidentity),
    )
    show(
        "compose(outer_model,tidentity)",
        compose(outer_model, tidentity),
    )

    coarse = tx + FloatDPBounds(-1, 1, dp)
    show("inconsistent(tx,coarse)", inconsistent(tx, coarse))
    show("refines(tx,coarse)", refines(tx, coarse))
    show("refinement(tx,coarse)", refinement(tx, coarse))


    tutorial_bernstein_ranges(dp, sweeper)
    tutorial_certified_approximation(dp, sweeper)
    tutorial_approximation_choices(dp)
    tutorial_configured_polynomial_models(dp)
    tutorial_bernstein_models(dp)
    tutorial_physical_taylor_refinement()
    tutorial_physical_interval_patches()
    tutorial_chebyshev_models()


if __name__ == "__main__":
    tutorial_function()
