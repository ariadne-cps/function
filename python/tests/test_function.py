import builtins

from pyariadne_function import *


def test_function():
    dp = DoublePrecision()

    x = EffectiveScalarMultivariateFunction.coordinate(2, 0)
    y = EffectiveScalarMultivariateFunction.coordinate(2, 1)
    f = x + y
    point = FloatDPApproximationVector([1, 2], dp)

    f(point)
    derivative(f, 0)

    domain = BoxDomainType([{0: 1}, {-1: 1}])
    sweeper = ThresholdSweeperDP(dp, 1e-8)
    tx = ValidatedScalarMultivariateTaylorFunctionModelDP.coordinate(domain, 0, sweeper)
    tf = 1 + tx

    derivative(tf, 0)
    antiderivative(tf, 0)

    import pytest
    sample = FloatDPBoundsVector(2, FloatDPBounds(exact(0.5), dp))
    result = checked_derivative(tf, 0)(sample)
    assert result.lower().raw() <= FloatDP(1, dp)
    assert result.upper().raw() >= FloatDP(1, dp)
    gradient = checked_gradient(tf, sample)
    assert gradient[0].lower().raw() <= FloatDP(1, dp)
    assert gradient[0].upper().raw() >= FloatDP(1, dp)
    tf.set_error(FloatDPError(FloatDP(exact(0.125), dp)))
    with pytest.raises(ValueError):
        checked_gradient(tf, sample)
    assert polynomial_gradient(tf, sample)[0].lower().raw() <= FloatDP(1, dp)
    with pytest.raises(ValueError):
        checked_derivative(tf, 0)
    result = polynomial_derivative(tf, 0)(sample)
    assert result.lower().raw() <= FloatDP(1, dp)
    assert result.upper().raw() >= FloatDP(1, dp)



def test_taylor_remainder_policies():
    import builtins
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{3: 5}, {-1: 1}])
    outer_domain = ar.BoxDomainType([{2: 6}, {-4: 4}])
    subdomain = ar.BoxDomainType([{3: 4}, {-1: 0}])
    x = ar.EffectiveScalarMultivariateFunction.coordinate(2, 0)
    y = ar.EffectiveScalarMultivariateFunction.coordinate(2, 1)
    field = ar.EffectiveVectorMultivariateFunction([x - y, x + (x - 4) * (x - 4)])

    for precision, suffix in ((ar.DoublePrecision(), "DP"), (ar.MultiplePrecision(80), "MP")):
        prefix = "Float" + suffix
        raw = getattr(ar, prefix)
        bounds = getattr(ar, prefix + "Bounds")
        raw_vector = getattr(ar, prefix + "Vector")
        bounds_vector = getattr(ar, prefix + "BoundsVector")
        raw_matrix = getattr(ar, prefix + "Matrix")
        bounds_matrix = getattr(ar, prefix + "BoundsMatrix")
        remainder_type = getattr(ar, prefix + "AffineRemainder")
        ordinary_type = getattr(ar, "ValidatedVectorMultivariateTaylorFunctionModel" + suffix)
        symbolic_type = getattr(ar, "ValidatedVectorTaylorFunctionSymbolic" + suffix)
        properties = ar.ThresholdSweeperDP(precision, 0.0) if suffix == "DP" else precision
        policy = ar.SymbolicRemainderPolicy(32)
        polynomial = ordinary_type.identity(domain, properties)
        conventional = ar.make_taylor_function_with_remainder(polynomial, ar.IntervalRemainderPolicy())
        assert type(conventional) is ordinary_type
        zero = raw(ar.exact(0.0), precision)
        quarter = raw(ar.exact(0.25), precision)
        generator = raw_matrix(2, 1, precision)
        generator[0, 0] = quarter
        generator[1, 0] = quarter
        remainder = remainder_type(raw_vector(2, zero), generator, raw_vector(2, zero))
        inner = symbolic_type(polynomial, remainder, policy)
        assert inner.remainder_policy().max_generators == 32
        assert type(ar.make_taylor_function_with_remainder(polynomial, policy)) is symbolic_type

        # The Python boundary must not allow mutations of the native state.
        detached = inner.symbolic_remainder()
        detached.clear()
        assert inner.symbolic_remainder().number_of_generators() == 1
        point = bounds_vector(2, bounds(ar.exact(0.0), precision))
        point[0] = bounds(ar.exact(3.0), precision)
        difference = bounds_matrix([[1, -1]], precision)
        image = inner.linear_image(difference)(point)[0]
        assert image.lower().raw() == raw(ar.exact(3.0), precision)
        assert image.upper().raw() == raw(ar.exact(3.0), precision)
        boxed = inner.materialize()
        assert type(boxed) is ordinary_type
        assert boxed(point)[0].lower().raw() == raw(ar.exact(2.75), precision)
        assert boxed(point)[0].upper().raw() == raw(ar.exact(3.25), precision)

        # The physical derivative of the identity is exact, but materialized
        # uniform uncertainty is not a certificate for the derivative.
        import pytest
        exact_partial = ar.checked_derivative(polynomial, 0)(point)
        weak_partial = ar.polynomial_derivative(boxed, 0)(point)
        for partial in (exact_partial, weak_partial):
            assert partial[0].lower().raw() <= raw(1, precision)
            assert partial[0].upper().raw() >= raw(1, precision)
            assert partial[1].lower().raw() <= zero
            assert partial[1].upper().raw() >= zero
        for jacobian in (ar.checked_jacobian(polynomial, point), ar.polynomial_jacobian(boxed, point)):
            for i in builtins.range(2):
                for j in builtins.range(2):
                    expected = raw(int(i == j), precision)
                    assert jacobian[i, j].lower().raw() <= expected
                    assert jacobian[i, j].upper().raw() >= expected
        with pytest.raises(ValueError):
            ar.checked_jacobian(boxed, point)
        with pytest.raises(ValueError):
            ar.checked_derivative(boxed, 0)
        with pytest.raises(ValueError):
            ar.polynomial_derivative(boxed, 2)

        outer = ordinary_type(outer_domain, field, properties)
        result = ar.compose(outer, inner)
        value = result(point)
        assert value[0].lower().raw() == raw(ar.exact(3.0), precision)
        assert value[0].upper().raw() == raw(ar.exact(3.0), precision)
        assert value[1].lower().raw() <= raw(ar.exact(3.8125), precision)
        assert value[1].upper().raw() >= raw(ar.exact(4.3125), precision)
        assert result.range().dimension() == 2
        outer_symbolic = symbolic_type.from_taylor_function(outer, policy)
        assert ar.compose(outer_symbolic, inner)(point)[0].lower().raw() == raw(ar.exact(3.0), precision)
        assert ar.restriction(inner, subdomain)(point)[0].lower().raw() == raw(ar.exact(2.75), precision)
        left, right = ar.split(inner, 0)
        assert left.argument_size() == right.argument_size() == 2
        fixed = ar.partial_evaluate(inner, 0, point[0])
        assert fixed.argument_size() == 1
        assert (inner + inner)(point)[0].upper().raw() == raw(ar.exact(6.5), precision)
        # Embedding changes only the argument domain; joining adds outputs.
        suffix_domain = ar.BoxDomainType([{-1: 1}])
        embedded = ar.embed(inner, suffix_domain)
        assert embedded.argument_size() == 3
        assert embedded.symbolic_remainder().number_of_generators() == 1
        joined = ar.join(inner, polynomial)
        assert joined.result_size() == 4
        assert joined.symbolic_remainder().number_of_generators() == 1
        # Both mixed scalar/vector orderings retain the original correlation.
        scalar_component = polynomial[0]
        for mixed, indices in ((ar.join(inner, scalar_component), (0, 1, 2)),
                               (ar.join(scalar_component, inner), (1, 2, 0))):
            i, j, k = indices
            assert type(mixed) is symbolic_type
            assert mixed.domain() == domain
            assert mixed.result_size() == 3
            assert mixed.symbolic_remainder().number_of_generators() == 1
            mixed_values = mixed(point)
            for actual, expected in ((mixed_values[i], inner(point)[0]),
                                     (mixed_values[j], inner(point)[1]),
                                     (mixed_values[k], scalar_component(point))):
                assert actual.lower().raw() == expected.lower().raw()
                assert actual.upper().raw() == expected.upper().raw()
            row = bounds_matrix(1, 3, precision)
            row[0, i] = bounds(1, precision)
            row[0, j] = bounds(-1, precision)
            row[0, k] = bounds(0, precision)
            cancellation = mixed.linear_image(row)(point)[0]
            assert cancellation.lower().raw() == cancellation.upper().raw() == raw(3, precision)
        independent = ar.join(inner, inner)
        assert independent.symbolic_remainder().number_of_generators() == 2
        assert inner.expose_remainder().argument_size() == 3
        assert ar.expose_remainder(inner, 0).argument_size() == 2
        exposed = ar.expose_remainder(inner, 1)
        assert exposed.argument_size() == 3
        assert exposed.symbolic_remainder().number_of_generators() == 0
        assert ar.expose_remainder(boxed).argument_size() == 4
        assert ar.expose_remainder(boxed, 1).argument_size() == 3
        terms = [ar.MultiIndex([1, 0])]
        assert ar.discard_terms(inner, terms).symbolic_remainder().number_of_generators() == 2
        assert ar.expose_remainder(ar.discard_terms(polynomial, terms)).argument_size() == 3
        outer_identity = ordinary_type.identity(outer_domain, properties)
        transformed = ar.compose_linear_image(difference, outer_identity, inner)
        assert transformed.result_size() == 1
        assert transformed(point)[0].lower().raw() == raw(ar.exact(3.0), precision)
        assert transformed(point)[0].upper().raw() == raw(ar.exact(3.0), precision)
        inner.reduce_remainder(0)
        assert inner.remainder_policy().max_generators == 0
        assert inner.symbolic_remainder().number_of_generators() == 0
        boxed_image = inner.linear_image(difference)(point)[0]
        assert boxed_image.lower().raw() == raw(ar.exact(2.5), precision)
        assert boxed_image.upper().raw() == raw(ar.exact(3.5), precision)


def test_symbolic_native_sweeper_factories():
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{3: 5}, {-1: 1}])
    for symbolic_type, ordinary_type, raw, bounds, bounds_vector, sweeper_type, precision in (
        (ar.ValidatedVectorTaylorFunctionSymbolicDP, ar.ValidatedVectorMultivariateTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPBoundsVector, ar.SweeperDP, ar.DoublePrecision()),
        (ar.ValidatedVectorTaylorFunctionSymbolicMP, ar.ValidatedVectorMultivariateTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPBoundsVector, ar.SweeperMP, ar.MultiplePrecision(128)),
    ):
        policy = ar.SymbolicRemainderPolicy(8)
        point = bounds_vector(2, bounds(0, precision))
        point[0] = bounds(4, precision)
        point[1] = bounds(ar.exact(0.5), precision)
        values = bounds_vector(2, bounds(2, precision))
        values[1] = bounds(-3, precision)
        epsilon = bounds(ar.exact(0.125), precision)
        if raw is ar.FloatMP:
            epsilon = epsilon + bounds(ar.exact(2.0 ** -80), precision)
        threshold = ar.ThresholdSweeper[raw](precision, epsilon.upper().raw())
        graded = ar.GradedSweeper[raw](precision, 1)
        for kwargs in (dict(precision=precision), dict(sweeper=threshold), dict(sweeper=graded)):
            identity = symbolic_type.identity(domain=domain, policy=policy, **kwargs)
            constant = symbolic_type.constant(domain=domain, values=values, policy=policy, **kwargs)
            for patch, expected in ((identity, point), (constant, values)):
                assert patch.domain() == domain
                assert patch.result_size() == 2
                assert patch.remainder_policy().max_generators == 8
                polynomial = patch.polynomial_part()
                materialized = patch.materialize()
                for candidate in (patch, polynomial, materialized):
                    assert isinstance(candidate.properties(), sweeper_type)
                    assert type(candidate.precision()) is type(precision)
                    if raw is ar.FloatMP:
                        assert candidate.precision().bits() == 128
                    if kwargs.get("sweeper") is threshold:
                        assert candidate.properties().absolute_sweep_threshold() == epsilon.upper().raw()
                    if kwargs.get("sweeper") is graded:
                        assert candidate.properties().hard_degree_cap() == 1
                    actual = candidate(point)
                    for i in builtins.range(2):
                        assert actual[i].lower().raw() == expected[i].lower().raw()
                        assert actual[i].upper().raw() == expected[i].upper().raw()
                assert type(polynomial) is type(materialized) is ordinary_type
            component = identity.polynomial_part()[0]
            squared = component * component
            if kwargs.get("sweeper") is graded:
                assert squared.degree() <= 1
            else:
                assert squared.degree() == 2
            actual = squared(point)
            assert actual.lower().raw() <= raw(16, precision) <= actual.upper().raw()
        if raw is ar.FloatMP:
            assert threshold.sweep_threshold() > raw(ar.exact(0.125), precision)


# Shared mathematical scenarios for the public Python model API. Keep the
# independent analytic endpoints rather than comparing one implementation
# against another, and use dyadic inputs to avoid decimal rounding assumptions.
def _assert_model_bounds(value, lower, upper, raw, precision):
    assert value.lower().raw() == raw(exact(lower), precision)
    assert value.upper().raw() == raw(exact(upper), precision)


def test_normalized_validated_polynomial_contract():
    dp = DoublePrecision()
    swp = ThresholdSweeperDP(dp, 1e-8)
    model_type = ValidatedTaylorModelDP
    x = model_type.coordinate(2, 0, swp)
    y = model_type.coordinate(2, 1, swp)
    model = x * x + x * y + model_type.constant(2, FloatDPBounds(exact(2.0), dp), swp)
    model.set_error(FloatDPError(FloatDP(exact(0.125), dp)))
    point = FloatDPBoundsVector(2, FloatDPBounds(exact(0.5), dp))
    point[1] = FloatDPBounds(exact(-0.25), dp)
    assert model.argument_size() == 2
    assert model[MultiIndex([2, 0])] == FloatDP(exact(1.0), dp)
    _assert_model_bounds(evaluate(model, point), 2.0, 2.25, FloatDP, dp)
    copied = model_type(model)
    copied[MultiIndex([0, 0])] = FloatDP(exact(4.0), dp)
    copied.sweep()
    _assert_model_bounds(evaluate(copied, point), 4.0, 4.25, FloatDP, dp)
    _assert_model_bounds(evaluate(model, point), 2.0, 2.25, FloatDP, dp)


def test_normalized_approximate_polynomial_contract():
    dp = DoublePrecision()
    swp = ThresholdSweeperDP(dp, 1e-8)
    model_type = ApproximateTaylorModelDP
    x = model_type.coordinate(2, 0, swp)
    y = model_type.coordinate(2, 1, swp)
    model = x * x + y + model_type.constant(2, FloatDPApproximation(exact(2.0), dp), swp)
    assert model.argument_size() == 2
    assert model.value().raw() == FloatDP(exact(2.0), dp)
    assert model[MultiIndex([2, 0])].raw() == FloatDP(exact(1.0), dp)
    assert model[MultiIndex([0, 1])].raw() == FloatDP(exact(1.0), dp)
    copied = model_type(model)
    copied[MultiIndex([0, 0])] = FloatDPApproximation(exact(4.0), dp)
    copied.sweep()
    assert copied.value().raw() == FloatDP(exact(4.0), dp)
    assert model.value().raw() == FloatDP(exact(2.0), dp)


def test_scalar_physical_polynomial_contract():
    dp = DoublePrecision()
    swp = ThresholdSweeperDP(dp, 1e-8)
    domain = BoxDomainType([{2: 6}, {-1: 1}])
    subdomain = BoxDomainType([{3: 5}, {exact(-0.5): exact(0.5)}])
    model_type = ValidatedScalarMultivariateTaylorFunctionModelDP
    x = model_type.coordinate(domain, 0, swp)
    y = model_type.coordinate(domain, 1, swp)
    model = x * y + 2
    point = FloatDPBoundsVector(2, FloatDPBounds(exact(5.0), dp))
    point[1] = FloatDPBounds(exact(-0.5), dp)
    assert model.argument_size() == 2
    assert model.domain().dimension() == 2
    _assert_model_bounds(model(point), -0.5, -0.5, FloatDP, dp)
    _assert_model_bounds(derivative(model, 0)(point), -0.5, -0.5, FloatDP, dp)
    _assert_model_bounds(derivative(model, 1)(point), 5.0, 5.0, FloatDP, dp)
    _assert_model_bounds(restriction(model, subdomain)(point), -0.5, -0.5, FloatDP, dp)
    model.set_error(FloatDPError(FloatDP(exact(0.125), dp)))
    erased = ValidatedScalarMultivariateFunctionModelDP(model)
    generic = model.function()
    polynomial = model.polynomial()
    model.set_error(FloatDPError(FloatDP(exact(0.25), dp)))
    _assert_model_bounds(model(point), -0.75, -0.25, FloatDP, dp)
    for result in (erased(point), generic(point), polynomial(point)):
        _assert_model_bounds(result, -0.625, -0.375, FloatDP, dp)


def test_vector_physical_polynomial_contract():
    dp = DoublePrecision()
    swp = ThresholdSweeperDP(dp, 1e-8)
    domain = BoxDomainType([{2: 6}, {-1: 1}])
    scalar_type = ValidatedScalarMultivariateTaylorFunctionModelDP
    x = scalar_type.coordinate(domain, 0, swp)
    y = scalar_type.coordinate(domain, 1, swp)
    first = x * x + y
    second = x * y
    point = FloatDPBoundsVector(2, FloatDPBounds(exact(5.0), dp))
    point[1] = FloatDPBounds(exact(-0.5), dp)
    exact_model = join(first, second)
    jacobian = exact_model.jacobian(point)
    for row, col, expected in ((0, 0, 10.0), (0, 1, 1.0),
                                (1, 0, -0.5), (1, 1, 5.0)):
        _assert_model_bounds(jacobian[row, col], expected, expected, FloatDP, dp)
    first.set_error(FloatDPError(FloatDP(exact(0.125), dp)))
    second.set_error(FloatDPError(FloatDP(exact(0.25), dp)))
    model = join(first, second)
    assert model.argument_size() == 2
    assert model.result_size() == 2
    assert model.range().dimension() == 2
    erased = ValidatedVectorMultivariateFunctionModelDP(model)
    generic = model.function()
    for result in (model(point), erased(point), generic(point)):
        _assert_model_bounds(result[0], 24.375, 24.625, FloatDP, dp)
        _assert_model_bounds(result[1], -2.75, -2.25, FloatDP, dp)
    _assert_model_bounds(model[1](point), -2.75, -2.25, FloatDP, dp)


def test_vector_mp_polynomial_bridge_contract():
    precision = MultiplePrecision(128)
    model_type = ValidatedVectorMultivariateTaylorFunctionModelMP
    domain = BoxDomainType([{2: 6}, {-1: 1}])
    identity = model_type.identity(domain, precision)
    x = EffectiveScalarMultivariateFunction.coordinate(2, 0)
    y = EffectiveScalarMultivariateFunction.coordinate(2, 1)
    function = EffectiveVectorMultivariateFunction([x + y, x - y])
    model = model_type(domain, function, precision)
    point = FloatMPBoundsVector(2, FloatMPBounds(exact(5.0), precision))
    point[1] = FloatMPBounds(exact(-0.5), precision)
    assert model.argument_size() == model.result_size() == 2
    assert model.range().dimension() == 2
    result = compose(model, identity)(point)
    _assert_model_bounds(result[0], 4.5, 4.5, FloatMP, precision)
    _assert_model_bounds(result[1], 5.5, 5.5, FloatMP, precision)
    doubled = (model + model)(point)
    _assert_model_bounds(doubled[0], 9.0, 9.0, FloatMP, precision)
    _assert_model_bounds(doubled[1], 11.0, 11.0, FloatMP, precision)


def test_bernstein_normalized_range_overloads():
    import pytest

    dp = DoublePrecision()
    swp = ThresholdSweeperDP(dp, 1e-8)
    model_type = ValidatedTaylorModelDP
    x = model_type.coordinate(2, 0, swp)
    y = model_type.coordinate(2, 1, swp)
    model = x * x + y * y
    model.set_error(FloatDPError(FloatDP(exact(0.125), dp)))
    subbox = BoxDomainType([{exact(-0.5): exact(0.5)}, {exact(-0.5): exact(0.5)}])
    before = cast_singleton(model.range())
    for enclosure, lower, upper in (
        (model.range(BoundingMethod.Bernstein), -2.125, 2.125),
        (model.range(BoundingMethod.Bernstein, subdivision_depth=0), -2.125, 2.125),
        (model.range(BoundingMethod.Bernstein, 1), -1.125, 2.125),
        (model.range(BoundingMethod.Bernstein, 2), -0.125, 2.125),
        (model.range(subbox=subbox, method=BoundingMethod.Bernstein), -0.625, 0.625),
        (model.range(subbox, BoundingMethod.Bernstein, 0), -0.625, 0.625),
        (model.range(subbox=subbox, method=BoundingMethod.Bernstein, subdivision_depth=2), -0.125, 0.625),
    ):
        _assert_model_bounds(cast_singleton(enclosure), lower, upper, FloatDP, dp)
    after = cast_singleton(model.range())
    assert after.lower().raw() == before.lower().raw()
    assert after.upper().raw() == before.upper().raw()
    assert model.error().raw() == FloatDP(exact(0.125), dp)
    assert not hasattr(ApproximateTaylorModelDP, "bernstein_range")
    assert not hasattr(model, "bernstein_range")
    native = cast_singleton(model.range(BoundingMethod.Taylor))
    assert native.lower().raw() == before.lower().raw()
    assert native.upper().raw() == before.upper().raw()
    with pytest.raises(TypeError):
        ApproximateTaylorModelDP.coordinate(2, 0, swp).range(BoundingMethod.Bernstein)
    # A representative composed certificate, without duplicating C++ matrices.
    policy = BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein])
    assert policy.methods() == [BoundingMethod.Taylor, BoundingMethod.Bernstein]
    _assert_model_bounds(cast_singleton(model.range(policy=policy, subdivision_depth=2)), -0.125, 2.125, FloatDP, dp)
    _assert_model_bounds(cast_singleton(model.range(subbox, policy, 2)), -0.125, 0.625, FloatDP, dp)
    with pytest.raises(ValueError):
        BoundingPolicy([])
    # Each explicitly named mathematical method reaches the C++ dispatcher.
    for method in (BoundingMethod.Taylor, BoundingMethod.Chebyshev):
        _assert_model_bounds(cast_singleton(model.range(method)), -0.125, 2.125, FloatDP, dp)
    _assert_model_bounds(cast_singleton(model.range(policy=BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), subdivision_depth=2)), -0.125, 2.125, FloatDP, dp)
    _assert_model_bounds(cast_singleton(model.range(subbox, BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2)), -0.125, 0.625, FloatDP, dp)
    with pytest.raises(ValueError):
        model.range(BoundingMethod.Taylor, 1)
    with pytest.raises(RuntimeError):
        model.range(BoxDomainType([{-1: 1}]), BoundingMethod.Bernstein, 1)
    with pytest.raises(RuntimeError):
        model.range(BoxDomainType([{-1: 1}, {-1: 2}]), BoundingMethod.Bernstein)


def test_bernstein_physical_range_overloads():
    import pytest

    dp = DoublePrecision()
    swp = ThresholdSweeperDP(dp, 1e-8)
    domain = BoxDomainType([{2: 6}, {-3: -1}])
    subbox = BoxDomainType([{3: 5}, {exact(-2.5): exact(-1.5)}])
    model_type = ValidatedTaylorModelDP
    scalar_type = ValidatedScalarMultivariateTaylorFunctionModelDP
    x = model_type.coordinate(2, 0, swp)
    y = model_type.coordinate(2, 1, swp)
    first = scalar_type(domain, x * x + y * y)
    second = scalar_type(domain, y * y)
    first.set_error(FloatDPError(FloatDP(exact(0.125), dp)))
    second.set_error(FloatDPError(FloatDP(exact(0.25), dp)))
    vector = join(first, second)
    for enclosure, lower, upper in (
        (first.range(BoundingMethod.Bernstein), -2.125, 2.125),
        (first.range(BoundingMethod.Bernstein, subdivision_depth=2), -0.125, 2.125),
        (first.range(subbox=subbox, method=BoundingMethod.Bernstein), -0.625, 0.625),
        (first.range(subbox, BoundingMethod.Bernstein, 2), -0.125, 0.625),
    ):
        _assert_model_bounds(cast_singleton(enclosure), lower, upper, FloatDP, dp)
    for enclosure, first_bounds, second_bounds in (
        (vector.range(BoundingMethod.Bernstein), (-2.125, 2.125), (-1.25, 1.25)),
        (vector.range(BoundingMethod.Bernstein, 2), (-0.125, 2.125), (-0.25, 1.25)),
        (vector.range(subbox, BoundingMethod.Bernstein), (-0.625, 0.625), (-0.5, 0.5)),
        (vector.range(subbox=subbox, method=BoundingMethod.Bernstein, subdivision_depth=2), (-0.125, 0.625), (-0.25, 0.5)),
    ):
        assert enclosure.dimension() == 2
        _assert_model_bounds(cast_singleton(enclosure[0]), *first_bounds, FloatDP, dp)
        _assert_model_bounds(cast_singleton(enclosure[1]), *second_bounds, FloatDP, dp)
    for scalar_model in (first, ValidatedScalarMultivariateFunctionModelDP(first)):
        _assert_model_bounds(cast_singleton(scalar_model.range(subbox, BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2)), -0.125, 0.625, FloatDP, dp)
    for vector_model in (vector, ValidatedVectorMultivariateFunctionModelDP(vector)):
        enclosure = vector_model.range(subbox, BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2)
        _assert_model_bounds(cast_singleton(enclosure[0]), -0.125, 0.625, FloatDP, dp)
        _assert_model_bounds(cast_singleton(enclosure[1]), -0.25, 0.5, FloatDP, dp)
    assert first.error().raw() == FloatDP(exact(0.125), dp)
    with pytest.raises(RuntimeError):
        first.range(BoxDomainType([{1: 5}, {-3: -1}]), BoundingMethod.Bernstein, 1)
    with pytest.raises(RuntimeError):
        vector.range(BoxDomainType([{2: 6}]), BoundingMethod.Bernstein, 1)


def test_polymorphic_bernstein_range():
    import pytest

    dp = DoublePrecision()
    domain = BoxDomainType([{2: 6}, {-3: -1}])
    subbox = BoxDomainType([{3: 5}, {exact(-2.5): exact(-1.5)}])
    factory = ValidatedFunctionPatchFactory(ThresholdSweeperDP(dp, 1e-8))
    x = (ValidatedScalarMultivariateFunction.coordinate(2, 0) - 4) / 2
    y = ValidatedScalarMultivariateFunction.coordinate(2, 1) + 2
    scalar = factory.create(domain, x * x + y * y)
    vector = factory.create(domain, ValidatedVectorMultivariateFunction([x * x + y * y, y * y]))
    for enclosure, lo, hi in (
        (scalar.range(BoundingMethod.Bernstein), -2.0, 2.0),
        (scalar.range(subbox=subbox, method=BoundingMethod.Bernstein), -0.5, 0.5),
        (scalar.range(BoundingMethod.Bernstein, subdivision_depth=2), 0.0, 2.0),
        (scalar.range(subbox, BoundingMethod.Bernstein, 2), 0.0, 0.5),
    ):
        _assert_model_bounds(cast_singleton(enclosure), lo, hi, FloatDP, dp)
    for enclosure, first, second in (
        (vector.range(BoundingMethod.Bernstein), (-2.0, 2.0), (-1.0, 1.0)),
        (vector.range(subbox, BoundingMethod.Bernstein), (-0.5, 0.5), (-0.25, 0.25)),
        (vector.range(BoundingMethod.Bernstein, 2), (0.0, 2.0), (0.0, 1.0)),
        (vector.range(subbox=subbox, method=BoundingMethod.Bernstein, subdivision_depth=2), (0.0, 0.5), (0.0, 0.25)),
    ):
        assert enclosure.dimension() == 2
        _assert_model_bounds(cast_singleton(enclosure[0]), *first, FloatDP, dp)
        _assert_model_bounds(cast_singleton(enclosure[1]), *second, FloatDP, dp)
    with pytest.raises(RuntimeError):
        vector.range(BoxDomainType([{2: 6}]), BoundingMethod.Bernstein, 1)


def test_erased_patch_factory_native_sweeper():
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{-1: 1}])
    x = ar.ValidatedScalarMultivariateFunction.coordinate(1, 0)
    vector_function = ar.ValidatedVectorMultivariateFunction([x, x*x])
    for raw, bounds, bounds_vector, precision in (
        (ar.FloatDP, ar.FloatDPBounds, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.FloatMP, ar.FloatMPBounds, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        full = ar.ValidatedFunctionPatchFactory(ar.GradedSweeper[raw](precision, 4))
        graded = ar.ValidatedFunctionPatchFactory(ar.GradedSweeper[raw](precision, 1))
        value = bounds(ar.exact(0.5), precision)
        if raw is ar.FloatMP:
            value = value + bounds(ar.exact(2.0 ** -80), precision)
        point = bounds_vector(1, value)
        reference = ar.sqr(value)
        zero_point = bounds_vector(1, bounds(0, precision))
        for factory in (full, graded):
            scalar = factory.create(domain, x)
            square = factory.create(domain, x*x)
            vector = factory.create(domain, vector_function)
            constant = factory.create_constant(domain, ar.ValidatedNumber(2))
            for patch in (scalar, square, vector, constant):
                assert patch.domain() == domain
            for actual in (scalar(point), vector(point)[0]):
                assert type(actual) is bounds
                assert actual.lower().raw() == value.lower().raw()
                assert actual.upper().raw() == value.upper().raw()
                if raw is ar.FloatMP:
                    assert actual.precision().bits() == 128
                    assert actual.lower().raw() > raw(ar.exact(0.5), precision)
            for actual in (square(point), vector(point)[1]):
                assert actual.lower().raw() <= reference.lower().raw()
                assert actual.upper().raw() >= reference.upper().raw()
            actual = constant(point)
            assert actual.lower().raw() == actual.upper().raw() == raw(2, precision)
            at_zero = square(zero_point)
            assert at_zero.lower().raw() <= raw(0, precision) <= at_zero.upper().raw()
            if factory is graded:
                assert at_zero.lower().raw() < at_zero.upper().raw()
            else:
                assert at_zero.lower().raw() == at_zero.upper().raw() == raw(0, precision)


def test_bernstein_mp_vector_bridge():
    precision = MultiplePrecision(128)
    domain = BoxDomainType([{2: 6}, {-3: -1}])
    subbox = BoxDomainType([{3: 5}, {exact(-2.5): exact(-1.5)}])
    x = EffectiveScalarMultivariateFunction.coordinate(2, 0) - 4
    y = EffectiveScalarMultivariateFunction.coordinate(2, 1) + 2
    function = EffectiveVectorMultivariateFunction([x * x + y * y, y * y])
    model = ValidatedVectorMultivariateTaylorFunctionModelMP(domain, function, precision)
    for enclosure, first_bounds, second_bounds in (
        (model.range(BoundingMethod.Bernstein), (-5.0, 5.0), (-1.0, 1.0)),
        (model.range(BoundingMethod.Bernstein, subdivision_depth=2), (0.0, 5.0), (0.0, 1.0)),
        (model.range(subbox=subbox, method=BoundingMethod.Bernstein), (-1.25, 1.25), (-0.25, 0.25)),
        (model.range(subbox, BoundingMethod.Bernstein, 2), (0.0, 1.25), (0.0, 0.25)),
    ):
        assert enclosure.dimension() == 2
        for index, expected in enumerate((first_bounds, second_bounds)):
            bounds = enclosure.coordinate_bounds(index)
            assert isinstance(bounds, FloatMPBounds)
            _assert_model_bounds(bounds, *expected, FloatMP, precision)


def test_certified_approximation_dispatch():
    import pytest

    dp = DoublePrecision()
    swp = ThresholdSweeperDP(dp, 1e-8)
    model_type = ValidatedTaylorModelDP
    _check_certified_approximation_dispatch(
        model_type, FloatDP, FloatDPBounds, FloatDPError,
        FloatDPBoundsVector, dp, control=swp, all_operators=True)

    # Python-specific call forms, overload rejection and exception translation.
    unit = model_type.coordinate(1, 0, swp)
    centre = model_type.constant(1, FloatDPBounds(exact(0.25), dp), swp)
    point = FloatDPBoundsVector(1, FloatDPBounds(0, dp))
    method = ApproximationMethod.Taylor
    singleton = approximate("sqr", centre, method, 0)
    _assert_model_bounds(evaluate(singleton, point), 0.0625, 0.0625, FloatDP, dp)
    with pytest.raises(RuntimeError):
        approximate("rec", unit, method, 4)
    for operands in ((unit,), (unit, -unit), (unit, 2)):
        with pytest.raises(ValueError):
            approximate("unsupported", *operands, method, 4)
    with pytest.raises(TypeError):
        approximate("tanh", ApproximateTaylorModelDP.coordinate(1, 0, swp),
                    ApproximationMethod.Chebyshev, 4)


def _check_certified_approximation_dispatch(model_type, raw, bounds, error, bounds_vector, precision, interval_type=None,
                                            domain=None, control=None, all_operators=False):
    # Each registered model must resolve all three Python overloads and
    # preserve the result type, physical domain and actual MP precision.
    # The numerical operator/method/domain matrix belongs to C++.
    def constant(value):
        coefficient = bounds(exact(value), precision)
        if domain is not None and interval_type is not None:
            coefficient = interval_type(coefficient)
        return model_type.constant(1 if domain is None else domain, coefficient,
                                   precision if control is None else control)

    if domain is None:
        unit = model_type.coordinate(1, 0, precision if control is None else control)
    else:
        unit = (model_type.coordinate(domain, 0, control) - constant(4)) * constant(0.5)

    argument = constant(0.25) + unit * constant(0.5)
    argument.set_error(error(raw(exact(0.125), precision)))
    positive = argument + constant(1)
    point = bounds_vector(1, bounds(0 if domain is None else 4, precision))
    expected = bounds(exact(0.125), exact(0.375), precision)
    positive_expected = bounds(exact(1.125), exact(1.375), precision)

    def check(result, reference, sample=point):
        assert isinstance(result, model_type)
        assert result.argument_size() == 1
        if domain is not None:
            assert result.domain() == domain
        actual = evaluate(result, sample)
        if interval_type is not None:
            assert isinstance(actual, interval_type)
            actual = cast_singleton(actual)
        assert isinstance(actual, bounds)
        assert actual.lower().raw() <= reference.lower().raw()
        assert actual.upper().raw() >= reference.upper().raw()
        if raw is FloatMP:
            assert actual.lower().raw().precision().bits() == precision.bits()
            assert actual.upper().raw().precision().bits() == precision.bits()

    method = ApproximationMethod.Taylor
    check(approximate("sqr", argument, method, 2, certificate_depth=0), sqr(expected))
    check(approximate("div", argument, positive, method, 2, certificate_depth=0),
          expected * rec(positive_expected))
    check(approximate("pow", positive, -2, method, 2, certificate_depth=0),
          rec(sqr(positive_expected)))
    if all_operators:
        # The operator-name dispatchers are shared templates. Check every
        # remaining registered name once, including the other method enum.
        method = ApproximationMethod.Chebyshev
        for name, direct in (("tanh", tanh), ("sigmoid", sigmoid), ("softplus", softplus),
                             ("atan", atan), ("exp", exp), ("sin", sin), ("cos", cos),
                             ("asin", asin), ("acos", acos), ("tan", tan), ("abs", abs)):
            reference = expected if name == "abs" else direct(expected)
            check(approximate(name, argument, method, 2, certificate_depth=1 if name == "exp" else 0),
                  reference)
        for name, direct in (("rec", rec), ("log", log), ("sqrt", sqrt)):
            check(approximate(name, positive, method, 2, certificate_depth=0), direct(positive_expected))
        check(approximate("min", argument, -argument, method, 2, certificate_depth=0), -expected)
        check(approximate("max", argument, -argument, method, 2, certificate_depth=0), expected)
        endpoint = bounds_vector(1, bounds(-1 if domain is None else 2, precision))
        check(approximate("root", unit, 3, method, 2, certificate_depth=0), bounds(-1, precision), endpoint)
    check(argument, expected)
    assert argument.error().raw() == raw(exact(0.125), precision)


def test_certified_approximation_dispatch_mp():
    _check_certified_approximation_dispatch(
        ValidatedTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
        FloatMPBoundsVector, MultiplePrecision(128))


def test_certified_approximation_dispatch_bounds():
    for model_type, raw, bounds, error, bounds_vector, precision in (
        (ValidatedBoundsTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision()),
        (ValidatedBoundsTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128)),
    ):
        _check_certified_approximation_dispatch(
            model_type, raw, bounds, error, bounds_vector, precision)
        # Non-singleton coefficient: native bounds storage should not
        # convert coefficient uncertainty into a separate uniform error.
        coefficient = bounds(exact(0.25), exact(0.5), precision)
        model = model_type.constant(1, coefficient, precision)
        point = bounds_vector(1, bounds(0, precision))
        actual = evaluate(model, point)
        assert actual.lower().raw() <= coefficient.lower().raw()
        assert actual.upper().raw() >= coefficient.upper().raw()
        assert model.error().raw() == raw(0, precision)
        for method in (ApproximationMethod.Taylor, ApproximationMethod.Chebyshev):
            result = approximate("exp", model, method, 2, certificate_depth=0)
            assert isinstance(result, model_type)
            reference = exp(coefficient)
            actual = evaluate(result, point)
            assert actual.lower().raw() <= reference.lower().raw()
            assert actual.upper().raw() >= reference.upper().raw()


def test_certified_approximation_dispatch_interval():
    import pytest

    for model_type, raw, bounds, error, bounds_vector, precision, interval_type in (
        (ValidatedIntervalTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision(), FloatDPUpperInterval),
        (ValidatedIntervalTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128), FloatMPUpperInterval),
    ):
        _check_certified_approximation_dispatch(
            model_type, raw, bounds, error, bounds_vector, precision, interval_type)
        # Preserve the non-singleton coefficient in the interval model.
        coefficient = bounds(exact(0.25), exact(0.5), precision)
        model = model_type.constant(1, coefficient, precision)
        point = bounds_vector(1, bounds(0, precision))
        actual = evaluate(model, point)
        assert isinstance(actual, interval_type)
        enclosure = cast_singleton(actual)
        assert enclosure.lower().raw() <= coefficient.lower().raw()
        assert enclosure.upper().raw() >= coefficient.upper().raw()
        assert model.error().raw() == raw(0, precision)
        for method in (ApproximationMethod.Taylor, ApproximationMethod.Chebyshev):
            result = approximate("exp", model, method, 2, certificate_depth=0)
            assert isinstance(result, model_type)
            reference = exp(coefficient)
            enclosure = cast_singleton(evaluate(result, point))
            assert enclosure.lower().raw() <= reference.lower().raw()
            assert enclosure.upper().raw() >= reference.upper().raw()
            with pytest.raises(ValueError, match="does not accept a nonzero Bernstein subdivision depth"):
                result.range(BoundingMethod.Taylor, 2)
            for bounding, depth in ((BoundingMethod.Taylor, 0),
                                    (BoundingMethod.Bernstein, 2),
                                    (BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2)):
                enclosure = cast_singleton(result.range(bounding, depth))
                assert enclosure.lower().raw() <= reference.lower().raw()
                assert enclosure.upper().raw() >= reference.upper().raw()


def test_normalized_native_sweeper():
    for model_type, raw, bounds, bounds_vector, precision, interval in (
        (ValidatedTaylorModelMP, FloatMP, FloatMPBounds, FloatMPBoundsVector, MultiplePrecision(128), False),
        (ValidatedBoundsTaylorModelDP, FloatDP, FloatDPBounds, FloatDPBoundsVector, DoublePrecision(), False),
        (ValidatedBoundsTaylorModelMP, FloatMP, FloatMPBounds, FloatMPBoundsVector, MultiplePrecision(128), False),
        (ValidatedIntervalTaylorModelDP, FloatDP, FloatDPBounds, FloatDPBoundsVector, DoublePrecision(), True),
        (ValidatedIntervalTaylorModelMP, FloatMP, FloatMPBounds, FloatMPBoundsVector, MultiplePrecision(128), True),
    ):
        grade1 = GradedSweeper[raw](precision, 1)
        grade4 = GradedSweeper[raw](precision, 4)
        threshold_value = bounds(exact(0.125), precision)
        if raw is FloatMP:
            threshold_value = threshold_value + bounds(exact(2.0 ** -80), precision)
        epsilon = threshold_value.upper().raw()
        threshold = ThresholdSweeper[raw](precision, epsilon)
        sweeper_type = SweeperMP if raw is FloatMP else SweeperDP
        assert model_type(1, sweeper=grade4).argument_size() == 1
        x = model_type.coordinate(1, 0, sweeper=grade4)
        half = model_type.constant(1, bounds(exact(0.5), precision), sweeper=grade4)
        polynomial = x * x + half * x
        assert polynomial.degree() == 2
        assert polynomial.error().raw() == raw(0, precision)

        # Numerical inclusion over the full sample set is qualified in C++.
        # One point verifies the Python evaluation and coefficient conversion.
        def check_value(model):
            point = bounds_vector(1, bounds(exact(0.5), precision))
            actual = evaluate(model, point)
            if interval:
                assert isinstance(actual, FloatMPUpperInterval if raw is FloatMP else FloatDPUpperInterval)
                actual = cast_singleton(actual)
            assert isinstance(actual, bounds)
            reference = raw(exact(0.5), precision)
            assert actual.lower().raw() <= reference <= actual.upper().raw()

        # Explicit one-off sweeping does not change the stored policy.
        once = model_type(polynomial)
        once.sweep(grade1)
        assert once.degree() <= 1
        assert once.error().raw() >= raw(1, precision)
        check_value(once)
        assert (once * once).degree() == 2
        # The stored policy governs subsequent arithmetic.
        persistent = model_type(polynomial)
        persistent.set_sweeper(grade1)
        persistent.sweep()
        assert persistent.degree() <= 1
        assert persistent.error().raw() >= raw(1, precision)
        assert (persistent * persistent).degree() <= 1
        check_value(persistent)
        assert isinstance(persistent.sweeper(), sweeper_type)
        assert persistent.sweeper().hard_degree_cap() == 1
        assert polynomial.degree() == 2
        assert polynomial.error().raw() == raw(0, precision)

        small = model_type.constant(1, bounds(exact(0.0625), precision), sweeper=grade4) * x
        small.set_sweeper(threshold)
        assert small.sweeper().absolute_sweep_threshold() == epsilon
        if raw is FloatMP:
            assert small.sweeper().precision().bits() == 128
            assert epsilon > raw(exact(0.125), precision)
        if raw is FloatMP:
            import pytest
            wrong_policy = GradedSweeperMP(MultiplePrecision(256), 1)
            for method in (small.set_sweeper, small.sweep, small.set_properties, small.simplify):
                with pytest.raises(ValueError, match="precision"):
                    method(wrong_policy)
            assert small.precision().bits() == 128
        small.sweep()
        assert small.degree() == 0
        assert small.error().raw() >= raw(exact(0.0625), precision)
        # Representative integration of the approximation and sweeper bindings.
        # Both algorithms and all native coefficient/precision variants are
        # qualified independently in test_normalized_model_sweeping.cpp.
        if model_type is ValidatedIntervalTaylorModelMP:
            argument = model_type.coordinate(1, 0, sweeper=grade1)
            result = approximate("exp", argument, ApproximationMethod.Chebyshev, 4,
                                 certificate_depth=0)
            assert type(result) is model_type
            assert result.degree() <= 1
            actual = evaluate(result, bounds_vector(1, bounds(0, precision)))
            assert isinstance(actual, FloatMPUpperInterval)
            enclosure = cast_singleton(actual)
            assert enclosure.lower().raw() <= raw(1, precision) <= enclosure.upper().raw()


def test_normalized_native_calculus():
    import pytest

    for model_type, raw, bounds, error, bounds_vector, precision, interval in (
        (ValidatedTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision(), False),
        (ValidatedTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128), False),
        (ValidatedBoundsTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision(), False),
        (ValidatedBoundsTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128), False),
        (ValidatedIntervalTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision(), True),
        (ValidatedIntervalTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128), True),
    ):
        control = GradedSweeperDP(precision, 8) if model_type is ValidatedTaylorModelDP else precision
        x = model_type.coordinate(2, 0, control)
        y = model_type.coordinate(2, 1, control)
        half = model_type.constant(2, bounds(exact(0.5), precision), control)
        model = x + half * y
        model.set_error(error(raw(exact(0.125), precision)))

        # One representative evaluation for each registered result overload.
        # Full affine and composition numerics are qualified in C++.
        def check(result, values, lower, upper):
            assert isinstance(result, model_type)
            assert result.argument_size() == len(values)
            point = bounds_vector(len(values), bounds(0, precision))
            for i, value in enumerate(values):
                point[i] = bounds(exact(value), precision)
            actual = evaluate(result, point)
            if interval:
                assert isinstance(actual, FloatMPUpperInterval if raw is FloatMP else FloatDPUpperInterval)
                actual = cast_singleton(actual)
            assert isinstance(actual, bounds)
            assert actual.lower().raw() <= raw(exact(lower), precision)
            assert actual.upper().raw() >= raw(exact(upper), precision)

        embedded = embed(1, model, 2)
        assert embedded.error().raw() == raw(exact(0.125), precision)
        check(embedded, (1.0, 0.5, -0.5, 1.0, -1.0), 0.125, 0.375)
        fixed = partial_evaluate(model, 1, bounds(exact(-0.5), exact(0.5), precision))
        check(fixed, (0.25,), -0.125, 0.625)
        check(antiderivative(model, 0), (1.0, 0.5), 0.625, 0.875)

        t = model_type.coordinate(1, 0, control)
        scale = model_type.constant(1, bounds(exact(0.5), precision), control)
        first = scale * t
        first.set_error(error(raw(exact(0.0625), precision)))
        second = -scale * t
        check(compose(model, [first, second]), (0.5,), -0.0625, 0.3125)

        quartic = (t * t) * (t * t) - scale
        certified = compose(t, [quartic], method=BoundingMethod.Bernstein, subdivision_depth=2)
        if model_type is ValidatedBoundsTaylorModelDP:
            selection = BoundingPolicy([BoundingMethod.Chebyshev, BoundingMethod.Bernstein])
            check(compose(t, [quartic], method=selection, subdivision_depth=2), (0.0,), -0.5, -0.5)
        check(certified, (0.0,), -0.5, -0.5)
        negative = -t
        negative.set_error(error(raw(exact(0.125), precision)))
        outputs = [t, negative]
        policy = BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein])
        result = compose(outputs, [quartic], method=policy, subdivision_depth=2)
        assert len(result) == 2
        check(result[0], (0.0,), -0.5, -0.5)
        check(result[1], (0.0,), 0.375, 0.625)

        # Empty lists and sequence-like models require real Python overload
        # resolution, not just numerical tests of the C++ composition kernel.
        constant = model_type.constant(0, bounds(2, precision), control)
        constant.set_error(error(raw(exact(0.125), precision)))
        second_constant = -constant
        second_constant.set_error(error(raw(exact(0.25), precision)))
        result = compose(constant, [])
        assert isinstance(result, model_type)
        assert result.argument_size() == 0
        assert result.error().raw() == raw(exact(0.125), precision)
        results = compose([constant, second_constant], [])
        assert len(results) == 2
        assert all(isinstance(item, model_type) and item.argument_size() == 0 for item in results)
        assert results[1].error().raw() == raw(exact(0.25), precision)

        lower, upper = split(model, 0)
        check(lower, (0.0, 0.5), -0.375, -0.125)
        check(upper, (0.0, 0.5), 0.625, 0.875)
        assert model.error().raw() == raw(exact(0.125), precision)

        if model_type is ValidatedBoundsTaylorModelDP:
            # Tuple/list conversion, default dispatch and representative
            # exception translation for the shared binding implementations.
            native = compose(outputs, [first])
            native_tuple = compose(tuple(outputs), (first,))
            assert len(native) == len(native_tuple) == 2
            assert all(same(left, right) for left, right in zip(native, native_tuple))
            check(native_tuple[1], (0.5,), -0.4375, -0.0625)
            with pytest.raises(ValueError):
                partial_evaluate(model, 2, bounds(0, precision))
            with pytest.raises(ValueError):
                partial_evaluate(model, 0, bounds(exact(0.5), exact(1.5), precision))
            with pytest.raises(ValueError):
                compose(model, [first])
            with pytest.raises(ValueError):
                compose(model, [first, y])
            with pytest.raises(ValueError):
                compose(t, [quartic])
            with pytest.raises(ValueError):
                compose(t, [quartic], None, 1)
            with pytest.raises(ValueError, match="nonzero"):
                compose(t, [quartic], None, 1)
            with pytest.raises(ValueError):
                compose(outputs, [t + scale], BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2)
            with pytest.raises(ValueError):
                compose([t, model], [quartic], BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2)
            with pytest.raises(ValueError):
                compose([], [quartic])
            with pytest.raises(ValueError):
                compose(outputs, [])
            with pytest.raises(ValueError):
                compose(constant, [t])
            with pytest.raises(ValueError):
                split(model, 2)
            check(embed(0, results[0], 1), (-0.5,), 1.875, 2.125)
        if model_type is ValidatedIntervalTaylorModelMP:
            other = model_type.coordinate(1, 0, MultiplePrecision(256))
            with pytest.raises(ValueError):
                compose([t, other], [quartic], BoundingPolicy([BoundingMethod.Taylor, BoundingMethod.Bernstein]), 2)
            with pytest.raises(ValueError):
                compose(outputs, [other])


def test_normalized_exact_restriction():
    import pytest

    for model_type, raw, bounds, error, bounds_vector, precision, interval in (
        (ValidatedTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision(), False),
        (ValidatedTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128), False),
        (ValidatedBoundsTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision(), False),
        (ValidatedBoundsTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128), False),
        (ValidatedIntervalTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision(), True),
        (ValidatedIntervalTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128), True),
    ):
        control = GradedSweeperDP(precision, 8) if model_type is ValidatedTaylorModelDP else precision
        x = model_type.coordinate(2, 0, control)
        y = model_type.coordinate(2, 1, control)
        half = model_type.constant(2, bounds(exact(0.5), precision), control)
        model = x + half * y
        model.set_error(error(raw(exact(0.125), precision)))

        def axis(lo, hi):
            return (raw(exact(lo), precision), raw(exact(hi), precision))

        def check(result):
            assert isinstance(result, model_type)
            assert result.argument_size() == 2
            point = bounds_vector(2, bounds(0, precision))
            actual = evaluate(result, point)
            if interval:
                actual = cast_singleton(actual)
            assert isinstance(actual, bounds)
            assert actual.lower().raw() <= raw(0, precision)
            assert actual.upper().raw() >= raw(exact(0.25), precision)
            if raw is FloatMP:
                assert actual.lower().raw().precision().bits() == precision.bits()

        # Native endpoint-pair conversion is a distinct Python binding from
        # the registered DP BoxDomainType overload.
        subbox = [axis(-0.5, 0.25), axis(0.25, 0.75)]
        check(restriction(model, subbox))
        if raw is FloatDP:
            box = BoxDomainType([{exact(-0.5): exact(0.25)}, {exact(0.25): exact(0.75)}])
            check(restriction(model, box))
        if model_type in (ValidatedBoundsTaylorModelDP, ValidatedIntervalTaylorModelMP):
            with pytest.raises(RuntimeError):
                restriction(model, [axis(-1, 1)])
            with pytest.raises(RuntimeError):
                restriction(model, [axis(-1, 1), axis(0, 1.25)])
        assert model.error().raw() == raw(exact(0.125), precision)


def test_normalized_derivative_contract():
    import pytest

    for model_type, raw, bounds, error, bounds_vector, precision, interval in (
        (ValidatedTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision(), False),
        (ValidatedTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128), False),
        (ValidatedBoundsTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision(), False),
        (ValidatedBoundsTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128), False),
        (ValidatedIntervalTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError,
         FloatDPBoundsVector, DoublePrecision(), True),
        (ValidatedIntervalTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError,
         FloatMPBoundsVector, MultiplePrecision(128), True),
    ):
        control = GradedSweeperDP(precision, 8) if model_type is ValidatedTaylorModelDP else precision
        x = model_type.coordinate(2, 0, control)
        y = model_type.coordinate(2, 1, control)
        model = x * x + x * y
        point = bounds_vector(2, bounds(0, precision))
        point[0] = bounds(exact(0.5), precision)
        point[1] = bounds(exact(0.25), precision)

        def check(result):
            assert isinstance(result, model_type)
            actual = evaluate(result, point)
            if interval:
                actual = cast_singleton(actual)
            assert isinstance(actual, bounds)
            assert actual.lower().raw() <= raw(exact(1.25), precision)
            assert actual.upper().raw() >= raw(exact(1.25), precision)

        check(checked_derivative(model, 0))
        grad = checked_gradient(model, point)
        assert len(grad) == 2
        assert isinstance(grad[0], bounds)
        assert grad[0].lower().raw() <= raw(exact(1.25), precision)
        assert grad[0].upper().raw() >= raw(exact(1.25), precision)
        model.set_error(error(raw(exact(0.125), precision)))
        check(polynomial_derivative(model, 0))
        grad = polynomial_gradient(model, point)
        assert len(grad) == 2
        assert isinstance(grad[0], bounds)
        assert grad[0].lower().raw() <= raw(exact(1.25), precision)
        assert grad[0].upper().raw() >= raw(exact(1.25), precision)

        # C++ test_derivative_contract covers every coordinate, coefficient
        # uncertainty, remainder rejection, bad indices and box gradients.
        if model_type is ValidatedBoundsTaylorModelDP:
            outside = bounds_vector(2, bounds(2, precision))
            with pytest.raises(ValueError):
                polynomial_gradient(model, outside)
            with pytest.raises(ValueError):
                checked_derivative(model, 0)
            with pytest.raises(ValueError):
                checked_gradient(model, point)
            with pytest.raises(ValueError):
                polynomial_derivative(model, 2)
            with pytest.raises(ValueError):
                checked_derivative(model, 2)
        assert model.error().raw() == raw(exact(0.125), precision)


def _check_physical_scalar_bridge(model_type, vector_type, normalized_type, raw, bounds, error, bounds_vector, precision):
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-1: 1}])
    subdomain = ar.BoxDomainType([{4: 6}, {-1: 0}])
    x = model_type.coordinate(domain, 0, precision)
    y = model_type.coordinate(domain, 1, precision)
    model = x * y
    point = bounds_vector(2, bounds(0, precision))
    point[0] = bounds(5, precision)
    point[1] = bounds(ar.exact(-0.5), precision)

    def check(value, lo, hi=None):
        if hi is None:
            hi = lo
        value = ar.cast_singleton(value) if not isinstance(value, bounds) else value
        assert value.lower().raw() <= raw(ar.exact(lo), precision)
        assert value.upper().raw() >= raw(ar.exact(hi), precision)

    assert model.argument_size() == 2
    assert model.degree() == 2
    assert model.domain() == domain
    assert isinstance(model.model(), normalized_type)
    check(model(point), -2.5)
    check(ar.evaluate(model_type(domain, model.model()), point), -2.5)
    ex = ar.EffectiveScalarMultivariateFunction.coordinate(2, 0)
    ey = ar.EffectiveScalarMultivariateFunction.coordinate(2, 1)
    check(model_type(domain, ex * ey, precision)(point), -2.5)
    check(model_type.zero(domain, precision)(point), 0)
    check(model_type.constant(domain, bounds(3, precision), precision)(point), 3)
    check(ar.restriction(model, subdomain)(point), -2.5)
    for method, depth in ((ar.BoundingMethod.Taylor, 0),
                          (ar.BoundingMethod.Bernstein, 2),
                          (ar.BoundingPolicy([ar.BoundingMethod.Taylor, ar.BoundingMethod.Bernstein]), 2)):
        check(model.range(subdomain, method, depth), -6, 0)
    fixed = ar.partial_evaluate(model, 1, point[1])
    check(fixed(bounds_vector(1, point[0])), -2.5)
    check(ar.antiderivative(x, 0)(point), 4.5)
    check(ar.checked_derivative(model, 0)(point), -0.5)
    grad = ar.checked_gradient(model, point)
    check(grad[0], -0.5)
    check(grad[1], 5)
    vector = ar.join(x, y)
    assert isinstance(vector, vector_type)
    check(vector[0](point), 5)
    check(vector.restriction(subdomain)(point)[0], 5)
    jacobian = ar.checked_jacobian(vector, point)
    check(jacobian[0, 0], 1)
    check(jacobian[0, 1], 0)
    check(jacobian[1, 0], 0)
    check(jacobian[1, 1], 1)
    check(ar.compose(model, vector)(point), -2.5)
    with pytest.raises(IndexError):
        vector[2]
    with pytest.raises(ValueError):
        model_type.coordinate(domain, 2, precision)
    model.set_error(error(raw(ar.exact(0.125), precision)))
    with pytest.raises(ValueError):
        ar.checked_derivative(model, 0)
    with pytest.raises(ValueError):
        ar.checked_gradient(model, point)
    check(ar.polynomial_derivative(model, 0)(point), -0.5)
    check(ar.polynomial_gradient(model, point)[1], 5)
    detached = model.model()
    detached.set_error(error(raw(0, precision)))
    assert model.error().raw() == raw(ar.exact(0.125), precision)

def test_physical_mp_scalar_bridge():
    _check_physical_scalar_bridge(
        ValidatedScalarMultivariateTaylorFunctionModelMP, ValidatedVectorMultivariateTaylorFunctionModelMP,
        ValidatedTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError, FloatMPBoundsVector, MultiplePrecision(128))


def test_physical_bounds_bridges():
    import pytest
    for scalar, vector, normalized, raw, bounds, error, bounds_vector, precision in (
        (ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ValidatedVectorMultivariateBoundsTaylorFunctionModelDP,
         ValidatedBoundsTaylorModelDP, FloatDP, FloatDPBounds, FloatDPError, FloatDPBoundsVector, DoublePrecision()),
        (ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ValidatedVectorMultivariateBoundsTaylorFunctionModelMP,
         ValidatedBoundsTaylorModelMP, FloatMP, FloatMPBounds, FloatMPError, FloatMPBoundsVector, MultiplePrecision(128)),
    ):
        _check_physical_scalar_bridge(scalar, vector, normalized, raw, bounds, error, bounds_vector, precision)
        domain = BoxDomainType([{2: 6}])
        x = scalar.coordinate(domain, 0, precision)
        coefficient = scalar.constant(domain, bounds(2, 3, precision), precision)
        uncertain = coefficient * x
        point = bounds_vector(1, bounds(4, precision))
        assert coefficient.error().raw() == raw(0, precision)
        assert uncertain.error().raw() == raw(0, precision)

        def contains(value, lo, hi):
            assert isinstance(value, bounds)
            assert value.lower().raw() <= raw(exact(lo), precision)
            assert value.upper().raw() >= raw(exact(hi), precision)

        contains(uncertain(point), 8, 12)
        contains(polynomial_derivative(uncertain, 0)(point), 2, 3)
        contains(polynomial_gradient(uncertain, point)[0], 2, 3)
        joined = join(x, uncertain)
        assert isinstance(joined, vector)
        contains(polynomial_jacobian(joined, point)[1, 0], 2, 3)
        with pytest.raises(ValueError):
            checked_derivative(uncertain, 0)
        with pytest.raises(ValueError):
            checked_gradient(uncertain, point)
        with pytest.raises(ValueError):
            checked_jacobian(joined, point)
        for method in (ApproximationMethod.Taylor, ApproximationMethod.Chebyshev):
            result = approximate("exp", coefficient, method, 2, certificate_depth=0)
            assert isinstance(result, scalar)
            reference = exp(bounds(2, 3, precision))
            actual = result(point)
            assert actual.lower().raw() <= reference.lower().raw()
            assert actual.upper().raw() >= reference.upper().raw()
        assert coefficient.error().raw() == raw(0, precision)


def test_physical_certified_approximation_dispatch():
    import pytest

    domain = BoxDomainType([{2: 6}])
    for model_type, raw, bounds, error, bounds_vector, precision in (
        (ValidatedScalarMultivariateTaylorFunctionModelDP, FloatDP, FloatDPBounds,
         FloatDPError, FloatDPBoundsVector, DoublePrecision()),
        (ValidatedScalarMultivariateTaylorFunctionModelMP, FloatMP, FloatMPBounds,
         FloatMPError, FloatMPBoundsVector, MultiplePrecision(128)),
        (ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, FloatDP, FloatDPBounds,
         FloatDPError, FloatDPBoundsVector, DoublePrecision()),
        (ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, FloatMP, FloatMPBounds,
         FloatMPError, FloatMPBoundsVector, MultiplePrecision(128)),
    ):
        control = ThresholdSweeperDP(precision, 0.0) if model_type is ValidatedScalarMultivariateTaylorFunctionModelDP else precision
        _check_certified_approximation_dispatch(
            model_type, raw, bounds, error, bounds_vector, precision,
            domain=domain, control=control)
        other = model_type.coordinate(BoxDomainType([{3: 7}]), 0, control)
        x = model_type.coordinate(domain, 0, control)
        for method in (ApproximationMethod.Taylor, ApproximationMethod.Chebyshev):
            with pytest.raises(ValueError):
                approximate("min", x, other, method, 4)
        if raw is FloatMP:
            different = model_type.coordinate(domain, 0, MultiplePrecision(256))
            with pytest.raises(ValueError):
                approximate("max", x, different, ApproximationMethod.Taylor, 4)


def test_physical_interval_certified_approximation_dispatch():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        _check_certified_approximation_dispatch(
            scalar_type, raw, bounds, error, bounds_vector, precision,
            interval_type=interval, domain=domain, control=precision)

        # Independent coefficient uncertainty and a nonzero uniform error.
        coefficient = interval(bounds(ar.exact(1/4), ar.exact(1/2), precision))
        model = scalar_type.constant(domain, coefficient, precision)
        model.set_error(error(raw(ar.exact(1/16), precision)))
        before = scalar_type(model)
        point = bounds_vector(1, bounds(5, precision))
        input_bounds = bounds(ar.exact(3/16), ar.exact(9/16), precision)
        reference = ar.exp(input_bounds)
        other = scalar_type.coordinate(ar.BoxDomainType([{3: 7}]), 0, precision)
        for method in (ar.ApproximationMethod.Taylor, ar.ApproximationMethod.Chebyshev):
            result = ar.approximate("exp", model, method, 2, certificate_depth=0)
            assert type(result) is scalar_type
            assert result.domain() == domain
            for actual in (result(point), result.evaluate_native([interval(point[0])])):
                assert type(actual) is interval
                enclosed = ar.cast_singleton(actual)
                assert enclosed.lower().raw() <= reference.lower().raw()
                assert enclosed.upper().raw() >= reference.upper().raw()
                if raw is ar.FloatMP:
                    assert enclosed.lower().raw().precision().bits() == precision.bits()
                    assert enclosed.upper().raw().precision().bits() == precision.bits()
            with pytest.raises(ValueError):
                ar.approximate("min", model, other, method, 2, certificate_depth=0)
            if raw is ar.FloatMP:
                different = scalar_type.coordinate(domain, 0, ar.MultiplePrecision(256))
                with pytest.raises(ValueError):
                    ar.approximate("max", model, different, method, 2, certificate_depth=0)
        assert ar.same(model, before)


def test_physical_mp_mixed_arithmetic():
    precision = MultiplePrecision(128)
    domain = BoxDomainType([{2: 6}])
    x = ValidatedScalarMultivariateTaylorFunctionModelMP.coordinate(domain, 0, precision)
    c = FloatMPBounds(2, precision)
    point = FloatMPBoundsVector(1, FloatMPBounds(4, precision))
    for model, expected in ((x + c, 6), (c + x, 6), (x - c, 2), (c - x, -2),
                            (x * c, 8), (c * x, 8), (x / c, 2),
                            (c / x, 0.5), (x / x, 1)):
        assert isinstance(model, ValidatedScalarMultivariateTaylorFunctionModelMP)
        assert model.domain() == domain
        actual = model(point)
        assert actual.lower().raw() <= FloatMP(exact(expected), precision)
        assert actual.upper().raw() >= FloatMP(exact(expected), precision)


def test_physical_partition_and_vector_calculus():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-1: 1}])
    lower_domain = ar.BoxDomainType([{2: 4}, {-1: 1}])
    upper_domain = ar.BoxDomainType([{4: 6}, {-1: 1}])
    for scalar_type, raw, bounds, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        legacy_dp = scalar_type is ar.ValidatedScalarMultivariateTaylorFunctionModelDP
        control = ar.ThresholdSweeperDP(precision, 0.0) if legacy_dp else precision

        def point(*values):
            result = bounds_vector(len(values), bounds(0, precision))
            for index, value in enumerate(values):
                result[index] = bounds(ar.exact(value), precision)
            return result

        def check(value, expected):
            assert value.lower().raw() <= raw(ar.exact(expected), precision)
            assert value.upper().raw() >= raw(ar.exact(expected), precision)

        x = scalar_type.coordinate(domain, 0, control)
        y = scalar_type.coordinate(domain, 1, control)
        scalar_model = x * y
        vector_model = ar.join(x, scalar_model)
        sample = point(5, -0.5)
        for model in (scalar_model, vector_model):
            lower, upper = ar.split(model, 0)
            assert type(lower) is type(model)
            assert type(upper) is type(model)
            assert lower.domain() == lower_domain
            assert upper.domain() == upper_domain
            if type(model) is scalar_type:
                check(ar.evaluate(lower, point(3, -0.5)), -1.5)
                check(ar.evaluate(upper, sample), -2.5)
            else:
                # Full component-wise inclusion is tested by the C++ contract.
                left_value = ar.evaluate(lower, point(3, -0.5))
                right_value = ar.evaluate(upper, sample)
                assert len(left_value) == len(right_value) == 2
                check(left_value[1], -1.5)
                check(right_value[1], -2.5)
            with pytest.raises(ValueError):
                ar.split(model, 2)

        restricted = ar.restriction(vector_model, upper_domain)
        assert restricted.domain() == upper_domain
        check(ar.evaluate(restricted, sample)[1], -2.5)
        fixed = ar.partial_evaluate(vector_model, 1, bounds(ar.exact(-0.5), precision))
        assert fixed.domain() == ar.BoxDomainType([{2: 6}])
        assert type(fixed) is type(vector_model)
        check(ar.evaluate(fixed, point(5))[1], -2.5)
        anchored = ar.antiderivative(vector_model, 0, bounds(4, precision))
        assert type(anchored) is type(vector_model)
        check(ar.evaluate(anchored, sample)[1], -2.25)
        unanchored = ar.antiderivative(vector_model, 0)
        assert type(unanchored) is type(vector_model)
        check(ar.evaluate(unanchored, sample)[0], 4.5)

        before = ar.BoxDomainType([{10: 12}])
        after = ar.BoxDomainType([{7: 9}])
        embedded_domain = ar.BoxDomainType([{10: 12}, {2: 6}, {-1: 1}, {7: 9}])
        embedded_scalar = ar.embed(before, scalar_model, after)
        embedded_vector = ar.embed(before, vector_model, after)
        assert embedded_scalar.domain() == embedded_domain
        assert embedded_vector.domain() == embedded_domain
        check(ar.evaluate(embedded_scalar, point(11, 5, -0.5, 8)), -2.5)
        check(ar.evaluate(embedded_vector, point(11, 5, -0.5, 8))[1], -2.5)

        first = scalar_type.coordinate(ar.BoxDomainType([{2: 6}]), 0, control)
        second = scalar_type.coordinate(ar.BoxDomainType([{-1: 1}]), 0, control)
        product = ar.combine(first, second)
        assert product.domain() == domain
        assert product.result_size() == 2
        check(ar.evaluate(product, sample)[1], -0.5)
        for combined, expected in (
            (ar.combine(first, ar.join(second, second)), (5, -0.5, -0.5)),
            (ar.combine(ar.join(first, first), second), (5, 5, -0.5)),
            (ar.combine(ar.join(first, first), ar.join(second, second)), (5, 5, -0.5, -0.5)),
        ):
            assert combined.domain() == domain
            actual = ar.evaluate(combined, sample)
            assert combined.result_size() == len(expected)
            assert type(combined) is type(vector_model)
            # One component for each distinct Python combine overload.
            check(actual[len(expected) - 1], expected[-1])

        if not legacy_dp:
            joined = ar.join(vector_model, vector_model)
            assert joined.result_size() == 4
            check(ar.evaluate(joined, sample)[3], -2.5)
            with pytest.raises(ValueError):
                ar.partial_evaluate(vector_model, 2, bounds(0, precision))
            with pytest.raises(ValueError):
                ar.antiderivative(vector_model, 2)
            with pytest.raises(ValueError):
                ar.antiderivative(scalar_model, 2, bounds(0, precision))
            for transformed, expected in (
                (-vector_model, (-5, 2.5)),
                (vector_model - vector_model, (0, 0)),
                (vector_model * bounds(2, precision), (10, -5)),
                (bounds(2, precision) * vector_model, (10, -5)),
                (vector_model / bounds(2, precision), (2.5, -1.25)),
            ):
                actual = ar.evaluate(transformed, sample)
                check(actual[0], expected[0])
                check(actual[1], expected[1])
            replacement = type(vector_model)(vector_model)
            replacement[0] = y
            check(ar.evaluate(replacement, sample)[0], -0.5)
            check(ar.evaluate(vector_model, sample)[0], 5)
            with pytest.raises(IndexError):
                replacement[2] = y
            with pytest.raises(ValueError):
                replacement[0] = first
            if raw is ar.FloatMP:
                different = scalar_type.coordinate(domain, 0, ar.MultiplePrecision(256))
                with pytest.raises(ValueError):
                    replacement[0] = different

def test_physical_ordinary_elementary_operations():
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, raw, bounds, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        control = ar.ThresholdSweeperDP(precision, 0.0) if scalar_type is ar.ValidatedScalarMultivariateTaylorFunctionModelDP else precision
        x = scalar_type.coordinate(domain, 0, control)
        x.set_properties(ar.GradedSweeper[raw](precision, 2))
        centered = (x - bounds(4, precision)) / bounds(8, precision)
        positive = centered + bounds(1, precision)
        # Exact dyadic uncertainty about the stored affine polynomial.
        for argument in (centered, positive):
            argument.set_error(error(raw(ar.exact(0.015625), precision)))
        for operation, argument, offset in (
            (ar.sqr, centered, 0), (ar.rec, positive, 1),
            (ar.exp, centered, 0), (ar.log, positive, 1),
            (ar.sqrt, positive, 1), (ar.sin, centered, 0),
            (ar.cos, centered, 0), (ar.tan, centered, 0),
            (ar.tanh, centered, 0),
        ):
            result = operation(argument)
            assert type(result) is scalar_type
            assert result.domain() == domain
            for sample in (3, 4, 5):
                midpoint = offset + (sample - 4) / 8
                reference = operation(bounds(ar.exact(midpoint - 0.015625),
                                             ar.exact(midpoint + 0.015625), precision))
                actual = result(bounds_vector(1, bounds(sample, precision)))
                assert actual.lower().raw() <= reference.lower().raw()
                assert actual.upper().raw() >= reference.upper().raw()
            assert argument.error().raw() == raw(ar.exact(0.015625), precision)

def test_physical_ordinary_order_and_integer_power():
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, raw, bounds, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        x = scalar_type.coordinate(domain, 0, precision)
        centered = (x - bounds(4, precision)) / bounds(8, precision)
        zero = scalar_type.zero(domain, precision)
        centered.set_error(error(raw(ar.exact(0.015625), precision)))

        def check(result, sample, lo, hi):
            assert type(result) is scalar_type
            assert result.domain() == domain
            result_precision = result.precision()
            assert type(result_precision) is type(precision)
            # Precision descriptors have no Python value equality at this pin.
            # DP has a fixed precision; MP must preserve the actual bit count.
            if isinstance(precision, ar.MultiplePrecision):
                assert result_precision.bits() == precision.bits()
            actual = result(bounds_vector(1, bounds(sample, precision)))
            assert actual.lower().raw() <= raw(ar.exact(lo), precision)
            assert actual.upper().raw() >= raw(ar.exact(hi), precision)

        # Construct each binding result once, then evaluate the three branches.
        results = (ar.abs(centered), builtins.abs(centered),
                   ar.min(centered, zero), ar.min(zero, centered),
                   ar.max(centered, zero), ar.max(zero, centered))
        for sample, absolute, minimum, maximum in (
            (3, (7/64, 9/64), (-9/64, -7/64), (0, 0)),
            (4, (0, 1/64), (-1/64, 0), (0, 1/64)),
            (5, (7/64, 9/64), (0, 0), (7/64, 9/64)),
        ):
            for result, expected in zip(results, (absolute, absolute, minimum, minimum, maximum, maximum)):
                check(result, sample, *expected)

        # Signed powers must retain the concrete physical representation.
        # On x=4, these values are exact dyadics, including reciprocal powers.
        for exponent, expected in ((-2, 1/16), (-1, 1/4), (0, 1), (1, 4), (3, 64)):
            check(ar.pow(x, exponent), 4, expected, expected)
            check(x ** exponent, 4, expected, expected)
        assert centered.error().raw() == raw(ar.exact(0.015625), precision)

def test_physical_ordinary_inverse_circular_and_activations():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, raw, bounds, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        x = scalar_type.coordinate(domain, 0, sweeper=ar.GradedSweeper[raw](precision, 2))
        interior = (x - bounds(4, precision)) / bounds(8, precision)
        interior.set_error(error(raw(ar.exact(1/64), precision)))
        unit = (x - bounds(4, precision)) / bounds(2, precision)

        def check(result, sample, reference):
            assert type(result) is scalar_type
            assert result.domain() == domain
            result_precision = result.precision()
            assert type(result_precision) is type(precision)
            if isinstance(precision, ar.MultiplePrecision):
                assert result_precision.bits() == precision.bits()
            actual = result(bounds_vector(1, bounds(sample, precision)))
            assert actual.lower().raw() <= reference.lower().raw()
            assert actual.upper().raw() >= reference.upper().raw()

        for operation in (ar.asin, ar.acos, ar.atan, ar.sigmoid, ar.softplus):
            result = operation(interior)
            for sample in (3, 4, 5):
                midpoint = (sample - 4) / 8
                reference = operation(bounds(ar.exact(midpoint - 1/64),
                                             ar.exact(midpoint + 1/64), precision))
                check(result, sample, reference)
            assert interior.error().raw() == raw(ar.exact(1/64), precision)

        # The closed inverse-circular domain includes its singular endpoints.
        # The ordinary kernel may use its certified scalar-image fallback.
        for operation in (ar.asin, ar.acos):
            result = operation(unit)
            for sample, exact_value in ((2, -1), (4, 0), (6, 1)):
                check(result, sample, operation(bounds(exact_value, precision)))
            with pytest.raises(ValueError):
                operation(unit + bounds(ar.exact(1/8), precision))
        assert unit.error().raw() == raw(0, precision)

def test_physical_patch_inspection_and_unit_ball():
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-1: 1}])
    for scalar_type, vector_type, raw, bounds, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.ValidatedVectorMultivariateTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.ValidatedVectorMultivariateTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        control = ar.ThresholdSweeperDP(precision, 0.0) if scalar_type is ar.ValidatedScalarMultivariateTaylorFunctionModelDP else precision
        x = scalar_type.coordinate(domain, 0, control)
        identity = vector_type.identity(domain, control)
        ball = scalar_type.unit_ball(domain, control)

        for model in (x, identity, ball):
            actual_precision = model.precision()
            assert type(actual_precision) is type(precision)
            if isinstance(precision, ar.MultiplePrecision):
                assert actual_precision.bits() == precision.bits()
            assert model.domain() == domain
            assert model.argument_size() == 2

        assert x.degree() == 1
        assert (x * x).degree() == 2
        assert x.codomain() == domain[0]
        assert identity.codomain() == domain
        assert len(identity) == identity.result_size() == 2
        assert ar.norm(x).raw() == raw(6, precision)
        assert ar.norm(identity).raw() == raw(6, precision)
        assert ball.error().raw() == raw(1, precision)
        assert ar.norm(ball).raw() == raw(1, precision)
        assert ball.codomain() == domain[1]
        point = bounds_vector(2, bounds(0, precision))
        point[0] = bounds(5, precision)
        actual = ball(point)
        assert actual.lower().raw() <= raw(-1, precision)
        assert actual.upper().raw() >= raw(1, precision)

def test_physical_native_coefficients_and_zero_lifecycle():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, raw, bounds, error, bounds_vector, precision, bounds_coefficients in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision(), False),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128), False),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision(), True),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128), True),
    ):
        control = ar.ThresholdSweeperDP(precision, 0.0) if scalar_type is ar.ValidatedScalarMultivariateTaylorFunctionModelDP else precision
        original = scalar_type.coordinate(domain, 0, control)
        model = scalar_type(original)
        model.set_error(error(raw(ar.exact(1/8), precision)))
        constant, linear, quadratic = (ar.MultiIndex([i]) for i in builtins.range(3))

        def check_coefficient(value, lower, upper):
            if bounds_coefficients:
                assert type(value) is bounds
                assert value.lower().raw() == raw(ar.exact(lower), precision)
                assert value.upper().raw() == raw(ar.exact(upper), precision)
            else:
                assert type(value) is raw
                assert value == raw(ar.exact(lower), precision)

        def check_precision(patch):
            actual_precision = patch.precision()
            assert type(actual_precision) is type(precision)
            if raw is ar.FloatMP:
                assert actual_precision.bits() == precision.bits()

        # The physical coordinate is stored as 4 + 2*s, not as x.
        check_coefficient(model[constant], 4, 4)
        check_coefficient(model[linear], 2, 2)
        count = model.number_of_nonzeros()
        check_coefficient(model[quadratic], 0, 0)
        assert model.number_of_nonzeros() == count
        coefficient = bounds(2, 3, precision) if bounds_coefficients else raw(2, precision)
        detached = model[linear]
        model[quadratic] = coefficient
        check_coefficient(model[quadratic], 2, 3 if bounds_coefficients else 2)
        check_coefficient(original[quadratic], 0, 0)
        assert model.degree() == 2
        assert model.error().raw() == raw(ar.exact(1/8), precision)
        point = bounds_vector(1, bounds(5, precision))
        result = model(point)
        assert result.lower().raw() <= raw(ar.exact(5.375), precision)
        assert result.upper().raw() >= raw(ar.exact(5.875 if bounds_coefficients else 5.625), precision)
        model[linear] = bounds(1, precision) if bounds_coefficients else raw(1, precision)
        check_coefficient(detached, 2, 2)
        check_coefficient(model[linear], 1, 1)
        with pytest.raises(ValueError):
            model[ar.MultiIndex([0, 0])]
        with pytest.raises(ValueError):
            model[ar.MultiIndex([0, 0])] = coefficient
        if raw is ar.FloatMP:
            other_precision = ar.MultiplePrecision(256)
            other = bounds(2, other_precision) if bounds_coefficients else raw(2, other_precision)
            with pytest.raises(ValueError):
                model[quadratic] = other
        check_coefficient(model[quadratic], 2, 3 if bounds_coefficients else 2)
        check_precision(model)

        zero = model.create_zero()
        assert type(zero) is scalar_type
        assert zero.domain() == domain
        check_precision(zero)
        check_coefficient(zero[quadratic], 0, 0)
        assert zero.error().raw() == raw(0, precision)
        assert zero(point).lower().raw() == zero(point).upper().raw() == raw(0, precision)
        assert model.degree() == 2
        model.clear()
        assert model.domain() == domain
        check_precision(model)
        assert model.degree() == 0
        assert model.error().raw() == raw(0, precision)
        assert model(point).lower().raw() == model(point).upper().raw() == raw(0, precision)
        check_coefficient(original[linear], 2, 2)

def test_physical_native_relations():
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, raw, bounds, error, precision, bounds_coefficients in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.DoublePrecision(), False),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.MultiplePrecision(128), False),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.DoublePrecision(), True),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.MultiplePrecision(128), True),
    ):
        control = ar.ThresholdSweeperDP(precision, 0.0) if scalar_type is ar.ValidatedScalarMultivariateTaylorFunctionModelDP else precision
        x = scalar_type.coordinate(domain, 0, control)
        narrow = scalar_type(x)
        wide = scalar_type(x)
        narrow.set_error(error(raw(ar.exact(1/8), precision)))
        wide.set_error(error(raw(ar.exact(1/4), precision)))
        assert ar.same(narrow, scalar_type(narrow))
        assert not ar.same(narrow, wide)
        assert ar.refines(narrow, wide)
        assert not ar.refines(wide, narrow)
        assert not ar.inconsistent(narrow, wide)

        first = scalar_type(x)
        second = scalar_type(x)
        constant = ar.MultiIndex([0])
        if bounds_coefficients:
            first[constant] = bounds(0, 4, precision)
        else:
            first[constant] = raw(2, precision)
            first.set_error(error(raw(2, precision)))
        second[constant] = bounds(0, precision) if bounds_coefficients else raw(0, precision)
        assert not ar.inconsistent(first, second)
        assert not ar.inconsistent(second, first)
        assert not ar.inconsistent(ar.join(x, first), ar.join(x, second))
        separated = second + bounds(5, precision)
        assert ar.inconsistent(first, separated)
        assert ar.inconsistent(separated, first)
        assert ar.inconsistent(ar.join(x, first), ar.join(x, separated))
        separated.set_error(error(raw(1, precision)))
        assert not ar.inconsistent(first, separated)
        assert not ar.inconsistent(separated, first)

        v_narrow = ar.join(x, narrow)
        v_wide = ar.join(x, wide)
        assert ar.same(v_narrow, ar.join(x, narrow))
        assert not ar.same(v_narrow, v_wide)
        assert ar.refines(v_narrow, v_wide)
        assert not ar.refines(v_wide, v_narrow)

def test_physical_native_simplification_lifecycle():
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, vector_type, raw, bounds, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.ValidatedVectorMultivariateTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.ValidatedVectorMultivariateTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        control = ar.ThresholdSweeperDP(precision, 0.0) if scalar_type is ar.ValidatedScalarMultivariateTaylorFunctionModelDP else precision
        x = scalar_type.coordinate(domain, 0, control)
        s = (x - bounds(4, precision)) / bounds(2, precision)
        grade4 = ar.GradedSweeper[raw](precision, 4)
        grade1 = ar.GradedSweeper[raw](precision, 1)
        s.set_properties(grade4)
        polynomial = s * s + bounds(ar.exact(0.5), precision) * s
        vector = ar.join(polynomial, -polynomial)

        def check_values(model, vector_model):
            assert model.domain() == vector_model.domain() == domain
            for patch in (model, vector_model):
                actual_precision = patch.precision()
                assert type(actual_precision) is type(precision)
                if raw is ar.FloatMP:
                    assert actual_precision.bits() == precision.bits()
            for sample in (2, 3, 4, 5, 6):
                normalized = (sample - 4) / 2
                expected = raw(ar.exact(normalized * normalized + normalized / 2), precision)
                point = bounds_vector(1, bounds(sample, precision))
                scalar = model(point)
                values = vector_model(point)
                for actual, reference in ((scalar, expected), (values[0], expected), (values[1], -expected)):
                    assert actual.lower().raw() <= reference
                    assert actual.upper().raw() >= reference

        copy = scalar_type(polynomial)
        vcopy = vector_type(vector)
        copy.simplify()
        vcopy.simplify()
        check_values(copy, vcopy)
        assert copy.degree() == vcopy[0].degree() == 2

        once = scalar_type(polynomial)
        vonce = vector_type(vector)
        once.simplify(grade1)
        vonce.simplify(grade1)
        assert once.degree() == vonce[0].degree() == vonce[1].degree() == 1
        assert once.error().raw() >= raw(1, precision)
        assert vonce[0].error().raw() >= raw(1, precision)
        assert vonce[1].error().raw() >= raw(1, precision)
        check_values(once, vonce)
        assert (once * once).degree() == 2
        assert (vonce[0] * vonce[0]).degree() == 2

        persistent = scalar_type(polynomial)
        vpersistent = vector_type(vector)
        persistent.set_properties(grade1)
        vpersistent.set_properties(grade1)
        assert isinstance(persistent.properties(), ar.SweeperMP if raw is ar.FloatMP else ar.SweeperDP)
        assert isinstance(vpersistent.properties(), ar.SweeperMP if raw is ar.FloatMP else ar.SweeperDP)
        persistent.simplify()
        vpersistent.simplify()
        assert persistent.degree() == vpersistent[0].degree() == vpersistent[1].degree() == 1
        check_values(persistent, vpersistent)
        assert (persistent * persistent).degree() <= 1
        assert (vpersistent[0] * vpersistent[0]).degree() <= 1
        assert (vpersistent[1] * vpersistent[1]).degree() <= 1

        # Clobber is deliberately destructive to the remainder, not a sweep.
        uncertain = scalar_type(polynomial)
        uncertain.set_error(error(raw(ar.exact(0.125), precision)))
        uncertain_vector = ar.join(uncertain, -uncertain)
        stripped = scalar_type(uncertain)
        stripped_vector = vector_type(uncertain_vector)
        stripped.clobber()
        stripped_vector.clobber()
        assert stripped.error().raw() == raw(0, precision)
        assert stripped_vector[0].error().raw() == raw(0, precision)
        assert stripped_vector[1].error().raw() == raw(0, precision)
        assert uncertain.error().raw() == raw(ar.exact(0.125), precision)
        assert uncertain_vector[0].error().raw() == raw(ar.exact(0.125), precision)
        assert uncertain_vector[1].error().raw() == raw(ar.exact(0.125), precision)
        check_values(stripped, stripped_vector)
        assert polynomial.degree() == vector[0].degree() == vector[1].degree() == 2
        assert polynomial.error().raw() == raw(0, precision)

def test_physical_native_common_function_refinement():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, vector_type, raw, bounds, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.ValidatedVectorMultivariateTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.ValidatedVectorMultivariateTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        control = ar.ThresholdSweeperDP(precision, 0.0) if scalar_type is ar.ValidatedScalarMultivariateTaylorFunctionModelDP else precision
        x = scalar_type.coordinate(domain, 0, control)
        s = (x - bounds(4, precision)) / bounds(2, precision)

        def check_patch(patch, expected_type):
            assert type(patch) is expected_type
            assert patch.domain() == domain
            actual_precision = patch.precision()
            assert type(actual_precision) is type(precision)
            if raw is ar.FloatMP:
                assert actual_precision.bits() == precision.bits()

        def check_bounds(actual, lo, hi, exact=False):
            lower = raw(ar.exact(lo), precision)
            upper = raw(ar.exact(hi), precision)
            assert actual.lower().raw() <= lower
            assert actual.upper().raw() >= upper
            if exact:
                assert actual.lower().raw() == lower
                assert actual.upper().raw() == upper

        # The whole function s^3-s lies in [-1/2,1/2], although
        # its individual coefficients do not. Preserve this counterexample.
        cubic = s * s * s - s
        wide = s.create_zero()
        wide.set_error(error(raw(ar.exact(0.5), precision)))
        for first, second in ((cubic, wide), (wide, cubic)):
            combined = ar.refinement(first, second)
            vector = ar.refinement(ar.join(first, -first), ar.join(second, -second))
            check_patch(combined, scalar_type)
            check_patch(vector, vector_type)
            assert len(vector) == 2
            for sample in (2, 3, 4, 5, 6):
                normalized = (sample - 4) / 2
                expected = normalized ** 3 - normalized
                point = bounds_vector(1, bounds(sample, precision))
                check_bounds(combined(point), expected, expected)
                values = vector(point)
                check_bounds(values[0], expected, expected)
                check_bounds(values[1], -expected, -expected)
        assert cubic.error().raw() == raw(0, precision)
        assert wide.error().raw() == raw(ar.exact(0.5), precision)

        # The common enclosure of two parallel bands narrows exactly.
        first = scalar_type(s)
        second = s + bounds(ar.exact(1.5), precision)
        first.set_error(error(raw(1, precision)))
        second.set_error(error(raw(1, precision)))
        vfirst, vsecond = ar.join(first, -first), ar.join(second, -second)
        for left, right, vleft, vright in ((first, second, vfirst, vsecond),
                                           (second, first, vsecond, vfirst)):
            combined = ar.refinement(left, right)
            vector = ar.refinement(vleft, vright)
            check_patch(combined, scalar_type)
            check_patch(vector, vector_type)
            for sample in (2, 3, 4, 5, 6):
                normalized = (sample - 4) / 2
                point = bounds_vector(1, bounds(sample, precision))
                check_bounds(combined(point), normalized + 0.5, normalized + 1, exact=True)
                values = vector(point)
                check_bounds(values[0], normalized + 0.5, normalized + 1, exact=True)
                check_bounds(values[1], -normalized - 1, -normalized - 0.5, exact=True)
        assert first.error().raw() == second.error().raw() == raw(1, precision)

        # Native interval-valued constant data, including coefficient
        # uncertainty for the Bounds representation.
        a = scalar_type.constant(domain, bounds(0, 4, precision), control)
        b = scalar_type.constant(domain, bounds(2, 6, precision), control)
        point = bounds_vector(1, bounds(4, precision))
        check_bounds(ar.refinement(a, b)(point), 2, 4, exact=True)

        separated = first + bounds(5, precision)
        with pytest.raises(RuntimeError):
            ar.refinement(first, separated)
        with pytest.raises(RuntimeError):
            ar.refinement(vfirst, ar.join(first, separated + bounds(5, precision)))
        subdomain = ar.BoxDomainType([{3: 5}])
        with pytest.raises(ValueError, match="domains"):
            ar.refinement(first, ar.restriction(first, subdomain))
        with pytest.raises(ValueError, match="domains"):
            ar.refinement(vfirst, ar.restriction(vfirst, subdomain))
        with pytest.raises(ValueError, match="result dimensions"):
            ar.refinement(vfirst, ar.join(vfirst, first))
        if raw is ar.FloatMP:
            different = scalar_type.coordinate(domain, 0, ar.MultiplePrecision(256))
            with pytest.raises(ValueError, match="precision"):
                ar.refinement(first, different)
            with pytest.raises(ValueError, match="precision"):
                ar.refinement(vfirst, ar.join(different, different))


def test_physical_native_zero_and_replicated_constructors():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-3: 1}])
    for scalar_type, vector_type, normalized_type, raw, bounds, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.ValidatedVectorMultivariateTaylorFunctionModelDP,
         ar.ValidatedTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.ValidatedVectorMultivariateTaylorFunctionModelMP,
         ar.ValidatedTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelDP,
         ar.ValidatedBoundsTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelMP,
         ar.ValidatedBoundsTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def check_characteristics(patch, expected_type):
            assert type(patch) is expected_type
            assert patch.domain() == domain
            assert patch.argument_size() == 2
            actual_precision = patch.precision()
            assert type(actual_precision) is type(precision)
            if raw is ar.FloatMP:
                assert actual_precision.bits() == precision.bits()

        def check_exact_bounds(value, lower, upper):
            assert value.lower().raw() == raw(ar.exact(lower), precision)
            assert value.upper().raw() == raw(ar.exact(upper), precision)

        point = bounds_vector(2, bounds(5, precision))
        point[1] = bounds(0, precision)
        zero = scalar_type(domain=domain, precision=precision)
        check_characteristics(zero, scalar_type)
        check_exact_bounds(zero(point), 0, 0)
        zeros = vector_type(result_size=3, domain=domain, precision=precision)
        check_characteristics(zeros, vector_type)
        assert len(zeros) == 3
        for value in zeros(point):
            check_exact_bounds(value, 0, 0)

        empty = vector_type(result_size=0, domain=domain, precision=precision)
        check_characteristics(empty, vector_type)
        assert len(empty) == 0

        # The normalized coordinate s0 is 1/2 at the chosen physical point.
        control = ar.GradedSweeperDP(precision, 4) if raw is ar.FloatDP else precision
        native = normalized_type.coordinate(2, 0, control)
        native.set_error(error(raw(ar.exact(0.125), precision)))
        scalar = scalar_type(domain=domain, model=native)
        check_characteristics(scalar, scalar_type)
        check_exact_bounds(scalar(point), 0.375, 0.625)
        native.set_error(error(raw(0, precision)))
        assert scalar.error().raw() == raw(ar.exact(0.125), precision)
        wrong = normalized_type.coordinate(1, 0, control)
        with pytest.raises(ValueError, match="dimensions"):
            scalar_type(domain=domain, model=wrong)

        repeated = vector_type(result_size=3, component=scalar)
        check_characteristics(repeated, vector_type)
        assert len(repeated) == 3
        for value in repeated(point):
            check_exact_bounds(value, 0.375, 0.625)
        scalar.clear()
        check_exact_bounds(scalar(point), 0, 0)
        for value in repeated(point):
            check_exact_bounds(value, 0.375, 0.625)
        repeated[0] = zero
        values = repeated(point)
        check_exact_bounds(values[0], 0, 0)
        check_exact_bounds(values[1], 0.375, 0.625)
        check_exact_bounds(values[2], 0.375, 0.625)

        grade1 = ar.GradedSweeper[raw](precision, 1)
        graded_scalar = scalar_type(domain=domain, sweeper=grade1)
        graded_vector = vector_type(result_size=2, domain=domain, sweeper=grade1)
        coefficient = raw(1, precision) if scalar_type in (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.ValidatedScalarMultivariateTaylorFunctionModelMP) else bounds(1, precision)
        graded_scalar[ar.MultiIndex([1, 0])] = coefficient
        assert (graded_scalar * graded_scalar).degree() <= 1
        component = graded_vector[0]
        component[ar.MultiIndex([1, 0])] = coefficient
        assert (component * component).degree() <= 1


def test_physical_native_named_factories():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-3: 1}])
    for scalar_type, vector_type, raw, bounds, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.ValidatedVectorMultivariateTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.ValidatedVectorMultivariateTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        controls = [dict(precision=precision),
                    dict(sweeper=ar.GradedSweeper[raw](precision, 1))]
        point = bounds_vector(2, bounds(5, precision))
        point[1] = bounds(-2, precision)
        constants = bounds_vector(2, bounds(0, precision))
        constants[0] = bounds(2, 3, precision)
        constants[1] = bounds(-4, -2, precision)

        def check_bounds(actual, lower, upper):
            assert actual.lower().raw() == raw(lower, precision)
            assert actual.upper().raw() == raw(upper, precision)

        for kwargs in controls:
            zero = scalar_type.zero(domain=domain, **kwargs)
            ball = scalar_type.unit_ball(domain=domain, **kwargs)
            constant = scalar_type.constant(domain=domain, value=constants[0], **kwargs)
            coordinate = scalar_type.coordinate(domain=domain, index=0, **kwargs)
            identity = vector_type.identity(domain=domain, **kwargs)
            vector_constant = vector_type.constant(domain=domain, values=constants, **kwargs)
            for patch, expected_type in ((zero, scalar_type), (ball, scalar_type),
                                         (constant, scalar_type), (coordinate, scalar_type),
                                         (identity, vector_type), (vector_constant, vector_type)):
                assert type(patch) is expected_type
                assert patch.domain() == domain
                assert patch.argument_size() == 2
                actual_precision = patch.precision()
                assert type(actual_precision) is type(precision)
                if raw is ar.FloatMP:
                    assert actual_precision.bits() == precision.bits()
            check_bounds(zero(point), 0, 0)
            check_bounds(ball(point), -1, 1)
            assert ball.error().raw() == raw(1, precision)
            check_bounds(constant(point), 2, 3)
            check_bounds(coordinate(point), 5, 5)
            assert len(identity) == len(vector_constant) == 2
            identity_values = identity(point)
            check_bounds(identity_values[0], 5, 5)
            check_bounds(identity_values[1], -2, -2)
            constant_values = vector_constant(point)
            check_bounds(constant_values[0], 2, 3)
            check_bounds(constant_values[1], -4, -2)
            with pytest.raises(ValueError, match="coordinate index"):
                scalar_type.coordinate(domain=domain, index=2, **kwargs)

            # The chosen factory policy must govern subsequent arithmetic.
            # Precision-only factories retain degree two; explicit graded
            # factories remove it and enclose the discarded contribution.
            for component in (coordinate, identity[0]):
                squared = component * component
                expected_degree = 1 if "sweeper" in kwargs else 2
                assert squared.degree() == expected_degree
                actual = squared(point)
                assert actual.lower().raw() <= raw(25, precision)
                assert actual.upper().raw() >= raw(25, precision)


def test_physical_native_generic_function_interoperability():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-3: 1}])
    for scalar_type, vector_type, raw, bounds, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.ValidatedVectorMultivariateTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.ValidatedVectorMultivariateTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.ValidatedVectorMultivariateBoundsTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        # In MP, use a dyadic perturbation below DP resolution at x=5.
        # Exact endpoints detect an accidental DP conversion, not just
        # preservation of the advertised output type.
        delta = bounds(ar.exact(2.0 ** (-80 if raw is ar.FloatMP else -3)), precision)
        x = scalar_type.coordinate(domain, 0, precision)
        y = scalar_type.coordinate(domain, 1, precision)
        first = x + delta
        first.set_error(error(delta.upper().raw()))
        second = y
        vector = ar.join(first, second)
        scalar_function = first.function()
        vector_function = vector.function()
        assert type(scalar_function) is ar.ValidatedScalarMultivariateFunction
        assert type(vector_function) is ar.ValidatedVectorMultivariateFunction
        assert scalar_function.argument_size() == vector_function.argument_size() == 2
        assert vector_function.result_size() == 2
        assert scalar_function.bounded_domain() == domain
        assert vector_function.bounded_domain() == domain
        assert vector_function[0].bounded_domain() == domain
        assert ar.ApproximateScalarMultivariateFunction(scalar_function).bounded_domain() == domain
        approximate_vector = ar.ApproximateVectorMultivariateFunction(vector_function)
        assert approximate_vector.bounded_domain() == domain
        assert approximate_vector[0].bounded_domain() == domain
        effective = ar.EffectiveScalarMultivariateFunction.coordinate(2, 0)
        assert effective.bounded_domain() is None
        assert ar.ApproximateScalarMultivariateFunction(effective).bounded_domain() is None
        assert ar.ValidatedScalarMultivariateFunction(effective).bounded_domain() is None

        def check_bounds(actual, reference):
            assert type(actual) is bounds
            assert actual.lower().raw() == reference.lower().raw()
            assert actual.upper().raw() == reference.upper().raw()
            if raw is ar.FloatMP:
                assert actual.lower().raw().precision().bits() == precision.bits()
                assert actual.upper().raw().precision().bits() == precision.bits()

        for sample_x, sample_y in ((3, -2), (5, 0)):
            point = bounds_vector(2, bounds(sample_x, precision))
            point[1] = bounds(sample_y, precision)
            reference = bounds(sample_x, precision) + bounds(0, 2, precision) * delta
            check_bounds(scalar_function(point), reference)
            values = vector_function(point)
            check_bounds(values[0], reference)
            check_bounds(values[1], bounds(sample_y, precision))

        # Type-erased functions own snapshots, not references to mutable patches.
        first.clear()
        vector[0] = first
        assert scalar_function.bounded_domain() == domain
        assert vector_function.bounded_domain() == domain
        point = bounds_vector(2, bounds(5, precision))
        point[1] = bounds(-2, precision)
        reference = bounds(5, precision) + bounds(0, 2, precision) * delta
        check_bounds(first(point), bounds(0, precision))
        check_bounds(vector(point)[0], bounds(0, precision))
        check_bounds(scalar_function(point), reference)
        check_bounds(vector_function(point)[0], reference)
        outside = bounds_vector(2, bounds(7, precision))
        outside[1] = bounds(-2, precision)
        with pytest.raises(RuntimeError):
            scalar_function(outside)
        with pytest.raises(RuntimeError):
            vector_function(outside)

        # Effective outer functions use native model arithmetic, not
        # a numerical conversion of the inner patch.
        inner = ar.join(x + delta, y)
        a = ar.EffectiveScalarMultivariateFunction.coordinate(2, 0)
        b = ar.EffectiveScalarMultivariateFunction.coordinate(2, 1)
        scalar_outer = a + b
        vector_outer = ar.EffectiveVectorMultivariateFunction([a + b, 2 * a - b])
        scalar_composed = ar.compose(scalar_outer, inner)
        vector_composed = ar.compose(vector_outer, inner)
        for composed, expected_type in ((scalar_composed, scalar_type), (vector_composed, vector_type)):
            assert type(composed) is expected_type
            assert composed.domain() == domain
            if raw is ar.FloatMP:
                assert composed.precision().bits() == precision.bits()
        check_bounds(scalar_composed(point), bounds(3, precision) + delta)
        values = vector_composed(point)
        check_bounds(values[0], bounds(3, precision) + delta)
        check_bounds(values[1], bounds(12, precision) + bounds(2, precision) * delta)
        wrong = ar.EffectiveScalarMultivariateFunction.coordinate(1, 0)
        with pytest.raises(ValueError, match="dimensions"):
            ar.compose(wrong, inner)
        wrong_vector = ar.EffectiveVectorMultivariateFunction([wrong])
        with pytest.raises(ValueError, match="dimensions"):
            ar.compose(wrong_vector, inner)


def test_physical_native_interval_construction_and_evaluation():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-1: 1}])
    for scalar_type, vector_type, normalized_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelDP,
         ar.ValidatedIntervalTaylorModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPUpperInterval, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP,
         ar.ValidatedIntervalTaylorModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPUpperInterval, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def check(actual, lower, upper):
            assert type(actual) is interval
            enclosed = ar.cast_singleton(actual)
            assert enclosed.lower().raw() == raw(ar.exact(lower), precision)
            assert enclosed.upper().raw() == raw(ar.exact(upper), precision)
            if raw is ar.FloatMP:
                assert enclosed.lower().raw().precision().bits() == precision.bits()
                assert enclosed.upper().raw().precision().bits() == precision.bits()

        point = bounds_vector(2, bounds(5, precision))
        point[1] = bounds(ar.exact(-0.5), precision)
        native_point = [interval(point[0]), interval(point[1])]
        scalar = scalar_type.coordinate(domain=domain, index=0, precision=precision)
        vector = vector_type.identity(domain=domain, precision=precision)
        for patch in (scalar, vector):
            assert patch.domain() == domain
            assert patch.argument_size() == 2
            assert type(patch.precision()) is type(precision)
            if raw is ar.FloatMP:
                assert patch.precision().bits() == precision.bits()
            assert not hasattr(patch, "function")

        assert len(vector) == vector.result_size() == 2
        assert type(vector[0]) is scalar_type
        assert type(scalar.model()) is normalized_type
        assert scalar.degree() == 1
        for actual in (scalar(point), ar.evaluate(scalar, point), scalar.evaluate_native(native_point)):
            check(actual, 5, 5)
        for actual in (vector(point), ar.evaluate(vector, point), vector.evaluate_native(native_point)):
            assert type(actual) is list
            assert len(actual) == 2
            check(actual[0], 5, 5)
            check(actual[1], -0.5, -0.5)
        check(vector[1](point), -0.5, -0.5)
        native_box = [interval(bounds(4, 5, precision)), native_point[1]]
        check(scalar.evaluate_native(native_box), 4, 5)

        grad = ar.checked_gradient(scalar, point)
        jacobian = ar.checked_jacobian(vector, point)
        for row in builtins.range(2):
            expected = raw(int(row == 0), precision)
            assert grad[row].lower().raw() <= expected <= grad[row].upper().raw()
            for column in builtins.range(2):
                expected = raw(int(row == column), precision)
                assert jacobian[row, column].lower().raw() <= expected <= jacobian[row, column].upper().raw()

        normalized = normalized_type.coordinate(2, 0, precision)
        reconstructed = scalar_type(domain=domain, model=normalized)
        check(reconstructed(point), 0.5, 0.5)
        normalized.set_error(error(raw(ar.exact(0.125), precision)))
        check(reconstructed(point), 0.5, 0.5)
        zero = scalar_type(domain=domain, precision=precision)
        check(zero(point), 0, 0)
        uncertain = scalar_type.constant(domain=domain, value=interval(bounds(2, 3, precision)), precision=precision)
        check(uncertain(point), 2, 3)
        repeated = vector_type(result_size=2, component=uncertain)
        for value in repeated(point):
            check(value, 2, 3)
        uncertain.set_error(error(raw(ar.exact(0.125), precision)))
        check(uncertain(point), 1.875, 3.125)
        for value in repeated(point):
            check(value, 2, 3)
        with pytest.raises(ValueError):
            ar.checked_gradient(uncertain, point)
        with pytest.raises(IndexError):
            vector[2]

        outside = bounds_vector(2, bounds(7, precision))
        outside[1] = bounds(0, precision)
        wrong_size = bounds_vector(1, bounds(5, precision))
        for patch in (scalar, vector):
            for invalid in (outside, wrong_size):
                with pytest.raises(RuntimeError):
                    patch(invalid)
            with pytest.raises(RuntimeError):
                patch.evaluate_native([interval(outside[0]), interval(outside[1])])
            with pytest.raises(RuntimeError):
                patch.evaluate_native(native_point[:1])
        if raw is ar.FloatMP:
            delta = bounds(ar.exact(2.0 ** -80), precision)
            shifted = interval(bounds(5, precision) + delta)
            expected = bounds(5, precision) + delta
            actual = scalar.evaluate_native([shifted, native_point[1]])
            assert type(actual) is interval
            enclosed = ar.cast_singleton(actual)
            assert enclosed.lower().raw() == expected.lower().raw()
            assert enclosed.upper().raw() == expected.upper().raw()
            other = ar.MultiplePrecision(256)
            with pytest.raises(ValueError, match="precision"):
                scalar.evaluate_native([interval(bounds(5, other)), native_point[1]])


def test_physical_interval_arithmetic_and_lifecycle():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, vector_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def native(lower, upper=None):
            return interval(bounds(ar.exact(lower), precision) if upper is None else
                            bounds(ar.exact(lower), ar.exact(upper), precision))

        def check(value, lower, upper, exact=False):
            assert type(value) is interval
            enclosure = ar.cast_singleton(value)
            lo = raw(ar.exact(lower), precision)
            hi = raw(ar.exact(upper), precision)
            assert enclosure.lower().raw() <= lo
            assert enclosure.upper().raw() >= hi
            if exact:
                assert enclosure.lower().raw() == lo
                assert enclosure.upper().raw() == hi
            if raw is ar.FloatMP:
                assert enclosure.lower().raw().precision().bits() == precision.bits()
                assert enclosure.upper().raw().precision().bits() == precision.bits()

        x = scalar_type.coordinate(domain, 0, precision)
        point = bounds_vector(1, bounds(5, precision))
        uncertain = native(2, 3)
        s = (x - native(4)) / native(2)
        for result, lo, hi in (
            (-x, -5, -5), (x + x, 10, 10), (x - x, 0, 0),
            (x * x, 25, 25), (x / x, 1, 1),
            (x + uncertain, 7, 8), (uncertain + x, 7, 8),
            (x - uncertain, 2, 3), (uncertain - x, -3, -2),
            (x * uncertain, 10, 15), (uncertain * x, 10, 15),
            (x / native(2), 2.5, 2.5), (native(2) / x, 0.4, 0.4),
        ):
            assert type(result) is scalar_type
            assert result.domain() == domain
            # 2/5 is not a dyadic: use an outward numeric reference.
            if lo == hi == 0.4:
                reference = bounds(2, precision) / bounds(5, precision)
                enclosed = ar.cast_singleton(result(point))
                assert enclosed.lower().raw() <= reference.lower().raw()
                assert enclosed.upper().raw() >= reference.upper().raw()
            else:
                check(result(point), lo, hi)
        assert s.degree() == 1

        # The physical coordinate has normalized coefficients 4 + 2*s.
        constant, linear, quadratic = (ar.MultiIndex([k]) for k in (0, 1, 2))
        check(x[constant], 4, 4, exact=True)
        check(x[linear], 2, 2, exact=True)
        count = x.number_of_nonzeros()
        check(x[quadratic], 0, 0, exact=True)
        assert x.number_of_nonzeros() == count
        model = scalar_type(x)
        model[quadratic] = uncertain
        model.set_error(error(raw(ar.exact(0.125), precision)))
        check(model[quadratic], 2, 3, exact=True)
        check(model(point), 5.375, 5.875)
        check(x[quadratic], 0, 0, exact=True)
        with pytest.raises(ValueError):
            model[ar.MultiIndex([0, 0])] = uncertain
        if raw is ar.FloatMP:
            other = ar.MultiplePrecision(256)
            with pytest.raises(ValueError):
                model[quadratic] = interval(bounds(2, 3, other))
        check(model[quadratic], 2, 3, exact=True)

        vector = vector_type(result_size=2, component=model)
        vector[1] = -x
        for result, expected in (
            (-vector, ((-5.875, -5.375), (5, 5))),
            (vector + vector, ((10.75, 11.75), (-10, -10))),
            (vector - vector, ((-0.5, 0.5), (0, 0))),
            (vector * native(2), ((10.75, 11.75), (-10, -10))),
            (native(2) * vector, ((10.75, 11.75), (-10, -10))),
            (vector / native(2), ((2.6875, 2.9375), (-2.5, -2.5))),
        ):
            assert type(result) is vector_type
            assert result.domain() == domain
            for value, (lo, hi) in zip(result(point), expected):
                check(value, lo, hi)
        with pytest.raises(IndexError):
            vector[2] = model
        with pytest.raises(ValueError):
            vector[0] = scalar_type.coordinate(ar.BoxDomainType([{3: 5}]), 0, precision)

        # Explicit policies preserve the enclosure and the physical domain.
        grade1 = ar.GradedSweeper[raw](precision, 1)
        grade4 = ar.GradedSweeper[raw](precision, 4)
        graded = scalar_type.coordinate(domain, 0, sweeper=grade4)
        graded_vector = vector_type.identity(domain, sweeper=grade4)
        assert (graded * graded).degree() == (graded_vector[0] * graded_vector[0]).degree() == 2
        polynomial = graded * graded
        pair = ar.join(polynomial, -polynomial)
        once = scalar_type(polynomial)
        vonce = vector_type(pair)
        once.simplify(grade1)
        vonce.simplify(grade1)
        assert once.degree() == vonce[0].degree() == vonce[1].degree() == 1
        assert once.properties().hard_degree_cap() == vonce.properties().hard_degree_cap() == 4
        check(once(point), 25, 25)
        check(vonce(point)[0], 25, 25)
        check(vonce(point)[1], -25, -25)
        polynomial.set_properties(grade1)
        pair.set_properties(grade1)
        polynomial.simplify()
        pair.simplify()
        assert polynomial.degree() == pair[0].degree() == pair[1].degree() == 1
        assert (polynomial * polynomial).degree() <= 1
        assert (pair[0] * pair[0]).degree() <= 1
        assert polynomial.domain() == pair.domain() == domain
        check(polynomial(point), 25, 25)
        check(pair(point)[0], 25, 25)
        check(pair(point)[1], -25, -25)
        if raw is ar.FloatMP:
            wrong_policy = ar.GradedSweeperMP(ar.MultiplePrecision(256), 1)
            for patch in (polynomial, pair):
                for method in (patch.set_properties, patch.simplify):
                    with pytest.raises(ValueError, match="precision"):
                        method(wrong_policy)
                assert patch.precision().bits() == 128

        # Independent zero creation, stored-policy simplification and
        # explicit remainder removal preserve native coefficient uncertainty.
        zero = model.create_zero()
        check(zero(point), 0, 0, exact=True)
        simplified = scalar_type(model)
        simplified.simplify()
        check(simplified(point), 5.375, 5.875)
        vcopy = vector_type(vector)
        vcopy.simplify()
        check(vcopy(point)[0], 5.375, 5.875)
        simplified.clobber()
        vcopy.clobber()
        check(simplified(point), 5.5, 5.75, exact=True)
        check(vcopy(point)[0], 5.5, 5.75, exact=True)
        check(model(point), 5.375, 5.875)
        check(vector(point)[0], 5.375, 5.875)
        model.clear()
        check(model(point), 0, 0, exact=True)
        check(vector(point)[0], 5.375, 5.875)


def test_physical_interval_elementary_and_bounding():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    subbox = ar.BoxDomainType([{3: 5}])
    for scalar_type, vector_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def native(value):
            return interval(bounds(ar.exact(value), precision))

        def check(actual, reference):
            assert type(actual) is interval
            enclosure = ar.cast_singleton(actual)
            assert enclosure.lower().raw() <= reference.lower().raw()
            assert enclosure.upper().raw() >= reference.upper().raw()
            if raw is ar.FloatMP:
                assert enclosure.lower().raw().precision().bits() == precision.bits()
                assert enclosure.upper().raw().precision().bits() == precision.bits()

        x = scalar_type.coordinate(domain, 0, sweeper=ar.GradedSweeper[raw](precision, 2))
        centered = (x - native(4)) / native(8)
        positive = centered + native(1)
        for argument in (centered, positive):
            argument.set_error(error(raw(ar.exact(1/64), precision)))
        for operation, argument, offset in (
            (ar.sqr, centered, 0), (ar.rec, positive, 1),
            (ar.exp, centered, 0), (ar.log, positive, 1),
            (ar.sqrt, positive, 1), (ar.sin, centered, 0),
            (ar.cos, centered, 0), (ar.tan, centered, 0),
            (ar.tanh, centered, 0), (ar.asin, centered, 0),
            (ar.acos, centered, 0), (ar.atan, centered, 0),
            (ar.sigmoid, centered, 0), (ar.softplus, centered, 0),
            (ar.abs, centered, 0), (builtins.abs, centered, 0),
        ):
            result = operation(argument)
            assert type(result) is scalar_type
            assert result.domain() == domain
            for sample in (3, 4, 5):
                midpoint = offset + (sample - 4) / 8
                input_bounds = bounds(ar.exact(midpoint - 1/64),
                                      ar.exact(midpoint + 1/64), precision)
                reference = ar.abs(input_bounds) if operation is builtins.abs else operation(input_bounds)
                check(result(bounds_vector(1, bounds(sample, precision))), reference)
            assert argument.error().raw() == raw(ar.exact(1/64), precision)
        zero = scalar_type.zero(domain, precision)
        for operation in (ar.min, ar.max):
            left = operation(centered, zero)
            right = operation(zero, centered)
            for sample in (3, 4, 5):
                midpoint = (sample - 4) / 8
                reference = bounds(ar.exact(midpoint - 1/64), ar.exact(midpoint + 1/64), precision)
                point = bounds_vector(1, bounds(sample, precision))
                check(left(point), operation(reference, bounds(0, precision)))
                check(right(point), operation(bounds(0, precision), reference))
        for exponent, expected in ((-2, 1/16), (-1, 1/4), (0, 1), (3, 64)):
            point = bounds_vector(1, bounds(4, precision))
            check(ar.pow(x, exponent)(point), bounds(ar.exact(expected), precision))
            check((x ** exponent)(point), bounds(ar.exact(expected), precision))

        # Exact polynomial s^2 on [-1,1], with uniform error 1/8.
        # Its true range is [-1/8,9/8]; restricting x to [3,5]
        # gives s in [-1/2,1/2] and range [-1/8,3/8].
        s = (x - native(4)) / native(2)
        polynomial = s * s
        polynomial.set_error(error(raw(ar.exact(1/8), precision)))
        vector = vector_type(result_size=2, component=polynomial)
        vector[1] = -polynomial
        native_method = ar.BoundingMethod.Taylor
        bernstein = ar.BoundingMethod.Bernstein
        combined = ar.BoundingPolicy([ar.BoundingMethod.Taylor, ar.BoundingMethod.Bernstein])
        for box, reference in ((domain, bounds(ar.exact(-1/8), ar.exact(9/8), precision)),
                               (subbox, bounds(ar.exact(-1/8), ar.exact(3/8), precision))):
            for method, depth in ((native_method, 0), (bernstein, 0),
                                  (bernstein, 2), (combined, 2)):
                actual = polynomial.range(box, method, depth)
                check(actual, reference)
                result = vector.range(box, method, depth)
                assert type(result) is list and len(result) == 2
                check(result[0], reference)
                check(result[1], -reference)
                if method is combined:
                    enclosed = ar.cast_singleton(actual)
                    assert enclosed.lower().raw() == reference.lower().raw()
                    assert enclosed.upper().raw() == reference.upper().raw()
        for patch in (polynomial, vector):
            with pytest.raises(ValueError):
                patch.range(native_method, 1)
            with pytest.raises(RuntimeError):
                patch.range(ar.BoxDomainType([{1: 5}]), bernstein)
            with pytest.raises(RuntimeError):
                patch.range(ar.BoxDomainType([{2: 6}, {-1: 1}]), combined)
        check(polynomial.range(), bounds(ar.exact(-1/8), ar.exact(9/8), precision))
        check(vector.range()[0], bounds(ar.exact(-1/8), ar.exact(9/8), precision))
        assert polynomial.error().raw() == raw(ar.exact(1/8), precision)


def test_physical_interval_structure_and_calculus():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-1: 1}])
    left_domain = ar.BoxDomainType([{2: 4}, {-1: 1}])
    right_domain = ar.BoxDomainType([{4: 6}, {-1: 1}])
    for scalar_type, vector_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def native(lo, hi=None):
            return interval(bounds(ar.exact(lo), precision) if hi is None else
                            bounds(ar.exact(lo), ar.exact(hi), precision))

        def point(*values):
            result = bounds_vector(len(values), bounds(0, precision))
            for k, value in enumerate(values):
                result[k] = bounds(ar.exact(value), precision)
            return result

        def check(actual, lo, hi=None):
            assert type(actual) is interval
            enclosure = ar.cast_singleton(actual)
            assert enclosure.lower().raw() <= raw(ar.exact(lo), precision)
            assert enclosure.upper().raw() >= raw(ar.exact(lo if hi is None else hi), precision)
            if raw is ar.FloatMP:
                assert enclosure.lower().raw().precision().bits() == precision.bits()
                assert enclosure.upper().raw().precision().bits() == precision.bits()

        x = scalar_type.coordinate(domain, 0, precision)
        y = scalar_type.coordinate(domain, 1, precision)
        scalar = x * y
        vector = ar.join(x, scalar)
        sample = point(5, -0.5)
        assert type(vector) is vector_type
        assert type(scalar) is scalar_type
        for model in (scalar, vector):
            left, right = ar.split(model, 0)
            assert type(left) is type(right) is type(model)
            assert left.domain() == left_domain
            assert right.domain() == right_domain
            restricted = model.restriction(right_domain)
            assert restricted.domain() == right_domain
            for actual, expected in ((left(point(3, -0.5)), -1.5),
                                     (right(sample), -2.5), (restricted(sample), -2.5),
                                     (ar.restriction(model, right_domain)(sample), -2.5)):
                check(actual if type(model) is scalar_type else actual[1], expected)
            with pytest.raises(ValueError):
                ar.split(model, 2)
            with pytest.raises(RuntimeError):
                model.restriction(ar.BoxDomainType([{1: 6}, {-1: 1}]))

            fixed = ar.partial_evaluate(model, 1, native(-0.5))
            assert fixed.domain() == ar.BoxDomainType([{2: 6}])
            actual = fixed(point(5))
            check(actual if type(model) is scalar_type else actual[1], -2.5)
            uncertain = ar.partial_evaluate(model, 1, native(-0.5, 0.5))
            actual = uncertain(point(5))
            check(actual if type(model) is scalar_type else actual[1], -2.5, 2.5)
            with pytest.raises(ValueError):
                ar.partial_evaluate(model, 2, native(0))
            with pytest.raises(ValueError):
                ar.antiderivative(model, 2)

            for primitive in (ar.antiderivative(model, 0), ar.antiderivative(model, 0, native(4))):
                assert primitive.domain() == domain
                actual = primitive(sample)
                check(actual if type(model) is scalar_type else actual[1], -2.25)
                if type(model) is vector_type:
                    check(actual[0], 4.5)
            anchored = ar.antiderivative(model, 0, native(3))
            actual = anchored(sample)
            check(actual if type(model) is scalar_type else actual[1], -4)
            before = ar.BoxDomainType([{10: 12}])
            after = ar.BoxDomainType([{7: 9}])
            embedded = ar.embed(before, model, after)
            assert embedded.domain() == ar.BoxDomainType([{10: 12}, {2: 6}, {-1: 1}, {7: 9}])
            actual = embedded(point(11, 5, -0.5, 8))
            check(actual if type(model) is scalar_type else actual[1], -2.5)
            for derivative in (ar.polynomial_derivative(model, 0), ar.checked_derivative(model, 0)):
                actual = derivative(sample)
                check(actual if type(model) is scalar_type else actual[1], -0.5)
                if type(model) is vector_type:
                    check(actual[0], 1)

        first = scalar_type.coordinate(ar.BoxDomainType([{2: 6}]), 0, precision)
        second = scalar_type.coordinate(ar.BoxDomainType([{-1: 1}]), 0, precision)
        for product, expected in (
            (ar.combine(first, second), (5, -0.5)),
            (ar.combine(first, ar.join(second, second)), (5, -0.5, -0.5)),
            (ar.combine(ar.join(first, first), second), (5, 5, -0.5)),
            (ar.combine(ar.join(first, first), ar.join(second, second)), (5, 5, -0.5, -0.5)),
        ):
            assert type(product) is vector_type
            assert product.domain() == domain
            assert len(product) == len(expected)
            for actual, reference in zip(product(sample), expected):
                check(actual, reference)
        for joined, expected in (
            (ar.join(x, vector), (5, 5, -2.5)),
            (ar.join(vector, x), (5, -2.5, 5)),
            (ar.join(vector, vector), (5, -2.5, 5, -2.5)),
        ):
            assert len(joined) == len(expected)
            for actual, reference in zip(joined(sample), expected):
                check(actual, reference)

        # The checked derivative excludes both uniform and coefficient
        # uncertainty; the polynomial derivative is not such a certificate.
        for gradient in (ar.polynomial_gradient(scalar, sample), ar.checked_gradient(scalar, sample)):
            for k, reference in enumerate((-0.5, 5)):
                assert gradient[k].lower().raw() <= raw(ar.exact(reference), precision) <= gradient[k].upper().raw()
        for jacobian in (ar.polynomial_jacobian(vector, sample), ar.checked_jacobian(vector, sample)):
            for row, references in enumerate(((1, 0), (-0.5, 5))):
                for column, reference in enumerate(references):
                    assert jacobian[row, column].lower().raw() <= raw(ar.exact(reference), precision) <= jacobian[row, column].upper().raw()
        uncertain = scalar_type(scalar)
        uncertain.set_error(error(raw(ar.exact(1/8), precision)))
        for model in (uncertain, ar.join(x, uncertain)):
            with pytest.raises(ValueError):
                ar.checked_derivative(model, 0)
            actual = ar.polynomial_derivative(model, 0)(sample)
            check(actual if type(model) is scalar_type else actual[1], -0.5)
        uncertain.clobber()
        uncertain[ar.MultiIndex([0, 0])] = native(0, 1)
        with pytest.raises(ValueError):
            ar.checked_derivative(uncertain, 0)
        if raw is ar.FloatMP:
            other = interval(bounds(0, ar.MultiplePrecision(256)))
            with pytest.raises(ValueError, match="precision"):
                ar.partial_evaluate(scalar, 1, other)
            with pytest.raises(ValueError, match="precision"):
                ar.antiderivative(vector, 1, other)


def test_physical_interval_checked_composition():
    import pytest
    import pyariadne_function as ar

    source = ar.BoxDomainType([{2: 6}])
    target = ar.BoxDomainType([{-2: 2}])
    for scalar_type, vector_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def native(lo, hi=None):
            return interval(bounds(ar.exact(lo), precision) if hi is None else
                            bounds(ar.exact(lo), ar.exact(hi), precision))

        x = scalar_type.coordinate(source, 0, precision)
        y = scalar_type.coordinate(target, 0, precision)
        inner_scalar = (x - native(4)) / native(2)
        inner_scalar.set_error(error(raw(ar.exact(1/8), precision)))
        inner = vector_type(result_size=1, component=inner_scalar)
        outer = y * native(2, 3) + native(1)
        outer.set_error(error(raw(ar.exact(1/16), precision)))
        outer_vector = ar.join(outer, -outer)
        scalar_result = ar.compose(outer, inner)
        vector_result = ar.compose(outer_vector, inner)
        assert type(scalar_result) is scalar_type
        assert type(vector_result) is vector_type
        assert scalar_result.domain() == vector_result.domain() == source
        for sample in (2, 3, 4, 5, 6):
            center = (sample - 4) / 2
            reference = (bounds(2, 3, precision) *
                         bounds(ar.exact(center - 1/8), ar.exact(center + 1/8), precision)
                         + bounds(ar.exact(15/16), ar.exact(17/16), precision))
            point = bounds_vector(1, bounds(sample, precision))
            for actual, expected in ((scalar_result(point), reference),
                                     (vector_result(point)[0], reference),
                                     (vector_result(point)[1], -reference)):
                assert type(actual) is interval
                enclosed = ar.cast_singleton(actual)
                assert enclosed.lower().raw() <= expected.lower().raw()
                assert enclosed.upper().raw() >= expected.upper().raw()
                if raw is ar.FloatMP:
                    assert enclosed.lower().raw().precision().bits() == precision.bits()
        assert outer.error().raw() == raw(ar.exact(1/16), precision)
        assert inner[0].error().raw() == raw(ar.exact(1/8), precision)
        outside = vector_type(result_size=1, component=x)
        wrong_shape = ar.join(inner_scalar, inner_scalar)
        for outer_patch in (outer, outer_vector):
            with pytest.raises(RuntimeError):
                ar.compose(outer_patch, outside)
            with pytest.raises(ValueError, match="dimensions"):
                ar.compose(outer_patch, wrong_shape)
            if raw is ar.FloatMP:
                other = ar.MultiplePrecision(256)
                different = vector_type.identity(source, other)
                with pytest.raises(ValueError, match="precision"):
                    ar.compose(outer_patch, different)


def test_physical_interval_common_selection_relations():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, vector_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def native(lo, hi=None):
            return interval(bounds(ar.exact(lo), precision) if hi is None else
                            bounds(ar.exact(lo), ar.exact(hi), precision))

        def constant(lo, hi=None):
            return scalar_type.constant(domain, native(lo, hi), precision)

        def point(value):
            return bounds_vector(1, bounds(value, precision))

        def check(actual, lo, hi=None, exact=False):
            assert type(actual) is interval
            enclosure = ar.cast_singleton(actual)
            lower = raw(ar.exact(lo), precision)
            upper = raw(ar.exact(lo if hi is None else hi), precision)
            assert enclosure.lower().raw() <= lower
            assert enclosure.upper().raw() >= upper
            if exact:
                assert enclosure.lower().raw() == lower
                assert enclosure.upper().raw() == upper
            if raw is ar.FloatMP:
                assert enclosure.lower().raw().precision().bits() == precision.bits()
                assert enclosure.upper().raw().precision().bits() == precision.bits()

        x = scalar_type.coordinate(domain, 0, precision)
        s = (x - native(4)) / native(2)
        narrow = s + native(1, 2)
        wide = s + native(1.5)
        wide.set_error(error(raw(1, precision)))
        vnarrow, vwide = ar.join(x, narrow), ar.join(x, wide)
        for first, second, patch_type in ((narrow, wide, scalar_type),
                                          (vnarrow, vwide, vector_type)):
            assert ar.same(first, patch_type(first))
            assert not ar.same(first, second)
            assert ar.refines(first, second)
            assert not ar.refines(second, first)
            assert not ar.inconsistent(first, second)
            assert not ar.inconsistent(second, first)
            for a, b in ((first, second), (second, first)):
                result = ar.refinement(a, b)
                assert type(result) is patch_type
                assert result.domain() == domain
                actual = result(point(5))
                check(actual if patch_type is scalar_type else actual[1], 1.5, 2.5)

        first, second = constant(0, 4), constant(2, 6)
        for a, b in ((first, second), (second, first)):
            result = ar.refinement(a, b)
            check(result(point(3)), 2, 4, exact=True)
            result_vector = ar.refinement(ar.join(a, -a), ar.join(b, -b))
            assert type(result_vector) is vector_type
            check(result_vector(point(5))[0], 2, 4, exact=True)
            check(result_vector(point(5))[1], -4, -2, exact=True)
        assert not ar.inconsistent(first, constant(4, 5))
        assert ar.inconsistent(first, constant(5, 6))

        # Incompatibility at the normalized origin excludes a common
        # total selection, even though the images touch at x=6.
        one = constant(1)
        check(s(point(6)), 1, exact=True)
        check(one(point(6)), 1, exact=True)
        assert ar.inconsistent(s, one)
        assert ar.inconsistent(one, s)
        assert ar.inconsistent(ar.join(x, s), ar.join(x, one))
        with pytest.raises(RuntimeError):
            ar.refinement(s, one)
        with pytest.raises(RuntimeError):
            ar.refinement(ar.join(x, s), ar.join(x, one))

        # The uniform error is not an independent coefficient error.
        cubic = s * s * s - s
        band = constant(0)
        band.set_error(error(raw(ar.exact(0.5), precision)))
        for a, b in ((cubic, band), (band, cubic)):
            result = ar.refinement(a, b)
            for sample in (2, 3, 4, 5, 6):
                normalized = (sample - 4) / 2
                check(result(point(sample)), normalized ** 3 - normalized)
        assert band.error().raw() == raw(ar.exact(0.5), precision)

        subdomain = ar.BoxDomainType([{3: 5}])
        with pytest.raises(ValueError, match="domains"):
            ar.refinement(narrow, narrow.restriction(subdomain))
        with pytest.raises(ValueError, match="result dimensions"):
            ar.refinement(vnarrow, ar.join(vnarrow, x))
        for predicate in (ar.refines, ar.inconsistent):
            with pytest.raises(ValueError, match="result dimensions"):
                predicate(vnarrow, ar.join(vnarrow, x))
        if raw is ar.FloatMP:
            other = scalar_type.coordinate(domain, 0, ar.MultiplePrecision(256))
            assert not ar.same(x, other)
            for relation in (ar.refines, ar.inconsistent, ar.refinement):
                with pytest.raises(ValueError, match="precision"):
                    relation(x, other)

def test_physical_vector_scaling_by_scalar_patch():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, None, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, None, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, None, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def native(lower, upper):
            value = bounds(ar.exact(lower), ar.exact(upper), precision)
            return interval(value) if interval is not None else value

        def check(actual, reference):
            if interval is not None:
                assert type(actual) is interval
                actual = ar.cast_singleton(actual)
            assert type(actual) is bounds
            assert actual.lower().raw() <= reference.lower().raw()
            assert actual.upper().raw() >= reference.upper().raw()
            if raw is ar.FloatMP:
                assert actual.lower().raw().precision().bits() == precision.bits()
                assert actual.upper().raw().precision().bits() == precision.bits()

        x = scalar_type.coordinate(domain, 0, precision)
        factor = scalar_type(x)
        factor.set_error(error(raw(ar.exact(1/8), precision)))
        if interval is not None:
            factor = factor + native(1, 2)
        vector = ar.join(x, -x)
        original_factor = scalar_type(factor)
        original_vector = type(vector)(vector)
        for result, quotient in ((vector * factor, False),
                                 (factor * vector, False),
                                 (vector / factor, True)):
            assert type(result) is type(vector)
            assert result.domain() == domain
            assert result.result_size() == 2
            for sample in (3, 4, 5):
                point = bounds_vector(1, bounds(sample, precision))
                center = bounds(sample, precision)
                multiplier = bounds(ar.exact(sample - 1/8),
                                    ar.exact(sample + 1/8), precision)
                if interval is not None:
                    multiplier = multiplier + bounds(1, 2, precision)
                actual = result(point)
                for component, reference in ((0, center), (1, -center)):
                    check(actual[component], reference / multiplier if quotient
                          else reference * multiplier)

        # The native vector operation restricts overlapping physical domains.
        overlapping = scalar_type.coordinate(ar.BoxDomainType([{4: 8}]), 0, precision)
        restricted = vector * overlapping
        assert restricted.domain() == ar.BoxDomainType([{4: 6}])
        check(restricted(bounds_vector(1, bounds(5, precision)))[0], bounds(25, precision))
        wrong_dimension = scalar_type.coordinate(
            ar.BoxDomainType([{2: 6}, {-1: 1}]), 0, precision)
        with pytest.raises(ValueError, match="dimensions"):
            vector * wrong_dimension
        if raw is ar.FloatMP:
            wrong_precision = scalar_type.coordinate(domain, 0, ar.MultiplePrecision(256))
            for operation in (lambda: vector * wrong_precision,
                              lambda: wrong_precision * vector,
                              lambda: vector / wrong_precision):
                with pytest.raises(ValueError, match="precision"):
                    operation()
        assert ar.same(factor, original_factor)
        assert ar.same(vector, original_vector)

def test_physical_interval_norm_and_codomain():
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-1: 1}])
    for scalar_type, vector_type, raw, bounds, interval, error, precision in (
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval, ar.FloatDPError,
         ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval, ar.FloatMPError,
         ar.MultiplePrecision(128)),
    ):
        def check_norm(patch, expected):
            actual = ar.norm(patch).raw()
            assert actual == expected
            if raw is ar.FloatMP:
                assert actual.precision().bits() == precision.bits()

        x = scalar_type.coordinate(domain, 0, precision)
        identity = vector_type.identity(domain, precision)
        check_norm(x, raw(6, precision))
        check_norm(identity, raw(6, precision))
        assert x.codomain() == domain[0]
        assert identity.codomain() == domain

        # A constant interval contributes its maximum magnitude, not
        # its midpoint, and the independent uniform error adds to it.
        uncertain = scalar_type.constant(domain, interval(bounds(-3, 2, precision)), precision)
        uncertain.set_error(error(raw(ar.exact(1/8), precision)))
        before = scalar_type(uncertain)
        vector = ar.join(uncertain, -uncertain)
        expected = raw(ar.exact(25/8), precision)
        check_norm(uncertain, expected)
        check_norm(vector, expected)
        enclosure = ar.BoxDomainType([
            {ar.exact(-25/8): ar.exact(17/8)},
            {ar.exact(-17/8): ar.exact(25/8)},
        ])
        assert uncertain.codomain() == enclosure[0]
        assert vector.codomain() == enclosure
        assert ar.same(uncertain, before)

        empty = vector_type(result_size=0, domain=domain, precision=precision)
        check_norm(empty, raw(0, precision))
        assert empty.codomain().dimension() == 0
        assert empty.range() == []

        if raw is ar.FloatMP:
            # The DP codomain is deliberately less precise than range()
            # and norm(). It must still be outward at a sub-DP gap.
            native_value = bounds(1, precision) + bounds(ar.exact(2.0 ** -80), precision)
            shifted = scalar_type.constant(domain, interval(native_value), precision)
            check_norm(shifted, native_value.upper().raw())
            native_range = ar.cast_singleton(shifted.range())
            assert native_range.lower().raw() == native_value.lower().raw()
            assert native_range.upper().raw() == native_value.upper().raw()
            outward_box = ar.BoxDomainType([
                {ar.exact(1.0): ar.exact(1 + 2.0 ** -52)},
                {ar.exact(-1 - 2.0 ** -52): ar.exact(-1.0)},
            ])
            assert shifted.codomain() == outward_box[0]
            shifted_vector = ar.join(shifted, -shifted)
            check_norm(shifted_vector, native_value.upper().raw())
            assert shifted_vector.codomain() == outward_box

def test_physical_interval_vector_constant_factory():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-3: 1}])
    for scalar_type, vector_type, raw, bounds, interval, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def check(actual, reference):
            assert type(actual) is interval
            enclosure = ar.cast_singleton(actual)
            assert enclosure.lower().raw() == reference.lower().raw()
            assert enclosure.upper().raw() == reference.upper().raw()
            if raw is ar.FloatMP:
                assert enclosure.lower().raw().precision().bits() == precision.bits()
                assert enclosure.upper().raw().precision().bits() == precision.bits()

        controls = [dict(precision=precision),
                    dict(sweeper=ar.GradedSweeper[raw](precision, 1))]
        point = bounds_vector(2, bounds(5, precision))
        point[1] = bounds(-2, precision)
        second_point = bounds_vector(2, bounds(2, precision))
        second_point[1] = bounds(1, precision)
        references = [bounds(2, 3, precision), bounds(-4, -2, precision),
                      bounds(0, precision)]
        if raw is ar.FloatMP:
            references.append(bounds(1, precision) + bounds(ar.exact(2.0 ** -80), precision))

        for kwargs in controls:
            values = [interval(reference) for reference in references]
            patch = vector_type.constant(domain=domain, values=values, **kwargs)
            assert type(patch) is vector_type
            assert patch.domain() == domain
            assert patch.argument_size() == 2
            assert patch.result_size() == len(references)
            assert type(patch.precision()) is type(precision)
            if raw is ar.FloatMP:
                assert patch.precision().bits() == precision.bits()
            values[0] = interval(bounds(99, precision))
            for actual_values in (patch(point), patch(second_point),
                                  patch.evaluate_native([interval(point[0]), interval(point[1])]),
                                  patch.range()):
                assert type(actual_values) is list
                assert len(actual_values) == len(references)
                for actual, reference in zip(actual_values, references):
                    check(actual, reference)
            for component_index, reference in enumerate(references):
                component = patch[component_index]
                assert type(component) is scalar_type
                assert component.degree() == 0
                assert component.error().raw() == raw(0, precision)
                check(component[ar.MultiIndex([0, 0])], reference)

            # The sequence can be empty without losing its characteristics.
            empty = vector_type.constant(domain=domain, values=[], **kwargs)
            assert empty.domain() == domain
            assert empty.result_size() == 0
            assert type(empty.precision()) is type(precision)
            if raw is ar.FloatMP:
                assert empty.precision().bits() == precision.bits()
            assert empty(point) == []
            assert empty.range() == []

            component = patch[0]
            component[ar.MultiIndex([1, 0])] = interval(bounds(1, precision))
            assert (component * component).degree() <= (1 if "sweeper" in kwargs else 2)
            if raw is ar.FloatMP:
                different = ar.MultiplePrecision(256)
                with pytest.raises(ValueError, match="precision"):
                    vector_type.constant(domain=domain,
                                         values=[interval(bounds(1, different))], **kwargs)

def test_physical_interval_linear_image():
    import pytest
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}, {-3: 1}])
    for scalar_type, vector_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelDP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelDP,
         ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP,
         ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP,
         ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def native(lower, upper=None):
            value = bounds(lower, precision) if upper is None else bounds(lower, upper, precision)
            return interval(value)

        def check(actual, reference, exact=False):
            assert type(actual) is interval
            enclosure = ar.cast_singleton(actual)
            assert enclosure.lower().raw() <= reference.lower().raw()
            assert enclosure.upper().raw() >= reference.upper().raw()
            if exact:
                assert enclosure.lower().raw() == reference.lower().raw()
                assert enclosure.upper().raw() == reference.upper().raw()
            if raw is ar.FloatMP:
                assert enclosure.lower().raw().precision().bits() == precision.bits()
                assert enclosure.upper().raw().precision().bits() == precision.bits()

        x = scalar_type.coordinate(domain, 0, precision)
        y = scalar_type.coordinate(domain, 1, precision)
        x.set_error(error(raw(ar.exact(1/8), precision)))
        y = y + native(1, 2)
        vector = ar.join(x, y)
        before = vector_type(vector)
        rows = [[native(2, 3), native(-1)],
                [native(0), native(1)],
                [native(-2), native(0)]]
        image = vector.linear_image(rows)
        assert type(image) is vector_type
        assert image.domain() == domain
        assert image.result_size() == 3
        rows[0][0] = native(99)
        for sample_x, sample_y in ((3, -2), (5, 0), (6, 1)):
            point = bounds_vector(2, bounds(sample_x, precision))
            point[1] = bounds(sample_y, precision)
            x_reference = bounds(ar.exact(sample_x - 1/8), ar.exact(sample_x + 1/8), precision)
            y_reference = bounds(sample_y + 1, sample_y + 2, precision)
            actual = image(point)
            check(actual[0], bounds(2, 3, precision) * x_reference - y_reference)
            check(actual[1], y_reference, exact=True)
            check(actual[2], bounds(-2, precision) * x_reference)
        assert ar.same(vector, before)

        point = bounds_vector(2, bounds(2, precision))
        point[1] = bounds(0, precision)
        empty = vector.linear_image([])
        assert empty.domain() == domain
        assert empty.result_size() == 0
        assert empty(point) == []
        zero_input = vector_type.constant(domain=domain, values=[], precision=precision)
        zero_image = zero_input.linear_image([[], []])
        assert zero_image.domain() == domain
        assert zero_image.result_size() == 2
        for actual in zero_image(point):
            check(actual, bounds(0, precision), exact=True)

        for invalid in ([[native(1)]], [[native(1), native(0)], []]):
            with pytest.raises(ValueError, match="columns"):
                vector.linear_image(invalid)

        if raw is ar.FloatMP:
            different = ar.MultiplePrecision(256)
            with pytest.raises(ValueError, match="precision"):
                vector.linear_image([[interval(bounds(1, different)), native(0)]])
            # An MP matrix entry that cannot be represented in DP.
            precise_entry = bounds(1, precision) + bounds(ar.exact(2.0 ** -80), precision)
            unit = vector_type.constant(domain=domain, values=[native(1)], precision=precision)
            precise_image = unit.linear_image([[interval(precise_entry)]])
            check(precise_image(point)[0], precise_entry, exact=True)

def test_normalized_native_ordinary_scalar_operations():
    import pyariadne_function as ar

    # These are ordinary native model operations, not the explicit
    # approximation-strategy dispatcher tested separately above.
    for model_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedBoundsTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, None,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedBoundsTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedIntervalTaylorModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPUpperInterval, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedIntervalTaylorModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPUpperInterval, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def native(lower, upper=None):
            value = (bounds(ar.exact(lower), precision) if upper is None else
                     bounds(ar.exact(lower), ar.exact(upper), precision))
            return interval(value) if interval is not None else value

        unit = model_type.coordinate(1, 0, sweeper=ar.GradedSweeper[raw](precision, 2))
        centered = unit / native(4)
        centered.set_error(error(raw(ar.exact(1/64), precision)))
        positive = centered + native(1)
        if interval is not None:
            positive = positive + native(0, 1/16)

        def check(result, reference, sample):
            assert type(result) is model_type
            assert result.argument_size() == 1
            actual = ar.evaluate(result, bounds_vector(1, bounds(ar.exact(sample), precision)))
            if interval is not None:
                assert type(actual) is interval
                actual = ar.cast_singleton(actual)
            assert type(actual) is bounds
            assert actual.lower().raw() <= reference.lower().raw()
            assert actual.upper().raw() >= reference.upper().raw()
            if raw is ar.FloatMP:
                assert actual.lower().raw().precision().bits() == precision.bits()
                assert actual.upper().raw().precision().bits() == precision.bits()

        # Each operation constructs one model. Evaluate that same result at
        # the negative, crossing-zero and positive samples.
        zero = model_type.constant(1, bounds(0, precision), precision)
        two = bounds(2, precision)
        zero_bound = bounds(0, precision)
        def check_samples(result, reference):
            for sample in (-0.5, 0, 0.5):
                middle = sample / 4
                c = bounds(ar.exact(middle - 1/64), ar.exact(middle + 1/64), precision)
                p = c + bounds(1, precision)
                if interval is not None:
                    p = p + bounds(0, ar.exact(1/16), precision)
                check(result, reference(c, p), sample)

        for result, reference in (
            (+centered, lambda c, p: c),
            (-centered, lambda c, p: -c),
            (centered + native(2), lambda c, p: c + two),
            (native(2) + centered, lambda c, p: two + c),
            (centered - native(2), lambda c, p: c - two),
            (native(2) - centered, lambda c, p: two - c),
            (centered * native(2), lambda c, p: c * two),
            (native(2) * centered, lambda c, p: two * c),
            (positive / native(2), lambda c, p: p / two),
            (native(2) / positive, lambda c, p: two / p),
            (centered / positive, lambda c, p: c / p),
        ):
            check_samples(result, reference)
        for operation in (ar.sqr, ar.exp, ar.sin, ar.cos, ar.tan, ar.tanh,
                          ar.asin, ar.acos, ar.atan, ar.sigmoid, ar.softplus, ar.abs):
            check_samples(operation(centered), lambda c, p: operation(c))
        for operation in (ar.rec, ar.log, ar.sqrt):
            check_samples(operation(positive), lambda c, p: operation(p))
        for operation in (ar.min, ar.max):
            check_samples(operation(centered, zero), lambda c, p: operation(c, zero_bound))
        for exponent in (-2, -1, 0, 3):
            check_samples(ar.pow(positive, exponent), lambda c, p: ar.pow(p, exponent))
            check_samples(positive ** exponent, lambda c, p: ar.pow(p, exponent))

        assert centered.error().raw() == raw(ar.exact(1/64), precision)

def test_normalized_native_coefficient_lifecycle():
    import pytest
    import pyariadne_function as ar

    for model_type, raw, bounds, interval, error, bounds_vector, precision, raw_coefficients in (
        (ar.ValidatedTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128), True),
        (ar.ValidatedBoundsTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, None,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision(), False),
        (ar.ValidatedBoundsTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128), False),
        (ar.ValidatedIntervalTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision(), False),
        (ar.ValidatedIntervalTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128), False),
    ):
        def coefficient(lower, upper, pr=precision):
            if raw_coefficients:
                assert lower == upper
                return raw(ar.exact(lower), pr)
            value = bounds(ar.exact(lower), ar.exact(upper), pr)
            return interval(value) if interval is not None else value

        def check_coefficient(value, lower, upper):
            if raw_coefficients:
                assert type(value) is raw
                assert value == raw(ar.exact(lower), precision)
                if raw is ar.FloatMP:
                    assert value.precision().bits() == precision.bits()
                return
            assert type(value) is (interval if interval is not None else bounds)
            if interval is not None:
                value = ar.cast_singleton(value)
            assert value.lower().raw() == raw(ar.exact(lower), precision)
            assert value.upper().raw() == raw(ar.exact(upper), precision)
            if raw is ar.FloatMP:
                assert value.lower().raw().precision().bits() == precision.bits()
                assert value.upper().raw().precision().bits() == precision.bits()

        controls = [dict(precision=precision)]
        if raw is ar.FloatDP:
            controls.append(dict(sweeper=ar.GradedSweeperDP(precision, 1)))
        constant, linear, quadratic = (ar.MultiIndex([k]) for k in (0, 1, 2))
        point = bounds_vector(1, bounds(ar.exact(0.5), precision))
        upper = 2 if raw_coefficients else 3

        for kwargs in controls:
            model = model_type.coordinate(1, 0, **kwargs)
            model.set_error(error(raw(ar.exact(1/8), precision)))
            original = model_type(model)
            detached = model[linear]
            count = model.number_of_terms()
            check_coefficient(model[constant], 0, 0)
            check_coefficient(model[quadratic], 0, 0)
            assert model.number_of_terms() == count
            model[quadratic] = coefficient(2, upper)
            check_coefficient(model[quadratic], 2, upper)
            check_coefficient(original[quadratic], 0, 0)
            model[linear] = coefficient(2, 2)
            check_coefficient(detached, 1, 1)
            assert model.degree() == 2
            assert model.error().raw() == raw(ar.exact(1/8), precision)
            actual = ar.evaluate(model, point)
            if interval is not None:
                assert type(actual) is interval
                actual = ar.cast_singleton(actual)
            assert actual.lower().raw() <= raw(ar.exact(11/8), precision)
            assert actual.upper().raw() >= raw(ar.exact(1 + upper/4 + 1/8), precision)
            with pytest.raises(ValueError, match="dimension"):
                model[ar.MultiIndex([0, 0])]
            with pytest.raises(ValueError, match="dimension"):
                model[ar.MultiIndex([0, 0])] = coefficient(1, 1)
            if raw is ar.FloatMP:
                with pytest.raises(ValueError, match="precision"):
                    model[quadratic] = coefficient(2, upper, ar.MultiplePrecision(256))
            check_coefficient(model[quadratic], 2, upper)

            zero = model.create_zero()
            assert type(zero) is model_type
            assert zero.argument_size() == 1
            assert zero.number_of_terms() == 0
            assert zero.error().raw() == raw(0, precision)
            assert type(zero.precision()) is type(precision)
            if raw is ar.FloatMP:
                assert zero.precision().bits() == precision.bits()
            check_coefficient(zero[linear], 0, 0)
            check_coefficient(model[quadratic], 2, upper)
            model.clear()
            assert model.argument_size() == 1
            assert model.number_of_terms() == 0
            assert model.degree() == 0
            assert model.error().raw() == raw(0, precision)
            check_coefficient(model[linear], 0, 0)
            check_coefficient(original[linear], 1, 1)

            # Explicit writes do not sweep. Subsequent arithmetic must
            # retain the factory policy after both zero lifecycle operations.
            for empty in (model, zero):
                empty[linear] = coefficient(1, 1)
                squared = empty * empty
                if "sweeper" in kwargs:
                    assert squared.degree() <= 1
                else:
                    assert squared.degree() == 2
                value = ar.evaluate(squared, point)
                if interval is not None:
                    value = ar.cast_singleton(value)
                assert value.lower().raw() <= raw(ar.exact(1/4), precision)
                assert value.upper().raw() >= raw(ar.exact(1/4), precision)

def test_normalized_native_inspection_and_simplification():
    import pyariadne_function as ar

    for model_type, raw, bounds, interval, error, bounds_vector, precision, raw_coefficients in (
        (ar.ValidatedTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128), True),
        (ar.ValidatedBoundsTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, None,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision(), False),
        (ar.ValidatedBoundsTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128), False),
        (ar.ValidatedIntervalTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision(), False),
        (ar.ValidatedIntervalTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128), False),
    ):
        def coefficient(lower, upper):
            if raw_coefficients:
                assert lower == upper
                return raw(ar.exact(lower), precision)
            value = bounds(ar.exact(lower), ar.exact(upper), precision)
            return interval(value) if interval is not None else value

        def check_magnitude(value, expected):
            assert value.raw() == raw(ar.exact(expected), precision)
            if raw is ar.FloatMP:
                assert value.raw().precision().bits() == precision.bits()

        constant, linear, quadratic = (ar.MultiIndex([k]) for k in (0, 1, 2))
        model = model_type.coordinate(1, 0, precision)
        model[constant] = coefficient(-3, -3 if raw_coefficients else 2)
        model[linear] = coefficient(1/2, 1/2)
        model[quadratic] = coefficient(1, 1)
        model.set_error(error(raw(ar.exact(1/8), precision)))
        check_magnitude(model.norm(), 37/8)
        check_magnitude(ar.norm(model), 37/8)
        # The radius includes the constant coefficient uncertainty.
        # For Raw the constant is exact; for Bounds/Interval [-3, 2]
        # contributes an additional 5/2, at the same native precision.
        constant_radius = 0 if raw_coefficients else 5/2
        check_magnitude(model.radius(), 13/8 + constant_radius)
        def check_indices(indices):
            assert len(indices) == model.number_of_terms() == 3
            assert all(type(index) is ar.MultiIndex and len(index) == 1
                       for index in indices)
            # MultiIndex does not expose value equality in Python at this pin.
            assert sorted(index[0] for index in indices) == [0, 1, 2]

        indices = model.keys()
        check_indices(indices)
        indices[0][0] = 7
        check_indices(model.keys())
        indices.clear()
        check_indices(model.keys())

        def check_values(candidate, include_remainder=True):
            for sample in (-1, -0.5, 0, 0.5, 1):
                point = bounds_vector(1, bounds(ar.exact(sample), precision))
                polynomial = sample * sample + sample / 2
                remainder = 1/8 if include_remainder else 0
                expected_lower = -3 + polynomial - remainder
                expected_upper = (-3 if raw_coefficients else 2) + polynomial + remainder
                actual = ar.evaluate(candidate, point)
                if interval is not None:
                    assert type(actual) is interval
                    actual = ar.cast_singleton(actual)
                assert actual.lower().raw() <= raw(ar.exact(expected_lower), precision)
                assert actual.upper().raw() >= raw(ar.exact(expected_upper), precision)

        for method in ("simplify", "sweep"):
            copy = model_type(model)
            assert getattr(copy, method)() is copy
            assert copy.degree() == 2
            check_values(copy)
            if raw is ar.FloatDP:
                grade1 = ar.GradedSweeperDP(precision, 1)
                once = model_type(model)
                getattr(once, method)(grade1)
                assert once.degree() == 1
                assert once.error().raw() >= raw(ar.exact(9/8), precision)
                check_values(once)
                # The supplied policy is one-off: subsequent arithmetic
                # still uses the original trivial sweeper.
                assert (once * once).degree() == 2
                persistent = model_type(model)
                persistent.set_properties(grade1)
                assert isinstance(persistent.properties(), ar.SweeperDP)
                getattr(persistent, method)()
                assert persistent.degree() == 1
                check_values(persistent)
                assert (persistent * persistent).degree() <= 1

        stripped = model_type(model)
        assert stripped.clobber() is stripped
        assert stripped.error().raw() == raw(0, precision)
        check_magnitude(stripped.norm(), 9/2)
        check_magnitude(stripped.radius(), 3/2 + constant_radius)
        check_values(stripped, include_remainder=False)
        assert model.degree() == 2
        assert model.error().raw() == raw(ar.exact(1/8), precision)

def test_normalized_native_common_selection_relations():
    import pytest
    import pyariadne_function as ar

    for model_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, None,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedBoundsTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, None,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedBoundsTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedIntervalTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedIntervalTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        control = (ar.ThresholdSweeperDP(precision, 0.0)
                   if model_type is ar.ValidatedTaylorModelDP else precision)

        def constant(lo, hi=None):
            value = (bounds(ar.exact(lo), precision) if hi is None else
                     bounds(ar.exact(lo), ar.exact(hi), precision))
            return model_type.constant(1, value, control)

        def check(model, sample, lo, hi=None, exact=False):
            assert type(model) is model_type
            assert model.argument_size() == 1
            point = bounds_vector(1, bounds(ar.exact(sample), precision))
            actual = ar.evaluate(model, point)
            if interval is not None:
                assert type(actual) is interval
                actual = ar.cast_singleton(actual)
            assert type(actual) is bounds
            lower = raw(ar.exact(lo), precision)
            upper = raw(ar.exact(lo if hi is None else hi), precision)
            assert actual.lower().raw() <= lower
            assert actual.upper().raw() >= upper
            if exact:
                assert actual.lower().raw() == lower
                assert actual.upper().raw() == upper
            if raw is ar.FloatMP:
                assert actual.lower().raw().precision().bits() == precision.bits()
                assert actual.upper().raw().precision().bits() == precision.bits()

        s = model_type.coordinate(1, 0, control)
        narrow = model_type(s)
        wide = model_type(s)
        narrow.set_error(error(raw(ar.exact(1/8), precision)))
        wide.set_error(error(raw(ar.exact(1/4), precision)))
        before_narrow, before_wide = model_type(narrow), model_type(wide)
        assert ar.same(narrow, before_narrow)
        assert not ar.same(narrow, wide)
        assert ar.refines(narrow, wide)
        assert not ar.refines(wide, narrow)
        assert not ar.inconsistent(narrow, wide)
        assert not ar.inconsistent(wide, narrow)
        for a, b in ((narrow, wide), (wide, narrow)):
            result = ar.refinement(a, b)
            for sample in (-1, 0, 1):
                check(result, sample, sample - 1/8, sample + 1/8, exact=True)
        assert ar.same(narrow, before_narrow)
        assert ar.same(wide, before_wide)

        # Intersect independent constant enclosures.
        first, second = constant(0, 4), constant(2, 6)
        for a, b in ((first, second), (second, first)):
            check(ar.refinement(a, b), 0, 2, 4, exact=True)
        assert not ar.inconsistent(first, constant(4, 5))
        assert ar.inconsistent(first, constant(5, 6))

        # Incompatibility at one point rules out a common total selection
        # even though the two images coincide elsewhere.
        one = constant(1)
        check(s, 1, 1, exact=True)
        check(one, 1, 1, exact=True)
        assert ar.inconsistent(s, one)
        assert ar.inconsistent(one, s)
        for a, b in ((s, one), (one, s)):
            with pytest.raises(RuntimeError):
                ar.refinement(a, b)

        # The remainder is uniform, not a separate error on each monomial.
        cubic = s * s * s - s
        band = constant(0)
        band.set_error(error(raw(ar.exact(1/2), precision)))
        for a, b in ((cubic, band), (band, cubic)):
            result = ar.refinement(a, b)
            for sample in (-1, -0.5, 0, 0.5, 1):
                check(result, sample, sample ** 3 - sample)
        assert band.error().raw() == raw(ar.exact(1/2), precision)

        other_dimension = model_type.coordinate(2, 0, control)
        assert not ar.same(s, other_dimension)
        for operation in (ar.refines, ar.inconsistent, ar.refinement):
            with pytest.raises(ValueError, match="dimensions"):
                operation(s, other_dimension)
        if raw is ar.FloatMP:
            other_precision = model_type.coordinate(1, 0, ar.MultiplePrecision(256))
            assert not ar.same(s, other_precision)
            for operation in (ar.refines, ar.inconsistent, ar.refinement):
                with pytest.raises(ValueError, match="precision"):
                    operation(s, other_precision)

def test_normalized_native_error_embedding_and_variable_discard():
    import pytest
    import pyariadne_function as ar

    for model_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, None,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedBoundsTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, None,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedBoundsTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedIntervalTaylorModelDP, ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedIntervalTaylorModelMP, ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        control = (ar.ThresholdSweeperDP(precision, 0.0)
                   if model_type is ar.ValidatedTaylorModelDP else precision)
        x = model_type.coordinate(2, 0, control)
        y = model_type.coordinate(2, 1, control)
        c = model_type.constant(2, bounds(2, precision), control)
        a = model_type.constant(2, bounds(3, precision), control)
        b = model_type.constant(2, bounds(4, 5, precision) if interval is not None
                                else bounds(5, precision), control)
        model = c + a * x + b * y
        model.set_error(error(raw(ar.exact(1/8), precision)))
        before = model_type(model)

        def evaluate(candidate, samples):
            assert type(candidate) is model_type
            assert candidate.argument_size() == len(samples)
            point = bounds_vector(len(samples), bounds(0, precision))
            for i, sample in enumerate(samples):
                point[i] = bounds(ar.exact(sample), precision)
            value = ar.evaluate(candidate, point)
            if interval is not None:
                assert type(value) is interval
                value = ar.cast_singleton(value)
            assert type(value) is bounds
            if raw is ar.FloatMP:
                assert value.lower().raw().precision().bits() == precision.bits()
                assert value.upper().raw().precision().bits() == precision.bits()
            return value

        def check(candidate, samples, lower, upper):
            value = evaluate(candidate, samples)
            assert value.lower().raw() == raw(ar.exact(lower), precision)
            assert value.upper().raw() == raw(ar.exact(upper), precision)

        embedded = ar.embed_error(model)
        assert embedded.argument_size() == 3
        assert embedded.error().raw() == raw(0, precision)
        for e in (-1, 0, 1):
            check(embedded, [0.5, 1, e],
                  (7.5 if interval is not None else 8.5) + e/8, 8.5 + e/8)
        restored = ar.discard_variables(embedded, [2])
        assert ar.same(restored, model)
        assert restored.error().raw() == raw(ar.exact(1/8), precision)
        check(restored, [0.5, 1], 7.375 if interval is not None else 8.375, 8.625)

        reduced = ar.discard_variables(model, [0])
        assert reduced.error().raw() == raw(ar.exact(25/8), precision)
        check(reduced, [1], 2.875 if interval is not None else 3.875, 10.125)
        all_discarded = ar.discard_variables(model, [0, 1])
        assert all_discarded.error().raw() == raw(ar.exact(65/8), precision)
        check(all_discarded, [], -6.125, 10.125)
        unchanged = ar.discard_variables(model, [])
        assert ar.same(unchanged, model)
        for invalid in ([1, 0], [0, 0], [2]):
            with pytest.raises(ValueError, match="indices"):
                ar.discard_variables(model, invalid)
        assert ar.same(model, before)

def test_normalized_native_certified_subbox_range():
    import pytest
    import pyariadne_function as ar

    for model_type, raw, bounds, error, precision in (
        (ar.ValidatedTaylorModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.DoublePrecision()),
        (ar.ValidatedTaylorModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.MultiplePrecision(128)),
        (ar.ValidatedBoundsTaylorModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.DoublePrecision()),
        (ar.ValidatedBoundsTaylorModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.MultiplePrecision(128)),
        (ar.ValidatedIntervalTaylorModelDP, ar.FloatDP, ar.FloatDPBounds,
         ar.FloatDPError, ar.DoublePrecision()),
        (ar.ValidatedIntervalTaylorModelMP, ar.FloatMP, ar.FloatMPBounds,
         ar.FloatMPError, ar.MultiplePrecision(128)),
    ):
        def endpoint(value):
            return raw(ar.exact(value), precision)

        def check(actual, lower, upper):
            actual = ar.cast_singleton(actual)
            assert actual.lower().raw() == lower
            assert actual.upper().raw() == upper
            if raw is ar.FloatMP:
                assert actual.lower().raw().precision().bits() == precision.bits()
                assert actual.upper().raw().precision().bits() == precision.bits()

        control = (ar.ThresholdSweeperDP(precision, 0.0)
                   if model_type is ar.ValidatedTaylorModelDP else precision)
        x = model_type.coordinate(2, 0, control)
        y = model_type.coordinate(2, 1, control)
        model = x + y
        model.set_error(error(endpoint(1/8)))
        before = model_type(model)
        subbox = [(endpoint(-1/2), endpoint(1/4)), (endpoint(0), endpoint(1/2))]
        full = [(endpoint(-1), endpoint(1))] * 2
        singleton = [(endpoint(1/2), endpoint(1/2)), (endpoint(0), endpoint(0))]
        for method in (ar.BoundingMethod.Taylor, ar.BoundingMethod.Bernstein,
                       ar.BoundingPolicy([ar.BoundingMethod.Taylor, ar.BoundingMethod.Bernstein])):
            if method == ar.BoundingMethod.Taylor:
                with pytest.raises(ValueError, match="nonzero"):
                    model.range(subbox, method, 1)
            depths = (0,) if method == ar.BoundingMethod.Taylor else (0, 1)
            for depth in depths:
                check(model.range(subbox, method, depth), endpoint(-5/8), endpoint(7/8))
                check(model.range(full, method, depth), endpoint(-17/8), endpoint(17/8))
                check(model.range(singleton, method, depth), endpoint(3/8), endpoint(5/8))
                if raw is ar.FloatDP:
                    dp_box = ar.BoxDomainType([
                        {ar.exact(-0.5): ar.exact(0.25)},
                        {ar.exact(0.0): ar.exact(0.5)},
                    ])
                    check(model.range(dp_box, method, depth), endpoint(-5/8), endpoint(7/8))
                    check(model.range([
                        {ar.exact(-0.5): ar.exact(0.25)},
                        {ar.exact(0.0): ar.exact(0.5)},
                    ], method, depth), endpoint(-5/8), endpoint(7/8))
            for invalid in (subbox[:1],
                            [(endpoint(-2), endpoint(0)), subbox[1]]):
                with pytest.raises(RuntimeError):
                    model.range(invalid, method)
            if raw is ar.FloatMP:
                other = ar.MultiplePrecision(256)
                with pytest.raises(ValueError, match="precision"):
                    model.range([(endpoint(0), raw(1, other)), subbox[1]], method)
                # The exact subbox point is separated from 1/2 by less than
                # a DP ulp. A native MP range must retain that information.
                fine = bounds(ar.exact(1/2), precision) + bounds(ar.exact(2.0 ** -80), precision)
                point = fine.lower().raw()
                exact_model = model_type.coordinate(1, 0, precision)
                check(exact_model.range([(point, point)], method), point, point)
            zero = model_type.constant(0, bounds(2, precision), control)
            check(zero.range([], method), endpoint(2), endpoint(2))
        # The same adapter is used by restriction, including the DP box
        # and endpoint-pair overloads. Compare the pullback on the full box.
        restricted = ar.restriction(model, subbox)
        check(restricted.range(ar.BoundingMethod.Taylor), endpoint(-5/8), endpoint(7/8))
        if raw is ar.FloatDP:
            assert ar.same(restricted, ar.restriction(model, dp_box))
        assert ar.same(model, before)

def test_generic_native_range_certificate_and_composition_domain():
    import pyariadne_function as ar

    source = ar.BoxDomainType([{2: 6}, {-3: 1}])
    target = ar.BoxDomainType([{0: 1}, {-1: 1}])
    for scalar_type, raw, bounds, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateTaylorFunctionModelDP, ar.FloatDP,
         ar.FloatDPBounds, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateTaylorFunctionModelMP, ar.FloatMP,
         ar.FloatMPBounds, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelDP, ar.FloatDP,
         ar.FloatDPBounds, ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsTaylorFunctionModelMP, ar.FloatMP,
         ar.FloatMPBounds, ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        delta = bounds(ar.exact(2.0 ** (-80 if raw is ar.FloatMP else -3)), precision)
        one = bounds(1, precision)
        zero = scalar_type.constant(source, bounds(0, precision), precision)
        inside_patch = scalar_type.constant(source, one - delta, precision)
        outside_patch = scalar_type.constant(source, one + delta, precision)
        uncertain_patch = scalar_type(inside_patch)
        uncertain_patch.set_error(error((delta + delta).upper().raw()))
        outer = scalar_type.coordinate(target, 0, precision).function()

        assert inside_patch.function().certifies_range_inside(target[0])
        assert not outside_patch.function().certifies_range_inside(target[0])
        assert not uncertain_patch.function().certifies_range_inside(target[0])
        inside = ar.join(inside_patch, zero).function()
        outside = ar.join(outside_patch, zero).function()
        uncertain = ar.join(uncertain_patch, zero).function()
        assert inside.certifies_range_inside(target)
        assert not outside.certifies_range_inside(target)
        assert not uncertain.certifies_range_inside(target)
        assert not inside.certifies_range_inside(ar.BoxDomainType([{0: 1}]))

        # Approximate handles use the generic composed-function fallback;
        # the underlying validated models can still supply native evidence.
        weak_outer = ar.ApproximateScalarMultivariateFunction(outer)
        for candidate, certified in ((inside, True), (outside, False), (uncertain, False)):
            weak_inner = ar.ApproximateVectorMultivariateFunction(candidate)
            composed = ar.compose(weak_outer, weak_inner)
            if certified:
                assert composed.bounded_domain() == source
            else:
                assert composed.bounded_domain() is None

        # The generic fallback can propagate a sufficient full-outer-image
        # certificate through a chain, but cannot claim a tighter bound
        # merely because the inner image is small.
        weak_middle = ar.ApproximateVectorMultivariateFunction(ar.join(
            scalar_type.coordinate(target, 0, precision),
            scalar_type.coordinate(target, 1, precision)).function())
        for candidate, certified in ((inside, True), (outside, False), (uncertain, False)):
            weak_inner = ar.ApproximateVectorMultivariateFunction(candidate)
            middle = ar.compose(weak_middle, weak_inner)
            nested = ar.compose(weak_outer, middle)
            assert middle.certifies_range_inside(target) == certified
            assert nested.certifies_range_inside(target[0]) == certified
            if certified:
                assert middle.bounded_domain() == source
                assert nested.bounded_domain() == source
                narrower = ar.BoxDomainType([{0: ar.exact(0.5)}])[0]
                assert not nested.certifies_range_inside(narrower)
            else:
                assert middle.bounded_domain() is None
                assert nested.bounded_domain() is None

        # Known incompatible domains must not acquire a full-domain
        # model through the eager DP vector-model dispatch.
        assert ar.compose(outer, inside).bounded_domain() == source
        assert ar.compose(outer, outside).bounded_domain() is None
        assert ar.compose(outer, uncertain).bounded_domain() is None

        # MP validated generic composition does not use the legacy DP model dispatch.
        if raw is ar.FloatMP:
            composed = ar.compose(outer, inside)
            assert composed.bounded_domain() == source
            point = bounds_vector(2, bounds(3, precision))
            point[1] = bounds(0, precision)
            value = composed(point)
            assert value.lower().raw() == (one - delta).lower().raw()
            assert value.upper().raw() == (one - delta).upper().raw()
            assert value.lower().raw().precision().bits() == precision.bits()
            assert ar.compose(outer, outside).bounded_domain() is None
            assert ar.compose(outer, uncertain).bounded_domain() is None

        unknown = ar.ValidatedScalarMultivariateFunction(
            ar.EffectiveScalarMultivariateFunction.coordinate(2, 0))
        assert not unknown.certifies_range_inside(target[0])
        assert ar.compose(ar.ApproximateScalarMultivariateFunction(unknown),
                          ar.ApproximateVectorMultivariateFunction(inside)).bounded_domain() is None

    # Inward target conversion is necessary at MP precision below DP:
    # neither exact DP endpoint here is representable at 32 bits.
    precision = ar.MultiplePrecision(32)
    scalar_type = ar.ValidatedScalarMultivariateTaylorFunctionModelMP
    above_one = ar.BoxDomainType([{ar.exact(1 + 2.0 ** -52): 2}])[0]
    below_one = ar.BoxDomainType([{0: ar.exact(1 - 2.0 ** -53)}])[0]
    unit = scalar_type.constant(source, ar.FloatMPBounds(1, precision), precision).function()
    assert not unit.certifies_range_inside(above_one)
    assert not unit.certifies_range_inside(below_one)
    assert unit.certifies_range_inside(target[0])


def test_normalized_chebyshev_binding_smoke():
    import pyariadne_function as ar

    # C++ qualifies the numerical contracts; this checks the shared Python API.
    for model_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedBoundsChebyshevModelDP, ar.FloatDP, ar.FloatDPBounds, None,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedBoundsChebyshevModelMP, ar.FloatMP, ar.FloatMPBounds, None,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedIntervalChebyshevModelDP, ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval,
         ar.FloatDPError, ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedIntervalChebyshevModelMP, ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval,
         ar.FloatMPError, ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        x = model_type.coordinate(1, 0, precision)
        point = bounds_vector(1, bounds(ar.exact(0.5), precision))
        square = ar.sqr(x)
        assert type(square) is model_type
        value = ar.evaluate(square, point)
        assert type(value) is bounds
        quarter = raw(ar.exact(0.25), precision)
        assert value.lower().raw() == quarter == value.upper().raw()
        assert square.degree() == 2
        assert square.number_of_terms() == len(square.keys()) == 2
        quadratic = ar.MultiIndex([2])
        coefficient = square[quadratic]
        assert type(coefficient) is (interval if interval is not None else bounds)
        changed = model_type(square)
        one = bounds(1, precision)
        changed[quadratic] = interval(one) if interval is not None else one
        assert changed.number_of_terms() == 2
        updated = ar.evaluate(changed, point)
        zero = raw(0, precision)
        assert updated.lower().raw() == zero == updated.upper().raw()
        assert not ar.same(changed, square)
        assert type(ar.checked_derivative(square, 0)) is model_type
        assert type(ar.antiderivative(x, 0)) is model_type
        assert type(ar.approximate("sqr", x, ar.ApproximationMethod.Chebyshev, 2)) is model_type
        assert type(ar.compose(square, [x])) is model_type
        x.set_error(error(raw(ar.exact(0.125), precision)))
        lifted = ar.embed_error(x)
        assert lifted.argument_size() == 2
        assert ar.same(ar.discard_variables(lifted, [1]), x)
        if raw is ar.FloatMP:
            assert value.lower().raw().precision().bits() == precision.bits()


def test_physical_chebyshev_binding_smoke():
    import pyariadne_function as ar

    domain = ar.BoxDomainType([{2: 6}])
    for scalar_type, vector_type, model_type, raw, bounds, interval, error, bounds_vector, precision in (
        (ar.ValidatedScalarMultivariateBoundsChebyshevFunctionModelDP, ar.ValidatedVectorMultivariateBoundsChebyshevFunctionModelDP,
         ar.ValidatedBoundsChebyshevModelDP, ar.FloatDP, ar.FloatDPBounds, None, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateBoundsChebyshevFunctionModelMP, ar.ValidatedVectorMultivariateBoundsChebyshevFunctionModelMP,
         ar.ValidatedBoundsChebyshevModelMP, ar.FloatMP, ar.FloatMPBounds, None, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
        (ar.ValidatedScalarMultivariateIntervalChebyshevFunctionModelDP, ar.ValidatedVectorMultivariateIntervalChebyshevFunctionModelDP,
         ar.ValidatedIntervalChebyshevModelDP, ar.FloatDP, ar.FloatDPBounds, ar.FloatDPUpperInterval, ar.FloatDPError,
         ar.FloatDPBoundsVector, ar.DoublePrecision()),
        (ar.ValidatedScalarMultivariateIntervalChebyshevFunctionModelMP, ar.ValidatedVectorMultivariateIntervalChebyshevFunctionModelMP,
         ar.ValidatedIntervalChebyshevModelMP, ar.FloatMP, ar.FloatMPBounds, ar.FloatMPUpperInterval, ar.FloatMPError,
         ar.FloatMPBoundsVector, ar.MultiplePrecision(128)),
    ):
        def check(value, lower, upper):
            assert type(value) is bounds
            assert value.lower().raw() == raw(ar.exact(lower), precision)
            assert value.upper().raw() == raw(ar.exact(upper), precision)

        x = scalar_type.coordinate(domain, 0, precision)
        point = bounds_vector(1, bounds(3, precision))
        assert type(x.model()) is model_type
        check(x(point), 3, 3)
        check(x.function()(point), 3, 3)
        copy = scalar_type(x)
        coefficient = bounds(1, precision)
        copy[ar.MultiIndex([1])] = interval(coefficient) if interval is not None else coefficient
        check(copy(point), 3.5, 3.5)
        check(x(point), 3, 3)
        square = ar.sqr(x)
        assert type(square) is scalar_type
        check(square(point), 9, 9)
        check(ar.checked_derivative(square, 0)(point), 6, 6)
        identity = vector_type.identity(domain, precision)
        check(ar.compose(square, identity)(point), 9, 9)
        assert type(ar.approximate("sqr", x, ar.ApproximationMethod.Chebyshev, 2)) is scalar_type
        x.set_error(error(raw(ar.exact(0.125), precision)))
        vector = ar.join(x, square)
        assert type(vector) is vector_type
        values = vector(point)
        check(values[0], 2.875, 3.125)
        check(values[1], 9, 9)
        assert type(vector[0]) is scalar_type
        lower, upper = ar.split(vector, 0)
        assert type(lower) is vector_type and type(upper) is vector_type
        check(lower(point)[0], 2.875, 3.125)
        lifted = ar.embed_error(vector)
        assert lifted.argument_size() == 3
        assert ar.same(ar.discard_variables(lifted, [1, 2]), vector)
        assert vector.domain() == domain
        assert len(vector) == 2

def test_certified_approximation_input_bounding_smoke():
    import pytest
    import pyariadne_function as ar

    # Exercise the shared unary, binary and integer-graded dispatchers.
    # C++ already qualifies all policy/operator/backend combinations.
    def check(model_type, domain, bounds, bounds_vector, precision):
        def constant(value):
            return model_type.constant(domain, bounds(ar.exact(value), precision), precision)

        x = model_type.coordinate(domain, 0, precision)
        physical = not isinstance(domain, int)
        unit = (x - constant(4)) * constant(0.5) if physical else x
        argument = ar.sqr(ar.sqr(unit) - constant(0.25)) + constant(0.125)
        point = bounds_vector(1, bounds(5 if physical else ar.exact(0.5), precision))
        method = ar.ApproximationMethod.Taylor
        exact_value = bounds(ar.exact(0.125), precision)
        # Native bounding loses positivity; an explicit certificate
        # must actually reach the C++ dispatcher rather than be ignored.
        with pytest.raises(RuntimeError):
            ar.approximate("log", argument, method, 2, certificate_depth=2)
        with pytest.raises(RuntimeError):
            ar.approximate("log", argument, method, 2, certificate_depth=2,
                           bounding_method=None)
        for result, expected in (
            (ar.approximate("log", argument, method, 2, certificate_depth=2,
                            bounding_method=ar.BoundingMethod.Bernstein, subdivision_depth=2),
             ar.log(exact_value)),
            (ar.approximate("div", unit, argument, method, 2, certificate_depth=2,
                            bounding_method=ar.BoundingPolicy([ar.BoundingMethod.Taylor, ar.BoundingMethod.Bernstein]), subdivision_depth=2),
             bounds(4, precision)),
            (ar.approximate("pow", argument, -1, method, 2, certificate_depth=2,
                            bounding_method=ar.BoundingMethod.Bernstein, subdivision_depth=2),
             bounds(8, precision)),
        ):
            assert type(result) is model_type
            actual = ar.evaluate(result, point)
            assert type(actual) is bounds
            assert actual.lower().raw() <= expected.lower().raw()
            assert actual.upper().raw() >= expected.upper().raw()
            if physical:
                assert result.domain() == domain
                assert actual.lower().raw().precision().bits() == precision.bits()
        policy = ar.BoundingPolicy([ar.BoundingMethod.Taylor, ar.BoundingMethod.Bernstein])
        result = ar.approximate("log", argument, method, 2, certificate_depth=2,
                                bounding_method=policy, subdivision_depth=2)
        assert type(result) is model_type
        actual = ar.evaluate(result, point)
        reference = ar.log(exact_value)
        assert actual.lower().raw() <= reference.lower().raw()
        assert actual.upper().raw() >= reference.upper().raw()
        ordinary = ar.approximate("exp", unit, method, 2)
        explicit = ar.approximate("exp", unit, method, 2,
                                  bounding_method=None, subdivision_depth=0)
        assert ar.same(ordinary, explicit)
        assert ar.same(ordinary, ar.approximate("exp", unit, method, 2, bounding_method=None))
        with pytest.raises(ValueError, match="nonzero"):
            ar.approximate("exp", unit, method, 2, bounding_method=None, subdivision_depth=1)

    check(ar.ValidatedBoundsTaylorModelDP, 1, ar.FloatDPBounds,
          ar.FloatDPBoundsVector, ar.DoublePrecision())
    check(ar.ValidatedScalarMultivariateBoundsChebyshevFunctionModelMP,
          ar.BoxDomainType([{2: 6}]), ar.FloatMPBounds,
          ar.FloatMPBoundsVector, ar.MultiplePrecision(128))


def test_polynomial_model_configuration():
    import pyariadne_function as ar

    config = ar.PolynomialModelConfiguration(
        ar.ApproximationMethod.Chebyshev, ar.PolynomialBasis.Taylor,
        ar.BoundingPolicy([ar.BoundingMethod.Taylor, ar.BoundingMethod.Bernstein]), 2)
    assert config.approximation_method() == ar.ApproximationMethod.Chebyshev
    assert config.polynomial_basis() == ar.PolynomialBasis.Taylor
    assert config.bounding_selection().methods() == [ar.BoundingMethod.Taylor, ar.BoundingMethod.Bernstein]
    assert config.subdivision_depth() == 2

    taylor = ar.PolynomialModelConfiguration.taylor()
    assert taylor.approximation_method() == ar.ApproximationMethod.Taylor
    assert taylor.polynomial_basis() == ar.PolynomialBasis.Taylor
    assert taylor.bounding_selection() == ar.BoundingMethod.Taylor

    chebyshev = ar.PolynomialModelConfiguration.chebyshev()
    assert chebyshev.approximation_method() == ar.ApproximationMethod.Chebyshev
    assert chebyshev.polynomial_basis() == ar.PolynomialBasis.Chebyshev
    assert chebyshev.bounding_selection() == ar.BoundingMethod.Chebyshev

    bernstein = ar.PolynomialModelConfiguration.bernstein()
    assert bernstein.approximation_method() == ar.ApproximationMethod.Bernstein
    assert bernstein.polynomial_basis() == ar.PolynomialBasis.Bernstein
    assert bernstein.bounding_selection() == ar.BoundingMethod.Bernstein
    assert bernstein.subdivision_depth() == 0

    explicit_bernstein = ar.PolynomialModelConfiguration(
        ar.ApproximationMethod.Bernstein, ar.PolynomialBasis.Bernstein,
        ar.BoundingMethod.Bernstein)
    assert explicit_bernstein.approximation_method() == bernstein.approximation_method()
    assert explicit_bernstein.polynomial_basis() == bernstein.polynomial_basis()
    assert explicit_bernstein.bounding_selection() == bernstein.bounding_selection()


def test_bernstein_normalized_model_bindings():
    import pyariadne_function as ar

    dp = ar.DoublePrecision()
    model_type = ar.ValidatedBoundsBernsteinModelDP
    x = model_type.coordinate(1, 0, dp)
    assert type(x) is model_type
    assert x.argument_size() == 1
    assert x.degree() == 1
    assert x.number_of_terms() == x.number_of_controls() == 2
    assert x.degrees()[0] == 1
    assert x[ar.MultiIndex([0])].lower().raw() == ar.FloatDP(-1, dp)
    assert x[ar.MultiIndex([0])].upper().raw() == ar.FloatDP(-1, dp)
    assert x[ar.MultiIndex([1])].lower().raw() == ar.FloatDP(1, dp)
    assert x[ar.MultiIndex([1])].upper().raw() == ar.FloatDP(1, dp)

    point = ar.FloatDPBoundsVector(1, ar.FloatDPBounds(ar.exact(0.5), dp))
    actual = ar.evaluate(x, point)
    assert actual.lower().raw() <= ar.FloatDP(ar.exact(0.5), dp)
    assert actual.upper().raw() >= ar.FloatDP(ar.exact(0.5), dp)

    square = x * x
    assert square.degree() == 2
    squared = ar.evaluate(square, point)
    assert squared.lower().raw() <= ar.FloatDP(ar.exact(0.25), dp)
    assert squared.upper().raw() >= ar.FloatDP(ar.exact(0.25), dp)
    enclosure = square.range(ar.BoundingMethod.Bernstein)
    assert enclosure.lower_bound().raw() <= ar.FloatDP(0, dp)
    assert enclosure.upper_bound().raw() >= ar.FloatDP(1, dp)

    positive = x + ar.FloatDPBounds(2, dp)
    configuration = ar.PolynomialModelConfiguration.bernstein()
    result = ar.approximate("exp", positive, configuration, 4, certificate_depth=2)
    assert type(result) is model_type
    assert type(result.precision()) is type(dp)
    assert result.argument_size() == 1
    expected = ar.exp(ar.FloatDPBounds(ar.exact(2.5), dp))
    actual = ar.evaluate(result, point)
    assert actual.lower().raw() <= expected.lower().raw()
    assert actual.upper().raw() >= expected.upper().raw()
    configured_enclosure = ar.configured_range(result, configuration)
    lower_reference = ar.exp(ar.FloatDPBounds(1, dp))
    upper_reference = ar.exp(ar.FloatDPBounds(3, dp))
    assert configured_enclosure.lower_bound().raw() <= lower_reference.lower().raw()
    assert configured_enclosure.upper_bound().raw() >= upper_reference.upper().raw()

    mp = ar.MultiplePrecision(128)
    interval_model = ar.ValidatedIntervalBernsteinModelMP.coordinate(1, 0, mp)
    assert interval_model.argument_size() == 1
    assert interval_model.degree() == 1
    assert interval_model.number_of_controls() == 2
    assert interval_model.precision().bits() == 128
    mp_point = ar.FloatMPBoundsVector(1, ar.FloatMPBounds(ar.exact(0.5), mp))
    mp_value = ar.evaluate(interval_model, mp_point)
    assert mp_value.lower().raw() <= ar.FloatMP(ar.exact(0.5), mp)
    assert mp_value.upper().raw() >= ar.FloatMP(ar.exact(0.5), mp)


def test_bernstein_physical_model_bindings():
    import pyariadne_function as ar

    dp = ar.DoublePrecision()
    domain = ar.BoxDomainType([{2: 6}])
    scalar_type = ar.ValidatedScalarMultivariateBoundsBernsteinFunctionModelDP
    vector_type = ar.ValidatedVectorMultivariateBoundsBernsteinFunctionModelDP

    x = scalar_type.coordinate(domain, 0, dp)
    assert type(x) is scalar_type
    assert x.domain() == domain
    assert x.degree() == 1
    assert x.number_of_controls() == 2

    point = ar.FloatDPBoundsVector(1, ar.FloatDPBounds(4, dp))
    value = ar.evaluate(x, point)
    assert value.lower().raw() <= ar.FloatDP(4, dp)
    assert value.upper().raw() >= ar.FloatDP(4, dp)

    enclosure = x.range(ar.BoundingMethod.Bernstein)
    assert enclosure.lower_bound().raw() <= ar.FloatDP(2, dp)
    assert enclosure.upper_bound().raw() >= ar.FloatDP(6, dp)

    configuration = ar.PolynomialModelConfiguration.bernstein()
    configured_enclosure = ar.configured_range(x, configuration)
    assert configured_enclosure.lower_bound().raw() <= ar.FloatDP(2, dp)
    assert configured_enclosure.upper_bound().raw() >= ar.FloatDP(6, dp)

    factory = ar.ConfiguredPolynomialModelFactoryBoundsDP(configuration, dp)
    zero = factory.create_zero(domain)
    coordinate = factory.create_coordinate(domain, 0)
    identity = factory.create_identity(domain)
    empty = factory.create_zeros(0, domain)
    assert type(zero) is scalar_type
    assert type(coordinate) is scalar_type
    assert type(identity) is vector_type
    assert identity.result_size() == 1
    assert type(identity[0]) is scalar_type
    assert type(empty) is vector_type
    assert empty.result_size() == 0
    assert empty.domain() == domain
    assert type(empty.precision()) is type(dp)

    mp = ar.MultiplePrecision(128)
    interval_type = ar.ValidatedScalarMultivariateIntervalBernsteinFunctionModelMP
    interval_factory = ar.ConfiguredPolynomialModelFactoryIntervalMP(configuration, mp)
    interval_patch = interval_factory.create_coordinate(domain, 0)
    assert type(interval_patch) is interval_type
    assert interval_patch.domain() == domain
    assert interval_patch.precision().bits() == 128
    mp_point = ar.FloatMPBoundsVector(1, ar.FloatMPBounds(4, mp))
    mp_value = ar.evaluate(interval_patch, mp_point)
    assert mp_value.lower().raw() <= ar.FloatMP(4, mp)
    assert mp_value.upper().raw() >= ar.FloatMP(4, mp)
    mp_enclosure = interval_patch.range(ar.BoundingMethod.Bernstein)
    assert mp_enclosure.lower_bound().raw().precision().bits() == 128
    assert mp_enclosure.upper_bound().raw().precision().bits() == 128


def test_configured_polynomial_operations_smoke():
    import pytest
    import pyariadne_function as ar

    dp = ar.DoublePrecision()
    config = ar.PolynomialModelConfiguration(
        ar.ApproximationMethod.Chebyshev, ar.PolynomialBasis.Taylor,
        ar.BoundingPolicy([ar.BoundingMethod.Taylor, ar.BoundingMethod.Bernstein]), 1)
    x = ar.ValidatedBoundsTaylorModelDP.coordinate(1, 0, dp)
    positive = x + ar.ValidatedBoundsTaylorModelDP.constant(1, ar.FloatDPBounds(2, dp), dp)
    result = ar.approximate("log", positive, config, 3, certificate_depth=2)
    assert type(result) is ar.ValidatedBoundsTaylorModelDP
    explicit = ar.approximate("log", positive, config.approximation_method(), 3,
                              certificate_depth=2, bounding_method=config.bounding_selection(),
                              subdivision_depth=config.subdivision_depth())
    assert ar.same(result, explicit)
    enclosure = ar.configured_range(positive, config)
    assert enclosure.lower_bound().raw() == ar.FloatDP(1, dp)
    assert enclosure.upper_bound().raw() == ar.FloatDP(3, dp)
    with pytest.raises(ValueError, match="stored basis"):
        ar.approximate("log", positive, ar.PolynomialModelConfiguration.chebyshev(), 3)
    with pytest.raises(ValueError, match="stored basis"):
        ar.configured_range(positive, ar.PolynomialModelConfiguration.chebyshev())

    mp = ar.MultiplePrecision(128)
    domain = ar.BoxDomainType([{2: 6}])
    config = ar.PolynomialModelConfiguration.chebyshev()
    scalar_type = ar.ValidatedScalarMultivariateBoundsChebyshevFunctionModelMP
    y = scalar_type.coordinate(domain, 0, mp)
    quotient = ar.approximate("div", y, y, config, 3, certificate_depth=2)
    power = ar.approximate("pow", y, -1, config, 3, certificate_depth=2)
    assert type(quotient) is scalar_type
    assert type(power) is scalar_type
    assert power.domain() == domain
    assert power.precision().bits() == 128
    point = ar.FloatMPBoundsVector(1, ar.FloatMPBounds(4, mp))
    value = ar.evaluate(power, point)
    expected = ar.FloatMP(ar.exact(0.25), mp)
    assert value.lower().raw() <= expected <= value.upper().raw()
    vector_type = ar.ValidatedVectorMultivariateBoundsChebyshevFunctionModelMP
    identity = vector_type.identity(domain, mp)
    child = ar.BoxDomainType([{3: 4}])
    enclosure = ar.configured_range(identity, child, config)
    assert type(enclosure) is ar.FloatMPUpperBox
    # Geometry exposes MP upper boxes through the native Bounds-vector conversion.
    components = ar.cast_singleton(enclosure)
    assert type(components) is ar.FloatMPBoundsVector
    assert components.size() == 1
    assert components[0].lower().raw() == ar.FloatMP(3, mp)
    assert components[0].upper().raw() == ar.FloatMP(4, mp)
    assert components[0].lower().raw().precision().bits() == 128
    assert components[0].upper().raw().precision().bits() == 128


def test_configured_factory_and_basis_conversion_smoke():
    import pyariadne_function as ar

    dp = ar.DoublePrecision()
    config = ar.PolynomialModelConfiguration.taylor()
    factory = ar.ConfiguredPolynomialModelFactoryBoundsDP(config, dp)
    zero = factory.create_zero_model(1)
    assert type(zero) is ar.ValidatedBoundsTaylorModelDP
    x = ar.ValidatedBoundsTaylorModelDP.coordinate(1, 0, dp)
    converted = ar.to_chebyshev_model(ar.sqr(x))
    assert type(converted) is ar.ValidatedBoundsChebyshevModelDP
    returned = ar.to_taylor_model(converted)
    assert type(returned) is type(x)
    point = ar.FloatDPBoundsVector(1, ar.FloatDPBounds(ar.exact(0.5), dp))
    value = ar.evaluate(returned, point)
    assert value.lower().raw() == ar.FloatDP(ar.exact(0.25), dp)
    assert value.upper().raw() == ar.FloatDP(ar.exact(0.25), dp)

    mp = ar.MultiplePrecision(128)
    domain = ar.BoxDomainType([{2: 6}])
    config = ar.PolynomialModelConfiguration.chebyshev()
    factory = ar.ConfiguredPolynomialModelFactoryIntervalMP(config, mp)
    assert factory.precision().bits() == 128
    y = factory.create_coordinate(domain, 0)
    assert type(y) is ar.ValidatedScalarMultivariateIntervalChebyshevFunctionModelMP
    converted = ar.to_taylor_patch(y)
    assert type(converted) is ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP
    returned = ar.to_chebyshev_patch(converted)
    assert type(returned) is type(y)
    assert returned.domain() == domain
    assert returned.precision().bits() == 128
    point = ar.FloatMPBoundsVector(1, ar.FloatMPBounds(4, mp))
    # Physical Chebyshev patches expose Bounds-valued evaluation even
    # when their stored coefficient family is Interval.
    value = ar.evaluate(returned, point)
    assert type(value) is ar.FloatMPBounds
    assert value.lower().raw() == ar.FloatMP(4, mp)
    assert value.upper().raw() == ar.FloatMP(4, mp)
    assert value.lower().raw().precision().bits() == 128
    assert value.upper().raw().precision().bits() == 128
    identity = factory.create_identity(domain)
    vector = ar.to_taylor_patch(identity)
    assert type(vector) is ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP
    restored = ar.to_chebyshev_patch(vector)
    assert type(restored) is type(identity)
    assert restored.domain() == domain
    empty = ar.to_taylor_patch(factory.create_zeros(0, domain))
    assert empty.result_size() == 0
    assert empty.domain() == domain
    assert empty.precision().bits() == 128



def test_bernstein_basis_conversion_smoke():
    import pyariadne_function as ar

    dp = ar.DoublePrecision()
    x = ar.ValidatedBoundsTaylorModelDP.coordinate(1, 0, dp)
    bernstein = ar.to_bernstein_model(ar.sqr(x))
    assert type(bernstein) is ar.ValidatedBoundsBernsteinModelDP
    chebyshev = ar.to_chebyshev_model(bernstein)
    assert type(chebyshev) is ar.ValidatedBoundsChebyshevModelDP
    assert type(ar.to_taylor_model(bernstein)) is type(x)
    restored = ar.to_bernstein_model(chebyshev)
    assert type(restored) is type(bernstein)
    point = ar.FloatDPBoundsVector(1, ar.FloatDPBounds(ar.exact(0.5), dp))
    value = ar.evaluate(restored, point)
    assert value.lower().raw() == ar.FloatDP(ar.exact(0.25), dp)
    assert value.upper().raw() == ar.FloatDP(ar.exact(0.25), dp)

    mp = ar.MultiplePrecision(128)
    domain = ar.BoxDomainType([{2: 6}])
    factory = ar.ConfiguredPolynomialModelFactoryIntervalMP(
        ar.PolynomialModelConfiguration.bernstein(), mp
    )
    source = factory.create_coordinate(domain, 0)
    assert type(source) is ar.ValidatedScalarMultivariateIntervalBernsteinFunctionModelMP
    taylor = ar.to_taylor_patch(source)
    chebyshev = ar.to_chebyshev_patch(source)
    assert type(taylor) is ar.ValidatedScalarMultivariateIntervalTaylorFunctionModelMP
    assert type(chebyshev) is ar.ValidatedScalarMultivariateIntervalChebyshevFunctionModelMP
    restored = ar.to_bernstein_patch(taylor)
    assert type(restored) is type(source)
    assert type(ar.to_bernstein_patch(chebyshev)) is type(source)
    assert restored.domain() == domain
    assert restored.precision().bits() == 128
    point = ar.FloatMPBoundsVector(1, ar.FloatMPBounds(4, mp))
    value = ar.evaluate(restored, point)
    assert type(value) is ar.FloatMPBounds
    assert value.lower().raw() == ar.FloatMP(4, mp)
    assert value.upper().raw() == ar.FloatMP(4, mp)

    identity = factory.create_identity(domain)
    taylor_vector = ar.to_taylor_patch(identity)
    chebyshev_vector = ar.to_chebyshev_patch(identity)
    assert type(taylor_vector) is ar.ValidatedVectorMultivariateIntervalTaylorFunctionModelMP
    assert type(chebyshev_vector) is ar.ValidatedVectorMultivariateIntervalChebyshevFunctionModelMP
    restored_vector = ar.to_bernstein_patch(chebyshev_vector)
    assert type(restored_vector) is type(identity)
    assert type(ar.to_bernstein_patch(taylor_vector)) is type(identity)
    assert restored_vector.domain() == domain
    assert restored_vector.precision().bits() == 128
    values = ar.evaluate(restored_vector, point)
    assert values[0].lower().raw() == ar.FloatMP(4, mp)
    assert values[0].upper().raw() == ar.FloatMP(4, mp)

    empty = ar.to_bernstein_patch(ar.to_taylor_patch(factory.create_zeros(0, domain)))
    assert type(empty) is type(identity)
    assert empty.result_size() == 0
    assert empty.domain() == domain
    assert empty.precision().bits() == 128


def test_configured_composition_smoke():
    import pytest
    import pyariadne_function as ar

    dp = ar.DoublePrecision()
    config = ar.PolynomialModelConfiguration(
        ar.ApproximationMethod.Taylor, ar.PolynomialBasis.Chebyshev,
        ar.BoundingMethod.Bernstein, 2)
    model_type = ar.ValidatedBoundsChebyshevModelDP
    x = model_type.coordinate(1, 0, dp)
    half = ar.FloatDPBounds(ar.exact(0.5), dp)
    inside = ar.sqr(x + model_type.constant(1, half, dp)) * half - ar.FloatDPBounds(1, dp)
    point = ar.FloatDPBoundsVector(1, ar.FloatDPBounds(ar.exact(0.5), dp))
    result = ar.configured_compose(x, [inside], config)
    assert type(result) is model_type
    assert ar.same(result, ar.compose(x, [inside], ar.BoundingMethod.Bernstein, 2))
    value = ar.evaluate(result, point)
    assert value.lower().raw() == ar.FloatDP(ar.exact(-0.5), dp)
    assert value.upper().raw() == ar.FloatDP(ar.exact(-0.5), dp)
    outputs = ar.configured_compose([x, ar.sqr(x)], [inside], config)
    assert len(outputs) == 2
    assert ar.same(outputs[0], result)
    with pytest.raises(ValueError, match="stored basis"):
        ar.configured_compose(x, [inside], ar.PolynomialModelConfiguration.taylor())

    mp = ar.MultiplePrecision(128)
    config = ar.PolynomialModelConfiguration.taylor()
    factory = ar.ConfiguredPolynomialModelFactoryBoundsMP(config, mp)
    domain = ar.BoxDomainType([{2: 6}])
    outer = factory.create_coordinate(domain, 0)
    identity = factory.create_identity(domain)
    result = ar.configured_compose(outer, identity, config)
    assert type(result) is type(outer)
    assert result.domain() == domain
    assert result.precision().bits() == 128
    point = ar.FloatMPBoundsVector(1, ar.FloatMPBounds(4, mp))
    value = ar.evaluate(result, point)
    assert value.lower().raw() == ar.FloatMP(4, mp)
    assert value.upper().raw() == ar.FloatMP(4, mp)
    vector = ar.configured_compose(identity, identity, config)
    assert type(vector) is type(identity)
    assert vector.result_size() == 1
    empty = ar.configured_compose(factory.create_zeros(0, domain), identity, config)
    assert empty.result_size() == 0
    assert empty.domain() == domain
    assert empty.precision().bits() == 128
