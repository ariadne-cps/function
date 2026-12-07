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



def test_taylor_remainder_policies():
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
