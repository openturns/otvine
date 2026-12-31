#!/usr/bin/env python

import openturns as ot
import openturns.testing as ott
import otvine

# Test default constructor
dist = otvine.JohnsonSU()
print(dist)
print(repr(dist))
assert "JohnsonSU" in str(dist)
ott.assert_almost_equal(dist.getParameter(), [0.0, 1.0, 0.0, 1.0])

# Test parameter constructor
dist = otvine.JohnsonSU(0.5, 1.5, 0.1, 2.0)
print(dist)
assert "JohnsonSU" in str(dist)

# Test accessors
assert dist.getA() == 0.5
assert dist.getB() == 1.5
assert dist.getLoc() == 0.1
assert dist.getScale() == 2.0

# Test get/set parameter
param = dist.getParameter()
print(param)
assert param[0] == 0.5
assert param[1] == 1.5
assert param[2] == 0.1
assert param[3] == 2.0
desc = dist.getParameterDescription()
print(desc)
assert list(desc) == ["a", "b", "loc", "scale"]

# Known values: standard JohnsonSU(0, 1, 0, 1) is N(0,1) transformed
# by sinh, median 0, CDF(0) = 0.5, PDF(0) = phi(0)
standard = otvine.JohnsonSU(0.0, 1.0, 0.0, 1.0)
ott.assert_almost_equal(standard.computeCDF([0.0]), 0.5)
ott.assert_almost_equal(standard.computePDF([0.0]), 0.3989422804014327)

# CDF/quantile roundtrip
for x in [-2.0, -0.5, 0.0, 0.7, 3.0]:
    q = dist.computeScalarQuantile(dist.computeCDF([x]))
    ott.assert_almost_equal(q, x, 1e-8, 1e-8)

# Test sample
sample = dist.getSample(100)
assert sample.getSize() == 100
assert sample.getDimension() == 1

# Test factory (Cobyla MLE on scaled parameters)
factory = otvine.JohnsonSUFactory()
print(factory)
ot.RandomGenerator.SetSeed(42)
fitted = factory.buildAsJohnsonSU(dist.getSample(10000))
print(fitted)
for got, expected in zip(fitted.getParameter(), [0.5, 1.5, 0.1, 2.0]):
    ott.assert_almost_equal(got, expected, 0.0, 0.1)
assert isinstance(factory.build(dist.getSample(1000)), ot.Distribution)
moments_params = factory.buildMethodOfMoments(dist.getSample(1000)).getParameter()
print(moments_params)
assert moments_params[1] == 1.0
assert all(abs(value) < 1e6 for value in moments_params)
ott.assert_almost_equal(factory.buildAsJohnsonSU([0.5, 1.5, 0.1, 2.0]).getParameter(),
                        [0.5, 1.5, 0.1, 2.0])
ott.assert_almost_equal(factory.buildAsJohnsonSU().getParameter(), [0.0, 1.0, 0.0, 1.0])
for bad_sample in [ot.Sample([[1.0], [1.0], [1.0]]),
                   ot.Sample([[1.0, 2.0], [2.0, 3.0], [3.0, 1.0]])]:
    try:
        factory.buildAsJohnsonSU(bad_sample)
        raise AssertionError("expected an exception")
    except TypeError:
        pass

# Test validation
ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(dist)
validation.setEntropyTolerance(1e-2)
validation.run()
