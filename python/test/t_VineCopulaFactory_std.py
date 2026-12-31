#!/usr/bin/env python

import openturns as ot
import openturns.testing as ott
import otvine

factory = otvine.VineCopulaFactory()

ref = ot.ClaytonCopula(2.0)
N = 2500
sample = ref.getSample(N)
distribution = factory.build(sample)
print(distribution)
assert "Clayton" in str(distribution)
for u in sample[:5]:
    ott.assert_almost_equal(distribution.computePDF(u), ref.computePDF(u), 5e-2, 5e-2)
    ott.assert_almost_equal(distribution.computeCDF(u), ref.computeCDF(u), 5e-2, 5e-2)
realization = distribution.getRealization()
print(realization)

# check get the same distributions after inference
factory.setNative(True)

# normal
R = ot.CorrelationMatrix(2)
R[1, 0] = 0.25
copula = ot.NormalCopula(R)
sample = copula.getSample(N)
distribution = factory.build(sample)
print(distribution)
assert "NormalCopula" in str(distribution)

# student
copula = ot.StudentCopula(3.5, R)
sample = copula.getSample(N)
distribution = factory.build(sample)
print(distribution)
assert "StudentCopula" in str(distribution)

copula = ot.GumbelCopula()
for rotation in [0, 90, 180, 270]:
    rotated = otvine.RotatedCopula(copula, rotation)
    sample = rotated.getSample(N)
    distribution = factory.build(sample)
    print(distribution)
    assert "GumbelCopula" in str(distribution)
    if rotation > 0:
        assert f"rotation={rotation}" in str(distribution)

copula = ot.ClaytonCopula(2.0)
for rotation in [0, 90, 180, 270]:
    rotated = otvine.RotatedCopula(copula, rotation)
    sample = rotated.getSample(N)
    distribution = factory.build(sample)
    print(distribution)
    assert "ClaytonCopula" in str(distribution)
    if rotation > 0:
        assert f"rotation={rotation}" in str(distribution)

# frank (90 and 270 rotations coincide for Frank)
copula = ot.FrankCopula(3.0)
for rotation in [0, 90, 180]:
    rotated = otvine.RotatedCopula(copula, rotation)
    sample = rotated.getSample(N)
    distribution = factory.build(sample)
    print(distribution)
    assert "FrankCopula" in str(distribution)
    if rotation > 0:
        assert f"rotation={rotation}" in str(distribution)

# joe93
copula = otvine.Joe93Copula(2.0)
for rotation in [0, 90, 180, 270]:
    rotated = otvine.RotatedCopula(copula, rotation)
    sample = rotated.getSample(N)
    distribution = factory.build(sample)
    print(distribution)
    assert "Joe93Copula" in str(distribution)
    if rotation > 0:
        assert f"rotation={rotation}" in str(distribution)

# 3D Dissmann fit (non-native return)
factory.setNative(False)
trueCopula = otvine.VineCopula(3)
trueCopula.addEdge([0, 1], ot.FrankCopula(3.0))
trueCopula.addEdge([1, 2], ot.GumbelCopula(2.0))
trueCopula.addEdge([0, 2], ot.ClaytonCopula(1.5))
sample = trueCopula.getSample(N)
distribution = factory.build(sample)
print(distribution)
assert distribution.getDimension() == 3
for u in sample[:5]:
    ratio = distribution.computePDF(u) / trueCopula.computePDF(u)
    assert 0.5 < ratio < 2.0
assert distribution.getSample(10).getDimension() == 3
