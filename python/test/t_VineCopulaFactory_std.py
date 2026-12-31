#!/usr/bin/env python

import openturns as ot
import openturns.testing as ott
import otvine

factory = otvine.VineCopulaFactory()

ref = ot.ClaytonCopula(2.0)
N = 2500
sample = ref.getSample(N)
distribution = factory.buildAsVineCopula(sample)
print(distribution)
assert distribution.getDimension() == 2
assert "Clayton" in str(distribution.getEdges()[0].getCopula())
for u in sample[:5]:
    ott.assert_almost_equal(distribution.computePDF(u), ref.computePDF(u), 5e-2, 5e-2)
    ott.assert_almost_equal(distribution.computeCDF(u), ref.computeCDF(u), 5e-2, 5e-2)
realization = distribution.getRealization()
print(realization)


def check_family(copula, family_name, rotations):
    for rotation in rotations:
        rotated = otvine.RotatedCopula(copula, rotation)
        sample_i = rotated.getSample(N)
        distribution_i = factory.buildAsVineCopula(sample_i)
        edge_copula = distribution_i.getEdges()[0].getCopula()
        print(edge_copula)
        assert family_name in str(edge_copula)
        if rotation > 0:
            assert f"rotation={rotation}" in str(edge_copula)
        for u in sample_i[:3]:
            ott.assert_almost_equal(distribution_i.computePDF(u),
                                    rotated.computePDF(u), 5e-2, 5e-2)


# normal
R = ot.CorrelationMatrix(2)
R[1, 0] = 0.25
check_family(ot.NormalCopula(R), "NormalCopula", [0])

# student
check_family(ot.StudentCopula(3.5, R), "StudentCopula", [0])

# gumbel
check_family(ot.GumbelCopula(), "GumbelCopula", [0, 90, 180, 270])

# clayton
check_family(ot.ClaytonCopula(2.0), "ClaytonCopula", [0, 90, 180, 270])

# frank (90 and 270 rotations coincide for Frank, as does 180 with 0)
check_family(ot.FrankCopula(3.0), "FrankCopula", [0, 90])

# joe93
check_family(otvine.Joe93Copula(2.0), "Joe93Copula", [0, 90, 180, 270])

# 3D Dissmann fit (native VineCopula return)
trueCopula = otvine.VineCopula(3)
trueCopula.addEdge([0, 1], ot.FrankCopula(3.0))
trueCopula.addEdge([1, 2], ot.GumbelCopula(2.0))
trueCopula.addEdge([0, 2], ot.ClaytonCopula(1.5))
sample = trueCopula.getSample(N)
distribution = factory.build(sample)
print(distribution)
assert "class=VineCopula" in repr(distribution)
assert distribution.getDimension() == 3
for u in sample[:5]:
    ratio = distribution.computePDF(u) / trueCopula.computePDF(u)
    assert 0.5 < ratio < 2.0
assert distribution.getSample(10).getDimension() == 3

# D-vine variant
distribution_dvine = factory.buildDVine(sample)
print(distribution_dvine)
assert distribution_dvine.getDimension() == 3
for u in sample[:5]:
    ratio = distribution_dvine.computePDF(u) / trueCopula.computePDF(u)
    assert 0.5 < ratio < 2.0
