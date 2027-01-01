#!/usr/bin/env python

import openturns as ot
import openturns.testing as ott
import otvine

factory = otvine.VineCopulaFactory()

ot.RandomGenerator.SetSeed(1)
ref = ot.ClaytonCopula(2.0)
N = 10000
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

# C-vine variant
distribution_cvine = factory.buildCVine(sample)
print(distribution_cvine)
assert distribution_cvine.getDimension() == 3
assert distribution_cvine.getSample(10).getDimension() == 3
for u in sample[:5]:
    ratio = distribution_cvine.computePDF(u) / trueCopula.computePDF(u)
    assert 0.5 < ratio < 2.0

# Port of skfolio core fitting tests (independence, AIC selection,
# 4D structure/score checks), adapted: copula samples as inputs,
# factory rank-transforms when outside [0, 1].
print("=== Independence (port of test_select_bivariate_copula_independence) ===")
# Deterministic low-discrepancy independent uniforms (cf. RandomState(42) data)
sobol = ot.SobolSequence(2)
sobol.generate(1024)
sample = sobol.generate(1024)
distribution = factory.build(sample)
for u in sample[:5]:
    ott.assert_almost_equal(distribution.computePDF(u), 1.0, 5e-2, 5e-2)

print()
print("=== Dependent data (port of test_select_bivariate_copula_aic_selection) ===")
# Disturbed uniforms: v = 0.5*u + 0.5*w (cf. skfolio fixture construction)
disturbed = ot.Sample(2048, 2)
for i in range(2048):
    disturbed[i] = [sample[i % 1024][0],
                    0.5 * sample[i % 1024][0] + 0.5 * sample[i % 1024][1]]
distribution = factory.build(disturbed)
# Dependence must be detected: density at the centre exceeds independence
assert distribution.computePDF([0.5, 0.5]) > 1.2

print()
print("=== 4D vine fit (port of test_vine_copula structure/score checks) ===")
ot.RandomGenerator.SetSeed(42)
true_copula = otvine.VineCopula(4)
true_copula.addEdge([0, 1], ot.FrankCopula(3.0))
true_copula.addEdge([1, 2], ot.GumbelCopula(2.0))
true_copula.addEdge([2, 3], otvine.Joe93Copula(2.0))
true_copula.addEdge([0, 2], ot.ClaytonCopula(1.5))
true_copula.addEdge([1, 3], ot.FrankCopula(2.0))
true_copula.addEdge([0, 3], ot.GumbelCopula(1.5))
sample4 = true_copula.getSample(2500)
fitted = factory.build(sample4)
print(fitted)
assert fitted.getDimension() == 4

# Sampling shape (skfolio: model.sample(n_samples).shape == (n, n_assets))
drawn = fitted.getSample(100)
assert drawn.getSize() == 100
assert drawn.getDimension() == 4
for j in range(4):
    ott.assert_almost_equal(drawn.getMarginal(j).computeMean(), [0.5], 0.1, 0.1)

# Density closeness on average (per-point ratios are tail-sensitive):
# training log-likelihood and implied Kendall taus should match the data.
# The greedy sequential fit need not reach the true log-likelihood,
# so allow a 0.25 margin (the check still catches gross misfits).
ll_fitted = fitted.computeLogPDF(sample4).computeMean()[0]
ll_true = true_copula.computeLogPDF(sample4).computeMean()[0]
print(f"mean log-likelihood fitted={ll_fitted}, true={ll_true}")
assert ll_fitted > ll_true - 0.25
tau_data = sample4.computeKendallTau()
tau_fitted = fitted.getSample(2000).computeKendallTau()
for i in range(4):
    for j in range(i + 1, 4):
        assert abs(tau_fitted[i, j] - tau_data[i, j]) < 0.12

# Score: mean log-likelihood of the fitted vine exceeds independence (0)
loglik = sum(fitted.computeLogPDF(u) for u in sample4[:100]) / 100.0
print(f"mean log-likelihood on training sample: {loglik}")
assert loglik > 0.0

print("All tests passed!")
