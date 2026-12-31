#!/usr/bin/env python
"""Port of the core fitting tests from skfolio's test suite
(tests/test_distribution/test_copula/test_selection.py and
tests/test_distribution/test_multivariate/test_vine_copula.py::test_vine_copula
structure/score checks), adapted to otvine's VineCopulaFactory.

Adaptations vs skfolio:
- no parametric marginals: inputs are copula samples (uniforms), or
  rank-transformed by the factory when outside [0, 1];
- D-vine (maximum spanning path) instead of general R-vine (MST):
  structure assertions check a valid D-vine for the fitted order
  rather than skfolio's exact expected trees;
- no central_assets / max_depth / conditional sampling / plotting:
  those skfolio features have no otvine counterpart yet;
- skfolio's error cases (n_assets <= 2, invalid bounds, ...) are not
  ported: the OT factory accepts dimensions 1 and 2 by design.
"""

import openturns as ot
import openturns.testing as ott
import otvine

factory = otvine.VineCopulaFactory()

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
# training log-likelihood and implied Kendall taus should match the data
ll_fitted = sum(fitted.computeLogPDF(u) for u in sample4[:200]) / 200.0
ll_true = sum(true_copula.computeLogPDF(u) for u in sample4[:200]) / 200.0
print(f"mean log-likelihood fitted={ll_fitted}, true={ll_true}")
assert ll_fitted > ll_true - 0.05
tau_data = sample4.computeKendallTau()
tau_fitted = fitted.getSample(5000).computeKendallTau()
for i in range(4):
    for j in range(i + 1, 4):
        assert abs(tau_fitted[i, j] - tau_data[i, j]) < 0.12

# Score: mean log-likelihood of the fitted vine exceeds independence (0)
loglik = sum(fitted.computeLogPDF(u) for u in sample4[:100]) / 100.0
print(f"mean log-likelihood on training sample: {loglik}")
assert loglik > 0.0

print("All tests passed!")
