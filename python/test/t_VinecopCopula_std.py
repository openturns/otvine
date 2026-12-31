#!/usr/bin/env python

import os
import openturns as ot
import openturns.testing as ott
import otvine

ot.RandomGenerator.SetSeed(0)

print("=== 3D D-vine: matrix/collection constructor ===")
copula = otvine.VineCopula(3)
copula.addEdge([0, 1], ot.FrankCopula(3.0))
copula.addEdge([1, 2], ot.GumbelCopula(2.0))
copula.addEdge([0, 2], ot.ClaytonCopula(1.5))
mat = copula.getMatrix()
copulas = copula.getCopulaCollection()
print(f"Matrix dim={mat.getNbRows()}x{mat.getNbColumns()}")
print(f"Nb copulas={len(copulas)}")

# Construct VinecopCopula from matrix + copulas
vc = otvine.VinecopCopula(mat, copulas)
print(vc)
print(repr(vc))

u = [0.3, 0.5, 0.7]
pdf0 = copula.computePDF(u)
pdf = vc.computePDF(u)
print(f"Native PDF={pdf0}, Vinecop PDF={pdf}")
assert pdf > 0.0
ott.assert_almost_equal(pdf0, pdf, 1e-7, 0.0)

sample = vc.getSample(100)
assert sample.getSize() == 100
assert sample.getDimension() == 3
print(f"Sample mean={sample.computeMean()}")

r = vc.getRealization()
assert r.getDimension() == 3

print("=== 4D D-vine ===")
copula4 = otvine.VineCopula(4)
copula4.addEdge([0, 1], ot.FrankCopula(3.0))
copula4.addEdge([1, 2], ot.GumbelCopula(2.0))
copula4.addEdge([2, 3], ot.FrankCopula(2.0))
copula4.addEdge([0, 2], ot.ClaytonCopula(1.5))
copula4.addEdge([1, 3], ot.NormalCopula(ot.CorrelationMatrix(2)))
copula4.addEdge([0, 3], ot.GumbelCopula(1.5))
mat4 = copula4.getMatrix()
copulas4 = copula4.getCopulaCollection()

vc4 = otvine.VinecopCopula(mat4, copulas4)
pdf4_0 = copula4.computePDF([0.3, 0.4, 0.5, 0.6])
pdf4 = vc4.computePDF([0.3, 0.4, 0.5, 0.6])
print(f"4D Native PDF={pdf4_0}, Vinecop PDF={pdf4}")
assert pdf4 > 0.0
ott.assert_almost_equal(pdf4_0, pdf4, 1e-7, 0.0)

sample4 = vc4.getSample(50)
assert sample4.getSize() == 50
assert sample4.getDimension() == 4

print()
print("=== Distribution consistency (two-sample KS) ===")
ot.RandomGenerator.SetSeed(0)
sample_native = copula.getSample(500)
sample_vc = vc.getSample(500)
alpha = 0.001
for j in range(3):
    marg_native = sample_native.getMarginal(j)
    marg_vc = sample_vc.getMarginal(j)
    result = ot.HypothesisTest.TwoSamplesKolmogorov(marg_native, marg_vc, alpha)
    pval = result.getPValue()
    print(f"  Marginal {j}: p-value={pval:.4f}")
    assert pval > alpha, f"Marginal {j} KS test failed (p={pval})"

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(vc)
# Covariance/Spearman/Kendall require multi-dimensional quadrature over the
# (slow) CDF; skip them (moments already cover mean/stddev/skewness/kurtosis)
validation.skipCorrelation()
validation.skipDependenceMeasures()
validation.run()

print()
print("=== Persistence (vinecopulib JSON) ===")
study = ot.Study()
study.setStorageManager(ot.XMLStorageManager("vinecop_copula.xml"))
study.add("vc", vc)
study.save()
loaded_study = ot.Study()
loaded_study.setStorageManager(ot.XMLStorageManager("vinecop_copula.xml"))
loaded_study.load()
loaded_vc = ot.Distribution()
loaded_study.fillObject("vc", loaded_vc)
ott.assert_almost_equal(loaded_vc.computePDF(u), pdf)
os.remove("vinecop_copula.xml")

print("All tests passed!")
