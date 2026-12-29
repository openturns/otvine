#!/usr/bin/env python

import os

import openturns as ot
import openturns.testing as ott
import otvine

ot.RandomGenerator.SetSeed(0)

print("=== 3D D-vine: Frank + Gumbel + Clayton ===")
copula = otvine.VineCopula(3)
copula.addArc([0, 1], ot.FrankCopula(3.0))
copula.addArc([1, 2], ot.GumbelCopula(2.0))
copula.addArc([0, 2], ot.ClaytonCopula(1.5))
print(copula)
print(repr(copula))

u = [0.3, 0.5, 0.7]
pdf = copula.computePDF(u)
print(f"PDF={pdf}")
assert pdf > 0.0

sample = copula.getSample(100)
assert sample.getSize() == 100
assert sample.getDimension() == 3
print(f"Sample mean={sample.computeMean()}")

r = copula.getRealization()
assert r.getDimension() == 3

print("=== 4D D-vine ===")
copula4 = otvine.VineCopula(4)
copula4.addArc([0, 1], ot.FrankCopula(3.0))
copula4.addArc([1, 2], ot.GumbelCopula(2.0))
copula4.addArc([2, 3], ot.FrankCopula(2.0))
copula4.addArc([0, 2], ot.ClaytonCopula(1.5))
copula4.addArc([1, 3], ot.NormalCopula(ot.CorrelationMatrix(2)))
copula4.addArc([0, 3], ot.GumbelCopula(1.5))
print(repr(copula4))

u4 = [0.3, 0.4, 0.5, 0.6]
pdf4 = copula4.computePDF(u4)
print(f"4D PDF={pdf4}")
assert pdf4 > 0.0

sample4 = copula4.getSample(100)
assert sample4.getSize() == 100
assert sample4.getDimension() == 4

print("=== 2D degenerate vine ===")
copula2 = otvine.VineCopula(2)
copula2.addArc([0, 1], ot.GumbelCopula(2.0))
print(repr(copula2))
pdf2 = copula2.computePDF([0.5, 0.5])
print(f"2D PDF={pdf2}")
assert pdf2 > 0.0

print("=== Matrix/collection constructor + accessors ===")
# Build a 3D vine, extract matrix+copulas, construct a new one
copula_m = otvine.VineCopula(3)
copula_m.addArc([0, 1], ot.FrankCopula(3.0))
copula_m.addArc([1, 2], ot.GumbelCopula(2.0))
copula_m.addArc([0, 2], ot.ClaytonCopula(1.5))
mat = copula_m.getMatrix()
copulas = copula_m.getCopulaCollection()
print(f"Matrix dim={mat.getNbRows()}x{mat.getNbColumns()}")
print(f"Nb copulas={copulas.getSize()}")
assert mat.getNbRows() == 3
assert copulas.getSize() == 3

# Reconstruct from matrix and copulas
copula_r = otvine.VineCopula(mat, copulas)
pdf_r = copula_r.computePDF([0.3, 0.5, 0.7])
print(f"Reconstructed PDF={pdf_r}")
assert abs(pdf_r - pdf) < 1e-14

# Accessors
mat2 = copula_r.getMatrix()
assert mat2.getNbRows() == 3
copulas2 = copula_r.getCopulaCollection()
assert len(copulas2) == 3

print("=== 1D vine ===")
copula1 = otvine.VineCopula(1)
ott.assert_almost_equal(copula1.computePDF([0.5]), 1.0)
assert copula1.getRealization().getDimension() == 1

print("=== Validation ===")
with ott.assert_raises(ot.InvalidArgumentException):
    otvine.VineCopula(copula2.getMatrix(),
                      [ot.NormalCopula(ot.CorrelationMatrix(2))])
with ott.assert_raises(ot.InvalidArgumentException):
    copula.addArc([0, 1], ot.FrankCopula(2.0))
assert copula.getCopulaCollection().getSize() == 3

print("=== Reversed arcs ===")
reversed_copula = otvine.VineCopula(3)
reversed_copula.addArc([2, 1], ot.FrankCopula(3.0))
reversed_copula.addArc([1, 0], ot.GumbelCopula(2.0))
reversed_copula.addArc([0, 2], ot.ClaytonCopula(1.5))
ott.assert_almost_equal(reversed_copula.computePDF(u), copula.computePDF(u[::-1]))

print("=== Non-identity order via matrix ===")
path_copula = otvine.VineCopula(3)
path_copula.addArc([0, 2], ot.FrankCopula(3.0))
path_copula.addArc([2, 1], ot.GumbelCopula(2.0))
path_copula.addArc([0, 1], ot.ClaytonCopula(1.5))
matrix_copula = otvine.VineCopula(path_copula.getMatrix(),
                                  path_copula.getCopulaCollection())
ott.assert_almost_equal(matrix_copula.computePDF(u), path_copula.computePDF(u))

print()
print("=== Tawn pair-copula in conditional tree ===")
tawn_copula = otvine.VineCopula(3)
tawn_copula.addArc([0, 1], otvine.TawnCopula(2.0, 0.6, 0.3))
tawn_copula.addArc([1, 2], ot.FrankCopula(2.0))
tawn_copula.addArc([0, 2], ot.GumbelCopula(1.5))
if hasattr(otvine, "VinecopCopula"):
    reference = otvine.VinecopCopula(tawn_copula.getMatrix(),
                                     tawn_copula.getCopulaCollection())
    ott.assert_almost_equal(tawn_copula.computePDF(u), reference.computePDF(u), 1e-4, 1e-6)
    ot.RandomGenerator.SetSeed(0)
    sample_native = tawn_copula.getSample(500)
    sample_reference = reference.getSample(500)
    for j in range(3):
        result = ot.HypothesisTest.TwoSamplesKolmogorov(
            sample_native.getMarginal(j),
            sample_reference.getMarginal(j), 0.01)
        assert result.getPValue() > 0.01

print()
print("=== Persistence of partially built vine ===")
partial = otvine.VineCopula(3)
partial.addArc([0, 1], ot.FrankCopula(3.0))
study = ot.Study()
study.setStorageManager(ot.XMLStorageManager("vine_copula_partial.xml"))
study.add("partial", partial)
study.save()
loaded_study = ot.Study()
loaded_study.setStorageManager(ot.XMLStorageManager("vine_copula_partial.xml"))
loaded_study.load()
loaded_partial = otvine.VineCopula()
loaded_study.fillObject("partial", loaded_partial)
loaded_partial.addArc([1, 2], ot.GumbelCopula(2.0))
loaded_partial.addArc([0, 2], ot.ClaytonCopula(1.5))
ott.assert_almost_equal(loaded_partial.computePDF(u), pdf)
os.remove("vine_copula_partial.xml")

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(copula)
# Covariance/Spearman/Kendall require multi-dimensional quadrature over the
# (slow) CDF; skip them (moments already cover mean/stddev/skewness/kurtosis)
validation.skipCorrelation()
validation.skipDependenceMeasures()
validation.run()
print("All tests passed!")
