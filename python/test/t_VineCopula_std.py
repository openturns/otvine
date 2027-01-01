#!/usr/bin/env python

import csv
import gzip
import importlib.util
import os

import openturns as ot
import openturns.testing as ott
import otvine

ot.RandomGenerator.SetSeed(0)

print("=== 3D D-vine: Frank + Gumbel + Clayton ===")
copula = otvine.VineCopula(3)
copula.addEdge([0, 1], ot.FrankCopula(3.0))
copula.addEdge([1, 2], ot.GumbelCopula(2.0))
copula.addEdge([0, 2], ot.ClaytonCopula(1.5))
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
copula4.addEdge([0, 1], ot.FrankCopula(3.0))
copula4.addEdge([1, 2], ot.GumbelCopula(2.0))
copula4.addEdge([2, 3], ot.FrankCopula(2.0))
copula4.addEdge([0, 2], ot.ClaytonCopula(1.5))
copula4.addEdge([1, 3], ot.NormalCopula(ot.CorrelationMatrix(2)))
copula4.addEdge([0, 3], ot.GumbelCopula(1.5))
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
copula2.addEdge([0, 1], ot.GumbelCopula(2.0))
print(repr(copula2))
pdf2 = copula2.computePDF([0.5, 0.5])
print(f"2D PDF={pdf2}")
assert pdf2 > 0.0

print("=== Matrix/collection constructor + accessors ===")
# Build a 3D vine, extract matrix+copulas, construct a new one
copula_m = otvine.VineCopula(3)
copula_m.addEdge([0, 1], ot.FrankCopula(3.0))
copula_m.addEdge([1, 2], ot.GumbelCopula(2.0))
copula_m.addEdge([0, 2], ot.ClaytonCopula(1.5))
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
with ott.assert_raises(TypeError):
    otvine.VineCopula(copula2.getMatrix(), [ot.Normal(2)])
with ott.assert_raises(TypeError):
    copula.addEdge([0, 1], ot.FrankCopula(2.0))
assert copula.getCopulaCollection().getSize() == 3

print("=== Reversed arcs ===")
reversed_copula = otvine.VineCopula(3)
reversed_copula.addEdge([2, 1], ot.FrankCopula(3.0))
reversed_copula.addEdge([1, 0], ot.GumbelCopula(2.0))
reversed_copula.addEdge([0, 2], ot.ClaytonCopula(1.5))
ott.assert_almost_equal(reversed_copula.computePDF(u), copula.computePDF(u[::-1]))

print("=== Non-identity order via matrix ===")
path_copula = otvine.VineCopula(3)
path_copula.addEdge([0, 2], ot.FrankCopula(3.0))
path_copula.addEdge([2, 1], ot.GumbelCopula(2.0))
path_copula.addEdge([0, 1], ot.ClaytonCopula(1.5))
matrix_copula = otvine.VineCopula(path_copula.getMatrix(),
                                  path_copula.getCopulaCollection())
ott.assert_almost_equal(matrix_copula.computePDF(u), path_copula.computePDF(u))

print()
print("=== Tawn pair-copula in conditional tree ===")
tawn_copula = otvine.VineCopula(3)
tawn_copula.addEdge([0, 1], otvine.TawnCopula(2.0, 0.6, 0.3))
tawn_copula.addEdge([1, 2], ot.FrankCopula(2.0))
tawn_copula.addEdge([0, 2], ot.GumbelCopula(1.5))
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
            sample_reference.getMarginal(j), 0.001)
        assert result.getPValue() > 0.001

print()
print("=== Persistence of partially built vine ===")
partial = otvine.VineCopula(3)
partial.addEdge([0, 1], ot.FrankCopula(3.0))
study = ot.Study()
study.setStorageManager(ot.XMLStorageManager("vine_copula_partial.xml"))
study.add("partial", partial)
study.save()
loaded_study = ot.Study()
loaded_study.setStorageManager(ot.XMLStorageManager("vine_copula_partial.xml"))
loaded_study.load()
loaded_partial = otvine.VineCopula()
loaded_study.fillObject("partial", loaded_partial)
loaded_partial.addEdge([1, 2], ot.GumbelCopula(2.0))
loaded_partial.addEdge([0, 2], ot.ClaytonCopula(1.5))
ott.assert_almost_equal(loaded_partial.computePDF(u), pdf)
os.remove("vine_copula_partial.xml")

print()
print("=== General R-vine (C-vine star) via graph constructor ===")
star = otvine.VineCopula(["A", "B", "C", "D"], [
    otvine.VineEdge("A", "B", [], ot.FrankCopula(3.0)),
    otvine.VineEdge("A", "C", [], ot.GumbelCopula(2.0)),
    otvine.VineEdge("A", "D", [], ot.ClaytonCopula(1.5)),
    otvine.VineEdge("B", "C", ["A"], ot.FrankCopula(2.0)),
    otvine.VineEdge("B", "D", ["A"], ot.GumbelCopula(1.5)),
    otvine.VineEdge("C", "D", ["A", "B"], ot.ClaytonCopula(2.0)),
])
u_star = [0.3, 0.5, 0.7, 0.4]
assert star.computePDF(u_star) > 0.0
rebuilt_star = otvine.VineCopula(list(star.getDescription()), star.getEdges())
ott.assert_almost_equal(rebuilt_star.computePDF(u_star), star.computePDF(u_star))
if hasattr(otvine, "VinecopCopula"):
    reference_star = otvine.VinecopCopula(star.getMatrix(),
                                          star.getCopulaCollection())
    ott.assert_almost_equal(star.computePDF(u_star),
                            reference_star.computePDF(u_star), 1e-9, 1e-12)
assert star.getSample(10).getDimension() == 4

print()
print("=== Component pool (named variables) ===")
named = otvine.VineCopula(["A", "B", "C"])
assert named.getComponentId("B") == 1
assert named.getComponentName(2) == "C"
named.addEdge("A", "B", [], ot.FrankCopula(3.0))
named.addEdge("B", "C", [], ot.GumbelCopula(2.0))
named.addEdge("A", "C", ["B"], ot.ClaytonCopula(1.5))
ott.assert_almost_equal(named.computePDF(u), pdf)
edges = named.getEdges()
assert [(e.first, e.second, list(e.conditioning)) for e in edges] == [
    ("A", "B", []), ("B", "C", []), ("A", "C", ["B"])]
graph = otvine.VineCopula(["A", "B", "C"], edges)
ott.assert_almost_equal(graph.computePDF(u), pdf)
assert list(graph.getDescription()) == ["A", "B", "C"]

# incremental pool creation
dyn = otvine.VineCopula(["X"])
assert dyn.addComponent("Y") == 1
assert dyn.addComponent("Z") == 2
assert dyn.getComponentName(0) == "X"
dyn.addEdge("X", "Y", [], ot.GumbelCopula(2.0))
assert [(e.first, e.second) for e in dyn.getEdges()] == [("X", "Y")]

# pool errors
with ott.assert_raises(TypeError):
    named.addComponent("D")  # after edges
with ott.assert_raises(TypeError):
    otvine.VineCopula(["A", "A"])
with ott.assert_raises(TypeError):
    named.getComponentId("Z")
with ott.assert_raises(IndexError):
    named.getComponentName(3)
fresh = otvine.VineCopula(["A", "B", "C"])
fresh.addEdge("A", "B", [], ot.FrankCopula(3.0))
fresh.addEdge("B", "C", [], ot.GumbelCopula(2.0))
with ott.assert_raises(TypeError):
    fresh.addEdge("A", "C", [], ot.ClaytonCopula(1.5))  # missing conditioning
with ott.assert_raises(TypeError):
    fresh.addEdge("A", "C", ["A"], ot.ClaytonCopula(1.5))  # overlap

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(copula)
# Covariance/Spearman/Kendall require multi-dimensional quadrature over the
# (slow) CDF; skip them (moments already cover mean/stddev/skewness/kurtosis)
validation.skipCorrelation()
validation.skipDependenceMeasures()
validation.run()

print("=== General R-vine PDF vs vinecopulib reference (fitted, 8d) ===")
if hasattr(otvine, "VinecopCopula"):
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "sp500_dataset.csv.gz")
    with gzip.open(path, "rt") as stream:
        reader = csv.reader(stream)
        next(reader)
        rows = [row for row in reader if row and row[0] >= "2014-01-01"]
    prices = [[float(x) for x in row[1:9]] for row in rows]
    returns = [[prices[i][j] / prices[i - 1][j] - 1.0 for j in range(8)]
               for i in range(1, len(prices))]
    size = len(returns)
    uniforms = ot.Sample(size, 8)
    for j in range(8):
        order = sorted(range(size), key=lambda i: returns[i][j])
        for rank, idx in enumerate(order):
            uniforms[idx, j] = (rank + 1) / (size + 1.0)
    factory = otvine.VineCopulaFactory()
    factory.setAllowRotations(False)
    fitted = factory.buildAsVineCopula(uniforms)
    reference = otvine.VinecopCopula(fitted.getMatrix(),
                                     fitted.getCopulaCollection())
    for point in uniforms[:32]:
        ott.assert_almost_equal(fitted.computeLogPDF(point),
                                reference.computeLogPDF(point), 1e-9, 1e-10)

print("=== toPydot graph export ===")
if importlib.util.find_spec("pydot") is not None:
    graph = star.toPydot()
    assert len(graph.get_nodes()) == 4
    assert len(graph.get_edges()) == 6
    assert any("A, B" in str(edge.get_label()) for edge in graph.get_edges())
    assert any("Clayton" in str(edge.get_label()) for edge in graph.get_edges())
else:
    print("pydot not available: skipping")

print("=== getMarginal ===")
abc = otvine.VineCopula(["A", "B", "C"])
abc.addEdge("A", "B", [], ot.FrankCopula(3.0))
abc.addEdge("B", "C", [], ot.GumbelCopula(2.0))
abc.addEdge("A", "C", ["B"], ot.ClaytonCopula(1.5))
# getSample preserves the component names (and the factory then
# preserves the sample description in the fitted vine)
abc_sample = abc.getSample(10)
assert list(abc_sample.getDescription()) == ["A", "B", "C"]
abc_fitted = otvine.VineCopulaFactory().buildAsVineCopula(abc_sample)
assert list(abc_fitted.getDescription()) == ["A", "B", "C"]
# first-tree pair: exact edge copula
ott.assert_almost_equal(abc.getMarginal([0, 1]).computePDF([0.3, 0.6]),
                        ot.FrankCopula(3.0).computePDF([0.3, 0.6]), 1e-10, 1e-10)
# single component: uniform
ott.assert_almost_equal(abc.getMarginal([2]).computePDF([0.3]), 1.0, 1e-10, 1e-10)
# non-sub-vine pair: numerical-integration marginal, not the
# conditional Clayton copula (reference value by 1D quadrature)
ott.assert_almost_equal(abc.getMarginal([0, 2]).computePDF([0.3, 0.8]),
                        0.421728, 1e-2, 1e-3)
# sub-vine of a 4D D-vine: same pair copulas as the 3-node vine
dvine4 = otvine.VineCopula(["A", "B", "C", "D"])
dvine4.addEdge("A", "B", [], ot.FrankCopula(3.0))
dvine4.addEdge("B", "C", [], ot.GumbelCopula(2.0))
dvine4.addEdge("C", "D", [], ot.FrankCopula(2.0))
dvine4.addEdge("A", "C", ["B"], ot.ClaytonCopula(1.5))
dvine4.addEdge("B", "D", ["C"], ot.GumbelCopula(1.5))
dvine4.addEdge("A", "D", ["B", "C"], ot.ClaytonCopula(2.0))
ott.assert_almost_equal(dvine4.getMarginal([0, 1, 2]).computePDF([0.3, 0.6, 0.8]),
                        abc.computePDF([0.3, 0.6, 0.8]), 1e-10, 1e-10)
# Sequential sampling consistency in dimension 4: Frank(3) pair
# (A, B) must be stronger than Frank(2) pair (C, D), and the mean
# log-density on own samples must be positive
ot.RandomGenerator.SetSeed(0)
dvine4_sample = dvine4.getSample(10000)
tau4 = dvine4_sample.computeKendallTau()
assert 0.25 < tau4[0, 1] < 0.37
assert 0.16 < tau4[2, 3] < 0.27
assert dvine4.computeLogPDF(dvine4_sample).computeMean()[0] > 0.0
with ott.assert_raises(TypeError):
    abc.getMarginal([0, 3])  # out of bounds
with ott.assert_raises(TypeError):
    abc.getMarginal([1, 1])  # duplicate

print("All tests passed!")
