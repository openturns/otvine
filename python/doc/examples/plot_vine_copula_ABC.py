"""
Vine copula with named components
=================================

A vine copula decomposes the dependence between ``d`` variables into
:math:`\frac{d (d-1)}{2}` bivariate pair-copulas arranged in ``d - 1`` trees.
In the first tree, pair-copulas act on unconditional variables. In
higher trees, they act on variables *conditional* on the variables
shared with the previous tree (the conditioning set).

The first tree of a **D-vine** is a path: each variable has at most two
neighbours, and the variable order matters. A general **R-vine** allows
any first tree, provided higher trees satisfy the proximity condition:
two edges of a tree can only be connected in the next tree if they
share a node. The **C-vine** is the star special case of an R-vine:
one central variable connected to all others, with nested
conditioning on it. Fitting a general R-vine (as
``otvine.VineCopulaFactory`` does by maximum spanning trees)
searches over all those structures at once.
"""

# %%
import importlib.util
import io
import shutil

import matplotlib.pyplot as plt
import openturns as ot
import otvine


def show_vine(vine, title):
    """Render the vine structure with pydot, if available."""
    if importlib.util.find_spec("pydot") is None or shutil.which("dot") is None:
        print(f"pydot/graphviz not available: skipping graph of {title}")
        return
    png = vine.toPydot().create_png()
    plt.imshow(plt.imread(io.BytesIO(png)))
    plt.axis("off")
    plt.title(title)


# %%
# Three components A, B, C: the simplest vine (a D-vine, hence also an
# R-vine). Tree 1 couples (A, B) and (B, C) unconditionally; tree 2
# couples A and C conditional on B.
vine = otvine.VineCopula(["A", "B", "C"])
vine.addEdge("A", "B", [], ot.FrankCopula(3.0))
vine.addEdge("B", "C", [], ot.GumbelCopula(2.0))
vine.addEdge("A", "C", ["B"], ot.ClaytonCopula(1.5))
for edge in vine.getEdges():
    conditioning = " | " + ", ".join(edge.conditioning) if edge.conditioning else ""
    print(f"{edge.first}-{edge.second}{conditioning}: {edge.copula}")
show_vine(vine, "3-node vine")

# %%
# Density and sampling work as for any OpenTURNS copula distribution
point = [0.3, 0.6, 0.8]
print("PDF at", point, ":", vine.computePDF(point))
ot.RandomGenerator.SetSeed(0)
sample = vine.getSample(5)
print(sample)

# %%
# Four components arranged as a D-vine (path A-B-C-D): tree 1 is the
# path, and conditioning sets are the intermediate variables.
dvine = otvine.VineCopula(["A", "B", "C", "D"])
dvine.addEdge("A", "B", [], ot.FrankCopula(3.0))
dvine.addEdge("B", "C", [], ot.GumbelCopula(2.0))
dvine.addEdge("C", "D", [], ot.FrankCopula(2.0))
dvine.addEdge("A", "C", ["B"], ot.ClaytonCopula(1.5))
dvine.addEdge("B", "D", ["C"], ot.GumbelCopula(1.5))
dvine.addEdge("A", "D", ["B", "C"], ot.ClaytonCopula(2.0))
show_vine(dvine, "D-vine (path A-B-C-D)")

# %%
# Five components arranged as a general R-vine (fork): tree 1 is
# neither a path (C has degree 3) nor a star (no variable is connected
# to all others), and higher trees follow from the proximity
# condition. Built through the graph constructor.
rvine = otvine.VineCopula(["A", "B", "C", "D", "E"], [
    otvine.VineEdge("A", "B", [], ot.FrankCopula(3.0)),
    otvine.VineEdge("B", "C", [], ot.GumbelCopula(2.0)),
    otvine.VineEdge("C", "D", [], ot.FrankCopula(2.0)),
    otvine.VineEdge("C", "E", [], ot.ClaytonCopula(1.5)),
    otvine.VineEdge("A", "C", ["B"], ot.ClaytonCopula(1.5)),
    otvine.VineEdge("B", "D", ["C"], ot.GumbelCopula(1.5)),
    otvine.VineEdge("D", "E", ["C"], ot.FrankCopula(2.0)),
    otvine.VineEdge("A", "D", ["B", "C"], ot.ClaytonCopula(2.0)),
    otvine.VineEdge("B", "E", ["C", "D"], ot.GumbelCopula(1.5)),
    otvine.VineEdge("A", "E", ["B", "C", "D"], ot.ClaytonCopula(1.5)),
])
for edge in rvine.getEdges():
    conditioning = " | " + ", ".join(edge.conditioning) if edge.conditioning else ""
    print(f"{edge.first}-{edge.second}{conditioning}: {edge.copula}")
show_vine(rvine, "R-vine (fork)")

# %%
# Four components arranged as a C-vine (star centred on A), also built
# through the graph constructor. Higher trees now condition on A
# (and then A, B):
cvine = otvine.VineCopula(["A", "B", "C", "D"], [
    otvine.VineEdge("A", "B", [], ot.FrankCopula(3.0)),
    otvine.VineEdge("A", "C", [], ot.GumbelCopula(2.0)),
    otvine.VineEdge("A", "D", [], ot.ClaytonCopula(1.5)),
    otvine.VineEdge("B", "C", ["A"], ot.FrankCopula(2.0)),
    otvine.VineEdge("B", "D", ["A"], ot.GumbelCopula(1.5)),
    otvine.VineEdge("C", "D", ["A", "B"], ot.ClaytonCopula(2.0)),
])
show_vine(cvine, "C-vine (star centred on A)")

# %%
# The structure alone changes the model: at the same point the D- and
# C-vines give different densities, and their samples have different
# dependence patterns. A general R-vine interpolates between such
# arrangements instead of fixing a path (D-vine) or a centre (C-vine).
point4 = [0.3, 0.5, 0.7, 0.4]
print("D-vine PDF:", dvine.computePDF(point4))
print("C-vine PDF:", cvine.computePDF(point4))
print("R-vine PDF:", rvine.computePDF(point4 + [0.6]))
