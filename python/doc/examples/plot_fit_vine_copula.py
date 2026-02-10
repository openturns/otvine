"""
Estimate a Vine copula
======================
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
# Generate a sample from a 4-dimensional D-vine copula
ot.RandomGenerator.SetSeed(0)
true_copula = otvine.VineCopula(["A", "B", "C", "D"])
true_copula.addEdge("A", "B", [], ot.FrankCopula(3.0))
true_copula.addEdge("B", "C", [], ot.GumbelCopula(2.0))
true_copula.addEdge("C", "D", [], ot.FrankCopula(2.0))
true_copula.addEdge("A", "C", ["B"], ot.ClaytonCopula(1.5))
true_copula.addEdge("B", "D", ["C"], ot.GumbelCopula(1.5))
true_copula.addEdge("A", "D", ["B", "C"], ot.ClaytonCopula(2.0))
sample = true_copula.getSample(1000)

# %%
# The true vine used to generate the sample
for edge in true_copula.getEdges():
    conditioning = " | " + ", ".join(edge.conditioning) if edge.conditioning else ""
    print(f"{edge.first}-{edge.second}{conditioning}: {edge.copula}")
show_vine(true_copula, "True D-vine")

# %%
# Estimate a general R-vine copula and show its structure (the
# fitted first tree need not be the true D-vine path)
factory = otvine.VineCopulaFactory()
distribution = factory.buildAsVineCopula(sample)
for edge in distribution.getEdges():
    conditioning = " | " + ", ".join(edge.conditioning) if edge.conditioning else ""
    print(f"{edge.first}-{edge.second}{conditioning}: {edge.copula}")
show_vine(distribution, "Fitted R-vine")

# %%
# The fitted vine has a different structure and pair families from
# the true D-vine: vine representations are not unique, and the
# sequential maximum-spanning-tree fit only greedily maximizes
# each tree (here it prefers the strongest marginal pairs first).
# The densities are nevertheless close on the sample:
print("mean log-likelihood (fitted):",
      distribution.computeLogPDF(sample).computeMean()[0])
print("mean log-likelihood (true):  ",
      true_copula.computeLogPDF(sample).computeMean()[0])
