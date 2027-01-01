"""
    otvine --- An OpenTURNS module
    ==================================

    Contents
    --------
      'otvine' is a module for OpenTURNS

"""

# flake8: noqa

# ensures swig type tables order & dll load
import openturns as _ot

from .otvine import *


def _vinecopula_to_pydot(self):
    """Export the vine structure as a pydot graph.

    Nodes are the components; edges are the pair-copulas, colored
    by tree level and labelled with copula family and conditioning
    set (no conditioning for first-tree edges).

    Returns
    -------
    graph : pydot.Graph
        Undirected graph of the vine structure.

    Raises
    ------
    ModuleNotFoundError
        If pydot is not available.
    """
    import pydot

    def family_label(copula):
        # Short family name from the copula string representation,
        # e.g. "ClaytonCopula(theta = 2)" -> "Clayton"; rotations
        # keep their angle, e.g. "Gumbel@90"
        text = str(copula)
        if text.startswith("RotatedCopula("):
            base = text[len("RotatedCopula(copula="):].split("(", 1)[0]
            base = base[:-len("Copula")] if base.endswith("Copula") else base
            rotation = text.rsplit("rotation=", 1)[1].rstrip(")")
            return f"{base}@{rotation}"
        name = text.split("(", 1)[0]
        return name[:-len("Copula")] if name.endswith("Copula") else name

    colors = ["black", "red", "green", "orange", "purple", "brown"]
    # Dot (not Graph) carries the rendering methods in pydot >= 4
    graph = pydot.Dot(graph_type="graph", rankdir="LR")
    for name in self.getDescription():
        graph.add_node(pydot.Node(name, shape="circle"))
    for edge in self.getEdges():
        level = len(edge.conditioning)
        label = family_label(edge.copula)
        if edge.conditioning:
            label += " | " + ", ".join(edge.conditioning)
        graph.add_edge(pydot.Edge(edge.first, edge.second, label=label,
                                  color=colors[level % len(colors)]))
    return graph


VineCopula.toPydot = _vinecopula_to_pydot

__version__ = '0.0'

