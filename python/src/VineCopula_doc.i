%feature("docstring") OTVINE::VineCopula
R"RAW(Vine copula (D-vine) built with a simplified syntax.

This class implements a D-vine copula using native OpenTURNS distribution objects.
It provides :meth:`addEdge` to incrementally build the vine by adding pair-copulas
tree by tree, or can be constructed directly from a complete edge list
(``VineCopula(names, edges)``) using named components.

The first ``d - 1`` edges form the first tree and determine the D-vine order.
The next ``d - 2`` edges form the second tree, and so on.

Available methods: :meth:`computePDF`, :meth:`computeCDF`, :meth:`getRealization`,
:meth:`getSample`.

Parameters
----------
dimension : int, optional
    Dimension of the vine copula. Additional edges are added via
    :meth:`addEdge`.
matrix : :class:`~openturns.Matrix`, optional
    R-vine matrix. Required with ``copulas``.
copulas : sequence of :class:`~openturns.Distribution`, optional
    Bivariate pair-copulas in tree-by-tree order. Required with
    ``matrix``.
names : sequence of str, optional
    Component names forming the variable pool. Required with ``edges``.
edges : sequence of :class:`~otvine.VineEdge`, optional
    Complete edge list: each edge gives a conditioned pair, its
    conditioning set and its pair-copula. Required with ``names``.

Notes
-----
The R-vine matrix is a lower-triangular matrix using the vinecopulib
convention (1-based variable indices):

- The counter-diagonal entries give the D-vine order.
- The remaining lower-triangular entries encode the structure array.

After construction, :meth:`computePDF` evaluates the D-vine density using
the v-matrix algorithm (product of pair-copula densities). The
:meth:`getRealization` method uses the inverse Rosenblatt transform with
numerical h-function inversion.

Only D-vine structures are supported via :meth:`addEdge`.

Examples
--------
>>> import openturns as ot
>>> import otvine
>>> copula = otvine.VineCopula(3)
>>> copula.addEdge([0, 1], ot.FrankCopula(3.0))
>>> copula.addEdge([1, 2], ot.GumbelCopula(2.0))
>>> copula.addEdge([0, 2], ot.ClaytonCopula(1.5))
>>> print(copula)
VineCopula
>>> pdf = copula.computePDF([0.3, 0.5, 0.7])
)RAW"

%feature("docstring") OTVINE::VineCopula::getMatrix
R"RAW(Accessor to the R-vine matrix.

Returns
-------
matrix : :class:`~openturns.Matrix`
    The R-vine matrix (lower-triangular, 1-based variable indices).
)RAW"

%feature("docstring") OTVINE::VineCopula::getCopulaCollection
R"RAW(Accessor to the pair-copula collection.

Returns
-------
copulas : sequence of :class:`~openturns.Distribution`
    The pair-copulas stored in tree-by-tree order.
)RAW"

%feature("docstring") OTVINE::VineCopula::addEdge
R"RAW(Add a pair-copula to the vine.

Parameters
----------
indices : sequence of int
    The two variable indices connected by this edge (0-based).
    Alternatively, pass component names: ``addEdge(first, second,
    conditioning, distribution)`` where ``first`` and ``second`` are
    component names and ``conditioning`` is their conditioning set
    (empty for first-tree edges).
distribution : :class:`~openturns.Distribution`
    A bivariate copula describing the dependence.

Notes
-----
Edges must be added tree-by-tree in D-vine order:

- The first ``d - 1`` edges define the first tree (consecutive pairs).
- The next ``d - 2`` edges define the second tree (gap-2 pairs).
- Continue until the single last arc connects the first and last variable.

Examples
--------
>>> import openturns as ot
>>> import otvine
>>> copula = otvine.VineCopula(3)
>>> copula.addEdge([0, 1], ot.FrankCopula(3.0))
>>> copula.addEdge([1, 2], ot.GumbelCopula(2.0))
>>> copula.addEdge([0, 2], ot.ClaytonCopula(1.5))
)RAW"

%feature("docstring") OTVINE::VineEdge
R"RAW(An edge of a vine: a pair-copula between two conditioned components
given a conditioning set.

Parameters
----------
first : str
    Name of the first conditioned component (the copula's first argument).
second : str
    Name of the second conditioned component.
conditioning : sequence of str
    Conditioning component names (empty for first-tree edges).
copula : :class:`~openturns.Distribution`
    The bivariate pair-copula.

Examples
--------
>>> import openturns as ot
>>> import otvine
>>> edge = otvine.VineEdge("A", "C", ["B"], ot.ClaytonCopula(1.5))
>>> edge.first, edge.second, edge.conditioning
('A', 'C', [B])
)RAW"

%feature("docstring") OTVINE::VineCopula::addComponent
R"RAW(Add a component to the variable pool.

Only allowed before any edge has been added. The component name is
stored in the distribution's description.

Parameters
----------
name : str
    The component name (must be distinct).

Returns
-------
id : int
    The component index (position in the pool).
)RAW"

%feature("docstring") OTVINE::VineCopula::getComponentId
R"RAW(Resolve a component name to its index.

Parameters
----------
name : str
    The component name.

Returns
-------
id : int
    The component index.
)RAW"

%feature("docstring") OTVINE::VineCopula::getComponentName
R"RAW(Name of a component.

Parameters
----------
id : int
    The component index.

Returns
-------
name : str
    The component name.
)RAW"

%feature("docstring") OTVINE::VineCopula::getEdges
R"RAW(Edges of the vine, by component names.

Returns
-------
edges : sequence of :class:`~otvine.VineEdge`
    The edges in tree-by-tree order. For a complete vine this decode
    requires a D-vine matrix.

Examples
--------
>>> import openturns as ot
>>> import otvine
>>> copula = otvine.VineCopula(["A", "B", "C"],
...     [otvine.VineEdge("A", "B", [], ot.FrankCopula(3.0)),
...      otvine.VineEdge("B", "C", [], ot.GumbelCopula(2.0)),
...      otvine.VineEdge("A", "C", ["B"], ot.ClaytonCopula(1.5))])
>>> [(e.first, e.second, list(e.conditioning)) for e in copula.getEdges()]
[('A', 'B', []), ('B', 'C', []), ('A', 'C', ['B'])]
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OTVINE::VineCopula::getMarginal
R"RAW(Get the marginal distribution over a subset of components.

When the subset induces a sub-vine (closed under conditioning),
the marginal is the sub-vine with the same pair-copulas; for a
pair joined by a first-tree edge it is that edge copula, and for
a single component it is Uniform(0, 1). Otherwise the generic
OpenTURNS marginal (numerical integration) is returned.

Parameters
----------
indices : sequence of int
    Increasing component indices.

Returns
-------
marginal : :class:`~openturns.Distribution`
    The marginal distribution.
)RAW"

