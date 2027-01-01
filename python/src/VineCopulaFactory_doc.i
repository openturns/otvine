%feature("docstring") OTVINE::VineCopulaFactory
"Estimator for R-vine copulas returning native VineCopula objects.

Fitting follows Dissmann's sequential algorithm (as in skfolio's
VineCopula): maximum spanning tree by Kendall's tau at each tree
level, then pair-copulas are fitted tree by tree with
pseudo-observations propagated through the fitted h-functions.
Each pair-copula is selected by AIC among Kendall tau-inversion
fits of Gaussian, Student, Clayton, Gumbel and Joe93 candidates
(independence is accepted on a Kendall tau test). Use
``buildDVine`` for the D-vine variant (maximum spanning path).

Examples
--------
>>> import otvine
>>> import openturns as ot
>>> sample = ot.ClaytonCopula().getSample(100)
>>> factory = otvine.VineCopulaFactory()
>>> distribution = factory.build(sample)

Notes
-----
https://www.math.cit.tum.de/math/forschung/gruppen/statistics/vine-copula-models/
"

// ---------------------------------------------------------------------

%feature("docstring") OTVINE::VineCopulaFactory::buildAsVineCopula
"Build a VineCopula from a sample, returning the full VineCopula type.

The vine is a general R-vine fitted by Dissmann's sequential
algorithm (maximum spanning tree by Kendall's tau at each level).

Parameters
----------
sample : :class:`~openturns.Sample`
    Sample from which the copula is estimated.

Returns
-------
copula : :class:`~otvine.VineCopula`
    The fitted R-vine copula.
"

// ---------------------------------------------------------------------

%feature("docstring") OTVINE::VineCopulaFactory::buildDVine
"Build a D-vine copula from a sample (D-vine variant of buildAsVineCopula).

The D-vine order is a greedy maximum spanning path by Kendall's
tau; the returned copula is a native VineCopula.

Parameters
----------
sample : :class:`~openturns.Sample`
    Sample from which the copula is estimated.

Returns
-------
copula : :class:`~otvine.VineCopula`
    The fitted D-vine copula.
"

// ---------------------------------------------------------------------

%feature("docstring") OTVINE::VineCopulaFactory::buildCVine
"Build a C-vine copula from a sample (C-vine variant of buildAsVineCopula).

The C-vine centre and order are chosen greedily by Kendall's
tau (centre of maximal total dependence first); the returned
copula is a native VineCopula.

Parameters
----------
sample : :class:`~openturns.Sample`
    Sample from which the copula is estimated.

Returns
-------
copula : :class:`~otvine.VineCopula`
    The fitted C-vine copula.
"

// ---------------------------------------------------------------------

%feature("docstring") OTVINE::VineCopulaFactory::setAllowRotations
"Allowed rotations flag accessor.

Parameters
----------
allowRotations : bool
    Whether to allow rotations."
