%feature("docstring") OTVINE::VineCopulaFactory
"Estimator for D-vine copulas returning native VineCopula objects.

Fitting follows Dissmann's sequential algorithm (as in skfolio's
VineCopula): the D-vine order is a maximum spanning path by
|Kendall's tau|, then pair-copulas are fitted tree by tree with
pseudo-observations propagated through the fitted h-functions.
Each pair-copula is selected by AIC among maximum-likelihood fits
of Gaussian, Student, Clayton, Gumbel, Joe93 and Frank candidates
(independence is accepted on a Kendall tau test).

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

%feature("docstring") OTVINE::VineCopulaFactory::setAllowRotations
"Allowed rotations flag accessor.

Parameters
----------
allowRotations : bool
    Whether to allow rotations."
