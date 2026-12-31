%feature("docstring") OTVINE::VineCopulaFactory
"Estimator for R-vine copulas.

Examples
--------
>>> import otvine
>>> import openturns as ot
>>> sample = ot.ClaytonCopula().getSample(100)
>>> factory = otvine.VineCopulaFactory()
>>> distribution = factory.build(sample)

Notes
-----
Fitting follows Dissmann's sequential algorithm (as in skfolio's
VineCopula): maximum spanning tree by Kendall's tau at each tree
level, pair-copulas selected by AIC among maximum-likelihood fits of
Gaussian, Student, Clayton, Gumbel, Joe93 and Frank candidates.

https://www.math.cit.tum.de/math/forschung/gruppen/statistics/vine-copula-models/
"

// ---------------------------------------------------------------------

%feature("docstring") OTVINE::VineCopulaFactory::setNative
"Native distributions flag accessor.

Parameters
----------
native : bool
    Whether to return native OpenTURNS copulas for bivariate
    samples (instead of VinecopCopula)."

// ---------------------------------------------------------------------

%feature("docstring") OTVINE::VineCopulaFactory::setAllowRotations
"Allowed rotations flag accessor.

Parameters
----------
allowRotations : bool
    Whether to allow rotations."