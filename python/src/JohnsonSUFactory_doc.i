%feature("docstring") OTVINE::JohnsonSUFactory
"Factory for the JohnsonSU distribution.

The parameters are estimated by maximum likelihood
(:class:`~openturns.MaximumLikelihoodFactory`), starting from a
cheap method-of-moments estimate (mean, variance and skewness
matched at :math:`b = 1`). This follows the pattern used by other
OpenTURNS factories (e.g. ParetoFactory, WeibullMinFactory).

Examples
--------
>>> import otvine
>>> import openturns as ot
>>> sample = otvine.JohnsonSU(0.3, 1.2, 0.1, 2.0).getSample(100)
>>> factory = otvine.JohnsonSUFactory()
>>> distribution = factory.build(sample)

See also
--------
JohnsonSU
"

// ---------------------------------------------------------------------

%feature("docstring") OTVINE::JohnsonSUFactory::buildAsJohnsonSU
"Estimate the distribution as native distribution.

**Available usages**:

    buildAsJohnsonSU()

    buildAsJohnsonSU(*sample*)

    buildAsJohnsonSU(*param*)

Parameters
----------
sample : 2-d sequence of float
    Data.
param : sequence of float
    The parameters of the :class:`~otvine.JohnsonSU`.

Returns
-------
dist : :class:`~otvine.JohnsonSU`
    The estimated distribution as a JohnsonSU.

In the first usage, the default JohnsonSU distribution is built."

// ---------------------------------------------------------------------

%feature("docstring") OTVINE::JohnsonSUFactory::buildMethodOfMoments
"Estimate the distribution parameters by the method of moments.

The mean, variance and skewness of the sample are matched with
those of the JohnsonSU distribution at :math:`b = 1`.

Parameters
----------
sample : 2-d sequence of float
    Data.

Returns
-------
dist : :class:`~otvine.JohnsonSU`
    The estimated distribution as a JohnsonSU."

// ---------------------------------------------------------------------

%feature("docstring") OTVINE::JohnsonSUFactory::buildMethodOfLikelihoodMaximization
"Estimate the distribution parameters by maximum likelihood.

The optimization is initialized with the method-of-moments
estimate and performed by
:class:`~openturns.MaximumLikelihoodFactory`.

Parameters
----------
sample : 2-d sequence of float
    Data.

Returns
-------
dist : :class:`~otvine.JohnsonSU`
    The estimated distribution as a JohnsonSU."
