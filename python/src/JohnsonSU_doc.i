%feature("docstring") OTVINE::JohnsonSU
R"RAW(Johnson SU distribution.

The Johnson SU (sinh-arcsinh) distribution is defined by

.. math::

    f(x) = \frac{b}{\text{scale} \sqrt{y^2 + 1}}
           \phi\left(a + b \operatorname{asinh}(y)\right),
    \qquad y = \frac{x - \text{loc}}{\text{scale}}

where :math:`\phi` is the standard normal pdf. Its CDF is
:math:`\Phi(a + b \operatorname{asinh}(y))`. This is the
scipy.stats.johnsonsu parameterization.

Parameters
----------
a : float, optional
    Skewness shape parameter. Default value is 0.
b : float, optional
    Tailweight shape parameter (> 0). Default value is 1.
loc : float, optional
    Location parameter. Default value is 0.
scale : float, optional
    Scale parameter (> 0). Default value is 1.

Examples
--------
>>> import otvine
>>> dist = otvine.JohnsonSU(0.0, 1.0, 0.0, 1.0)
>>> print(dist.getParameter())
[0,1,0,1]
>>> print(dist.computeCDF([0.0]))
0.5
)RAW"

%feature("docstring") OTVINE::JohnsonSU::getA
R"RAW(Get the a (skewness) parameter.

Returns
-------
a : float
)RAW"

%feature("docstring") OTVINE::JohnsonSU::getB
R"RAW(Get the b (tailweight) parameter.

Returns
-------
b : float
)RAW"

%feature("docstring") OTVINE::JohnsonSU::getLoc
R"RAW(Get the loc (location) parameter.

Returns
-------
loc : float
)RAW"

%feature("docstring") OTVINE::JohnsonSU::getScale
R"RAW(Get the scale parameter.

Returns
-------
scale : float
)RAW"
