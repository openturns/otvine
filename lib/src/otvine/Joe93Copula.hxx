//                                               -*- C++ -*-
/**
 *  @brief The Joe93Copula distribution
 *
 *  Copyright 2005-2027 Airbus-EDF-IMACS-ONERA-Phimeca
 *
 *  This library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with this library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#ifndef OTVINE_JOE93COPULA_HXX
#define OTVINE_JOE93COPULA_HXX

#include <openturns/ArchimedeanCopula.hxx>

#include "otvine/otvineprivate.hxx"

namespace OTVINE
{

/**
 * @class Joe93Copula
 *
 * Family (4.2.6) of Table 4.1 in Nelsen, R.B., "An Introduction to
 * Copulas", 2nd ed., Springer, 2006: the Archimedean Joe copula
 * (Joe 1993), with additive generator phi(t) = -log(1-(1-t)^theta),
 * theta in [1, +inf), copula C_theta(u,v) = 1-[ (1-u)^theta +
 * (1-v)^theta - ((1-u)(1-v))^theta ]^{1/theta}.  Limiting cases:
 * theta=1 gives the product copula P, theta -> +inf gives M.
 */
class OTVINE_API Joe93Copula
  : public OT::ArchimedeanCopula
{
  CLASSNAME
public:
  /** Default constructor */
  Joe93Copula();

  /** Parameters constructor */
  explicit Joe93Copula(const OT::Scalar theta);

  /** Comparison operator */
  using OT::ArchimedeanCopula::operator==;
  OT::Bool operator==(const Joe93Copula &other) const;

protected:
  OT::Bool equals(const OT::DistributionImplementation &other) const override;

public:
  /** OT::String converter */
  OT::String __repr__() const override;
  OT::String __str__(const OT::String &offset = "") const override;

  /** Virtual constructor */
  Joe93Copula *clone() const override;

  /** Get the DDF of the distribution */
  using OT::ArchimedeanCopula::computeDDF;
  OT::Point computeDDF(const OT::Point &point) const override;

  /** Get the PDF of the distribution */
  using OT::ArchimedeanCopula::computePDF;
  OT::Scalar computePDF(const OT::Point &point) const override;

  /** Get the CDF of the distribution */
  using OT::ArchimedeanCopula::computeCDF;
  OT::Scalar computeCDF(const OT::Point &point) const override;

  /** Get the quantile of the distribution */
  using OT::ArchimedeanCopula::computeQuantile;
  OT::Point computeQuantile(const OT::Scalar prob, const OT::Bool tail = false) const override;

  /** Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
  using OT::ArchimedeanCopula::computeConditionalCDF;
  OT::Scalar computeConditionalCDF(const OT::Scalar xj, const OT::Point &xcond) const override;

  /** Compute the archimedean generator of the archimedean copula, i.e.
   * phi(t) = -log(1-(1-t)^theta)
   */
  OT::Scalar computeArchimedeanGenerator(const OT::Scalar t) const override;

  /** Compute the inverse of the archimedean generator */
  OT::Scalar computeInverseArchimedeanGenerator(const OT::Scalar t) const override;

  /** Compute the derivative of the archimedean generator */
  OT::Scalar computeArchimedeanGeneratorDerivative(const OT::Scalar t) const override;

  /** Compute the second derivative of the archimedean generator */
  OT::Scalar computeArchimedeanGeneratorSecondDerivative(const OT::Scalar t) const override;

  /** Dependence coefficients */
  OT::CorrelationMatrix computeUpperTailDependenceMatrix() const override;
  OT::CorrelationMatrix computeLowerTailDependenceMatrix() const override;

  /** Tell if the distribution has independent copula */
  OT::Bool hasIndependentCopula() const override;

  /* Interface specific to Joe93Copula */

  /** Parameters value accessors */
  void setParameter(const OT::Point &parameter) override;
  OT::Point getParameter() const override;

  /** Parameters description accessor */
  OT::Description getParameterDescription() const override;

  /** Theta accessor */
  void setTheta(const OT::Scalar theta);
  OT::Scalar getTheta() const;

  /** Method save() stores the object through the StorageManager */
  void save(OT::Advocate &adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(OT::Advocate &adv) override;

protected:
private:
  /** The parameter of the Joe93Copula distribution */
  OT::Scalar theta_;

}; /* class Joe93Copula */

} /* namespace OTVINE */

#endif /* OTVINE_JOE93COPULA_HXX */