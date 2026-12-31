//                                               -*- C++ -*-
/**
 *  @brief The JohnsonSU distribution
 *
 *  Copyright 2005-2026 Airbus-EDF-IMACS-ONERA-Phimeca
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
#ifndef OTVINE_JOHNSONSU_HXX
#define OTVINE_JOHNSONSU_HXX

#include <openturns/DistributionImplementation.hxx>

#include "otvine/otvineprivate.hxx"

namespace OTVINE
{

/**
 * @class JohnsonSU
 *
 * The Johnson SU (-sinh-arcsinh) univariate distribution, with the
 * scipy.stats.johnsonsu parameterization (a, b, loc, scale):
 *   Y = (X - loc) / scale,  Z = a + b * asinh(Y) ~ N(0, 1).
 */
class OTVINE_API JohnsonSU
  : public OT::DistributionImplementation
{
  CLASSNAME
public:
  /** Default constructor */
  JohnsonSU();

  /** Parameters constructor */
  explicit JohnsonSU(const OT::Scalar a, const OT::Scalar b,
                     const OT::Scalar loc = 0.0, const OT::Scalar scale = 1.0);

  /** Comparison operator */
  OT::Bool operator ==(const JohnsonSU & other) const;
protected:
  OT::Bool equals(const OT::DistributionImplementation & other) const override;
public:
  /** String converter */
  OT::String __repr__() const override;
  OT::String __str__(const OT::String & offset = "") const override;

  /** Virtual constructor */
  JohnsonSU * clone() const override;

  /** Get one realization of the distribution */
  OT::Point getRealization() const override;

  /** Get the PDF of the distribution */
  using OT::DistributionImplementation::computePDF;
  OT::Scalar computePDF(const OT::Point & point) const override;
  using OT::DistributionImplementation::computeLogPDF;
  OT::Scalar computeLogPDF(const OT::Point & point) const override;

  /** Get the CDF of the distribution */
  using OT::DistributionImplementation::computeCDF;
  OT::Scalar computeCDF(const OT::Point & point) const override;

  /** Get the quantile of the distribution */
  OT::Scalar computeScalarQuantile(const OT::Scalar prob, const OT::Bool tail = false) const override;

  /** Compute the entropy of the distribution */
  OT::Scalar computeEntropy() const override;

  /** Get the gradient of the log PDF */
  OT::Point computeLogPDFGradient(const OT::Point & point) const override;

  /** Get the gradient of the PDF */
  OT::Point computePDFGradient(const OT::Point & point) const override;

  /** Moments */
  OT::Point getMean() const override;
  OT::CovarianceMatrix getCovariance() const override;

  /** Parameters value accessors */
  void setParameter(const OT::Point & parameter) override;
  OT::Point getParameter() const override;

  /** Parameters description accessor */
  OT::Description getParameterDescription() const override;

  /** a accessor */
  void setA(const OT::Scalar a);
  OT::Scalar getA() const;

  /** b accessor */
  void setB(const OT::Scalar b);
  OT::Scalar getB() const;

  /** loc accessor */
  void setLoc(const OT::Scalar loc);
  OT::Scalar getLoc() const;

  /** scale accessor */
  void setScale(const OT::Scalar scale);
  OT::Scalar getScale() const;

  /** Method save() stores the object through the StorageManager */
  void save(OT::Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(OT::Advocate & adv) override;

private:
  OT::Scalar a_ = 0.0;
  OT::Scalar b_ = 1.0;
  OT::Scalar loc_ = 0.0;
  OT::Scalar scale_ = 1.0;

}; /* class JohnsonSU */

} /* namespace OTVINE */

#endif /* OTVINE_JOHNSONSU_HXX */
