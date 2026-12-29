//                                               -*- C++ -*-
/**
 *  @brief VinecopCopula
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
#ifndef OTVINE_VINECOPCOPULA_HXX
#define OTVINE_VINECOPCOPULA_HXX

#include <openturns/DistributionImplementation.hxx>

#include "otvine/otvineprivate.hxx"

namespace vinecopulib {
class Vinecop;
}

namespace OTVINE
{

class VineCopula;

/**
 * @class VinecopCopula
 *
 * VinecopCopula is some vinecopulafactory type to illustrate how to add some classes in OpenTURNS
 */
class OTVINE_API VinecopCopula
  : public OT::DistributionImplementation
{
  CLASSNAME

public:
  typedef OT::Collection<OT::Distribution> DistributionCollection;

  /** Default constructor */
  VinecopCopula();

  explicit VinecopCopula(const OT::Pointer<vinecopulib::Vinecop> & vinecop);
  VinecopCopula(const OT::Matrix & matrix,
                const DistributionCollection & copulaCollection);

  /** Virtual constructor method */
  VinecopCopula * clone() const override;

  OT::Bool operator ==(const VinecopCopula & other) const;
protected:
  OT::Bool equals(const DistributionImplementation & other) const override;
public:

  /** String converter */
  OT::String __repr__() const override;

  /** Get one realization of the distribution */
  OT::Point getRealization() const override;
  OT::Sample getSample(const OT::UnsignedInteger size) const override;

  /** Get the PDF of the distribution */
  using OT::DistributionImplementation::computePDF;
  OT::Scalar computePDF(const OT::Point & point) const override;

  /** Get the CDF of the distribution */
  using OT::DistributionImplementation::computeCDF;
  OT::Scalar computeCDF(const OT::Point & point) const override;

  /** Sequential conditional quantities, delegated to the native
   *  VineCopula equivalent when it can be constructed */
  using OT::DistributionImplementation::computeConditionalCDF;
  OT::Scalar computeConditionalCDF(const OT::Scalar xj, const OT::Point & xcond) const override;
  using OT::DistributionImplementation::computeConditionalQuantile;
  OT::Scalar computeConditionalQuantile(const OT::Scalar p, const OT::Point & xcond) const override;
  using OT::DistributionImplementation::computeSequentialConditionalPDF;
  OT::Point computeSequentialConditionalPDF(const OT::Point & x) const override;
  OT::Point computeSequentialConditionalPDF(const OT::Point & x, const OT::Indices & ordering) const override;
  using OT::DistributionImplementation::computeSequentialConditionalCDF;
  OT::Point computeSequentialConditionalCDF(const OT::Point & x) const override;
  OT::Point computeSequentialConditionalCDF(const OT::Point & x, const OT::Indices & ordering) const override;
  using OT::DistributionImplementation::computeSequentialConditionalQuantile;
  OT::Point computeSequentialConditionalQuantile(const OT::Point & q) const override;
  OT::Point computeSequentialConditionalQuantile(const OT::Point & q, const OT::Indices & ordering) const override;
  
  /** Parameters value accessors */
  void setParameter(const OT::Point & parameter) override;
  OT::Point getParameter() const override;

  /** Parameters description accessor */
  OT::Description getParameterDescription() const override;
  
  /** Method save() stores the object through the StorageManager */
  void save(OT::Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(OT::Advocate & adv) override;

private:
  OT::Pointer<VineCopula> getNativeCopula() const;
  OT::Pointer<vinecopulib::Vinecop> p_vinecop_;
  mutable OT::Pointer<VineCopula> p_native_;

}; /* class VinecopCopula */

} /* namespace OTVINE */

#endif /* OTVINE_VINECOPCOPULA_HXX */
