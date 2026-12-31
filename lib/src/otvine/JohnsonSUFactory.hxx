//                                               -*- C++ -*-
/**
 *  @brief Factory for JohnsonSU distribution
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
#ifndef OTVINE_JOHNSONSUFACTORY_HXX
#define OTVINE_JOHNSONSUFACTORY_HXX

#include <openturns/DistributionFactoryImplementation.hxx>

#include "otvine/JohnsonSU.hxx"
#include "otvine/otvineprivate.hxx"

namespace OTVINE
{

/**
 * @class JohnsonSUFactory
 *
 * Factory for the JohnsonSU distribution, fitted by maximum
 * likelihood from a method-of-moments starting estimate.
 */
class OTVINE_API JohnsonSUFactory
  : public OT::DistributionFactoryImplementation
{
  CLASSNAME
public:

  /** Default constructor */
  JohnsonSUFactory();

  /** Virtual constructor */
  JohnsonSUFactory * clone() const override;

  using OT::DistributionFactoryImplementation::build;

  OT::Distribution build(const OT::Sample & sample) const override;
  OT::Distribution build(const OT::Point & parameter) const override;
  OT::Distribution build() const override;

  using OT::DistributionFactoryImplementation::buildEstimator;
  OT::DistributionFactoryResult buildEstimator(const OT::Sample & sample) const override;

  JohnsonSU buildAsJohnsonSU(const OT::Sample & sample) const;
  JohnsonSU buildAsJohnsonSU(const OT::Point & parameter) const;
  JohnsonSU buildAsJohnsonSU() const;

  JohnsonSU buildMethodOfMoments(const OT::Sample & sample) const;
  JohnsonSU buildMethodOfLikelihoodMaximization(const OT::Sample & sample) const;

  /** String converter */
  OT::String __repr__() const override;

  /** Method save() stores the object through the StorageManager */
  void save(OT::Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(OT::Advocate & adv) override;

}; /* class JohnsonSUFactory */

} /* namespace OTVINE */

#endif /* OTVINE_JOHNSONSUFACTORY_HXX */
