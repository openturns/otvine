//                                               -*- C++ -*-
/**
 *  @brief VineCopulaFactory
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
#ifndef OTVINE_VINECOPULAFACTORY_HXX
#define OTVINE_VINECOPULAFACTORY_HXX

#include <openturns/DistributionFactoryImplementation.hxx>

#include "otvine/VineCopula.hxx"
#include "otvine/otvineprivate.hxx"

namespace OTVINE
{

/**
 * @class VineCopulaFactory
 *
 * Estimator for D-vine copulas returning native VineCopula objects,
 * following Dissmann's sequential fitting algorithm.
 */
class OTVINE_API VineCopulaFactory
  : public OT::DistributionFactoryImplementation
{
  CLASSNAME

public:
  /** Default constructor */
  VineCopulaFactory();

  /** Virtual constructor method */
  VineCopulaFactory * clone() const override;

  /** Build a VineCopula from a sample */
  OT::Distribution build(const OT::Sample & sample) const override;
  VineCopula buildAsVineCopula(const OT::Sample & sample) const;
  VineCopula buildAsVineCopula() const;
  VineCopula buildDVine(const OT::Sample & sample) const;
  VineCopula buildCVine(const OT::Sample & sample) const;

  /** String converter */
  OT::String __repr__() const override;

  /** Method save() stores the object through the StorageManager */
  void save(OT::Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(OT::Advocate & adv) override;

  void setAllowRotations(const OT::Bool allowRotations);
private:

  OT::Bool allowRotations_ = true;
}; /* class VineCopulaFactory */

} /* namespace OTVINE */

#endif /* OTVINE_VINECOPULAFACTORY_HXX */
