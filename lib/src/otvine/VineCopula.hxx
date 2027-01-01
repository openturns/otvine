//                                               -*- C++ -*-
/**
 *  @brief VineCopula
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
#ifndef OTVINE_VINECOPULA_HXX
#define OTVINE_VINECOPULA_HXX

#include <openturns/DistributionImplementation.hxx>
#include <openturns/Distribution.hxx>

#include <ostream>

#include "otvine/otvineprivate.hxx"

namespace OTVINE
{

/**
 * @class VineCopula
 *
 * VineCopula is a vine copula built from a R-Vine matrix using a simplified syntax.
 * Use addEdge() to add pair-copulas tree by tree.
 */
typedef OT::Collection<OT::Distribution> DistributionCollection;

/**
 * @struct VineEdge
 *
 * A pair-copula edge of a vine, identified by component names:
 * the copula of (first, second) conditional on conditioning.
 */
struct OTVINE_API VineEdge
{
  OT::String first;
  OT::String second;
  OT::Description conditioning;
  OT::Distribution copula;

  VineEdge();
  VineEdge(const OT::String & first, const OT::String & second,
           const OT::Description & conditioning, const OT::Distribution & copula);
};

typedef OT::Collection<VineEdge> VineEdgeCollection;

inline OT::Bool operator ==(const VineEdge & a, const VineEdge & b)
{
  return a.first == b.first && a.second == b.second
      && a.conditioning == b.conditioning && a.copula == b.copula;
}

inline OT::Bool operator !=(const VineEdge & a, const VineEdge & b)
{
  return !(a == b);
}

inline std::ostream & operator <<(std::ostream & out, const VineEdge & edge)
{
  out << "(" << edge.first << ", " << edge.second << " | " << edge.conditioning << ", " << edge.copula << ")";
  return out;
}

inline OT::OStream & operator <<(OT::OStream & out, const VineEdge & edge)
{
  out << "(" << edge.first << ", " << edge.second << " | " << edge.conditioning << ", " << edge.copula << ")";
  return out;
}

class OTVINE_API VineCopula
  : public OT::DistributionImplementation
{
  CLASSNAME

public:
  /** Default constructor */
  VineCopula();
  explicit VineCopula(const OT::UnsignedInteger dimension);
  explicit VineCopula(const OT::Description & names);
  VineCopula(const OT::Matrix & matrix,
             const OT::Collection<OT::Distribution> & copulaCollection);
  VineCopula(const OT::Description & names, const VineEdgeCollection & edges);

  /** Virtual constructor method */
  VineCopula * clone() const override;

  OT::Bool operator ==(const VineCopula & other) const;
protected:
  OT::Bool equals(const DistributionImplementation & other) const override;
public:

  /** String converter */
  OT::String __repr__() const override;
  OT::String __str__(const OT::String & offset = "") const override;

  /** Get one realization of the distribution */
  OT::Point getRealization() const override;
  OT::Sample getSample(const OT::UnsignedInteger size) const override;

  /** Get the PDF of the distribution */
  using OT::DistributionImplementation::computePDF;
  OT::Scalar computePDF(const OT::Point & point) const override;
  using OT::DistributionImplementation::computeLogPDF;
  OT::Scalar computeLogPDF(const OT::Point & point) const override;

  /** Get the CDF of the distribution */
  using OT::DistributionImplementation::computeCDF;
  OT::Scalar computeCDF(const OT::Point & point) const override;

  /** Sequential conditional quantities (efficient Rosenblatt form
   *  when the conditioning order follows the vine path) */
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

  /** Add a pair-copula to the vine */
  void addEdge(const OT::Indices & indices, const OT::Distribution & distribution);

  /** Add a pair-copula by component names */
  void addEdge(const OT::String & first, const OT::String & second,
               const OT::Description & conditioning, const OT::Distribution & distribution);

  /** Component pool: names are stored in the Description */
  OT::UnsignedInteger addComponent(const OT::String & name);
  OT::UnsignedInteger getComponentId(const OT::String & name) const;
  OT::String getComponentName(const OT::UnsignedInteger id) const;

  /** Edges of the vine, by component names */
  VineEdgeCollection getEdges() const;

  /** Marginal distribution over a subset of components */
  using OT::DistributionImplementation::getMarginal;
  OT::Distribution getMarginal(const OT::Indices & indices) const override;

  /** Accessor to the R-vine matrix */
  OT::Matrix getMatrix() const;

  /** Accessor to the pair-copula collection */
  DistributionCollection getCopulaCollection() const;

private:
  void buildMatrix();
  OT::Point computeRealization(const OT::Point & w) const;

  OT::Matrix matrix_;
  OT::PersistentCollection<OT::Distribution> copulaCollection_;
  std::vector<OT::Indices> arcBuffer_;
  std::vector<OT::Bool> exchangeable_;

}; /* class VineCopula */

} /* namespace OTVINE */

#endif /* OTVINE_VINECOPULA_HXX */
