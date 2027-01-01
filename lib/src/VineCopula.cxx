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
#include "otvine/VineCopula.hxx"
#include "otvine/RotatedCopula.hxx"
#include <openturns/PersistentObjectFactory.hxx>
#include <openturns/SpecFunc.hxx>
#include <openturns/RandomGenerator.hxx>
#include <openturns/SobolSequence.hxx>
#include <openturns/Uniform.hxx>

#include <algorithm>
#include <cmath>
#include <deque>
#include <map>
#include <set>
#include <vector>

using namespace OT;

namespace OTVINE
{

CLASSNAMEINIT(VineCopula);

static Factory<VineCopula> Factory_VineCopula;

VineEdge::VineEdge() = default;

VineEdge::VineEdge(const String & first_, const String & second_,
                   const Description & conditioning_, const Distribution & copula_)
  : first(first_)
  , second(second_)
  , conditioning(conditioning_)
  , copula(copula_)
{
}

namespace
{

// Whether the copula family is exchangeable by construction.
// Unknown families are treated as non-exchangeable (safe default:
// hfunc1 then uses the CDF-derivative form, valid for any copula).
Bool isExchangeable(const Distribution & copula)
{
  const String name = copula.getImplementation()->getClassName();
  if (name == "TawnCopula" || name == "JoeCopula")
  {
    const Point parameter = copula.getParameter();
    return parameter.getSize() == 3 && parameter[1] == parameter[2];
  }
  if (name == "RotatedCopula")
  {
    const RotatedCopula * p_rotated = dynamic_cast<const RotatedCopula *>(copula.getImplementation().get());
    return p_rotated && (p_rotated->getRotation() % 180 == 0) && isExchangeable(p_rotated->getCopula());
  }
  return name == "AliMikhailHaqCopula" || name == "ClaytonCopula"
      || name == "FarlieGumbelMorgensternCopula" || name == "FrankCopula"
      || name == "GalambosCopula" || name == "GumbelCopula"
      || name == "IndependentCopula" || name == "Joe93Copula"
      || name == "MinCopula" || name == "NormalCopula"
      || name == "PlackettCopula" || name == "StudentCopula";
}

std::vector<Bool> exchangeableFlags(const PersistentCollection<Distribution> & collection)
{
  std::vector<Bool> flags(collection.getSize());
  for (UnsignedInteger i = 0; i < collection.getSize(); ++i)
    flags[i] = isExchangeable(collection[i]);
  return flags;
}

// Transposed copula C^T(u, v) = C(v, u), representable for exchangeable
// copulas (unchanged) and for rotations of exchangeable copulas
// (90 <-> 270); throws otherwise.
Distribution transposedCopula(const Distribution & copula)
{
  if (isExchangeable(copula)) return copula;
  const RotatedCopula * p_rotated = dynamic_cast<const RotatedCopula *>(copula.getImplementation().get());
  if (p_rotated && isExchangeable(p_rotated->getCopula()))
  {
    const UnsignedInteger rotation = p_rotated->getRotation() % 360;
    if (rotation == 90 || rotation == 270)
      return RotatedCopula(p_rotated->getCopula(), static_cast<SignedInteger>(360 - rotation));
  }
  throw InvalidArgumentException(HERE) << "VineCopula: cannot transpose non-exchangeable copula " << copula.getImplementation()->getClassName();
}

std::vector<UnsignedInteger> orderFromFirstTree(const std::vector<Indices> & arcBuffer, const UnsignedInteger d);
UnsignedInteger vinePosition(const std::vector<UnsignedInteger> & order, const UnsignedInteger variable);
UnsignedInteger arcIndex(UnsignedInteger tree, UnsignedInteger edge, UnsignedInteger d);
std::vector<UnsignedInteger> getOrderFromMatrix(const Matrix & matrix);
Bool exchangeableAt(const PersistentCollection<Distribution> & collection,
                    const std::vector<Bool> & flags, const UnsignedInteger idx);
void decodeStructFromMatrix(const Matrix & matrix,
                            std::vector<UnsignedInteger> & order,
                            std::vector<std::vector<UnsignedInteger>> & structArray);

struct GraphEdgeIn
{
  UnsignedInteger a = 0;
  UnsignedInteger b = 0;
  std::vector<UnsignedInteger> conditioning;
};

struct PeelLocation
{
  UnsignedInteger tree = 0;
  UnsignedInteger edge = 0;
  Bool flipped = false;
};

struct PeelResult
{
  std::vector<UnsignedInteger> order;
  std::vector<std::vector<UnsignedInteger>> structArray;
  std::vector<std::vector<PeelLocation>> locations;
};

PeelResult peelTrees(const std::vector<std::vector<GraphEdgeIn>> & trees, const UnsignedInteger d);

} // anonymous namespace


VineCopula::VineCopula()
  : DistributionImplementation()
{
  isCopula_ = true;
  setName("VineCopula");
  computeRange();
}

VineCopula::VineCopula(const UnsignedInteger dimension)
  : DistributionImplementation()
{
  isCopula_ = true;
  setName("VineCopula");
  setDimension(dimension);
  computeRange();
  if (dimension == 1)
  {
    matrix_ = Matrix(1, 1);
    matrix_(0, 0) = 1.0;
  }
}

VineCopula::VineCopula(const Description & names)
  : DistributionImplementation()
{
  isCopula_ = true;
  setName("VineCopula");
  if (names.getSize() == 0)
    throw InvalidArgumentException(HERE) << "VineCopula expected at least one component name";
  for (UnsignedInteger i = 0; i < names.getSize(); ++i)
    for (UnsignedInteger j = i + 1; j < names.getSize(); ++j)
      if (names[i] == names[j])
        throw InvalidArgumentException(HERE) << "VineCopula expected distinct component names, got duplicate \"" << names[i] << "\"";
  setDimension(names.getSize());
  setDescription(names);
  computeRange();
}

VineCopula::VineCopula(const Description & names, const VineEdgeCollection & edges)
  : VineCopula(names)
{
  const UnsignedInteger d = getDimension();
  if (d == 1)
  {
    if (edges.getSize() != 0)
      throw InvalidArgumentException(HERE) << "VineCopula expected no edges for dimension 1";
    matrix_ = Matrix(1, 1);
    matrix_(0, 0) = 1.0;
    return;
  }
  std::vector<std::vector<GraphEdgeIn>> trees(d - 1);
  std::vector<std::vector<Distribution>> copulasByLevel(d - 1);
  std::vector<Indices> suppliedPairs;
  for (UnsignedInteger i = 0; i < edges.getSize(); ++i)
  {
    const VineEdge & edge = edges[i];
    const UnsignedInteger a = getComponentId(edge.first);
    const UnsignedInteger b = getComponentId(edge.second);
    if (a == b)
      throw InvalidArgumentException(HERE) << "VineCopula expected two distinct components, got \"" << edge.first << "\" twice";
    if (edge.copula.getDimension() != 2)
      throw InvalidArgumentException(HERE) << "VineCopula expected bivariate distribution, got dimension " << edge.copula.getDimension();
    if (!edge.copula.isCopula())
      throw InvalidArgumentException(HERE) << "VineCopula expected a copula";
    std::vector<UnsignedInteger> conditioning;
    for (UnsignedInteger k = 0; k < edge.conditioning.getSize(); ++k)
    {
      const UnsignedInteger id = getComponentId(edge.conditioning[k]);
      if (id == a || id == b)
        throw InvalidArgumentException(HERE) << "VineCopula conditioning component \"" << edge.conditioning[k] << "\" must differ from the conditioned pair";
      if (std::find(conditioning.begin(), conditioning.end(), id) != conditioning.end())
        throw InvalidArgumentException(HERE) << "VineCopula duplicate conditioning component \"" << edge.conditioning[k] << "\"";
      conditioning.push_back(id);
    }
    std::sort(conditioning.begin(), conditioning.end());
    const UnsignedInteger level = conditioning.size();
    if (level + 1 >= d)
      throw InvalidArgumentException(HERE) << "VineCopula conditioning set of size " << level << " is too large for dimension " << d;
    trees[level].push_back({a, b, conditioning});
    copulasByLevel[level].push_back(edge.copula);
    Indices pair(2);
    pair[0] = a;
    pair[1] = b;
    suppliedPairs.push_back(pair);
  }
  for (UnsignedInteger level = 0; level + 1 < d; ++level)
    if (trees[level].size() != d - 1 - level)
      throw InvalidArgumentException(HERE) << "VineCopula expected " << d - 1 - level << " edges at tree level " << level << ", got " << trees[level].size();
  const PeelResult peel = peelTrees(trees, d);
  matrix_ = Matrix(d, d);
  for (UnsignedInteger t = 0; t + 1 < d; ++t)
    for (UnsignedInteger e = 0; e + 1 + t < d; ++e)
      matrix_(t, e) = static_cast<Scalar>(peel.structArray[t][e]) + 1.0;
  for (UnsignedInteger i = 0; i < d; ++i)
    matrix_(d - 1 - i, i) = static_cast<Scalar>(peel.order[i]) + 1.0;
  copulaCollection_ = PersistentCollection<Distribution>(d * (d - 1) / 2);
  for (UnsignedInteger t = 0; t + 1 < d; ++t)
  {
    for (UnsignedInteger e = 0; e + 1 + t < d; ++e)
    {
      const PeelLocation & loc = peel.locations[t][e];
      const Distribution & srcCopula = copulasByLevel[loc.tree][loc.edge];
      copulaCollection_[arcIndex(t, e, d)] = loc.flipped ? transposedCopula(srcCopula) : srcCopula;
    }
  }
  arcBuffer_ = suppliedPairs;
  exchangeable_ = exchangeableFlags(copulaCollection_);
}

UnsignedInteger VineCopula::addComponent(const String & name)
{
  if (!arcBuffer_.empty() || copulaCollection_.getSize() > 0)
    throw InvalidArgumentException(HERE) << "VineCopula::addComponent cannot be called after edges have been added";
  Description description = getDescription();
  if (getDimension() == 0) description = Description();
  for (UnsignedInteger i = 0; i < description.getSize(); ++i)
    if (description[i] == name)
      throw InvalidArgumentException(HERE) << "VineCopula::addComponent duplicate component name \"" << name << "\"";
  const UnsignedInteger id = description.getSize();
  description.add(name);
  matrix_ = Matrix();
  exchangeable_.clear();
  setDimension(id + 1);
  setDescription(description);
  computeRange();
  return id;
}

UnsignedInteger VineCopula::getComponentId(const String & name) const
{
  const Description description = getDescription();
  for (UnsignedInteger i = 0; i < description.getSize(); ++i)
    if (description[i] == name) return i;
  throw InvalidArgumentException(HERE) << "VineCopula: unknown component \"" << name << "\"";
}

String VineCopula::getComponentName(const UnsignedInteger id) const
{
  if (id >= getDimension())
    throw OutOfBoundException(HERE) << "VineCopula::getComponentName expected component id < " << getDimension() << ", got " << id;
  return getDescription()[id];
}

VineCopula::VineCopula(const Matrix & matrix,
                       const Collection<Distribution> & copulaCollection)
  : DistributionImplementation()
{
  isCopula_ = true;
  setName("VineCopula");
  const UnsignedInteger d = matrix.getNbRows();
  if (copulaCollection.getSize() != d * (d - 1) / 2)
    throw InvalidArgumentException(HERE) << "VineCopula expected " << d * (d - 1) / 2
        << " pair-copulas for dimension " << d << ", got " << copulaCollection.getSize();
  for (UnsignedInteger i = 0; i < copulaCollection.getSize(); ++ i)
  {
    const Distribution & distribution = copulaCollection[i];
    if (distribution.getDimension() != 2)
      throw InvalidArgumentException(HERE) << "VineCopula expected bivariate distribution, got dimension " << distribution.getDimension();
    if (!distribution.isCopula())
      throw InvalidArgumentException(HERE) << "VineCopula expected a copula";
  }
  setDimension(d);
  computeRange();
  matrix_ = matrix;
  copulaCollection_ = copulaCollection;
  exchangeable_ = exchangeableFlags(copulaCollection_);
}

VineCopula * VineCopula::clone() const
{
  return new VineCopula(*this);
}

void VineCopula::addEdge(const Indices & indices, const Distribution & distribution)
{
  if (indices.getSize() != 2)
    throw InvalidArgumentException(HERE) << "VineCopula::addEdge expected 2 indices, got " << indices.getSize();
  if (distribution.getDimension() != 2)
    throw InvalidArgumentException(HERE) << "VineCopula::addEdge expected bivariate distribution, got dimension " << distribution.getDimension();
  if (!distribution.isCopula())
    throw InvalidArgumentException(HERE) << "VineCopula::addEdge expected a copula";

  const UnsignedInteger d = getDimension();
  const UnsignedInteger expectedArcs = d * (d - 1) / 2;
  if (arcBuffer_.size() >= expectedArcs)
    throw InvalidArgumentException(HERE) << "VineCopula::addEdge expected at most " << expectedArcs << " edges";

  // Roll back if completing the vine fails (e.g. unsupported arc orientation)
  std::vector<Indices> savedArcBuffer = arcBuffer_;
  PersistentCollection<Distribution> savedCopulaCollection = copulaCollection_;
  Matrix savedMatrix = matrix_;
  std::vector<Bool> savedExchangeable = exchangeable_;
  arcBuffer_.push_back(indices);
  copulaCollection_.add(distribution);
  try
  {
    buildMatrix();
  }
  catch (...)
  {
    arcBuffer_ = savedArcBuffer;
    copulaCollection_ = savedCopulaCollection;
    matrix_ = savedMatrix;
    exchangeable_ = savedExchangeable;
    throw;
  }
}

void VineCopula::addEdge(const String & first, const String & second,
                         const Description & conditioning, const Distribution & distribution)
{
  const UnsignedInteger a = getComponentId(first);
  const UnsignedInteger b = getComponentId(second);
  if (a == b)
    throw InvalidArgumentException(HERE) << "VineCopula::addEdge expected two distinct components, got \"" << first << "\" twice";
  std::vector<UnsignedInteger> conditioningIds;
  for (UnsignedInteger i = 0; i < conditioning.getSize(); ++i)
  {
    const UnsignedInteger id = getComponentId(conditioning[i]);
    if (id == a || id == b)
      throw InvalidArgumentException(HERE) << "VineCopula::addEdge conditioning component \"" << conditioning[i] << "\" must differ from the conditioned pair";
    if (std::find(conditioningIds.begin(), conditioningIds.end(), id) != conditioningIds.end())
      throw InvalidArgumentException(HERE) << "VineCopula::addEdge duplicate conditioning component \"" << conditioning[i] << "\"";
    conditioningIds.push_back(id);
  }
  const UnsignedInteger d = getDimension();
  const UnsignedInteger expectedArcs = d * (d - 1) / 2;
  if (arcBuffer_.size() < expectedArcs)
  {
    UnsignedInteger level = 0;
    UnsignedInteger before = 0;
    while (level + 1 < d && arcBuffer_.size() >= before + (d - 1 - level))
    {
      before += d - 1 - level;
      ++level;
    }
    if (conditioningIds.size() != level)
      throw InvalidArgumentException(HERE) << "VineCopula::addEdge expected a conditioning set of size " << level << " at this stage, got " << conditioningIds.size();
    if (level > 0)
    {
      const std::vector<UnsignedInteger> order = orderFromFirstTree(arcBuffer_, d);
      const UnsignedInteger posA = vinePosition(order, a);
      const UnsignedInteger posB = vinePosition(order, b);
      const UnsignedInteger lo = std::min(posA, posB);
      const UnsignedInteger hi = std::max(posA, posB);
      if (hi != lo + level + 1)
        throw InvalidArgumentException(HERE) << "VineCopula::addEdge conditioned pair (\"" << first << "\", \"" << second
            << "\") does not belong to tree " << level + 1 << " of the D-vine";
      std::vector<UnsignedInteger> expectedIds(order.begin() + static_cast<ptrdiff_t>(lo + 1),
                                               order.begin() + static_cast<ptrdiff_t>(hi));
      std::sort(conditioningIds.begin(), conditioningIds.end());
      std::sort(expectedIds.begin(), expectedIds.end());
      if (conditioningIds != expectedIds)
        throw InvalidArgumentException(HERE) << "VineCopula::addEdge conditioning set does not match the D-vine structure for pair (\"" << first << "\", \"" << second << "\")";
    }
  }
  Indices indices(2);
  indices[0] = a;
  indices[1] = b;
  addEdge(indices, distribution);
}

Matrix VineCopula::getMatrix() const
{
  return matrix_;
}

DistributionCollection VineCopula::getCopulaCollection() const
{
  return copulaCollection_;
}

VineEdgeCollection VineCopula::getEdges() const
{
  VineEdgeCollection edges;
  const UnsignedInteger d = getDimension();
  if (matrix_.getNbRows() > 0)
  {
    std::vector<UnsignedInteger> order;
    std::vector<std::vector<UnsignedInteger>> structArray;
    decodeStructFromMatrix(matrix_, order, structArray);
    for (UnsignedInteger tree = 0; tree + 1 < d; ++tree)
    {
      for (UnsignedInteger e = 0; e + 1 + tree < d; ++e)
      {
        VineEdge edge;
        edge.first = getComponentName(order[e]);
        edge.second = getComponentName(structArray[tree][e]);
        for (UnsignedInteger k = 0; k < tree; ++k)
          edge.conditioning.add(getComponentName(structArray[k][e]));
        edge.copula = copulaCollection_[arcIndex(tree, e, d)];
        edges.add(edge);
      }
    }
    return edges;
  }
  if (arcBuffer_.size() != copulaCollection_.getSize())
    throw InvalidArgumentException(HERE) << "VineCopula::getEdges: inconsistent pair-copula collection";
  std::vector<UnsignedInteger> order;
  Bool hasOrder = false;
  UnsignedInteger supplied = 0;
  for (UnsignedInteger tree = 0; tree + 1 < d && supplied < arcBuffer_.size(); ++tree)
  {
    if (tree > 0 && !hasOrder)
    {
      order = orderFromFirstTree(arcBuffer_, d);
      hasOrder = true;
    }
    for (UnsignedInteger e = 0; e + 1 + tree < d && supplied < arcBuffer_.size(); ++e, ++supplied)
    {
      VineEdge edge;
      edge.first = getComponentName(arcBuffer_[supplied][0]);
      edge.second = getComponentName(arcBuffer_[supplied][1]);
      if (tree > 0)
      {
        const UnsignedInteger pos0 = vinePosition(order, arcBuffer_[supplied][0]);
        const UnsignedInteger pos1 = vinePosition(order, arcBuffer_[supplied][1]);
        const UnsignedInteger lo = std::min(pos0, pos1);
        const UnsignedInteger hi = std::max(pos0, pos1);
        for (UnsignedInteger k = lo + 1; k < hi; ++k)
          edge.conditioning.add(getComponentName(order[k]));
      }
      edge.copula = copulaCollection_[supplied];
      edges.add(edge);
    }
  }
  return edges;
}

Distribution VineCopula::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension))
    throw InvalidArgumentException(HERE) << "VineCopula::getMarginal: indices must contain distinct values within dimension";
  const UnsignedInteger marginalDimension = indices.getSize();
  // Fall back to the generic (numerical-integration) marginal unless
  // the subset has an exact closed form in this vine. Closed forms:
  // a single component (uniform), a first-tree pair (its edge
  // copula), and sub-vines (closed under conditioning), whose
  // marginal is the sub-vine with the same pair copulas.
  if (marginalDimension == 0 || marginalDimension == dimension
      || !indices.isIncreasing() || matrix_.getNbRows() == 0)
    return DistributionImplementation::getMarginal(indices);
  if (marginalDimension == 1)
    return Uniform(0.0, 1.0);

  std::vector<UnsignedInteger> order;
  std::vector<std::vector<UnsignedInteger>> structArray;
  decodeStructFromMatrix(matrix_, order, structArray);
  const std::set<UnsignedInteger> subset(indices.begin(), indices.end());
  if (marginalDimension == 2)
  {
    for (UnsignedInteger e = 0; e + 1 < dimension; ++e)
    {
      const UnsignedInteger a = order[e];
      const UnsignedInteger b = structArray[0][e];
      if (subset.count(a) && subset.count(b))
      {
        const Distribution & copula = copulaCollection_[arcIndex(0, e, dimension)];
        if (a == indices[0]) return copula;
        try
        {
          return transposedCopula(copula);
        }
        catch (const InvalidArgumentException &)
        {
          break;
        }
      }
    }
    return DistributionImplementation::getMarginal(indices);
  }

  VineEdgeCollection subEdges;
  for (UnsignedInteger t = 0; t + 1 < dimension; ++t)
  {
    for (UnsignedInteger e = 0; e + 1 + t < dimension; ++e)
    {
      const UnsignedInteger a = order[e];
      const UnsignedInteger b = structArray[t][e];
      if (!subset.count(a) || !subset.count(b)) continue;
      Bool closed = true;
      for (UnsignedInteger k = 0; k < t; ++k)
        if (!subset.count(structArray[k][e])) closed = false;
      if (!closed) continue;
      VineEdge edge;
      edge.first = getComponentName(a);
      edge.second = getComponentName(b);
      for (UnsignedInteger k = 0; k < t; ++k)
        edge.conditioning.add(getComponentName(structArray[k][e]));
      edge.copula = copulaCollection_[arcIndex(t, e, dimension)];
      subEdges.add(edge);
    }
  }
  if (subEdges.getSize() == marginalDimension * (marginalDimension - 1) / 2)
  {
    Description subNames;
    for (UnsignedInteger i = 0; i < marginalDimension; ++i)
      subNames.add(getComponentName(indices[i]));
    try
    {
      return VineCopula(subNames, subEdges);
    }
    catch (const InvalidArgumentException &)
    {
      // Not a valid sub-vine: fall through to the generic marginal
    }
  }
  return DistributionImplementation::getMarginal(indices);
}

namespace
{

// Compute arc index in the collection for a D-vine
// tree: 0-indexed tree level
// edge: 0-indexed edge within the tree
UnsignedInteger arcIndex(UnsignedInteger tree, UnsignedInteger edge, UnsignedInteger d)
{
  return tree * d - tree * (tree + 1) / 2 + edge;
}

// P(Var_2 <= v | Var_1 = u) for a bivariate copula, unwrapping
// rotations analytically (with (A, B) the base pair, the rotated pair
// is (U, V) = (1-B, A) at 90, (1-A, 1-B) at 180, (B, 1-A) at 270).
Scalar condGivenFirst(const Distribution & copula, Scalar v, Scalar u)
{
  if (v <= 0.0) return 0.0;
  if (v >= 1.0) return 1.0;
  const RotatedCopula * p_rotated = dynamic_cast<const RotatedCopula *>(copula.getImplementation().get());
  if (p_rotated)
  {
    const Distribution base = p_rotated->getCopula();
    switch (p_rotated->getRotation() % 360)
    {
      case 0:
        return condGivenFirst(base, v, u);
      case 90:
        // P(V <= v | U = u) = P(A <= v | B = 1-u)
        if (isExchangeable(base))
          return SpecFunc::Clip01(base.computeConditionalCDF(v, Point(1, 1.0 - u)));
        break;
      case 180:
        return 1.0 - condGivenFirst(base, 1.0 - v, 1.0 - u);
      case 270:
        // P(V <= v | U = u) = 1 - P(A <= 1-v | B = u)
        if (isExchangeable(base))
          return 1.0 - SpecFunc::Clip01(base.computeConditionalCDF(1.0 - v, Point(1, u)));
        break;
      default:
        break;
    }
    // Non-exchangeable base at 90/270: fall through to the generic
    // conditional CDF of the rotated copula
  }
  return SpecFunc::Clip01(copula.computeConditionalCDF(v, Point(1, u)));
}

// P(Var_1 <= u | Var_2 = v) for a bivariate copula. OpenTURNS only
// provides the analytical conditional CDF of the second variable
// given the first, so for non-exchangeable copulas (other than
// rotations of exchangeable bases, handled analytically) use
// F(u | v) = dC(u, v)/dv by central difference.
Scalar condGivenSecond(const Distribution & copula, Scalar u, Scalar v)
{
  if (u <= 0.0) return 0.0;
  if (u >= 1.0) return 1.0;
  if (isExchangeable(copula))
    return condGivenFirst(copula, u, v);
  const RotatedCopula * p_rotated = dynamic_cast<const RotatedCopula *>(copula.getImplementation().get());
  if (p_rotated && isExchangeable(p_rotated->getCopula()))
  {
    const Distribution & base = p_rotated->getCopula();
    switch (p_rotated->getRotation() % 360)
    {
      case 0:
        return condGivenSecond(base, u, v);
      case 90:
        // P(U <= u | V = v) = 1 - P(B <= 1-u | A = v)
        return 1.0 - condGivenFirst(base, 1.0 - u, v);
      case 270:
        // P(U <= u | V = v) = P(B <= u | A = 1-v)
        return condGivenFirst(base, u, 1.0 - v);
      default:
        break;
    }
  }
  const Scalar h = 1e-6;
  const Scalar v0 = std::max(0.0, v - h);
  const Scalar v1 = std::min(1.0, v + h);
  const Scalar value = (copula.computeCDF(Point({u, v1})) - copula.computeCDF(Point({u, v0}))) / (v1 - v0);
  return SpecFunc::Clip01(value);
}

// Compute F(v | u) for the "right side" pseudo-observation
Scalar hfunc2(const Distribution & copula, Scalar v, Scalar u)
{
  return condGivenFirst(copula, v, u);
}

// Inverse of hfunc2: find v such that hfunc2(copula, v, u) = q
// Uses the analytical conditional quantile
Scalar hfunc2_inv(const Distribution & copula, Scalar q, Scalar u)
{
  if (q <= 0.0) return 0.0;
  if (q >= 1.0) return 1.0;
  return copula.computeConditionalQuantile(q, Point(1, u));
}

// Compute F(u | v) for the "left side" pseudo-observation, i.e.
// P(Var_1 <= u | Var_2 = v)
Scalar hfunc1(const Distribution & copula, Scalar u, Scalar v, const Bool exchangeable)
{
  if (exchangeable) return condGivenFirst(copula, u, v);
  return condGivenSecond(copula, u, v);
}

// Build the R-vine matrix for a D-vine with given order (0-based).
Matrix buildDVineMatrix(const std::vector<UnsignedInteger> & order)
{
  const UnsignedInteger d = order.size();
  Matrix mat(d, d);
  for (UnsignedInteger i = 0; i < d; ++i)
    for (UnsignedInteger j = 0; j < d; ++j)
      mat(i, j) = 0.0;

  // Fill the R-vine structure
  // Lower triangular matrix where:
  // - mat(d-1-i, i) = order[i] + 1 (counter-diagonal)
  // - mat(i, j) = order[i + j + 1] + 1 for i < d-1, j < d-1-i (structure above diagonal)
  for (UnsignedInteger i = 0; i < d; ++i)
    mat(d - 1 - i, i) = order[i] + 1.0;

  for (UnsignedInteger j = 0; j < d - 1; ++j)
    for (UnsignedInteger i = 0; i < d - 1 - j; ++i)
      mat(i, j) = order[i + j + 1] + 1.0;

  return mat;
}

// Extract the D-vine order (0-based) from the counter-diagonal of an
// R-vine matrix, rejecting any matrix that is not a D-vine matrix.
std::vector<UnsignedInteger> getOrderFromMatrix(const Matrix & matrix)
{
  const UnsignedInteger d = matrix.getNbRows();
  if (d == 0 || matrix.getNbColumns() != d)
    throw InvalidArgumentException(HERE) << "VineCopula expected a non-empty square matrix";
  std::vector<UnsignedInteger> order(d);
  std::vector<Bool> seen(d, false);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    const Scalar entry = matrix(d - 1 - i, i);
    if (entry < 1.0 || entry > static_cast<Scalar>(d) || std::floor(entry) != entry)
      throw InvalidArgumentException(HERE) << "VineCopula: invalid R-vine matrix";
    const UnsignedInteger variable = static_cast<UnsignedInteger>(entry) - 1;
    if (seen[variable])
      throw InvalidArgumentException(HERE) << "VineCopula: invalid R-vine matrix";
    seen[variable] = true;
    order[i] = variable;
  }
  if (!(buildDVineMatrix(order) == matrix))
    throw InvalidArgumentException(HERE) << "VineCopula: only D-vine matrices are supported";
  return order;
}

// Decode (order, struct array) from an R-vine matrix (1-based entries
// converted to 0-based variable indices).
void decodeStructFromMatrix(const Matrix & matrix,
                            std::vector<UnsignedInteger> & order,
                            std::vector<std::vector<UnsignedInteger>> & structArray)
{
  const UnsignedInteger d = matrix.getNbRows();
  if (d == 0 || matrix.getNbColumns() != d)
    throw InvalidArgumentException(HERE) << "VineCopula expected a non-empty square matrix";
  order.assign(d, 0);
  std::vector<Bool> seen(d, false);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    const Scalar entry = matrix(d - 1 - i, i);
    if (entry < 1.0 || entry > static_cast<Scalar>(d) || std::floor(entry) != entry)
      throw InvalidArgumentException(HERE) << "VineCopula: invalid R-vine matrix";
    const UnsignedInteger variable = static_cast<UnsignedInteger>(entry) - 1;
    if (seen[variable])
      throw InvalidArgumentException(HERE) << "VineCopula: invalid R-vine matrix";
    seen[variable] = true;
    order[i] = variable;
  }
  structArray.assign(d > 0 ? d - 1 : 0, std::vector<UnsignedInteger>());
  for (UnsignedInteger t = 0; t + 1 < d; ++t)
    structArray[t].assign(d - 1 - t, 0);
  for (UnsignedInteger e = 0; e + 1 < d; ++e)
  {
    std::vector<Bool> inColumn(d, false);
    inColumn[order[e]] = true;
    for (UnsignedInteger t = 0; t + 1 + e < d; ++t)
    {
      const Scalar entry = matrix(t, e);
      if (entry < 1.0 || entry > static_cast<Scalar>(d) || std::floor(entry) != entry)
        throw InvalidArgumentException(HERE) << "VineCopula: invalid R-vine matrix";
      const UnsignedInteger variable = static_cast<UnsignedInteger>(entry) - 1;
      if (inColumn[variable])
        throw InvalidArgumentException(HERE) << "VineCopula: invalid R-vine matrix";
      inColumn[variable] = true;
      structArray[t][e] = variable;
    }
  }
}

// Sampling a general R-vine by tree peeling and h-function inversion
// propagation, following skfolio's VineCopula sampling algorithm.
Scalar hinv1Samp(const Distribution & copula, const Scalar p, const Scalar q, const Bool exchangeable)
{
  Scalar lo = 0.0;
  Scalar hi = 1.0;
  for (UnsignedInteger it = 0; it < 50; ++it)
  {
    const Scalar mid = 0.5 * (lo + hi);
    if (hfunc1(copula, mid, q, exchangeable) < p) lo = mid;
    else hi = mid;
  }
  return 0.5 * (lo + hi);
}

Point sampleGeneralRvine(const Matrix & matrix,
                         const PersistentCollection<Distribution> & collection,
                         const std::vector<Bool> & flags)
{
  const UnsignedInteger d = matrix.getNbRows();
  std::vector<UnsignedInteger> order;
  std::vector<std::vector<UnsignedInteger>> structArray;
  decodeStructFromMatrix(matrix, order, structArray);
  const UnsignedInteger truncLvl = d - 1;
  // Natural-order labels and per-column minima of positions
  std::vector<UnsignedInteger> posInOrder(d);
  for (UnsignedInteger j = 0; j < d; ++j) posInOrder[order[j]] = j;
  std::vector<std::vector<UnsignedInteger>> structNat(truncLvl);
  for (UnsignedInteger t = 0; t < truncLvl; ++t)
  {
    structNat[t].assign(d - 1 - t, 0);
    for (UnsignedInteger e = 0; e + 1 + t < d; ++e)
      structNat[t][e] = posInOrder[structArray[t][e]];
  }
  // Inverse Rosenblatt transform following vinecopulib's
  // inverse_rosenblatt_impl (continuous case): hinv2/hfunc1 arrays
  // indexed [level][natural position].  vinecopulib's hinv2((p, q))
  // solves F(first <= z | second = q) = p (our hinv1Samp), and its
  // hfunc1((x, y)) is F(second <= y | first = x) (our hfunc2).
  std::vector<std::vector<double>> hinv2arr(d + 1, std::vector<double>(d, 0.0));
  std::vector<std::vector<double>> hfunc1arr(d + 1, std::vector<double>(d, 0.0));
  for (UnsignedInteger j = 0; j < d; ++j)
  {
    const UnsignedInteger lvl = std::min(truncLvl, d - j - 1);
    double w = RandomGenerator::Generate();
    w = std::min(1.0 - 1e-9, std::max(1e-9, w));
    hinv2arr[lvl][j] = w;
  }
  if (d >= 1) hfunc1arr[0][d - 1] = hinv2arr[0][d - 1];
  for (ptrdiff_t var = static_cast<ptrdiff_t>(d) - 2; var >= 0; --var)
  {
    const UnsignedInteger varPos = static_cast<UnsignedInteger>(var);
    const ptrdiff_t treeStart = static_cast<ptrdiff_t>(std::min(truncLvl - 1, d - varPos - 2));
    for (ptrdiff_t tree = treeStart; tree >= 0; --tree)
    {
      const UnsignedInteger t = static_cast<UnsignedInteger>(tree);
      const UnsignedInteger idx = arcIndex(t, varPos, d);
      const Distribution & cop = collection[idx];
      UnsignedInteger mPos = structNat[t][varPos];
      for (UnsignedInteger k = 0; k < t; ++k)
        mPos = std::min(mPos, structNat[k][varPos]);
      const double col0 = hinv2arr[t + 1][varPos];
      const double col1 = (mPos == structNat[t][varPos]) ? hinv2arr[t][mPos] : hfunc1arr[t][mPos];
      const double newFirst = hinv1Samp(cop, col0, col1, exchangeableAt(collection, flags, idx));
      hinv2arr[t][varPos] = newFirst;
      if (varPos + 1 < d)
      {
        const double secondPseudo = cop.computeConditionalCDF(col1, Point({newFirst}));
        hfunc1arr[t + 1][varPos] = SpecFunc::Clip01(secondPseudo);
      }
    }
  }
  Point result(d);
  for (UnsignedInteger j = 0; j < d; ++j)
    result[order[j]] = SpecFunc::Clip01(hinv2arr[0][j]);
  return result;
}

// Leaf-peeling conversion of a tree sequence to (order, struct array,
PeelResult peelTrees(const std::vector<std::vector<GraphEdgeIn>> & trees, const UnsignedInteger d)
{
  struct AugEdge
  {
    UnsignedInteger node1 = 0;
    UnsignedInteger node2 = 0;
    UnsignedInteger source = 0;
    const GraphEdgeIn * edge = nullptr;
    Bool consumed = false;
  };
  struct AugTree
  {
    std::vector<AugEdge> edges;
    std::vector<UnsignedInteger> degrees;
  };
  const UnsignedInteger truncLvl = trees.size();
  std::vector<AugTree> augmented(truncLvl);
  for (UnsignedInteger t = 0; t < truncLvl; ++t)
  {
    AugTree atree;
    if (t == 0)
    {
      std::vector<Bool> seenVar(d, false);
      for (UnsignedInteger i = 0; i < trees[t].size(); ++i)
      {
        const GraphEdgeIn & ed = trees[t][i];
        if (ed.a < d) seenVar[ed.a] = true;
        if (ed.b < d) seenVar[ed.b] = true;
        atree.edges.push_back({ed.a, ed.b, i, &ed, false});
      }
      for (UnsignedInteger v = 0; v < d; ++v)
        if (!seenVar[v])
          throw InvalidArgumentException(HERE) << "VineCopula: tree 0 is missing variable " << v;
      atree.degrees.assign(d, 0);
    }
    else
    {
      std::map<std::pair<UnsignedInteger, std::vector<UnsignedInteger>>, UnsignedInteger> lookup;
      for (UnsignedInteger i = 0; i < augmented[t - 1].edges.size(); ++i)
      {
        const GraphEdgeIn & ed = *augmented[t - 1].edges[i].edge;
        std::vector<UnsignedInteger> key1 = ed.conditioning;
        key1.insert(std::lower_bound(key1.begin(), key1.end(), ed.b), ed.b);
        lookup[{ed.a, key1}] = i;
        std::vector<UnsignedInteger> key2 = ed.conditioning;
        key2.insert(std::lower_bound(key2.begin(), key2.end(), ed.a), ed.a);
        lookup[{ed.b, key2}] = i;
      }
      for (UnsignedInteger i = 0; i < trees[t].size(); ++i)
      {
        const GraphEdgeIn & ed = trees[t][i];
        std::vector<UnsignedInteger> cond = ed.conditioning;
        std::sort(cond.begin(), cond.end());
        auto it1 = lookup.find({ed.a, cond});
        auto it2 = lookup.find({ed.b, cond});
        if (it1 == lookup.end() || it2 == lookup.end())
          throw InvalidArgumentException(HERE) << "VineCopula: proximity condition violated in tree " << t;
        atree.edges.push_back({it1->second, it2->second, i, &ed, false});
      }
      atree.degrees.assign(augmented[t - 1].edges.size(), 0);
    }
    for (const AugEdge & e : atree.edges)
    {
      atree.degrees[e.node1]++;
      atree.degrees[e.node2]++;
    }
    augmented[t] = std::move(atree);
  }

  PeelResult result;
  result.order.assign(d, 0);
  result.structArray.assign(truncLvl, std::vector<UnsignedInteger>());
  result.locations.assign(truncLvl, std::vector<PeelLocation>());
  for (UnsignedInteger t = 0; t < truncLvl; ++t)
  {
    result.structArray[t].assign(d - 1 - t, 0);
    result.locations[t].assign(d - 1 - t, PeelLocation());
  }
  for (UnsignedInteger col = 0; col + 1 < d; ++col)
  {
    UnsignedInteger t = std::min(truncLvl, d - 1 - col);
    if (t == 0) t = 1;
    AugTree & tree = augmented[t - 1];
    UnsignedInteger diag = 0;
    Bool foundDiag = false;
    for (const AugEdge & e : tree.edges)
    {
      if (e.consumed) continue;
      if (tree.degrees[e.node1] == 1)
      {
        diag = e.edge->a;
        foundDiag = true;
        break;
      }
      if (tree.degrees[e.node2] == 1)
      {
        diag = e.edge->b;
        foundDiag = true;
        break;
      }
    }
    if (!foundDiag)
      throw InvalidArgumentException(HERE) << "VineCopula: no leaf found while peeling tree " << (t - 1);
    result.order[col] = diag;
    std::vector<UnsignedInteger> checkSet;
    Bool found = false;
    for (AugEdge & e : tree.edges)
    {
      if (e.consumed) continue;
      const Bool asA = (tree.degrees[e.node1] == 1) && (e.edge->a == diag);
      const Bool asB = (tree.degrees[e.node2] == 1) && (e.edge->b == diag);
      if (!asA && !asB) continue;
      result.structArray[t - 1][col] = asA ? e.edge->b : e.edge->a;
      result.locations[t - 1][col] = {t - 1, e.source, diag != e.edge->a};
      checkSet = e.edge->conditioning;
      tree.degrees[e.node1]--;
      tree.degrees[e.node2]--;
      e.consumed = true;
      found = true;
      break;
    }
    if (!found)
      throw InvalidArgumentException(HERE) << "VineCopula: diagonal variable is not an available leaf";
    for (UnsignedInteger k = 1; k < t; ++k)
    {
      const UnsignedInteger treeIdx = t - 1 - k;
      AugTree & ltree = augmented[treeIdx];
      checkSet.insert(std::lower_bound(checkSet.begin(), checkSet.end(), diag), diag);
      Bool matched = false;
      for (AugEdge & e : ltree.edges)
      {
        if (e.consumed) continue;
        std::vector<UnsignedInteger> allIndices = e.edge->conditioning;
        allIndices.insert(std::lower_bound(allIndices.begin(), allIndices.end(), e.edge->a), e.edge->a);
        allIndices.insert(std::lower_bound(allIndices.begin(), allIndices.end(), e.edge->b), e.edge->b);
        if (allIndices != checkSet) continue;
        result.structArray[treeIdx][col] = (e.edge->a == diag) ? e.edge->b : e.edge->a;
        result.locations[treeIdx][col] = {treeIdx, e.source, diag != e.edge->a};
        checkSet = e.edge->conditioning;
        ltree.degrees[e.node1]--;
        ltree.degrees[e.node2]--;
        e.consumed = true;
        matched = true;
        break;
      }
      if (!matched)
        throw InvalidArgumentException(HERE) << "VineCopula: proximity condition violated while peeling";
    }
  }
  if (d >= 2) result.order[d - 1] = result.structArray[0][d - 2];
  return result;
}

Bool exchangeableAt(const PersistentCollection<Distribution> & collection,
                    const std::vector<Bool> & flags, const UnsignedInteger idx)
{
  return idx < flags.size() ? flags[idx] : isExchangeable(collection[idx]);
}

Bool isIdentityOrder(const std::vector<UnsignedInteger> & order)
{
  for (UnsignedInteger i = 0; i < order.size(); ++i)
    if (order[i] != i) return false;
  return true;
}

// Pseudo-observations v[t][e] = F(u_e | u_{e+1}, ..., u_{e+t}) for the
// first m variables (in vine order), with v[0][j] = u_j.
std::vector<std::vector<Scalar>> prefixPseudos(const Point & u, const UnsignedInteger m,
                                               const PersistentCollection<Distribution> & collection,
                                               const std::vector<Bool> & flags, const UnsignedInteger d)
{
  // Per-edge pseudo-observations L[t][e] = F(u_e | u_{e+1}, ..., u_{e+t})
  // and R[t][e] = F(u_{e+t+1} | u_{e+1}, ..., u_{e+t}), as in prefixPDF.
  // The returned array stores L (callers only index e + t < m - 1 slots,
  // which are exactly the per-edge slots).
  std::vector<std::vector<Scalar>> v(m);
  for (UnsignedInteger t = 0; t < m; ++t) v[t].resize(m - t);
  if (m == 0) return v;
  std::vector<std::vector<Scalar>> L(m - 1);
  std::vector<std::vector<Scalar>> R(m - 1);
  for (UnsignedInteger t = 0; t + 1 < m; ++t)
  {
    L[t].assign(m - 1 - t, 0.0);
    R[t].assign(m - 1 - t, 0.0);
  }
  for (UnsignedInteger j = 0; j < m; ++j) v[0][j] = u[j];
  for (UnsignedInteger e = 0; e + 1 < m; ++e)
  {
    L[0][e] = u[e];
    R[0][e] = u[e + 1];
  }
  for (UnsignedInteger t = 1; t + 1 < m; ++t)
  {
    for (UnsignedInteger e = 0; e + 1 + t < m; ++e)
    {
      const UnsignedInteger idxLeft = arcIndex(t - 1, e, d);
      L[t][e] = hfunc1(collection[idxLeft], L[t - 1][e], R[t - 1][e],
                       exchangeableAt(collection, flags, idxLeft));
      const UnsignedInteger idxRight = arcIndex(t - 1, e + 1, d);
      R[t][e] = hfunc2(collection[idxRight], R[t - 1][e + 1], L[t - 1][e + 1]);
    }
  }
  for (UnsignedInteger t = 1; t + 1 < m; ++t)
    for (UnsignedInteger e = 0; e + 1 + t < m; ++e)
      v[t][e] = L[t][e];
  // Last slot of each row, F(u_{m-1-t} | u_{m-t}, ..., u_{m-1}), is not
  // a per-edge pseudo but follows from the per-edge ones above
  for (UnsignedInteger t = 1; t < m; ++t)
  {
    const UnsignedInteger e = m - 1 - t;
    const UnsignedInteger idx = arcIndex(t - 1, e, d);
    v[t][e] = hfunc1(collection[idx], v[t - 1][e], R[t - 1][e],
                     exchangeableAt(collection, flags, idx));
  }
  return v;
}

// Sequential conditional CDFs F(u_i | u_0, ..., u_{i-1}) in vine order.
Point sequentialCDFPrefix(const Point & u, const UnsignedInteger m,
                          const PersistentCollection<Distribution> & collection,
                          const std::vector<Bool> & flags, const UnsignedInteger d)
{
  Point result(m);
  if (m == 0) return result;
  result[0] = SpecFunc::Clip01(u[0]);
  const std::vector<std::vector<Scalar>> v = prefixPseudos(u, m, collection, flags, d);
  for (UnsignedInteger i = 1; i < m; ++i)
  {
    Scalar value = u[i];
    for (UnsignedInteger t = 0; t < i; ++t)
      value = hfunc2(collection[arcIndex(t, i - 1 - t, d)], value, v[t][i - 1 - t]);
    result[i] = SpecFunc::Clip01(value);
  }
  return result;
}

// Inverse Rosenblatt cascade in vine order (as in getRealization, but
// driven by the given levels q instead of random uniforms).
Point sequentialQuantilePrefix(const Point & q, const UnsignedInteger m,
                               const PersistentCollection<Distribution> & collection,
                               const std::vector<Bool> & flags, const UnsignedInteger d)
{
  Point result(m);
  if (m == 0) return result;
  std::vector<std::vector<Scalar>> v(m);
  for (UnsignedInteger t = 0; t < m; ++t) v[t].resize(m - t);
  v[0][0] = q[0];
  result[0] = q[0];
  for (UnsignedInteger i = 1; i < m; ++i)
  {
    Scalar value = q[i];
    // rightPseudo[tree] = per-edge right pseudo of edge (tree, i-tree-1)
    // after the inverse step at that tree (see prefixPseudos)
    std::vector<Scalar> rightPseudo(i);
    for (UnsignedInteger k = i; k > 0; --k)
    {
      const UnsignedInteger tree = k - 1;
      value = hfunc2_inv(collection[arcIndex(tree, i - tree - 1, d)], value, v[tree][i - tree - 1]);
      rightPseudo[tree] = value;
    }
    v[0][i] = value;
    result[i] = value;
    for (UnsignedInteger k = 1; k <= i; ++k)
    {
      const UnsignedInteger idx = arcIndex(k - 1, i - k, d);
      v[k][i - k] = hfunc1(collection[idx], v[k - 1][i - k], rightPseudo[k - 1],
                           exchangeableAt(collection, flags, idx));
    }
  }
  return result;
}

// Density of the first m variables (in vine order).
Scalar prefixPDF(const Point & u, const UnsignedInteger m,
                 const PersistentCollection<Distribution> & collection,
                 const std::vector<Bool> & flags, const UnsignedInteger d)
{
  if (m <= 1) return 1.0;
  const UnsignedInteger nbTrees = m - 1;
  std::vector<std::vector<Scalar>> L(nbTrees);
  std::vector<std::vector<Scalar>> R(nbTrees);
  for (UnsignedInteger t = 0; t < nbTrees; ++t)
  {
    L[t].resize(m - 1 - t);
    R[t].resize(m - 1 - t);
  }
  for (UnsignedInteger e = 0; e < m - 1; ++e)
  {
    L[0][e] = u[e];
    R[0][e] = u[e + 1];
  }
  Scalar pdf = 1.0;
  for (UnsignedInteger e = 0; e < m - 1; ++e)
    pdf *= collection[arcIndex(0, e, d)].computePDF(Point({L[0][e], R[0][e]}));
  for (UnsignedInteger t = 1; t < nbTrees; ++t)
  {
    for (UnsignedInteger e = 0; e < m - 1 - t; ++e)
    {
      const UnsignedInteger idxLeft = arcIndex(t - 1, e, d);
      L[t][e] = hfunc1(collection[idxLeft], L[t - 1][e], R[t - 1][e],
                       exchangeableAt(collection, flags, idxLeft));
      const UnsignedInteger idxRight = arcIndex(t - 1, e + 1, d);
      R[t][e] = hfunc2(collection[idxRight], R[t - 1][e + 1], L[t - 1][e + 1]);
      pdf *= collection[arcIndex(t, e, d)].computePDF(Point({L[t][e], R[t][e]}));
    }
  }
  return pdf;
}

Point sequentialPDFPrefix(const Point & u, const UnsignedInteger m,
                          const PersistentCollection<Distribution> & collection,
                          const std::vector<Bool> & flags, const UnsignedInteger d)
{
  Point result(m);
  if (m == 0) return result;
  result[0] = 1.0;
  for (UnsignedInteger i = 1; i < m; ++i)
    result[i] = prefixPDF(u, i + 1, collection, flags, d) / prefixPDF(u, i, collection, flags, d);
  return result;
}

// Inverse of hfunc1 in its first argument.
Scalar hfunc1_inv(const Distribution & copula, const Scalar q, const Scalar v, const Bool exchangeable)
{
  if (q <= 0.0) return 0.0;
  if (q >= 1.0) return 1.0;
  if (exchangeable)
    return hfunc2_inv(copula, q, v);
  Scalar lo = 0.0;
  Scalar hi = 1.0;
  for (UnsignedInteger it = 0; it < 50; ++it)
  {
    const Scalar mid = 0.5 * (lo + hi);
    if (hfunc1(copula, mid, v, exchangeable) < q) lo = mid;
    else hi = mid;
  }
  return 0.5 * (lo + hi);
}

// D-vine order from the tree-0 edges (first d-1 arcs), oriented to
// match the first supplied edge.
std::vector<UnsignedInteger> orderFromFirstTree(const std::vector<Indices> & arcBuffer, const UnsignedInteger d)
{
  if (d < 2 || arcBuffer.size() < d - 1)
    throw InvalidArgumentException(HERE) << "VineCopula: incomplete first tree";
  std::map<UnsignedInteger, std::set<UnsignedInteger>> adj;
  for (UnsignedInteger i = 0; i < d - 1; ++i)
  {
    const UnsignedInteger a = arcBuffer[i][0];
    const UnsignedInteger b = arcBuffer[i][1];
    adj[a].insert(b);
    adj[b].insert(a);
  }
  UnsignedInteger start = arcBuffer[0][0];
  for (const auto & pair : adj)
  {
    if (pair.second.size() == 1)
    {
      start = pair.first;
      break;
    }
  }
  std::vector<UnsignedInteger> order(d);
  order[0] = start;
  for (UnsignedInteger i = 1; i < d; ++i)
  {
    for (UnsignedInteger neighbor : adj[order[i - 1]])
    {
      if ((i == 1) || (neighbor != order[i - 2]))
      {
        order[i] = neighbor;
        break;
      }
    }
  }
  {
    auto it = std::find(order.begin(), order.end(), arcBuffer[0][0]);
    if (it != order.end() && it != order.begin() && *(it - 1) == arcBuffer[0][1])
      std::reverse(order.begin(), order.end());
  }
  std::vector<Bool> seen(d, false);
  for (UnsignedInteger variable : order)
  {
    if (variable >= d || seen[variable])
      throw InvalidArgumentException(HERE) << "VineCopula: first-tree edges do not form a path";
    seen[variable] = true;
  }
  return order;
}

} // anonymous namespace

void VineCopula::buildMatrix()
{
  const UnsignedInteger d = getDimension();
  if (d == 0) return;
  const UnsignedInteger expectedArcs = d * (d - 1) / 2;
  if (arcBuffer_.size() < expectedArcs) return;
  if (arcBuffer_.size() > expectedArcs)
  {
    throw InvalidArgumentException(HERE)
        << "VineCopula::buildMatrix expected at most " << expectedArcs
        << " edges, got " << arcBuffer_.size();
  }
  // Extract D-vine order from tree 0 edges (first d-1 edges)
  const std::vector<UnsignedInteger> order0 = orderFromFirstTree(arcBuffer_, d);

  // Reorder the pair-copulas from the supplied arc order to the
  // tree-by-tree positional order of the normalized path.  An arc
  // supplied in reverse orientation is only accepted for an
  // exchangeable copula, whose density is left unchanged by swapping.
  {
    const UnsignedInteger nbArcs = arcBuffer_.size();
    PersistentCollection<Distribution> reordered(nbArcs);
    UnsignedInteger supplied = 0;
    for (UnsignedInteger tree = 0; tree + 1 < d; ++tree)
    {
      for (UnsignedInteger edgeInTree = 0; edgeInTree < d - 1 - tree; ++edgeInTree, ++supplied)
      {
        const Indices & arc = arcBuffer_[supplied];
        Bool found = false;
        for (UnsignedInteger p = 0; p + tree + 1 < d; ++p)
        {
          const UnsignedInteger left = order0[p];
          const UnsignedInteger right = order0[p + tree + 1];
          const Bool forward = (arc[0] == left && arc[1] == right);
          const Bool backward = (arc[0] == right && arc[1] == left);
          if (!forward && !backward) continue;
          reordered[arcIndex(tree, p, d)] = backward ? transposedCopula(copulaCollection_[supplied])
                                                     : copulaCollection_[supplied];
          found = true;
          break;
        }
        if (!found)
          throw InvalidArgumentException(HERE) << "VineCopula::buildMatrix: arc [" << arc[0] << ", " << arc[1]
              << "] does not belong to tree " << tree + 1 << " of the D-vine";
      }
    }
    copulaCollection_ = reordered;
    exchangeable_ = exchangeableFlags(copulaCollection_);
  }

  matrix_ = buildDVineMatrix(order0);
}

Scalar VineCopula::computePDF(const Point & point) const
{
  return std::exp(computeLogPDF(point));
}

Scalar VineCopula::computeLogPDF(const Point & point) const
{
  if (matrix_.getNbRows() == 0)
    throw InvalidArgumentException(HERE) << "VineCopula::computeLogPDF: no edges added";
  const UnsignedInteger d = getDimension();
  if (point.getDimension() != d)
    throw InvalidArgumentException(HERE) << "VineCopula::computeLogPDF expected point of dimension " << d << ", got " << point.getDimension();
  if (copulaCollection_.getSize() != d * (d - 1) / 2)
    throw InvalidArgumentException(HERE) << "VineCopula::computeLogPDF: inconsistent pair-copula collection";
  std::vector<UnsignedInteger> order;
  std::vector<std::vector<UnsignedInteger>> structArray;
  decodeStructFromMatrix(matrix_, order, structArray);
  const UnsignedInteger nbTrees = d - 1;

  // Positional edge (t, e): conditioned pair (order[e], structArray[t][e])
  // given conditioning set {structArray[k][e] : k < t} (see getEdges()).
  // Left pseudo F(order[e] | C) always comes from edge (t-1, e) (same
  // column, first conditioned variable). Right pseudo F(b | C) comes
  // from the unique tree-(t-1) edge whose conditioned pair contains b
  // and whose conditioning set union the other conditioned variable
  // equals C (proximity condition); this is not always edge e+1 for a
  // general R-vine, so it is searched for explicitly.
  struct RightSource
  {
    UnsignedInteger edge = 0;
    Bool bIsFirst = false;
  };
  std::vector<std::vector<RightSource>> rightSources(nbTrees);
  for (UnsignedInteger t = 1; t < nbTrees; ++t)
  {
    rightSources[t].assign(d - 1 - t, RightSource());
    for (UnsignedInteger e = 0; e + t + 1 < d; ++e)
    {
      const UnsignedInteger b = structArray[t][e];
      Bool found = false;
      for (UnsignedInteger e2 = 0; e2 + t < d && !found; ++e2)
      {
        const UnsignedInteger pair1 = order[e2];
        const UnsignedInteger pair2 = structArray[t - 1][e2];
        if (b != pair1 && b != pair2) continue;
        const UnsignedInteger other = (b == pair1) ? pair2 : pair1;
        // Conditioning set of edge (t-1, e2) is structArray[k][e2], k < t-1;
        // required set is {other} union that set, of size t.
        Bool matches = true;
        for (UnsignedInteger k = 0; k < t && matches; ++k)
        {
          const UnsignedInteger needed = structArray[k][e];
          matches = (needed == other);
          for (UnsignedInteger k2 = 0; k2 + 1 < t && !matches; ++k2)
            matches = (needed == structArray[k2][e2]);
        }
        if (matches)
        {
          rightSources[t][e] = {e2, b == pair1};
          found = true;
        }
      }
      if (!found)
        throw InvalidArgumentException(HERE) << "VineCopula: invalid R-vine matrix (no source edge for tree " << t << ", edge " << e << ")";
    }
  }

  // L[t][e] / R[t][e]: left/right pseudo-observations of positional
  // edge (t, e), i.e. F(a | C) and F(b | C) for its conditioned pair.
  std::vector<std::vector<Scalar>> L(nbTrees);
  std::vector<std::vector<Scalar>> R(nbTrees);
  for (UnsignedInteger t = 0; t < nbTrees; ++t)
  {
    L[t].resize(d - 1 - t);
    R[t].resize(d - 1 - t);
  }

  // Tree 0: original values of the conditioned pairs
  for (UnsignedInteger e = 0; e < d - 1; ++e)
  {
    L[0][e] = point[order[e]];
    R[0][e] = point[structArray[0][e]];
  }

  Scalar logpdf = 0.0;

  // Density contribution for tree 0
  for (UnsignedInteger e = 0; e < d - 1; ++e)
    logpdf += copulaCollection_[e].computeLogPDF(Point({L[0][e], R[0][e]}));

  // Higher trees
  for (UnsignedInteger t = 1; t < nbTrees; ++t)
  {
    const UnsignedInteger nbEdges = d - 1 - t;
    for (UnsignedInteger e = 0; e < nbEdges; ++e)
    {
      // Left pseudo from edge (t-1, e) of the same column
      {
        const UnsignedInteger idx = arcIndex(t - 1, e, d);
        L[t][e] = hfunc1(copulaCollection_[idx], L[t - 1][e], R[t - 1][e],
                         idx < exchangeable_.size() ? exchangeable_[idx] : isExchangeable(copulaCollection_[idx]));
      }

      // Right pseudo from the source edge found above
      {
        const RightSource & src = rightSources[t][e];
        const UnsignedInteger idx = arcIndex(t - 1, src.edge, d);
        if (src.bIsFirst)
          R[t][e] = hfunc1(copulaCollection_[idx], L[t - 1][src.edge], R[t - 1][src.edge],
                           idx < exchangeable_.size() ? exchangeable_[idx] : isExchangeable(copulaCollection_[idx]));
        else
          R[t][e] = hfunc2(copulaCollection_[idx], R[t - 1][src.edge], L[t - 1][src.edge]);
      }

      // Density contribution for this edge
      const UnsignedInteger idx = arcIndex(t, e, d);
      logpdf += copulaCollection_[idx].computeLogPDF(Point({L[t][e], R[t][e]}));
    }
  }

  return logpdf;
}

Scalar VineCopula::computeCDF(const Point & point) const
{
  if (matrix_.getNbRows() == 0)
    throw InvalidArgumentException(HERE) << "VineCopula::computeCDF: no edges added";
  return DistributionImplementation::computeCDF(point);
}

Scalar VineCopula::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension())
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional CDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  if (matrix_.getNbRows() == 0)
    return DistributionImplementation::computeConditionalCDF(xj, xcond);
  std::vector<UnsignedInteger> order;
  try { order = getOrderFromMatrix(matrix_); }
  catch (const InvalidArgumentException &) { return DistributionImplementation::computeConditionalCDF(xj, xcond); }
  if (!isIdentityOrder(order))
    return DistributionImplementation::computeConditionalCDF(xj, xcond);
  Point prefix = xcond;
  prefix.add(xj);
  return sequentialCDFPrefix(prefix, conditioningDimension + 1, copulaCollection_, exchangeable_, getDimension())[conditioningDimension];
}

Scalar VineCopula::computeConditionalQuantile(const Scalar p, const Point & xcond) const
{
  if (!((p >= 0.0) && (p <= 1.0)))
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level p=" << p << " outside of [0, 1]";
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension())
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile with a conditioning point of dimension greater or equal to the distribution dimension.";
  if (conditioningDimension == 0)
    return p;
  if (matrix_.getNbRows() == 0)
    return DistributionImplementation::computeConditionalQuantile(p, xcond);
  std::vector<UnsignedInteger> order;
  try { order = getOrderFromMatrix(matrix_); }
  catch (const InvalidArgumentException &) { return DistributionImplementation::computeConditionalQuantile(p, xcond); }
  if (!isIdentityOrder(order))
    return DistributionImplementation::computeConditionalQuantile(p, xcond);
  const UnsignedInteger i = conditioningDimension;
  const UnsignedInteger d = getDimension();
  const std::vector<std::vector<Scalar>> v = prefixPseudos(xcond, i, copulaCollection_, exchangeable_, d);
  Scalar value = p;
  for (UnsignedInteger k = i; k > 0; --k)
  {
    const UnsignedInteger tree = k - 1;
    value = hfunc2_inv(copulaCollection_[arcIndex(tree, i - tree - 1, d)], value, v[tree][i - tree - 1]);
  }
  return value;
}

Point VineCopula::computeSequentialConditionalCDF(const Point & x) const
{
  if (x.getDimension() != getDimension())
    throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << getDimension() << ", got dimension=" << x.getDimension();
  if (matrix_.getNbRows() == 0)
    return DistributionImplementation::computeSequentialConditionalCDF(x);
  std::vector<UnsignedInteger> order;
  try { order = getOrderFromMatrix(matrix_); }
  catch (const InvalidArgumentException &) { return DistributionImplementation::computeSequentialConditionalCDF(x); }
  if (!isIdentityOrder(order))
    return DistributionImplementation::computeSequentialConditionalCDF(x);
  return sequentialCDFPrefix(x, getDimension(), copulaCollection_, exchangeable_, getDimension());
}

Point VineCopula::computeSequentialConditionalQuantile(const Point & q) const
{
  if (q.getDimension() != getDimension())
    throw InvalidArgumentException(HERE) << "Cannot compute sequential conditional quantile from an argument of dimension=" << q.getDimension() << ", expected " << getDimension();
  for (UnsignedInteger i = 0; i < q.getDimension(); ++i)
    if (!((q[i] >= 0.0) && (q[i] <= 1.0)))
      throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level q[" << i << "]=" << q[i] << " outside of [0, 1]";
  if (matrix_.getNbRows() == 0)
    return DistributionImplementation::computeSequentialConditionalQuantile(q);
  std::vector<UnsignedInteger> order;
  try { order = getOrderFromMatrix(matrix_); }
  catch (const InvalidArgumentException &) { return DistributionImplementation::computeSequentialConditionalQuantile(q); }
  if (!isIdentityOrder(order))
    return DistributionImplementation::computeSequentialConditionalQuantile(q);
  return sequentialQuantilePrefix(q, getDimension(), copulaCollection_, exchangeable_, getDimension());
}

Point VineCopula::computeSequentialConditionalPDF(const Point & x) const
{
  if (x.getDimension() != getDimension())
    throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << getDimension() << ", got dimension=" << x.getDimension();
  if (matrix_.getNbRows() == 0)
    return DistributionImplementation::computeSequentialConditionalPDF(x);
  std::vector<UnsignedInteger> order;
  try { order = getOrderFromMatrix(matrix_); }
  catch (const InvalidArgumentException &) { return DistributionImplementation::computeSequentialConditionalPDF(x); }
  if (!isIdentityOrder(order))
    return DistributionImplementation::computeSequentialConditionalPDF(x);
  return sequentialPDFPrefix(x, getDimension(), copulaCollection_, exchangeable_, getDimension());
}

namespace
{

// Position of a variable in the vine order, or dimension if absent.
UnsignedInteger vinePosition(const std::vector<UnsignedInteger> & order, const UnsignedInteger variable)
{
  for (UnsignedInteger i = 0; i < order.size(); ++i)
    if (order[i] == variable) return i;
  return order.size();
}

// Whether ordering is a prefix of the vine order.
Bool isVinePrefix(const Indices & ordering, const std::vector<UnsignedInteger> & order)
{
  if (ordering.getSize() > order.size()) return false;
  for (UnsignedInteger i = 0; i < ordering.getSize(); ++i)
    if (ordering[i] != order[i]) return false;
  return true;
}

} // anonymous namespace

Point VineCopula::computeSequentialConditionalCDF(const Point & x, const Indices & ordering) const
{
  const UnsignedInteger dim = ordering.getSize();
  if (!ordering.check(getDimension()))
    throw InvalidArgumentException(HERE) << "The ordering must contain distinct values in [0, dim-1]";
  if (x.getDimension() != dim)
    throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << dim << ", got dimension=" << x.getDimension();
  if (matrix_.getNbRows() == 0)
    return DistributionImplementation::computeSequentialConditionalCDF(x, ordering);
  const UnsignedInteger d = getDimension();
  std::vector<UnsignedInteger> order;
  try { order = getOrderFromMatrix(matrix_); }
  catch (const InvalidArgumentException &) { return DistributionImplementation::computeSequentialConditionalCDF(x, ordering); }
  if (isVinePrefix(ordering, order))
    return sequentialCDFPrefix(x, dim, copulaCollection_, exchangeable_, d);
  if (dim == 2)
  {
    const UnsignedInteger pos0 = vinePosition(order, ordering[0]);
    const UnsignedInteger pos1 = vinePosition(order, ordering[1]);
    if (pos0 + 1 == pos1 || pos1 + 1 == pos0)
    {
      const UnsignedInteger edge = std::min(pos0, pos1);
      const UnsignedInteger idx = arcIndex(0, edge, d);
      const Distribution & pair = copulaCollection_[idx];
      Point result(2);
      result[0] = SpecFunc::Clip01(x[0]);
      result[1] = (pos0 < pos1)
          ? hfunc2(pair, x[1], x[0])
          : hfunc1(pair, x[1], x[0], exchangeableAt(copulaCollection_, exchangeable_, idx));
      return result;
    }
  }
  return DistributionImplementation::computeSequentialConditionalCDF(x, ordering);
}

Point VineCopula::computeSequentialConditionalQuantile(const Point & q, const Indices & ordering) const
{
  const UnsignedInteger dim = ordering.getSize();
  if (!ordering.check(getDimension()))
    throw InvalidArgumentException(HERE) << "The ordering must contain distinct values in [0, dim-1]";
  if (q.getDimension() != dim)
    throw InvalidArgumentException(HERE) << "Cannot compute sequential conditional quantile from an argument of dimension=" << q.getDimension() << ", expected " << dim;
  for (UnsignedInteger i = 0; i < dim; ++i)
    if (!((q[i] >= 0.0) && (q[i] <= 1.0)))
      throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level q[" << i << "]=" << q[i] << " outside of [0, 1]";
  if (matrix_.getNbRows() == 0)
    return DistributionImplementation::computeSequentialConditionalQuantile(q, ordering);
  const UnsignedInteger d = getDimension();
  std::vector<UnsignedInteger> order;
  try { order = getOrderFromMatrix(matrix_); }
  catch (const InvalidArgumentException &) { return DistributionImplementation::computeSequentialConditionalQuantile(q, ordering); }
  if (isVinePrefix(ordering, order))
    return sequentialQuantilePrefix(q, dim, copulaCollection_, exchangeable_, d);
  if (dim == 2)
  {
    const UnsignedInteger pos0 = vinePosition(order, ordering[0]);
    const UnsignedInteger pos1 = vinePosition(order, ordering[1]);
    if (pos0 + 1 == pos1 || pos1 + 1 == pos0)
    {
      const UnsignedInteger edge = std::min(pos0, pos1);
      const UnsignedInteger idx = arcIndex(0, edge, d);
      const Distribution & pair = copulaCollection_[idx];
      Point result(2);
      result[0] = q[0];
      result[1] = (pos0 < pos1)
          ? hfunc2_inv(pair, q[1], result[0])
          : hfunc1_inv(pair, q[1], result[0], exchangeableAt(copulaCollection_, exchangeable_, idx));
      return result;
    }
  }
  return DistributionImplementation::computeSequentialConditionalQuantile(q, ordering);
}

Point VineCopula::computeSequentialConditionalPDF(const Point & x, const Indices & ordering) const
{
  const UnsignedInteger dim = ordering.getSize();
  if (!ordering.check(getDimension()))
    throw InvalidArgumentException(HERE) << "The ordering must contain distinct values in [0, dim-1]";
  if (x.getDimension() != dim)
    throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << dim << ", got dimension=" << x.getDimension();
  if (matrix_.getNbRows() == 0)
    return DistributionImplementation::computeSequentialConditionalPDF(x, ordering);
  const UnsignedInteger d = getDimension();
  std::vector<UnsignedInteger> order;
  try { order = getOrderFromMatrix(matrix_); }
  catch (const InvalidArgumentException &) { return DistributionImplementation::computeSequentialConditionalPDF(x, ordering); }
  if (isVinePrefix(ordering, order))
    return sequentialPDFPrefix(x, dim, copulaCollection_, exchangeable_, d);
  if (dim == 2)
  {
    const UnsignedInteger pos0 = vinePosition(order, ordering[0]);
    const UnsignedInteger pos1 = vinePosition(order, ordering[1]);
    if (pos0 + 1 == pos1 || pos1 + 1 == pos0)
    {
      const UnsignedInteger edge = std::min(pos0, pos1);
      const Distribution & pair = copulaCollection_[arcIndex(0, edge, d)];
      Point result(2);
      result[0] = 1.0;
      result[1] = (pos0 < pos1)
          ? pair.computePDF(Point({x[0], x[1]}))
          : pair.computePDF(Point({x[1], x[0]}));
      return result;
    }
  }
  return DistributionImplementation::computeSequentialConditionalPDF(x, ordering);
}

Point VineCopula::getRealization() const
{
  if (matrix_.getNbRows() == 0)
    throw InvalidArgumentException(HERE) << "VineCopula::getRealization: no edges added";
  const UnsignedInteger d = getDimension();
  if (copulaCollection_.getSize() != d * (d - 1) / 2)
    throw InvalidArgumentException(HERE) << "VineCopula::getRealization: inconsistent pair-copula collection";
  std::vector<UnsignedInteger> order;
  try
  {
    order = getOrderFromMatrix(matrix_);
  }
  catch (const InvalidArgumentException &)
  {
    // General R-vine: sample by tree peeling propagation
    return sampleGeneralRvine(matrix_, copulaCollection_, exchangeable_);
  }

  // Generate independent uniforms
  Point w(d);
  for (UnsignedInteger i = 0; i < d; ++i)
    w[i] = RandomGenerator::Generate();

  // v[t][i] matrix (same structure as in computePDF)
  std::vector<std::vector<Scalar>> v(d);
  for (UnsignedInteger t = 0; t < d; ++t)
    v[t].resize(d - t);

  // x_0 = w[0]
  v[0][0] = w[0];

  for (UnsignedInteger i = 1; i < d; ++i)
  {
    // Inverse Rosenblatt cascade, from the highest tree downward
    Scalar val = w[i];
    std::vector<Scalar> rightPseudo(i);
    for (UnsignedInteger k = i; k > 0; --k)
    {
      const UnsignedInteger tree = k - 1;
      const UnsignedInteger idx = arcIndex(tree, i - tree - 1, d);
      val = hfunc2_inv(copulaCollection_[idx], val, v[tree][i - tree - 1]);
      rightPseudo[tree] = val;
    }
    v[0][i] = val;

    // Update pseudo-observations for this new variable
    for (UnsignedInteger k = 1; k <= i; ++k)
    {
      const UnsignedInteger idx = arcIndex(k - 1, i - k, d);
      v[k][i - k] = hfunc1(copulaCollection_[idx], v[k - 1][i - k], rightPseudo[k - 1],
                           idx < exchangeable_.size() ? exchangeable_[idx] : isExchangeable(copulaCollection_[idx]));
    }
  }

  Point result(d);
  for (UnsignedInteger i = 0; i < d; ++i)
    result[order[i]] = v[0][i];
  return result;
}

Sample VineCopula::getSample(const UnsignedInteger size) const
{
  Sample result(size, getDimension());
  for (UnsignedInteger i = 0; i < size; ++i)
    result[i] = getRealization();
  result.setName(getName());
  result.setDescription(getDescription());
  return result;
}

Point VineCopula::getParameter() const
{
  return {};
}

void VineCopula::setParameter(const Point & parameter)
{
  if (parameter.getSize() != 0)
    throw InvalidArgumentException(HERE) << "Error: expected 0 values, got " << parameter.getSize();
}

Description VineCopula::getParameterDescription() const
{
  return {};
}

Bool VineCopula::operator ==(const VineCopula & other) const
{
  if (this == &other) return true;
  return false;
}

Bool VineCopula::equals(const DistributionImplementation & other) const
{
  const VineCopula* p_other = dynamic_cast<const VineCopula*>(&other);
  return p_other && (*this == *p_other);
}

String VineCopula::__repr__() const
{
  OSS oss;
  oss << "class=" << VineCopula::GetClassName();
  return oss;
}

String VineCopula::__str__(const String & ) const
{
  OSS oss;
  oss << "VineCopula";
  return oss;
}

void VineCopula::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute("matrix_", matrix_);
  adv.saveAttribute("copulaCollection_", copulaCollection_);
  Indices flatArcBuffer;
  for (const Indices & arc : arcBuffer_)
  {
    flatArcBuffer.add(arc[0]);
    flatArcBuffer.add(arc[1]);
  }
  adv.saveAttribute("arcBuffer_", flatArcBuffer);
}

void VineCopula::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute("matrix_", matrix_);
  adv.loadAttribute("copulaCollection_", copulaCollection_);
  Indices flatArcBuffer;
  adv.loadAttribute("arcBuffer_", flatArcBuffer);
  arcBuffer_.clear();
  for (UnsignedInteger i = 0; i + 1 < flatArcBuffer.getSize(); i += 2)
  {
    Indices arc(2);
    arc[0] = flatArcBuffer[i];
    arc[1] = flatArcBuffer[i + 1];
    arcBuffer_.push_back(arc);
  }
  exchangeable_ = exchangeableFlags(copulaCollection_);
}


} /* namespace OTVINE */
