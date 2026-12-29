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
#include <openturns/PersistentObjectFactory.hxx>
#include <openturns/SpecFunc.hxx>
#include <openturns/RandomGenerator.hxx>
#include <openturns/SobolSequence.hxx>

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <vector>

using namespace OT;

namespace OTVINE
{

CLASSNAMEINIT(VineCopula);

static Factory<VineCopula> Factory_VineCopula;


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
}

VineCopula * VineCopula::clone() const
{
  return new VineCopula(*this);
}

void VineCopula::addArc(const Indices & indices, const Distribution & distribution)
{
  if (indices.getSize() != 2)
    throw InvalidArgumentException(HERE) << "VineCopula::addArc expected 2 indices, got " << indices.getSize();
  if (distribution.getDimension() != 2)
    throw InvalidArgumentException(HERE) << "VineCopula::addArc expected bivariate distribution, got dimension " << distribution.getDimension();
  if (!distribution.isCopula())
    throw InvalidArgumentException(HERE) << "VineCopula::addArc expected a copula";

  const UnsignedInteger d = getDimension();
  const UnsignedInteger expectedArcs = d * (d - 1) / 2;
  if (arcBuffer_.size() >= expectedArcs)
    throw InvalidArgumentException(HERE) << "VineCopula::addArc expected at most " << expectedArcs << " arcs";

  // Roll back if completing the vine fails (e.g. unsupported arc orientation)
  std::vector<Indices> savedArcBuffer = arcBuffer_;
  PersistentCollection<Distribution> savedCopulaCollection = copulaCollection_;
  Matrix savedMatrix = matrix_;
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
    throw;
  }
}

Matrix VineCopula::getMatrix() const
{
  return matrix_;
}

DistributionCollection VineCopula::getCopulaCollection() const
{
  return copulaCollection_;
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

// Compute F(v | u) for the "right side" pseudo-observation
// Uses the analytical conditional CDF P(Var_2 <= v | Var_1 = u)
Scalar hfunc2(const Distribution & copula, Scalar v, Scalar u)
{
  if (v <= 0.0) return 0.0;
  if (v >= 1.0) return 1.0;
  return copula.computeConditionalCDF(v, Point(1, u));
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
// P(Var_1 <= u | Var_2 = v).  OpenTURNS only provides the analytical
// conditional CDF of the second variable given the first, and there is
// no transposed-copula facility; for a copula with uniform marginals
// F(u | v) = dC(u, v)/dv, evaluated here by central difference.
Scalar hfunc1(const Distribution & copula, Scalar u, Scalar v)
{
  if (u <= 0.0) return 0.0;
  if (u >= 1.0) return 1.0;
  const Scalar h = 1e-6;
  const Scalar v0 = std::max(0.0, v - h);
  const Scalar v1 = std::min(1.0, v + h);
  const Scalar value = (copula.computeCDF(Point({u, v1})) - copula.computeCDF(Point({u, v0}))) / (v1 - v0);
  return SpecFunc::Clip01(value);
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

// Whether the copula is invariant under swapping its variables,
// probed numerically on the CDF and PDF.
Bool isExchangeable(const Distribution & copula)
{
  const Point samples[] = {{0.2, 0.7}, {0.35, 0.6}, {0.8, 0.3}};
  for (const Point & sample : samples)
  {
    const Point swapped({sample[1], sample[0]});
    if (std::abs(copula.computeCDF(sample) - copula.computeCDF(swapped)) > 1e-10)
      return false;
    if (std::abs(copula.computePDF(sample) - copula.computePDF(swapped)) > 1e-10)
      return false;
  }
  return true;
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
        << " arcs, got " << arcBuffer_.size();
  }
  // Extract D-vine order from tree 0 edges (first d-1 arcs)
  std::map<UnsignedInteger, std::set<UnsignedInteger>> adj;
  for (UnsignedInteger i = 0; i < d - 1; ++i)
  {
    const UnsignedInteger a = arcBuffer_[i][0];
    const UnsignedInteger b = arcBuffer_[i][1];
    adj[a].insert(b);
    adj[b].insert(a);
  }

  UnsignedInteger start = arcBuffer_[0][0];
  for (const auto & pair : adj)
  {
    if (pair.second.size() == 1)
    {
      start = pair.first;
      break;
    }
  }

  std::vector<UnsignedInteger> order0(d);
  order0[0] = start;
  for (UnsignedInteger i = 1; i < d; ++i)
  {
    for (UnsignedInteger neighbor : adj[order0[i - 1]])
    {
      if ((i == 1) || (neighbor != order0[i - 2]))
      {
        order0[i] = neighbor;
        break;
      }
    }
  }

  // Choose the traversal direction matching the first supplied arc
  if (d >= 2)
  {
    auto it = std::find(order0.begin(), order0.end(), arcBuffer_[0][0]);
    if (it != order0.end() && it != order0.begin() && *(it - 1) == arcBuffer_[0][1])
      std::reverse(order0.begin(), order0.end());
  }
  {
    std::vector<Bool> seen(d, false);
    for (UnsignedInteger variable : order0)
    {
      if (variable >= d || seen[variable])
        throw InvalidArgumentException(HERE) << "VineCopula::buildMatrix: first-tree arcs do not form a path";
      seen[variable] = true;
    }
  }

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
          if (backward && !isExchangeable(copulaCollection_[supplied]))
            throw InvalidArgumentException(HERE) << "VineCopula::buildMatrix: arc [" << arc[0] << ", " << arc[1]
                << "] is supplied in reverse orientation and its copula is not exchangeable";
          reordered[arcIndex(tree, p, d)] = copulaCollection_[supplied];
          found = true;
          break;
        }
        if (!found)
          throw InvalidArgumentException(HERE) << "VineCopula::buildMatrix: arc [" << arc[0] << ", " << arc[1]
              << "] does not belong to tree " << tree + 1 << " of the D-vine";
      }
    }
    copulaCollection_ = reordered;
  }

  matrix_ = buildDVineMatrix(order0);
}

Scalar VineCopula::computePDF(const Point & point) const
{
  if (matrix_.getNbRows() == 0)
    throw InvalidArgumentException(HERE) << "VineCopula::computePDF: no arcs added";
  const UnsignedInteger d = getDimension();
  if (point.getDimension() != d)
    throw InvalidArgumentException(HERE) << "VineCopula::computePDF expected point of dimension " << d << ", got " << point.getDimension();
  if (copulaCollection_.getSize() != d * (d - 1) / 2)
    throw InvalidArgumentException(HERE) << "VineCopula::computePDF: inconsistent pair-copula collection";
  const std::vector<UnsignedInteger> order = getOrderFromMatrix(matrix_);
  const UnsignedInteger nbTrees = d - 1;

  // Reorder the point along the D-vine path
  Point vinePoint(d);
  for (UnsignedInteger i = 0; i < d; ++i)
    vinePoint[i] = point[order[i]];

  // L[t][e] = F(u_e | u_{e+1}, ..., u_{e+t})  left pseudo-observations
  // R[t][e] = F(u_{e+t+1} | u_{e+1}, ..., u_{e+t})  right pseudo-observations
  std::vector<std::vector<Scalar>> L(nbTrees);
  std::vector<std::vector<Scalar>> R(nbTrees);
  for (UnsignedInteger t = 0; t < nbTrees; ++t)
  {
    L[t].resize(d - 1 - t);
    R[t].resize(d - 1 - t);
  }

  // Tree 0: original values (in vine order)
  for (UnsignedInteger e = 0; e < d - 1; ++e)
  {
    L[0][e] = vinePoint[e];
    R[0][e] = vinePoint[e + 1];
  }

  Scalar pdf = 1.0;

  // Density contribution for tree 0
  for (UnsignedInteger e = 0; e < d - 1; ++e)
    pdf *= copulaCollection_[e].computePDF(Point({L[0][e], R[0][e]}));

  // Higher trees
  for (UnsignedInteger t = 1; t < nbTrees; ++t)
  {
    const UnsignedInteger nbEdges = d - 1 - t;
    for (UnsignedInteger e = 0; e < nbEdges; ++e)
    {
      // Left pseudo: F(u_e | u_{e+1}, ..., u_{e+t})
      // Uses hfunc1 from copula C_{e, e+t} at tree t-1, edge e
      {
        const UnsignedInteger idx = arcIndex(t - 1, e, d);
        L[t][e] = hfunc1(copulaCollection_[idx], L[t - 1][e], R[t - 1][e]);
      }

      // Right pseudo: F(u_{e+t+1} | u_{e+1}, ..., u_{e+t})
      // Uses hfunc2 from copula C_{e+1, e+t+1} at tree t-1, edge e+1
      {
        const UnsignedInteger idx = arcIndex(t - 1, e + 1, d);
        R[t][e] = hfunc2(copulaCollection_[idx], R[t - 1][e + 1], L[t - 1][e + 1]);
      }

      // Density contribution for this edge
      const UnsignedInteger idx = arcIndex(t, e, d);
      pdf *= copulaCollection_[idx].computePDF(Point({L[t][e], R[t][e]}));
    }
  }

  return pdf;
}

Scalar VineCopula::computeCDF(const Point & point) const
{
  if (matrix_.getNbRows() == 0)
    throw InvalidArgumentException(HERE) << "VineCopula::computeCDF: no arcs added";
  getOrderFromMatrix(matrix_);
  return DistributionImplementation::computeCDF(point);
}

Point VineCopula::getRealization() const
{
  if (matrix_.getNbRows() == 0)
    throw InvalidArgumentException(HERE) << "VineCopula::getRealization: no arcs added";
  const UnsignedInteger d = getDimension();
  if (copulaCollection_.getSize() != d * (d - 1) / 2)
    throw InvalidArgumentException(HERE) << "VineCopula::getRealization: inconsistent pair-copula collection";
  const std::vector<UnsignedInteger> order = getOrderFromMatrix(matrix_);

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
    for (UnsignedInteger k = i; k > 0; --k)
    {
      const UnsignedInteger tree = k - 1;
      const UnsignedInteger idx = arcIndex(tree, i - tree - 1, d);
      val = hfunc2_inv(copulaCollection_[idx], val, v[tree][i - tree - 1]);
    }
    v[0][i] = val;

    // Update pseudo-observations for this new variable
    for (UnsignedInteger k = 1; k <= i; ++k)
    {
      const UnsignedInteger idx = arcIndex(k - 1, i - k, d);
      v[k][i - k] = hfunc1(copulaCollection_[idx], v[k - 1][i - k], v[k - 1][i - k + 1]);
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
}


} /* namespace OTVINE */
