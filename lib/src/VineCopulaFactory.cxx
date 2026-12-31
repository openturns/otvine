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
#include "otvine/VineCopulaFactory.hxx"

#include "otvine/Joe93Copula.hxx"
#include "otvine/RotatedCopula.hxx"
#include "otvine/VineCopula.hxx"

#include <openturns/PersistentObjectFactory.hxx>
#include <openturns/ClaytonCopula.hxx>
#include <openturns/GumbelCopula.hxx>
#include <openturns/IndependentCopula.hxx>
#include <openturns/NormalCopula.hxx>
#include <openturns/SpecFunc.hxx>
#include <openturns/StudentCopula.hxx>

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>

using namespace OT;

namespace OTVINE
{

CLASSNAMEINIT(VineCopulaFactory)

static Factory<VineCopulaFactory> Factory_VineCopulaFactory;


namespace
{

const Scalar PSEUDO_EPSILON = 1e-9;

Scalar clipPseudo(const Scalar x)
{
  return std::min(1.0 - PSEUDO_EPSILON, std::max(PSEUDO_EPSILON, x));
}

// Kendall's tau (tau-a) by inversion counting, O(n log n).
Scalar kendallTau(const std::vector<double> & x, const std::vector<double> & y)
{
  const UnsignedInteger n = x.size();
  if (n < 2) return 0.0;
  std::vector<UnsignedInteger> idx(n);
  std::iota(idx.begin(), idx.end(), 0);
  std::sort(idx.begin(), idx.end(), [&](const UnsignedInteger i, const UnsignedInteger j) {
    if (x[i] != x[j]) return x[i] < x[j];
    return y[i] < y[j];
  });
  std::vector<double> sortedY = y;
  std::sort(sortedY.begin(), sortedY.end());
  sortedY.erase(std::unique(sortedY.begin(), sortedY.end()), sortedY.end());
  const UnsignedInteger m = sortedY.size();
  std::vector<UnsignedInteger> bit(m + 1, 0);
  auto bitAdd = [&](UnsignedInteger i, const UnsignedInteger v) {
    for (++i; i <= m; i += i & (-static_cast<SignedInteger>(i))) bit[i] += v;
  };
  auto bitSum = [&](UnsignedInteger i) {
    UnsignedInteger s = 0;
    for (++i; i > 0; i -= i & (-static_cast<SignedInteger>(i))) s += bit[i];
    return s;
  };
  unsigned long long discordant = 0;
  for (UnsignedInteger pos = 0; pos < n; ++pos)
  {
    const UnsignedInteger rank = static_cast<UnsignedInteger>(
        std::lower_bound(sortedY.begin(), sortedY.end(), y[idx[pos]]) - sortedY.begin());
    const UnsignedInteger notGreater = bitSum(rank);
    discordant += pos - notGreater;
    bitAdd(rank, 1);
  }
  const long double total = static_cast<long double>(n) * static_cast<long double>(n - 1) / 2.0L;
  const long double tau = (total - 2.0L * static_cast<long double>(discordant)) / total;
  return static_cast<Scalar>(std::max(-1.0L, std::min(1.0L, tau)));
}

Scalar kendallPValue(const Scalar tau, const UnsignedInteger n)
{
  if (n < 2) return 1.0;
  const Scalar z = std::abs(tau) * std::sqrt(9.0 * static_cast<Scalar>(n) * static_cast<Scalar>(n - 1)
                                            / (2.0 * (2.0 * static_cast<Scalar>(n) + 5.0)));
  return SpecFunc::ErfC(z / std::sqrt(2.0));
}

double logLikelihood(const Distribution & copula, const std::vector<double> & u, const std::vector<double> & v)
{
  double logLik = 0.0;
  try
  {
    for (UnsignedInteger i = 0; i < u.size(); ++i)
    {
      const Scalar lp = copula.computeLogPDF(Point({u[i], v[i]}));
      if (!std::isfinite(lp)) return -1e300;
      logLik += lp;
    }
  }
  catch (...)
  {
    return -1e300;
  }
  return logLik;
}

Distribution applyRotation(const Distribution & base, const int rotation)
{
  if (rotation == 0) return base;
  return RotatedCopula(base, rotation);
}

struct PairFit
{
  Distribution base;
  Distribution copula;
  int rotation = 0;
  UnsignedInteger nParams = 0;
  double logLik = -1e300;
  double aic() const { return 2.0 * static_cast<double>(nParams) - 2.0 * logLik; }
};

PairFit makeFit(const Distribution & base, const int rotation, const UnsignedInteger nParams,
                const std::vector<double> & u, const std::vector<double> & v)
{
  PairFit fit;
  fit.base = base;
  fit.rotation = rotation;
  fit.nParams = nParams;
  fit.copula = applyRotation(base, rotation);
  fit.logLik = logLikelihood(fit.copula, u, v);
  return fit;
}

template <typename F>
double goldenMinimize(F && f, double a, double b, const double tol = 1e-4)
{
  const double gr = (std::sqrt(5.0) - 1.0) / 2.0;
  double c = b - gr * (b - a);
  double d = a + gr * (b - a);
  double fc = f(c);
  double fd = f(d);
  while (b - a > tol)
  {
    if (fc < fd)
    {
      b = d;
      d = c;
      fd = fc;
      c = b - gr * (b - a);
      fc = f(c);
    }
    else
    {
      a = c;
      c = d;
      fc = fd;
      d = a + gr * (b - a);
      fd = f(d);
    }
  }
  return 0.5 * (a + b);
}

// Rotation minimizing the negative log-likelihood at a fixed theta
// (skfolio's _select_rotation_itau).
int selectRotation(const Distribution & base, const std::vector<double> & u, const std::vector<double> & v,
                   const Bool allowRotations)
{
  int bestRotation = 0;
  double bestLogLik = -1e300;
  const int rotations[] = {0, 90, 180, 270};
  for (int rotation : rotations)
  {
    if (rotation != 0 && !allowRotations) continue;
    const double ll = logLikelihood(applyRotation(base, rotation), u, v);
    if (ll > bestLogLik)
    {
      bestLogLik = ll;
      bestRotation = rotation;
    }
  }
  return bestRotation;
}

// Kendall's tau of the Archimedean Joe copula (digamma formula, cf. skfolio).
Scalar joeTau(const Scalar theta)
{
  const double gamma = 0.5772156649015328606;
  double th = theta;
  if (std::abs(th - 2.0) < 1e-7) th += 1e-7;  // removable singularity at theta = 2
  return 1.0 + (2.0 / (2.0 - th)) * ((1.0 - gamma) - SpecFunc::DiGamma(2.0 / th + 1.0));
}

Scalar joeThetaFromTau(const Scalar tauAbs)
{
  const Scalar lo = 1.005;
  const Scalar hi = 20.0;
  const Scalar fa = joeTau(lo) - tauAbs;
  const Scalar fb = joeTau(hi) - tauAbs;
  if (fa * fb > 0) return std::abs(fa) < std::abs(fb) ? lo : hi;
  Scalar a = lo;
  Scalar b = hi;
  for (UnsignedInteger it = 0; it < 100; ++it)
  {
    const Scalar mid = 0.5 * (a + b);
    if ((joeTau(a) - tauAbs) * (joeTau(mid) - tauAbs) <= 0) b = mid;
    else a = mid;
  }
  return 0.5 * (a + b);
}

// Bivariate pair-copula selection following skfolio's
// select_bivariate_copula: independence test, then itau fits of the
// candidates with rotation selection, lowest AIC wins.
PairFit selectBivariate(const std::vector<double> & uIn, const std::vector<double> & vIn,
                        const Bool allowRotations)
{
  const UnsignedInteger n = uIn.size();
  const Scalar tau = kendallTau(uIn, vIn);
  if (n < 2 || kendallPValue(tau, n) >= 0.05)
  {
    PairFit fit;
    fit.base = IndependentCopula(2);
    fit.copula = fit.base;
    fit.rotation = 0;
    fit.nParams = 0;
    fit.logLik = 0.0;
    return fit;
  }
  std::vector<double> u = uIn;
  std::vector<double> v = vIn;
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    u[i] = clipPseudo(u[i]);
    v[i] = clipPseudo(v[i]);
  }
  const Scalar absTau = std::min(std::abs(tau), Scalar(0.9999));
  std::vector<PairFit> candidates;

  // Gaussian (itau)
  {
    CorrelationMatrix R(2);
    R(1, 0) = std::max(-0.999, std::min(0.999, std::sin(std::acos(-1.0) * tau / 2.0)));
    candidates.push_back(makeFit(NormalCopula(R), 0, 1, u, v));
  }
  // Student t (itau rho, bounded MLE for nu)
  {
    CorrelationMatrix R(2);
    R(1, 0) = std::max(-0.999, std::min(0.999, std::sin(std::acos(-1.0) * tau / 2.0)));
    auto negLogLikNu = [&](const double nu) {
      try
      {
        return -logLikelihood(StudentCopula(std::max(2.0001, nu), R), u, v);
      }
      catch (...)
      {
        return 1e300;
      }
    };
    const double nu = goldenMinimize(negLogLikNu, 2.0, 50.0);
    candidates.push_back(makeFit(StudentCopula(nu, R), 0, 2, u, v));
  }
  // Clayton (itau theta, rotation by likelihood)
  {
    const Scalar theta = std::max(1e-4, std::min(50.0, 2.0 * absTau / (1.0 - absTau)));
    const Distribution base = ClaytonCopula(theta);
    candidates.push_back(makeFit(base, selectRotation(base, u, v, allowRotations), 1, u, v));
  }
  // Gumbel (itau theta, rotation by likelihood)
  {
    const Scalar theta = std::max(1.0001, std::min(80.0, 1.0 / (1.0 - absTau)));
    const Distribution base = GumbelCopula(theta);
    candidates.push_back(makeFit(base, selectRotation(base, u, v, allowRotations), 1, u, v));
  }
  // Joe93 (itau theta by digamma inversion, rotation by likelihood)
  {
    const Scalar theta = joeThetaFromTau(absTau);
    const Distribution base = Joe93Copula(theta);
    candidates.push_back(makeFit(base, selectRotation(base, u, v, allowRotations), 1, u, v));
  }

  PairFit best = candidates[0];
  for (UnsignedInteger i = 1; i < candidates.size(); ++i)
    if (candidates[i].aic() < best.aic()) best = candidates[i];
  return best;
}

// dC/du and dC/dv by central difference (for rotated copulas, whose
// analytical conditional methods are not used here).
Scalar cdfDeriv1(const Distribution & copula, const Scalar u, const Scalar v)
{
  const Scalar h = 1e-6;
  const Scalar u0 = std::max(0.0, u - h);
  const Scalar u1 = std::min(1.0, u + h);
  return SpecFunc::Clip01((copula.computeCDF(Point({u1, v})) - copula.computeCDF(Point({u0, v}))) / (u1 - u0));
}

Scalar cdfDeriv2(const Distribution & copula, const Scalar u, const Scalar v)
{
  const Scalar h = 1e-6;
  const Scalar v0 = std::max(0.0, v - h);
  const Scalar v1 = std::min(1.0, v + h);
  return SpecFunc::Clip01((copula.computeCDF(Point({u, v1})) - copula.computeCDF(Point({u, v0}))) / (v1 - v0));
}

struct EdgeFit
{
  std::vector<UnsignedInteger> conditioned;
  std::vector<UnsignedInteger> conditioning;
  Distribution base;
  Distribution copula;
  int rotation = 0;
  std::vector<double> u;
  std::vector<double> v;
  std::vector<double> condUgivenV;
  std::vector<double> condVgivenU;
  UnsignedInteger end1 = 0;
  UnsignedInteger end2 = 0;
};

struct DSU
{
  std::vector<UnsignedInteger> parent;
  explicit DSU(const UnsignedInteger n) : parent(n) { std::iota(parent.begin(), parent.end(), 0); }
  UnsignedInteger find(UnsignedInteger x) { return parent[x] == x ? x : parent[x] = find(parent[x]); }
  Bool unite(UnsignedInteger a, UnsignedInteger b)
  {
    a = find(a);
    b = find(b);
    if (a == b) return false;
    parent[a] = b;
    return true;
  }
};

std::vector<UnsignedInteger> allVars(const EdgeFit & edge)
{
  std::vector<UnsignedInteger> vars = edge.conditioned;
  vars.insert(vars.end(), edge.conditioning.begin(), edge.conditioning.end());
  std::sort(vars.begin(), vars.end());
  vars.erase(std::unique(vars.begin(), vars.end()), vars.end());
  return vars;
}

void computeChildPseudos(EdgeFit & edge)
{
  const UnsignedInteger n = edge.u.size();
  edge.condUgivenV.resize(n);
  edge.condVgivenU.resize(n);
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    const Scalar u = edge.u[i];
    const Scalar v = edge.v[i];
    if (edge.rotation == 0)
    {
      // Candidate bases are exchangeable: analytical conditionals both ways
      edge.condVgivenU[i] = clipPseudo(edge.base.computeConditionalCDF(v, Point({u})));
      edge.condUgivenV[i] = clipPseudo(edge.base.computeConditionalCDF(u, Point({v})));
    }
    else
    {
      edge.condVgivenU[i] = clipPseudo(cdfDeriv1(edge.copula, u, v));
      edge.condUgivenV[i] = clipPseudo(cdfDeriv2(edge.copula, u, v));
    }
  }
}


} // anonymous namespace


/* Default constructor */
VineCopulaFactory::VineCopulaFactory()
  : DistributionFactoryImplementation()
{
  // Nothing to do
}

/* Virtual constructor method */
VineCopulaFactory * VineCopulaFactory::clone() const
{
  return new VineCopulaFactory(*this);
}

/* Dissmann sequential fitting following skfolio's VineCopula:
 * tree-by-tree maximum spanning tree on |Kendall's tau| of the
 * pseudo-observations, pair-copula selection by AIC among itau fits. */
VineCopula VineCopulaFactory::buildAsVineCopula(const Sample & sample) const
{
  const UnsignedInteger dimension = sample.getDimension();
  const UnsignedInteger size = sample.getSize();
  if (dimension == 0)
    throw InvalidArgumentException(HERE) << "VineCopulaFactory::build expected a sample of dimension >= 1";
  const Description varNames = sample.getDescription();
  Bool hasVarNames = varNames.getSize() == dimension;
  for (UnsignedInteger i = 0; hasVarNames && i < dimension; ++i)
    for (UnsignedInteger j = i + 1; j < dimension; ++j)
      if (varNames[i] == varNames[j]) hasVarNames = false;
  auto finish = [&](VineCopula result) {
    if (hasVarNames) result.setDescription(varNames);
    return result;
  };

  // Pseudo-observations: use the sample as-is when it already lies in
  // [0, 1]^d (copula sample); otherwise rank-transform each column.
  Bool inUnitCube = true;
  for (UnsignedInteger i = 0; i < size && inUnitCube; ++i)
    for (UnsignedInteger j = 0; j < dimension; ++j)
      if (!(sample(i, j) >= 0.0 && sample(i, j) <= 1.0)) inUnitCube = false;
  std::vector<std::vector<double>> rootPseudos(dimension, std::vector<double>(size));
  if (inUnitCube)
  {
    for (UnsignedInteger j = 0; j < dimension; ++j)
      for (UnsignedInteger i = 0; i < size; ++i)
        rootPseudos[j][i] = clipPseudo(sample(i, j));
  }
  else
  {
    std::vector<UnsignedInteger> idx(size);
    std::iota(idx.begin(), idx.end(), 0);
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      std::stable_sort(idx.begin(), idx.end(), [&](const UnsignedInteger a, const UnsignedInteger b) {
        return sample(a, j) < sample(b, j);
      });
      for (UnsignedInteger pos = 0; pos < size; ++pos)
        rootPseudos[j][idx[pos]] = clipPseudo(static_cast<Scalar>(pos + 1) / (static_cast<Scalar>(size) + 1.0));
    }
  }

  const Description varNamesOrDefault = hasVarNames ? varNames : Description::BuildDefault(dimension, "X");

  if (dimension == 1)
  {
    VineCopula result(1);
    return finish(result);
  }

  std::vector<std::vector<EdgeFit>> levels;
  std::vector<EdgeFit> prevEdges;
  for (UnsignedInteger level = 0; level + 1 < dimension; ++level)
  {
    const UnsignedInteger nnodes = (level == 0) ? dimension : static_cast<UnsignedInteger>(prevEdges.size());
    struct Candidate
    {
      UnsignedInteger i;
      UnsignedInteger j;
      double weight;
      std::vector<double> u;
      std::vector<double> v;
      UnsignedInteger shared = 0;
    };
    std::vector<Candidate> candidates;
    for (UnsignedInteger i = 0; i < nnodes; ++i)
    {
      for (UnsignedInteger j = i + 1; j < nnodes; ++j)
      {
        Candidate cand;
        cand.i = i;
        cand.j = j;
        if (level == 0)
        {
          cand.u = rootPseudos[i];
          cand.v = rootPseudos[j];
        }
        else
        {
          const EdgeFit & e1 = prevEdges[i];
          const EdgeFit & e2 = prevEdges[j];
          const Bool share1 = (e1.end1 == e2.end1 || e1.end1 == e2.end2);
          const Bool share2 = (e1.end2 == e2.end1 || e1.end2 == e2.end2);
          if (share1 == share2) continue;  // proximity condition: exactly one shared node
          cand.shared = share1 ? e1.end1 : e1.end2;
          cand.u = share1 ? e1.condVgivenU : e1.condUgivenV;
          cand.v = (cand.shared == e2.end1) ? e2.condVgivenU : e2.condUgivenV;
        }
        cand.weight = std::abs(kendallTau(cand.u, cand.v));
        candidates.push_back(std::move(cand));
      }
    }
    std::sort(candidates.begin(), candidates.end(), [](const Candidate & a, const Candidate & b) {
      if (a.weight != b.weight) return a.weight > b.weight;
      if (a.i != b.i) return a.i < b.i;
      return a.j < b.j;
    });
    DSU dsu(nnodes);
    std::vector<Candidate> selected;
    for (Candidate & cand : candidates)
    {
      if (dsu.unite(cand.i, cand.j)) selected.push_back(std::move(cand));
      if (selected.size() == nnodes - 1) break;
    }
    std::sort(selected.begin(), selected.end(), [](const Candidate & a, const Candidate & b) {
      if (a.i != b.i) return a.i < b.i;
      return a.j < b.j;
    });

    std::vector<EdgeFit> levelEdges;
    for (const Candidate & cand : selected)
    {
      EdgeFit edge;
      edge.end1 = cand.i;
      edge.end2 = cand.j;
      edge.u = cand.u;
      edge.v = cand.v;
      if (level == 0)
      {
        edge.conditioned = {cand.i, cand.j};
      }
      else
      {
        const EdgeFit & e1 = prevEdges[cand.i];
        const EdgeFit & e2 = prevEdges[cand.j];
        const std::vector<UnsignedInteger> all1 = allVars(e1);
        const std::vector<UnsignedInteger> all2 = allVars(e2);
        for (UnsignedInteger var : all1)
          if (std::find(all2.begin(), all2.end(), var) == all2.end())
            edge.conditioned.push_back(var);
        for (UnsignedInteger var : all2)
          if (std::find(all1.begin(), all1.end(), var) == all1.end())
            edge.conditioned.push_back(var);
        for (UnsignedInteger var : all1)
          if (std::find(all2.begin(), all2.end(), var) != all2.end())
            edge.conditioning.push_back(var);
        std::sort(edge.conditioning.begin(), edge.conditioning.end());
        if (edge.conditioned.size() != 2)
          throw InvalidArgumentException(HERE) << "VineCopulaFactory: invalid vine structure";
      }
      const PairFit fit = selectBivariate(cand.u, cand.v, allowRotations_);
      edge.base = fit.base;
      edge.copula = fit.copula;
      edge.rotation = fit.rotation;
      if (level + 2 < dimension)
        computeChildPseudos(edge);
      levelEdges.push_back(std::move(edge));
    }
    levels.push_back(levelEdges);
    prevEdges = std::move(levelEdges);
  }

  VineEdgeCollection graphEdges;
  for (const std::vector<EdgeFit> & levelEdges : levels)
  {
    for (const EdgeFit & edge : levelEdges)
    {
      VineEdge graphEdge;
      graphEdge.first = varNamesOrDefault[edge.conditioned[0]];
      graphEdge.second = varNamesOrDefault[edge.conditioned[1]];
      for (UnsignedInteger var : edge.conditioning)
        graphEdge.conditioning.add(varNamesOrDefault[var]);
      graphEdge.copula = edge.copula;
      graphEdges.add(graphEdge);
    }
  }
  return VineCopula(varNamesOrDefault, graphEdges);
}

VineCopula VineCopulaFactory::buildDVine(const Sample & sample) const
{
  const UnsignedInteger dimension = sample.getDimension();
  const UnsignedInteger size = sample.getSize();
  if (dimension == 0)
    throw InvalidArgumentException(HERE) << "VineCopulaFactory::build expected a sample of dimension >= 1";
  const Description varNames = sample.getDescription();
  Bool hasVarNames = varNames.getSize() == dimension;
  for (UnsignedInteger i = 0; hasVarNames && i < dimension; ++i)
    for (UnsignedInteger j = i + 1; j < dimension; ++j)
      if (varNames[i] == varNames[j]) hasVarNames = false;
  auto finish = [&](VineCopula result) {
    if (hasVarNames) result.setDescription(varNames);
    return result;
  };

  // Pseudo-observations: use the sample as-is when it already lies in
  // [0, 1]^d (copula sample); otherwise rank-transform each column.
  Bool inUnitCube = true;
  for (UnsignedInteger i = 0; i < size && inUnitCube; ++i)
    for (UnsignedInteger j = 0; j < dimension; ++j)
      if (!(sample(i, j) >= 0.0 && sample(i, j) <= 1.0)) inUnitCube = false;
  std::vector<std::vector<double>> rootPseudos(dimension, std::vector<double>(size));
  if (inUnitCube)
  {
    for (UnsignedInteger j = 0; j < dimension; ++j)
      for (UnsignedInteger i = 0; i < size; ++i)
        rootPseudos[j][i] = clipPseudo(sample(i, j));
  }
  else
  {
    std::vector<UnsignedInteger> idx(size);
    std::iota(idx.begin(), idx.end(), 0);
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      std::stable_sort(idx.begin(), idx.end(), [&](const UnsignedInteger a, const UnsignedInteger b) {
        return sample(a, j) < sample(b, j);
      });
      for (UnsignedInteger pos = 0; pos < size; ++pos)
        rootPseudos[j][idx[pos]] = clipPseudo(static_cast<Scalar>(pos + 1) / (static_cast<Scalar>(size) + 1.0));
    }
  }

  const Description varNamesOrDefault = hasVarNames ? varNames : Description::BuildDefault(dimension, "X");

  if (dimension == 1)
  {
    VineCopula result(1);
    return finish(result);
  }

  // D-vine order: greedy maximum spanning path on |Kendall's tau| of
  // the root pseudo-observations, starting from the strongest pair.
  std::vector<std::vector<double>> tauMatrix(dimension, std::vector<double>(dimension, 0.0));
  for (UnsignedInteger i = 0; i < dimension; ++i)
    for (UnsignedInteger j = i + 1; j < dimension; ++j)
      tauMatrix[i][j] = tauMatrix[j][i] = std::abs(kendallTau(rootPseudos[i], rootPseudos[j]));
  std::vector<UnsignedInteger> order;
  {
    UnsignedInteger bestI = 0;
    UnsignedInteger bestJ = 1;
    for (UnsignedInteger i = 0; i < dimension; ++i)
      for (UnsignedInteger j = i + 1; j < dimension; ++j)
        if (tauMatrix[i][j] > tauMatrix[bestI][bestJ])
        {
          bestI = i;
          bestJ = j;
        }
    order = {bestI, bestJ};
    std::vector<Bool> used(dimension, false);
    used[bestI] = true;
    used[bestJ] = true;
    while (order.size() < dimension)
    {
      Bool prepend = true;
      UnsignedInteger bestVar = 0;
      double bestWeight = -1.0;
      for (UnsignedInteger v = 0; v < dimension; ++v)
      {
        if (used[v]) continue;
        const double wFront = tauMatrix[order.front()][v];
        if (wFront > bestWeight)
        {
          bestWeight = wFront;
          bestVar = v;
          prepend = true;
        }
        const double wBack = tauMatrix[order.back()][v];
        if (wBack > bestWeight)
        {
          bestWeight = wBack;
          bestVar = v;
          prepend = false;
        }
      }
      if (prepend) order.insert(order.begin(), bestVar);
      else order.push_back(bestVar);
      used[bestVar] = true;
    }
  }

  // Sequential D-vine fitting: forced edges along the path, pseudo-
  // observations propagated with the fitted pair-copulas' h-functions.
  VineEdgeCollection graphEdges;
  std::vector<EdgeFit> prevEdges;
  for (UnsignedInteger level = 0; level + 1 < dimension; ++level)
  {
    std::vector<EdgeFit> levelEdges;
    for (UnsignedInteger e = 0; e + 1 + level < dimension; ++e)
    {
      EdgeFit edge;
      edge.conditioned = {order[e], order[e + level + 1]};
      for (UnsignedInteger k = e + 1; k < e + level + 1; ++k)
        edge.conditioning.push_back(order[k]);
      edge.end1 = e;
      edge.end2 = e + 1;
      if (level == 0)
      {
        edge.u = rootPseudos[order[e]];
        edge.v = rootPseudos[order[e + 1]];
      }
      else
      {
        edge.u = prevEdges[e].condUgivenV;
        edge.v = prevEdges[e + 1].condVgivenU;
      }
      const PairFit fit = selectBivariate(edge.u, edge.v, allowRotations_);
      edge.base = fit.base;
      edge.copula = fit.copula;
      edge.rotation = fit.rotation;
      if (level + 2 < dimension)
        computeChildPseudos(edge);
      VineEdge graphEdge;
      graphEdge.first = varNamesOrDefault[edge.conditioned[0]];
      graphEdge.second = varNamesOrDefault[edge.conditioned[1]];
      for (UnsignedInteger var : edge.conditioning)
        graphEdge.conditioning.add(varNamesOrDefault[var]);
      graphEdge.copula = edge.copula;
      graphEdges.add(graphEdge);
      levelEdges.push_back(std::move(edge));
    }
    prevEdges = std::move(levelEdges);
  }
  return VineCopula(varNamesOrDefault, graphEdges);
}

Distribution VineCopulaFactory::build(const Sample & sample) const
{
  return buildAsVineCopula(sample).clone();
}

VineCopula VineCopulaFactory::buildAsVineCopula() const
{
  return VineCopula();
}


/* String converter */
String VineCopulaFactory::__repr__() const
{
  OSS oss;
  oss << "class=" << VineCopulaFactory::GetClassName();
  return oss;
}

/* Method save() stores the object through the StorageManager */
void VineCopulaFactory::save(Advocate & adv) const
{
  DistributionFactoryImplementation::save(adv);
  adv.saveAttribute("allowRotations_", allowRotations_);
}

/* Method load() reloads the object from the StorageManager */
void VineCopulaFactory::load(Advocate & adv)
{
  DistributionFactoryImplementation::load(adv);
  adv.loadAttribute("allowRotations_", allowRotations_);
}

void VineCopulaFactory::setAllowRotations(const OT::Bool allowRotations)
{
  allowRotations_ = allowRotations;
}

} /* namespace OTVINE */

