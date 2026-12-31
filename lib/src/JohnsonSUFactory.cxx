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
#include "otvine/JohnsonSUFactory.hxx"

#include <openturns/DistributionFactoryResult.hxx>
#include <openturns/MaximumLikelihoodFactory.hxx>
#include <openturns/PersistentObjectFactory.hxx>
#include <openturns/SpecFunc.hxx>

#include <cmath>

using namespace OT;

namespace OTVINE
{

CLASSNAMEINIT(JohnsonSUFactory)

static Factory<JohnsonSUFactory> Factory_JohnsonSUFactory;


/* Default constructor */
JohnsonSUFactory::JohnsonSUFactory()
  : DistributionFactoryImplementation()
{
  // Nothing to do
}

/* Virtual constructor */
JohnsonSUFactory * JohnsonSUFactory::clone() const
{
  return new JohnsonSUFactory(*this);
}

/* Here is the interface that all derived class must implement */

Distribution JohnsonSUFactory::build(const Sample & sample) const
{
  return buildAsJohnsonSU(sample).clone();
}

Distribution JohnsonSUFactory::build(const Point & parameters) const
{
  return buildAsJohnsonSU(parameters).clone();
}

Distribution JohnsonSUFactory::build() const
{
  return buildAsJohnsonSU().clone();
}

DistributionFactoryResult JohnsonSUFactory::buildEstimator(const Sample & sample) const
{
  const JohnsonSU distribution(buildAsJohnsonSU(sample));
  const Distribution parameterDistribution(MaximumLikelihoodFactory::BuildGaussianEstimator(distribution, sample));
  return DistributionFactoryResult(distribution, parameterDistribution);
}

namespace
{

void checkSample(const Sample & sample)
{
  const UnsignedInteger size = sample.getSize();
  if (size < 2)
    throw InvalidArgumentException(HERE) << "Error: cannot build a JohnsonSU distribution from a sample of size < 2";
  if (sample.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "Error: can build a JohnsonSU distribution only from a sample of dimension 1, here dimension=" << sample.getDimension();
  for (UnsignedInteger i = 0; i < size; ++i)
    if (!std::isfinite(sample(i, 0)))
      throw InvalidArgumentException(HERE) << "Error: cannot build a JohnsonSU distribution if data contains NaN or Inf";
  const Scalar stddev = sample.computeStandardDeviation()[0];
  if (!std::isfinite(stddev) || stddev == 0.0)
    throw InvalidArgumentException(HERE) << "Error: cannot estimate a JohnsonSU distribution from a constant sample";
}

// Moments of Y = sinh(Z - a) (JohnsonSU with b = 1), Z ~ N(0, 1):
// E[sinh(k(Z-a))] = -sinh(k a) exp(k^2 / 2),
// E[cosh(k(Z-a))] = cosh(k a) exp(k^2 / 2).
// Returns {mean, skewness} of Y.
Point johnsonMomentsB1(const Scalar a)
{
  const Scalar eHalf = std::exp(0.5);
  const Scalar meanY = -std::sinh(a) * eHalf;
  const Scalar secondMoment = 0.5 * (std::cosh(2.0 * a) * std::exp(2.0) - 1.0);
  const Scalar thirdMoment = 0.25 * (-std::sinh(3.0 * a) * std::exp(4.5)
                                     + 3.0 * std::sinh(a) * eHalf);
  const Scalar variance = secondMoment - meanY * meanY;
  const Scalar thirdCentral = thirdMoment - 3.0 * meanY * secondMoment
                              + 2.0 * meanY * meanY * meanY;
  const Scalar skewness = thirdCentral / std::pow(variance, 1.5);
  return {meanY, skewness};
}

} // namespace

JohnsonSU JohnsonSUFactory::buildMethodOfMoments(const Sample & sample) const
{
  checkSample(sample);
  const Scalar mean = sample.computeMean()[0];
  const Scalar stddev = sample.computeStandardDeviation()[0];
  const Scalar skewness = sample.computeSkewness()[0];

  // Solve skewness(a) = sample skewness for a (decreasing in a) at b = 1
  // by bisection, clamped to [-5, 5]; then match mean and variance.
  Scalar aLow = -5.0;
  Scalar aHigh = 5.0;
  Scalar a = 0.0;
  if (skewness >= johnsonMomentsB1(aLow)[1])
  {
    a = aLow;
  }
  else if (skewness <= johnsonMomentsB1(aHigh)[1])
  {
    a = aHigh;
  }
  else
  {
    for (UnsignedInteger iteration = 0; iteration < 100; ++iteration)
    {
      a = 0.5 * (aLow + aHigh);
      if (johnsonMomentsB1(a)[1] > skewness) aLow = a;
      else aHigh = a;
    }
    a = 0.5 * (aLow + aHigh);
  }
  const Point moments = johnsonMomentsB1(a);
  const Scalar meanY = moments[0];
  const Scalar varianceY = 0.5 * (std::cosh(2.0 * a) * std::exp(2.0) - 1.0)
                           - meanY * meanY;
  const Scalar scale = stddev / std::sqrt(varianceY);
  const Scalar loc = mean - scale * meanY;
  JohnsonSU result(a, 1.0, loc, scale);
  result.setDescription(sample.getDescription());
  return result;
}

JohnsonSU JohnsonSUFactory::buildMethodOfLikelihoodMaximization(const Sample & sample) const
{
  // Initialize the maximum likelihood factory by a crude method of
  // moments result (same pattern as ParetoFactory / WeibullMinFactory)
  MaximumLikelihoodFactory factory(buildMethodOfMoments(sample));
  factory.setKnownParameter(knownParameterIndices_, knownParameterValues_);
  const Point lowerBound = {-SpecFunc::Infinity, SpecFunc::ScalarEpsilon,
                            -SpecFunc::Infinity, SpecFunc::ScalarEpsilon};
  const Point upperBound(4, SpecFunc::Infinity);
  const Interval::BoolCollection finiteLowerBound = {false, true, false, true};
  const Interval::BoolCollection finiteUpperBound(4, false);
  factory.setOptimizationBounds(Interval(lowerBound, upperBound,
                                         finiteLowerBound, finiteUpperBound));
  return buildAsJohnsonSU(factory.build(sample).getParameter());
}

JohnsonSU JohnsonSUFactory::buildAsJohnsonSU(const Sample & sample) const
{
  return buildMethodOfLikelihoodMaximization(sample);
}

JohnsonSU JohnsonSUFactory::buildAsJohnsonSU(const Point & parameters) const
{
  try
  {
    JohnsonSU distribution;
    distribution.setParameter(parameters);
    return distribution;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a JohnsonSU distribution from the given parameters";
  }
}

JohnsonSU JohnsonSUFactory::buildAsJohnsonSU() const
{
  return JohnsonSU();
}

/* String converter */
String JohnsonSUFactory::__repr__() const
{
  OSS oss;
  oss << "class=" << JohnsonSUFactory::GetClassName();
  return oss;
}

/* Method save() stores the object through the StorageManager */
void JohnsonSUFactory::save(Advocate & adv) const
{
  DistributionFactoryImplementation::save(adv);
}

/* Method load() reloads the object from the StorageManager */
void JohnsonSUFactory::load(Advocate & adv)
{
  DistributionFactoryImplementation::load(adv);
}

} /* namespace OTVINE */
