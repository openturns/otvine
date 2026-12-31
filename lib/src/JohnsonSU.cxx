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
#include "otvine/JohnsonSU.hxx"
#include <openturns/PersistentObjectFactory.hxx>
#include <openturns/RandomGenerator.hxx>
#include <openturns/SpecFunc.hxx>

#include <cmath>
#include <limits>

using namespace OT;

namespace OTVINE
{

CLASSNAMEINIT(JohnsonSU);

static Factory<JohnsonSU> Factory_JohnsonSU;


/* Default constructor */
JohnsonSU::JohnsonSU()
  : DistributionImplementation()
{
  setName("JohnsonSU");
  computeRange();
}

/* Parameters constructor */
JohnsonSU::JohnsonSU(const Scalar a, const Scalar b, const Scalar loc, const Scalar scale)
  : DistributionImplementation()
{
  setName("JohnsonSU");
  setA(a);
  setB(b);
  setLoc(loc);
  setScale(scale);
  computeRange();
}

/* Comparison operator */
Bool JohnsonSU::operator ==(const JohnsonSU & other) const
{
  if (this == &other) return true;
  return a_ == other.a_ && b_ == other.b_ && loc_ == other.loc_ && scale_ == other.scale_;
}

Bool JohnsonSU::equals(const DistributionImplementation & other) const
{
  const JohnsonSU * p_other = dynamic_cast<const JohnsonSU *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String JohnsonSU::__repr__() const
{
  OSS oss(true);
  oss << "class=" << JohnsonSU::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " a=" << a_ << " b=" << b_ << " loc=" << loc_ << " scale=" << scale_;
  return oss;
}

String JohnsonSU::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(a = " << a_ << ", b = " << b_ << ", loc = " << loc_ << ", scale = " << scale_ << ")";
  return oss;
}

/* Virtual constructor */
JohnsonSU * JohnsonSU::clone() const { return new JohnsonSU(*this); }

/* Get one realization of the distribution */
Point JohnsonSU::getRealization() const
{
  return Point(1, computeScalarQuantile(RandomGenerator::Generate()));
}

/* Get the PDF of the distribution */
Scalar JohnsonSU::computeLogPDF(const Point & point) const
{
  if (point.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();
  const Scalar y = (point[0] - loc_) / scale_;
  const Scalar z = a_ + b_ * std::asinh(y);
  return std::log(b_) - std::log(scale_) - 0.5 * std::log(1.0 + y * y) - 0.5 * z * z
      - 0.5 * std::log(2.0 * std::acos(-1.0));
}

Scalar JohnsonSU::computePDF(const Point & point) const
{
  return std::exp(computeLogPDF(point));
}

/* Get the gradient of the log PDF */
Point JohnsonSU::computeLogPDFGradient(const Point & point) const
{
  if (point.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();
  const Scalar y = (point[0] - loc_) / scale_;
  const Scalar w = std::asinh(y);
  const Scalar z = a_ + b_ * w;
  const Scalar sqrt1py2 = std::sqrt(1.0 + y * y);
  Point gradient(4);
  gradient[0] = -z;
  gradient[1] = 1.0 / b_ - z * w;
  gradient[2] = (y / (1.0 + y * y) + z * b_ / sqrt1py2) / scale_;
  gradient[3] = (-1.0 / (1.0 + y * y) + y * z * b_ / sqrt1py2) / scale_;
  return gradient;
}

/* Get the gradient of the PDF */
Point JohnsonSU::computePDFGradient(const Point & point) const
{
  return computePDF(point) * computeLogPDFGradient(point);
}

/* Get the CDF of the distribution */
Scalar JohnsonSU::computeCDF(const Point & point) const
{
  if (point.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();
  const Scalar y = (point[0] - loc_) / scale_;
  return 0.5 * SpecFunc::ErfC(-(a_ + b_ * std::asinh(y)) / std::sqrt(2.0));
}

/* Get the quantile of the distribution */
Scalar JohnsonSU::computeScalarQuantile(const Scalar prob, const Bool tail) const
{
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "Error: cannot compute a quantile for a probability level outside "
                                           "of [0, 1]";
  const Scalar q = tail ? 1.0 - prob : prob;
  if (q == 0.0) return -std::numeric_limits<Scalar>::infinity();
  if (q == 1.0) return std::numeric_limits<Scalar>::infinity();
  const Scalar z = std::sqrt(2.0) * SpecFunc::ErfInverse(2.0 * q - 1.0);
  return loc_ + scale_ * std::sinh((z - a_) / b_);
}

/* Compute the entropy of the distribution */
Scalar JohnsonSU::computeEntropy() const
{
  // With Z ~ N(0, 1) and X = loc + scale*sinh((Z-a)/b):
  // h(X) = -log(b) + log(scale) + E[log cosh((Z-a)/b)] + 0.5 + 0.5*log(2*pi)
  const double pi = std::acos(-1.0);
  auto logCosh = [](double t) {
    const double at = std::abs(t);
    return at + std::log1p(std::exp(-2.0 * at)) - std::log(2.0);
  };
  auto integrand = [&](const double z) {
    return logCosh((z - a_) / b_) * std::exp(-0.5 * z * z) / std::sqrt(2.0 * pi);
  };
  const double lo = -12.0;
  const double hi = 12.0;
  const UnsignedInteger n = 2000;
  const double h = (hi - lo) / n;
  double sum = integrand(lo) + integrand(hi);
  for (UnsignedInteger i = 1; i < n; ++i)
    sum += (i % 2 == 0 ? 2.0 : 4.0) * integrand(lo + i * h);
  const double expectation = sum * h / 3.0;
  return -std::log(b_) + std::log(scale_) + expectation + 0.5 + 0.5 * std::log(2.0 * pi);
}

/* Moments */
Point JohnsonSU::getMean() const
{
  const Scalar mean = loc_ - scale_ * std::exp(1.0 / (2.0 * b_ * b_)) * std::sinh(a_ / b_);
  return Point(1, mean);
}

CovarianceMatrix JohnsonSU::getCovariance() const
{
  CovarianceMatrix covariance(1);
  const Scalar e1 = std::exp(1.0 / (b_ * b_));
  covariance(0, 0) = scale_ * scale_ * 0.5 * (e1 - 1.0) * (e1 * std::cosh(2.0 * a_ / b_) + 1.0);
  return covariance;
}

/* Parameters value accessors */
void JohnsonSU::setParameter(const Point & parameter)
{
  if (parameter.getSize() != 4)
    throw InvalidArgumentException(HERE) << "Error: expected 4 values, got " << parameter.getSize();
  *this = JohnsonSU(parameter[0], parameter[1], parameter[2], parameter[3]);
}

Point JohnsonSU::getParameter() const { return {a_, b_, loc_, scale_}; }

Description JohnsonSU::getParameterDescription() const { return {"a", "b", "loc", "scale"}; }

/* a accessor */
void JohnsonSU::setA(const Scalar a)
{
  if (!std::isfinite(a))
    throw InvalidArgumentException(HERE) << "a MUST be finite, here a=" << a;
  a_ = a;
}

Scalar JohnsonSU::getA() const { return a_; }

/* b accessor */
void JohnsonSU::setB(const Scalar b)
{
  if (!(b > 0.0) || !std::isfinite(b))
    throw InvalidArgumentException(HERE) << "b MUST be in (0, +inf[, here b=" << b;
  b_ = b;
}

Scalar JohnsonSU::getB() const { return b_; }

/* loc accessor */
void JohnsonSU::setLoc(const Scalar loc)
{
  if (!std::isfinite(loc))
    throw InvalidArgumentException(HERE) << "loc MUST be finite, here loc=" << loc;
  loc_ = loc;
}

Scalar JohnsonSU::getLoc() const { return loc_; }

/* scale accessor */
void JohnsonSU::setScale(const Scalar scale)
{
  if (!(scale > 0.0) || !std::isfinite(scale))
    throw InvalidArgumentException(HERE) << "scale MUST be in (0, +inf[, here scale=" << scale;
  scale_ = scale;
}

Scalar JohnsonSU::getScale() const { return scale_; }

/* Method save() stores the object through the StorageManager */
void JohnsonSU::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute("a_", a_);
  adv.saveAttribute("b_", b_);
  adv.saveAttribute("loc_", loc_);
  adv.saveAttribute("scale_", scale_);
}

/* Method load() reloads the object from the StorageManager */
void JohnsonSU::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute("a_", a_);
  adv.loadAttribute("b_", b_);
  adv.loadAttribute("loc_", loc_);
  adv.loadAttribute("scale_", scale_);
  computeRange();
}

} /* namespace OTVINE */
