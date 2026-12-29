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
#include "otvine/VinecopCopula.hxx"
#include "otvine/otvineconf.hxx"

#ifdef OTVINE_HAVE_VINECOPULIB
#include <openturns/PersistentObjectFactory.hxx>
#include <openturns/SpecFunc.hxx>
#include <openturns/Distribution.hxx>

#include <vinecopulib.hpp>

using namespace OT;

namespace OTVINE
{

CLASSNAMEINIT(VinecopCopula);

static Factory<VinecopCopula> Factory_VinecopCopula;


/* Default constructor */
VinecopCopula::VinecopCopula()
  : DistributionImplementation()
{
  isCopula_ = true;
  setName("VinecopCopula");
  computeRange();
}

VinecopCopula::VinecopCopula(const Pointer<vinecopulib::Vinecop> & p_vinecop)
  : DistributionImplementation()
  , p_vinecop_(p_vinecop)
{
  isCopula_ = true;
  setName("VinecopCopula");
  setDimension(p_vinecop->get_dim());
  computeRange();
}

namespace
{

vinecopulib::Bicop convertToBicop(const Distribution & copula)
{
  const String name = copula.getImplementation()->getClassName();
  const Point params = copula.getParameter();

  if (name == "FrankCopula")
  {
    Eigen::MatrixXd bicopParams(1, 1);
    bicopParams(0, 0) = params[0];
    return vinecopulib::Bicop(vinecopulib::BicopFamily::frank, 0, bicopParams);
  }
  if (name == "GumbelCopula")
  {
    Eigen::MatrixXd bicopParams(1, 1);
    bicopParams(0, 0) = params[0];
    return vinecopulib::Bicop(vinecopulib::BicopFamily::gumbel, 0, bicopParams);
  }
  if (name == "ClaytonCopula")
  {
    Eigen::MatrixXd bicopParams(1, 1);
    bicopParams(0, 0) = params[0];
    return vinecopulib::Bicop(vinecopulib::BicopFamily::clayton, 0, bicopParams);
  }
  if (name == "NormalCopula")
  {
    Eigen::MatrixXd bicopParams(1, 1);
    bicopParams(0, 0) = params[0];
    return vinecopulib::Bicop(vinecopulib::BicopFamily::gaussian, 0, bicopParams);
  }
  if (name == "StudentCopula")
  {
    Eigen::MatrixXd bicopParams(2, 1);
    bicopParams(0, 0) = params[1];
    bicopParams(1, 0) = params[0];
    return vinecopulib::Bicop(vinecopulib::BicopFamily::student, 0, bicopParams);
  }
  if (name == "IndependentCopula")
  {
    return vinecopulib::Bicop(vinecopulib::BicopFamily::indep, 0);
  }
  if (name == "TawnCopula")
  {
    Eigen::MatrixXd bicopParams(3, 1);
    bicopParams(0, 0) = params[1];
    bicopParams(1, 0) = params[2];
    bicopParams(2, 0) = params[0];
    return vinecopulib::Bicop(vinecopulib::BicopFamily::tawn, 0, bicopParams);
  }
  if (name == "JoeCopula")
  {
    Eigen::MatrixXd bicopParams(1, 1);
    bicopParams(0, 0) = params[0];
    return vinecopulib::Bicop(vinecopulib::BicopFamily::joe, 0, bicopParams);
  }

  throw InvalidArgumentException(HERE) << "Unsupported copula type: " << name;
}

} // anonymous namespace

VinecopCopula::VinecopCopula(const Matrix & matrix,
                               const DistributionCollection & copulaCollection)
  : DistributionImplementation()
{
  isCopula_ = true;
  setName("VinecopCopula");

  const UnsignedInteger d = matrix.getNbRows();
  setDimension(d);
  computeRange();

  // Convert OT matrix to Eigen matrix (size_t, d x d)
  Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> mat(d, d);
  for (UnsignedInteger i = 0; i < d; ++i)
    for (UnsignedInteger j = 0; j < d; ++j)
      mat(i, j) = static_cast<size_t>(matrix(i, j));

  // Allocate pair-copula store
  std::vector<std::vector<vinecopulib::Bicop>> pairCopulas =
      vinecopulib::Vinecop::make_pair_copula_store(d);

  // Fill pair-copulas in tree-by-tree order
  UnsignedInteger idx = 0;
  for (size_t tree = 0; tree < d - 1; ++tree)
  {
    for (size_t edge = 0; edge < d - 1 - tree; ++edge)
    {
      pairCopulas[tree][edge] = convertToBicop(copulaCollection[idx]);
      ++idx;
    }
  }

  p_vinecop_ = new vinecopulib::Vinecop(mat, pairCopulas);
}

/* Virtual constructor method */
VinecopCopula * VinecopCopula::clone() const
{
  return new VinecopCopula(*this);
}

/* Get the PDF of the distribution */
Scalar VinecopCopula::computePDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  for (UnsignedInteger j = 0; j < dimension; ++ j)
    if (!(point[j] >= 0.0) || !(point[j] <= 1.0)) return 0.0;
  Eigen::MatrixXd u(1, dimension);
    for (UnsignedInteger j = 0; j < dimension; ++ j)
      u(0, j) = point[j];
  return p_vinecop_->pdf(u)[0];
}

/* Get the CDF of the distribution */
Scalar VinecopCopula::computeCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  for (UnsignedInteger j = 0; j < dimension; ++ j)
    if (point[j] < 0.0) return 0.0;
  Eigen::MatrixXd u(1, dimension);
  for (UnsignedInteger j = 0; j < dimension; ++ j)
    u(0, j) = std::min(point[j], 1.0);
  return p_vinecop_->cdf(u)[0];
}

/* Get one realization of the distribution */
Point VinecopCopula::getRealization() const
{
  const UnsignedInteger dimension = getDimension();
  const Eigen::MatrixXd u(p_vinecop_->simulate(1));
  Point result(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++ j)
    result[j] = u(0, j);
  return result;
}

Sample VinecopCopula::getSample(const UnsignedInteger size) const
{
  const UnsignedInteger dimension = getDimension();
  const Eigen::MatrixXd u(p_vinecop_->simulate(size));
  Sample result(size, dimension);
  for (UnsignedInteger i = 0; i < size; ++ i)
    for (UnsignedInteger j = 0; j < dimension; ++ j)
      result(i, j) = u(i, j);
  return result;
}

/* Parameters value accessor */
Point VinecopCopula::getParameter() const
{
  return {};
}

void VinecopCopula::setParameter(const Point & parameter)
{
  if (parameter.getSize() != 0)
    throw InvalidArgumentException(HERE) << "Error: expected 0 value, got " << parameter.getSize();
}

/* Parameters description accessor */
Description VinecopCopula::getParameterDescription() const
{
  return {};
}

/* Comparison operator */
Bool VinecopCopula::operator ==(const VinecopCopula & other) const
{
  if (this == &other) return true;
  return false;
}

Bool VinecopCopula::equals(const DistributionImplementation & other) const
{
  const VinecopCopula* p_other = dynamic_cast<const VinecopCopula*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String VinecopCopula::__repr__() const
{
  OSS oss;
  oss << "class=" << VinecopCopula::GetClassName() << " " << p_vinecop_->str();
  return oss;
}

/* Method save() stores the object through the StorageManager */
void VinecopCopula::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute("vinecopJson_",
                    p_vinecop_.isNull() ? String() : String(p_vinecop_->to_json().dump()));
}

/* Method load() reloads the object from the StorageManager */
void VinecopCopula::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  String vinecopJson;
  adv.loadAttribute("vinecopJson_", vinecopJson);
  if (vinecopJson.empty())
    p_vinecop_ = Pointer<vinecopulib::Vinecop>();
  else
    p_vinecop_ = new vinecopulib::Vinecop(::nlohmann::json::parse(vinecopJson));
}


} /* namespace OTVINE */

#endif /* OTVINE_HAVE_VINECOPULIB */
