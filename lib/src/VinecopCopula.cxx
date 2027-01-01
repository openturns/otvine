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

#include "otvine/VineCopula.hxx"
#include "otvine/RotatedCopula.hxx"
#include "otvine/TawnCopula.hxx"
#include <openturns/ClaytonCopula.hxx>
#include <openturns/FrankCopula.hxx>
#include <openturns/GumbelCopula.hxx>
#include <openturns/IndependentCopula.hxx>
#include <openturns/JoeCopula.hxx>
#include <openturns/NormalCopula.hxx>
#include <openturns/StudentCopula.hxx>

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

UnsignedInteger vineArcIndex(const UnsignedInteger tree, const UnsignedInteger edge, const UnsignedInteger d)
{
  return tree * d - tree * (tree + 1) / 2 + edge;
}

// Whether mat is a D-vine matrix; on success order holds its vine order.
Bool getDVineOrder(const Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> & mat,
                   std::vector<UnsignedInteger> & order)
{
  const UnsignedInteger d = static_cast<UnsignedInteger>(mat.rows());
  if (d == 0 || mat.cols() != static_cast<ssize_t>(d)) return false;
  order.assign(d, 0);
  std::vector<Bool> seen(d, false);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    const size_t entry = mat(static_cast<ssize_t>(d - 1 - i), static_cast<ssize_t>(i));
    if (entry < 1 || entry > d || seen[entry - 1]) return false;
    seen[entry - 1] = true;
    order[i] = static_cast<UnsignedInteger>(entry) - 1;
  }
  // Compare with the D-vine matrix built from order
  Matrix otMat(d, d);
  for (UnsignedInteger i = 0; i < d; ++i)
    for (UnsignedInteger j = 0; j < d; ++j)
      otMat(i, j) = static_cast<Scalar>(mat(static_cast<ssize_t>(i), static_cast<ssize_t>(j)));
  Matrix expected(d, d);
  for (UnsignedInteger i = 0; i < d; ++i)
    expected(d - 1 - i, i) = static_cast<Scalar>(order[i]) + 1.0;
  for (UnsignedInteger j = 0; j + 1 < d; ++j)
    for (UnsignedInteger i = 0; i + j + 1 < d; ++i)
      expected(i, j) = static_cast<Scalar>(order[i + j + 1]) + 1.0;
  return expected == otMat;
}

Distribution convertFromBicop(const vinecopulib::Bicop & bicopIn)
{
  vinecopulib::Bicop bicop = bicopIn;
  const Eigen::MatrixXd params = bicop.get_parameters();
  Distribution copula;
  switch (bicop.get_family())
  {
    case vinecopulib::BicopFamily::indep:
      copula = IndependentCopula(2);
      break;
    case vinecopulib::BicopFamily::gaussian:
    {
      CorrelationMatrix R(2);
      R(1, 0) = params(0, 0);
      copula = NormalCopula(R);
      break;
    }
    case vinecopulib::BicopFamily::student:
    {
      CorrelationMatrix R(2);
      R(1, 0) = params(0, 0);
      copula = StudentCopula(params(1, 0), R);
      copula.setName("StudentCopula");
      break;
    }
    case vinecopulib::BicopFamily::clayton:
      copula = ClaytonCopula(params(0, 0));
      break;
    case vinecopulib::BicopFamily::gumbel:
      copula = GumbelCopula(params(0, 0));
      break;
    case vinecopulib::BicopFamily::frank:
      copula = FrankCopula(params(0, 0));
      break;
    case vinecopulib::BicopFamily::joe:
      copula = JoeCopula(params(0, 0));
      break;
    case vinecopulib::BicopFamily::tawn:
      copula = TawnCopula(params(2, 0), params(0, 0), params(1, 0));
      break;
    default:
      throw InvalidArgumentException(HERE) << "Unsupported vinecopulib family: " << bicop.get_family_name();
  }
  const int rotation = bicop.get_rotation();
  if (rotation != 0 && bicop.get_family() != vinecopulib::BicopFamily::indep)
    copula = RotatedCopula(copula, rotation);
  return copula;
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

Pointer<VineCopula> VinecopCopula::getNativeCopula() const
{
  if (!p_native_.isNull() || p_vinecop_.isNull()) return p_native_;
  try
  {
    const UnsignedInteger d = static_cast<UnsignedInteger>(p_vinecop_->get_dim());
    if (d == 0) return p_native_;
    const Eigen::Matrix<size_t, Eigen::Dynamic, Eigen::Dynamic> mat = p_vinecop_->get_matrix();
    std::vector<UnsignedInteger> order;
    if (!getDVineOrder(mat, order)) return p_native_;
    Matrix otMat(d, d);
    for (UnsignedInteger i = 0; i < d; ++i)
      for (UnsignedInteger j = 0; j < d; ++j)
        otMat(i, j) = static_cast<Scalar>(mat(static_cast<ssize_t>(i), static_cast<ssize_t>(j)));
    const std::vector<std::vector<vinecopulib::Bicop>> pairs = p_vinecop_->get_all_pair_copulas();
    const std::vector<std::vector<vinecopulib::RVineTrees::Edge>> trees = p_vinecop_->get_trees().get_trees();
    PersistentCollection<Distribution> collection(d * (d - 1) / 2);
    for (UnsignedInteger t = 0; t + 1 < d; ++t)
      for (UnsignedInteger e = 0; e + 1 + t < d; ++e)
      {
        vinecopulib::Bicop bicop = pairs[t][e];
        if (trees[t][e].a == order[e + t + 1] + 1) bicop.flip();
        collection[vineArcIndex(t, e, d)] = convertFromBicop(bicop);
      }
    p_native_ = new VineCopula(otMat, collection);
  }
  catch (...)
  {
    return Pointer<VineCopula>();
  }
  return p_native_;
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

Scalar VinecopCopula::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  const Pointer<VineCopula> native = getNativeCopula();
  if (!native.isNull()) return native->computeConditionalCDF(xj, xcond);
  return DistributionImplementation::computeConditionalCDF(xj, xcond);
}

Scalar VinecopCopula::computeConditionalQuantile(const Scalar p, const Point & xcond) const
{
  const Pointer<VineCopula> native = getNativeCopula();
  if (!native.isNull()) return native->computeConditionalQuantile(p, xcond);
  return DistributionImplementation::computeConditionalQuantile(p, xcond);
}

Point VinecopCopula::computeSequentialConditionalCDF(const Point & x) const
{
  const Pointer<VineCopula> native = getNativeCopula();
  if (!native.isNull()) return native->computeSequentialConditionalCDF(x);
  return DistributionImplementation::computeSequentialConditionalCDF(x);
}

Point VinecopCopula::computeSequentialConditionalCDF(const Point & x, const Indices & ordering) const
{
  const Pointer<VineCopula> native = getNativeCopula();
  if (!native.isNull()) return native->computeSequentialConditionalCDF(x, ordering);
  return DistributionImplementation::computeSequentialConditionalCDF(x, ordering);
}

Point VinecopCopula::computeSequentialConditionalQuantile(const Point & q) const
{
  const Pointer<VineCopula> native = getNativeCopula();
  if (!native.isNull()) return native->computeSequentialConditionalQuantile(q);
  return DistributionImplementation::computeSequentialConditionalQuantile(q);
}

Point VinecopCopula::computeSequentialConditionalQuantile(const Point & q, const Indices & ordering) const
{
  const Pointer<VineCopula> native = getNativeCopula();
  if (!native.isNull()) return native->computeSequentialConditionalQuantile(q, ordering);
  return DistributionImplementation::computeSequentialConditionalQuantile(q, ordering);
}

Point VinecopCopula::computeSequentialConditionalPDF(const Point & x) const
{
  const Pointer<VineCopula> native = getNativeCopula();
  if (!native.isNull()) return native->computeSequentialConditionalPDF(x);
  return DistributionImplementation::computeSequentialConditionalPDF(x);
}

Point VinecopCopula::computeSequentialConditionalPDF(const Point & x, const Indices & ordering) const
{
  const Pointer<VineCopula> native = getNativeCopula();
  if (!native.isNull()) return native->computeSequentialConditionalPDF(x, ordering);
  return DistributionImplementation::computeSequentialConditionalPDF(x, ordering);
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
  result.setName(getName());
  result.setDescription(getDescription());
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
  p_native_ = Pointer<VineCopula>();
}


} /* namespace OTVINE */

#endif /* OTVINE_HAVE_VINECOPULIB */
