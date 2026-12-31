// SWIG file VineCopula.i

%{
#include "otvine/VineCopula.hxx"
#include "openturns/PythonWrappingFunctions.hxx"

namespace OT {
  template <>
  struct traitsPythonType< OT::Distribution >
  {
    typedef _PyObject_ Type;
  };

  template <>
  inline
  bool
  canConvert< _PyObject_, OT::Distribution >(PyObject * pyObj)
  {
    void * ptr = 0;
    if (SWIG_IsOK(SWIG_ConvertPtr(pyObj, &ptr, SWIG_TypeQuery("OT::Distribution *"), 0))) {
      OT::Distribution * p_mf = reinterpret_cast< OT::Distribution * >(ptr);
      return p_mf != NULL;
    } else if (SWIG_IsOK(SWIG_ConvertPtr( pyObj, &ptr, SWIGTYPE_p_OT__DistributionImplementation, 0))) {
      OT::DistributionImplementation * p_impl = reinterpret_cast< OT::DistributionImplementation * >(ptr);
      return p_impl != NULL;
    } else if (SWIG_IsOK(SWIG_ConvertPtr( pyObj, &ptr, SWIG_TypeQuery("OT::Pointer<OT::DistributionImplementation> *"), 0))) {
      OT::Pointer<OT::DistributionImplementation> * p_impl = reinterpret_cast< OT::Pointer<OT::DistributionImplementation> * >(ptr);
      return p_impl != NULL && !p_impl->isNull();
    }
    return false;
  }

  template <>
  inline
  OT::Distribution
  convert<_PyObject_, OT::Distribution>(PyObject * pyObj)
  {
    void * ptr = 0;
    if (SWIG_IsOK(SWIG_ConvertPtr(pyObj, &ptr, SWIG_TypeQuery("OT::Distribution *"), 0)))
    {
      OT::Distribution * p_ki = reinterpret_cast< OT::Distribution * >(ptr);
      return Distribution(*p_ki);
    }
    else if (SWIG_IsOK(SWIG_ConvertPtr(pyObj, &ptr, SWIG_TypeQuery("OT::DistributionImplementation *"), 0)))
    {
      OT::DistributionImplementation * p_ki = reinterpret_cast< OT::DistributionImplementation * >(ptr);
      return *p_ki;
    }
    throw OT::InvalidArgumentException(HERE) << "Object passed as argument is not an object convertible to an DistributionImplementation";
  }

  template <>
  struct traitsPythonType< OTVINE::VineEdge >
  {
    typedef _PyObject_ Type;
  };

  template <>
  inline
  bool
  canConvert< _PyObject_, OTVINE::VineEdge >(PyObject * pyObj)
  {
    void * ptr = 0;
    return SWIG_IsOK(SWIG_ConvertPtr(pyObj, &ptr, SWIG_TypeQuery("OTVINE::VineEdge *"), 0));
  }

  template <>
  inline
  OTVINE::VineEdge
  convert<_PyObject_, OTVINE::VineEdge>(PyObject * pyObj)
  {
    void * ptr = 0;
    if (SWIG_IsOK(SWIG_ConvertPtr(pyObj, &ptr, SWIG_TypeQuery("OTVINE::VineEdge *"), 0)))
    {
      OTVINE::VineEdge * p_edge = reinterpret_cast< OTVINE::VineEdge * >(ptr);
      return *p_edge;
    }
    throw OT::InvalidArgumentException(HERE) << "Object passed as argument is not an object convertible to a VineEdge";
  }

} // namespace OT

%}

%include VineCopula_doc.i

%template(VineEdgeCollection) OT::Collection<OTVINE::VineEdge>;

// VineEdgeCollection typemaps
%typemap(in) const OTVINE::VineEdgeCollection & {
  if (SWIG_IsOK(SWIG_ConvertPtr($input, (void **) &$1, $1_descriptor, 0))) {
    // From interface class, ok
  } else {
    try {
      $1 = OT::buildCollectionFromPySequence<OTVINE::VineEdge>($input);
    } catch (const OT::InvalidArgumentException &) {
      SWIG_exception(SWIG_TypeError, "Object passed as argument is not convertible to a collection of VineEdge");
    }
  }
}

%typemap(typecheck,precedence=SWIG_TYPECHECK_POINTER) const OTVINE::VineEdgeCollection & {
  $1 = SWIG_IsOK(SWIG_ConvertPtr($input, NULL, $1_descriptor, 0))
    || OT::canConvertCollectionObjectFromPySequence<OTVINE::VineEdge>($input);
}

// OT's Description typecheck probes python sequences via
// isAPythonSequenceOf<OT::_PyString_>, which can leave a Python error
// set (e.g. when probing a Matrix); clear it so that subsequent
// overload typechecks in the same dispatch are not poisoned.
%typemap(typecheck,precedence=SWIG_TYPECHECK_POINTER) const OT::Description & {
  $1 = SWIG_IsOK(SWIG_ConvertPtr($input, NULL, $1_descriptor, SWIG_POINTER_NO_NULL)) || OT::isAPythonSequenceOf<OT::_PyString_>($input);
  if (PyErr_Occurred()) PyErr_Clear();
}

%copyctor OTVINE::VineCopula;

%include otvine/VineCopula.hxx

%extend OTVINE::VineEdge {
  OT::Distribution getCopula() const { return self->copula; }
}
