// SWIG file otvine_module.i

%module(docstring="otvine module") otvine

%{
#include <openturns/OT.hxx>
#include <openturns/PythonWrappingFunctions.hxx>
%}

// Prerequisites needed
%include typemaps.i
%include exception.i
%ignore *::load(OT::Advocate & adv);
%ignore *::save(OT::Advocate & adv) const;

%import base_module.i
%import uncertainty_module.i

// The new classes
%include otvine/otvineprivate.hxx
%include RotatedCopula.i
%include Joe93Copula.i
%include JohnsonSU.i
%include JohnsonSUFactory.i
%include TawnCopula.i
%include VineCopula.i
%include VineCopulaFactory.i
#ifdef OTVINE_HAVE_VINECOPULIB
%include VinecopCopula.i
%include VinecopFactory.i
#endif
