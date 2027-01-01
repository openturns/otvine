

ot_add_current_dir_to_include_dirs ()

ot_add_source_file (Joe93Copula.cxx)
ot_add_source_file (JohnsonSU.cxx)
ot_add_source_file (JohnsonSUFactory.cxx)
ot_add_source_file (RotatedCopula.cxx)
ot_add_source_file (TawnCopula.cxx)
ot_add_source_file (VineCopulaFactory.cxx)
ot_add_source_file (VineCopula.cxx)
if (OTVINE_HAVE_VINECOPULIB)
  ot_add_source_file (VinecopFactory.cxx)
  ot_add_source_file (VinecopCopula.cxx)
endif ()

ot_install_header_file (Joe93Copula.hxx)
ot_install_header_file (JohnsonSU.hxx)
ot_install_header_file (JohnsonSUFactory.hxx)
ot_install_header_file (RotatedCopula.hxx)
ot_install_header_file (TawnCopula.hxx)
ot_install_header_file (VineCopulaFactory.hxx)
ot_install_header_file (VineCopula.hxx)
if (OTVINE_HAVE_VINECOPULIB)
  ot_install_header_file (VinecopFactory.hxx)
  ot_install_header_file (VinecopCopula.hxx)
endif ()


include_directories (${INTERNAL_INCLUDE_DIRS})

add_library (otvine ${SOURCEFILES})
target_include_directories (otvine PRIVATE ${PROJECT_BINARY_DIR}/lib/include)
set_target_properties (otvine PROPERTIES POSITION_INDEPENDENT_CODE ON)
if (BUILD_SHARED_LIBS)
  set_target_properties (otvine PROPERTIES COMPILE_DEFINITIONS "OTVINE_DLL_EXPORTS")
endif ()

if (NOT DEFINED LIB_VERSION) 
  set (LIB_VERSION 0.0.0)
endif ()
if (NOT DEFINED LIB_SOVERSION) 
  set (LIB_SOVERSION 0 )
endif ()
set_target_properties (otvine PROPERTIES VERSION ${LIB_VERSION})
set_target_properties (otvine PROPERTIES SOVERSION ${LIB_SOVERSION})
target_link_libraries (otvine PUBLIC ${OPENTURNS_LIBRARY})
if (TBB_FOUND)
  target_compile_definitions (otvine PRIVATE OPENTURNS_HAVE_TBB)
  target_link_libraries (otvine PRIVATE ${TBB_LIBRARIES})
endif ()
if (OTVINE_HAVE_VINECOPULIB)
  target_link_libraries (otvine PUBLIC vinecopulib)
endif ()

# Add targets to the build-tree export set
export (TARGETS otvine FILE ${PROJECT_BINARY_DIR}/otvine-Targets.cmake)

# Install the export set for use with the install-tree
install(EXPORT otvine-Targets
        DESTINATION "${OTVINE_CONFIG_CMAKE_PATH}"
        COMPONENT Development)

install(TARGETS otvine
        EXPORT  otvine-Targets 
        RUNTIME DESTINATION bin
        LIBRARY DESTINATION ${OTVINE_LIBRARY_PATH}
        ARCHIVE DESTINATION ${OTVINE_LIBRARY_PATH}
)

