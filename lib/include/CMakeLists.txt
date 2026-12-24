
ot_add_current_dir_to_include_dirs ()

ot_install_header_file ( otvineprivate.hxx )

configure_file (${CMAKE_CURRENT_SOURCE_DIR}/otvine/otvineconf.hxx.in
                ${CMAKE_CURRENT_BINARY_DIR}/otvine/otvineconf.hxx
                @ONLY)

install (FILES ${CMAKE_CURRENT_BINARY_DIR}/otvine/otvineconf.hxx
         DESTINATION ${OTVINE_INCLUDE_PATH}/${PACKAGE_NAME})
