set(FORTRAN_SRC_DIR ${CMAKE_CURRENT_SOURCE_DIR})

# The molalignlib library is consumed by the C/Cython bindings, so it needs
# the ISO-C-compatible kinds module.
set(KINDS_MODULE kinds_iso_c.f90)

# ---------------------------------------------------------------------------
# Helper: append one module (by filename, relative to FORTRAN_SRC_DIR)
# to a source list variable. A macro runs in the caller's scope, so it
# can update out_var directly with no PARENT_SCOPE plumbing needed.
# ---------------------------------------------------------------------------
macro(add_module_source out_var filename)
    list(APPEND ${out_var} ${FORTRAN_SRC_DIR}/${filename})
endmacro()

# ---------------------------------------------------------------------------
# Collect sources: the kinds module first, then the rest of modules.txt
# (one bare filename per line; blank lines and comments are stripped as
# they're read), then molalignlib.f90, the module of the C-binding
# procedures, which uses the core modules.
# ---------------------------------------------------------------------------
set(LIB_SOURCES "")
add_module_source(LIB_SOURCES ${KINDS_MODULE})

file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/modules.txt _module_lines)
foreach(line ${_module_lines})
    string(REGEX MATCH "^#" _comment "${line}")
    if(NOT _comment)
        string(STRIP "${line}" line)
        if(line)
            add_module_source(LIB_SOURCES ${line})
        endif()
    endif()
endforeach()

add_module_source(LIB_SOURCES molalignlib.f90)

# ---------------------------------------------------------------------------
# Target: molalignlib (libmolalignlib.a)
#   Uses kinds_iso_c.f90 (for C bindings). Part of the default build.
#   All module sources live here, including molalignlib.f90. The programs
#   below and the Python extension (see bindings/python/CMakeLists.txt) all
#   link against this one target, so nothing is compiled twice.
#
#   Link it through the alias MolAlignLib::molalignlib: a name containing
#   "::" must be a target, so a typo is a configure-time error instead of
#   a silent fallback to a plain -lmolalignlib flag.
# ---------------------------------------------------------------------------
add_library(molalignlib STATIC ${LIB_SOURCES})
add_library(MolAlignLib::molalignlib ALIAS molalignlib)

set_target_properties(molalignlib PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    Fortran_MODULE_DIRECTORY  ${CMAKE_BINARY_DIR}/modules/molalignlib
)

file(MAKE_DIRECTORY ${CMAKE_BINARY_DIR}/modules/molalignlib)

target_include_directories(molalignlib PUBLIC
    $<BUILD_INTERFACE:${CMAKE_BINARY_DIR}/modules/molalignlib>
    $<INSTALL_INTERFACE:include/molalignlib>
)

# Installed for C users only. The Python extension already contains the
# library, so it is left out of the wheel (scikit-build-core installs into
# the wheel's site-packages directory).
if(NOT SKBUILD)
    install(TARGETS molalignlib
        ARCHIVE DESTINATION lib
        LIBRARY DESTINATION lib
    )
endif()

# ---------------------------------------------------------------------------
# Targets: programs (skipped when called from scikit-build)
#   Each executable links against the molalignlib library directly — no
#   intermediate OBJECT library needed, so no sources are compiled a
#   second time.
# ---------------------------------------------------------------------------
if(NOT SKBUILD)

    file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/programs.txt _prog_lines)

    foreach(line ${_prog_lines})
        string(REGEX MATCH "^#" _comment "${line}")
        if(NOT _comment)
            string(STRIP "${line}" line)
            if(line)
                string(REPLACE " " ";" pair "${line}")
                list(LENGTH pair pair_len)
                if(pair_len EQUAL 2)
                    list(GET pair 0 src_rel)
                    list(GET pair 1 exec_name)

                    add_executable(${exec_name}
                        ${FORTRAN_SRC_DIR}/${src_rel}
                    )

                    target_link_libraries(${exec_name} PRIVATE MolAlignLib::molalignlib)

                    set_target_properties(${exec_name} PROPERTIES
                        Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/modules/molalignlib
                    )

                    install(TARGETS ${exec_name} RUNTIME DESTINATION bin)

                endif()
            endif()
        endif()
    endforeach()

endif()