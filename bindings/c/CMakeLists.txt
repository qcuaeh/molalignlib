# ---------------------------------------------------------------------------
# Install the C header, together with libmolalignlib.a (source/CMakeLists.txt).
# Skipped when called from scikit-build: the wheel only needs the Python
# extension.
# ---------------------------------------------------------------------------
if(NOT SKBUILD)
    install(FILES
        ${CMAKE_CURRENT_SOURCE_DIR}/molalignlib.h
        DESTINATION include/molalignlib
    )
endif()
