# Builds the compiled modules of the dsp_support Python package with
# nanobind.  scikit-build-core runs this for "pip install ./python" (see
# pyproject.toml).  To build by hand from the dsp-support folder:
#   cmake -S python -B build/python/dev -DPython_EXECUTABLE=<venv>/bin/python
#   cmake --build build/python/dev -j2
cmake_minimum_required(VERSION 3.15...3.27)
project(dsp_support_py LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# The Python to build for.  3.10 is a minimum (the oldest Python nanobind 3
# supports); scikit-build-core, or Python_EXECUTABLE, picks the interpreter.
find_package(Python 3.10 REQUIRED COMPONENTS Interpreter Development.Module)

# nanobind ships its CMake package inside the Python package; ask that
# Python where it is
execute_process(COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
  OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_ROOT)
find_package(nanobind CONFIG REQUIRED)

set(DSP_SUPPORT_INCLUDE ${CMAKE_CURRENT_SOURCE_DIR}/../include)

# icpx links its runtime libraries (SVML, libimf, ...) as shared libraries,
# which a Python started without the oneAPI environment can't find.  Link
# them into the modules instead.
if(CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  add_link_options(-static-intel)
endif()

# One extension per header, named _<name> and installed into the package.
#   NOMINSIZE: nanobind compiles with -Os (smallest code) by default, which
#     would also apply to the kernels inlined into the module; keep -O3.
#   No -march: EVM picks its AVX-512/AVX2/AVX/default path at run time.
#   nanobind_add_stub writes a .pyi stub (the signatures and docstrings) so
#     editors can autocomplete and type-check calls into the module.
nanobind_add_module(_evm NOMINSIZE src/evm_ext.cpp)
target_include_directories(_evm PRIVATE ${DSP_SUPPORT_INCLUDE} src)
nanobind_add_stub(_evm_stub MODULE _evm OUTPUT _evm.pyi
  PYTHON_PATH $<TARGET_FILE_DIR:_evm> DEPENDS _evm)
install(TARGETS _evm LIBRARY DESTINATION dsp_support)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/_evm.pyi DESTINATION dsp_support)
