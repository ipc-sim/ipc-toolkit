# Detects whether this is a top-level project
get_directory_property(HAS_PARENT PARENT_DIRECTORY)
if(HAS_PARENT)
  set(IPC_TOOLKIT_TOPLEVEL_PROJECT OFF)
else()
  set(IPC_TOOLKIT_TOPLEVEL_PROJECT ON)
endif()

# Check required CMake version
set(REQUIRED_CMAKE_VERSION "3.24.0")
if(IPC_TOOLKIT_TOPLEVEL_PROJECT)
  cmake_minimum_required(VERSION ${REQUIRED_CMAKE_VERSION})
else()
  # Don't use cmake_minimum_required here to avoid implicitly overriding parent policies
  if(${CMAKE_VERSION} VERSION_LESS ${REQUIRED_CMAKE_VERSION})
    message(FATAL_ERROR "CMake required version to build IPC Toolkit is ${REQUIRED_CMAKE_VERSION}")
  endif()
endif()

# Include user-provided default options if available. We do that before the main
# `project()` so that we can define the C/C++ compilers from the option file.
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/IPCToolkitOptions.cmake)
  message(STATUS "Using local options file: ${CMAKE_CURRENT_SOURCE_DIR}/IPCToolkitOptions.cmake")
  include(${CMAKE_CURRENT_SOURCE_DIR}/IPCToolkitOptions.cmake)
endif()

# Enable ccache if available
find_program(CCACHE_PROGRAM ccache)
if(CCACHE_PROGRAM)
  option(IPC_TOOLKIT_WITH_CCACHE "Enable ccache when building IPC Toolkit" ${IPC_TOOLKIT_TOPLEVEL_PROJECT})
else()
  option(IPC_TOOLKIT_WITH_CCACHE "Enable ccache when building IPC Toolkit" OFF)
endif()
if(IPC_TOOLKIT_WITH_CCACHE AND CCACHE_PROGRAM)
  message(STATUS "Enabling Ccache support (${CCACHE_PROGRAM})")
  set(ccacheEnv
    CCACHE_BASEDIR=${CMAKE_BINARY_DIR}
    CCACHE_SLOPPINESS=clang_index_store,include_file_ctime,include_file_mtime,locale,pch_defines,time_macros
  )
  foreach(lang IN ITEMS C CXX)
    set(CMAKE_${lang}_COMPILER_LAUNCHER
      ${CMAKE_COMMAND} -E env ${ccacheEnv} ${CCACHE_PROGRAM}
    )
  endforeach()
endif()

set_property(GLOBAL PROPERTY USE_FOLDERS ON)

################################################################################
# CMake Policies
################################################################################

cmake_policy(SET CMP0054 NEW) # Only interpret if() arguments as variables or keywords when unquoted.
cmake_policy(SET CMP0076 NEW) # target_sources() command converts relative paths to absolute.
if(CMAKE_VERSION VERSION_GREATER_EQUAL "3.24")
  cmake_policy(SET CMP0135 NEW) # Set the timestamps of all extracted contents to the time of the extraction.
endif()
cmake_policy(SET CMP0114 NEW) # Support the Xcode "new build system"

################################################################################

project(IPCToolkit
        DESCRIPTION "A set of reusable functions to integrate IPC into an existing simulation."
        LANGUAGES CXX
        VERSION "2.0.0")

# With Ninja, CMake asks clang-cl for GCC-style depfiles through
# -clang:-MD/-MF/-MT, which ccache rejects as unsupported, so it would cache
# nothing. We switch clang-cl to /showIncludes, as for MSVC. This must follow
# project(), which sets the defaults we override.
if(IPC_TOOLKIT_WITH_CCACHE AND CCACHE_PROGRAM AND CMAKE_GENERATOR MATCHES "Ninja")
  foreach(lang IN ITEMS C CXX)
    if(CMAKE_${lang}_COMPILER_ID STREQUAL "Clang"
        AND CMAKE_${lang}_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
      set(CMAKE_DEPFILE_FLAGS_${lang} "/showIncludes")
      set(CMAKE_${lang}_DEPFILE_FORMAT msvc)
    endif()
  endforeach()
endif()

if(IPC_TOOLKIT_TOPLEVEL_PROJECT)
  # Generate a compile_commands.json file
  set(CMAKE_EXPORT_COMPILE_COMMANDS ${IPC_TOOLKIT_TOPLEVEL_PROJECT})

  # If we are on a Mac, explicitly add the sysroot to the compiler flags
  if(CMAKE_EXPORT_COMPILE_COMMANDS AND APPLE)
    # CMake usually finds the sysroot automatically, but if it didn't, fetch it
    if(NOT CMAKE_OSX_SYSROOT)
      execute_process(COMMAND xcrun --show-sdk-path
                          OUTPUT_VARIABLE CMAKE_OSX_SYSROOT
                          OUTPUT_STRIP_TRAILING_WHITESPACE)
    endif()

    # Force the -isysroot flag into the compile commands for clang-tidy
    add_compile_options("-isysroot" "${CMAKE_OSX_SYSROOT}")
  endif()
endif()

# If this is not the top-level project, we don't build tests or Python bindings
# by default. This is useful for projects that use IPC Toolkit as a submodule.
# The demo simulator is opt-in because it fetches PolySolve.
option(IPC_TOOLKIT_BUILD_TESTS  "Build unit-tests"         ${IPC_TOOLKIT_TOPLEVEL_PROJECT})
option(IPC_TOOLKIT_BUILD_PYTHON "Build Python bindings"    OFF)
option(IPC_TOOLKIT_BUILD_DEMO   "Build the demo simulator" OFF)

option(IPC_TOOLKIT_WITH_CUDA                  "Enable CUDA CCD"                               OFF)
option(IPC_TOOLKIT_WITH_SIMD                  "Enable SIMD"                                    ON)
option(IPC_TOOLKIT_WITH_RATIONAL_INTERSECTION "Use rational edge-triangle intersection check" OFF)
option(IPC_TOOLKIT_WITH_ROBIN_MAP             "Use Tessil's robin-map rather than std maps"    ON)
option(IPC_TOOLKIT_WITH_ABSEIL                "Use Abseil's hash functions"                    ON)
option(IPC_TOOLKIT_WITH_FILIB                 "Use filib for interval arithmetic"              ON)
option(IPC_TOOLKIT_WITH_GLTF                  "Enable glTF I/O (tinygltf)"                    ${IPC_TOOLKIT_BUILD_DEMO})
option(IPC_TOOLKIT_WITH_INEXACT_CCD           "Use the original inexact CCD method of IPC"    OFF)
option(IPC_TOOLKIT_WITH_PROFILER              "Enable performance profiler"                   OFF)
option(IPC_TOOLKIT_WITH_TRACY                 "Enable Tracy frame profiler"                   OFF)
option(IPC_TOOLKIT_WITH_MESHFEM_SPARSE        "Use MeshFEMSparse for block-accelerated assembly" ON)
option(IPC_TOOLKIT_WITH_SCALABLE_CCD          "Use Scalable CCD for the sweep and prune broad phases" ON)

# Advanced options
option(IPC_TOOLKIT_WITH_CODE_COVERAGE         "Enable coverage reporting"                     OFF)
mark_as_advanced(IPC_TOOLKIT_WITH_CODE_COVERAGE) # This is used in GitHub Actions

set(IPC_TOOLKIT_VERTEX_DERIVATIVE_LAYOUT "RowMajor" CACHE STRING "Layout of the vertex derivatives")
set_property(CACHE IPC_TOOLKIT_VERTEX_DERIVATIVE_LAYOUT PROPERTY STRINGS "ColMajor" "RowMajor")
mark_as_advanced(IPC_TOOLKIT_VERTEX_DERIVATIVE_LAYOUT) # This is an advanced option that most users won't care about.

# Set default minimum C++ standard
if(IPC_TOOLKIT_TOPLEVEL_PROJECT)
  set(CMAKE_CXX_STANDARD 17)
  set(CMAKE_CXX_STANDARD_REQUIRED ON)
  set(CMAKE_CXX_EXTENSIONS OFF)
endif()

# Configuration
set(IPC_TOOLKIT_SOURCE_DIR "${PROJECT_SOURCE_DIR}/src/ipc")
set(IPC_TOOLKIT_INCLUDE_DIR "${PROJECT_SOURCE_DIR}/src")

list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake/ipc_toolkit/")
list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake/recipes/")
list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/cmake/find/")

# General CMake utils
include(ipc_toolkit_cpm_cache)
include(ipc_toolkit_use_colors)
include(ipc_toolkit_shared_device_sources)

# Generate position-independent code by default
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

################################################################################
# Verify Options
################################################################################

# Check for CUDA support
if (IPC_TOOLKIT_WITH_CUDA)
  include(CheckLanguage)
  check_language(CUDA)
  if (NOT CMAKE_CUDA_COMPILER)
    message(WARNING "CUDA support requested but no CUDA compiler found. Continuing without CUDA.")
    set(IPC_TOOLKIT_WITH_CUDA OFF)
  endif()
endif()

# Enable CUDA support if requested
if(IPC_TOOLKIT_WITH_CUDA)
  # If CMAKE_CUDA_ARCHITECTURES was not specified, set it to native.
  if(DEFINED CMAKE_CUDA_ARCHITECTURES)
    message(STATUS "CMAKE_CUDA_ARCHITECTURES was specified, skipping auto-detection")
  else()
    message(STATUS "CMAKE_CUDA_ARCHITECTURES was not specified, set it to native")
    set(CMAKE_CUDA_ARCHITECTURES "native")
  endif()
  message(STATUS "Targeting CUDA_ARCHITECTURES \"${CMAKE_CUDA_ARCHITECTURES}\"")

  # Enable CUDA support
  enable_language(CUDA)
endif()

# MeshFEMSparse block assembly requires per-vertex blocks in the derivative
# layout, i.e., the default RowMajor ([x0, y0, z0, x1, ...]) ordering.
# Shadow the cache entry with a normal variable rather than forcing the cache
# off, so that switching the layout back to RowMajor re-enables MeshFEMSparse
# instead of leaving the build directory permanently disabled.
if(IPC_TOOLKIT_WITH_MESHFEM_SPARSE AND NOT IPC_TOOLKIT_VERTEX_DERIVATIVE_LAYOUT STREQUAL "RowMajor")
  message(WARNING "MeshFEMSparse assembly requires IPC_TOOLKIT_VERTEX_DERIVATIVE_LAYOUT=RowMajor. Continuing without MeshFEMSparse.")
  set(IPC_TOOLKIT_WITH_MESHFEM_SPARSE OFF)
endif()

# SIMD support
if(IPC_TOOLKIT_WITH_SIMD)
  if(SIMD_CXX_FLAGS)
    # The flags were given on the command line, or cached by an earlier
    # configure, so we use them as they are instead of probing the host. We only
    # check that the compiler accepts them. If they are rejected we stop with an
    # error instead of falling back to a build without SIMD, because a silent
    # fallback would let a typo in the flags pass as a working non-SIMD build.
    include(ipc_toolkit_filter_flags)
    ipc_toolkit_check_cxx_flags(SIMD_CXX_FLAGS SIMD_CXX_FLAGS_ARE_VALID)
    if(NOT SIMD_CXX_FLAGS_ARE_VALID)
      message(FATAL_ERROR "SIMD_CXX_FLAGS=\"${SIMD_CXX_FLAGS}\" is not accepted by the compiler. Unset it (-USIMD_CXX_FLAGS) to auto-detect the flags, or pass -DIPC_TOOLKIT_WITH_SIMD=OFF to build without SIMD.")
    endif()
    message(STATUS "Using SIMD flags: ${SIMD_CXX_FLAGS}")
  else()
    # Figure out SIMD support
    message(STATUS "Testing SIMD capabilities...")
    find_package(SIMD)
    if (SIMD_CXX_FLAGS)
      message(STATUS "SIMD support found: ${SIMD_CXX_FLAGS}")
    else()
      message(WARNING "SIMD support requested but not found. Continuing without SIMD.")
      # We shadow the cache entry with a normal variable instead of forcing the
      # cache off. Forcing would overwrite the user's request, and the option
      # would stay OFF in this build directory even after SIMD becomes available.
      set(IPC_TOOLKIT_WITH_SIMD OFF)
    endif()
  endif()
endif()

################################################################################
# IPC Toolkit Library
################################################################################

# Add an empty library and fill in the list of sources in `src/ipc/CMakeLists.txt`.
add_library(ipc_toolkit)
add_library(ipc::toolkit ALIAS ipc_toolkit)

if(IPC_TOOLKIT_WITH_CUDA)
  # We need to explicitly state that we need all CUDA files in the particle
  # library to be built with -dc as the member functions could be called by
  # other libraries and executables.
  set_target_properties(ipc_toolkit PROPERTIES CUDA_SEPARABLE_COMPILATION ON)

  # Device code calls constexpr host functions (std::numeric_limits,
  # std::array). PUBLIC so downstream CUDA consumers (e.g. the tests) inherit
  # the flag.
  target_compile_options(ipc_toolkit PUBLIC
    "$<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<CUDA_COMPILER_ID:NVIDIA>>:--expt-relaxed-constexpr>")
endif()

# Fill in configuration options
configure_file(
  "${IPC_TOOLKIT_SOURCE_DIR}/config.hpp.in"
  "${PROJECT_BINARY_DIR}/include/ipc/config.hpp")

# Add source and header files to ipc_toolkit
add_subdirectory("${IPC_TOOLKIT_SOURCE_DIR}")

# Public include directory for IPC Toolkit
target_include_directories(ipc_toolkit PUBLIC
  "${IPC_TOOLKIT_INCLUDE_DIR}"    # public headers
  "${PROJECT_BINARY_DIR}/include" # generated config.hpp
)

# Folder name for IDE
set_target_properties(ipc_toolkit PROPERTIES FOLDER "SRC")
get_target_property(IPC_TOOLKIT_SOURCES ipc_toolkit SOURCES)
# source_group(TREE) hard-errors on any file that is not under ROOT, and with
# CUDA enabled the target owns generated wrappers under the binary dir (see
# ipc_toolkit_shared_device_sources.cmake). The binary dir is outside the
# source tree for any out-of-source build, which is every consumer that pulls
# us in via CPM/FetchContent, so split the two groups apart.
set(IPC_TOOLKIT_IN_TREE_SOURCES "")
set(IPC_TOOLKIT_GENERATED_SOURCES "")
foreach(source IN LISTS IPC_TOOLKIT_SOURCES)
  cmake_path(IS_PREFIX PROJECT_SOURCE_DIR "${source}" NORMALIZE is_in_tree)
  if(is_in_tree)
    list(APPEND IPC_TOOLKIT_IN_TREE_SOURCES "${source}")
  else()
    list(APPEND IPC_TOOLKIT_GENERATED_SOURCES "${source}")
  endif()
endforeach()
source_group(TREE "${PROJECT_SOURCE_DIR}" FILES ${IPC_TOOLKIT_IN_TREE_SOURCES})
if(IPC_TOOLKIT_GENERATED_SOURCES)
  source_group("Generated" FILES ${IPC_TOOLKIT_GENERATED_SOURCES})
endif()

################################################################################
# Dependencies
################################################################################

# Eigen
include(eigen)
target_link_libraries(ipc_toolkit PUBLIC Eigen3::Eigen)

# Pin Eigen's ABI on the Eigen target, so every library that links it agrees.
# See cmake/ipc_toolkit/ipc_toolkit_eigen_abi.cmake for why.
# NOTE: This must stay here rather than in cmake/recipes/eigen.cmake. A parent
# project with its own eigen.cmake earlier in CMAKE_MODULE_PATH shadows our
# recipe, so code in the recipe never runs. ipc_toolkit_eigen_abi.cmake has a
# name no parent will reuse, and this call pins whichever Eigen3::Eigen exists.
include(ipc_toolkit_eigen_abi)
set(IPC_TOOLKIT_EIGEN_ABI_OPTIONS)
if(IPC_TOOLKIT_WITH_SIMD)
  list(APPEND IPC_TOOLKIT_EIGEN_ABI_OPTIONS DONT_VECTORIZE)
endif()
if(IPC_TOOLKIT_WITH_CUDA)
  list(APPEND IPC_TOOLKIT_EIGEN_ABI_OPTIONS PIN_ALIGNMENT)
endif()
ipc_toolkit_pin_eigen_abi(Eigen3::Eigen ${IPC_TOOLKIT_EIGEN_ABI_OPTIONS})

# Logger
# NOTE: Included before the CCD dependencies on purpose. Scalable CCD carries
# its own spdlog recipe guarded on `if(TARGET spdlog::spdlog)`, so whichever
# runs first wins -- and if that is Scalable CCD's, the unpatched spdlog is the
# one CPM registers and cmake/patches/fmt-nvcc-compat.patch never applies.
include(spdlog)
target_link_libraries(ipc_toolkit PUBLIC spdlog::spdlog)

# libigl
include(libigl)
target_link_libraries(ipc_toolkit PRIVATE igl::core igl::predicates)

# TBB
include(onetbb)
target_link_libraries(ipc_toolkit PRIVATE TBB::tbb)

# Provably conservative CCD of [Wang and Ferguson et al. 2021]
include(tight_inclusion)
target_link_libraries(ipc_toolkit PRIVATE tight_inclusion::tight_inclusion)

# Scalable CCD (sweep and prune, STQ broad phase and GPU Tight Inclusion)
if(IPC_TOOLKIT_WITH_SCALABLE_CCD)
  include(scalable_ccd)
  target_link_libraries(ipc_toolkit PRIVATE scalable_ccd::scalable_ccd)
endif()

# TinyAD
include(tinyad)
# TODO: Make this a private dependency once we stop exposing TinyAD types in the public API.
target_link_libraries(ipc_toolkit PUBLIC TinyAD::TinyAD)

# TinyGLTF
if(IPC_TOOLKIT_WITH_GLTF)
  include(tinygltf)
  target_link_libraries(ipc_toolkit PRIVATE tinygltf::tinygltf)
endif()

# CCD
if(IPC_TOOLKIT_WITH_INEXACT_CCD)
  # Etienne Vouga's CTCD Library for the floating point root finding algorithm
  include(evouga_ccd)
  target_link_libraries(ipc_toolkit PRIVATE evouga::ccd)
endif()

# rational-cpp (requires GMP)
if(IPC_TOOLKIT_WITH_RATIONAL_INTERSECTION)
  include(rational_cpp)
  target_link_libraries(ipc_toolkit PRIVATE rational::rational)
endif()

# Faster unordered map
if(IPC_TOOLKIT_WITH_ROBIN_MAP)
  include(robin_map)
  target_link_libraries(ipc_toolkit PRIVATE tsl::robin_map)
endif()

# Hashes
if(IPC_TOOLKIT_WITH_ABSEIL)
  include(abseil)
  target_link_libraries(ipc_toolkit PRIVATE absl::hash)
endif()

# Intervals
if(IPC_TOOLKIT_WITH_FILIB)
  include(filib)
  target_link_libraries(ipc_toolkit PUBLIC filib::filib)
endif()

# Exact arithmetic (geogram's MultiPrecision PSM)
include(geogram_multi_precision)
target_link_libraries(ipc_toolkit PRIVATE geogram::multi_precision)

# Block-accelerated Hessian assembly
if(IPC_TOOLKIT_WITH_MESHFEM_SPARSE)
  include(meshfem_sparse)
  target_link_libraries(ipc_toolkit PRIVATE MeshFEM::Sparse)
endif()

if(IPC_TOOLKIT_WITH_PROFILER)
  # Add nlohmann/json for the profiler
  include(json)
  target_link_libraries(ipc_toolkit PUBLIC nlohmann_json::nlohmann_json)
endif()

# Tracy profiler
if(IPC_TOOLKIT_WITH_TRACY)
  include(tracy)
  target_link_libraries(ipc_toolkit PUBLIC Tracy::TracyClient)
endif()

# Extra warnings (link last for highest priority)
include(ipc_toolkit_warnings)
target_link_libraries(ipc_toolkit PRIVATE ipc::toolkit::warnings)

################################################################################
# Compiler options
################################################################################

# SIMD support
if(IPC_TOOLKIT_WITH_SIMD)
  # Add SIMD flags to compiler flags.
  # NOTE: PUBLIC because xsimd::default_arch is selected from each translation
  # unit's own flags. ipc/utils/simd.hpp exposes batch types in the public API,
  # and a consumer compiled without these flags would name a different type
  # than the one instantiated in the library, failing to link.
  # NOTE: Restricted to C++ sources because nvcc would treat a bare /arch or
  # -march flag as an input file, and device code has no use for CPU SIMD.
  target_compile_options(ipc_toolkit PUBLIC "$<$<COMPILE_LANGUAGE:CXX>:${SIMD_CXX_FLAGS}>")

  if(IPC_TOOLKIT_WITH_CUDA)
    # The *host* pass of a .cu still needs them. A shared device source is
    # compiled twice and the nvcc pass owns the float and double
    # instantiations (see ipc_toolkit_shared_device_sources.cmake), so without
    # this they would be the only scalar code in the library built without
    # SIMD support. ipc_toolkit_filter_nvcc_flags() hands the flags to the
    # host compiler nvcc drives (via -Xcompiler) rather than to nvcc itself,
    # keeping only those that pass compiles with.
    include(ipc_toolkit_filter_flags)
    set(SIMD_CUDA_HOST_FLAGS ${SIMD_CXX_FLAGS})
    ipc_toolkit_filter_nvcc_flags(SIMD_CUDA_HOST_FLAGS)
    target_compile_options(ipc_toolkit PUBLIC ${SIMD_CUDA_HOST_FLAGS})
  endif()

  # Link against cross-platform xsimd library
  include(xsimd)
  target_link_libraries(ipc_toolkit PUBLIC xsimd::xsimd)

  # NOTE: EIGEN_DONT_VECTORIZE is set on the Eigen target, see
  # cmake/recipes/eigen.cmake.
endif()

# For MSVC, do not use the min and max macros.
if(MSVC)
  target_compile_definitions(ipc_toolkit PRIVATE NOMINMAX)

  # Compile CUDA translation units as UTF-8.
  #
  # The bundled fmt hard-fails on MSVC unless narrow literals are UTF-8:
  # static_assert(!FMT_UNICODE || use_utf8, "Unicode support requires
  # compiling with /utf-8"). It detects this by encoding U+00A7 and checking
  # for the two-byte form, which the active code page does not produce.
  #
  # spdlog already hands us /utf-8 PUBLIC, but only for COMPILE_LANGUAGE:CXX,
  # so a .cu never receives it. Our fmt patch (cmake/patches/) keeps the
  # assert quiet there by hardcoding the probe true under __CUDACC__, which
  # silences the error without making it correct: fmt then skips its
  # vprint_mojibake fallback and writes code-page bytes as though they were
  # UTF-8. This flag makes the hardcoded answer the true one.
  #
  # NOTE: -Xcompiler because options reach nvcc verbatim and it forwards no
  # MSVC flags of its own. It reaches the host pass only -- the device
  # front-end cannot be given /utf-8 at all, which is why the patch stays.
  # PUBLIC so a consumer's own .cu files agree, and gated on nvcc because
  # clang as the CUDA compiler has no -Xcompiler.
  target_compile_options(ipc_toolkit PUBLIC
    "$<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<CUDA_COMPILER_ID:NVIDIA>>:-Xcompiler=/utf-8>")
endif()

# Use C++17
target_compile_features(ipc_toolkit PUBLIC cxx_std_17)

################################################################################
# Demo simulator (application-side code: solver, problem glue, stepping loop)
################################################################################

# Added before the tests and Python bindings so both can optionally include
# the demo's tests and bindings.
if(IPC_TOOLKIT_BUILD_DEMO)
  add_subdirectory(demo)
endif()

################################################################################
# Tests
################################################################################

# Enable unit testing at the root level
if(IPC_TOOLKIT_BUILD_TESTS)
  include(CTest)
  enable_testing()
  add_subdirectory(tests)
endif()

################################################################################
# Code Coverage
################################################################################

if(IPC_TOOLKIT_WITH_CODE_COVERAGE AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  # Add required flags (GCC & LLVM/Clang)
  # NOTE: tests/CMakeLists.txt repeats these for the test target; keep in sync.
  # Without -g, GCC keeps fewer line records for inlined code and gcov
  # undercounts. Atomic counters double the time of the multithreaded tests,
  # but without them racing threads leave the counters inconsistent, and lcov
  # fails on the negative line counts gcov derives.
  target_compile_options(ipc_toolkit PRIVATE
    -g         # generate debug info
    --coverage # sets all required flags
    -fprofile-update=atomic
  )
  target_link_options(ipc_toolkit PUBLIC
    --coverage
    -fprofile-update=atomic
  )
  if(IPC_TOOLKIT_BUILD_DEMO)
    target_compile_options(ipc_toolkit_demo PRIVATE
      -g         # generate debug info
      --coverage # sets all required flags
      -fprofile-update=atomic
    )
    target_link_options(ipc_toolkit_demo PUBLIC
      --coverage
      -fprofile-update=atomic
    )
  endif()
endif()

################################################################################
# Python bindings
################################################################################

if(IPC_TOOLKIT_BUILD_PYTHON)
  add_subdirectory(python)
endif()

################################################################################
# Xcode
################################################################################

if (IPC_TOOLKIT_TOPLEVEL_PROJECT AND CMAKE_GENERATOR STREQUAL "Xcode")
  set(CMAKE_XCODE_SCHEME_LAUNCH_CONFIGURATION "${CMAKE_BUILD_TYPE}")
  set_target_properties(ipc_toolkit PROPERTIES XCODE_GENERATE_SCHEME ON)
  if(IPC_TOOLKIT_BUILD_TESTS)
    set_target_properties(ipc_toolkit_tests PROPERTIES XCODE_GENERATE_SCHEME ON)
  endif()
  if(IPC_TOOLKIT_BUILD_PYTHON)
    set_target_properties(ipctk PROPERTIES XCODE_GENERATE_SCHEME ON)
  endif()
endif()
