cmake_minimum_required(VERSION 3.15)
project(m3dc1 LANGUAGES Fortran C CXX)

include(CTest)
include(${CMAKE_CURRENT_LIST_DIR}/cmake/testing.cmake)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
endif()

if(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)
endif()

option(M3DC1_ENABLE_OPENMP "Enable OpenMP support" OFF)
if(M3DC1_ENABLE_OPENMP)
  find_package(OpenMP REQUIRED COMPONENTS Fortran)
endif()
option(M3DC1_ENABLE_COMPLEX "Build complex version" OFF)
option(M3DC1_ENABLE_3D "Build 3D version" OFF)
option(M3DC1_ENABLE_ST "Build stellarator version " OFF)
option(M3DC1_ENABLE_PARTICLE "Enable kinetic particle module" OFF)
option(M3DC1_ENABLE_GPU "Use GPU/OpenACC Fortran kernels" OFF)
option(M3DC1_ENABLE_ADAS "Enable ADAS radiation data support" OFF)
option(M3DC1_ENABLE_TRILINOS "Enable Trilinos support" OFF)
option(M3DC1_ENABLE_PSPLINE "Enable PSPLINE support for readgato/read_jsolver" OFF)
option(M3DC1_DOWNLOAD_ADAS_DATA "Download OpenADAS ADF11 data as part of the default build" OFF)
set(M3DC1_ADAS_DATA_DIR "${CMAKE_BINARY_DIR}/adas/adf11"
  CACHE PATH "Path to OpenADAS ADF11 data directory")

cmake_host_system_information(RESULT HOST QUERY HOSTNAME)
message(STATUS "Configuring to build on: ${HOST}")


list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_LIST_DIR}/cmake"
                              "${CMAKE_CURRENT_LIST_DIR}/m3dc1_scorec/cmake")
find_package(PETSc MODULE REQUIRED)

# Automatically set exe linker flags from PETSc pkg-config data.
# Construct -L<dir> flags from PETSC_LIBRARY_DIRS.
string(REPLACE ";" " -L" _m3dc1_petsc_libdirs_flags "${PETSC_LIBRARY_DIRS}")
if(_m3dc1_petsc_libdirs_flags)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -L${_m3dc1_petsc_libdirs_flags}")
endif()
# Append PETSc's extra LDFLAGS (which include rpath from pkg-config).
if(PETSC_LDFLAGS_OTHER)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${PETSC_LDFLAGS_OTHER}")
endif()

find_package(SCOREC 2.2.8 CONFIG REQUIRED)
if(SCOREC_VERSION VERSION_GREATER_EQUAL 3)
  message(FATAL_ERROR
    "SCOREC core ${SCOREC_VERSION} found at ${SCOREC_DIR}, but M3D-C1 needs core 2.2.x "
    "(>= 2.2.8, < 3.0): core 3.0 changed the PCU API used by m3dc1_scorec. "
    "Point SCOREC_DIR or CMAKE_PREFIX_PATH at a core 2.2.x install.")
endif()

option(ENABLE_CUDSS "Enable the cuDSS block-Jacobi solver" OFF)
option(ENABLE_CUDSS_MG "Enable the single-process multi-GPU cuDSS solver" OFF)
if(ENABLE_CUDSS OR ENABLE_CUDSS_MG)
  enable_language(CUDA)
  add_subdirectory(m3d-c1_preconditioner_standalone)
endif()

add_subdirectory(m3dc1_scorec)
add_subdirectory(unstructured)

if(BUILD_TESTING)
  add_subdirectory(unstructured/regtest)
endif()
