find_package(NCCL CONFIG QUIET)
if(TARGET NCCL::nccl)
  set(NCCL_FOUND TRUE)
  return()
endif()

# Spack builds NCCL with NVIDIA's Makefile, which installs nccl.pc.
find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_check_modules(PC_NCCL QUIET IMPORTED_TARGET nccl)
endif()

include(FindPackageHandleStandardArgs)
if(PC_NCCL_FOUND)
  add_library(NCCL::nccl ALIAS PkgConfig::PC_NCCL)
  set(NCCL_FOUND TRUE)
  return()
endif()

find_path(NCCL_INCLUDE_DIR nccl.h)
find_library(NCCL_LIBRARY NAMES nccl)
find_package_handle_standard_args(NCCL REQUIRED_VARS NCCL_INCLUDE_DIR NCCL_LIBRARY)
if(NCCL_FOUND)
  add_library(NCCL::nccl UNKNOWN IMPORTED)
  set_target_properties(NCCL::nccl PROPERTIES IMPORTED_LOCATION "${NCCL_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${NCCL_INCLUDE_DIR}")
endif()
