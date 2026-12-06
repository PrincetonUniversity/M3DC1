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
find_package_handle_standard_args(NCCL REQUIRED_VARS PC_NCCL_FOUND
  VERSION_VAR PC_NCCL_VERSION)
if(NCCL_FOUND)
  add_library(NCCL::nccl ALIAS PkgConfig::PC_NCCL)
endif()
