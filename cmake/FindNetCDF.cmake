# Find NetCDF C and, when requested, NetCDF Fortran.
#
# Set any of these as a CMake variable or an environment variable:
#   NetCDF_ROOT          One prefix or a semicolon-separated list of prefixes
#   NetCDF_C_ROOT        NetCDF C installation prefix
#   NetCDF_Fortran_ROOT  NetCDF Fortran installation prefix
#
# NetCDF::C is available by default. Request COMPONENTS Fortran to also
# get NetCDF::Fortran, which links to NetCDF::C.
#
# Advanced cache overrides:
#   NetCDF_C_INCLUDE_DIR        Directory containing netcdf.h
#   NetCDF_C_LIBRARY            Full path to the NetCDF C library
#   NetCDF_Fortran_INCLUDE_DIR  Directory containing netcdf.mod
#   NetCDF_Fortran_LIBRARY      Full path to the NetCDF Fortran library
#
# Results: NetCDF_FOUND, NetCDF_C_FOUND, NetCDF_Fortran_FOUND.

find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
  pkg_search_module(PC_NETCDF_C QUIET netcdf-mpi netcdf)
endif()

find_path(NetCDF_C_INCLUDE_DIR NAMES netcdf.h
  HINTS ${NetCDF_C_ROOT} ENV NetCDF_C_ROOT ${PC_NETCDF_C_INCLUDE_DIRS}
  PATH_SUFFIXES include)
find_library(NetCDF_C_LIBRARY NAMES netcdf netcdf_mpi
  HINTS ${NetCDF_C_ROOT} ENV NetCDF_C_ROOT ${PC_NETCDF_C_LIBRARY_DIRS}
  PATH_SUFFIXES lib lib64)

set(NetCDF_C_FOUND FALSE)
if(NetCDF_C_INCLUDE_DIR AND NetCDF_C_LIBRARY)
  set(NetCDF_C_FOUND TRUE)
endif()

set(NetCDF_Fortran_FOUND FALSE)
if(Fortran IN_LIST NetCDF_FIND_COMPONENTS)
  if(PkgConfig_FOUND)
    pkg_check_modules(PC_NETCDF_FORTRAN QUIET netcdf-fortran)
    pkg_get_variable(_netcdf_fortran_module_dir netcdf-fortran fmoddir)
  endif()

  find_path(NetCDF_Fortran_INCLUDE_DIR NAMES netcdf.mod
    HINTS ${NetCDF_Fortran_ROOT} ENV NetCDF_Fortran_ROOT
          ${_netcdf_fortran_module_dir} ${PC_NETCDF_FORTRAN_INCLUDE_DIRS}
    PATH_SUFFIXES include)
  find_library(NetCDF_Fortran_LIBRARY NAMES netcdff
    HINTS ${NetCDF_Fortran_ROOT} ENV NetCDF_Fortran_ROOT
          ${PC_NETCDF_FORTRAN_LIBRARY_DIRS}
    PATH_SUFFIXES lib lib64)

  if(NetCDF_C_FOUND AND NetCDF_Fortran_INCLUDE_DIR AND NetCDF_Fortran_LIBRARY)
    set(NetCDF_Fortran_FOUND TRUE)
  endif()
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(NetCDF
  REQUIRED_VARS NetCDF_C_INCLUDE_DIR NetCDF_C_LIBRARY
  HANDLE_COMPONENTS)

if(NetCDF_FOUND AND NOT TARGET NetCDF::C)
  add_library(NetCDF::C UNKNOWN IMPORTED)
  set_target_properties(NetCDF::C PROPERTIES
    IMPORTED_LOCATION "${NetCDF_C_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${NetCDF_C_INCLUDE_DIR}")
endif()

if(NetCDF_FOUND AND NetCDF_Fortran_FOUND AND NOT TARGET NetCDF::Fortran)
  add_library(NetCDF::Fortran UNKNOWN IMPORTED)
  set_target_properties(NetCDF::Fortran PROPERTIES
    IMPORTED_LOCATION "${NetCDF_Fortran_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${NetCDF_Fortran_INCLUDE_DIR}"
    INTERFACE_LINK_LIBRARIES NetCDF::C)
endif()

mark_as_advanced(NetCDF_C_INCLUDE_DIR NetCDF_C_LIBRARY
  NetCDF_Fortran_INCLUDE_DIR NetCDF_Fortran_LIBRARY)
