cmake_minimum_required(VERSION 3.19)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  project(m3dc1_cudss LANGUAGES C CXX CUDA)
  list(APPEND CMAKE_MODULE_PATH
    "${CMAKE_CURRENT_LIST_DIR}/../cmake"
    "${CMAKE_CURRENT_LIST_DIR}/../m3dc1_scorec/cmake")
  find_package(PETSc MODULE REQUIRED)

  if(NOT DEFINED ENABLE_CUDSS AND NOT DEFINED ENABLE_CUDSS_MG)
    set(ENABLE_CUDSS ON)
    set(ENABLE_CUDSS_MG ON)
  endif()
  option(ENABLE_COMPLEX "Use complex scalars (must match PETSc)" OFF)
else()
  set(ENABLE_COMPLEX "${M3DC1_ENABLE_COMPLEX}")
endif()

find_package(CUDAToolkit REQUIRED)
find_package(MPI REQUIRED COMPONENTS C)
find_package(cudss CONFIG REQUIRED)
if(cudss_VERSION VERSION_LESS 0.8)
  message(FATAL_ERROR "cuDSS 0.8 or newer is required; found ${cudss_VERSION}")
endif()
find_package(NCCL MODULE REQUIRED)

function(add_cudss_solver target source)
  add_library(${target} STATIC ${source} src/cudss_block.cu)
  target_include_directories(${target} PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src")
  target_compile_definitions(${target} PRIVATE CUDSS_NO_MAIN)
  set_target_properties(${target} PROPERTIES POSITION_INDEPENDENT_CODE ON)

  if(ENABLE_COMPLEX)
    target_compile_definitions(${target} PUBLIC CUDSS_BLOCK_COMPLEX)
    set_target_properties(${target} PROPERTIES OUTPUT_NAME "${target}_complex")
  endif()

  target_link_libraries(${target}
    PUBLIC PETSc::PETSc MPI::MPI_C CUDA::cudart
    PRIVATE cudss NCCL::nccl CUDA::cusparse CUDA::cublas)
  install(TARGETS ${target} ARCHIVE DESTINATION lib)
endfunction()

if(ENABLE_CUDSS)
  add_cudss_solver(m3dc1_cudss src/petsc_cudss_solve.c)
endif()
if(ENABLE_CUDSS_MG)
  add_cudss_solver(m3dc1_cudss_mg src/petsc_cudss_solve_mg.c)
endif()
install(FILES src/petsc_cudss_solve.h src/cudss_block.h DESTINATION include)
