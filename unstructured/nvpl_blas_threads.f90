! Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES. All rights reserved.

! Keep the NVPL threading calls optional for builds that do not use NVPL.
subroutine nvpl_blas_set_num_threads(nthreads)
  use iso_c_binding, only: c_int
  implicit none

  integer, intent(in) :: nthreads

  interface
     subroutine m3dc1_nvpl_blas_set_num_threads(n) bind(C)
       import c_int
       integer(c_int), value :: n
     end subroutine m3dc1_nvpl_blas_set_num_threads
  end interface

  call m3dc1_nvpl_blas_set_num_threads(int(nthreads,c_int))
end subroutine nvpl_blas_set_num_threads
