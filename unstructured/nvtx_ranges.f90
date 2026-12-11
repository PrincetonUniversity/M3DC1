! Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES. All rights reserved.

module nvtx_ranges
  use iso_c_binding, only: c_char, c_null_char
  implicit none
  private
  public :: nvtx_push, nvtx_pop

  interface
     subroutine m3dc1_nvtx_push(name) bind(C)
       import c_char
       character(kind=c_char), intent(in) :: name(*)
     end subroutine m3dc1_nvtx_push
     subroutine m3dc1_nvtx_pop() bind(C)
     end subroutine m3dc1_nvtx_pop
  end interface

contains

  subroutine nvtx_push(name)
    character(len=*), intent(in) :: name
    call m3dc1_nvtx_push(trim(name)//c_null_char)
  end subroutine nvtx_push

  subroutine nvtx_pop()
    call m3dc1_nvtx_pop()
  end subroutine nvtx_pop
end module nvtx_ranges
