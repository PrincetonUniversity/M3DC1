! Per-rank OpenMP policy and optional NVPL thread control.
module m3dc1_thread_config
#ifdef _OPENMP
  use omp_lib, only: omp_get_max_threads
#endif
  implicit none
  private
  integer, save :: init_threads = 1, wall_threads = 1
  logical, save :: configured = .false., init_override = .false.
  public :: initialize_thread_config, get_init_threads, get_wall_threads
  public :: init_threads_overridden, blas_serial_begin, blas_serial_end
contains
  subroutine initialize_thread_config()
    integer :: status, value
    character(len=32) :: setting
!$omp critical(m3dc1_thread_config_lock)
    if(.not.configured) then
#ifdef _OPENMP
       init_threads = omp_get_max_threads()
       call get_environment_variable('M3DC1_INIT_OMP_THREADS',setting,status=status)
       init_override = status.eq.0
       if(init_override) then
          value = 1
          read(setting,*,iostat=status) value
          if(status.ne.0 .or. value.lt.1) value = 1
          init_threads = value
       endif
       wall_threads = init_threads
       call get_environment_variable('M3DC1_WALL_OMP_THREADS',setting,status=status)
       if(status.eq.0) then
          value = 1
          read(setting,*,iostat=status) value
          if(status.ne.0 .or. value.lt.1) value = 1
          wall_threads = value
       endif
#endif
       configured = .true.
    endif
!$omp end critical(m3dc1_thread_config_lock)
  end subroutine initialize_thread_config

  integer function get_init_threads() result(n)
    if(.not.configured) call initialize_thread_config()
    n = init_threads
  end function get_init_threads

  integer function get_wall_threads() result(n)
    if(.not.configured) call initialize_thread_config()
    n = wall_threads
  end function get_wall_threads

  logical function init_threads_overridden() result(overridden)
    if(.not.configured) call initialize_thread_config()
    overridden = init_override
  end function init_threads_overridden

  subroutine blas_serial_begin()
    call nvpl_blas_set_num_threads(1)
  end subroutine blas_serial_begin

  subroutine blas_serial_end(nthreads)
    integer, intent(in), optional :: nthreads
    integer :: n
    n = get_init_threads()
    if(present(nthreads)) n = nthreads
    call nvpl_blas_set_num_threads(n)
  end subroutine blas_serial_end
end module m3dc1_thread_config
