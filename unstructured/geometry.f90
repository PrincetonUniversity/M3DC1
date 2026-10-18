! This module provides routines for defining the stellarator geometry,
! specifically, the logical to physical coordinate transformation.
module geometry
  use mesh_mod
  use basic
  use matrix_mod
  use field
  use arrays 
  implicit none

#ifdef USEST
 
contains

  subroutine calc_geometry
    use sparse
    use m3dc1_nint
    use boundary_conditions
    use m3dc1_omp

    implicit none
    type(matrix_type) :: st_matrix 
    integer :: itri, numelms, ier
    integer :: inode, numnodes, ibegin, iend, islot
    integer :: init_threads, env_status, batch_size
    character(len=16) :: thread_setting
    real :: hyper_fac, compute_wall, insert_wall, wall_start, phase_start
    vectype, dimension(dofs_per_element) :: rst_dofs, zst_dofs
    vectype, dimension(dofs_per_element, dofs_per_element) :: mat_dofs
    vectype, allocatable :: rst_buffer(:,:), zst_buffer(:,:), mat_buffer(:,:,:)

    ! Define coordinate mappings to be solved for 
    call create_field(rst)
    call create_field(zst)

    ! Create a matrix for solving geometry 
    call set_matrix_index(st_matrix, st_mat_index)
#ifdef _OPENMP
    if(myrank.eq.0 .and. itimer.eq.1) phase_start = geometry_wall_time()
#endif
    call create_mat(st_matrix, 1, 1, icomplex, 1)
#ifdef _OPENMP
    if(myrank.eq.0 .and. itimer.eq.1) &
         print *, '  GEOMETRY CREATE WALL ', geometry_wall_time()-phase_start
#endif

    numelms = local_elements()

    init_threads = 1
#ifdef _OPENMP
    init_threads = omp_get_max_threads()
    call get_environment_variable('M3DC1_INIT_OMP_THREADS',thread_setting,status=env_status)
    if(env_status.eq.0) then
      read(thread_setting,*,iostat=env_status) init_threads
      if(env_status.ne.0 .or. init_threads.lt.1) init_threads = 1
    endif
#endif

    if(init_threads.gt.1 .and. numelms.gt.0) then
      compute_wall = 0.
      insert_wall = 0.
      ! Set the rank-wide coefficients once before workers evaluate elements.
      if(ihypdx.eq.0) then
        hyper_fac = 1.
      else
        hyper_fac = deex**ihypdx
      endif
      hypf = hyper*hyper_fac
      hypi = hyperi*hyper_fac
      hypv = hyperv*hyper_fac
      hypc = hyperc*hyper_fac
      hypp = hyperp*hyper_fac

      batch_size = min(numelms,512)
      allocate(rst_buffer(dofs_per_element,batch_size))
      allocate(zst_buffer(dofs_per_element,batch_size))
      allocate(mat_buffer(dofs_per_element,dofs_per_element,batch_size))
      call nvpl_blas_set_num_threads(1)
      do ibegin=1,numelms,batch_size
        iend = min(numelms,ibegin+batch_size-1)
#ifdef _OPENMP
        if(myrank.eq.0 .and. itimer.eq.1) wall_start = geometry_wall_time()
#endif
!$omp parallel do num_threads(init_threads) schedule(dynamic,1) default(shared) &
!$omp private(itri,islot)
        do itri=ibegin,iend
          islot = itri-ibegin+1
          call geometry_element(itri,.true.,rst_buffer(:,islot), &
               zst_buffer(:,islot),mat_buffer(:,:,islot))
        enddo
!$omp end parallel do
#ifdef _OPENMP
        if(myrank.eq.0 .and. itimer.eq.1) then
          compute_wall = compute_wall + geometry_wall_time()-wall_start
          wall_start = geometry_wall_time()
        endif
#endif
        ! Preserve original ADD_VALUES element and vector insertion order.
        do itri=ibegin,iend
          islot = itri-ibegin+1
          call vector_insert_block(rst%vec,itri,1,rst_buffer(:,islot),VEC_ADD)
          call vector_insert_block(zst%vec,itri,1,zst_buffer(:,islot),VEC_ADD)
          call insert_block(st_matrix,itri,1,1,mat_buffer(:,:,islot),MAT_ADD)
        enddo
#ifdef _OPENMP
        if(myrank.eq.0 .and. itimer.eq.1) &
             insert_wall = insert_wall + geometry_wall_time()-wall_start
#endif
      enddo
      call nvpl_blas_set_num_threads(init_threads)
      if(myrank.eq.0 .and. itimer.eq.1) then
        print *, '  GEOMETRY ELEMENT COMPUTE WALL ', compute_wall
        print *, '  GEOMETRY ELEMENT INSERT WALL ', insert_wall
      endif
      deallocate(rst_buffer,zst_buffer,mat_buffer)
    else
      do itri=1,numelms
        call geometry_element(itri,.false.,rst_dofs,zst_dofs,mat_dofs)
        call vector_insert_block(rst%vec,itri,1,rst_dofs,VEC_ADD)
        call vector_insert_block(zst%vec,itri,1,zst_dofs,VEC_ADD)
        call insert_block(st_matrix,itri,1,1,mat_dofs,MAT_ADD)
      enddo
    endif
    if(myrank.eq.0 .and. iprint.ge.2) print *, "finalizing matrix"

    if(myrank.eq.0 .and. itimer.eq.1) phase_start = geometry_wall_time()
    call finalize(st_matrix)
    if(myrank.eq.0 .and. itimer.eq.1) &
         print *, '  GEOMETRY FINALIZE WALL ', geometry_wall_time()-phase_start

    if(myrank.eq.0 .and. itimer.eq.1) phase_start = geometry_wall_time()
    call sum_shared(rst%vec)
    call sum_shared(zst%vec)
    if(myrank.eq.0 .and. itimer.eq.1) &
         print *, '  GEOMETRY SUM SHARED WALL ', geometry_wall_time()-phase_start
    if(myrank.eq.0 .and. iprint.ge.2) print *, "calculating geometry"
    if(myrank.eq.0 .and. itimer.eq.1) phase_start = geometry_wall_time()
    call newsolve(st_matrix,rst%vec,ier)
    call newsolve(st_matrix,zst%vec,ier)
    if(myrank.eq.0 .and. itimer.eq.1) &
         print *, '  GEOMETRY SOLVES WALL ', geometry_wall_time()-phase_start
    if(myrank.eq.0 .and. iprint.ge.2) print *, "geometry calculated"

    if(myrank.eq.0 .and. itimer.eq.1) phase_start = geometry_wall_time()
    call destroy_mat(st_matrix)
    if(myrank.eq.0 .and. itimer.eq.1) &
         print *, '  GEOMETRY DESTROY WALL ', geometry_wall_time()-phase_start

    if (ilog.eq.1) then
      ! populate rstnode & zstnode arrays
      if(myrank.eq.0 .and. itimer.eq.1) phase_start = geometry_wall_time()
      numnodes = local_nodes()
      allocate(rstnode(dofs_per_node, numnodes))
      allocate(zstnode(dofs_per_node, numnodes))
      do inode=1,numnodes
        call get_node_data(rst, inode, rstnode(:,inode), .false.)
        call get_node_data(zst, inode, zstnode(:,inode), .false.)
      end do
      if(myrank.eq.0 .and. itimer.eq.1) &
           print *, '  GEOMETRY NODE EXTRACTION WALL ', geometry_wall_time()-phase_start
!      call l2p_matrix(l2p,numnodes)
!      call p2l_matrix(p2l,numnodes)
!      mat = matmul(l2p,p2l)
!      if(myrank.eq.0 .and. iprint.ge.2) print *, 'l2p', l2p 
!      if(myrank.eq.0 .and. iprint.ge.2) print *, 'p2l',p2l 
!      if(myrank.eq.0 .and. iprint.ge.2) print *, 'mat',mat 
      ! set ilog = 2 to recalculate logical basis 
      ilog = 2
    else if (ilog.eq.2) then
      ! set ilog = 0, use physical basis from now on
      ilog = 0
    end if
    if(myrank.eq.0 .and. iprint.ge.2) print *, "ilog =", ilog

  end subroutine calc_geometry

  subroutine geometry_element(itri,skip_hyper_update,rst_dofs,zst_dofs,mat_dofs)
    use m3dc1_nint
    implicit none
    integer, intent(in) :: itri
    logical, intent(in) :: skip_hyper_update
    vectype, intent(out) :: rst_dofs(dofs_per_element), zst_dofs(dofs_per_element)
    vectype, intent(out) :: mat_dofs(dofs_per_element,dofs_per_element)

    call define_element_quadrature(itri,int_pts_main,int_pts_tor)
    call define_fields(itri,0,1,0,skip_hyper_update=skip_hyper_update)
    if(igeometry.eq.1) then
      call physical_geometry(rst79(:,OP_1),zst79(:,OP_1),x_79,phi_79,z_79)
    else
      rst79(:,OP_1) = x_79
      zst79(:,OP_1) = z_79
    endif
    rst_dofs = intx2(must79(:,:,OP_1),rst79(:,OP_1))
    zst_dofs = intx2(must79(:,:,OP_1),zst79(:,OP_1))
    mat_dofs = intxx2(mu79(:,:,OP_1),nu79(:,:,OP_1))
  end subroutine geometry_element

  real function geometry_wall_time()
    implicit none
    integer(kind=8) :: count, rate
    call system_clock(count,rate)
    geometry_wall_time = real(count)/real(rate)
  end function geometry_wall_time

  subroutine destroy_geometry
    implicit none

    call destroy_field(rst)
    call destroy_field(zst)
    if (igeometry.eq.1) then
      deallocate(rstnode)
      deallocate(zstnode)
    end if 
  end subroutine destroy_geometry

  ! set Dirichlet BC for solving Laplace equation 
  subroutine boundary_geometry(rst, zst, mat)
    use boundary_conditions
    implicit none
    
    type(vector_type) :: rst, zst
    type(matrix_type), optional :: mat
    
    integer :: i, izone, izonedim, numnodes, icounter_t
    real :: normal(2), curv(3), x, z, phi
    logical :: is_boundary
    vectype, dimension(dofs_per_node) :: rtemp, ztemp
    
    integer :: ibegin
    
    if(myrank.eq.0 .and. iprint.ge.2) print *, "boundary_geometry called"
    
    numnodes = owned_nodes()
    do icounter_t=1,numnodes
       i = nodes_owned(icounter_t)
       
       call boundary_node(i,is_boundary,izone,izonedim,normal,curv,x,phi,z, &
            BOUND_FIRSTWALL)
       if(.not.is_boundary) cycle
       
       ibegin = node_index(rst, i, 1)
       rtemp = 0.
       ztemp = 0.
       call get_boundary_geometry(rtemp,ztemp,x,phi,z) 
       call set_dirichlet_bc(ibegin,rst,rtemp,normal,curv,izonedim,mat)
       ! do not pass mat on the second call 
       call set_dirichlet_bc(ibegin,zst,ztemp,normal,curv,izonedim) 
    end do
  end subroutine boundary_geometry

  ! specify geometry of boundary
  subroutine get_boundary_geometry(rout, zout, x, phi, z)
    implicit none

    real, intent(in) :: x, phi, z
    vectype, intent(out), dimension(dofs_per_node) :: rout, zout 
    real :: theta

    theta = atan2(z - zzero, x - xzero)
    rout(1) = x 
    rout(2) = 1. 
    zout(1) = z 
    zout(3) = 1.

  end subroutine get_boundary_geometry

  ! Calculate rst and zst given x, phi, z 
!  subroutine prescribe_geometry(rout, zout, x, phi, z)
!    implicit none
!
!    real, intent(in), dimension(MAX_PTS) :: x, phi, z
!    vectype, intent(out), dimension(MAX_PTS) :: rout, zout 
!    !real, dimension(MAX_PTS) :: r, theta
!    integer :: i
    
!    do i=1, MAX_PTS
!      call physical_geometry(rout(i), zout(i), x(i), phi(i), z(i))
!    enddo
!  end subroutine prescribe_geometry
  
#endif
end module geometry 
