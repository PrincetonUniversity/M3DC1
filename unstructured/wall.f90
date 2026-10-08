! This module provides routines for defining the wall_dist field.
! wall_dist is a field representing the approximate distance to the
! inner wall.  wall_dist = 0 at the inner wall, and grad(wall_dist)
! gives the inward normal gradient at the inner wall.
module wall
  implicit none

contains

  subroutine calc_wall_dist
    use basic
    use m3dc1_omp
    use arrays
    use sparse
    use mesh_mod
    use m3dc1_nint
    use matrix_mod
    use field
    use boundary_conditions

    implicit none

    type(matrix_type) :: wall_matrix
    integer :: itri, numelms, ibound, ier, init_threads, env_status
    character(len=16) :: thread_setting
    vectype, dimension(dofs_per_element, dofs_per_element) :: mat_dofs
    vectype, allocatable :: element_mats(:,:,:)

    call set_matrix_index(wall_matrix, wall_mat_index)
    call create_mat(wall_matrix, 1, 1, icomplex, 1)

if (ispradapt .eq. 1) then
    call create_field(wall_dist, "wall_dist")
else
    call create_field(wall_dist)
endif
    wall_dist = 0.

    ibound = ior(BOUNDARY_DIRICHLET,BOUNDARY_NEUMANN)

    numelms = local_elements()
    allocate(element_mats(dofs_per_element,dofs_per_element,numelms))
    init_threads = 1
#ifdef _OPENMP
    init_threads = omp_get_max_threads()
#endif
    call get_environment_variable('M3DC1_INIT_OMP_THREADS',thread_setting,status=env_status)
    if(env_status.eq.0) then
       read(thread_setting,*,iostat=env_status) init_threads
       if(env_status.ne.0 .or. init_threads.lt.1) init_threads = 1
    endif
    call get_environment_variable('M3DC1_WALL_OMP_THREADS',thread_setting,status=env_status)
    if(env_status.eq.0) then
       read(thread_setting,*,iostat=env_status) init_threads
       if(env_status.ne.0 .or. init_threads.lt.1) init_threads = 1
    endif
    if(numelms.gt.0) then
       call define_element_quadrature(1,int_pts_main,5)
       call define_fields(1,0,1,0)
    endif

    call nvpl_blas_set_num_threads(1)
!$omp parallel do num_threads(init_threads) schedule(static) default(shared) &
!$omp private(itri,mat_dofs)
    do itri=1, numelms
       call define_element_quadrature(itri,int_pts_main,5)
       call define_fields(itri,0,1,0,skip_hyper_update=.true.)

       mat_dofs = intxx3(mu79(:,:,OP_GS),nu79(:,:,OP_GS),ri_79)

       element_mats(:,:,itri) = mat_dofs
    end do
!$omp end parallel do
    call nvpl_blas_set_num_threads(init_threads)

    do itri=1,numelms
       call apply_boundary_mask(itri, ibound, element_mats(:,:,itri), tags=BOUND_FIRSTWALL)
       call insert_block(wall_matrix, itri, 1, 1, element_mats(:,:,itri), MAT_ADD)
    enddo
    deallocate(element_mats)

    call boundary_wall_dist(wall_dist%vec, wall_matrix)
    call finalize(wall_matrix)
    
    call newsolve(wall_matrix,wall_dist%vec,ier)

    call destroy_mat(wall_matrix)

  end subroutine calc_wall_dist

  subroutine destroy_wall_dist
    use arrays

    implicit none

    call destroy_field(wall_dist)
  end subroutine destroy_wall_dist


  subroutine boundary_wall_dist(rhs, mat)
    use basic
    use field
    use arrays
    use matrix_mod
    use boundary_conditions
    implicit none
    
    type(vector_type) :: rhs
    type(matrix_type), optional :: mat
    
    integer :: i, izone, izonedim, numnodes, icounter_t
    real :: normal(2), curv(3), x, z, phi

    logical :: is_boundary
    vectype, dimension(dofs_per_node) :: temp, temp1
    
    integer :: index
    
    if(myrank.eq.0 .and. iprint.ge.2) print *, "boundary_wall_dist called"
    
    numnodes = owned_nodes()
    do icounter_t=1,numnodes
       i = nodes_owned(icounter_t)
       index = node_index(rhs, i, 1)
       
       call boundary_node(i,is_boundary,izone,izonedim,normal,curv,x,phi,z, &
            BOUND_FIRSTWALL)
       if(.not.is_boundary) cycle
       
       temp = 0.
!       temp(2) = -normal(1)
!       temp(3) = -normal(2)
       temp(2) = -1.
       call rotate_dofs(temp, temp1, normal, curv, -1)
       temp = temp1

       call set_dirichlet_bc(index,rhs,temp,normal,curv,izonedim,mat)
       call set_normal_bc(index,rhs,temp,normal,curv,izonedim,mat)
    end do
  end subroutine boundary_wall_dist
  
end module wall
