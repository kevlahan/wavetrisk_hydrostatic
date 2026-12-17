module coarse_grid_mod
  ! Routines for generating coarsest grid using Xu (2006) Laplacian algorithm or by reading Heikes and Randall (1995) grids
  !
  ! Xu (Int J Comput J , 16(1), 75-93 2006) produces a spherical triangulation that is optimal for the Laplace-Beltrami operator in
  ! the sense that the approximation of the discrete mean curvature is exact and the error of the Laplace-Beltrami operator is minimal.
  !
  ! Heikes and Randall (Monthly Weather Rev 123, 1881-1887) provides spherical triangulations that are consistent for the Laplace and
  ! flux-divergence operators on the sphere. Laplace, Jacobian and flux-divergence operators have approximately second-order accuracy
  !
  ! Both schemes produce grids with similar l2 errors for the mis-match between the midpoints of primal and dual grid edges, but
  ! the linf error is smaller for the Heikes and Randall scheme.

  use kind_mod,   only : dp
  use iso_fortran_env, only : int64
  use shared_mod, only : ROOT_LEVEL, N_GLO_DOMAIN
  use patch_mod,  only : PATCH_SIZE
  use shared_mod, only : BDRY_THICKNESS, Coord, DOMAIN_LEVEL, EDGE, N_BDRY, N_ICOSAH_LOZENGE, &
       N_SUB_DOM, N_SUB_DOM_PER_DIM, PATCH_LEVEL, nghb_pt, NONE, ORIGIN, &
       RT, DG, UP, LORT, UPLT, TRIAG, SOUTHWEST, level_end, level_start, min_level, grid_type, z_null, theta_grid, dx_avg
  
  use arch_mod,       only : abort_run, barrier, loc_id, n_process, owner, rank
  use comm_mod,       only : get_coord, set_coord
  use comm_mpi_mod,   only : comm_nodes3_mpi, sum_real, sync_max_real
  use domain_mod,     only : Domain, get_offs_domain, grid, idx, idx2, root_below_len, root_below_triarea
  use domain_ops_mod, only : apply_onescale, apply_onescale2
  use geom_mod,       only : dist, init_Coord, inner, mid_pt, norm, number_hex, project_on_sphere, vector
  use init_mod,       only : ccentre, ccentre_penta, check_grid, midpt

  use coord_arithmetic_mod
  
  implicit none

  private
  public :: read_optim_grid, read_root_coords, read_root_halo, read_root_weights, smooth_Xu, update_geom_check_grid, zrotate
  public :: read_root_halo_geometry
  
  integer                                  :: next_fid = 100
  integer,     dimension(2,4), parameter   :: HR_offs = reshape ( [0,0, 1,0, 1,1, 0,1], [2,4] ) 
  real(dp)                                 :: dx_coarse, linf_err, l2_err, linf_err_loc, l2_err_loc
  type(coord), dimension(:,:), allocatable :: new_node

  
contains

  
  subroutine read_optim_grid  
    ! Reads in optimized grid from directory grids
    ! Need to provide a symbolic link to grids directory in working directory
    
    implicit none
    
    integer        :: d_glo, d_HR, d_sub, fid, loz, p, r
    integer        :: offs(N_BDRY+1)
    integer        :: dims(2,N_BDRY+1)
    character(999) :: filename

    dx_coarse = dx_avg (ROOT_LEVEL) ! average edge lengths

    ! Initial error
    call grid_error
    if (rank == 0) then
       write (6,'(a)') '-------------------------------------------------------&
            &---------------------------------------------------------------------------'
       write (6,'(a,2(es8.2,a))') 'Grid quality of non-optimized grid  = ', linf_err, ' (linf) ', l2_err, ' (l2)'

    end if

    ! Read optimized grid
    fid = get_fid()
    if (level_start /= level_end) then
       write (0,'(i2,1x,i2)') level_end, level_start
       write (0,'(a)') "Reading optimized vertices for level_start not equal to level_end not implemented"
       return
    end if

    do r = 1, n_process

       if (r /= rank+1) then ! read only if our turn, otherwise wait at barrier
          call barrier
          cycle 
       end if

       write (filename, '(a,a,a,i3.3)')  "grids/", trim (grid_type), "_WT_", ROOT_LEVEL
       open (unit = fid, file = trim(filename), status = "old", form = "formatted", access = "stream", action = "read")

       p = 1
       do d_HR = 1, N_ICOSAH_LOZENGE
          loz = dom_id_from_HR_id (d_HR)
          do d_sub = 1, N_SUB_DOM
             d_glo = loz * N_SUB_DOM + sub_dom_id_from_HR_sub_id (d_sub)
             if (owner(d_glo+1) == rank) call get_offs_Domain (grid(loc_id(d_glo+1)+1), p, offs, dims)
             
             call coord_from_file (d_glo, PATCH_LEVEL, fid, offs, dims, [ 0, 0])
          end do
       end do
       close (fid)
    end do

    call update_geom_check_grid

    ! Final error
    call grid_error
    if (rank == 0) then
       write (6,'(a,a,a,2(es8.2,a))') 'Grid quality of ', trim (filename), ' = ', linf_err, ' (linf) ', l2_err, ' (l2)'
       write (6,'(a)') '(relative distance between midpoints of primal and dual grid edges compared to average edge length)'
       write (6,'(a)') '-------------------------------------------------------&
            &---------------------------------------------------------------------------'
    end if
  end subroutine read_optim_grid


  subroutine read_root_coords
    ! Root node coordinates when the root is the coarsest computational level (ROOT_LEVEL == MIN_LEVEL).
    ! They are the coordinates of the legacy grid (ROOT_LEVEL = MIN_LEVEL-1) at MIN_LEVEL, read bit for bit:
    ! they are neither rotated nor projected again.
    implicit none

    call read_root_file (1)
  end subroutine read_root_coords


  subroutine read_root_halo
    ! Halo node coordinates of the root patches as the legacy grid has them. Legacy creates its MIN_LEVEL nodes
    ! by refinement within each of its Domains, so near the poles and pentagons its halo nodes are not those of
    ! the neighbouring interior. Must be called after the last exchange of node coordinates, which it overrides.
    implicit none

    call read_root_file (3)
  end subroutine read_root_halo


  subroutine read_root_weights
    ! Static wavelet weights at the root (overlap areas and outer velocity interpolation weights) when the root
    ! is the coarsest computational level. Legacy computes them from the geometry of the level below.
    ! Must be called after init_wavelets.
    implicit none

    call read_root_file (2)
  end subroutine read_root_weights


  subroutine read_root_halo_geometry
    ! Legacy derived geometry and weights in the root-level halo (positions that are interior cells of sibling
    ! patches in the legacy grid have values computed there, not in a halo)
    implicit none
    call read_root_file (4)
  end subroutine read_root_halo_geometry


  subroutine read_root_file (part)
    ! File grids/<grid_type>_root_J<ROOT_LEVEL>_D<N_GLO_DOMAIN>.bin (stream, native float64), written by tools/j5_root:
    !   header: int32 version, ROOT_LEVEL, N_GLO_DOMAIN, PATCH_SIZE; float64 theta_grid
    !   section 1, for each Domain (global id), j = 0..PATCH_SIZE-1, i = 0..PATCH_SIZE-1:
    !      node x, y, z, overl_areas a(1:4), split(1:2), I_u_wgt enc(1:9)
    !   section 2, for each Domain, j and i = -BDRY_THICKNESS..PATCH_SIZE+BDRY_THICKNESS-1:
    !      node x, y, z
    !   section 3, for each Domain, at the level below its root (block of nodes 0..1, local coordinates):
    !      len(e, i, j), j = 0..2, i = 0..2, e = 1..EDGE; triarea(t, i, j), j = 0..1, i = 0..1, t = 1..TRIAG
    !   section 4, for each Domain, j and i = -BDRY_THICKNESS..PATCH_SIZE+BDRY_THICKNESS-1:
    !      midpt (EDGE x 3), ccentre (TRIAG x 3), len, pedlen (EDGE), triarea, coriolis (TRIAG),
    !      areas part(6), hex_inv, overl_areas a(4), split(2), I_u_wgt enc(9)
    ! part = 1: interior node coordinates, 2: interior weights and section 3, 3: halo node coordinates,
    !        4: halo geometry and weights (except at storage shared by several halo positions, which keeps its value)
    implicit none
    integer, intent(in) :: part

    integer, parameter :: VERSION = 4, NREC = 18, NB = PATCH_SIZE + 2*BDRY_THICKNESS, NBELOW = 35, NG4 = 47
    integer(8), parameter :: HEADER_BYTES = 24

    integer        :: d, d_glo, e, fid, hdr(4), i, id, j, r, t
    integer(8)     :: pos
    integer        :: offs(N_BDRY+1)
    integer        :: dims(2,N_BDRY+1)
    integer        :: visits(-BDRY_THICKNESS:PATCH_SIZE+BDRY_THICKNESS-1,-BDRY_THICKNESS:PATCH_SIZE+BDRY_THICKNESS-1)
    real(dp)       :: rec(NREC), theta_file, h(NG4)
    real(dp)       :: below(NBELOW)
    character(999) :: filename

    write (filename, '(a,a,a,i2.2,a,i4.4,a)') "grids/", trim (grid_type), "_root_J", ROOT_LEVEL, "_D", N_GLO_DOMAIN, ".bin"

    if (part == 2) then
       if (allocated (root_below_len))     deallocate (root_below_len)
       if (allocated (root_below_triarea)) deallocate (root_below_triarea)
       allocate (root_below_len(EDGE,0:2,0:2,size(grid)), root_below_triarea(TRIAG,0:1,0:1,size(grid)))
    end if

    fid = get_fid ()
    do r = 1, n_process
       if (r /= rank+1) then ! read only if our turn, otherwise wait at barrier
          call barrier
          cycle
       end if

       open (unit = fid, file = trim (filename), status = "old", form = "unformatted", access = "stream", action = "read")
       read (fid) hdr, theta_file
       ! theta must match bit for bit (compared as bits: -Werror=compare-reals rejects a real comparison)
       if (any (hdr /= [VERSION, ROOT_LEVEL, N_GLO_DOMAIN, PATCH_SIZE]) .or. &
            transfer (theta_file, 0_int64) /= transfer (theta_grid, 0_int64)) then
          write (0,'(a)') "read_root_file: "//trim (filename)//" does not match this grid ... aborting"
          call abort_run
       end if

       do d_glo = 0, N_GLO_DOMAIN-1
          if (owner(d_glo+1) /= rank) cycle
          d = loc_id(d_glo+1) + 1
          call get_offs_Domain (grid(d), 1, offs, dims)
          if (part == 2) then
             pos = 1 + HEADER_BYTES + 8_8 * NREC * N_GLO_DOMAIN * PATCH_SIZE**2 + 8_8 * 3 * N_GLO_DOMAIN * NB**2 &
                  + 8_8 * NBELOW * d_glo
             read (fid, pos=pos) below
             root_below_len(:,:,:,d)     = reshape (below(1:27),  [EDGE,3,3])
             root_below_triarea(:,:,:,d) = reshape (below(28:35), [TRIAG,2,2])
          end if
          if (part == 4) then
             do j = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                do i = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                   visits(i,j) = count_storage (idx (i, j, offs, dims))
                end do
             end do
             do j = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                do i = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                   if (i >= 0 .and. i < PATCH_SIZE .and. j >= 0 .and. j < PATCH_SIZE) cycle
                   if (visits(i,j) /= 1) cycle
                   pos = 1 + HEADER_BYTES + 8_8 * NREC * N_GLO_DOMAIN * PATCH_SIZE**2 + 8_8 * 3 * N_GLO_DOMAIN * NB**2 &
                        + 8_8 * NBELOW * N_GLO_DOMAIN &
                        + 8_8 * NG4 * (int (d_glo, 8) * NB**2 + (j + BDRY_THICKNESS) * NB + i + BDRY_THICKNESS)
                   read (fid, pos=pos) h
                   id = idx (i, j, offs, dims)
                   associate (dom => grid(d))
                     do e = 0, EDGE-1
                        dom%midpt%elts(EDGE*id+e+1)%x = h(1+3*e)
                        dom%midpt%elts(EDGE*id+e+1)%y = h(2+3*e)
                        dom%midpt%elts(EDGE*id+e+1)%z = h(3+3*e)
                        dom%len%elts(EDGE*id+e+1)     = h(16+e)
                        dom%pedlen%elts(EDGE*id+e+1)  = h(19+e)
                     end do
                     do t = 0, TRIAG-1
                        dom%ccentre%elts(TRIAG*id+t+1)%x = h(10+3*t)
                        dom%ccentre%elts(TRIAG*id+t+1)%y = h(11+3*t)
                        dom%ccentre%elts(TRIAG*id+t+1)%z = h(12+3*t)
                        dom%triarea%elts(TRIAG*id+t+1)   = h(22+t)
                        dom%coriolis%elts(TRIAG*id+t+1)  = h(24+t)
                     end do
                     dom%areas%elts(id+1)%part          = h(26:31)
                     dom%areas%elts(id+1)%hex_inv       = h(32)
                     dom%overl_areas%elts(id+1)%a       = h(33:36)
                     dom%overl_areas%elts(id+1)%split   = h(37:38)
                     dom%I_u_wgt%elts(id+1)%enc         = h(39:47)
                   end associate
                end do
             end do
          else if (part == 3) then
             do j = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                do i = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
                   if (i >= 0 .and. i < PATCH_SIZE .and. j >= 0 .and. j < PATCH_SIZE) cycle
                   pos = 1 + HEADER_BYTES + 8_8 * NREC * N_GLO_DOMAIN * PATCH_SIZE**2 &
                        + 8_8 * 3 * (int (d_glo, 8) * NB**2 + (j + BDRY_THICKNESS) * NB + i + BDRY_THICKNESS)
                   read (fid, pos=pos) rec(1:3)
                   id = idx (i, j, offs, dims) + 1
                   grid(d)%node%elts(id)%x = rec(1)
                   grid(d)%node%elts(id)%y = rec(2)
                   grid(d)%node%elts(id)%z = rec(3)
                end do
             end do
          else
             do j = 0, PATCH_SIZE-1
                do i = 0, PATCH_SIZE-1
                   pos = 1 + HEADER_BYTES + 8_8 * NREC * (int (d_glo, 8) * PATCH_SIZE**2 + j * PATCH_SIZE + i)
                   read (fid, pos=pos) rec
                   id = idx (i, j, offs, dims) + 1
                   if (part == 2) then
                      grid(d)%overl_areas%elts(id)%a     = rec(4:7)
                      grid(d)%overl_areas%elts(id)%split = rec(8:9)
                      grid(d)%I_u_wgt%elts(id)%enc       = rec(10:18)
                   else
                      grid(d)%node%elts(id)%x = rec(1)
                      grid(d)%node%elts(id)%y = rec(2)
                      grid(d)%node%elts(id)%z = rec(3)
                   end if
                end do
             end do
          end if
       end do
       close (fid)
    end do
  contains
    integer function count_storage (id0)
      ! Number of positions of the root patch and its halo whose storage is node id0
      integer, intent(in) :: id0
      integer :: ii, jj
      count_storage = 0
      do jj = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
         do ii = -BDRY_THICKNESS, PATCH_SIZE+BDRY_THICKNESS-1
            if (idx (ii, jj, offs, dims) == id0) count_storage = count_storage + 1
         end do
      end do
    end function count_storage
  end subroutine read_root_file

  
  subroutine smooth_Xu
    
    implicit none
    
    real(dp) :: tol

    dx_coarse = dx_avg (ROOT_LEVEL)
    allocate (new_node(maxval(grid(:)%node%length), size(grid)))
    
    ! Initial error
    call grid_error
    if (rank == 0) then
       write (6,'(a)') '-------------------------------------------------------&
            &---------------------------------------------------------------------------'
       write (6,'(a,i2/)') 'Xu (2006) diffusion optimization of level ', level_end-1
       write (6,'(a,2(es8.2,a))') 'Grid quality before optimization = ', linf_err, ' (linf) ', l2_err, ' (l2)'
    end if

    tol = 1e-6_dp
    do while (linf_err > tol)
       linf_err_loc = 0.0_dp
       call apply_onescale (Xu_smooth_cpt,    ROOT_LEVEL, z_null, 0, 0)
       call apply_onescale (Xu_smooth_assign, ROOT_LEVEL, z_null, 0, 0)
       linf_err = sync_max_real (linf_err_loc)
       
       call update_geom_check_grid
    end do
  
    ! Final error
    call grid_error
    if (rank == 0) then
       write (6,'(a,2(es8.2,a))') 'Grid quality after optimization  = ', linf_err, ' (linf) ', l2_err, ' (l2)'
       write (6,'(a)') '(relative distance between midpoints of primal and dual grid edges compared to average edge length)'
       write (6,'(a,/)') '-------------------------------------------------&
            &----------------------------------------------------------------------'
    end if
    deallocate (new_node)

    ! Rotate grid
    call apply_onescale (rotate_grid, ROOT_LEVEL, z_null,  0, 0)
  end subroutine smooth_Xu

  
  recursive subroutine coord_from_file (d_glo, l, fid, offs, dims, ij0)
    
    implicit none

    integer, intent(in) :: d_glo, l, fid
    integer, intent(in) :: ij0(2)
    integer, intent(in) :: offs(N_BDRY+1)
    integer, intent(in) :: dims(2,N_BDRY+1)

    integer     :: d_loc, id, k
    integer     :: ij(2)
    type(Coord) :: node, node_rot

    d_loc = loc_id(d_glo+1)

    do k = 1, 4
       ij = ij0 + HR_offs(:,k)*2**(l-1)
       id = idx(ij(1), ij(2), offs, dims)

       if (l == 1) then
          read(fid,*) node

          call zrotate (node, node_rot, theta_grid)

          if (owner(d_glo+1) == rank) then
             grid(d_loc+1)%node%elts(id+1) = project_on_sphere (node_rot)
          end if
       else
          call coord_from_file (d_glo, l-1, fid, offs, dims, ij)
       end if
    end do
  end subroutine coord_from_file

  
  subroutine update_geom_check_grid
    
    implicit none
    
    integer :: d

    ! Communicate nodes
    call comm_nodes3_mpi (get_coord, set_coord)

    ! Update geometry
    call apply_onescale2 (ccentre, ROOT_LEVEL, z_null, -2, 1)
    do d = 1, size(grid)
       call ccentre_penta (grid(d), 1)
    end do
    call apply_onescale2 (midpt,   ROOT_LEVEL, z_null, -1, 2)

    ! Fix grid
    call apply_onescale2 (check_grid, ROOT_LEVEL, z_null,  0, 0)

    ! Communicate new nodes
    call comm_nodes3_mpi (get_coord, set_coord)   
  end subroutine update_geom_check_grid

  
  subroutine Xu_smooth_cpt (dom, i, j, zlev, offs, dims)
    ! Algorithm 1 of Xu (2006)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in) :: i, j, zlev
    integer,      intent(in) :: offs(N_BDRY+1)
    integer,      intent(in) :: dims(2,N_BDRY+1)
    
    integer     :: d, id, n
    real(dp)    :: alpha, beta, cosalpha, cosbeta
    type(Coord) :: s, p_i, p_ip, p_im, p_j, v1, v2
    
    d = dom%id + 1
    id = idx (i, j, offs, dims) + 1
    
    p_i = dom%node%elts(id)

    ! Do not move pentagon nodes 
    if (i == 0 .and. j == 0 .and. dom%penta(SOUTHWEST)) then 
       new_node(id,d) = p_i 
       return
    end if

    call init_Coord (s, 0.0_dp, 0.0_dp, 0.0_dp)
    
    do n = 1, 6 ! sum over hexagon vertices 
       p_j  = dom%node%elts(idx2(i, j, nghb_pt(:,n),                  offs, dims) + 1)
       p_ip = dom%node%elts(idx2(i, j, nghb_pt(:,modulo(n,   6) + 1), offs, dims) + 1)
       p_im = dom%node%elts(idx2(i, j, nghb_pt(:,modulo(n-2, 6) + 1), offs, dims) + 1)
       
       v1 = vector (p_im, p_j)
       v2 = vector (p_im, p_i)
       cosalpha = inner (v1, v2) / (norm (v1) * norm (v2))
       alpha = acos (cosalpha)
       
       v1 = vector (p_ip, p_j)
       v2 = vector (p_ip, p_i)
       cosbeta = inner (v1, v2) / (norm (v1) * norm (v2))
       beta  = acos (cosbeta)

       s = s + (1/tan(alpha) + 1/tan(beta)) * (p_i - p_j)
    end do

    new_node(id,d) = project_on_sphere (s)
  end subroutine Xu_smooth_cpt

  
  subroutine Xu_smooth_assign (dom, i, j, zlev, offs, dims)
    ! Update node position
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in) :: i, j, zlev
    integer,      intent(in) :: offs(N_BDRY+1)
    integer,      intent(in) :: dims(2,N_BDRY+1)
    
    integer :: d, id

    d  = dom%id + 1
    id = idx (i, j, offs, dims) + 1

    linf_err_loc = max (linf_err_loc, dist (dom%node%elts(id), new_node(id,d))/dx_coarse)

    dom%node%elts(id) = new_node(id,d)
  end subroutine Xu_smooth_assign

  
  subroutine rotate_grid (dom, i, j, zlev, offs, dims)
    ! Rotate entire grid
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in) :: i, j, zlev
    integer,      intent(in) :: offs(N_BDRY+1)
    integer,      intent(in) :: dims(2,N_BDRY+1)
    
    integer :: id

    id = idx (i, j, offs, dims) + 1

    call zrotate (dom%node%elts(id), dom%node%elts(id), theta_grid) 
  end subroutine rotate_grid

  
  subroutine check_d (dom, i, j, zlev, offs, dims)
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    
    integer                :: id, idS, idW
    real(dp), dimension(3) :: error

    id  = idx(i,   j,   offs, dims)
    idS = idx(i,   j-1, offs, dims)
    idW = idx(i-1, j,   offs, dims)

    error = [ &
         dist (dom%midpt%elts(EDGE*id+RT+1), mid_pt (dom%ccentre%elts(TRIAG*id +LORT+1), dom%ccentre%elts(TRIAG*idS+UPLT+1))), &
         dist (dom%midpt%elts(EDGE*id+DG+1), mid_pt (dom%ccentre%elts(TRIAG*id +LORT+1), dom%ccentre%elts(TRIAG*id +UPLT+1))), &
         dist (dom%midpt%elts(EDGE*id+UP+1), mid_pt (dom%ccentre%elts(TRIAG*idW+LORT+1), dom%ccentre%elts(TRIAG*id +UPLT+1)) ) ]

    linf_err_loc = max (linf_err_loc, maxval (error))
    l2_err_loc = l2_err_loc + sum (error**2)
  end subroutine check_d
  
  function dom_id_from_HR_id (d_HR) result(val)
    ! d_HR: lozenge id as used by Heikes & Randall (starts from 1)
    ! results: domain id (starts from 0)
    
    implicit none
    
    integer, intent(in) :: d_HR
    integer             :: val

    val = modulo (d_HR, 2) * 5 + modulo (d_HR/2 - 1, 5)
  end function dom_id_from_HR_id

  function sub_dom_id_from_HR_sub_id (sub_id) result(val)
    ! sub_id: lozenge sub id as used by Heikes & Randall (starts from 1)
    ! results: sub domain id (starts from 0)

    implicit none

    integer, intent(in) :: sub_id
    integer             :: val

    integer :: id, i, j, halv_sub_dom, l, jdiv, idiv

    i = 0
    j = 0
    id = sub_id - 1
    halv_sub_dom = N_SUB_DOM/2
    
    do l = DOMAIN_LEVEL-1, 0, -1
       jdiv = id/halv_sub_dom
       j = j + jdiv*2**l
       id = modulo (id+4**l,4**(l+1))
       idiv = id/halv_sub_dom
       i = i + idiv*2**l
       halv_sub_dom = halv_sub_dom/4
       id = modulo (id,4**l)
    end do

    val = j * N_SUB_DOM_PER_DIM + i
  end function sub_dom_id_from_HR_sub_id

  function get_fid () result(val)
    
    implicit none
    
    integer :: val

    val  = next_fid
    next_fid = next_fid + 1
  end function get_fid

  subroutine grid_error
    ! Computes error
    
    implicit none

    call comm_nodes3_mpi (get_coord, set_coord)
    call apply_onescale2 (ccentre, level_end-1, z_null, -(BDRY_THICKNESS-1), BDRY_THICKNESS-1)
    call apply_onescale2 (midpt,   level_end-1, z_null, -(BDRY_THICKNESS-1), BDRY_THICKNESS-1)

    l2_err_loc   = 0.0_dp; linf_err_loc = 0.0_dp
    call  apply_onescale (check_d, level_end-1, z_null, 0, 0)
    l2_err   = sqrt (sum_real (l2_err_loc)) / (dx_coarse * 3 * number_hex (level_end-1))
    linf_err = sync_max_real (linf_err_loc) / dx_coarse
  end subroutine grid_error

  subroutine zrotate (c_in, c_out, angle)
    
    implicit none

    type(Coord), intent(in)  :: c_in
    type(Coord), intent(out) :: c_out
    real(dp),    intent(in)  :: angle

    c_out%x = c_in%x * cos(angle) - c_in%y * sin(angle)
    c_out%y = c_in%x * sin(angle) + c_in%y * cos(angle)
    c_out%z = c_in%z
  end subroutine zrotate

  
end module coarse_grid_mod
