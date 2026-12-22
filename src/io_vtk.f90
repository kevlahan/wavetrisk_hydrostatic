module io_vtk_mod

  use kind_mod,   only : dp, sp
  use shared_mod, only : ADJZONE, Coord, DAY, EDGE, N_BDRY, N_VARIABLE, NONE, TRIAG, zlevels, S_MASS, S_TEMP, S_VELO, &
       LORT, UPLT, RT, DG, UP, b_vert, compressible, dx_avg, grav_accel, kappa, max_level, mode_split, &
       p_0, radius, ref_density, iwrite, level_start, level_end, run_id, time, z_null, zmin, zlevels, lf

  use domain_mod, only : Domain, Float_Field, grid, exner_fun, exner, h_flux, horiz_flux, &
       dscalar, mass, temp, mean_m, mean_t, scalar, velo, velo1, velo2, vort, &
       penal_node, sol, sol_mean, topography, trend, idx

  use arch_mod,           only : barrier, n_process, rank
  use comm_mpi_mod,       only : gather_int, gather_vec, sum_int, update_bdry
  use domain_ops_mod,     only : apply_bdry,  apply_d, apply_no_bdry_to_patch, apply_onescale_to_patch, apply_to_penta_d
  use diagnostics_mod,    only : cal_div, cal_surf_press, cal_vort, integrate_pressure_up, post_vort
  use integrate_mod,      only : active_level, pre_levelout, post_levelout, save_tri
  use ops_mod,            only : step1
  use multi_level_mod,    only : cpt_or_restr_flux, PLUS_DIV
  use utils_mod,          only : interp_UVW_latlon, hex2tri2, interp, phi_node, porous_density, z_i, zero_float
  
  implicit none

  private
  public :: write_and_export 

  integer,    parameter                  :: HEX_VERT = 6 ! number of hexagon vertices
  integer,    parameter                  :: TRI_VERT = 3 ! number of triangle vertices
  integer(4), parameter                  :: nvar = 12
  integer(4)                             :: ncell, ncoord,  nvert, nvertex
  integer(4)                             :: ncell_loc, ncoord_unique_loc, nvertex_unique_loc
  integer(4),        allocatable         :: cell_vert_index(:),  cell_vert_index_loc(:)
  real(sp),          allocatable         :: cell_data_loc(:), vert_coord_unique_loc(:)
  real(sp),          allocatable         :: cell_data(:), vert_coord_unique(:)
  type(coord),       allocatable         :: points_loc(:)
  type(Float_Field), allocatable, target :: vel_vert(:) ! vertical velocity

  ! The local arrays above grow by doubling (grow); the counts say how much of each is filled: vertex coordinates
  ! ncoord_unique_loc, points_loc nvertex_unique_loc, cell data nvar*ncell_loc, cell vertex indices nvert*ncell_loc.

  ! Vertex search in unique_tri_cells: the vertices found so far (points_loc) are bucketed in cubes of side vcell,
  ! twice the distance within which two vertices are the same, so a vertex's matches lie in the 27 cubes around it.
  ! The cubes are kept in a hash table with linear probing.
  integer                 :: nslot, nslot_used
  integer,    allocatable :: slot_head(:)  ! (0:nslot-1) first vertex in the slot's cube, 0 if the slot is empty
  integer,    allocatable :: vert_next(:)  ! next vertex in the same cube, 0 at the end of the list
  integer(8), allocatable :: slot_key(:,:) ! (3, 0:nslot-1) the slot's cube
  real(dp)                :: vcell, vert_tol


contains


  subroutine write_and_export (type)

    implicit none

    character(len=3), intent(in) :: type ! "tri" or "hex"

    integer(4) :: d, k, l


    if (rank == 0) then
       write (6,'(/,a,/)') '**************************************************************&
            &********************************************************************'
       write (6,'(a,i4,a,es10.4,/)') &
            'Saving field ', iwrite, ' at time [day] = ', time / DAY
    end if


    vel_vert = sol(S_MASS,1:zlevels)
    call zero_float (vel_vert)


    call update_bdry (sol, NONE, 911)


    call pre_levelout


    call cal_surf_press (sol(1:N_VARIABLE,1:zlevels))


    ! Compute vertical velocity.
    if (compressible) then
       call omega_velocity
    else
       call vertical_velocity
    end if


    ! Save surface temperature if available.
    if (zmin <= 0) then
       call find_vertices (0, type)

       if (rank == 0) call write_vtk (0, type)
    end if


    ! Save atmospheric layers.
    do k = 1, zlevels

       do d = 1, size(grid)

          mass   =>      sol(S_MASS,k)%data(d)%elts
          temp   =>      sol(S_TEMP,k)%data(d)%elts
          velo   =>      sol(S_VELO,k)%data(d)%elts

          mean_m => sol_mean(S_MASS,k)%data(d)%elts
          mean_t => sol_mean(S_TEMP,k)%data(d)%elts

          exner  => exner_fun(k)%data(d)%elts

          velo1  => grid(d)%u_zonal%elts
          velo2  => grid(d)%v_merid%elts
          vort   => grid(d)%vort%elts


          ! Pressure.
          call apply_d (integrate_pressure_up, grid(d), k,      0, 1)

          ! Zonal and meridional velocities.
          call apply_d (interp_UVW_latlon, grid(d), z_null, 0, 1)

          ! Vorticity.
          call apply_d (cal_vort, grid(d), z_null, -1, 1)


          ! Vorticity at pentagons.
          do l = level_start, level_end
             call apply_to_penta_d (post_vort, grid(d), l, z_null)
          end do


          nullify (mass, temp, velo, mean_m, mean_t, exner, &
               velo1, velo2, vort)

       end do


       ! Find grid and compute data for saving.
       call find_vertices (k, type)

       call barrier


       ! Write VTK file from rank 0.
       if (rank == 0) call write_vtk (k, type)

    end do


    call post_levelout


    if (rank == 0) then

       call archive_files (type, "vtk")


       write (6,'(2(a,i8),a,f6.1,/)') &
            "Number of active cells = ", ncell, &
            " number of unique vertices = ", nvertex, &
            " compression ratio = ", &
            dble(2 * (2 + 10 * 4**max_level)) / dble(ncell)


       write (6,'(a,/)') '*************************************************************&
            &*********************************************************************'

    end if


    call barrier


    deallocate (vel_vert, vert_coord_unique)

  end subroutine write_and_export


  subroutine write_vtk (k, type)
    ! VTK file is written from rank 0.

    implicit none

    integer(4),       intent(in) :: k
    character(len=3), intent(in) :: type

    integer(4)                            :: icell, ivar, ivert
    integer(4), dimension(:), allocatable :: cell_type, level_data

    character(3)    :: layer
    character(4)    :: isv
    character(12)   :: str1, str2, str3, str4
    character(1000) :: filename

    integer(4), parameter :: VTK_POLYGON = 7
    integer(4), parameter :: funit       = 300


    write (str1(1:12),'(i12)') nvertex
    write (str2(1:12),'(i12)') ncell
    write (str3(1:12),'(i12)') ncell * (1 + nvert)
    write (str4(1:12),'(i12)') ncell * nvert

    write (isv,   '(i4.4)') int(iwrite, kind=4)
    write (layer, '(i3.3)') k


    filename = trim(run_id)//"_"//trim(type)//"_"// &
         trim(layer)//"_"//trim(isv)//".vtk"


    open (unit=funit, file=trim(filename), form="unformatted", &
         access='stream', status='replace', convert='BIG_ENDIAN')


    ! ---------------------------------------------------------------------
    ! VTK header.
    ! ---------------------------------------------------------------------

    write (funit) '# vtk DataFile Version 2.0'//lf
    write (funit) 'WAVETRISK adaptive data'   //lf
    write (funit) 'BINARY'                    //lf


    ! ---------------------------------------------------------------------
    ! Geometry and connectivity.
    ! ---------------------------------------------------------------------

    select case (type)


    case ("tri")

       write (funit) 'DATASET POLYDATA'//lf

       write (funit) 'POINTS '//trim(str1)//' float'//lf
       write (funit) vert_coord_unique


       write (funit) 'POLYGONS '//trim(str2)//trim(str3)//lf

       do icell = 1, ncell

          write (funit) nvert, &
               cell_vert_index(nvert*(icell-1)+1:nvert*icell)

       end do


    case ("hex")

       write (funit) 'DATASET UNSTRUCTURED_GRID'//lf

       write (funit) 'POINTS '//trim(str4)//' float'//lf
       write (funit) vert_coord_unique


       write (funit) 'CELLS '//trim(str2)//trim(str3)//lf

       do icell = 1, ncell

          write (funit) nvert, &
               ((icell-1)*nvert+ivert-1, ivert=1,nvert)

       end do


       allocate (cell_type(ncell))
       cell_type = VTK_POLYGON

       write (funit) 'CELL_TYPES '//trim(str2)//lf
       write (funit) cell_type

       deallocate (cell_type)

    end select


    ! ---------------------------------------------------------------------
    ! Cell data.
    ! ---------------------------------------------------------------------

    write (funit) 'CELL_DATA '//trim(str2)//lf


    ! Adaptive grid level.

    write (funit) 'SCALARS Level int'//lf
    write (funit) 'LOOKUP_TABLE default'//lf

    level_data = int( &
         cell_data(1:nvar*(ncell-1)+1:nvar), &
         kind=4)

    write (funit) level_data


    ! Remaining variables.

    do ivar = 2, nvar

       select case (ivar)


       case (2)

          write (funit) 'SCALARS Topography float'//lf


       case (3)

          if (type == "tri") then
             write (funit) 'SCALARS Penalization float'//lf
          elseif (type == "hex") then
             write (funit) 'SCALARS Mask float'//lf
          end if


       case (4)

          if (compressible) then
             write (funit) 'SCALARS Ps float'//lf
          else
             write (funit) 'SCALARS Eta float'//lf
          end if


       case (5)

          if (compressible) then
             write (funit) 'SCALARS Temperature float'//lf
          else
             write (funit) 'SCALARS Density float'//lf
          end if


       case (6)

          write (funit) 'SCALARS Velocity_Zonal float'//lf


       case (7)

          write (funit) 'SCALARS Velocity_Meridional float'//lf


       case (8)

          if (compressible) then
             write (funit) 'SCALARS OMEGA float'//lf
          else
             write (funit) 'SCALARS Velocity_Vertical float'//lf
          end if


       case (9)

          write (funit) 'SCALARS Vorticity float'//lf


       case (10)

          write (funit) 'SCALARS Geopot_Height float'//lf


       case (11)

          write (funit) 'SCALARS P/Ps float'//lf


       case (12)

          write (funit) 'SCALARS dz float'//lf

       end select


       write (funit) 'LOOKUP_TABLE default'//lf

       write (funit) &
            cell_data(ivar:nvar*(ncell-1)+ivar:nvar)

    end do


    close (funit)

  end subroutine write_vtk


  subroutine find_vertices (k, type)
    ! Find all cell vertices on specified grid type ("tri" or "hex")

    implicit none

    integer(4),       intent(in) :: k
    character(len=3), intent(in) :: type

    integer(4) :: d, i, j, l, r
    integer(4) :: displs(n_process), ncell_glo(n_process)
    integer(4) :: ncoord_unique_glo(n_process), nvertex_unique_glo(n_process), ncell_vert_index_glo(n_process)

    allocate (cell_data_loc(0), cell_vert_index_loc(0), points_loc(0), vert_coord_unique_loc(0))
    ncoord_unique_loc = 0; nvertex_unique_loc = 0; ncell_loc = 0

    vert_tol = dx_avg(max_level)/4 ! vertices closer than this are the same
    vcell    = 2*vert_tol
    nslot    = 1024; nslot_used = 0
    allocate (slot_head(0:nslot-1), slot_key(3,0:nslot-1), vert_next(0))
    slot_head = 0

    select case (type)
    case ("tri")
       nvert = 3
       call apply_bdry (unique_tri_cells, k, 0, 0)
    case ("hex")
       nvert = 6
       ! Patch by patch: a pole is written by its owner only, not by all five Domains that hold it
       do l = level_start, level_end
          do d = 1, size(grid)
             do j = 1, grid(d)%lev(l)%length
                call apply_no_bdry_to_patch (hex_cells, grid(d), grid(d)%lev(l)%elts(j), k)
             end do
          end do
       end do
    end select

    ncell = sum_int (ncell_loc)               ! number of active cells

    call gather_vec (ncoord_unique_loc,  ncoord_unique_glo, vert_coord_unique_loc, vert_coord_unique)
    call gather_vec (nvar * ncell_loc,   ncell_glo,         cell_data_loc,         cell_data)

    if (type == "tri") then
       ncoord  = sum_int (ncoord_unique_loc)  ! number of vertex coordinates
       nvertex = sum_int (nvertex_unique_loc) ! number of unique vertices

       call gather_int (nvertex_unique_loc, nvertex_unique_glo,       displs)
       call gather_vec (3*ncell_loc, ncell_vert_index_glo, cell_vert_index_loc, cell_vert_index)

       ! Shift cell vertex indices
       if (rank == 0) then
          do r = 2, n_process
             do i = sum (ncell_vert_index_glo(1:r-1)) + 1, sum (ncell_vert_index_glo(1:r))
                cell_vert_index(i) = cell_vert_index(i) + sum (nvertex_unique_glo(1:r-1))
             end do
          end do
       end if
    end if

    deallocate (cell_data_loc, cell_vert_index_loc, points_loc, vert_coord_unique_loc)
    deallocate (slot_head, slot_key, vert_next)
  end subroutine find_vertices


  integer function near_vertex (p) result(imin)
    ! The vertex already found (index in points_loc) that the vertex p duplicates, 0 if none: the nearest within
    ! vert_tol, the lowest index among equally near ones, as a search over all of points_loc would choose
    implicit none
    type(coord), intent(in) :: p

    integer    :: a, b, c, iv, s
    integer(8) :: key(3), cube(3)
    real(dp)   :: dmin, dist

    cube = cube_of (p)
    dmin = huge (1.0_dp)
    imin = 0
    do a = -1, 1
       do b = -1, 1
          do c = -1, 1
             key = cube + [a, b, c]
             s = find_slot (key)
             iv = slot_head(s)
             do while (iv /= 0)
                dist = sqrt ((p%x - points_loc(iv)%x)**2 + (p%y - points_loc(iv)%y)**2 + (p%z - points_loc(iv)%z)**2)
                if (dist < dmin .or. (dist <= dmin .and. iv < imin)) then ! equally near: the lower index
                   dmin = dist
                   imin = iv
                end if
                iv = vert_next(iv)
             end do
          end do
       end do
    end do
    if (dmin > vert_tol) imin = 0
  end function near_vertex


  subroutine add_vertex (iv)
    ! Puts vertex iv of points_loc in its cube; doubles the hash table when it is half full
    implicit none
    integer, intent(in) :: iv

    integer :: j

    call insert (iv)
    if (2*nslot_used > nslot) then
       deallocate (slot_head, slot_key)
       nslot = 2*nslot; nslot_used = 0
       allocate (slot_head(0:nslot-1), slot_key(3,0:nslot-1))
       slot_head = 0
       do j = 1, iv
          call insert (j)
       end do
    end if
  contains
    subroutine insert (j)
      implicit none
      integer, intent(in) :: j

      integer    :: s
      integer(8) :: key(3)

      call grow_int (vert_next, j)
      key = cube_of (points_loc(j))
      s = find_slot (key)
      if (slot_head(s) == 0) then
         slot_key(:,s) = key
         nslot_used = nslot_used + 1
      end if
      vert_next(j) = slot_head(s)
      slot_head(s) = j
    end subroutine insert
  end subroutine add_vertex


  function cube_of (p) result(key)
    implicit none
    type(coord), intent(in) :: p
    integer(8)              :: key(3)

    key = [floor (p%x/vcell, 8), floor (p%y/vcell, 8), floor (p%z/vcell, 8)]
  end function cube_of


  integer function find_slot (key) result(s)
    ! The slot holding cube key, or the empty slot where it would go
    implicit none
    integer(8), intent(in) :: key(3)

    s = int (modulo (key(1)*73856093_8 + key(2)*19349663_8 + key(3)*83492791_8, int (nslot, 8)))
    do while (slot_head(s) /= 0)
       if (all (slot_key(:,s) == key)) return
       s = modulo (s + 1, nslot)
    end do
  end function find_slot


  subroutine grow_sp (a, n)
    ! Makes a hold at least n elements, keeping its contents
    implicit none
    real(sp), allocatable, intent(inout) :: a(:)
    integer,               intent(in)    :: n

    real(sp), allocatable :: b(:)

    if (size (a) >= n) return
    allocate (b(max (2*size (a), n, 1024)))
    b(1:size (a)) = a
    call move_alloc (b, a)
  end subroutine grow_sp


  subroutine grow_int (a, n)
    implicit none
    integer(4), allocatable, intent(inout) :: a(:)
    integer,                 intent(in)    :: n

    integer(4), allocatable :: b(:)

    if (size (a) >= n) return
    allocate (b(max (2*size (a), n, 1024)))
    b(1:size (a)) = a
    call move_alloc (b, a)
  end subroutine grow_int


  subroutine grow_coord (a, n)
    implicit none
    type(coord), allocatable, intent(inout) :: a(:)
    integer,                  intent(in)    :: n

    type(coord), allocatable :: b(:)

    if (size (a) >= n) return
    allocate (b(max (2*size (a), n, 1024)))
    b(1:size (a)) = a
    call move_alloc (b, a)
  end subroutine grow_coord


  subroutine unique_tri_cells (dom, i, j, zlev, offs, dims)
    ! Finds all unique triangle vertices

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer    :: d, id, imin, ivert, t
    integer    :: idE, idN, idNE
    integer(4) :: new_vert_index(nvert)

    type(coord) :: p
    type(coord) :: vertex(LORT:UPLT,TRI_VERT)
    real(sp)    :: outv(nvar)

    d = dom%id + 1

    id   = idx (i,   j,   offs, dims)
    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)

    vertex(LORT,:) = dom%node%elts([id, idE, idNE]+1)
    vertex(UPLT,:) = dom%node%elts([id, idNE, idN]+1)

    do t = LORT, UPLT
       if (save_tri(t)%data(d)%elts(id+1)) then             ! cell is active
          ncell_loc = ncell_loc + 1

          do ivert = 1, TRI_VERT
             p = vertex(t,ivert)
             imin = near_vertex (p)

             if (imin == 0) then                                      ! add vertex if is not already present
                nvertex_unique_loc = nvertex_unique_loc + 1
                ncoord_unique_loc  = ncoord_unique_loc  + 3

                call grow_coord (points_loc, nvertex_unique_loc)
                points_loc(nvertex_unique_loc) = p
                call add_vertex (nvertex_unique_loc)
                call grow_sp (vert_coord_unique_loc, ncoord_unique_loc)
                vert_coord_unique_loc(ncoord_unique_loc-2:ncoord_unique_loc) = &
                     [real(p%x,kind=sp), real(p%y,kind=sp), real(p%z,kind=sp)]

                new_vert_index(ivert) = nvertex_unique_loc - 1        ! index of new vertex
             else                       
                new_vert_index(ivert) = imin - 1                      ! index of existing vertex
             end if
          end do

          if (zlev >= 1) then
             call compute_data                                        ! compute cell data
          elseif (zlev == 0) then
             call compute_data_surf
          end if

          call grow_int (cell_vert_index_loc, nvert*ncell_loc)        ! add to cell vertices array
          cell_vert_index_loc(nvert*(ncell_loc-1)+1:nvert*ncell_loc) = new_vert_index
          call grow_sp (cell_data_loc, nvar*ncell_loc)                ! add to cell data array
          cell_data_loc(nvar*(ncell_loc-1)+1:nvar*ncell_loc) = outv
       end if
    end do

  contains

    subroutine compute_data

      implicit none

      integer  :: neigh_id(0:EDGE) 
      real(sp) :: rho_dz(0:EDGE), rho_dz_theta(0:EDGE)
      real(sp) :: temperature(0:EDGE)
      real(sp) :: Ps, tri_area
      real(sp) :: hex_area(2*nvert)

      neigh_id = [id, idE, idNE, idN] + 1

      tri_area = real(dom%triarea%elts(TRIAG*id+t+1), kind=sp)

      hex_area(1) = real(dom%areas%elts(id+1  )%part(1), kind=sp)
      hex_area(2) = real(dom%areas%elts(id+1  )%part(2), kind=sp)
      hex_area(3) = real(dom%areas%elts(idE+1 )%part(3), kind=sp)
      hex_area(4) = real(dom%areas%elts(idNE+1)%part(4), kind=sp)
      hex_area(5) = real(dom%areas%elts(idNE+1)%part(5), kind=sp)
      hex_area(6) = real(dom%areas%elts(idN+1 )%part(6), kind=sp)

      Ps = hex2tri2 (real(dom%surf_press%elts(neigh_id),kind=sp), hex_area, tri_area, t) ! surface pressure

      rho_dz       = real(sol(S_MASS,zlev)%data(d)%elts(neigh_id) + sol_mean(S_MASS,zlev)%data(d)%elts(neigh_id), kind=sp)
      rho_dz_theta = real(sol(S_TEMP,zlev)%data(d)%elts(neigh_id) + sol_mean(S_TEMP,zlev)%data(d)%elts(neigh_id), kind=sp)

      if (compressible) then
         temperature = real(rho_dz_theta/rho_dz * (dom%press%elts(neigh_id)/p_0)**kappa, kind=sp)
      else
         temperature = real(ref_density * (1.0_dp - rho_dz_theta/rho_dz), kind=sp)
      end if

      ! Single layer data
      outv(1) = active_level%data(d)%elts(id+1)                                                         ! level
      outv(2) = hex2tri2 (real(topography%data(d)%elts(neigh_id),kind=sp),      hex_area, tri_area, t)  ! topography
      outv(3) = hex2tri2 (real(penal_node(1)%data(d)%elts(neigh_id),kind=sp),   hex_area, tri_area, t)  ! penalization mask
      if (compressible) then
         outv(4) = Ps       
      else                                                                                 
         outv(4) = hex2tri2 (real(eta_node (d, neigh_id), kind=sp), hex_area, tri_area, t)               ! free surface eta
      end if
      outv(5)  = hex2tri2 (temperature,                                           hex_area, tri_area, t) ! temperature (compressible) or density (incompressible)
      outv(6)  = hex2tri2 (real(dom%u_zonal%elts(neigh_id),             kind=sp), hex_area, tri_area, t) ! zonal velocity
      outv(7)  = hex2tri2 (real(dom%v_merid%elts(neigh_id),             kind=sp), hex_area, tri_area, t) ! meridional velocity
      outv(8)  = hex2tri2 (real(vel_vert(zlev)%data(d)%elts(neigh_id),  kind=sp), hex_area, tri_area, t) ! OMEGA [Pa/s] (compressible) or w [m/s] (incompressible)
      outv(9)  = vort_tri (t)                                                                            ! vorticity (hexagon equivalant)
      outv(10) = hex2tri2 (real(dom%geopot%elts(neigh_id) / grav_accel, kind=sp), hex_area, tri_area, t) ! geopotential height
      outv(11) = hex2tri2 (real(dom%press%elts(neigh_id) / Ps,          kind=sp), hex_area, tri_area, t) ! P/Ps
      outv(12) = hex2tri2 (real(rho_dz/ ref_density,                    kind=sp), hex_area, tri_area, t) ! dz
    end subroutine compute_data

    subroutine compute_data_surf

      implicit none

      integer  :: neigh_id(0:EDGE)
      real(sp) :: temperature(0:EDGE)
      real(sp) :: tri_area
      real(sp) :: hex_area(2*nvert)

      neigh_id = [id, idE, idNE, idN] + 1

      tri_area = real(dom%triarea%elts(TRIAG*id+t+1), kind=sp)

      hex_area(1) = real(dom%areas%elts(id+1  )%part(1), kind=sp)
      hex_area(2) = real(dom%areas%elts(id+1  )%part(2), kind=sp)
      hex_area(3) = real(dom%areas%elts(idE+1 )%part(3), kind=sp)
      hex_area(4) = real(dom%areas%elts(idNE+1)%part(4), kind=sp)
      hex_area(5) = real(dom%areas%elts(idNE+1)%part(5), kind=sp)
      hex_area(6) = real(dom%areas%elts(idN+1 )%part(6), kind=sp)

      temperature = real(sol(S_TEMP,0)%data(d)%elts(neigh_id) + sol_mean(S_TEMP,0)%data(d)%elts(neigh_id), kind=sp) ! surface temperature

      outv = 0.0
      outv(1) = active_level%data(d)%elts(id+1)                                                         ! level
      outv(2) = hex2tri2 (real(topography%data(d)%elts(neigh_id),kind=sp),      hex_area, tri_area, t)  ! topography
      outv(3) = hex2tri2 (real(penal_node(1)%data(d)%elts(neigh_id),kind=sp),   hex_area, tri_area, t)  ! penalization mask
      outv(5) = hex2tri2 (real(temperature,kind=sp),                            hex_area, tri_area, t)  ! surface temperature 
    end subroutine compute_data_surf

    function vort_tri (t) result(val)
      ! Triangle vorticity equivalent to hexagon vorticity

      implicit none

      integer, intent(in) :: t
      real(sp)            :: val

      select case (t)
      case (LORT)
         val = real(( &
              dom%areas%elts(id  +1)%part(1) * vorticity (dom, i,   j,   offs, dims) + &
              dom%areas%elts(idE +1)%part(3) * vorticity (dom, i+1, j,   offs, dims) + &
              dom%areas%elts(idNE+1)%part(5) * vorticity (dom, i+1, j+1, offs, dims)) / dom%triarea%elts(TRIAG*id+LORT+1), kind=sp)
      case (UPLT)
         val = real(( &
              dom%areas%elts(id  +1)%part(2) * vorticity (dom, i,   j,   offs, dims) + &
              dom%areas%elts(idNE+1)%part(4) * vorticity (dom, i+1, j+1, offs, dims) + &
              dom%areas%elts(idN +1)%part(6) * vorticity (dom, i,   j+1, offs, dims)) / dom%triarea%elts(TRIAG*id+UPLT+1), kind=sp)
      case default
         val = 0.0_dp
      end select
    end function vort_tri

  end subroutine unique_tri_cells


  subroutine hex_cells (dom, i, j, zlev, offs, dims)

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer     :: d, id, idE, idNE, idN, idW, idSW, idS, ivert
    real(sp)    :: outv(nvar)
    type(coord) :: vert(6)

    d  = dom%id + 1
    id = idx (i, j, offs, dims)

    ! Output (mask logic): the active hexagons only
    if (dom%mask_n%elts(id+1) >= ADJZONE) then
       ncell_loc = ncell_loc + 1

       ncoord_unique_loc  = ncoord_unique_loc  + HEX_VERT * 3

       idE  = idx (i+1, j,   offs, dims)
       idNE = idx (i+1, j+1, offs, dims)
       idN  = idx (i,   j+1, offs, dims)

       idW  = idx (i-1, j,   offs, dims)
       idSW = idx (i-1, j-1, offs, dims)
       idS  = idx (i,   j-1, offs, dims)

       ! Vertices of hexagon
       vert = [ &
            dom%ccentre%elts(TRIAG*id  +LORT+1), dom%ccentre%elts(TRIAG*id  +UPLT+1), &
            dom%ccentre%elts(TRIAG*idW +LORT+1), dom%ccentre%elts(TRIAG*idSW+UPLT+1), &
            dom%ccentre%elts(TRIAG*idSW+LORT+1), dom%ccentre%elts(TRIAG*idS +UPLT+1) ]

       call grow_sp (vert_coord_unique_loc, ncoord_unique_loc)
       do ivert = 1, HEX_VERT
          vert_coord_unique_loc(ncoord_unique_loc-3*(HEX_VERT-ivert)-2:ncoord_unique_loc-3*(HEX_VERT-ivert)) = &
               [real(vert(ivert)%x,kind=sp), real(vert(ivert)%y,kind=sp), real(vert(ivert)%z,kind=sp)]
       end do

       call compute_data
       call grow_sp (cell_data_loc, nvar*ncell_loc) ! add to cell data array
       cell_data_loc(nvar*(ncell_loc-1)+1:nvar*ncell_loc) = outv
    end if

  contains

    subroutine compute_data

      implicit none

      real(sp) :: Ps, rho_dz, rho_dz_theta, temperature

      rho_dz       = real (sol(S_MASS,zlev)%data(d)%elts(id+1) + sol_mean(S_MASS,zlev)%data(d)%elts(id+1), kind=sp)
      rho_dz_theta = real (sol(S_TEMP,zlev)%data(d)%elts(id+1) + sol_mean(S_TEMP,zlev)%data(d)%elts(id+1), kind=sp)

      Ps = real (dom%surf_press%elts(id+1), kind=sp)

      if (compressible) then
         temperature = real (rho_dz_theta/rho_dz * (dom%press%elts(id+1)/p_0)**kappa, kind=sp)
      else
         temperature = real (ref_density * (1.0_dp - rho_dz_theta/rho_dz), kind=sp)
      end if

      ! Single layer data
      outv(1) = active_level%data(d)%elts(id+1)                     ! level
      outv(2) = real (topography%data(d)%elts(id+1), kind=sp)       ! topography
      outv(3) = real (dom%mask_n%elts(id+1),         kind=sp)       ! mask
      if (compressible) then
         outv(4) = Ps      
      else                                                                                 
         outv(4:4) = real (eta_node (d, [id+1]), kind=sp)             ! free surface eta
      end if
      outv(5)  = temperature                                        ! temperature (compressible) or density (incompressible)
      outv(6)  = real (dom%u_zonal%elts(id+1),             kind=sp) ! zonal velocity
      outv(7)  = real (dom%v_merid%elts(id+1),             kind=sp) ! meridional velocity
      outv(8)  = real (vel_vert(zlev)%data(d)%elts(id+1),  kind=sp) ! OMEGA [Pa/s] (compressible) or w [m/s] (incompressible)
      outv(9)  = vorticity (dom, i, j, offs, dims)                  ! vorticity
      outv(10) = real (dom%geopot%elts(id+1) / grav_accel, kind=sp) ! geopotential height
      outv(11) = real (dom%press%elts(id+1) / Ps,          kind=sp) ! P/Ps
      outv(12) = real (rho_dz / ref_density,               kind=sp) ! dz
    end subroutine compute_data

  end subroutine hex_cells


  function vorticity (dom, i, j, offs, dims) result(val)
    ! Vorticity at hexagon points

    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    real(sp)                    :: val

    integer :: id, idS, idSW, idW

    id   = idx (i,   j,   offs, dims)
    idW  = idx (i-1, j,   offs, dims)
    idSW = idx (i-1, j-1, offs, dims)
    idS  = idx (i,   j-1, offs, dims)

    val = real ( ( &
         dom%areas%elts(id+1)%part(1) * dom%vort%elts(TRIAG*id  +LORT+1) + &
         dom%areas%elts(id+1)%part(2) * dom%vort%elts(TRIAG*id  +UPLT+1) + &
         dom%areas%elts(id+1)%part(3) * dom%vort%elts(TRIAG*idW +LORT+1) + &
         dom%areas%elts(id+1)%part(4) * dom%vort%elts(TRIAG*idSW+UPLT+1) + &
         dom%areas%elts(id+1)%part(5) * dom%vort%elts(TRIAG*idSW+LORT+1) + &
         dom%areas%elts(id+1)%part(6) * dom%vort%elts(TRIAG*idS +UPLT+1) &
         ) * dom%areas%elts(id+1)%hex_inv, kind=sp)
  end function vorticity

  function eta_node (d, id_i) result(eta)
    ! Free surface height eta [m] above the mean sea level at nodes id_i of Domain d (incompressible). With mode_split it is
    ! the barotropic variable sol(S_MASS,zlevels+1) = phi eta divided by the porosity phi (as barotropic_2d reads it);
    ! without, the layers' total thickness plus the topography (diagnostics_mod free_surface)
    implicit none

    integer, intent(in) :: d, id_i(:)
    real(dp)            :: eta(size(id_i))

    integer :: k, n

    do n = 1, size(id_i)
       if (mode_split) then
          eta(n) = sol(S_MASS,zlevels+1)%data(d)%elts(id_i(n)) / phi_node (d, id_i(n), zlevels)
       else
          eta(n) = topography%data(d)%elts(id_i(n))
          do k = 1, zlevels
             eta(n) = eta(n) + (sol_mean(S_MASS,k)%data(d)%elts(id_i(n)) + sol(S_MASS,k)%data(d)%elts(id_i(n))) &
                  / porous_density (d, id_i(n), k)
          end do
       end if
    end do
  end function eta_node


  subroutine omega_velocity
    ! Computes vertical velocity in pressure coordinates D_t P = OMEGA [Pa/s] (compressible), stored in vel_vert
    ! (OMEGA > 0 corresponds to negative vertical velocity, w < 0):
    !    OMEGA_k = B_k u_k.grad(p_s) - g Sum_{j above k} div(mu_j u_j)   (layer value: mean of its two interfaces)
    ! Divergences are computed on each level from its own fluxes, restricted from the finer level where it exists.
    ! u.grad(p_s) is not a divergence: (p_head - p_tail) u_e is even under edge reversal. It is formed as
    !    u.grad(p_s) = div(p_s,e u) - p_s div(u),   p_s,e = (p_s,i + p_s,j)/2 at edge e,
    ! the same as (1/2A) Sum_6 (p_head - p_tail) u_e pedlen_e, from two divergences of odd fluxes
    implicit none

    integer :: k, l

    call update_bdry (sol, NONE, 912)

    ! Compute surface pressure
    call cal_surf_press (sol(1:N_VARIABLE,1:zlevels))

    ! trend(S_MASS,k) = + div(mu u) of each layer
    call layer_mass_divergence

    do k = 1, zlevels
       do l = level_end, level_start, -1
          ! div(p_s,e u) in vel_vert(k)
          call level_divergence (k, l, 6, vel_vert(k), 914)
          ! div(u) in trend(S_TEMP,k)
          call level_divergence (k, l, 5, trend(S_TEMP,k), 916)
       end do
    end do

    ! Compute OMEGA
    call apply_bdry (cal_omega, z_null, 0, 1)

    vel_vert%bdry_uptodate = .false.
    call update_bdry (vel_vert, NONE)
  end subroutine omega_velocity


  subroutine layer_mass_divergence
    ! trend(S_MASS,k) = + div(mu u) of every layer k at every level, mu the total mass (sol + sol_mean): step1 itype 7, the
    ! coarse values restricted from the finer level (cpt_or_restr_flux, an odd flux). Expects sol up to date in the halo
    implicit none

    integer :: k, l

    do k = 1, zlevels
       do l = level_end, level_start, -1
          call level_divergence (k, l, 7, trend(S_MASS,k), 913)
       end do
    end do
  end subroutine layer_mass_divergence


  subroutine level_divergence (k, l, itype, div_out, tag)
    ! + div of the step1 flux of type itype (5: u, 6: p_s,e u, 7: mu_e u) of layer k at level l, into div_out (a restriction
    ! of the finer level's where that level exists), with the exchanges that the next level down needs
    implicit none

    integer,           intent(in)            :: k, l, itype, tag
    type(Float_Field), intent(inout), target :: div_out

    integer :: d, j

    do d = 1, size(grid)
       mass   =>      sol(S_MASS,k)%data(d)%elts
       mean_m => sol_mean(S_MASS,k)%data(d)%elts
       velo   =>      sol(S_VELO,k)%data(d)%elts
       scalar =>         grid(d)%surf_press%elts
       h_flux => horiz_flux(S_TEMP)%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=itype)
       end do
       nullify (mass, mean_m, scalar, velo)
       if (l < level_end) call cpt_or_restr_flux (grid(d), l, div_out%data(d)%elts, PLUS_DIV)
       nullify (h_flux)
    end do
    horiz_flux(S_TEMP)%bdry_uptodate = .false.
    call update_bdry (horiz_flux(S_TEMP), l, tag)

    do d = 1, size(grid)
       dscalar => div_out%data(d)%elts
       h_flux  => horiz_flux(S_TEMP)%data(d)%elts
       do j = 1, grid(d)%lev(l)%length
          call apply_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
       end do
       nullify (dscalar, h_flux)
    end do

    div_out%bdry_uptodate = .false.
    call update_bdry (div_out, l, tag+10)
  end subroutine level_divergence


  subroutine cal_omega (dom, i, j, zlev, offs, dims)
    ! OMEGA from the layer divergences (trend(S_MASS,k) = div(mu u), trend(S_TEMP,k) = div(u)) and vel_vert(k) = div(p_s,e u)

    implicit none

    type(Domain), intent(inout) :: dom
    integer(4),   intent(in)    :: i, j, zlev
    integer(4),   intent(in)    :: offs(N_BDRY+1)
    integer(4),   intent(in)    :: dims(2,N_BDRY+1)

    integer(4) :: d, id_i, k
    real(dp)   :: u_gradP(1:zlevels)
    real(dp)   :: div_mass(0:zlevels)

    d    = dom%id + 1
    id_i = idx (i, j, offs, dims) + 1

    ! Vertically integrate div(mass flux) from top to bottom
    ! (results at interfaces)
    div_mass(zlevels) = 0.0_dp ! zero flux at top interface
    do k = zlevels-1, 0, -1
       div_mass(k) = div_mass(k+1) + trend(S_MASS,k+1)%data(d)%elts(id_i)
    end do

    ! B u.grad(p_s) at layers: u.grad(p_s) = div(p_s,e u) - p_s div(u)
    do k = 1, zlevels
       u_gradP(k) = interp (b_vert(k-1), b_vert(k)) &
            * (vel_vert(k)%data(d)%elts(id_i) - dom%surf_press%elts(id_i) * trend(S_TEMP,k)%data(d)%elts(id_i))
    end do

    ! Complete computation of OMEGA
    do k = 1, zlevels
       vel_vert(k)%data(d)%elts(id_i) = - grav_accel * interp (div_mass(k-1), div_mass(k)) + u_gradP(k) 
    end do
  end subroutine cal_omega


  subroutine vertical_velocity
    ! Computes vertical velocity w [m/s] (incompressible), stored in vel_vert. The layers are material between remaps, so
    ! the height z_k of layer k moves with d z_k/dt = - Sum_{j below k} div(mu_j u_j)/rho_j (layer value: mean of its two
    ! interfaces; rho_j the porous density, as z_i), and
    !    w_k = d z_k/dt + u_k.grad(z_k)
    ! w = 0 at a flat bottom at rest, and w at the top layer includes the free-surface tendency
    implicit none

    call update_bdry (sol, NONE, 912)

    ! trend(S_MASS,k) = + div(mu u) of each layer
    call layer_mass_divergence

    call apply_bdry (cal_w, z_null, 0, 1)

    vel_vert%bdry_uptodate = .false.
    call update_bdry (vel_vert, NONE, 917)
  end subroutine vertical_velocity


  subroutine cal_w (dom, i, j, zlev, offs, dims)
    ! Vertical velocity w = - Sum_below div(mu u)/rho + u.grad(z)

    implicit none

    type(Domain), intent(inout) :: dom
    integer(4),   intent(in)    :: i, j, zlev
    integer(4),   intent(in)    :: offs(N_BDRY+1)
    integer(4),   intent(in)    :: dims(2,N_BDRY+1)

    integer(4) :: d, id, k
    real(dp)   :: dz_dt(0:zlevels)

    d   = dom%id + 1
    id  = idx (i, j, offs, dims)

    ! Vertically integrate - div(mass flux)/rho from the bottom up (results at interfaces)
    dz_dt(0) = 0.0_dp ! the bottom does not move
    do k = 1, zlevels
       dz_dt(k) = dz_dt(k-1) - trend(S_MASS,k)%data(d)%elts(id+1) / porous_density (d, id+1, k)
    end do

    do k = 1, zlevels
       vel_vert(k)%data(d)%elts(id+1) = interp (dz_dt(k-1), dz_dt(k)) + u_grad_z ()
    end do

  contains

    function u_grad_z () result(val)
      ! u.grad(z) of layer k at the node: (1/2A) Sum_6 (z_head - z_tail) u_e pedlen_e over the hexagon's six edges, the
      ! node value of u.grad(z) on the C-grid (same form as div(z_e u) - z div(u)); z = z_i, the layer's mid height

      implicit none

      real(dp) :: val

      integer(4) :: idS, idSW, idW

      idW  = idx (i-1, j,   offs, dims)
      idSW = idx (i-1, j-1, offs, dims)
      idS  = idx (i,   j-1, offs, dims)

      velo => sol(S_VELO,k)%data(d)%elts

      ! each term: (z at the head - z at the tail) * u_e * pedlen_e, the edge pointing from (i1,j1) to (i2,j2)
      val = (dz_u (i,   j,   i+1, j,   EDGE*id  +RT+1) + dz_u (i+1, j+1, i,   j,   EDGE*id  +DG+1) &
           + dz_u (i,   j,   i,   j+1, EDGE*id  +UP+1) + dz_u (i-1, j,   i,   j,   EDGE*idW +RT+1) &
           + dz_u (i,   j,   i-1, j-1, EDGE*idSW+DG+1) + dz_u (i,   j-1, i,   j,   EDGE*idS +UP+1)) &
           * dom%areas%elts(id+1)%hex_inv / 2

      nullify (velo)
    end function u_grad_z

    function dz_u (i1, j1, i2, j2, id_e) result(val)

      implicit none

      integer(4), intent(in) :: i1, j1, i2, j2, id_e
      real(dp)               :: val

      ! sol(:,1:): q(:,:) is re-based to 1, and sol starts at zmin (< 1 with soil levels)
      val = (z_i (dom, i2, j2, k, offs, dims, sol(:,1:)) - z_i (dom, i1, j1, k, offs, dims, sol(:,1:))) &
           * velo(id_e) * dom%pedlen%elts(id_e)
    end function dz_u
  end subroutine cal_w

  
  subroutine archive_files (type, format)

    implicit none

    character(len=*), intent(in) :: format
    character(len=*), intent(in) :: type

    character(len=4)              :: isv
    character(len=:), allocatable :: cmd, pattern, tarfile
    integer                       :: stat

    write (isv,'(i4.4)') iwrite

    pattern = trim(run_id)//'_'//type//'_*'//isv//'.'//format
    tarfile = trim(run_id)//'_'//type//'_'//isv//'.'//format//'.tgz'

    ! Is pigz available?
    call execute_command_line('command -v pigz >/dev/null 2>&1', &
         exitstat=stat)

    if (stat == 0) then

       ! Parallel gzip, fastest compression.
       cmd = 'gtar -I "pigz -1" -cf "' // trim(tarfile) // '" ' // &
            trim(pattern) // ' --remove-files'

    else

       ! Fallback to ordinary gzip at fastest compression level.
       cmd = 'gtar -I "gzip -1" -cf "' // trim(tarfile) // '" ' // &
            trim(pattern) // ' --remove-files'

    end if

    call execute_command_line(cmd)

  end subroutine archive_files


end module io_vtk_mod
