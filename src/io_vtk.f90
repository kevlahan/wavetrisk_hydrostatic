module io_vtk_mod
  ! Export for post-processing: one VTK XML file per export, <run_id>_<iwrite>_tri.vtp (PolyData, triangle grid) or
  ! <run_id>_<iwrite>_hex.vtu (UnstructuredGrid, hexagon grid), written by rank 0. The grid (points and cells) and the
  ! fields that do not depend on the layer are stored once; every other field once per layer, its name ending in the
  ! layer number (Velocity_Zonal_001, ...). Each array is zlib-compressed in VTK's block format (vtkZLibDataCompressor),
  ! so ParaView and VTK read the file directly and a reader can load only the arrays it needs. The manual (section 4.1)
  ! describes the file and how to read it.
  use iso_c_binding, only : c_int, c_int8_t, c_intptr_t, c_long, c_loc, c_ptr
  use kind_mod,   only : dp, sp
  use shared_mod, only : ADJZONE, Coord, DAY, EDGE, N_BDRY, N_VARIABLE, NONE, TRIAG, zlevels, S_MASS, S_TEMP, S_VELO, &
       LORT, UPLT, RT, DG, UP, compressible, dx_avg, grav_accel, kappa, max_level, mode_split, &
       p_0, radius, ref_density, iwrite, level_start, level_end, run_id, time, z_null, zmin, zlevels, lf

  use domain_mod, only : Domain, Float_Field, grid, exner_fun, exner, h_flux, horiz_flux, &
       dscalar, mass, temp, mean_m, mean_t, velo, velo1, velo2, vort, &
       penal_node, sol, sol_mean, topography, trend, idx

  use adapt_mod,          only : WT_after_scalar
  use arch_mod,           only : barrier, n_process, rank
  use comm_mpi_mod,       only : ALL_ROWS, gather_int, gather_vec, Halo_Rows, sum_int, TREND_ROWS, update_bdry
  use domain_ops_mod,     only : apply_bdry,  apply_d, apply_no_bdry_to_patch, apply_onescale_to_patch, apply_to_penta_d, &
       compute_onescale_to_patch
  use diagnostics_mod,    only : cal_div, cal_surf_press, cal_vort, integrate_pressure_up, post_vort
  use flux_restriction_mod, only : cpt_or_restr_flux, PLUS_DIV
  use integrate_mod,      only : active_level, pre_levelout, post_levelout, save_tri
  use ops_mod,            only : step1
  use save_index_mod,     only : index_export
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
  ! cell_data holds the nvar values of every cell of one layer, cell by cell (variable ivar of cell i at nvar*(i-1)+ivar):
  ! 1 level, 2 topography, 3 penalization (tri) or mask (hex), 4 Ps or Eta, 5-12 the layer's own fields (var_name).
  ! The layer fields are values of the layer: temperature [K] (or density [kg/m^3]) and P/Ps at its mid pressure (the mean
  ! of the pressures at its two interfaces), the geopotential height [m] the mean of the heights of its two interfaces
  ! (the layer's geopotential in the dynamics), dz [m] its mass per unit area divided by ref_density (incompressible: the
  ! fluid thickness, thickness times porosity; compressible: the thickness at the reference density, not the geometric one).

  ! The grid is the same in every layer (the active cells do not depend on the layer, and each layer visits them in the
  ! same order): find_vertices finds the vertices and gathers the grid for the first layer exported only (grid_found)
  logical :: grid_found

  ! Vertex search in unique_tri_cells: the vertices found so far (points_loc) are bucketed in cubes of side vcell,
  ! twice the distance within which two vertices are the same, so a vertex's matches lie in the 27 cubes around it.
  ! The cubes are kept in a hash table with linear probing.
  integer                 :: nslot, nslot_used
  integer,    allocatable :: slot_head(:)  ! (0:nslot-1) first vertex in the slot's cube, 0 if the slot is empty
  integer,    allocatable :: vert_next(:)  ! next vertex in the same cube, 0 at the end of the list
  integer(8), allocatable :: slot_key(:,:) ! (3, 0:nslot-1) the slot's cube
  real(dp)                :: vcell, vert_tol

  ! VTK XML file of the export (rank 0). Its arrays are listed in the header, in the order of the list below, with their
  ! offsets in the appended data; the data is written as each layer is computed and the header is rewritten at the end
  ! with the offsets (fixed-width numbers, so its length does not change)
  integer,           parameter :: VTK_UNIT = 300
  integer,           parameter :: IN_POINTS = 1, IN_CELLS = 2, IN_CELL_DATA = 3 ! where an array goes in the file
  integer(c_long),   parameter :: ZBLOCK = 1048576                               ! uncompressed bytes per zlib block
  integer(c_int),    parameter :: ZLEVEL = 1                                     ! zlib compression level
  integer                        :: narr
  character(len=32), allocatable :: arr_name(:)
  character(len=7),  allocatable :: arr_type(:)                                  ! Float32, Int32 or UInt8
  integer,           allocatable :: arr_ncomp(:), arr_in(:)
  integer(8),        allocatable :: arr_offset(:)
  integer(8)                     :: data_size                                    ! bytes of appended data written
  integer,           allocatable :: layers(:)                                    ! layers exported
  logical                        :: penal_layers                                 ! penalization varies with the layer
  character(len=3)               :: vtk_type                                     ! "tri" or "hex"
  character(len=:),  allocatable :: vtk_file                                     ! name of the file

  interface
     integer(c_int) function compress2 (dest, dest_len, source, source_len, level) bind(C, name='compress2')
       import :: c_int, c_long, c_ptr
       type(c_ptr),     value         :: dest, source
       integer(c_long), intent(inout) :: dest_len
       integer(c_long), value         :: source_len
       integer(c_int),  value         :: level
     end function compress2
     integer(c_long) function compress_bound (source_len) bind(C, name='compressBound')
       import :: c_long
       integer(c_long), value :: source_len
     end function compress_bound
  end interface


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


    call update_bdry (sol, NONE, 911, rows=[TREND_ROWS])


    call pre_levelout


    call cal_surf_press (sol(1:N_VARIABLE,1:zlevels))


    ! Compute vertical velocity.
    if (compressible) then
       call omega_velocity
    else
       call vertical_velocity
    end if


    ! Layers exported, and whether the penalization (triangles) is written per layer
    if (zmin <= 0) then
       layers = [(k, k = 0, zlevels)]
    else
       layers = [(k, k = 1, zlevels)]
    end if
    penal_layers = penal_varies () ! collective: called on every rank
    if (type == "hex") penal_layers = .false.
    grid_found   = .false.


    ! Save surface temperature if available.
    if (zmin <= 0) then
       call find_vertices (0, type)

       if (rank == 0) then
          call vtk_open (type)
          call vtk_write_grid (type)
          call vtk_layer (0)
       end if
       grid_found = .true.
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


          ! Pressure and geopotential of the layer.
          call layer_pressure (grid(d), k)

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


       ! Find grid (first layer only) and compute data for saving.
       call find_vertices (k, type)

       call barrier


       ! Write the layer from rank 0 (and the grid, and the fields that do not depend on the layer, with layer 1)
       if (rank == 0) then
          if (.not. grid_found) then
             call vtk_open (type)
             call vtk_write_grid (type)
          end if
          if (k == 1) call vtk_fixed_fields
          call vtk_layer (k)
       end if
       grid_found = .true.

    end do


    call post_levelout


    if (rank == 0) then

       call vtk_close


       ! Compression ratio: cells of the complete grid at max_level (20 4^J triangles, 10 4^J + 2 hexagons) per active cell.
       ! The triangle file holds each vertex once per rank, the hexagon file the six vertices of every cell
       if (type == "tri") then
          write (6,'(2(a,i8),a,f6.1,/)') &
               "Number of active cells = ", ncell, &
               " number of unique vertices = ", nvertex, &
               " compression ratio = ", &
               dble(20 * 4**max_level) / dble(ncell)
       else
          write (6,'(2(a,i8),a,f6.1,/)') &
               "Number of active cells = ", ncell, &
               " number of vertices = ", HEX_VERT * ncell, &
               " compression ratio = ", &
               dble(10 * 4**max_level + 2) / dble(ncell)
       end if


       write (6,'(a,/)') '*************************************************************&
            &*********************************************************************'

    end if


    call barrier


    deallocate (vel_vert, vert_coord_unique, layers)
    if (allocated (cell_vert_index)) deallocate (cell_vert_index)

  end subroutine write_and_export


  subroutine layer_pressure (dom, k)
    ! Pressure and geopotential of layer k of dom (integrate_pressure_up, after layer k-1), at the computed nodes:
    ! cal_surf_press sets the surface pressure and geopotential that the integration starts from at these nodes only
    ! (domain_ops_mod, COMPUTED NODES). The caller associates the layer's pointers (mass, temp, mean_m, mean_t, exner)
    implicit none

    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: k

    integer :: j, l

    do l = level_start, level_end
       do j = 1, dom%lev(l)%length
          call compute_onescale_to_patch (integrate_pressure_up, dom, dom%lev(l)%elts(j), k, 0, 1)
       end do
    end do
  end subroutine layer_pressure


  logical function penal_varies ()
    ! True if the penalization mask of some layer differs from that of layer 1 at some node (drake's mask is the same
    ! in every layer, a test case may set another); it is then written per layer, otherwise once
    implicit none

    integer :: d, k, n, ndiff

    ndiff = 0
    do k = 2, zlevels
       do d = 1, size(grid)
          n = min (size (penal_node(k)%data(d)%elts), size (penal_node(1)%data(d)%elts))
          ndiff = ndiff + count (abs (penal_node(k)%data(d)%elts(1:n) - penal_node(1)%data(d)%elts(1:n)) > 0.0_dp)
       end do
    end do
    penal_varies = sum_int (ndiff) > 0
  end function penal_varies


  function var_name (ivar) result(name)
    ! Name of variable ivar of cell_data in the file (without the layer number)
    implicit none

    integer, intent(in) :: ivar
    character(len=24)   :: name

    select case (ivar)
    case (1)
       name = 'Level'
    case (2)
       name = 'Topography'
    case (3)
       if (nvert == TRI_VERT) then
          name = 'Penalization'
       else
          name = 'Mask'
       end if
    case (4)
       if (compressible) then
          name = 'Ps'
       else
          name = 'Eta'
       end if
    case (5)
       if (compressible) then
          name = 'Temperature'
       else
          name = 'Density'
       end if
    case (6)
       name = 'Velocity_Zonal'
    case (7)
       name = 'Velocity_Meridional'
    case (8)
       if (compressible) then
          name = 'OMEGA'
       else
          name = 'Velocity_Vertical'
       end if
    case (9)
       name = 'Vorticity'
    case (10)
       name = 'Geopot_Height'
    case (11)
       name = 'P/Ps'
    case (12)
       name = 'dz'
    end select
  end function var_name


  function layer_name (ivar, k) result(name)
    ! Name of variable ivar of layer k: Velocity_Zonal_001, ...
    implicit none

    integer, intent(in) :: ivar, k
    character(len=32)   :: name

    character(len=3) :: layer

    write (layer, '(i3.3)') k
    name = trim (var_name (ivar))//'_'//layer
  end function layer_name


  logical function layer_var (ivar)
    ! Variable ivar is stored per layer (layers 1 to zlevels)
    implicit none

    integer, intent(in) :: ivar

    layer_var = ivar >= 5 .or. (ivar == 3 .and. penal_layers)
  end function layer_var


  subroutine vtk_open (type)
    ! Lists the file's arrays and writes its header (offsets still zero); rank 0, after the grid has been found
    implicit none

    character(len=3), intent(in) :: type

    integer          :: ivar, k
    character(len=4) :: isv

    vtk_type = type
    narr = 0
    allocate (arr_name(0), arr_type(0), arr_ncomp(0), arr_in(0), arr_offset(0))

    call add_array ('Points', 'Float32', 3, IN_POINTS)
    call add_array ('connectivity', 'Int32', 1, IN_CELLS)
    call add_array ('offsets',      'Int32', 1, IN_CELLS)
    if (type == "hex") call add_array ('types', 'UInt8', 1, IN_CELLS)

    call add_array ('Level', 'Int32', 1, IN_CELL_DATA)
    do ivar = 2, 4
       if (.not. layer_var (ivar)) call add_array (var_name (ivar), 'Float32', 1, IN_CELL_DATA)
    end do
    do k = 1, size (layers)
       if (layers(k) == 0) then ! surface layer: surface temperature only
          call add_array (layer_name (5, 0), 'Float32', 1, IN_CELL_DATA)
       else
          do ivar = 3, nvar
             if (layer_var (ivar)) call add_array (layer_name (ivar, layers(k)), 'Float32', 1, IN_CELL_DATA)
          end do
       end if
    end do

    write (isv, '(i4.4)') int(iwrite, kind=4)
    if (type == "tri") then
       vtk_file = trim(run_id)//"_"//isv//"_tri.vtp"
    else
       vtk_file = trim(run_id)//"_"//isv//"_hex.vtu"
    end if
    open (unit=VTK_UNIT, file=vtk_file, form="unformatted", access="stream", status="replace")
    write (VTK_UNIT) vtk_header (type)
    data_size = 0
  contains
    subroutine add_array (name, dtype, ncomp, in)
      implicit none
      character(len=*), intent(in) :: name, dtype
      integer,          intent(in) :: ncomp, in

      character(len=32) :: name32
      character(len=7)  :: type7

      name32 = name; type7 = dtype
      narr = narr + 1
      arr_name   = [arr_name,   name32]
      arr_type   = [arr_type,   type7]
      arr_ncomp  = [arr_ncomp,  ncomp]
      arr_in     = [arr_in,     in]
      arr_offset = [arr_offset, 0_8]
    end subroutine add_array
  end subroutine vtk_open


  function vtk_header (type) result(text)
    ! XML part of the file, up to the start of the appended data (its first byte follows the underscore)
    implicit none

    character(len=3), intent(in)  :: type
    character(len=:), allocatable :: text

    integer           :: i, k
    character(len=12) :: s1, s2
    character(len=24) :: s3
    character(len=:), allocatable :: dataset, order

    if (transfer (1_4, 'a') == achar (1)) then
       order = 'LittleEndian'
    else
       order = 'BigEndian'
    end if
    if (type == "tri") then
       dataset = 'PolyData'
    else
       dataset = 'UnstructuredGrid'
    end if

    text = '<?xml version="1.0"?>'//lf// &
         '<VTKFile type="'//dataset//'" version="1.0" byte_order="'//order// &
         '" header_type="UInt64" compressor="vtkZLibDataCompressor">'//lf// &
         '  <'//dataset//'>'//lf//'    <FieldData>'//lf

    write (s1, '(i12)') size (layers)
    text = text//'      <DataArray type="Int32" Name="Layers" NumberOfTuples="'//trim(adjustl(s1))//'" format="ascii">'
    do k = 1, size (layers)
       write (s1, '(i12)') layers(k)
       text = text//' '//trim(adjustl(s1))
    end do
    write (s3, '(es24.16)') time / DAY
    text = text//' </DataArray>'//lf// &
         '      <DataArray type="Float64" Name="TimeValue" NumberOfTuples="1" format="ascii"> '//trim(adjustl(s3))// &
         ' </DataArray>'//lf//'    </FieldData>'//lf

    write (s2, '(i12)') ncell
    if (type == "tri") then
       write (s1, '(i12)') nvertex
       text = text//'    <Piece NumberOfPoints="'//trim(adjustl(s1))// &
            '" NumberOfVerts="0" NumberOfLines="0" NumberOfStrips="0" NumberOfPolys="'//trim(adjustl(s2))//'">'//lf
    else
       write (s1, '(i12)') ncell * HEX_VERT
       text = text//'    <Piece NumberOfPoints="'//trim(adjustl(s1))//'" NumberOfCells="'//trim(adjustl(s2))//'">'//lf
    end if

    text = text//'      <Points>'//lf
    call arrays (IN_POINTS)
    text = text//'      </Points>'//lf//'      <CellData>'//lf
    call arrays (IN_CELL_DATA)
    if (type == "tri") then
       text = text//'      </CellData>'//lf//'      <Polys>'//lf
       call arrays (IN_CELLS)
       text = text//'      </Polys>'//lf
    else
       text = text//'      </CellData>'//lf//'      <Cells>'//lf
       call arrays (IN_CELLS)
       text = text//'      </Cells>'//lf
    end if
    text = text//'    </Piece>'//lf//'  </'//dataset//'>'//lf//'  <AppendedData encoding="raw">'//lf//'   _'
  contains
    subroutine arrays (in)
      implicit none
      integer, intent(in) :: in

      character(len=20) :: off
      character(len=12) :: nc

      do i = 1, narr
         if (arr_in(i) /= in) cycle
         write (off, '(i20.20)') arr_offset(i)
         write (nc,  '(i12)')    arr_ncomp(i)
         text = text//'        <DataArray type="'//trim(arr_type(i))//'" Name="'//trim(arr_name(i))// &
              '" NumberOfComponents="'//trim(adjustl(nc))//'" format="appended" offset="'//off//'"/>'//lf
      end do
    end subroutine arrays
  end function vtk_header


  subroutine vtk_write_grid (type)
    ! Points and cells
    implicit none

    character(len=3), intent(in) :: type

    integer                 :: i
    integer(4), allocatable :: ints(:)
    integer(1), allocatable, target :: types(:)

    integer(1), parameter :: VTK_POLYGON = 7

    call put_real (array_index ('Points'), vert_coord_unique)

    if (type == "tri") then
       call put_int (array_index ('connectivity'), cell_vert_index(1:nvert*ncell))
    else
       ints = [(i, i = 0, nvert*ncell-1)]
       call put_int (array_index ('connectivity'), ints)
    end if
    ints = [(nvert*i, i = 1, ncell)]
    call put_int (array_index ('offsets'), ints)

    if (type == "hex") then
       allocate (types(ncell)); types = VTK_POLYGON
       call put_bytes (array_index ('types'), c_loc (types), int (ncell, c_long))
    end if
  end subroutine vtk_write_grid


  subroutine vtk_fixed_fields
    ! The fields that do not depend on the layer, from layer 1
    implicit none

    integer :: ivar

    call put_int (array_index ('Level'), int (cell_data(1:nvar*(ncell-1)+1:nvar), kind=4))
    do ivar = 2, 4
       if (.not. layer_var (ivar)) call put_real (array_index (var_name (ivar)), cell_data(ivar:nvar*(ncell-1)+ivar:nvar))
    end do
  end subroutine vtk_fixed_fields


  subroutine vtk_layer (k)
    ! The fields of layer k (layer 0: the surface temperature)
    implicit none

    integer, intent(in) :: k

    integer :: ivar

    do ivar = 3, nvar
       if ((k == 0 .and. ivar == 5) .or. (k > 0 .and. layer_var (ivar))) &
            call put_real (array_index (layer_name (ivar, k)), cell_data(ivar:nvar*(ncell-1)+ivar:nvar))
    end do
  end subroutine vtk_layer


  subroutine vtk_close
    ! Ends the appended data and rewrites the header with the arrays' offsets
    implicit none

    write (VTK_UNIT) lf//'  </AppendedData>'//lf//'</VTKFile>'//lf
    write (VTK_UNIT, pos=1) vtk_header (vtk_type)
    close (VTK_UNIT)
    call index_export (vtk_file)
    deallocate (arr_name, arr_type, arr_ncomp, arr_in, arr_offset)
  end subroutine vtk_close


  integer function array_index (name) result(i)
    implicit none
    character(len=*), intent(in) :: name

    do i = 1, narr
       if (arr_name(i) == name) return
    end do
    error stop 'io_vtk: array not in the file'
  end function array_index


  subroutine put_real (i, a)
    implicit none
    integer,          intent(in) :: i
    real(sp), target, contiguous, intent(in) :: a(:)

    call put_bytes (i, c_loc (a), 4_c_long * size (a, kind=c_long))
  end subroutine put_real


  subroutine put_int (i, a)
    implicit none
    integer,            intent(in) :: i
    integer(4), target, contiguous, intent(in) :: a(:)

    call put_bytes (i, c_loc (a), 4_c_long * size (a, kind=c_long))
  end subroutine put_int


  subroutine put_bytes (i, src, nbytes)
    ! Appends array i (nbytes contiguous bytes at src) zlib-compressed in VTK's block format: a header of UInt64 (number
    ! of blocks, uncompressed block size, uncompressed size of the last block if partial, else 0, compressed size of each
    ! block), then the blocks
    implicit none

    integer,         intent(in) :: i
    type(c_ptr),     intent(in) :: src
    integer(c_long), intent(in) :: nbytes

    integer                              :: b, nblock
    integer(c_long)                      :: blen, clen, used
    integer(8),              allocatable :: head(:)
    integer(c_int8_t), allocatable, target :: zbuf(:)

    nblock = int ((nbytes + ZBLOCK - 1) / ZBLOCK)
    allocate (head(3+nblock), zbuf(compress_bound (ZBLOCK) * max (nblock, 1)))
    head(1) = nblock; head(2) = ZBLOCK; head(3) = mod (nbytes, ZBLOCK)
    used = 0
    do b = 1, nblock
       blen = min (ZBLOCK, nbytes - (b-1)*ZBLOCK)
       clen = size (zbuf, kind=c_long) - used
       if (compress2 (c_loc (zbuf(used+1)), clen, offset_ptr (src, (b-1)*ZBLOCK), blen, ZLEVEL) /= 0) &
            error stop 'io_vtk: zlib compress2 failed'
       head(3+b) = clen
       used = used + clen
    end do
    arr_offset(i) = data_size
    write (VTK_UNIT) head, zbuf(1:used)
    data_size = data_size + 8*size (head) + used
  end subroutine put_bytes


  type(c_ptr) function offset_ptr (p, off)
    ! p + off bytes
    implicit none
    type(c_ptr),     intent(in) :: p
    integer(c_long), intent(in) :: off

    offset_ptr = transfer (transfer (p, 0_c_intptr_t) + int (off, c_intptr_t), p)
  end function offset_ptr


  subroutine find_vertices (k, type)
    ! Computes the data of the active cells of layer k on grid type "tri" or "hex" and gathers it on rank 0 (cell_data);
    ! for the first layer exported (grid_found false) also finds and gathers the cells' vertices

    implicit none

    integer(4),       intent(in) :: k
    character(len=3), intent(in) :: type

    integer(4) :: d, i, j, l, r
    integer(4) :: displs(n_process), ncell_glo(n_process)
    integer(4) :: ncoord_unique_glo(n_process), nvertex_unique_glo(n_process), ncell_vert_index_glo(n_process)
    integer(4) :: ncell_grid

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

    ncell_grid = ncell
    ncell = sum_int (ncell_loc)               ! number of active cells
    if (grid_found .and. ncell /= ncell_grid) error stop 'io_vtk: the active cells differ between layers'

    call gather_vec (nvar * ncell_loc,   ncell_glo,         cell_data_loc,         cell_data)

    if (.not. grid_found) &
         call gather_vec (ncoord_unique_loc,  ncoord_unique_glo, vert_coord_unique_loc, vert_coord_unique)

    if (type == "tri" .and. .not. grid_found) then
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
    ! Data of the active triangles of (i,j), and their unique vertices if the grid has not been found yet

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

          if (.not. grid_found) then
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
          call grow_int (cell_vert_index_loc, nvert*ncell_loc)        ! add to cell vertices array
          cell_vert_index_loc(nvert*(ncell_loc-1)+1:nvert*ncell_loc) = new_vert_index
          end if

          if (zlev >= 1) then
             call compute_data                                        ! compute cell data
          elseif (zlev == 0) then
             call compute_data_surf
          end if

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
      outv(3) = hex2tri2 (real(penal_node(zlev)%data(d)%elts(neigh_id),kind=sp), hex_area, tri_area, t)  ! penalization mask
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
      outv(10) = hex2tri2 (real(0.5_dp * (dom%geopot_lower%elts(neigh_id) + dom%geopot%elts(neigh_id)) / grav_accel, kind=sp), &
           hex_area, tri_area, t)                                                  ! geopotential height of the layer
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
      outv(3) = hex2tri2 (real(penal_node(1)%data(d)%elts(neigh_id),kind=sp),   hex_area, tri_area, t)  ! layer 1's mask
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

       if (.not. grid_found) then ! vertices of the hexagon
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
       end if

       if (zlev >= 1) then
          call compute_data
       else
          call compute_data_surf
       end if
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
      outv(10) = real (0.5_dp * (dom%geopot_lower%elts(id+1) + dom%geopot%elts(id+1)) / grav_accel, kind=sp) ! geopot. height
      outv(11) = real (dom%press%elts(id+1) / Ps,          kind=sp) ! P/Ps
      outv(12) = real (rho_dz / ref_density,               kind=sp) ! dz
    end subroutine compute_data


    subroutine compute_data_surf
      ! Surface layer 0 (Simple physics): the surface temperature, as the triangle grid's layer 0; the layer fields of
      ! the atmosphere (vel_vert, press, ...) have no layer 0
      implicit none

      outv = 0.0
      outv(1) = active_level%data(d)%elts(id+1)                                                      ! level
      outv(2) = real (topography%data(d)%elts(id+1), kind=sp)                                        ! topography
      outv(3) = real (dom%mask_n%elts(id+1),         kind=sp)                                        ! mask
      outv(5) = real (sol(S_TEMP,0)%data(d)%elts(id+1) + sol_mean(S_TEMP,0)%data(d)%elts(id+1), kind=sp) ! surface temperature
    end subroutine compute_data_surf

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
    ! Computes vertical velocity in pressure coordinates OMEGA = D_t P [Pa/s] (compressible), stored in vel_vert
    ! (OMEGA > 0 corresponds to negative vertical velocity, w < 0). The layers are material between remaps, so the pressure
    ! p_k at the middle of layer k moves with d p_k/dt = - g Sum_{j above k} div(mu_j u_j) (mean of its two interfaces), and
    !    OMEGA_k = d p_k/dt + u_k.grad(p_k)
    ! p_k is the pressure given by the masses above: it equals A_k + B_k p_s only just after a vertical remap
    implicit none

    call update_bdry (sol, NONE, 912, rows=[TREND_ROWS])

    ! trend(S_MASS,k) = + div(mu u) of each layer, through the transform of the masses (vertical_velocity). vel_vert holds
    ! the wavelets
    call layer_mass_divergence
    call WT_after_scalar (trend(S_MASS,1:zlevels), vel_vert)

    call apply_bdry (cal_omega, z_null, 0, 1)

    vel_vert%bdry_uptodate = .false.
    call update_bdry (vel_vert, NONE, rows=Halo_Rows (0, 1))
  end subroutine omega_velocity


  subroutine layer_mass_divergence
    ! trend(S_MASS,k) = + div(mu u) of every layer k at every level, mu the total mass (sol + sol_mean): step1 itype 7, the
    ! coarse values restricted from the finer level (cpt_or_restr_flux, an odd flux). The fluxes are in horiz_flux(S_TEMP),
    ! and those of level l+1 are read at level l: one layer at a time over all the levels. Expects sol up to date in the halo
    implicit none

    integer :: d, j, k, l

    do k = 1, zlevels
       do l = level_end, level_start, -1
          do d = 1, size(grid)
             mass   =>      sol(S_MASS,k)%data(d)%elts
             mean_m => sol_mean(S_MASS,k)%data(d)%elts
             velo   =>      sol(S_VELO,k)%data(d)%elts
             h_flux => horiz_flux(S_TEMP)%data(d)%elts
             do j = 1, grid(d)%lev(l)%length
                call step1 (dom=grid(d), p=grid(d)%lev(l)%elts(j), itype=7)
             end do
             nullify (mass, mean_m, velo)
             if (l < level_end) call cpt_or_restr_flux (grid(d), l, trend(S_MASS,k)%data(d)%elts, PLUS_DIV)
             nullify (h_flux)
          end do
          horiz_flux(S_TEMP)%bdry_uptodate = .false.
          call update_bdry (horiz_flux(S_TEMP), l, 913, rows=Halo_Rows (2, 1))

          do d = 1, size(grid)
             dscalar => trend(S_MASS,k)%data(d)%elts
             h_flux  => horiz_flux(S_TEMP)%data(d)%elts
             do j = 1, grid(d)%lev(l)%length
                call apply_onescale_to_patch (cal_div, grid(d), grid(d)%lev(l)%elts(j), z_null, 0, 1)
             end do
             nullify (dscalar, h_flux)
          end do

          trend(S_MASS,k)%bdry_uptodate = .false.
          call update_bdry (trend(S_MASS,k), l, 923, rows=ALL_ROWS)
       end do
    end do
  end subroutine layer_mass_divergence


  subroutine cal_omega (dom, i, j, zlev, offs, dims)
    ! OMEGA = - g Sum_above div(mu u) + u.grad(p) (omega_velocity)

    implicit none

    type(Domain), intent(inout) :: dom
    integer(4),   intent(in)    :: i, j, zlev
    integer(4),   intent(in)    :: offs(N_BDRY+1)
    integer(4),   intent(in)    :: dims(2,N_BDRY+1)

    integer(4) :: d, id, idE, idNE, idN, idW, idSW, idS, k
    real(dp)   :: div_mass(0:zlevels)
    real(dp)   :: p(1:zlevels), pE(1:zlevels), pNE(1:zlevels), pN(1:zlevels), pW(1:zlevels), pSW(1:zlevels), pS(1:zlevels)

    d    = dom%id + 1
    id   = idx (i,   j,   offs, dims)
    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)
    idW  = idx (i-1, j,   offs, dims)
    idSW = idx (i-1, j-1, offs, dims)
    idS  = idx (i,   j-1, offs, dims)

    ! Vertically integrate div(mass flux) from top to bottom (results at interfaces)
    div_mass(zlevels) = 0.0_dp ! zero flux at top interface
    do k = zlevels-1, 0, -1
       div_mass(k) = div_mass(k+1) + trend(S_MASS,k+1)%data(d)%elts(id+1)
    end do

    p   = layer_pressures (id);  pE = layer_pressures (idE); pNE = layer_pressures (idNE); pN = layer_pressures (idN)
    pW  = layer_pressures (idW); pSW = layer_pressures (idSW); pS = layer_pressures (idS)

    do k = 1, zlevels
       velo => sol(S_VELO,k)%data(d)%elts

       ! u.grad(p) at the node: (1/2A) Sum_6 (p_head - p_tail) u_e pedlen_e over the hexagon's six edges (as u_grad_z of cal_w)
       vel_vert(k)%data(d)%elts(id+1) = - grav_accel * interp (div_mass(k-1), div_mass(k)) + ( &
              (pE(k)  - p(k))   * flux (EDGE*id  +RT+1) + (p(k) - pNE(k)) * flux (EDGE*id  +DG+1) &
            + (pN(k)  - p(k))   * flux (EDGE*id  +UP+1) + (p(k) - pW(k))  * flux (EDGE*idW +RT+1) &
            + (pSW(k) - p(k))   * flux (EDGE*idSW+DG+1) + (p(k) - pS(k))  * flux (EDGE*idS +UP+1)) &
            * dom%areas%elts(id+1)%hex_inv / 2

       nullify (velo)
    end do

  contains

    function layer_pressures (id_n) result(val)
      ! Pressure at the middle of every layer at node id_n (counted from 0), less the constant P_top
      implicit none

      integer(4), intent(in) :: id_n
      real(dp)               :: val(1:zlevels)

      integer(4) :: l
      real(dp)   :: dp_l, p_upper

      p_upper = 0.0_dp
      do l = zlevels, 1, -1
         dp_l    = grav_accel * (sol_mean(S_MASS,l)%data(d)%elts(id_n+1) + sol(S_MASS,l)%data(d)%elts(id_n+1))
         val(l)  = p_upper + dp_l / 2
         p_upper = p_upper + dp_l
      end do
    end function layer_pressures


    real(dp) function flux (id_e)
      implicit none
      integer(4), intent(in) :: id_e

      flux = velo(id_e) * dom%pedlen%elts(id_e)
    end function flux
  end subroutine cal_omega


  subroutine vertical_velocity
    ! Computes vertical velocity w [m/s] (incompressible), stored in vel_vert. The layers are material between remaps, so
    ! the height z_k of layer k moves with d z_k/dt = - Sum_{j below k} div(mu_j u_j)/rho_j (layer value: mean of its two
    ! interfaces; rho_j the porous density, as z_i), and
    !    w_k = d z_k/dt + u_k.grad(z_k)
    ! The numerical diffusion of the layer masses also moves the interfaces but is not a velocity: it is left out.
    ! w = 0 at a flat bottom at rest. Without mode_split w at the top layer includes the free-surface tendency.
    !
    ! With mode_split the sum over the whole column is not the free-surface tendency: the free surface moves with the mean
    ! of the column fluxes at the two ends of the step, and each level solves for its own. The layers are dilated to it
    ! (barotropic_correction), so the column sum is removed with the same dilation, linear in height; w then omits the
    ! free-surface tendency
    implicit none

    call update_bdry (sol, NONE, 912, rows=[TREND_ROWS])

    ! trend(S_MASS,k) = + div(mu u) of each layer, through the transform that the masses take each step: it rebuilds a fine
    ! node's mass from the coarse node, so where the coarse fluxes are not all restricted (the adjacent zone of a refined
    ! region) the layers do not follow the fine node's own divergence. vel_vert holds the wavelets
    call layer_mass_divergence
    call WT_after_scalar (trend(S_MASS,1:zlevels), vel_vert)

    call apply_bdry (cal_w, z_null, 0, 1)

    vel_vert%bdry_uptodate = .false.
    call update_bdry (vel_vert, NONE, 917, rows=Halo_Rows (0, 1))
  end subroutine vertical_velocity


  subroutine cal_w (dom, i, j, zlev, offs, dims)
    ! Vertical velocity w = - Sum_below div(mu u)/rho + u.grad(z), less the column sum with mode_split (vertical_velocity)

    implicit none

    type(Domain), intent(inout) :: dom
    integer(4),   intent(in)    :: i, j, zlev
    integer(4),   intent(in)    :: offs(N_BDRY+1)
    integer(4),   intent(in)    :: dims(2,N_BDRY+1)

    integer(4) :: d, id, k
    real(dp)   :: dz_dt(0:zlevels), height(0:zlevels)

    d   = dom%id + 1
    id  = idx (i, j, offs, dims)

    ! Vertically integrate - div(mass flux)/rho from the bottom up (results at interfaces)
    dz_dt(0) = 0.0_dp ! the bottom does not move
    do k = 1, zlevels
       dz_dt(k) = dz_dt(k-1) - trend(S_MASS,k)%data(d)%elts(id+1) / porous_density (d, id+1, k)
    end do

    ! Remove the column sum by layer dilation (vertical_velocity)
    if (mode_split) then
       height(0) = 0.0_dp ! height of the interfaces above the bottom
       do k = 1, zlevels
          height(k) = height(k-1) + (sol_mean(S_MASS,k)%data(d)%elts(id+1) + sol(S_MASS,k)%data(d)%elts(id+1)) &
               / porous_density (d, id+1, k)
       end do
       dz_dt = dz_dt - height / height(zlevels) * dz_dt(zlevels)
    end if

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


end module io_vtk_mod
