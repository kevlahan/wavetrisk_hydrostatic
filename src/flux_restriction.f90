module flux_restriction_mod
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  !   Flux restriction R_F of the adaptive grid (cpt_or_restr_flux), and the marks of the coarse nodes whose results the
  !   restrictions overwrite, which the kernels of ops_mod skip (build_rskip, rskip_set).
  !
  !   Used by every multilevel divergence: the trends (multi_level_mod), horizontal diffusion (horiz_diffusion_mod) and the
  !   vertical velocity of the export (io_vtk_mod).
  !
  !   The indices and factors of the restriction, and the marks, depend on the grid and its masks only, not on the solution.
  !   start_flux_restriction computes them at the first evaluation on a grid, and they are kept until the grid or its masks
  !   change: until halo_epoch (comm_mpi_mod, every change of the patches) or mask_epoch (mask_mod, every adapt) advances.
  !   A call of cpt_or_restr_flux on a grid that has no such plan yet computes its own.
  !
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  use kind_mod,   only : dp
  use shared_mod, only : bfly_no2, nghb_pt, hex_sides, hex_s_offs, N_BDRY, N_CHDRN, &
       ADJZONE, EDGE, MM, MP, PM, PP, UMZ, UPZ, UZM, UZP, VMM, VMPP, VMP, VPM, VPMM, VPP, WMM, WMP, WPM, WPP, WMMM, WPPP, &
       is_zero, level_end, level_start, RT, DG, UP, z_null

  use comm_mpi_mod,    only : halo_epoch
  use domain_ops_mod,  only : apply_interscale_to_patch, apply_interscale_to_patch3, apply_onescale_to_patch, &
       compute_owned_onescale_to_patch, kept_owner
  use mask_mod,        only : mask_epoch, restricted_edge, restricted_node
  use ops_mod,         only : rskip, rskip_on, RSKIP_STEP1, RSKIP_FLUX, RSKIP_GRAD
  use patch_mod,       only : PATCH_SIZE

  use domain_mod, only : Domain, grid, h_flux, ed_idx, idx, idx2, chd_offs, get_offs_Domain

  implicit none

  private
  public :: cpt_or_restr_flux, free_flux_restriction, rskip_set, start_flux_restriction

  ! What a field passed to cpt_or_restr_flux holds: the tendency - div F (scalar_trend) or the divergence + div F (flux_div)
  real(dp), parameter, public :: MINUS_DIV = -1.0_dp, PLUS_DIV = 1.0_dp

  ! Restriction plan: the indices and the geometric factors of the flux restriction at each parent edge it sets
  type :: restriction_edge
     integer  :: stencil(20), mz, pz, mm2, pm2, pp2, mp2
     real(dp) :: area(2), ol_area(4) ! factors of the fine fluxes and of div_fine in part_coarse_flux
     real(dp) :: ol_flux(5)          ! factors of the differences of div_fine in coarse_flux
  end type

  type :: restriction_point
     integer :: parent, center, east, northeast, north, southeast, south2east, west2, north_west2
     logical :: active(RT:UP)
     type(restriction_edge) :: edge(RT:UP)
  end type

  type :: restriction_plan
     type(restriction_point), allocatable :: point(:)
  end type
  type(restriction_plan), allocatable :: rhs_plan(:,:)
  integer :: plan_halo_epoch = -1, plan_mask_epoch = -1 ! halo_epoch and mask_epoch of rhs_plan and rflags

  ! Restriction-covered coarse nodes (ops_mod, RESTRICTION-COVERED COARSE WORK): per Domain, one integer of bits per node,
  ! built by build_rskip once per grid. Bits B_A + e: owned edge e is an R_F edge; B_V + e: owned edge e is a
  ! restricted parent edge of the velocity trend; B_NR: scalar-restriction node; B_S: du_trend computed; B_QN: qe read
  ! by a du_trend; then the RSKIP_* bits of ops_mod
  type :: rskip_flags
     integer, allocatable :: f(:)
  end type rskip_flags
  type(rskip_flags), allocatable, target :: rflags(:)
  integer, pointer :: fl(:) => null()
  integer, parameter :: B_A = 0, B_V = 3, B_NR = 6, B_S = 7, B_QN = 8

  
contains


  subroutine start_flux_restriction
    ! Start of an evaluation: the plans, built at first use, and the marks of the covered coarse nodes, if those of the last
    ! evaluation are not those of the present grid
    if (plan_current ()) return
    call free_flux_restriction
    allocate (rhs_plan(size(grid),level_start:level_end))
    call build_rskip
    plan_halo_epoch = halo_epoch
    plan_mask_epoch = mask_epoch
  end subroutine start_flux_restriction


  subroutine free_flux_restriction
    ! Free the plans (also at a restart, multi_level_mod free_layer_scratch)
    if (allocated (rhs_plan)) deallocate (rhs_plan)
  end subroutine free_flux_restriction


  logical function plan_current ()
    ! Whether rhs_plan and rflags are those of the present grid and masks
    plan_current = allocated (rhs_plan) .and. plan_halo_epoch == halo_epoch .and. plan_mask_epoch == mask_epoch
  end function plan_current


  subroutine cpt_or_restr_flux (dom, l, div_fine, div_sign)
    ! Flux restriction R_F: sets h_flux at the restricted edges of level l (mask_mod) from level l+1, so that the divergence
    ! at level l is the scalar restriction R_p of the divergence at level l+1: div (R_F F) = R_p (div F) at a coarse node
    ! whose edges are all restricted.
    !    R_F F = P(F) + S(F) - C(div F)
    ! P + S are sums of fine fluxes (part_coarse_flux, interp_flux). C moves the divergence of the fine cells that two
    ! coarse cells share into the flux between these two (the overlap area terms of part_coarse_flux, and coarse_flux).
    ! C needs - div F. The model stores both signs: a tendency is - div F (scalar_trend), a divergence or a Laplacian is
    ! + div F (flux_div, cal_div). So the caller passes the field and says which it is:
    !    div_fine = div_sign * div (h_flux) at level l+1, valid in the halo; div_sign = MINUS_DIV or PLUS_DIV.
    ! With the wrong sign the total is still conserved, but the coarse divergence is no longer the restriction of the fine.
    
    implicit none
    
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: l
    real(dp),     intent(in), contiguous :: div_fine(:)
    real(dp),     intent(in)    :: div_sign

    type(restriction_plan) :: one_pass

    if (plan_current ()) then
       associate(plan => rhs_plan(dom%id+1,l))
         if (.not.allocated(plan%point)) call build_restriction_plan(dom, l, plan)
         call apply_restriction_plan(dom, plan, h_flux, div_fine, div_sign)
       end associate
    else
       ! A caller outside the trends, on a grid that no trend has been computed on yet
       call build_restriction_plan(dom, l, one_pass)
       call apply_restriction_plan(dom, one_pass, h_flux, div_fine, div_sign)
    end if
  end subroutine cpt_or_restr_flux


  subroutine build_restriction_plan(dom, l, plan)
    type(Domain), intent(inout) :: dom
    integer, intent(in) :: l
    type(restriction_plan), intent(out) :: plan
    integer :: pass, n, patch, c, p_par, p_chd, i, j, parent
    integer :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1), dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)
    logical :: active(RT:UP)

    ! Count first so storage scales with eligible destinations on this Domain.
    do pass = 1, 2
       n = 0
       do patch = 1, dom%lev(l)%length
          p_par = dom%lev(l)%elts(patch)
          call get_offs_Domain(dom, p_par, offs_par, dims_par)
          do c = 1, N_CHDRN
             p_chd = dom%patch%elts(p_par+1)%children(c)
             if (p_chd <= 0) cycle
             if (pass == 2) call get_offs_Domain(dom, p_chd, offs_chd, dims_chd)
             ! The original traversal excludes child coordinates >= PATCH_SIZE on both axes.
             do j = 0, PATCH_SIZE/2-1
                do i = 0, PATCH_SIZE/2-1
                   parent = EDGE*idx(i+chd_offs(1,c), j+chd_offs(2,c), offs_par, dims_par)+1
                   ! Restriction plan: the parent edges that the restriction sets (mask_mod set_restriction)
                   active = [restricted_edge (dom, parent-1+RT), restricted_edge (dom, parent-1+DG), &
                        restricted_edge (dom, parent-1+UP)]
                   if (.not.any(active)) cycle
                   n = n+1
                   if (pass == 2) call restriction_indices(dom, plan%point(n), parent, active, 2*i, 2*j, offs_chd, dims_chd)
                end do
             end do
          end do
       end do
       if (pass == 1) allocate(plan%point(n))
    end do
  end subroutine build_restriction_plan


  subroutine restriction_indices(dom, point, parent, active, i_chd, j_chd, offs_chd, dims_chd)
    type(Domain), intent(in) :: dom
    type(restriction_point), intent(out) :: point
    integer, intent(in) :: parent, i_chd, j_chd, offs_chd(N_BDRY+1), dims_chd(2,N_BDRY+1)
    logical, intent(in) :: active(RT:UP)
    integer :: e, i, j

    point%parent = parent
    point%active = active
    i = i_chd
    j = j_chd
    point%center = idx(i,j,offs_chd,dims_chd)
    point%east = idx(i+1,j,offs_chd,dims_chd)
    point%northeast = idx(i+1,j+1,offs_chd,dims_chd)
    point%north = idx(i,j+1,offs_chd,dims_chd)
    point%southeast = idx(i+1,j-1,offs_chd,dims_chd)
    point%south2east = idx(i+1,j-2,offs_chd,dims_chd)
    point%west2 = idx(i-2,j,offs_chd,dims_chd)
    point%north_west2 = idx(i-2,j+1,offs_chd,dims_chd)
    do e = RT, UP
       i = i_chd + merge(0, 1, e == UP)
       j = j_chd + merge(0, 1, e == RT)
       ! Interpolation always uses RT and UP, including for a DG-only write.
       if (active(e) .or. e /= DG) call get_indices(dom, i, j, e, offs_chd, dims_chd, point%edge(e)%stencil)
       if (active(e)) call coarse_factors(dom, i, j, e, offs_chd, dims_chd, point%edge(e))
    end do
  end subroutine restriction_indices


  subroutine coarse_factors(dom, i, j, e, offs, dims, edge)
    ! Indices and geometric factors of part_coarse_flux and coarse_flux, from the overlap areas of the fine cells
    type(Domain), intent(in) :: dom
    integer, intent(in) :: i, j, e, offs(N_BDRY+1), dims(2,N_BDRY+1)
    type(restriction_edge), intent(inout) :: edge
    integer  :: id, id_mp, id_pp, id_pm, id_mm
    real(dp) :: area(2), ol_area(4)

    id    = idx (i, j, offs, dims)
    id_mp = edge%stencil(MP+1)
    id_pp = edge%stencil(PP+1)
    id_pm = edge%stencil(PM+1)
    id_mm = edge%stencil(MM+1)

    edge%mz  = idx2 (i, j, nghb_pt(:,hex_s_offs(e+1) + 1 + 1), offs, dims)
    edge%pz  = idx2 (i, j, nghb_pt(:,hex_s_offs(e+1) + 4 + 1), offs, dims)
    edge%mm2 = idx2 (i, j, bfly_no2(:,1,e+1), offs, dims)
    edge%pm2 = idx2 (i, j, bfly_no2(:,2,e+1), offs, dims)
    edge%pp2 = idx2 (i, j, bfly_no2(:,3,e+1), offs, dims)
    edge%mp2 = idx2 (i, j, bfly_no2(:,4,e+1), offs, dims)

    associate (ol => dom%overl_areas%elts, hex => dom%areas%elts)
      area         = ol(id+1)%a(1:2)
      ol_area(1:2) = ol(id+1)%split
      ol_area(3:4) = ol(id+1)%a(3:4) - ol_area(1:2)

      area(1) = area(1) + ol_area(1) + ol_area(4)
      area(2) = area(2) + ol_area(2) + ol_area(3)
      edge%area = area / sum(area)

      edge%ol_area(1) = ol(id_pp+1)%split(1)
      edge%ol_area(2) = ol(id_mm+1)%split(2)
      edge%ol_area(3) = ol(id_mp+1)%a(3) - ol(id_mp+1)%split(1)
      edge%ol_area(4) = ol(id_pm+1)%a(4) - ol(id_pm+1)%split(2)

      edge%ol_flux(1) = ol(id+1)%a(1)*ol(id+1)%a(2)*hex(id+1)%hex_inv &
           + ol(id_mp+1)%a(2)*ol(id_mp+1)%a(3)*hex(id_mp+1)%hex_inv &
           + ol(id_pp+1)%a(1)*ol(id_pp+1)%a(3)*hex(id_pp+1)%hex_inv &
           + ol(id_pm+1)%a(1)*ol(id_pm+1)%a(4)*hex(id_pm+1)%hex_inv &
           + ol(id_mm+1)%a(2)*ol(id_mm+1)%a(4)*hex(id_mm+1)%hex_inv
      edge%ol_flux(2) = ol(id_pp+1)%a(3)*ol(id_pp+1)%a(4)*hex(id_pp+1)%hex_inv * 0.5_dp
      edge%ol_flux(3) = ol(id_pm+1)%a(3)*ol(id_pm+1)%a(4)*hex(id_pm+1)%hex_inv * 0.5_dp
      edge%ol_flux(4) = ol(id_mp+1)%a(3)*ol(id_mp+1)%a(4)*hex(id_mp+1)%hex_inv * 0.5_dp
      edge%ol_flux(5) = ol(id_mm+1)%a(3)*ol(id_mm+1)%a(4)*hex(id_mm+1)%hex_inv * 0.5_dp
    end associate

    ! Beside a pentagon a second neighbour can be a slot that stands for no node: its weight is zero, and its value may be
    ! invalid (HALO RULES 6 (b)). A term of zero weight reads mz or pz instead
    if (is_zero (edge%ol_flux(2))) edge%pp2 = edge%mz
    if (is_zero (edge%ol_flux(3))) edge%pm2 = edge%mz
    if (is_zero (edge%ol_flux(4))) edge%mp2 = edge%pz
    if (is_zero (edge%ol_flux(5))) edge%mm2 = edge%pz
  end subroutine coarse_factors


  subroutine apply_restriction_plan(dom, plan, flux, div_fine, div_sign)
    ! Sets flux (h_flux) at the parent edges of the plan. The order of the operations decides the last bits of the result.
    type(Domain), intent(in) :: dom
    type(restriction_plan), intent(in) :: plan
    real(dp), intent(inout), contiguous :: flux(:)
    real(dp), intent(in), contiguous :: div_fine(:) ! as cpt_or_restr_flux
    real(dp), intent(in) :: div_sign
    integer :: n, e
    real(dp) :: sm_flux(4), p_flux, c_flux

    do n = 1, size(plan%point)
       associate(point => plan%point(n))
         sm_flux = interp_flux(dom, point, flux)
         do e = RT, UP
            if (.not.point%active(e)) cycle
            p_flux = part_coarse_flux(point%edge(e), flux, div_fine, div_sign)
            c_flux = coarse_flux(point%edge(e), div_fine, div_sign)
            flux(point%parent+e) = p_flux + c_flux + sm_flux(e+1) + sm_flux(e+2)
         end do
       end associate
    end do
  end subroutine apply_restriction_plan


  pure function interp_flux(dom, point, flux) result(val)
    type(Domain), intent(in) :: dom
    type(restriction_point), intent(in) :: point
    real(dp), intent(in), contiguous :: flux(:)
    real(dp) :: val(4)

    associate (s => point%edge(RT)%stencil, wgt => dom%R_F_wgt%elts)
      val(1) = - wgt_sum (wgt(point%south2east+1)%enc, flux(s(WPM+1)+1), flux(s(UZM+1)+1), flux(s(VMM+1)+1)) &
           - wgt_sum (wgt(point%southeast+1)%enc, flux(s(VPM+1)+1) - flux(s(UPZ+1)+1), &
           flux(s(WMMM+1)+1) - flux(s(VPMM+1)+1), flux(s(UMZ+1)+1) - flux(s(WMM+1)+1)) ! UPLT S

      val(2) = wgt_sum (wgt(point%center+1)%enc, flux(s(WMP+1)+1), flux(s(UZP+1)+1), flux(s(VPP+1)+1)) &
           + wgt_sum (wgt(point%north+1)%enc, flux(s(VMP+1)+1) - flux(s(UMZ+1)+1), &
           flux(s(WPPP+1)+1) - flux(s(VMPP+1)+1), flux(s(UPZ+1)+1) - flux(s(WPP+1)+1)) ! LORT
    end associate

    associate (s => point%edge(UP)%stencil, wgt => dom%R_F_wgt%elts)
      val(3) = - wgt_sum (wgt(point%east+1)%enc, flux(s(UZM+1)+1), flux(s(VMM+1)+1), flux(s(WPM+1)+1)) &
           - wgt_sum (wgt(point%northeast+1)%enc, flux(s(WMMM+1)+1) - flux(s(VPMM+1)+1), &
           flux(s(UMZ+1)+1) - flux(s(WMM+1)+1), flux(s(VPM+1)+1) - flux(s(UPZ+1)+1)) ! UPLT

      val(4) = wgt_sum (wgt(point%west2+1)%enc, flux(s(UZP+1)+1), flux(s(VPP+1)+1), flux(s(WMP+1)+1)) &
           + wgt_sum (wgt(point%north_west2+1)%enc, flux(s(WPPP+1)+1) - flux(s(VMPP+1)+1), &
           flux(s(UPZ+1)+1) - flux(s(WPP+1)+1), flux(s(VMP+1)+1) - flux(s(UMZ+1)+1)) ! LORT W
    end associate
  end function interp_flux


  pure real(dp) function wgt_sum(wgt, f1, f2, f3)
    real(dp), intent(in) :: wgt(3), f1, f2, f3

    wgt_sum = f1*wgt(1) + f2*wgt(2) + f3*wgt(3)
  end function wgt_sum


  pure function part_coarse_flux(edge, flux, div_fine, div_sign) result(val)
    type(restriction_edge), intent(in) :: edge
    real(dp), intent(in), contiguous :: flux(:), div_fine(:) ! as cpt_or_restr_flux
    real(dp), intent(in) :: div_sign
    real(dp) :: val, ol_area(4)

    ol_area = - div_sign * edge%ol_area ! C needs - div F

    ! 0 + ...: a zero sum has the sign +, which makes every zero of the restricted flux + 0
    associate (s => edge%stencil, area => edge%area)
      val = (0.0_dp + flux(s(UPZ+1)+1)*area(1) + flux(s(UMZ+1)+1)*area(2)) &
           - (flux(s(VMM+1)+1) + flux(s(WMP+1)+1))*area(2) - (flux(s(WPM+1)+1) + flux(s(VPP+1)+1))*area(1) &
           + ol_area(3) * div_fine(s(MP+1)+1) - ol_area(4) * div_fine(s(PM+1)+1) &
           - ol_area(1) * div_fine(s(PP+1)+1) + ol_area(2) * div_fine(s(MM+1)+1)
    end associate
  end function part_coarse_flux


  pure function coarse_flux(edge, div_fine, div_sign) result(val)
    type(restriction_edge), intent(in) :: edge
    real(dp), intent(in), contiguous :: div_fine(:) ! as cpt_or_restr_flux
    real(dp), intent(in) :: div_sign
    real(dp) :: val, div_mz, div_pz

    div_mz = div_fine(edge%mz+1)
    div_pz = div_fine(edge%pz+1)
    val = edge%ol_flux(1) * (div_pz - div_mz) &
         + edge%ol_flux(2) * (div_fine(edge%pp2+1) - div_mz) &
         + edge%ol_flux(3) * (div_fine(edge%pm2+1) - div_mz) &
         + edge%ol_flux(4) * (div_pz - div_fine(edge%mp2+1)) &
         + edge%ol_flux(5) * (div_pz - div_fine(edge%mm2+1))
    val = - div_sign * val ! C needs - div F
  end function coarse_flux


  subroutine get_indices (dom, i, j, e, offs, dims, id_edges)
    
    implicit none
    
    type(Domain), intent(in)  :: dom
    integer,      intent(in)  :: i, j, e
    integer,      intent(in)  :: offs(N_BDRY+1) 
    integer,      intent(in)  :: dims(2,N_BDRY+1)
    integer,      intent(out) :: id_edges(20)

    integer, dimension(2) :: ij_mp, ij_pp, ij_pm, ij_mm

    id_edges(UMZ+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 1 + 1), offs, dims)
    id_edges(UPZ+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 4 + 1), offs, dims)
    id_edges(WMP+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 0 + 1), offs, dims)
    id_edges(VPP+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 5 + 1), offs, dims)
    id_edges(WPM+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 3 + 1), offs, dims)
    id_edges(VMM+1) = ed_idx (i, j, hex_sides(:,hex_s_offs(e+1) + 2 + 1), offs, dims)

    ij_mp = [i, j] + nghb_pt(:,hex_s_offs(e+1) + 0 + 1)
    id_edges(MP+1) = idx (ij_mp(1), ij_mp(2), offs, dims)

    ij_pp = [i, j] + nghb_pt(:,hex_s_offs(e+1) + 5 + 1)
    id_edges(PP+1) = idx (ij_pp(1), ij_pp(2), offs, dims)

    ij_pm = [i, j] + nghb_pt(:,hex_s_offs(e+1) + 3 + 1)
    id_edges(PM+1) = idx (ij_pm(1), ij_pm(2), offs, dims)

    ij_mm = [i, j] + nghb_pt(:,hex_s_offs(e+1) + 2 + 1)

    id_edges(MM+1)   = idx (ij_mm(1), ij_mm(2), offs, dims)

    id_edges(VMP+1)  = ed_idx (ij_mp(1), ij_mp(2), hex_sides (:,(hex_s_offs(e+1) + 4) - 2 + 1), offs, dims)
    id_edges(VMPP+1) = ed_idx (ij_mp(1), ij_mp(2), hex_sides (:, hex_s_offs(e+1) + 1  + 4 + 1), offs, dims)
    id_edges(UZP+1)  = ed_idx (ij_mp(1), ij_mp(2), hex_sides (:, hex_s_offs(e+1) + 0  + 4 + 1), offs, dims)
    id_edges(WPPP+1) = ed_idx (ij_pp(1), ij_pp(2), hex_sides (:,(hex_s_offs(e+1) + 4) - 4 + 1), offs, dims)
    id_edges(WPP+1)  = ed_idx (ij_pp(1), ij_pp(2), hex_sides (:, hex_s_offs(e+1) + 1  + 2 + 1), offs, dims)
    id_edges(VPM+1)  = ed_idx (ij_pm(1), ij_pm(2), hex_sides (:, hex_s_offs(e+1) + 1  + 4 + 1), offs, dims)
    id_edges(VPMM+1) = ed_idx (ij_pm(1), ij_pm(2), hex_sides (:,(hex_s_offs(e+1) + 4) - 2 + 1), offs, dims)
    id_edges(UZM+1)  = ed_idx (ij_pm(1), ij_pm(2), hex_sides (:,(hex_s_offs(e+1) + 3) - 2 + 1), offs, dims)
    id_edges(WMMM+1) = ed_idx (ij_mm(1), ij_mm(2), hex_sides (:, hex_s_offs(e+1) + 1  + 2 + 1), offs, dims)
    id_edges(WMM+1)  = ed_idx (ij_mm(1), ij_mm(2), hex_sides (:,(hex_s_offs(e+1) + 4) - 4 + 1), offs, dims)
  end subroutine get_indices


  subroutine rskip_set (d, l)
    ! Skip the restriction-covered coarse nodes of Domain d in the next kernel calls at level l < level_end
    integer, intent(in) :: d, l

    rskip    => rflags(d)%f
    rskip_on = l < level_end
  end subroutine rskip_set


  subroutine build_rskip
    ! Mark the restriction-covered coarse nodes (ops_mod, RESTRICTION-COVERED COARSE WORK) of every Domain, at the levels
    ! level_start..level_end-1, from the masks of the present grid. Each mark repeats the gate of the restriction or of
    ! the kernel it stands for (in multi_level_mod but for B_A), through the same traversal:
    !   B_A  the R_F edges: build_restriction_plan (the restricted parent edges of a child patch)
    !   B_NR the nodes restrict_bernoulli_exner sets: scalar_cpt_restr through apply_interscale_to_patch3 (0, 1)
    !   B_V  the parent edges restrict_velocity_trend sets: du_restr through apply_interscale_d (0, 0)
    !   B_S  the nodes that own a kept edge, in a patch with a missing child or with an edge that is not in B_V
    !   B_QN the nodes whose qe du_trend reads. It computes the velocity trend at the B_S nodes whose three edges are not all in
    !        B_V; Qperp at node (i,j) reads the qe of the edges owned by (i+-1, j+-1)
    integer :: c, d, e, i, j, jp, l, n, id, p_chd, p_par
    integer :: offs_par(N_BDRY+1), dims_par(2,N_BDRY+1)

    if (allocated (rflags)) then
       if (size (rflags) /= size (grid)) deallocate (rflags)
    end if
    if (.not. allocated (rflags)) allocate (rflags(size(grid)))

    do d = 1, size(grid)
       n = grid(d)%node%length
       if (allocated (rflags(d)%f)) then
          if (size (rflags(d)%f) < n) deallocate (rflags(d)%f)
       end if
       if (.not. allocated (rflags(d)%f)) allocate (rflags(d)%f(n))
       rflags(d)%f = 0
       fl => rflags(d)%f

       do l = level_start, level_end-1
          do jp = 1, grid(d)%lev(l)%length
             p_par = grid(d)%lev(l)%elts(jp)
             call get_offs_Domain (grid(d), p_par, offs_par, dims_par)
             do c = 1, N_CHDRN
                p_chd = grid(d)%patch%elts(p_par+1)%children(c)
                if (p_chd <= 0) cycle
                do j = 0, PATCH_SIZE/2-1
                   do i = 0, PATCH_SIZE/2-1
                      id = idx (i+chd_offs(1,c), j+chd_offs(2,c), offs_par, dims_par)
                      do e = RT, UP
                         if (restricted_edge (grid(d), EDGE*id+e)) fl(id+1) = ibset (fl(id+1), B_A+e)
                      end do
                   end do
                end do
                call apply_interscale_to_patch3 (mark_nr, grid(d), p_par, c, z_null, 0, 1)
             end do
             call apply_interscale_to_patch (mark_vs, grid(d), p_par, z_null, 0, 0)
             if (any (grid(d)%patch%elts(p_par+1)%children == 0)) &
                  call compute_owned_onescale_to_patch (mark_s, grid(d), p_par, z_null, 0, 0)
          end do
          do jp = 1, grid(d)%lev(l)%length
             call apply_onescale_to_patch (mark_qn, grid(d), grid(d)%lev(l)%elts(jp), z_null, 0, 0)
          end do
          do jp = 1, grid(d)%lev(l)%length
             call apply_onescale_to_patch (mark_skip, grid(d), grid(d)%lev(l)%elts(jp), z_null, 0, 0)
          end do
       end do
       nullify (fl)
    end do
  end subroutine build_rskip


  subroutine mark_nr (dom, p_chd, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! B_NR: the gate of scalar_cpt_restr
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: p_chd, i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)
    integer :: id_par

    id_par = idx (i_par, j_par, offs_par, dims_par)
    if (restricted_node (dom, id_par)) fl(id_par+1) = ibset (fl(id_par+1), B_NR)
  end subroutine mark_nr


  subroutine mark_vs (dom, i_par, j_par, i_chd, j_chd, zlev, offs_par, dims_par, offs_chd, dims_chd)
    ! B_S: a parent edge of the node is not restricted; B_V: the gate of du_restr
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i_par, j_par, i_chd, j_chd, zlev
    integer,      intent(in)    :: offs_par(N_BDRY+1), offs_chd(N_BDRY+1)
    integer,      intent(in)    :: dims_par(2,N_BDRY+1), dims_chd(2,N_BDRY+1)
    integer :: e, id_par, id_chd

    id_par = idx (i_par, j_par, offs_par, dims_par)
    id_chd = idx (i_chd, j_chd, offs_chd, dims_chd)
    if (minval (dom%mask_e%elts(EDGE*id_chd+RT+1:EDGE*id_chd+UP+1)) < ADJZONE .and. kept_owner (dom, id_par)) &
         fl(id_par+1) = ibset (fl(id_par+1), B_S)
    do e = RT, UP
       if (dom%mask_e%elts(EDGE*id_chd+e+1) >= ADJZONE) fl(id_par+1) = ibset (fl(id_par+1), B_V+e)
    end do
  end subroutine mark_vs


  subroutine mark_s (dom, i, j, zlev, offs, dims)
    ! B_S: every node of a patch with a missing child
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    integer :: id

    id = idx (i, j, offs, dims)
    if (kept_owner (dom, id)) fl(id+1) = ibset (fl(id+1), B_S)
  end subroutine mark_s


  subroutine mark_qn (dom, i, j, zlev, offs, dims)
    ! B_QN: du_trend computes Qperp at a B_S node (i,j), unless the restriction sets its three edges (RSKIP_GRAD), and reads
    ! the qe of the edges owned by the nodes (i+-1, j+-1)
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    integer :: di, dj, f, id

    f = fl(idx (i, j, offs, dims)+1)
    if (.not. btest (f, B_S)) return
    if (btest (f, B_V+RT) .and. btest (f, B_V+DG) .and. btest (f, B_V+UP)) return
    do dj = -1, 1
       do di = -1, 1
          id = idx (i+di, j+dj, offs, dims)
          fl(id+1) = ibset (fl(id+1), B_QN)
       end do
    end do
  end subroutine mark_qn


  subroutine mark_skip (dom, i, j, zlev, offs, dims)
    ! The RSKIP_* bits of an owned node from its marks
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)
    integer :: id, f
    logical :: a3

    id = idx (i, j, offs, dims)
    f  = fl(id+1)
    a3 = btest (f, B_A+RT) .and. btest (f, B_A+DG) .and. btest (f, B_A+UP)
    if (a3) f = ibset (f, RSKIP_FLUX)
    if (a3 .and. btest (f, B_NR) .and. .not. btest (f, B_QN)) f = ibset (f, RSKIP_STEP1)
    if (btest (f, B_V+RT) .and. btest (f, B_V+DG) .and. btest (f, B_V+UP)) f = ibset (f, RSKIP_GRAD)
    fl(id+1) = f
  end subroutine mark_skip

end module flux_restriction_mod
