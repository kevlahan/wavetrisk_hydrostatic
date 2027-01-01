"""TEST ONLY: the standard test suite's run harness. usage: harness.py TREE

Applied by build.sh to a COPY of the source tree, never to the repository. It changes the drivers test/drake/drake.f90
and test/climate/climate.f90, the program test/spherical_harmonics/spherical_harmonics.f90 and the routine
io_vtk_mod/write_and_export (src/io_vtk.f90) of that copy only, adding switches read from environment variables. Unset, every
switch leaves the stock behaviour:

  WT_NSTEPS=n   the run stops after n time steps (default: no limit; the stock loop 'do while (time < time_end)' stays)
  WT_SAVES=n    the run stops after the step that writes its n-th checkpoint (the initial checkpoint is not counted)
  thr.txt       rank 0 writes the adaptive thresholds of every layer after each step, in hex, one line per layer
  mass.txt      climate: rank 0 writes the minimum relative layer mass over the active nodes after each step, in hex (it
                depends on the solution, also in a dense run, whose thresholds are 0)
  WT_TKE=1      drake: tke_closure = .true. (stock .false.)
  WT_ENERGY=1   log_total_mass = .true. (main_mod prints the relative mass error each step); drake: rank 0 also writes
                step, time, total kinetic energy in J (diagnostics_mod/total_ke) and, with the TKE closure, the tke range on
                level_start (surface min, max; interior min, max) to energy.txt each step
  WT_REGRID=0   regrid_ratio = 0: no regrid between saves (stock 1.3)
  WT_FLOW=1     spherical_harmonics: the velocity of every layer is replaced, after the grid is filled, by a flow whose kinetic
                energy spectrum and spectral flux are known exactly (suite.py, EXACT_E and EXACT_PI)
  WT_EXPORT=K   write_and_export returns at once: no VTK export (a save still checkpoints; the save numbering is unchanged)

Every anchor must occur exactly once; a missing anchor stops the build with a message naming it (the stock code changed:
update the anchor here). Harness lines are marked TEST ONLY and stay within 132 characters."""
import sys
from pathlib import Path

tree = Path(sys.argv[1])
t = ''


def sub(old, new, where):
    global t
    n = t.count(old)
    if n != 1:
        sys.exit(f'harness.py: anchor found {n} times (must be once) in {where}:\n{old}')
    t = t.replace(old, new, 1)


ENV = ("  call get_environment_variable ('WT_ENERGY', wt_arg) ! TEST ONLY (suite harness)\n"
       "  wt_energy = trim (wt_arg) == '1'\n"
       "  if (wt_energy) log_total_mass = .true.\n"
       "  call get_environment_variable ('WT_REGRID', wt_arg) ! TEST ONLY: no regrid between saves\n"
       "  if (trim (wt_arg) == '0') regrid_ratio = 0.0_dp\n"
       "  call get_environment_variable ('WT_NSTEPS', wt_arg) ! TEST ONLY: number of steps\n"
       "  wt_nsteps = huge (wt_nsteps)\n"
       "  if (len_trim (wt_arg) > 0) read (wt_arg,*) wt_nsteps\n"
       "  call get_environment_variable ('WT_SAVES', wt_arg) ! TEST ONLY: stop after this many checkpoints\n"
       "  wt_saves = 0\n"
       "  if (len_trim (wt_arg) > 0) read (wt_arg,*) wt_saves\n")
DECL = ('  integer :: wt_nsteps, wt_step, wt_k, wt_u, wt_e, wt_saves, wt_cp0 ! TEST ONLY (suite harness)\n'
        '  logical :: wt_energy\n'
        '  character(64) :: wt_arg\n')
HEAD = ('  wt_cp0 = cp_idx ! TEST ONLY: checkpoints written so far (the initial one included)\n'
        "  if (rank == 0) open (newunit = wt_u, file = 'thr.txt', action = 'WRITE', form = 'FORMATTED', status = 'REPLACE')\n"
        "  if (rank == 0 .and. wt_energy) open (newunit = wt_e, file = 'energy.txt', action = 'WRITE', status = 'REPLACE')\n"
        '  wt_step = 0\n'
        '  do while (time < time_end .and. wt_step < wt_nsteps) ! TEST ONLY (suite harness): WT_NSTEPS steps\n'
        '     wt_step = wt_step + 1\n')
THR = ('     if (rank == 0) then ! TEST ONLY (suite harness): thresholds of every layer, in hex\n'
       '        do wt_k = lbound (threshold,2), ubound (threshold,2)\n'
       "           write (wt_u,'(i4,*(1x,z16.16))') wt_k, threshold(:,wt_k)\n"
       '        end do\n'
       '        flush (wt_u)\n'
       '     end if\n')
MASS = ("     if (rank == 0) write (wt_m,'(i6,1x,z16.16)') wt_step, min_mass ! TEST ONLY (suite harness)\n"
        '     if (rank == 0) flush (wt_m)\n')
OPENM = "  if (rank == 0) open (newunit = wt_m, file = 'mass.txt', action = 'WRITE', status = 'REPLACE') ! TEST ONLY\n"
STOP = '     if (wt_saves > 0 .and. cp_idx - wt_cp0 >= wt_saves) exit ! TEST ONLY: WT_SAVES\n'

# ---- drake
drv = tree / 'test/drake/drake.f90'; t = drv.read_text(); w = str(drv)
sub('  use test_case_mod\n',
    '  use test_case_mod\n'
    '  use diagnostics_mod, only : total_ke ! TEST ONLY (suite harness)\n'
    '  use domain_mod,      only : grid, tke ! TEST ONLY\n'
    '  use comm_mpi_mod,    only : sync_max_real, sync_min_real ! TEST ONLY\n'
    '  use patch_mod,       only : PATCH_SIZE ! TEST ONLY\n', w)
sub('  implicit none\n', '  implicit none\n' + DECL + '  integer :: wt_d, wt_j, wt_b\n  real(dp) :: wt_ke, wt_r(4)\n', w)
tk = '     tke_closure          = .false.                        ! use analytic profiles for eddy viscosity/diffusivity\n'
sub(tk, tk + "     call get_environment_variable ('WT_TKE', wt_arg) ! TEST ONLY (suite harness): TKE closure\n"
             "     if (trim (wt_arg) == '1') tke_closure = .true.\n", w)
sub('  call initialize (run_id)\n', ENV + '  call initialize (run_id)\n', w)
sub('  do while (time < time_end)\n', HEAD, w)
TKR = ('        wt_r = [huge (1.0_dp), -huge (1.0_dp), huge (1.0_dp), -huge (1.0_dp)]\n'
       '        if (tke_closure) then ! TEST ONLY: tke range on the level_start patches; surface, interior\n'
       '           do wt_d = 1, size (grid)\n'
       '              do wt_j = 1, grid(wt_d)%lev(level_start)%length\n'
       '                 wt_b = grid(wt_d)%patch%elts(grid(wt_d)%lev(level_start)%elts(wt_j)+1)%elts_start\n'
       '                 wt_r(1) = min (wt_r(1), minval (tke(zlevels)%data(wt_d)%elts(wt_b+1:wt_b+PATCH_SIZE**2)))\n'
       '                 wt_r(2) = max (wt_r(2), maxval (tke(zlevels)%data(wt_d)%elts(wt_b+1:wt_b+PATCH_SIZE**2)))\n'
       '                 do wt_k = 1, zlevels-1\n'
       '                    wt_r(3) = min (wt_r(3), minval (tke(wt_k)%data(wt_d)%elts(wt_b+1:wt_b+PATCH_SIZE**2)))\n'
       '                    wt_r(4) = max (wt_r(4), maxval (tke(wt_k)%data(wt_d)%elts(wt_b+1:wt_b+PATCH_SIZE**2)))\n'
       '                 end do\n'
       '              end do\n'
       '           end do\n'
       '           wt_r(1) = sync_min_real (wt_r(1)); wt_r(2) = sync_max_real (wt_r(2))\n'
       '           wt_r(3) = sync_min_real (wt_r(3)); wt_r(4) = sync_max_real (wt_r(4))\n'
       '        end if\n')
EN = ('     if (wt_energy) then ! TEST ONLY: total_ke is collective\n'
      '        wt_ke = total_ke ("hex")\n' + TKR +
      "        if (rank == 0) write (wt_e,'(i6,1x,es24.16,1x,es24.16,4(1x,es24.16))') wt_step, time, wt_ke, wt_r\n"
      '        if (rank == 0) flush (wt_e)\n'
      '     end if\n')
sub('     call print_log\n  end do\n', '     call print_log\n' + THR + EN + STOP + '  end do\n', w)
lines = [l for l in t.splitlines() if 'wt_' in l or 'TEST ONLY' in l]
assert all(len(l) <= 132 for l in lines), 'drake harness line over 132 characters'
drv.write_text(t)

# ---- climate
drv = tree / 'test/climate/climate.f90'; t = drv.read_text(); w = str(drv)
sub('  use kind_mod,   only : dp\n',
    '  use kind_mod,   only : dp\n'
    '  use shared_mod, only : cp_idx, log_total_mass, min_mass, regrid_ratio, threshold ! TEST ONLY (suite harness)\n', w)
sub('  implicit none\n', '  implicit none\n' + DECL + '  integer :: wt_m ! TEST ONLY\n', w)
sub('  call initialize (run_id)\n', ENV + '  call initialize (run_id)\n', w)
sub('  do while (time < time_end)\n', HEAD.replace(HEAD.splitlines(True)[2], OPENM), w)
sub('     call print_log\n  end do\n', '     call print_log\n' + THR + MASS + STOP + '  end do\n', w)
lines = [l for l in t.splitlines() if 'wt_' in l or 'TEST ONLY' in l]
assert all(len(l) <= 132 for l in lines), 'climate harness line over 132 characters'
drv.write_text(t)

# ---- spherical_harmonics: WT_FLOW=1
p = tree / 'test/spherical_harmonics/spherical_harmonics.f90'; t = p.read_text(); w = str(p)
sub('''  implicit none
contains
  subroutine cal_nl (''', '''  implicit none
contains
  subroutine wt_flow (lon, lat, u, v) ! TEST ONLY (suite harness)
    ! u = r x grad (psi) + grad (chi) on the unit sphere, psi = x^3 y z - x y^4 + z^2, chi = x y z^2 - y^3 z + x z/2
    use kind_mod, only : dp
    real(dp), intent(in)  :: lon, lat
    real(dp), intent(out) :: u, v

    real(dp) :: x, y, z, gp(3), gc(3), ee(3), en(3)

    x  = cos (lat) * cos (lon); y = cos (lat) * sin (lon); z = sin (lat)
    gp = [3*x**2*y*z - y**4, x**3*z - 4*x*y**3, x**3*y + 2*z]
    gc = [y*z**2 + z/2, x*z**2 - 3*y**2*z, 2*x*y*z - y**3 + x/2]
    ee = [-sin (lon), cos (lon), 0.0_dp]
    en = [-sin (lat) * cos (lon), -sin (lat) * sin (lon), cos (lat)]
    u  = - dot_product (gp, en) + dot_product (gc, ee)
    v  =   dot_product (gp, ee) + dot_product (gc, en)
  end subroutine wt_flow


  subroutine wt_set_flow (dom, i, j, zlev, offs, dims) ! TEST ONLY: wt_flow along the three edges of a node
    use domain_mod, only : velo
    use geom_mod,   only : proj_vel
    use shared_mod, only : DG, RT, UP
    type(Domain), intent(inout) :: dom
    integer,      intent(in)    :: i, j, zlev
    integer,      intent(in)    :: offs(N_BDRY+1)
    integer,      intent(in)    :: dims(2,N_BDRY+1)

    integer :: id, idE, idN, idNE

    id   = idx (i,   j,   offs, dims)
    idE  = idx (i+1, j,   offs, dims)
    idNE = idx (i+1, j+1, offs, dims)
    idN  = idx (i,   j+1, offs, dims)
    velo(EDGE*id+RT+1) = proj_vel (wt_flow, dom%node%elts(id+1),   dom%node%elts(idE+1))
    velo(EDGE*id+DG+1) = proj_vel (wt_flow, dom%node%elts(idNE+1), dom%node%elts(id+1))
    velo(EDGE*id+UP+1) = proj_vel (wt_flow, dom%node%elts(id+1),   dom%node%elts(idN+1))
  end subroutine wt_set_flow


  subroutine cal_nl (''', w)
n = t.count('    call compute_all_nodes\n')
if n != 2:
    sys.exit(f'harness.py: call compute_all_nodes found {n} times (must be twice: spec_latlon_1layer and spec_sphere) in {w}')
t = t.replace('    call compute_all_nodes\n', '    call compute_all_nodes\n    call wt_prescribe ! TEST ONLY (suite harness)\n')
sub('''  subroutine stop_input (message)
''', '''  subroutine wt_prescribe ! TEST ONLY (suite harness): WT_FLOW=1, the exact flow on every level from level_fill up
    implicit none

    integer          :: d, j, k, lev
    character(len=8) :: wt_arg

    call get_environment_variable ('WT_FLOW', wt_arg)
    if (trim (wt_arg) /= '1') return
    do k = 1, zlevels
       do d = 1, size (grid)
          velo => sol(S_VELO,k)%data(d)%elts
          do lev = level_fill, level_end
             do j = 1, grid(d)%lev(lev)%length
                call apply_onescale_to_patch (wt_set_flow, grid(d), grid(d)%lev(lev)%elts(j), k, 0, 0)
             end do
          end do
          nullify (velo)
       end do
       sol(S_VELO,k)%bdry_uptodate = .false.
       call update_bdry (sol(S_VELO,k), NONE)
    end do
  end subroutine wt_prescribe


  subroutine stop_input (message)
''', w)
p.write_text(t)

# ---- io_vtk: WT_EXPORT=K
p = tree / 'src/io_vtk.f90'; t = p.read_text(); w = str(p)
old = '''    character(len=3), intent(in) :: type ! "tri" or "hex"

    integer(4) :: d, k, l
'''
sub(old, old + '''    character(len=8) :: wt_exp ! TEST ONLY (suite harness)

    call get_environment_variable ('WT_EXPORT', wt_exp) ! TEST ONLY
    if (index (wt_exp, 'K') > 0) return                 ! TEST ONLY: no VTK export
''', w)
p.write_text(t)
print('harness applied:', tree)
