module radiative_lw
  implicit none
  save
  private
  public :: lw
  logical, parameter :: lstrong = .true.
  real,    parameter :: Stephan = 5.67e-08
contains
  subroutine lw (ngrid, nlayer, CoefIR, Emissiv, pP, Ps_rad, pTsurf, pT, pFluxIR, pdTlw)
    use phys_const, only : Cpp, G
    !===============================================================================================
    !  Cooling rate due to long wave (infrared) radiation
    !
    !  To simplify, the absorption coefficients depend only on height and are pre-calculated.
    !
    !===============================================================================================

    ! Input
    integer,                         intent(in) :: ngrid    ! number of columns
    integer,                         intent(in) :: nlayer   ! number of layers
    real,                            intent(in) :: CoefIR
    real,                            intent(in) :: Ps_rad
    real, dimension(ngrid),          intent(in) :: Emissiv  ! Emissivity of surface
    real, dimension(ngrid),          intent(in) :: pTsurf   ! surface temperature
    real, dimension(ngrid,nlayer),   intent(in) :: pT       ! layer temperatures
    real, dimension(ngrid,nlayer+1), intent(in) :: pP       ! interface pressures

    ! Output
    real, dimension(ngrid),          intent(out) :: pFluxIR ! infrared flux through surface
    real, dimension(ngrid,nlayer),   intent(out) :: pdTlw   ! cooling rate

    integer                                  :: ig, il, ilev
    real                                     :: zcoef
    real, dimension(ngrid)                   :: dUp, Flux
    real, dimension(ngrid,nlayer+1)          :: zPlanck
    real, dimension(ngrid,nlayer+1)          :: zFluxup, zFluxdn, zFlux, zup
    real, dimension(ngrid,nlayer+1,nlayer+1) :: zTrans  ! transmission between interfaces il <= ilev

    ! Absorption coefficients
    if (lstrong) then ! strong absorption
       zup = pP**2 / (2.0 * g)
       zcoef = - log (CoefIR) / sqrt (Ps_rad**2 / (2.0 * g))
    else              ! weak absorption
       zup = pP
       zcoef = - log (CoefIR) / Ps_rad
    end if

    ! Black body function
    zPlanck(:,1:nlayer) = Stephan * pT**4

    ! Transmission between interfaces il <= ilev, zTrans(:,il,ilev). The two sweeps below use each one (formerly each
    ! computed its own): computed once, by the same expression with the operands in the same order
    do ilev = 1, nlayer + 1
       do il = 1, ilev
          dUp = zup(:,il) - zup(:,ilev)
          zTrans(:,il,ilev) = exp ( - zcoef * sqrt (dUp))
       end do
    end do

    ! Downwards fluxes
    !
    ! Downwards flux at interface ilev is a sum of contributions from layers above it
    ! each contribution depends on the layer itself (zPlanck) and its lower (zTrans(:,ilev,il)) and upper
    ! (zTrans(:,ilev,il+1)) interfaces
    do ilev = 1, nlayer
       Flux  = 0.0
       do il = nlayer-1, ilev, -1
          Flux  = Flux + zPlanck(:,il) * (zTrans(:,ilev,il) - zTrans(:,ilev,il+1))
       end do
       zFluxdn(:,ilev) = Flux
    end do
    zfluxdn(:,nlayer+1) = 0.0

    pFluxIr = Emissiv * zfluxdn(:,1)

    ! Upwards fluxes

    ! Upwards lw flux at the surface (ilev=1)
    zFluxup(:,1) = Emissiv * Stephan *  pTsurf**4 + (1.0 - Emissiv) * zFluxdn(:,1)

    ! Upwards flux at interface ilev>1 equals the surface flux times an absorption coefficient
    ! plus a sum of contributions from layers below it (il<ilev).
    ! each contribution depends on the layer itself (zPlanck) and its lower (zTrans(:,il,ilev)) and upper
    ! (zTrans(:,il+1,ilev)) interfaces
    do ilev = 2, nlayer + 1
       Flux  = zfluxup(:,1) * zTrans(:,1,ilev)
       do il = 1, ilev - 1
          Flux  = Flux + zPlanck(:,il) * (zTrans(:,il+1,ilev) - zTrans(:,il,ilev))
       end do
       zFluxup(:,ilev) = Flux
    end do

    ! Net fluxes
    zFlux = zFluxup - zFluxdn

    ! Cooling rate
    pdTlw(:,1:nlayer) = (zFlux(:,2:nlayer+1) - zFlux(:,1:nlayer)) * G / (Cpp * (pP(:,2:nlayer+1) - pP(:,1:nlayer)))
  end subroutine lw

  pure subroutine lwtr (ngrid, coef, lstrong, dUp, transm)
    ! Input
    integer,                intent(in) :: ngrid
    real,                   intent(in) :: coef
    logical,                intent(in) :: lstrong
    real, dimension(ngrid), intent(in) :: dUp

    ! Output
    real, dimension(ngrid), intent(out) :: transm

    if (lstrong) then
       transm = exp( - coef * sqrt (dUp))
    else
       transm = exp( - coef * dUp)
    end if
  end subroutine lwtr
end module radiative_lw
