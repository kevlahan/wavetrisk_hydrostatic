module solar
  use phys_const, only : pi
  implicit none
  private
  public :: SolAng, MuCorr
contains
  pure subroutine SolAng (ngrid, pSiLon, pCoLon, pSiLat, pCoLat, pTim1, pTim2, pTim3, pMu0, pFract)
    ! -----------------------------------------------------------------------------------------------
    !   Computes solar angle pMu0 and day fraction of time interval pFract
    !   day fraction is set to 1 if solar angle > 0 (day), otherwise
    !   day fraction and solar angle are set to 0 (night)
    !
    !     ==== Inputs  ===
    !
    ! pSiLon(ngrid)   : sine   of longitude
    ! pCoLon(ngrid)   : cosine of longitude
    ! pSiLat(ngrid)   : sine   of latitude
    ! pCoLat(ngrid)   : cosine of latitude
    !
    ! pTim1           : sin (decli)
    ! pTim2           : cos (decli) * cos(Time)
    ! pTim3           : sin (decli) * sin(Time)
    !
    !     ==== Outputs ===
    !
    ! pMu0  (ngrid)   : cosine of solar zenith angle
    ! pFract(ngrid)   : day fraction of time interval
    !
    !
    !      Modifications
    !     --------------
    !        Original : 1990-01-14 (F Hourdin)
    !                   1992-02-14 calculations done over entire grid       (J Polcher)
    !                   2024-12-09 simplification and modernization of code (N Kevlahan)
    ! -----------------------------------------------------------------------------------------------

    integer,                intent(in)  :: ngrid
    real,                   intent(in)  :: pTim1, pTim2, pTim3
    real, dimension(ngrid), intent(in)  :: pSiLon, pCoLon, pSiLat, pCoLat
    real, dimension(ngrid), intent(out) :: pMu0, pFract

    integer :: ig
    real    :: zTim1, zTim2, zTim3

    ! Computation of solar angle and day fraction
    do ig = 1, ngrid
       zTim1 = pSiLat(ig) * pTim1
       zTim2 = pCoLat(ig) * pTim2
       zTim3 = pCoLat(ig) * pTim3

       pMu0(ig) = zTim1 + zTim2 * pCoLon(ig) + zTim3 * pSiLon(ig)  ! cosine of solar zenith angle

       if (pMu0(ig) >  0.0) then ! day
          pFract(ig) = 1.0
       else                      ! night
          pMu0(ig)   = 0.0
          pFract(ig) = 0.0
       end if
    enddo
  end subroutine SolAng


  pure subroutine MuCorr (ngrid, pDeclin, pLat, pMu, pFract, pHaut, pRad)
    !   Equivalent solar angle and fraction without diurnal cycle
    !
    !      Input :
    !      -------
    !         ngrid             number of points
    !         pDeclin          solar declination
    !         pLat(ngrid)       latitude
    !         pHaut            hauteur typique de l atmosphere
    !         pRad             rayon planetaire
    !
    !      Output :
    !      --------
    !         pMu   (ngrid)     equivalent cosine of solar angle
    !         pFract(ngrid)     fractional day

    integer,               intent(in) :: ngrid
    real,                  intent(in) :: pHaut, pRad, pDeclin
    real, dimension(ngrid), intent(in) :: pLat

    real, dimension(ngrid), intent(out):: pMu, pFract

    integer :: ig
    real    :: alph, ap, a, t, b, z, cz, sZ, tZ, Phi, cPhi, sPhi, tPhi

    z  = pdeclin
    cz = cos (z)
    sZ = sin (z)

    do ig = 1, ngrid
       Phi = plat(ig)
       cPhi = cos (Phi)
       if (cPhi <= 1e-9) cPhi = 1e-9

       sPhi = sin (Phi)
       tPhi = sPhi / cPhi

       b  =   cPhi * cz
       t  = - tPhi * sZ / cz
       a  = 1.0 - t**2
       ap = a

       if (t == 0.0) then
          t = 0.5 * pi
       else
          if (a < 0.0) a = 0.0
          t = sqrt (a) / t
          if (t < 0.0) then
             t = - atan (-t) + pi
          else
             t = atan(t)
          end if
       end if

       pMu(ig)    = (sPhi * sZ * t) / pi + b * sin (t) / pi
       pFract(ig) = t / pi

       if (ap < 0.0) then
          pMu(ig)    = sPhi * sZ
          pfract(ig) = 1.0
       end if

       if (pMu(ig) <= 0.0) pMu(ig) = 0.0

       pMu(ig) = pMu(ig) / pFract(ig)
       if (pMu(ig) == 0.0) pFract(ig) = 0.0

       ! Correction de rotondite
       pMu(ig) = sqrt (1224.0 * pMu(ig)**2 + 1.0) / 35.0
    end do
  end subroutine MuCorr
end module solar
