! *****************************COPYRIGHT*******************************
! (C) Crown copyright Met Office. All rights reserved.
! For further details please refer to the file COPYRIGHT.txt
! which you should have received as part of this distribution.
! *****************************COPYRIGHT*******************************

! Module to set the possible types of line profile corrections.

MODULE line_prof_corr_mod

! Description:
!   Corrections of Voigt line profiles are usually parameterised in
!   terms of a correction factor. This module defines the different
!   types of correction factors supported.

USE realtype_rd, ONLY: RealK
USE hitran_cnst, ONLY: c2

IMPLICIT NONE

! Definitions of line profile correction types
  INTEGER, PARAMETER :: ip_lpc_unity      = 1
!   No correction applied
  INTEGER, PARAMETER :: ip_lpc_co2_ph1989 = 2
!   Corrections to CO2 line profiles from Perrin & Hartmann (1989)
  INTEGER, PARAMETER :: ip_lpc_co2_bezard2011 = 3
!   Corrections to CO2 line profiles from Bezard et al. (2011), with each
!   line renormalised to unit area within the cut-off
  INTEGER, PARAMETER :: ip_lpc_co2_tran2011_nu2 = 4
!   Corrections to CO2 line profiles from Tran et al. (2011) for the nu2
!   band (15 micron), with their asymmetry and radiation factors
  INTEGER, PARAMETER :: ip_lpc_co2_tran2011_nu3 = 5
!   As ip_lpc_co2_tran2011_nu2, for the nu3 band (4.3 micron)
  INTEGER, PARAMETER :: ip_lpc_co2_tran2011_nu1nu3 = 6
!   As ip_lpc_co2_tran2011_nu2, for the nu1+nu3 band (2.7 micron)

! Various constants used in line profile correction calculations
  REAL (RealK) :: &
    b_co2(3), b_n2(3)

! Tran et al. (2011, Table 3) chi factor: 1 within tr_edge(1) of the line
! centre, then exponential decay with rate b_tran(k) between tr_edge(k)
! and tr_edge(k+1), and b_tran(3) beyond tr_edge(3). Distances in cm-1.
! b_tran and tr_edge are set for the current temperature and band by
! set_line_prof_corr_cnst; t_tran is that temperature, unclamped.
  REAL (RealK) :: &
    b_tran(3), tr_edge(3), t_tran

! Bezard et al. (2011, Table 2) chi factor: 1 within bz_edge(1) of the
! line centre, bz_amp(k)*EXP(-delta/bz_scale(k)) between bz_edge(k) and
! bz_edge(k+1), and 0 beyond bz_edge(4). Distances in cm-1.
  REAL (RealK), PARAMETER :: bz_edge(4) = &
    [3.0_RealK, 20.0_RealK, 120.0_RealK, 250.0_RealK]
  REAL (RealK), PARAMETER :: bz_amp(3) = &
    [1.2214_RealK, 0.3477_RealK, 0.7276_RealK]
  REAL (RealK), PARAMETER :: bz_scale(3) = &
    [15.0_RealK, 260.0_RealK, 100.0_RealK]

! 8-point Gauss-Legendre nodes and weights on [-1, 1]
  REAL (RealK), PARAMETER :: gl_node(8) = &
    [-0.9602898564975363_RealK, -0.7966664774136267_RealK, &
     -0.5255324099163290_RealK, -0.1834346424956498_RealK, &
      0.1834346424956498_RealK,  0.5255324099163290_RealK, &
      0.7966664774136267_RealK,  0.9602898564975363_RealK]
  REAL (RealK), PARAMETER :: gl_weight(8) = &
    [0.1012285362903763_RealK, 0.2223810344533745_RealK, &
     0.3137066458778873_RealK, 0.3626837833783620_RealK, &
     0.3626837833783620_RealK, 0.3137066458778873_RealK, &
     0.2223810344533745_RealK, 0.1012285362903763_RealK]

CONTAINS

! Main function to calculate line profile correction
REAL (RealK) FUNCTION line_prof_corr(nu, nu_line, alpha_lorentz_air &
  , alpha_lorentz_self, i_line_prof_corr)

! Input variables
  REAL (RealK), INTENT(IN) :: &
      nu &
!       Current wavenumber
    , nu_line &
!       Wavenumber of line center
    , alpha_lorentz_air &
!       Lorentz HWHM for broadening by air
    , alpha_lorentz_self
!       Lorentz HWHM for broadening by 
  INTEGER, INTENT(IN) :: &
      i_line_prof_corr
!       Line correction type

! Local variables
  REAL (RealK) :: &
      delta_nu &
!       Distance from line center in cm-1
    , line_prof_corr_air &
!       Correction of line profile due to broadening by air
    , line_prof_corr_self
!       Correction of line profile due to self-broadening

  SELECT CASE (i_line_prof_corr)

  CASE (ip_lpc_unity)
    line_prof_corr = 1.0_RealK

  CASE (ip_lpc_co2_ph1989)
    delta_nu = ABS(nu - nu_line)*0.01_RealK

!   Correction of N2/air-broadened line profile
    IF (delta_nu < 3.0_RealK) THEN
      line_prof_corr_air = 1.0_RealK
    ELSE IF (delta_nu < 10.0_RealK) THEN
      line_prof_corr_air = EXP(-b_n2(1)*(delta_nu - 3.0_RealK))
    ELSE IF (delta_nu < 70.0_RealK) THEN
      line_prof_corr_air = EXP(-b_n2(1)*(10.0_RealK - 3.0_RealK) &
                               -b_n2(2)*(delta_nu - 10.0_RealK))
    ELSE
      line_prof_corr_air = EXP(-b_n2(1)*(10.0_RealK - 3.0_RealK) &
                               -b_n2(2)*(70.0_RealK - 10.0_RealK) &
                               -b_n2(3)*(delta_nu - 70.0_RealK))
    END IF

!   Correction of CO2-broadened line profile
    IF (delta_nu < 3.0_RealK) THEN
      line_prof_corr_self = 1.0_RealK
    ELSE IF (delta_nu < 30.0_RealK) THEN
      line_prof_corr_self = EXP(-b_co2(1)*(delta_nu - 3.0_RealK))
    ELSE IF (delta_nu < 120.0_RealK) THEN
      line_prof_corr_self = EXP(-b_co2(1)*(30.0_RealK - 3.0_RealK) &
                                -b_co2(2)*(delta_nu - 30.0_RealK))
    ELSE
      line_prof_corr_self = EXP(-b_co2(1)*(30.0_RealK - 3.0_RealK) &
                                -b_co2(2)*(120.0_RealK - 30.0_RealK) &
                                -b_co2(3)*(delta_nu - 120.0_RealK))
    END IF

!   Total line correction is a weighted mean
    line_prof_corr = (alpha_lorentz_air*line_prof_corr_air &
                      +alpha_lorentz_self*line_prof_corr_self)/ &
                     (alpha_lorentz_air + alpha_lorentz_self)

  CASE (ip_lpc_co2_bezard2011)
    line_prof_corr = bezard_chi(ABS(nu - nu_line)*0.01_RealK)

  CASE (ip_lpc_co2_tran2011_nu2, ip_lpc_co2_tran2011_nu3, &
        ip_lpc_co2_tran2011_nu1nu3)
!   Tran et al. (2011) Eq. (13): chi times the asymmetry factor
!   EXP(c2*(nu - nu_line)/(2T)) times the radiation factor
!   nu*(1 - EXP(-c2*nu/T)) / (nu_line*(1 - EXP(-c2*nu_line/T))).
!   Line strengths carry nu_line*(1 - EXP(-c2*nu_line/T)), so the product
!   stays finite for lines near zero wavenumber. A line at or below zero
!   wavenumber has no physical meaning and is dropped.
    IF (nu_line <= 0.0_RealK) THEN
      line_prof_corr = 0.0_RealK
    ELSE
      line_prof_corr = tran_chi(ABS(nu - nu_line)*0.01_RealK) &
        * EXP(0.5_RealK*c2*(nu - nu_line)/t_tran) &
        * nu*(1.0_RealK - EXP(-c2*nu/t_tran)) &
        / (nu_line*(1.0_RealK - EXP(-c2*nu_line/t_tran)))
    END IF

  CASE DEFAULT
    WRITE(*,'(a)') &
      '***Error: Invalid line profile type.'
    STOP

  END SELECT

END FUNCTION line_prof_corr

! Factor by which a line is multiplied after its profile correction.
! For Bezard et al. (2011) it is 1/A, where A is the area of the Lorentz
! profile times chi within the cut-off, so that each line keeps its full
! strength; the other corrections are not renormalised. The Doppler width
! is left out of A: it is far smaller than the 3 cm-1 core in which chi is
! 1, and where it dominates the line lies wholly inside that core.
PURE REAL (RealK) FUNCTION line_prof_norm(alpha_lorentz, line_cutoff, &
  i_line_prof_corr)

! Input variables
  REAL (RealK), INTENT(IN) :: &
      alpha_lorentz &
!       Total Lorentz HWHM in m-1
    , line_cutoff
!       Line cut-off in m-1
  INTEGER, INTENT(IN) :: &
      i_line_prof_corr
!       Line correction type

! Local variables
  REAL (RealK), PARAMETER :: pi = 3.14159265358979323846_RealK
  INTEGER :: k
!   Index of a piece of chi
  REAL (RealK) :: &
      hwhm &
!       Lorentz HWHM in cm-1
    , delta_max &
!       Largest distance from line centre at which the line is kept, cm-1
    , theta_low, theta_high &
!       Limits of a piece in theta = ATAN(delta/hwhm)
    , theta_mid, theta_half &
!       Midpoint and half-width of a piece in theta
    , area
!       Area of the corrected line within the cut-off

  SELECT CASE (i_line_prof_corr)

  CASE (ip_lpc_co2_bezard2011)
!   With delta = hwhm*TAN(theta) the Lorentz profile times d(delta) is
!   d(theta)/pi, so a piece covering both sides of the line has area
!   (2/pi) times the integral of chi over theta on one side. The core is
!   exact; each exponential piece is smooth in theta and is integrated
!   with 8-point Gauss-Legendre.
    hwhm      = alpha_lorentz*0.01_RealK
    delta_max = MIN(line_cutoff*0.01_RealK, bz_edge(4))
    area = 2.0_RealK/pi*ATAN(MIN(bz_edge(1), delta_max)/hwhm)
    DO k = 1, 3
      IF (delta_max <= bz_edge(k)) EXIT
      theta_low  = ATAN(bz_edge(k)/hwhm)
      theta_high = ATAN(MIN(bz_edge(k+1), delta_max)/hwhm)
      theta_mid  = 0.5_RealK*(theta_high + theta_low)
      theta_half = 0.5_RealK*(theta_high - theta_low)
      area = area + 2.0_RealK/pi*theta_half*bz_amp(k)*SUM(gl_weight* &
        EXP(-hwhm*TAN(theta_mid + theta_half*gl_node)/bz_scale(k)))
    END DO
    line_prof_norm = 1.0_RealK/area

  CASE DEFAULT
    line_prof_norm = 1.0_RealK

  END SELECT

END FUNCTION line_prof_norm

! Bezard et al. (2011) chi factor at distance delta (cm-1) from line centre
PURE REAL (RealK) FUNCTION bezard_chi(delta)

  REAL (RealK), INTENT(IN) :: delta
!   Distance from line centre in cm-1

  IF (delta < bz_edge(1)) THEN
    bezard_chi = 1.0_RealK
  ELSE IF (delta < bz_edge(2)) THEN
    bezard_chi = bz_amp(1)*EXP(-delta/bz_scale(1))
  ELSE IF (delta < bz_edge(3)) THEN
    bezard_chi = bz_amp(2)*EXP(-delta/bz_scale(2))
  ELSE IF (delta < bz_edge(4)) THEN
    bezard_chi = bz_amp(3)*EXP(-delta/bz_scale(3))
  ELSE
    bezard_chi = 0.0_RealK
  END IF

END FUNCTION bezard_chi

! Tran et al. (2011) chi factor at distance delta (cm-1) from line centre,
! for the band and temperature set by set_line_prof_corr_cnst
PURE REAL (RealK) FUNCTION tran_chi(delta)

  REAL (RealK), INTENT(IN) :: delta
!   Distance from line centre in cm-1

  IF (delta < tr_edge(1)) THEN
    tran_chi = 1.0_RealK
  ELSE IF (delta < tr_edge(2)) THEN
    tran_chi = EXP(-b_tran(1)*(delta - tr_edge(1)))
  ELSE IF (delta < tr_edge(3)) THEN
    tran_chi = EXP(-b_tran(1)*(tr_edge(2) - tr_edge(1)) &
                   -b_tran(2)*(delta - tr_edge(2)))
  ELSE
    tran_chi = EXP(-b_tran(1)*(tr_edge(2) - tr_edge(1)) &
                   -b_tran(2)*(tr_edge(3) - tr_edge(2)) &
                   -b_tran(3)*(delta - tr_edge(3)))
  END IF

END FUNCTION tran_chi

! Set constants needed in calculation of line profile corrections
SUBROUTINE set_line_prof_corr_cnst(t_calc, i_line_prof_corr)

  REAL (RealK), INTENT(IN) :: t_calc
!   Temperature
  INTEGER, INTENT(IN) :: i_line_prof_corr
!   Line profile correction type

  SELECT CASE (i_line_prof_corr)

  CASE (ip_lpc_co2_ph1989)
    b_co2(1) = ph1989_b(0.0888_RealK, -0.16_RealK,   0.0041_RealK,  t_calc)
    b_co2(2) = ph1989_b(0.0_RealK,     0.0526_RealK, 0.00152_RealK, t_calc)
    b_co2(3) = ph1989_b(0.0232_RealK,  0.0_RealK,    0.0_RealK,     t_calc)
    b_n2(1)  = ph1989_b(0.416_RealK,  -0.354_RealK,  0.00386_RealK, t_calc)
    b_n2(2)  = ph1989_b(0.00167_RealK, 0.0421_RealK, 0.00248_RealK, t_calc)
    b_n2(3)  = ph1989_b(0.02_RealK,    0.0_RealK,    0.0_RealK,     t_calc)

! Tran et al. (2011, Table 3): B_k(T) = alpha + beta*EXP(-gamma*T), with
! T clamped to 190-800 K as for Perrin & Hartmann (1989)
  CASE (ip_lpc_co2_tran2011_nu2)
    tr_edge   = [3.0_RealK, 30.0_RealK, 150.0_RealK]
    b_tran(1) = ph1989_b(0.1034_RealK, 1.962_RealK,  0.0203_RealK, t_calc)
    b_tran(2) = ph1989_b(0.0145_RealK, 0.0_RealK,    0.0_RealK,    t_calc)
    b_tran(3) = ph1989_b(0.0099_RealK, 0.0_RealK,    0.0_RealK,    t_calc)
    t_tran    = t_calc

  CASE (ip_lpc_co2_tran2011_nu3)
    tr_edge   = [3.0_RealK, 30.0_RealK, 150.0_RealK]
    b_tran(1) = ph1989_b(0.0727_RealK, -0.3830_RealK, 0.0105_RealK, t_calc)
    b_tran(2) = ph1989_b(0.0229_RealK,  0.1355_RealK, 0.0109_RealK, t_calc)
    b_tran(3) = ph1989_b(0.0231_RealK,  0.0_RealK,    0.0_RealK,    t_calc)
    t_tran    = t_calc

  CASE (ip_lpc_co2_tran2011_nu1nu3)
    tr_edge   = [3.0_RealK, 150.0_RealK, 300.0_RealK]
    b_tran(1) = ph1989_b(0.03_RealK,   -0.3507_RealK, 0.01804_RealK, t_calc)
    b_tran(2) = ph1989_b(0.0156_RealK, 2174.3_RealK,  0.0575_RealK,  t_calc)
    b_tran(3) = ph1989_b(0.0082_RealK,  0.0_RealK,    0.0_RealK,     t_calc)
    t_tran    = t_calc

  END SELECT

END SUBROUTINE set_line_prof_corr_cnst

! Function to calculate temperature dependent B1, B2 and B3 factors in
! Perrin & Hartmann (1989)
REAL (RealK) FUNCTION ph1989_b(alpha, beta, epsilon, t_calc)

! Input variables
  REAL (RealK), INTENT(IN) :: alpha, beta, epsilon
!   Constants in parametrisation
  REAL (RealK), INTENT(IN) :: t_calc
!   Temperature

! Local variables
  REAL (RealK) :: t_calc_loc
!   Temperature restricted to be within validity range of parametrisation

  t_calc_loc = MIN(800.0_RealK, MAX(190.0_RealK, t_calc))
  ph1989_b = alpha + beta*EXP(-epsilon*t_calc_loc)

END FUNCTION ph1989_b

END MODULE line_prof_corr_mod
