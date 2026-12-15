! ##################################################################################################################################
! Begin MIT license text.
! _______________________________________________________________________________________________________

! Copyright 2022 Dr William R Case, Jr (mystransolver@gmail.com)

! Permission is hereby granted, free of charge, to any person obtaining a copy of this software and
! associated documentation files (the "Software"), to deal in the Software without restriction, including
! without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
! copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to
! the following conditions:

! The above copyright notice and this permission notice shall be included in all copies or substantial
! portions of the Software and documentation.

! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
! OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
! THE SOFTWARE.
! _______________________________________________________________________________________________________

! End MIT license text.

   MODULE BEAM_SECTION_LIBRARY

! Section properties of the PBEAML cross section library (group MSCBML0): ROD, TUBE, BAR, BOX, BOX1, L, I, I1, T, T1, T2, CHAN,
! CHAN1, CHAN2, Z, CROSS, H, HEXA, HAT, HAT1.

! For each type the routine returns the area, the moments of inertia about the neutral axis (I1 for bending in plane 1, the element
! x-y plane, I2 for plane 2, and the product I12), the torsional constant, the shear factors K1, K2, the offset (N1, N2) of the
! neutral axis from the shear centre and the 4 stress recovery points C, D, E, F. All coordinates are (y, z) in the element system,
! whose origin is the shear centre.

! The thin walled formulas are those of the section library of commercial Nastran (the equivalent PBEAM that it prints for a
! PBEAML), so that a PBEAML gives the same beam here as there. They are approximate formulas (e.g. J of an open section is the sum
! of b*t^3/3), not the exact Saint-Venant values.

   USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: BEAM_SECTION_NDIM, BEAM_SECTION_PROPS

   REAL(DOUBLE), PARAMETER         :: PI = 3.14159265358979323846D0

! 16 point Gauss-Legendre rule (positive abscissae) for the shear factor integrals of the T2 and HEXA sections

   REAL(DOUBLE), PARAMETER         :: GX(8) = (/ 0.9894009349916499D0, 0.9445750230732326D0, 0.8656312023878318D0,                 &
                                                 0.7554044083550030D0, 0.6178762444026438D0, 0.4580167776572274D0,                 &
                                                 0.2816035507792589D0, 0.0950125098376374D0 /)
   REAL(DOUBLE), PARAMETER         :: GW(8) = (/ 0.0271524594117541D0, 0.0622535239386479D0, 0.0951585116824928D0,                 &
                                                 0.1246289712555339D0, 0.1495959888165767D0, 0.1691565193950025D0,                 &
                                                 0.1826034150449236D0, 0.1894506104550685D0 /)

   CONTAINS

! ##################################################################################################################################

      FUNCTION BEAM_SECTION_NDIM ( STYPE ) RESULT ( NDIM )

! Number of dimensions of a PBEAML section type (0 if the type is not in the library)

      CHARACTER(LEN=*), INTENT(IN)    :: STYPE             ! Section type, left adjusted, upper case
      INTEGER(LONG)                   :: NDIM

      SELECT CASE ( TRIM(STYPE) )
         CASE ('ROD')                                              ;  NDIM = 1
         CASE ('TUBE', 'BAR')                                      ;  NDIM = 2
         CASE ('HEXA')                                             ;  NDIM = 3
         CASE ('BOX', 'L', 'T', 'T1', 'T2', 'CHAN', 'CHAN1', 'CHAN2', 'Z', 'CROSS', 'H', 'I1', 'HAT')
                                                                      NDIM = 4
         CASE ('HAT1')                                             ;  NDIM = 5
         CASE ('I', 'BOX1')                                        ;  NDIM = 6
         CASE DEFAULT                                              ;  NDIM = 0
      END SELECT

      END FUNCTION BEAM_SECTION_NDIM

! ##################################################################################################################################

      SUBROUTINE BEAM_SECTION_PROPS ( STYPE, D, A, I1, I2, I12, J, K1, K2, N1, N2, P, IERR )

      CHARACTER(LEN=*), INTENT(IN)    :: STYPE             ! Section type, left adjusted, upper case
      REAL(DOUBLE)    , INTENT(IN)    :: D(6)              ! Section dimensions DIM1, DIM2, ...
      REAL(DOUBLE)    , INTENT(OUT)   :: A                 ! Area
      REAL(DOUBLE)    , INTENT(OUT)   :: I1, I2, I12       ! Moments and product of inertia about the neutral axis
      REAL(DOUBLE)    , INTENT(OUT)   :: J                 ! Torsional constant
      REAL(DOUBLE)    , INTENT(OUT)   :: K1, K2            ! Shear factors for planes 1 and 2
      REAL(DOUBLE)    , INTENT(OUT)   :: N1, N2            ! y, z coordinates of the neutral axis from the shear centre
      REAL(DOUBLE)    , INTENT(OUT)   :: P(2,4)            ! y, z coordinates of the stress recovery points C, D, E, F
      INTEGER(LONG)   , INTENT(OUT)   :: IERR              ! 0: no error, 1: unknown type, 2: dimensions not a valid section

      INTEGER(LONG)                   :: I, NDIM
      REAL(DOUBLE)                    :: Q(2,4), T

      IERR = 0
      A = 0.D0  ;  I1 = 0.D0  ;  I2 = 0.D0  ;  I12 = 0.D0  ;  J  = 0.D0
      K1 = 0.D0 ;  K2 = 0.D0  ;  N1 = 0.D0  ;  N2  = 0.D0  ;  P  = 0.D0

      NDIM = BEAM_SECTION_NDIM ( STYPE )
      IF (NDIM == 0) THEN
         IERR = 1
         RETURN
      ENDIF

      DO I=1,NDIM                                          ! All dimensions must be positive (TUBE: the inner radius may be 0)
         IF (D(I) <= 0.D0) THEN
            IF ((TRIM(STYPE) == 'TUBE') .AND. (I == 2) .AND. (D(I) == 0.D0)) CYCLE
            IERR = 2
            RETURN
         ENDIF
      ENDDO

      SELECT CASE ( TRIM(STYPE) )

         CASE ('ROD')
            CALL SEC_TUBE  ( D(1), 0.D0, A, I1, I2, J, K1, K2, P )
            K1 = 0.9D0
            K2 = 0.9D0

         CASE ('TUBE')
            IF (D(2) >= D(1)) IERR = 2
            CALL SEC_TUBE  ( D(1), D(2), A, I1, I2, J, K1, K2, P )

         CASE ('BAR')
            CALL SEC_BAR   ( D(1), D(2), A, I1, I2, J, K1, K2, P )

         CASE ('BOX')
            IF ((2.D0*D(4) >= D(1)) .OR. (2.D0*D(3) >= D(2))) IERR = 2
            CALL SEC_BOX   ( D(1), D(2), D(3), D(4), A, I1, I2, J, K1, K2, P )

         CASE ('BOX1')
            IF ((D(5) + D(6) >= D(1)) .OR. (D(3) + D(4) >= D(2))) IERR = 2
            CALL SEC_BOX1  ( D(1), D(2), D(3), D(4), D(5), D(6), A, I1, I2, I12, J, K1, K2, N1, N2, P )

         CASE ('L')
            IF ((D(4) >= D(1)) .OR. (D(3) >= D(2))) IERR = 2
            CALL SEC_L     ( D(1), D(2), D(3), D(4), A, I1, I2, I12, J, K1, K2, N1, N2, P )

         CASE ('I')
            IF ((D(5) + D(6) >= D(1)) .OR. (D(4) > D(2)) .OR. (D(4) > D(3))) IERR = 2
            CALL SEC_I     ( D(1), D(2), D(3), D(4), D(5), D(6), A, I1, I2, J, K1, K2, N1, P )

         CASE ('I1')                                       ! I with equal flanges: DIM1 = 2 flange overhangs, DIM2 = web thickness,
            IF (D(3) >= D(4)) IERR = 2                     ! DIM3 = web height, DIM4 = total height
            T = 0.5D0*(D(4) - D(3))
            CALL SEC_I     ( D(4), D(1)+D(2), D(1)+D(2), D(2), T, T, A, I1, I2, J, K1, K2, N1, P )

         CASE ('T')
            IF ((D(3) >= D(2)) .OR. (D(4) > D(1))) IERR = 2
            CALL SEC_T     ( D(1), D(2), D(3), D(4), A, I1, I2, J, K1, K2, N1, P )

         CASE ('T1')                                       ! T on its side: flange DIM1 x DIM3 along y, web DIM2 x DIM4 along -z
            IF (D(4) > D(1)) IERR = 2
            CALL SEC_T     ( D(1), D(2)+D(3), D(3), D(4), A, I2, I1, J, K2, K1, N2, Q )
            DO I=1,4
               P(1,I) = -Q(2,I)
               P(2,I) =  Q(1,I)
            ENDDO

         CASE ('T2')
            IF ((D(3) >= D(2)) .OR. (D(4) > D(1))) IERR = 2
            CALL SEC_T2    ( D(1), D(2), D(3), D(4), A, I1, I2, J, K1, K2, N1, P )

         CASE ('CHAN')
            IF ((D(3) >= D(1)) .OR. (2.D0*D(4) >= D(2))) IERR = 2
            CALL SEC_CHAN  ( D(1), D(2), D(3), D(4), A, I1, I2, J, K1, K2, N2, P )

         CASE ('CHAN1')                                    ! DIM1 = flange overhang, DIM2 = web thickness, DIM3 = clear height
            IF (D(3) >= D(4)) IERR = 2                     ! between flanges, DIM4 = total height
            T = 0.5D0*(D(4) - D(3))
            CALL SEC_CHAN  ( D(1)+D(2), D(4), D(2), T, A, I1, I2, J, K1, K2, N2, P )
            J = JBAR ( MAX(D(4),D(2)), MIN(D(4),D(2)) ) + 2.D0*JTANH ( D(1), T )

         CASE ('CHAN2')                                    ! Channel open towards +y: DIM1 = flange thk, DIM2 = web thk,
            IF ((D(2) >= D(3)) .OR. (2.D0*D(1) >= D(4))) IERR = 2                 ! DIM3 = height, DIM4 = width
            CALL SEC_CHAN  ( D(3), D(4), D(2), D(1), A, I2, I1, J, K2, K1, N1, Q )
            P(1,1) = Q(2,1)  ;  P(2,1) = Q(1,1)
            P(1,2) = Q(2,4)  ;  P(2,2) = Q(1,4)
            P(1,3) = Q(2,3)  ;  P(2,3) = Q(1,3)
            P(1,4) = Q(2,2)  ;  P(2,4) = Q(1,2)

         CASE ('Z')
            IF (D(3) >= D(4)) IERR = 2
            CALL SEC_Z     ( D(1), D(2), D(3), D(4), A, I1, I2, I12, J, K1, K2, P )

         CASE ('CROSS')
            IF (D(4) > D(3)) IERR = 2
            CALL SEC_CROSS ( D(1), D(2), D(3), D(4), A, I1, I2, J, K1, K2, P )

         CASE ('H')
            IF (D(4) > D(3)) IERR = 2
            CALL SEC_H     ( D(1), D(2), D(3), D(4), A, I1, I2, J, K1, K2, P )

         CASE ('HEXA')
            IF (2.D0*D(1) > D(2)) IERR = 2
            CALL SEC_HEXA  ( D(1), D(2), D(3), A, I1, I2, J, K1, K2, P )

         CASE ('HAT')
            IF ((2.D0*D(2) >= D(1)) .OR. (2.D0*D(2) >= D(3))) IERR = 2
            CALL SEC_HAT   ( D(1), D(2), D(3), D(4), A, I1, I2, J, K1, K2, N1, P )

         CASE ('HAT1')
            IF ((D(3) >= D(1)) .OR. (2.D0*D(4) >= D(3)) .OR. (D(4) + D(5) >= D(2))) IERR = 2
            CALL SEC_HAT1  ( D(1), D(2), D(3), D(4), D(5), A, I1, I2, J, K1, K2, N1, P )

      END SELECT

      IF ((A <= 0.D0) .OR. (I1 <= 0.D0) .OR. (I2 <= 0.D0)) IERR = 2

      END SUBROUTINE BEAM_SECTION_PROPS

! ##################################################################################################################################
! Torsional constant of a rectangle LO x SH (LO >= SH): 2 forms of the usual approximation, as the library uses them

      FUNCTION JTANH ( LO, SH ) RESULT ( J )
      REAL(DOUBLE), INTENT(IN)        :: LO, SH
      REAL(DOUBLE)                    :: J
      J = LO*SH**3*(1.D0/3.D0 - 0.21D0*(SH/LO)*TANH(0.5D0*PI*LO/SH))
      END FUNCTION JTANH

      FUNCTION JBAR ( LO, SH ) RESULT ( J )
      REAL(DOUBLE), INTENT(IN)        :: LO, SH
      REAL(DOUBLE)                    :: J
      J = LO*SH**3*(1.D0/3.D0 - 0.21D0*(SH/LO)*(1.D0 - SH**4/(12.D0*LO**4)))
      END FUNCTION JBAR

! ##################################################################################################################################

      SUBROUTINE SEC_TUBE ( RO, RI, A, I1, I2, J, K1, K2, P )

      REAL(DOUBLE), INTENT(IN)        :: RO, RI
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, P(2,4)

      A  = PI*(RO*RO - RI*RI)
      I1 = PI*(RO**4 - RI**4)/4.D0
      I2 = I1
      J  = 2.D0*I1
      K1 = 0.5D0
      K2 = 0.5D0
      P(:,1) = (/  RO, 0.D0 /)
      P(:,2) = (/ 0.D0,  RO /)
      P(:,3) = (/ -RO, 0.D0 /)
      P(:,4) = (/ 0.D0, -RO /)

      END SUBROUTINE SEC_TUBE

! ##################################################################################################################################

      SUBROUTINE SEC_BAR ( B, H, A, I1, I2, J, K1, K2, P )

      REAL(DOUBLE), INTENT(IN)        :: B, H              ! Width (z) and height (y)
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, P(2,4)

      A  = B*H
      I1 = B*H**3/12.D0
      I2 = H*B**3/12.D0
      J  = JBAR ( MAX(B,H), MIN(B,H) )
      K1 = 5.D0/6.D0
      K2 = 5.D0/6.D0
      CALL CORNERS ( 0.5D0*H, 0.5D0*B, P )

      END SUBROUTINE SEC_BAR

! ##################################################################################################################################

      SUBROUTINE CORNERS ( Y, Z, P )

! Points C, D, E, F at the corners (Y,Z), (-Y,Z), (-Y,-Z), (Y,-Z)

      REAL(DOUBLE), INTENT(IN)        :: Y, Z
      REAL(DOUBLE), INTENT(OUT)       :: P(2,4)

      P(:,1) = (/  Y,  Z /)
      P(:,2) = (/ -Y,  Z /)
      P(:,3) = (/ -Y, -Z /)
      P(:,4) = (/  Y, -Z /)

      END SUBROUTINE CORNERS

! ##################################################################################################################################

      SUBROUTINE SEC_BOX ( B, H, T1, T2, A, I1, I2, J, K1, K2, P )

      REAL(DOUBLE), INTENT(IN)        :: B, H, T1, T2      ! Width, height, thickness of top/bottom walls, of side walls
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, P(2,4)
      REAL(DOUBLE)                    :: BI, HI

      BI = B - 2.D0*T2
      HI = H - 2.D0*T1
      A  = B*H - BI*HI
      I1 = (B*H**3 - BI*HI**3)/12.D0
      I2 = (H*B**3 - HI*BI**3)/12.D0
      J  = 2.D0*T2*T1*(B - T2)**2*(H - T1)**2/(B*T2 + H*T1 - T2*T2 - T1*T1)
      K1 = 2.D0*HI*T2/A
      K2 = 2.D0*BI*T1/A
      CALL CORNERS ( 0.5D0*H, 0.5D0*B, P )

      END SUBROUTINE SEC_BOX

! ##################################################################################################################################

      SUBROUTINE SEC_BOX1 ( W, H, T1, T2, T3, T4, A, I1, I2, I12, J, K1, K2, N1, N2, P )

! Box with 4 different walls: T1 top (+y), T2 bottom, T3 on the +z side, T4 on the -z side

      REAL(DOUBLE), INTENT(IN)        :: W, H, T1, T2, T3, T4
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, I12, J, K1, K2, N1, N2, P(2,4)
      INTEGER(LONG)                   :: I
      REAL(DOUBLE)                    :: AP(4), YP(4), ZP(4), WP(4), HP(4)   ! Area, centroid, width (z) and height (y) of the walls
      REAL(DOUBLE)                    :: BI, HI, AM, BM, YC, ZC, YS, ZS

      HI = H - T1 - T2
      BI = W - T3 - T4
      WP = (/ BI, BI, T3, T4 /)
      HP = (/ T1, T2, H , H  /)
      YP = (/ H - 0.5D0*T1, 0.5D0*T2, 0.5D0*H, 0.5D0*H /)             ! From the bottom face
      ZP = (/ T4 + 0.5D0*BI, T4 + 0.5D0*BI, W - 0.5D0*T3, 0.5D0*T4 /)  ! From the -z face
      AP = WP*HP

      A  = SUM(AP)
      YC = SUM(AP*YP)/A
      ZC = SUM(AP*ZP)/A
      I1 = 0.D0  ;  I2 = 0.D0  ;  I12 = 0.D0
      DO I=1,4
         I1  = I1  + WP(I)*HP(I)**3/12.D0 + AP(I)*(YP(I) - YC)**2
         I2  = I2  + HP(I)*WP(I)**3/12.D0 + AP(I)*(ZP(I) - ZC)**2
         I12 = I12 + AP(I)*(YP(I) - YC)*(ZP(I) - ZC)
      ENDDO

      AM = W - 0.5D0*(T3 + T4)                             ! Sides of the wall mid line
      BM = H - 0.5D0*(T1 + T2)
      J  = 4.D0*(AM*BM)**2/(AM/T1 + AM/T2 + BM/T3 + BM/T4)
      K1 = (T3 + T4)*HI/A
      K2 = (T1 + T2)*BI/A

      YS = T1/(T1 + T2)*BM + 0.5D0*T2                      ! Shear centre from the bottom face and from the -z face
      ZS = T3/(T3 + T4)*AM + 0.5D0*T4
      N1 = YC - YS
      N2 = ZC - ZS
      P(:,1) = (/ H - YS, W - ZS /)
      P(:,2) = (/   - YS, W - ZS /)
      P(:,3) = (/   - YS,   - ZS /)
      P(:,4) = (/ H - YS,   - ZS /)

      END SUBROUTINE SEC_BOX1

! ##################################################################################################################################

      SUBROUTINE SEC_L ( D1, D2, T1, T2, A, I1, I2, I12, J, K1, K2, N1, N2, P )

! Angle: leg D1 along z of thickness T1, leg D2 along y of thickness T2. Shear centre at the intersection of the leg mid lines

      REAL(DOUBLE), INTENT(IN)        :: D1, D2, T1, T2
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, I12, J, K1, K2, N1, N2, P(2,4)
      REAL(DOUBLE)                    :: B, H, H2, B1, YC, ZC

      B  = D1 - 0.5D0*T2
      H  = D2 - 0.5D0*T1
      H2 = D2 - T1
      B1 = D1 - T2
      A  = (B + 0.5D0*T2)*T1 + H2*T2
      YC = T2*H2*(H2 + T1)/(2.D0*A)
      ZC = T1*B1*(B1 + T2)/(2.D0*A)
      I1 = T1**3*(B + 0.5D0*T2)/12.D0 + T1*(B + 0.5D0*T2)*YC**2 + T2*H2**3/12.D0 + H2*T2*(0.5D0*(H2 + T1) - YC)**2
      I2 = T2**3*H2/12.D0 + T2*H2*ZC**2 + T1*(B + 0.5D0*T2)**3/12.D0 + T1*(B + 0.5D0*T2)*(0.5D0*B1 - ZC)**2
      I12 = ZC*YC*T1*T2 - B1*T1*YC*(0.5D0*(B1 + T2) - ZC) - H2*T2*ZC*(0.5D0*(H2 + T1) - YC)
      J  = (T1**3*B + T2**3*H)/3.D0
      K1 = H2*T2/A
      K2 = B1*T1/A
      N1 = YC
      N2 = ZC
      P(:,1) = (/ H         ,  0.5D0*T2 /)
      P(:,2) = (/ -0.5D0*T1 ,  B        /)
      P(:,3) = (/ -0.5D0*T1 , -0.5D0*T2 /)
      P(:,4) = (/ H         , -0.5D0*T2 /)

      END SUBROUTINE SEC_L

! ##################################################################################################################################

      SUBROUTINE SEC_I ( HT, WA, WB, TW, TA, TB, A, I1, I2, J, K1, K2, N1, P )

! I section: total height HT, bottom flange WA x TA, top flange WB x TB, web thickness TW

      REAL(DOUBLE), INTENT(IN)        :: HT, WA, WB, TW, TA, TB
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, N1, P(2,4)
      REAL(DOUBLE)                    :: HW, HF, YC, YS

      HW = HT - (TA + TB)
      HF = HT - 0.5D0*(TA + TB)
      A  = TA*WA + HW*TW + WB*TB
      YC = (0.5D0*HW*(HW + TA)*TW + HF*TB*WB)/A            ! From the mid plane of the bottom flange
      YS = TB*HF*WB**3/(TB*WB**3 + TA*WA**3)
      I1 = WB*TB**3/12.D0 + WA*TA**3/12.D0 + TW*HW**3/12.D0 + (HF - YC)**2*WB*TB + YC**2*WA*TA                                     &
         + (YC - 0.5D0*(HW + TA))**2*HW*TW
      I2 = (WB**3*TB + TA*WA**3 + HW*TW**3)/12.D0
      J  = (TB**3*WB + TA**3*WA + TW**3*HF)/3.D0
      K1 = TW*HW/A
      K2 = 5.D0*(WA*TA + WB*TB)/(6.D0*A)
      N1 = YC - YS
      P(:,1) = (/ HF - YS + 0.5D0*TB,  0.5D0*WB /)
      P(:,2) = (/    - YS - 0.5D0*TA,  0.5D0*WA /)
      P(:,3) = (/    - YS - 0.5D0*TA, -0.5D0*WA /)
      P(:,4) = (/ HF - YS + 0.5D0*TB, -0.5D0*WB /)

      END SUBROUTINE SEC_I

! ##################################################################################################################################

      SUBROUTINE SEC_T ( W, HT, TF, TW, A, I1, I2, J, K1, K2, N1, P )

! T section: flange W x TF at the top, total height HT, web thickness TW. Shear centre in the mid plane of the flange

      REAL(DOUBLE), INTENT(IN)        :: W, HT, TF, TW
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, N1, P(2,4)
      REAL(DOUBLE)                    :: H, HW

      H  = HT - 0.5D0*TF
      HW = HT - TF
      A  = W*TF + HW*TW
      N1 = -HW*TW*(HW + TF)/(2.D0*A)
      I1 = W*TF**3/12.D0 + TW*HW**3/12.D0 + HW*TW*(N1 + 0.5D0*(HW + TF))**2 + W*TF*N1**2
      I2 = (TF*W**3 + HW*TW**3)/12.D0
      J  = (TF**3*W + TW**3*H)/3.D0
      K1 = HW*TW/A
      K2 = TF*W/A
      P(:,1) = (/ 0.5D0*TF,  0.D0    /)
      P(:,2) = (/ 0.5D0*TF,  0.5D0*W /)
      P(:,3) = (/ -H      ,  0.D0    /)
      P(:,4) = (/ 0.5D0*TF, -0.5D0*W /)

      END SUBROUTINE SEC_T

! ##################################################################################################################################

      SUBROUTINE SEC_T2 ( W, HT, TF, TW, A, I1, I2, J, K1, K2, N1, P )

! Inverted T: flange W x TF at the bottom, web of thickness TW up to the height HT

      REAL(DOUBLE), INTENT(IN)        :: W, HT, TF, TW
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, N1, P(2,4)
      INTEGER(LONG)                   :: I, K
      REAL(DOUBLE)                    :: YC, BB, X, F1, F2, YS, EW, EF, HP, XM, XX(2), QW, QF

      A  = W*TF + (HT - TF)*TW
      YC = (0.5D0*W*TF*TF + (HT - TF)*TW*(TF + 0.5D0*(HT - TF)))/A               ! Centroid from the bottom face
      I1 = W*TF**3/12.D0 + W*TF*(YC - 0.5D0*TF)**2 + TW*(HT - TF)**3/12.D0 + TW*(HT - TF)*(TF + 0.5D0*(HT - TF) - YC)**2
      I2 = (TF*W**3 + (HT - TF)*TW**3)/12.D0
      BB = HT - 0.5D0*TF
      J  = (TF**3*W + TW**3*BB)/3.D0

      YS = 0.5D0*TF                                        ! Shear centre from the bottom face: in the flange mid plane unless
      IF (TW*W /= TF*BB) THEN                              ! the library's formula applies (F1 > 0)
         X  = (TW*TF*W**3/12.D0 - TF*TF*W*W*BB/16.D0)/(TW*W - TF*BB)
         F1 = TF*W**3/12.D0 + W*X
         F2 = TF*W*W*BB/16.D0 + X*BB
         IF (F1 > 0.D0) YS = (TF*F1 + TW*F2)/(2.D0*F1)
      ENDIF

! Shear factors from the shear strain energy: K = I^2 / (A * integral of Q^2/t)

      EW = 0.D0                                            ! Plane 1: Q of the web strip above y, through the web and the flange
      DO K=1,2
         IF (K == 1) THEN
            HP = HT - TF  ;  XM = TF + 0.5D0*HP
         ELSE
            HP = TF       ;  XM = 0.5D0*TF
         ENDIF
         DO I=1,8
            XX(1) = XM - 0.5D0*HP*GX(I)
            XX(2) = XM + 0.5D0*HP*GX(I)
            QW = TW*(HT - XX(1))*(0.5D0*(HT + XX(1)) - YC)
            QF = TW*(HT - XX(2))*(0.5D0*(HT + XX(2)) - YC)
            IF (K == 1) THEN
               EW = EW + 0.5D0*HP*GW(I)*(QW*QW + QF*QF)/TW
            ELSE
               EW = EW + 0.5D0*HP*GW(I)*(QW*QW + QF*QF)/W
            ENDIF
         ENDDO
      ENDDO
      K1 = I1*I1/(A*EW)

      EF = 0.D0                                            ! Plane 2: the 2 flange overhangs, and the web as a rectangle
      HP = 0.5D0*(W - TW)
      XM = 0.5D0*TW + 0.5D0*HP
      DO I=1,8
         XX(1) = XM - 0.5D0*HP*GX(I)
         XX(2) = XM + 0.5D0*HP*GX(I)
         QW = 0.5D0*TF*(0.25D0*W*W - XX(1)**2)
         QF = 0.5D0*TF*(0.25D0*W*W - XX(2)**2)
         EF = EF + 0.5D0*HP*GW(I)*(QW*QW + QF*QF)/TF
      ENDDO
      K2 = I2*I2/(2.D0*A*(2.D0*EF + HT*TW**5/120.D0))

      N1 = YC - YS
      P(:,1) = (/ HT - YS,  0.5D0*TW /)
      P(:,2) = (/    - YS,  0.5D0*W  /)
      P(:,3) = (/    - YS, -0.5D0*W  /)
      P(:,4) = (/ HT - YS, -0.5D0*TW /)

      END SUBROUTINE SEC_T2

! ##################################################################################################################################

      SUBROUTINE SEC_CHAN ( D1, D2, TW, TF, A, I1, I2, J, K1, K2, N2, P )

! Channel open towards +z: width D1, height D2, web thickness TW, flange thickness TF

      REAL(DOUBLE), INTENT(IN)        :: D1, D2, TW, TF
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, N2, P(2,4)
      REAL(DOUBLE)                    :: B, H, BF, HW, ZC, ZS, Y

      B  = D1 - 0.5D0*TW
      H  = D2 - TF
      BF = D1 - TW
      HW = D2 - 2.D0*TF
      A  = 2.D0*TF*BF + (H + TF)*TW
      ZC = BF*TF*(BF + TW)/A                               ! Centroid from the web mid plane
      ZS = B*B*TF/(2.D0*B*TF + H*TW/3.D0)                  ! Shear centre from the web mid plane (on the other side)
      I1 = 0.5D0*H*H*TF*BF + BF*TF**3/6.D0 + (H + TF)**3*TW/12.D0
      I2 = (H + TF)*TW**3/12.D0 + BF**3*TF/6.D0 + 0.5D0*(BF + TW)**2*BF*TF - ZC*ZC*A
      J  = (2.D0*B*TF**3 + H*TW**3)/3.D0
      K1 = TW*HW/A
      K2 = 2.D0*TF*BF/A
      N2 = ZC + ZS
      Y  = 0.5D0*(H + TF)
      P(:,1) = (/  Y, ZS + B        /)
      P(:,2) = (/ -Y, ZS + B        /)
      P(:,3) = (/ -Y, ZS - 0.5D0*TW /)
      P(:,4) = (/  Y, ZS - 0.5D0*TW /)

      END SUBROUTINE SEC_CHAN

! ##################################################################################################################################

      SUBROUTINE SEC_Z ( D1, D2, D3, D4, A, I1, I2, I12, J, K1, K2, P )

! Z section: flange overhang D1, web thickness D2, clear height between the flanges D3, total height D4

      REAL(DOUBLE), INTENT(IN)        :: D1, D2, D3, D4
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, I12, J, K1, K2, P(2,4)
      REAL(DOUBLE)                    :: TF

      TF  = 0.5D0*(D4 - D3)
      A   = 2.D0*D1*TF + D4*D2
      I1  = ((D1 + D2)*D4**3 - D1*D3**3)/12.D0
      I2  = 2.D0*(TF*D1**3/12.D0 + D1*TF*(0.5D0*(D1 + D2))**2) + D4*D2**3/12.D0
      I12 = -2.D0*D1*TF*(0.5D0*(D4 - TF))*(0.5D0*(D1 + D2))
      J   = (2.D0*(D1 + D2)*TF**3 + D3*D2**3)/3.D0
      K1  = D2*D3/A
      K2  = 2.D0*D1*TF/A
      P(:,1) = (/  0.5D0*D4,   0.5D0*D2       /)
      P(:,2) = (/ -0.5D0*D4,   D1 + 0.5D0*D2  /)
      P(:,3) = (/ -0.5D0*D4,  -0.5D0*D2       /)
      P(:,4) = (/  0.5D0*D4, -(D1 + 0.5D0*D2) /)

      END SUBROUTINE SEC_Z

! ##################################################################################################################################

      SUBROUTINE SEC_CROSS ( D1, D2, D3, D4, A, I1, I2, J, K1, K2, P )

! Cross: vertical bar D2 x D3, horizontal bar (D1 + D2) x D4 (D1 = sum of the 2 arms)

      REAL(DOUBLE), INTENT(IN)        :: D1, D2, D3, D4
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, P(2,4)

      A  = D3*D2 + D1*D4
      I1 = (D2*D3**3 + D1*D4**3)/12.D0
      I2 = (D4*(D1 + D2)**3 + (D3 - D4)*D2**3)/12.D0
      J  = (D3*D2**3 + D1*D4**3)/3.D0
      K1 = D2*D3/A
      K2 = D4*(D1 + D2)/A
      P(:,1) = (/  0.5D0*D3, 0.D0             /)
      P(:,2) = (/  0.D0    , 0.5D0*(D1 + D2)  /)
      P(:,3) = (/ -0.5D0*D3, 0.D0             /)
      P(:,4) = (/  0.D0    , -0.5D0*(D1 + D2) /)

      END SUBROUTINE SEC_CROSS

! ##################################################################################################################################

      SUBROUTINE SEC_H ( D1, D2, D3, D4, A, I1, I2, J, K1, K2, P )

! H section: 2 vertical bars (D2/2) x D3, joined by a horizontal bar D1 x D4

      REAL(DOUBLE), INTENT(IN)        :: D1, D2, D3, D4
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, P(2,4)

      A  = D3*D2 + D1*D4
      I1 = (D2*D3**3 + D1*D4**3)/12.D0
      I2 = (D3*(D1 + D2)**3 - (D3 - D4)*D1**3)/12.D0
      J  = 2.D0*JTANH ( D3, 0.5D0*D2 ) + JTANH ( MAX(D1,D4), MIN(D1,D4) )
      K1 = 5.D0*D2*D3/(6.D0*A)
      K2 = D1*D4/A
      CALL CORNERS ( 0.5D0*D3, 0.5D0*(D1 + D2), P )

      END SUBROUTINE SEC_H

! ##################################################################################################################################

      SUBROUTINE SEC_HEXA ( D1, D2, D3, A, I1, I2, J, K1, K2, P )

! Hexagon: width D2 (z), height D3 (y), D1 = z length of the 2 tapered ends

      REAL(DOUBLE), INTENT(IN)        :: D1, D2, D3
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, P(2,4)
      INTEGER(LONG)                   :: I, K
      REAL(DOUBLE)                    :: HY, HZ, C, E1, E2, X, Q, Q0

      HY = 0.5D0*D3
      HZ = 0.5D0*D2
      C  = HZ - D1                                         ! Half width of the rectangular part
      A  = D3*(D2 - D1)
      I1 = (D2 - 2.D0*D1)*D3**3/12.D0 + D1*D3**3/24.D0
      I2 = D3*(D2 - 2.D0*D1)**3/12.D0 + 4.D0*(0.5D0*D3*D1**3/36.D0 + 0.25D0*D1*D3*(C + D1/3.D0)**2)
      J  = 0.133D0*D3**3*(D2 - D1)

! Shear factors from the shear strain energy: K = I^2 / (A * integral of Q^2/b)

      E1 = 0.D0                                            ! Plane 1: width D2 - 2*D1*y/HY at the height y
      DO I=1,8
         DO K=-1,1,2
            X  = 0.5D0*HY*(1.D0 + K*GX(I))
            Q  = 0.5D0*D2*(HY*HY - X*X) - 2.D0*D1*(HY**3 - X**3)/(3.D0*HY)
            E1 = E1 + 0.5D0*HY*GW(I)*Q*Q/(D2 - 2.D0*D1*X/HY)
         ENDDO
      ENDDO
      K1 = I1*I1/(2.D0*A*E1)

      E2 = 0.D0                                            ! Plane 2: height D3 for z < C, then D3*(HZ - z)/D1
      Q0 = D3*D1*D1*(HZ + 2.D0*C)/(6.D0*D1)                ! Q of a tapered end
      DO I=1,8
         DO K=-1,1,2
            X  = C + 0.5D0*D1*(1.D0 + K*GX(I))
            Q  = D3*(HZ - X)**2*(HZ + 2.D0*X)/(6.D0*D1)
            E2 = E2 + 0.5D0*D1*GW(I)*Q*Q*D1/(D3*(HZ - X))
            IF (C > 0.D0) THEN
               X  = 0.5D0*C*(1.D0 + K*GX(I))
               Q  = Q0 + 0.5D0*D3*(C*C - X*X)
               E2 = E2 + 0.5D0*C*GW(I)*Q*Q/D3
            ENDIF
         ENDDO
      ENDDO
      K2 = I2*I2/(2.D0*A*E2)

      P(:,1) = (/  HY  , 0.D0 /)
      P(:,2) = (/ -HY  , 0.D0 /)
      P(:,3) = (/  0.D0,  HZ  /)
      P(:,4) = (/  0.D0, -HZ  /)

      END SUBROUTINE SEC_HEXA

! ##################################################################################################################################

      SUBROUTINE SEC_HAT ( H, T, W, WF, A, I1, I2, J, K1, K2, N1, P )

! Open hat of constant thickness T: height H, width of the top W, flanges WF

      REAL(DOUBLE), INTENT(IN)        :: H, T, W, WF
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, N1, P(2,4)
      REAL(DOUBLE)                    :: HW, LF, YC, ZW, ZF, AA, CC, GG, YS, E

      HW = H - 2.D0*T
      LF = WF + T
      A  = W*T + 2.D0*HW*T + 2.D0*LF*T
      YC = -(0.5D0*W*T*T + HW*T*H + 2.D0*LF*T*(H - 0.5D0*T))/A        ! Centroid from the top face (negative: below it)
      I1 = W*T**3/12.D0 + W*T*(YC + 0.5D0*T)**2 + 2.D0*(T*HW**3/12.D0 + HW*T*(YC + 0.5D0*H)**2)                                    &
         + 2.D0*(LF*T**3/12.D0 + LF*T*(YC + H - 0.5D0*T)**2)
      ZW = 0.5D0*(W - T)
      ZF = 0.5D0*W - T + 0.5D0*LF
      I2 = T*W**3/12.D0 + 2.D0*(HW*T**3/12.D0 + HW*T*ZW*ZW) + 2.D0*(T*LF**3/12.D0 + LF*T*ZF*ZF)
      J  = A*T*T/3.D0
      K1 = 2.D0*HW*T/A
      K2 = T*(W - 2.D0*T + 2.D0*WF)/A

      AA = W - T
      CC = H - T
      GG = WF + 0.5D0*T
      YS = CC*(3.D0*AA*AA*CC + 6.D0*AA*AA*GG - 8.D0*GG**3)/(AA**3 + 6.D0*AA*AA*CC + 6.D0*AA*AA*GG + 8.D0*GG**3 + 12.D0*AA*GG*GG)
      E  = YS - 0.5D0*T                                    ! Shear centre above the top face
      N1 = YC - E
      P(:,1) = (/ -E    ,   0.5D0*W       /)
      P(:,2) = (/ -E - H,   0.5D0*W + WF  /)
      P(:,3) = (/ -E - H, -(0.5D0*W + WF) /)
      P(:,4) = (/ -E    ,  -0.5D0*W       /)

      END SUBROUTINE SEC_HAT

! ##################################################################################################################################

      SUBROUTINE SEC_HAT1 ( B1, H, B2, T2, T1, A, I1, I2, J, K1, K2, N1, P )

! Closed hat: base plate B1 x T1, hat of thickness T2 and width B2, total height H

      REAL(DOUBLE), INTENT(IN)        :: B1, H, B2, T2, T1
      REAL(DOUBLE), INTENT(OUT)       :: A, I1, I2, J, K1, K2, N1, P(2,4)
      REAL(DOUBLE)                    :: YC, YS, Z1, Z2, Z3, Z4, ZX, Q1, Q2, Q3, Q4, Q5, Q6, SUMQ, QA, F1, F2, F4M, F4E

      A  = B1*T1 + T2*(B1 - B2) + 2.D0*T2*(H - T1) + T2*(B2 - 2.D0*T2)
      YC = (0.5D0*B1*T1*T1 + T2*(B1 - B2)*(T1 + 0.5D0*T2) + T2*(H*H - T1*T1) + T2*(B2 - 2.D0*T2)*(H - 0.5D0*T2))/A
      I1 = B1*T1**3/12.D0 + B1*T1*(YC - 0.5D0*T1)**2 + (B1 - B2)*T2**3/12.D0 + (B1 - B2)*T2*(YC - (T1 + 0.5D0*T2))**2              &
         + T2*(H - T1)**3/6.D0 + 2.D0*T2*(H - T1)*(YC - (0.5D0*(H - T1) + T1))**2                                                  &
         + (B2 - 2.D0*T2)*T2**3/12.D0 + (B2 - 2.D0*T2)*T2*(YC - (H - 0.5D0*T2))**2
      I2 = T1*B1**3/12.D0 + T2*(B1 - B2)**3/48.D0 + T2*(B1 - B2)*(B1 + B2)**2/16.D0 + (H - T1)*T2**3/6.D0                          &
         + 0.5D0*(H - T1)*T2*(B2 - T2)**2 + 2.D0*T2*(0.5D0*B2 - T2)**3/3.D0
      J  = 4.D0*T1*T2*(B2 - T2)**2*(H - 0.5D0*T1 - 0.5D0*T2)**2/((B2 - T2)*(T1 + T2) + T1*(2.D0*H - T1 - T2))                      &
         + (B1 - B2)*(T1 + T2)**3/3.D0

      Z1 = 0.5D0*(B1 - B2 + T2)                            ! Shear centre
      Z2 = H - T2 - T1
      Z3 = B2 - T2
      Z4 = H - 0.5D0*T2 - 0.5D0*T1
      ZX = 2.D0*(T2*Z1**3/12.D0 + 0.25D0*T2*Z1*(Z1 + Z3)**2) + 2.D0*(0.25D0*Z2*T2*Z3**2 + Z2*T2**3/12.D0) + T2*Z3**3/12.D0         &
         + T1*B1**3/12.D0
      Q1 = 0.5D0*T2*Z1*(Z1 + Z3)
      Q2 = Q1 + 0.5D0*Z2*T2*Z3
      Q3 = Q2 + T2*Z3*Z3/8.D0
      Q4 = T1*B1*B1/8.D0
      Q5 = 0.5D0*T1*Z1*(Z1 + Z3)
      Q6 = T2*B1*B1/8.D0
      SUMQ = (Q1 + Q2)*Z2/T2 + (Q2 + 2.D0*(Q3 - Q2)/3.D0)*Z3/T2 - (Q5 + 2.D0*(Q4 - Q5)/3.D0)*Z3/T1
      QA  = SUMQ/(2.D0*Z2/T2 + Z3/T2 + Z3/T1)
      F1  = 2.D0*(Z1 + 0.5D0*Z3)*Q6/3.D0 - 0.5D0*Z3*Q1 - Z3*(Q6 - Q1)/3.D0
      F2  = Z2*(0.5D0*(Q1 + Q2) - QA)
      F4M = Z3*(Q5 + QA + 2.D0*(Q4 - Q5)/3.D0)
      F4E = 2.D0*(Z1 + 0.5D0*Z3)*Q4/3.D0 - 0.5D0*Z3*Q5 - Z3*(Q4 - Q5)/3.D0
      YS  = (2.D0*F1*Z2 - F2*Z3 + (F4M + 2.D0*F4E)*Z4)/ZX + 0.5D0*T2

      K1 = 2.D0*(H - T1 - T2)*T2/A
      K2 = 1.D0 - K1
      N1 = YS - (H - YC)
      P(:,1) = (/ YS - H, -0.5D0*B1 /)
      P(:,2) = (/ YS - H,  0.5D0*B1 /)
      P(:,3) = (/ YS    , -0.5D0*B2 /)
      P(:,4) = (/ YS    ,  0.5D0*B2 /)

      END SUBROUTINE SEC_HAT1

   END MODULE BEAM_SECTION_LIBRARY
