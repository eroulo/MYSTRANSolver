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

   MODULE BEAM_ELEMENT_KERNEL

! Element matrices of the CBEAM element in element coordinates. This module has no model data: everything comes in by argument.

! The element x axis is the line of shear centres from end A to end B, plane 1 is the element x-y plane. The 12 DOF's are the 3
! displacements and 3 rotations of the shear centre at end A, then at end B. The cross section is defined at NSTA stations (the 1st
! at end A, the last at end B) and varies linearly between stations. At a station, SEC(.,i) has:

!     (1) x/L   (2) A   (3) I1   (4) I2   (5) I12   (6) J   (7) NSM

! The neutral axis is at (N1, N2) from the shear centre and the nonstructural mass at (M1, M2); these are given at the 2 ends
! (OFF_NA, OFF_NSM = y, z at end A, y, z at end B).

! Stiffness: the flexibility of the element cantilevered at end A is integrated with 3 Gauss points between successive stations,
! from the axial strain and the 2 curvatures of the neutral axis, the 2 transverse shears (shear factors K1, K2; a zero factor means
! no shear flexibility in that plane) and the twist about the shear centre. The transverse shear that strains the section is reduced
! by the shear relief of a tapered flanged beam: Q1 = V1 - S1*M1/L, Q2 = V2 - S2*M2/L. The stiffness is the inverse of the
! flexibility, completed by equilibrium. This is the element of commercial Nastran: its element matrices are reproduced to the
! digits printed.

! Span loads (forces and moments on the element axis, concentrated or varying linearly over a part of the length) are described
! by LD(.,i):

!     (1) 1 for a force, 2 for a moment          (2), (3) x at the begin and at the end of the load (equal: a concentrated load)
!     (4:6) the load at (2), per length if distributed, in element coordinates               (7:9) the load per length at (3)

! The loads on the 2 ends that are equivalent to them are the fixed end forces with the sign changed: from the displacements of
! end B of the element cantilevered at end A under the span loads, integrated with the same section flexibility as the stiffness,
! with 3 Gauss points between successive stations and load ends (exact for a uniform element). Commercial Nastran does not divide
! the integration at the load ends (it uses 3 points between stations, 6 over an element with 2 stations), so that its end loads
! differ for loads on a part of the length and are a step function of the position of a concentrated load.

   USE PENTIUM_II_KIND, ONLY       :  LONG, DOUBLE

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: BEAM_STIFFNESS, BEAM_MASS, BEAM_SECTION_AT, BEAM_SPAN_LOADS, BEAM_SPAN_RESULTANT

   REAL(DOUBLE), PARAMETER         :: G3X(3) = (/ -0.774596669241483377D0, 0.D0, 0.774596669241483377D0 /)
   REAL(DOUBLE), PARAMETER         :: G3W(3) = (/ 5.D0/9.D0, 8.D0/9.D0, 5.D0/9.D0 /)

   CONTAINS

! ##################################################################################################################################

      SUBROUTINE BEAM_SECTION_AT ( NSTA, SEC, XI, S )

! Section properties S(2:7) at x/L = XI, by linear interpolation between the stations

      INTEGER(LONG), INTENT(IN)       :: NSTA
      REAL(DOUBLE) , INTENT(IN)       :: SEC(7,NSTA), XI
      REAL(DOUBLE) , INTENT(OUT)      :: S(7)
      INTEGER(LONG)                   :: I, K
      REAL(DOUBLE)                    :: R

      K = 1
      DO I=1,NSTA-2
         IF (XI > SEC(1,I+1)) K = I + 1
      ENDDO
      R = 0.D0
      IF (SEC(1,K+1) > SEC(1,K)) R = (XI - SEC(1,K))/(SEC(1,K+1) - SEC(1,K))
      S    = SEC(:,K) + R*(SEC(:,K+1) - SEC(:,K))
      S(1) = XI

      END SUBROUTINE BEAM_SECTION_AT

! ##################################################################################################################################

      SUBROUTINE BEAM_STIFFNESS ( NSTA, SEC, L, E, G, K1, K2, S1, S2, OFF_NA, KE, IERR )

      INTEGER(LONG), INTENT(IN)       :: NSTA              ! Number of stations (>= 2)
      REAL(DOUBLE) , INTENT(IN)       :: SEC(7,NSTA)       ! Section data at the stations (see above)
      REAL(DOUBLE) , INTENT(IN)       :: L                 ! Length between the shear centres at the 2 ends
      REAL(DOUBLE) , INTENT(IN)       :: E, G              ! Young's and shear modulus
      REAL(DOUBLE) , INTENT(IN)       :: K1, K2            ! Shear factors
      REAL(DOUBLE) , INTENT(IN)       :: S1, S2            ! Shear relief coefficients
      REAL(DOUBLE) , INTENT(IN)       :: OFF_NA(4)         ! Neutral axis offsets N1(A), N2(A), N1(B), N2(B)
      REAL(DOUBLE) , INTENT(OUT)      :: KE(12,12)         ! Stiffness matrix in element coordinates
      INTEGER(LONG), INTENT(OUT)      :: IERR              ! 0: no error, 1: section properties give a singular flexibility

      INTEGER(LONG)                   :: I, J, K, IS, IG, INFO
      LOGICAL                         :: NO_TORSION, NO_TOR
      REAL(DOUBLE)                    :: F(6,6), B(6,6), C(6,6), XI, WT, RN1, RN2, KBB(6,6), EQ(6,6), EK(6,6)

      IERR = 0
      KE   = 0.D0
      F    = 0.D0
      NO_TORSION = .FALSE.

      DO IS=1,NSTA-1
         DO IG=1,3

            XI = 0.5D0*(SEC(1,IS) + SEC(1,IS+1)) + 0.5D0*(SEC(1,IS+1) - SEC(1,IS))*G3X(IG)
            WT = 0.5D0*(SEC(1,IS+1) - SEC(1,IS))*L*G3W(IG)
            CALL BEAM_SECTION_BC ( NSTA, SEC, L, E, G, K1, K2, S1, S2, OFF_NA, XI, B, C, RN1, RN2, NO_TOR, IERR )
            IF (IERR /= 0) RETURN
            IF (NO_TOR) NO_TORSION = .TRUE.

            F = F + WT*MATMUL( TRANSPOSE(B), MATMUL( C, B ) )

         ENDDO
      ENDDO

      IF (NO_TORSION) F(4,4) = 1.D0                        ! J = 0 at a station: no torsional stiffness (torsion is uncoupled in F)

      KBB = F
      CALL DPOTRF ( 'U', 6, KBB, 6, INFO )
      IF (INFO == 0) CALL DPOTRI ( 'U', 6, KBB, 6, INFO )
      IF (INFO /= 0) THEN
         IERR = 1
         RETURN
      ENDIF
      DO I=2,6
         DO J=1,I-1
            KBB(I,J) = KBB(J,I)
         ENDDO
      ENDDO
      IF (NO_TORSION) KBB(4,4) = 0.D0

      EQ = 0.D0                                            ! Loads on end A = -EQ * loads on end B
      DO I=1,6
         EQ(I,I) = 1.D0
      ENDDO
      EQ(5,3) = -L
      EQ(6,2) =  L

      EK = MATMUL( EQ, KBB )
      KE(1:6 ,1:6 ) =  MATMUL( EK, TRANSPOSE(EQ) )
      KE(1:6 ,7:12) = -EK
      KE(7:12,1:6 ) = -TRANSPOSE(EK)
      KE(7:12,7:12) =  KBB

      DO I=2,12                                            ! Exact symmetry
         DO K=1,I-1
            KE(I,K) = 0.5D0*(KE(I,K) + KE(K,I))
            KE(K,I) = KE(I,K)
         ENDDO
      ENDDO

      END SUBROUTINE BEAM_STIFFNESS

! ##################################################################################################################################

      SUBROUTINE BEAM_SECTION_BC ( NSTA, SEC, L, E, G, K1, K2, S1, S2, OFF_NA, XI, B, C, RN1, RN2, NO_TOR, IERR )

! At x/L = XI: the matrix B of the section forces per unit loads on end B, the section flexibility C and the neutral axis offsets

      INTEGER(LONG), INTENT(IN)       :: NSTA
      REAL(DOUBLE) , INTENT(IN)       :: SEC(7,NSTA), L, E, G, K1, K2, S1, S2, OFF_NA(4), XI
      REAL(DOUBLE) , INTENT(OUT)      :: B(6,6), C(6,6), RN1, RN2
      LOGICAL      , INTENT(OUT)      :: NO_TOR            ! True if there is no torsional stiffness at this section
      INTEGER(LONG), INTENT(OUT)      :: IERR              ! 1 if the section properties are not those of a section
      INTEGER(LONG)                   :: I
      REAL(DOUBLE)                    :: S(7), D, DET

      IERR   = 0
      NO_TOR = .FALSE.
      B      = 0.D0
      C      = 0.D0

      CALL BEAM_SECTION_AT ( NSTA, SEC, XI, S )
      RN1 = OFF_NA(1) + XI*(OFF_NA(3) - OFF_NA(1))
      RN2 = OFF_NA(2) + XI*(OFF_NA(4) - OFF_NA(2))
      D   = L*(1.D0 - XI)                            ! Distance to end B

! B: section forces (N, V1, V2, T, bending moments about y and z at the neutral axis) per unit loads on end B

      B = 0.D0
      DO I=1,6
         B(I,I) = 1.D0
      ENDDO
      B(5,3) = -D
      B(5,1) = -RN2
      B(6,2) =  D
      B(6,1) =  RN1
      B(2,:) = B(2,:) - (S1/L)*B(6,:)                ! Shear relief
      B(3,:) = B(3,:) + (S2/L)*B(5,:)

! C: section flexibility

      DET = S(3)*S(4) - S(5)*S(5)
      IF ((S(2) <= 0.D0) .OR. (DET <= 0.D0)) THEN
         IERR = 1
         RETURN
      ENDIF
      C = 0.D0
      C(1,1) = 1.D0/(E*S(2))
      IF (K1 /= 0.D0) C(2,2) = 1.D0/(K1*S(2)*G)
      IF (K2 /= 0.D0) C(3,3) = 1.D0/(K2*S(2)*G)
      IF (G*S(6) > 0.D0) THEN
         C(4,4) = 1.D0/(G*S(6))
      ELSE
         NO_TOR = .TRUE.
      ENDIF
      C(5,5) = S(3)/(E*DET)
      C(5,6) = S(5)/(E*DET)
      C(6,5) = C(5,6)
      C(6,6) = S(4)/(E*DET)

      END SUBROUTINE BEAM_SECTION_BC

! ##################################################################################################################################

      SUBROUTINE BEAM_SPAN_RESULTANT ( NLD, LD, XA, XB, X0, R )

! Resultant R (3 forces, 3 moments about the point of the element axis at X0) of the parts of the span loads between XA and XB

      INTEGER(LONG), INTENT(IN)       :: NLD
      REAL(DOUBLE) , INTENT(IN)       :: LD(9,NLD), XA, XB, X0
      REAL(DOUBLE) , INTENT(OUT)      :: R(6)
      INTEGER(LONG)                   :: I, IG
      REAL(DOUBLE)                    :: A, B, LO, HI, X, V(3)
      REAL(DOUBLE) , PARAMETER        :: G2 = 0.577350269189625765D0

      R = 0.D0
      DO I=1,NLD
         A = LD(2,I)
         B = LD(3,I)
         IF (B <= A) THEN
            IF ((A >= XA) .AND. (A <= XB)) CALL ADD ( A, LD(4:6,I) )
         ELSE
            LO = MAX(A,XA)
            HI = MIN(B,XB)
            IF (HI > LO) THEN                              ! (2 points integrate the linear load and its moment exactly)
               DO IG=1,2
                  X = 0.5D0*(LO + HI) + 0.5D0*(HI - LO)*G2*(2*IG - 3)
                  V = 0.5D0*(HI - LO)*(LD(4:6,I) + (LD(7:9,I) - LD(4:6,I))*(X - A)/(B - A))
                  CALL ADD ( X, V )
               ENDDO
            ENDIF
         ENDIF
      ENDDO

      CONTAINS

         SUBROUTINE ADD ( X, V )

         REAL(DOUBLE), INTENT(IN)     :: X, V(3)

         IF (NINT(LD(1,I)) == 1) THEN
            R(1:3) = R(1:3) + V
            R(5)   = R(5) - (X - X0)*V(3)
            R(6)   = R(6) + (X - X0)*V(2)
         ELSE
            R(4:6) = R(4:6) + V
         ENDIF

         END SUBROUTINE ADD

      END SUBROUTINE BEAM_SPAN_RESULTANT

! ##################################################################################################################################

      SUBROUTINE BEAM_SPAN_LOADS ( NSTA, SEC, L, E, G, K1, K2, S1, S2, OFF_NA, KE, NLD, LD, PE )

! Loads PE on the 2 ends, in element coordinates, that are equivalent to the span loads LD. KE is the stiffness matrix from subr
! BEAM_STIFFNESS (without pin flags).

      INTEGER(LONG), INTENT(IN)       :: NSTA, NLD
      REAL(DOUBLE) , INTENT(IN)       :: SEC(7,NSTA), L, E, G, K1, K2, S1, S2, OFF_NA(4), KE(12,12), LD(9,NLD)
      REAL(DOUBLE) , INTENT(OUT)      :: PE(12)
      INTEGER(LONG)                   :: I, J, IS, IG, NB, IERR
      LOGICAL                         :: NO_TOR
      REAL(DOUBLE)                    :: BRK(NSTA+2*NLD), B(6,6), C(6,6), RN1, RN2, X, WT, R(6), S(6), D0(6)

      PE = 0.D0

      NB = NSTA                                            ! Integration intervals: between the stations and the load ends
      BRK(1:NSTA) = SEC(1,:)*L
      DO I=1,NLD
         DO J=2,3
            IF ((LD(J,I) > 0.D0) .AND. (LD(J,I) < L)) THEN
               NB = NB + 1
               BRK(NB) = LD(J,I)
            ENDIF
         ENDDO
      ENDDO
      DO I=2,NB
         X = BRK(I)
         J = I - 1
         DO WHILE (J >= 1)
            IF (BRK(J) <= X) EXIT
            BRK(J+1) = BRK(J)
            J = J - 1
         ENDDO
         BRK(J+1) = X
      ENDDO

      D0 = 0.D0                                            ! Displ's of end B of the cantilever under the span loads
      DO IS=1,NB-1
         IF (BRK(IS+1) - BRK(IS) <= 1.D-12*L) CYCLE
         DO IG=1,3
            X  = 0.5D0*(BRK(IS) + BRK(IS+1)) + 0.5D0*(BRK(IS+1) - BRK(IS))*G3X(IG)
            WT = 0.5D0*(BRK(IS+1) - BRK(IS))*G3W(IG)
            CALL BEAM_SECTION_BC ( NSTA, SEC, L, E, G, K1, K2, S1, S2, OFF_NA, X/L, B, C, RN1, RN2, NO_TOR, IERR )
            IF (IERR /= 0) RETURN
            CALL BEAM_SPAN_RESULTANT ( NLD, LD, X, L, X, R )   ! Section forces from the loads beyond x, as in B
            S    = R
            S(5) = R(5) - RN2*R(1)
            S(6) = R(6) + RN1*R(1)
            S(2) = S(2) - (S1/L)*S(6)
            S(3) = S(3) + (S2/L)*S(5)
            D0   = D0 + WT*MATMUL( TRANSPOSE(B), MATMUL( C, S ) )
         ENDDO
      ENDDO

      PE(7:12) = MATMUL( KE(7:12,7:12), D0 )
      CALL BEAM_SPAN_RESULTANT ( NLD, LD, 0.D0, L, 0.D0, R )   ! End A has the rest of the loads
      PE(1:6)  = R - PE(7:12)
      PE(5)    = PE(5) + L*PE(9)
      PE(6)    = PE(6) - L*PE(8)

      END SUBROUTINE BEAM_SPAN_LOADS

! ##################################################################################################################################

      SUBROUTINE BEAM_MASS ( NSTA, SEC, L, RHO, NSI, OFF_NA, OFF_NSM, ROTARY, COUPLED, ME )

! Mass matrix in element coordinates.

! The structural mass RHO*A is on the neutral axis and the nonstructural mass NSM at (M1, M2). The section also has the polar
! inertia RHO*(I1 + I2) + NSI in twist and, if ROTARY, the inertias RHO*I2 and RHO*I1 in the 2 bending rotations.

! COUPLED = .FALSE. (lumped): the mass per length is shared between the ends with linear weights; each end gets the rigid body
! mass matrix of its share at the end's own offsets. The bending rotary inertias use the end A section for both ends, as commercial
! Nastran does.

! COUPLED = .TRUE. (consistent): the displacement of a mass point is interpolated linearly along x for the axial displacement, and
! with the cubic beam functions for the 2 transverse displacements, from the displacements of that mass point at the 2 ends
! (end displacements and rotations with the end's offsets). The rotary inertias use linear interpolation of the rotations.

      INTEGER(LONG), INTENT(IN)       :: NSTA
      REAL(DOUBLE) , INTENT(IN)       :: SEC(7,NSTA)
      REAL(DOUBLE) , INTENT(IN)       :: L
      REAL(DOUBLE) , INTENT(IN)       :: RHO               ! Mass density
      REAL(DOUBLE) , INTENT(IN)       :: NSI(2)            ! Nonstructural mass moment of inertia per length at ends A, B
      REAL(DOUBLE) , INTENT(IN)       :: OFF_NA(4)         ! Neutral axis offsets N1(A), N2(A), N1(B), N2(B)
      REAL(DOUBLE) , INTENT(IN)       :: OFF_NSM(4)        ! Nonstructural mass offsets M1(A), M2(A), M1(B), M2(B)
      LOGICAL      , INTENT(IN)       :: ROTARY            ! Include the bending rotary inertias
      LOGICAL      , INTENT(IN)       :: COUPLED           ! Consistent mass matrix if true, lumped if false
      REAL(DOUBLE) , INTENT(OUT)      :: ME(12,12)

      INTEGER(LONG)                   :: I, J, IS, IG, IM, IE, IO, ID(3)
      REAL(DOUBLE)                    :: G4X(4), G4W(4), S(7), XI, WT, LA(2), H(4), P(3,12), MU, OFF(4), Y, Z, RJ(3), R

      G4X = (/ -0.861136311594052575D0, -0.339981043584856265D0, 0.339981043584856265D0, 0.861136311594052575D0 /)
      G4W = (/  0.347854845137453857D0,  0.652145154862546143D0, 0.652145154862546143D0, 0.347854845137453857D0 /)

      ME = 0.D0
      R  = 0.D0
      IF (ROTARY) R = 1.D0

      DO IS=1,NSTA-1
         DO IG=1,4                                         ! 4 points integrate the degree 7 integrands exactly

            XI = 0.5D0*(SEC(1,IS) + SEC(1,IS+1)) + 0.5D0*(SEC(1,IS+1) - SEC(1,IS))*G4X(IG)
            WT = 0.5D0*(SEC(1,IS+1) - SEC(1,IS))*L*G4W(IG)
            CALL BEAM_SECTION_AT ( NSTA, SEC, XI, S )
            LA(1) = 1.D0 - XI
            LA(2) = XI
            RJ(1) = RHO*(S(3) + S(4)) + NSI(1) + XI*(NSI(2) - NSI(1))

            IF (COUPLED) THEN

               H(1) = 1.D0 - 3.D0*XI**2 + 2.D0*XI**3
               H(2) = L*(XI - 2.D0*XI**2 + XI**3)
               H(3) = 3.D0*XI**2 - 2.D0*XI**3
               H(4) = L*(XI**3 - XI**2)

               DO IM=1,2
                  IF (IM == 1) THEN
                     MU  = RHO*S(2)
                     OFF = OFF_NA
                  ELSE
                     MU  = S(7)
                     OFF = OFF_NSM
                  ENDIF
                  IF (MU == 0.D0) CYCLE
                  P = 0.D0
                  DO IE=1,2
                     IO = 6*(IE - 1)
                     Y  = OFF(2*IE-1)
                     Z  = OFF(2*IE)
                     P(1,IO+1) =  LA(IE)
                     P(1,IO+5) =  LA(IE)*Z
                     P(1,IO+6) = -LA(IE)*Y
                     P(2,IO+2) =  H(2*IE-1)
                     P(2,IO+4) = -H(2*IE-1)*Z
                     P(2,IO+6) =  H(2*IE)
                     P(3,IO+3) =  H(2*IE-1)
                     P(3,IO+4) =  H(2*IE-1)*Y
                     P(3,IO+5) = -H(2*IE)
                  ENDDO
                  ME = ME + WT*MU*MATMUL( TRANSPOSE(P), P )
               ENDDO

               RJ(2) = R*RHO*S(4)
               RJ(3) = R*RHO*S(3)
               DO I=1,3
                  ID(1) = 3 + I
                  ID(2) = 9 + I
                  DO IE=1,2
                     DO J=1,2
                        ME(ID(IE),ID(J)) = ME(ID(IE),ID(J)) + WT*RJ(I)*LA(IE)*LA(J)
                     ENDDO
                  ENDDO
               ENDDO

            ELSE

               RJ(2) = R*RHO*SEC(4,1)
               RJ(3) = R*RHO*SEC(3,1)
               DO IE=1,2
                  IO = 6*(IE - 1)
                  DO IM=1,2
                     IF (IM == 1) THEN
                        MU = RHO*S(2)*WT*LA(IE)
                        Y  = OFF_NA(2*IE-1)
                        Z  = OFF_NA(2*IE)
                     ELSE
                        MU = S(7)*WT*LA(IE)
                        Y  = OFF_NSM(2*IE-1)
                        Z  = OFF_NSM(2*IE)
                     ENDIF
                     DO I=1,3
                        ME(IO+I,IO+I) = ME(IO+I,IO+I) + MU
                     ENDDO
                     ME(IO+1,IO+5) = ME(IO+1,IO+5) + MU*Z
                     ME(IO+1,IO+6) = ME(IO+1,IO+6) - MU*Y
                     ME(IO+2,IO+4) = ME(IO+2,IO+4) - MU*Z
                     ME(IO+3,IO+4) = ME(IO+3,IO+4) + MU*Y
                     ME(IO+4,IO+4) = ME(IO+4,IO+4) + MU*(Y*Y + Z*Z)
                     ME(IO+5,IO+5) = ME(IO+5,IO+5) + MU*Z*Z
                     ME(IO+6,IO+6) = ME(IO+6,IO+6) + MU*Y*Y
                     ME(IO+5,IO+6) = ME(IO+5,IO+6) - MU*Y*Z
                  ENDDO
                  DO I=1,3
                     ME(IO+3+I,IO+3+I) = ME(IO+3+I,IO+3+I) + WT*LA(IE)*RJ(I)
                  ENDDO
               ENDDO

            ENDIF

         ENDDO
      ENDDO

      IF (.NOT.COUPLED) THEN                               ! Lumped: only the upper triangle of each end block was set
         DO I=2,12
            DO J=1,I-1
               ME(I,J) = ME(J,I)
            ENDDO
         ENDDO
      ENDIF

      END SUBROUTINE BEAM_MASS

   END MODULE BEAM_ELEMENT_KERNEL
