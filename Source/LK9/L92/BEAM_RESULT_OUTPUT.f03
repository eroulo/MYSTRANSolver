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

   MODULE BEAM_RESULT_OUTPUT

! Element forces, stresses and strains of the CBEAM element at its stations (end A, the intermediate stations of the PBEAM with
! SO = YES and end B), written to the F06 file and to the OP2 file (OEF1X, OES1X, OSTR1X, element type 2).

! With PEL the forces of the grids on the 2 ends of the element in local element coordinates (the element axis is the line of the
! shear centres), the internal forces at the distance x from end A are those of the BAR element:

!     M1 = -PEL(6) + PEL(2)*x      V1 = -PEL(2)      Fx = -PEL(1)
!     M2 =  PEL(5) + PEL(3)*x      V2 = -PEL(3)      T  = -PEL(4)

! With span loads (PLOAD1) PEL is less the loads on the ends that are equivalent to them, and the forces of end A in these
! expressions have added to them the resultant at end A of the span loads between end A and x (a concentrated load at x is not
! in it: the forces are those just before the load).

! The shears and the torque are at the shear centre. The bending moments that are output are those about the neutral axis, whose
! y, z coordinates from the shear centre (N1, N2) vary linearly from end A to end B:

!     M1 = M1 + N1*Fx              M2 = M2 + N2*Fx

! The stress at a recovery point with coordinates (y, z) from the shear centre is

!     Fx/A - [ (M1*I2 - M2*I12)*(y - N1) + (M2*I1 - M1*I12)*(z - N2) ] / (I1*I2 - I12**2)

! and the strain is the stress divided by Young's modulus.

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: OFP3_BEAM

   CONTAINS

! ##################################################################################################################################

      SUBROUTINE OFP3_BEAM ( JVEC, OT4_EROW )

      USE PENTIUM_II_KIND, ONLY       :  BYTE, LONG, DOUBLE
      USE IOUNT1, ONLY                :  WRT_BUG, ERR, F06, OP2
      USE SCONTR, ONLY                :  BLNK_SUB_NAM, ELOUT_ELFE_BIT, ELOUT_STRE_BIT, ELOUT_STRN_BIT, IBIT, INT_EIG_NUM,          &
                                         INT_SC_NUM, MBUG, MPBEAM_STA, NELE, SOL_NAME
      USE CONSTANTS_1, ONLY           :  ZERO, ONE
      USE PARAMS, ONLY                :  OTMSKIP, POST
      USE OUTPUT4_MATRICES, ONLY      :  OTM_ELFE, OTM_STRE, OTM_STRN, TXT_ELFE, TXT_STRE, TXT_STRN
      USE EIGEN_MATRICES_1, ONLY      :  EIGEN_VAL
      USE NONLINEAR_PARAMS, ONLY      :  LOAD_ISTEP
      USE MODEL_STUF, ONLY            :  AGRID, EDAT, EID, ELEM_LEN_AB, ELOUT, EMAT, EPNT, EPROP, ETYPE, LABEL,                    &
                                         NUM_EMG_FATAL_ERRS, PEL, PLY_NUM, SCNUM, STITLE, TITLE, TYPE, ULT_STRE
      USE CC_OUTPUT_DESCRIBERS, ONLY  :  FORC_F06, STRE_F06, STRN_F06
      USE, INTRINSIC :: ISO_FORTRAN_ENV, ONLY: REAL32, INT32

      USE EMG_MOD, ONLY               :  EMG
      USE RESULT_COORDINATES, ONLY    :  ELMDIS
      USE LINE_ELEMENTS, ONLY         :  BEAM_PLOAD1
      USE BEAM_ELEMENT_KERNEL, ONLY   :  BEAM_SPAN_RESULTANT
      USE ELEMENT_RECOVERY_SUPPORT, ONLY: CALC_ELEM_NODE_FORCES
      USE MODAL_OUTPUT_WRITERS, ONLY  :  WRITE_SUBCASE_EIGENVEC_HEADER
      USE OP2_GEOMETRY_OUTPUT, ONLY   :  END_OP2_TABLE
      USE OP2_FORCE_OUTPUT, ONLY      :  SET_OEF_TABLE_NAME, WRITE_OEF3_STATIC
      USE OP2_STRESS_OUTPUT, ONLY     :  GET_STRESS_CODE, SET_OES_TABLE_NAME, SET_OST_TABLE_NAME, WRITE_OES3_STATIC

      IMPLICIT NONE

      CHARACTER(20*BYTE)              :: ITEM              ! Description of a row of an OTM
      CHARACTER( 3*BYTE), PARAMETER   :: OTM_ITEM(6,2) = RESHAPE( (/ 'M1 ', 'M2 ', 'V1 ', 'V2 ', 'FX ', 'T  ',                    &
                                                                     'SXC', 'SXD', 'SXE', 'SXF', '   ', '   ' /), (/ 6, 2 /) )
      INTEGER(LONG), PARAMETER        :: MSTA = MPBEAM_STA   ! Max number of stations (the OP2 records always have 11)

      CHARACTER(LEN=LEN(BLNK_SUB_NAM)):: SUBR_NAME = 'OFP3_BEAM'
      CHARACTER( 1*BYTE)              :: OPT(6)            ! Option indicators for subr EMG, called herein
      CHARACTER( 8*BYTE)              :: TABLE_NAME        ! Name of the OP2 table
      CHARACTER( 8*BYTE)              :: CMS(2)            ! Margins of safety as written to F06
      CHARACTER(LEN=128)              :: TITLEI, STITLEI, LABELI

      INTEGER(LONG), INTENT(IN)       :: JVEC              ! Solution vector number
      INTEGER(LONG), INTENT(INOUT)    :: OT4_EROW(3)       ! Row numbers of the OTM's of the element forces, stresses and strains
      INTEGER(LONG)                   :: ANALYSIS_CODE     ! OP2: static/modal/etc.
      INTEGER(LONG)                   :: BIT(3)            ! Bits in ELOUT of the 3 kinds of output
      INTEGER(LONG)                   :: DEVICE_CODE = 1   ! OP2: PLOT
      INTEGER(LONG)                   :: FIELD5_INT_MODE   ! OP2
      INTEGER(LONG)                   :: I,J,K,L,M         ! DO loop indices
      INTEGER(LONG)                   :: ISUBCASE          ! Subcase ID
      INTEGER(LONG)                   :: ISUBCASE_INDEX    ! Index into SCNUM
      INTEGER(LONG)                   :: ITABLE            ! OP2 subtable number
      INTEGER(LONG)                   :: KIND              ! 1: forces, 2: stresses, 3: strains
      INTEGER(LONG)                   :: NLD               ! Number of span loads of an element
      INTEGER(LONG), PARAMETER        :: NOTM(3) = (/ 6, 4, 4 /)   ! OTM rows per output station for the 3 kinds of output
      INTEGER(LONG)                   :: NREQ              ! Number of BEAM elements with a request for this kind of output
      INTEGER(LONG)                   :: NSTA              ! Number of stations of the PBEAM
      INTEGER(LONG)                   :: NUM               ! Counter of elements
      INTEGER(LONG)                   :: NUM_WIDE          ! OP2: words per element
      INTEGER(LONG)                   :: STRESS_CODE       ! OP2
      INTEGER(LONG), ALLOCATABLE      :: EIDS(:)           ! Element ID's
      INTEGER(LONG), ALLOCATABLE      :: GRD(:,:)          ! Grid ID at each output station (0 for an intermediate station)
      INTEGER(LONG), ALLOCATABLE      :: NOUT(:)           ! Number of output stations of each element

      LOGICAL                         :: WRITE_F06, WRITE_OP2
      LOGICAL, ALLOCATABLE            :: MSP(:,:,:)        ! True if a margin of safety is printed

      REAL(DOUBLE)                    :: A, I1, I2, I12    ! Section properties at a station
      REAL(DOUBLE)                    :: DET               ! I1*I2 - I12**2
      REAL(DOUBLE)                    :: E                 ! Young's modulus
      REAL(DOUBLE)                    :: FIELD6_EIGENVALUE ! OP2
      REAL(DOUBLE)                    :: FX, M1, M2, V1, V2, TQ   ! Internal forces at a station
      REAL(DOUBLE), ALLOCATABLE       :: LD(:,:)           ! Span loads of an element
      REAL(DOUBLE)                    :: N1, N2            ! Neutral axis coordinates at a station
      REAL(DOUBLE)                    :: PA(6)             ! Forces of end A with the span loads up to a station
      REAL(DOUBLE)                    :: PE(12)            ! Loads on the ends equivalent to the span loads
      REAL(DOUBLE)                    :: RSL(6)            ! Resultant at end A of the span loads up to a station
      REAL(DOUBLE)                    :: S(4)              ! Stresses at the 4 recovery points
      REAL(DOUBLE)                    :: SMAX, SMIN        ! Max, min of S
      REAL(DOUBLE)                    :: X                 ! Distance from end A
      REAL(DOUBLE)                    :: XI                ! X/XB of a station
      REAL(DOUBLE)                    :: Y, Z              ! Coordinates of a recovery point from the neutral axis
      REAL(DOUBLE), ALLOCATABLE       :: VAL(:,:,:)        ! Output values (9 per station): X/XB, then 8 values
      REAL(REAL32)                    :: BLANK_MS          ! A blank margin of safety in the OP2: the integer 1 (a margin that
!                                                            is not printed in the F06 file)

      INTRINSIC IAND

! **********************************************************************************************************************************
      BIT(1) = ELOUT_ELFE_BIT
      BIT(2) = ELOUT_STRE_BIT
      BIT(3) = ELOUT_STRN_BIT

      BLANK_MS = TRANSFER(1_INT32, BLANK_MS)

      OPT(1) = 'N'                                         ! OPT(1) is for calc of ME
      OPT(2) = 'Y'                                         ! OPT(2) is for calc of PTE
      OPT(3) = 'N'                                         ! OPT(3) is for calc of SEi, STEi
      OPT(4) = 'Y'                                         ! OPT(4) is for calc of KE-linear
      OPT(5) = 'N'                                         ! OPT(5) is for calc of PPE
      OPT(6) = 'N'                                         ! OPT(6) is for calc of KE-diff stiff

kinds:DO KIND=1,3

         NREQ = 0
         DO J=1,NELE
            IF (ETYPE(J) == 'BEAM    ') THEN
               IF (IAND(ELOUT(J,INT_SC_NUM),IBIT(BIT(KIND))) > 0) NREQ = NREQ + 1
            ENDIF
         ENDDO
         IF (NREQ == 0) CYCLE kinds

         ALLOCATE ( EIDS(NREQ), GRD(MSTA,NREQ), NOUT(NREQ), VAL(9,MSTA,NREQ), MSP(2,MSTA,NREQ) )
         VAL = ZERO
         GRD = 0
         MSP = .FALSE.

! Calculate the output values

         NUM = 0
elems:   DO J=1,NELE

            IF (ETYPE(J) /= 'BEAM    ') CYCLE elems
            IF (IAND(ELOUT(J,INT_SC_NUM),IBIT(BIT(KIND))) == 0) CYCLE elems

            EID  = EDAT(EPNT(J))
            TYPE = ETYPE(J)
            DO K=0,MBUG-1
               WRT_BUG(K) = 0
            ENDDO
            PLY_NUM = 0
            NUM = NUM + 1
            EIDS(NUM) = EID
            NOUT(NUM) = 0
            CALL EMG ( J, OPT, 'N', SUBR_NAME, 'N' )
            IF (NUM_EMG_FATAL_ERRS > 0) CYCLE elems
            CALL ELMDIS
            CALL CALC_ELEM_NODE_FORCES
            NLD = 0                                        ! Span loads of the static subcase
            IF ((SOL_NAME(1:7) == 'STATICS') .OR. (SOL_NAME(1:8) == 'NLSTATIC') .OR.                                               &
               ((SOL_NAME(1:8) == 'BUCKLING') .AND. (LOAD_ISTEP == 1))) THEN
               CALL BEAM_PLOAD1 ( INT_SC_NUM, NLD, LD, PE )
            ENDIF

            E    = EMAT(1,1)
            NSTA = NINT(EPROP(17))
            DO I=1,NSTA
               K = 17 + 16*(I-1)
               IF (NINT(EPROP(K+16)) == 0) CYCLE           ! SO = NO at this station
               NOUT(NUM) = NOUT(NUM) + 1
               L   = NOUT(NUM)
               XI  = EPROP(K+1)
               X   = XI*ELEM_LEN_AB
               IF (I == 1   ) GRD(L,NUM) = AGRID(1)
               IF (I == NSTA) GRD(L,NUM) = AGRID(2)

               PA = PEL(1:6)
               IF (NLD > 0) THEN
                  CALL BEAM_SPAN_RESULTANT ( NLD, LD, ZERO, X - 1.D-9*ELEM_LEN_AB, ZERO, RSL )
                  PA = PA - PE(1:6) + RSL
               ENDIF
               FX  = -PA(1)
               V1  = -PA(2)
               V2  = -PA(3)
               TQ  = -PA(4)
               N1  = EPROP(13) + XI*(EPROP(15) - EPROP(13))
               N2  = EPROP(14) + XI*(EPROP(16) - EPROP(14))
               M1  = -PA(6) + PA(2)*X + N1*FX
               M2  =  PA(5) + PA(3)*X + N2*FX

               VAL(1,L,NUM) = XI
               IF (KIND == 1) THEN
                  VAL(2,L,NUM) = M1
                  VAL(3,L,NUM) = M2
                  VAL(4,L,NUM) = V1
                  VAL(5,L,NUM) = V2
                  VAL(6,L,NUM) = FX
                  VAL(7,L,NUM) = TQ
                  VAL(8,L,NUM) = ZERO                      ! Warping torque
               ELSE
                  A   = EPROP(K+2)
                  I1  = EPROP(K+3)
                  I2  = EPROP(K+4)
                  I12 = EPROP(K+5)
                  DET = I1*I2 - I12*I12
                  DO M=1,4
                     Y    = EPROP(K+6+2*M) - N1
                     Z    = EPROP(K+7+2*M) - N2
                     S(M) = FX/A - ((M1*I2 - M2*I12)*Y + (M2*I1 - M1*I12)*Z)/DET
                  ENDDO
                  SMAX = MAXVAL(S)
                  SMIN = MINVAL(S)
                  IF (KIND == 2) THEN                      ! Margins of safety from the stress limits of the material
                     IF ((ULT_STRE(1,1) > ZERO) .AND. (SMAX > ZERO)) THEN
                        VAL(8,L,NUM) = ULT_STRE(1,1)/SMAX - ONE
                        MSP(1,L,NUM) = .TRUE.
                     ENDIF
                     IF ((DABS(ULT_STRE(2,1)) > ZERO) .AND. (SMIN < ZERO)) THEN
                        VAL(9,L,NUM) = -DABS(ULT_STRE(2,1))/SMIN - ONE
                        MSP(2,L,NUM) = .TRUE.
                     ENDIF
                  ELSE
                     S    = S/E
                     SMAX = SMAX/E
                     SMIN = SMIN/E
                  ENDIF
                  VAL(2:5,L,NUM) = S
                  VAL(6,L,NUM)   = SMAX
                  VAL(7,L,NUM)   = SMIN
               ENDIF
            ENDDO

         ENDDO elems

         VAL = VAL + ZERO                                  ! (no negative zeros in the output)

! Craig-Bampton model generation: rows of the output transformation matrices (JVEC is the column), after those of the other
! elements: the 6 forces, or the 4 stresses or strains at the recovery points, at each output station

         IF (SOL_NAME(1:12) == 'GEN CB MODEL') THEN
            DO I=1,NUM
               DO L=1,NOUT(I)
                  DO K=1,NOTM(KIND)
                     OT4_EROW(KIND) = OT4_EROW(KIND) + 1
                     M = OT4_EROW(KIND)
                     WRITE(ITEM,'(A,F5.3)') OTM_ITEM(K,MIN(KIND,2))//' X/XB=', VAL(1,L,I)
                     IF (KIND == 1) THEN
                        OTM_ELFE(M,JVEC) = VAL(1+K,L,I)
                        IF (JVEC == 1) WRITE(TXT_ELFE(M),9192) M, 'Element engineering force      ', 'BEAM    ', EIDS(I), ITEM
                     ELSE IF (KIND == 2) THEN
                        OTM_STRE(M,JVEC) = VAL(1+K,L,I)
                        IF (JVEC == 1) WRITE(TXT_STRE(M),9192) M, 'Element stress                 ', 'BEAM    ', EIDS(I), ITEM
                     ELSE
                        OTM_STRN(M,JVEC) = VAL(1+K,L,I)
                        IF (JVEC == 1) WRITE(TXT_STRN(M),9192) M, 'Element strain                 ', 'BEAM    ', EIDS(I), ITEM
                     ENDIF
                  ENDDO
               ENDDO
               IF (JVEC == 1) THEN                         ! OTMSKIP blank separator lines, as for the other elements
                  DO K=1,OTMSKIP
                     OT4_EROW(KIND) = OT4_EROW(KIND) + 1
                     IF (KIND == 1) WRITE(TXT_ELFE(OT4_EROW(KIND)),9199)
                     IF (KIND == 2) WRITE(TXT_STRE(OT4_EROW(KIND)),9199)
                     IF (KIND == 3) WRITE(TXT_STRN(OT4_EROW(KIND)),9199)
                  ENDDO
               ENDIF
            ENDDO
         ENDIF

! Subcase data for the headers (as in the other subr's that write element output)

         IF (KIND == 1) WRITE_F06 = FORC_F06
         IF (KIND == 2) WRITE_F06 = STRE_F06
         IF (KIND == 3) WRITE_F06 = STRN_F06
         WRITE_OP2 = (POST == -1)

         ANALYSIS_CODE     = 1
         FIELD5_INT_MODE   = 0
         FIELD6_EIGENVALUE = ZERO
         ISUBCASE_INDEX    = 1
         IF      (SOL_NAME(1:7) == 'STATICS') THEN
            ISUBCASE_INDEX  = JVEC
            FIELD5_INT_MODE = SCNUM(JVEC)
         ELSE IF (SOL_NAME(1:8) == 'NLSTATIC') THEN
            ANALYSIS_CODE   = 10
            FIELD5_INT_MODE = SCNUM(JVEC)
         ELSE IF ((SOL_NAME(1:8) == 'BUCKLING') .AND. (LOAD_ISTEP == 1)) THEN
            FIELD5_INT_MODE = SCNUM(JVEC)
         ELSE IF ((SOL_NAME(1:8) == 'BUCKLING') .AND. (LOAD_ISTEP == 2)) THEN
            ISUBCASE_INDEX    = 2
            ANALYSIS_CODE     = 8
            FIELD5_INT_MODE   = JVEC
            FIELD6_EIGENVALUE = EIGEN_VAL(JVEC)
         ELSE IF (SOL_NAME(1:5) == 'MODES') THEN
            ISUBCASE_INDEX    = MAX(1,INT_SC_NUM)
            ANALYSIS_CODE     = 2
            FIELD5_INT_MODE   = INT_EIG_NUM
            FIELD6_EIGENVALUE = EIGEN_VAL(JVEC)
         ENDIF
         ISUBCASE = SCNUM(ISUBCASE_INDEX)
         TITLEI   = TITLE(INT_SC_NUM)
         STITLEI  = STITLE(INT_SC_NUM)
         LABELI   = LABEL(INT_SC_NUM)

! F06

         IF (WRITE_F06) THEN
            CALL WRITE_SUBCASE_EIGENVEC_HEADER ( JVEC, WRITE_F06 )
            IF (KIND == 1) WRITE(F06,101)
            IF (KIND == 2) WRITE(F06,201)
            IF (KIND == 3) WRITE(F06,301)
            DO I=1,NUM
               DO L=1,NOUT(I)
                  IF (KIND == 1) THEN
                     IF (L == 1) THEN
                        WRITE(F06,102) EIDS(I), GRD(L,I), (VAL(K,L,I),K=1,8)
                     ELSE
                        WRITE(F06,103)          GRD(L,I), (VAL(K,L,I),K=1,8)
                     ENDIF
                  ELSE
                     CMS(1:2)(1:) = ' '
                     DO K=1,2
                        IF (MSP(K,L,I)) THEN
                           IF (DABS(VAL(7+K,L,I)) < 9999.D0) THEN
                              WRITE(CMS(K),'(F8.3)') VAL(7+K,L,I)
                           ELSE
                              WRITE(CMS(K),'(1ES8.1)') VAL(7+K,L,I)
                           ENDIF
                        ENDIF
                     ENDDO
                     IF (L == 1) THEN
                        WRITE(F06,202) EIDS(I), GRD(L,I), (VAL(K,L,I),K=1,7), CMS(1), CMS(2)
                     ELSE
                        WRITE(F06,203)          GRD(L,I), (VAL(K,L,I),K=1,7), CMS(1), CMS(2)
                     ENDIF
                  ENDIF
               ENDDO
            ENDDO
         ENDIF

! OP2: one record per element type and vector. Each element has 11 stations: those that are output, then zeros

         IF (WRITE_OP2) THEN
            ITABLE     = 0
            TYPE       = 'BEAM    '
            IF (KIND == 1) THEN
               TABLE_NAME = 'OEF ERR '
               NUM_WIDE   = 100
               CALL SET_OEF_TABLE_NAME ( TYPE, TABLE_NAME, ITABLE )
               CALL WRITE_OEF3_STATIC ( ITABLE, ISUBCASE, DEVICE_CODE, ANALYSIS_CODE, 2, NUM_WIDE,                                 &
                                        TITLEI, STITLEI, LABELI, FIELD5_INT_MODE, FIELD6_EIGENVALUE )
            ELSE
               TABLE_NAME = 'OES ERR '
               NUM_WIDE   = 111
               IF (KIND == 2) THEN
                  CALL SET_OES_TABLE_NAME ( TYPE, TABLE_NAME, ITABLE )
                  CALL GET_STRESS_CODE ( STRESS_CODE, 1, 0, 0 )
               ELSE
                  CALL SET_OST_TABLE_NAME ( TYPE, TABLE_NAME, ITABLE )
                  CALL GET_STRESS_CODE ( STRESS_CODE, 1, 1, 0 )
               ENDIF
               CALL WRITE_OES3_STATIC ( ITABLE, ISUBCASE, DEVICE_CODE, 2, NUM_WIDE, STRESS_CODE,                                   &
                                        TITLEI, STITLEI, LABELI, FIELD5_INT_MODE, FIELD6_EIGENVALUE )
            ENDIF
            WRITE(OP2) NUM_WIDE*NUM
            IF (KIND == 1) THEN
               WRITE(OP2) ( EIDS(I)*10+DEVICE_CODE, ( GRD(L,I), (REAL(VAL(K,L,I),4),K=1,8), L=1,11 ), I=1,NUM )
            ELSE
               WRITE(OP2) ( EIDS(I)*10+DEVICE_CODE, ( GRD(L,I), (REAL(VAL(K,L,I),4),K=1,7),                                        &
                            MERGE(REAL(VAL(8,L,I),4), BLANK_MS, MSP(1,L,I) .OR. (L > NOUT(I))),                                    &
                            MERGE(REAL(VAL(9,L,I),4), BLANK_MS, MSP(2,L,I) .OR. (L > NOUT(I))), L=1,11 ), I=1,NUM )
            ENDIF
            CALL END_OP2_TABLE ( ITABLE )
         ENDIF

         DEALLOCATE ( EIDS, GRD, NOUT, VAL, MSP )

      ENDDO kinds

      RETURN

! **********************************************************************************************************************************
  101 FORMAT(40X,'E L E M E N T   E N G I N E E R I N G   F O R C E S',/,                                                          &
             47X,'F O R   E L E M E N T   T Y P E   B E A M',//,                                                                   &
             20X,'Stat Dist/   - Bending Moments -            - Web  Shears -            Axial          Total         Warping',/,  &
             3X,'Element-ID  Grid   Length    Plane 1       Plane 2        Plane 1       Plane 2        Force          Torque',    &
             '         Torque')

  102 FORMAT(I13,/,11X,I9,F8.3,7(1ES15.6))

  103 FORMAT(11X,I9,F8.3,7(1ES15.6))

  201 FORMAT(18X,'E L E M E N T   S T R E S S E S   I N   L O C A L   E L E M E N T   C O O R D I N A T E   S Y S T E M',/,        &
             47X,'F O R   E L E M E N T   T Y P E   B E A M',//,                                                                   &
             20X,'Stat Dist/',/,                                                                                                   &
             3X,'Element-ID  Grid   Length    SXC           SXD           SXE           SXF           S-Max         S-Min',        &
             '        M.S.-T   M.S.-C')

  202 FORMAT(I13,/,11X,I9,F8.3,6(1ES14.6),2X,A8,1X,A8)

  203 FORMAT(11X,I9,F8.3,6(1ES14.6),2X,A8,1X,A8)

  301 FORMAT(18X,'E L E M E N T   S T R A I N S   I N   L O C A L   E L E M E N T   C O O R D I N A T E   S Y S T E M',/,          &
             47X,'F O R   E L E M E N T   T Y P E   B E A M',//,                                                                   &
             20X,'Stat Dist/',/,                                                                                                   &
             3X,'Element-ID  Grid   Length    SXC           SXD           SXE           SXF           S-Max         S-Min')

 9192 FORMAT(I8,1X,A,A8,I8,4X,A20)

 9199 FORMAT(' ')

! **********************************************************************************************************************************

      END SUBROUTINE OFP3_BEAM

   END MODULE BEAM_RESULT_OUTPUT
