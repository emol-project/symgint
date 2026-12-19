C ============================================================================
C test_f77.f  --  Fortran 77 (trailing underscore) linkage & physics test
C ============================================================================
      PROGRAM TESTF77
      IMPLICIT NONE
      INTEGER IH, ISYS, IBLD, ISYM, IX2E, IERR, IATM, NVAL
      INTEGER NATM, NSH, NAO, NELEC, HASMCP, SNAO, SNSH, SNIRR
      INTEGER NQW, NQE, XCNT
      INTEGER IZ(3)
      DOUBLE PRECISION XYZ(3, 3)
      DOUBLE PRECISION ENUC, RESH, XTR, CERR, IERRS, OERR
      DOUBLE PRECISION S(7, 7), H(7, 7), D(7, 7)
      DOUBLE PRECISION FJ(7, 7), FK(7, 7)
      DOUBLE PRECISION SRED(7, 7), HRED(7, 7)
      DOUBLE PRECISION E1(3), C1(3), SH2(2, 2), HH2(2, 2), BUF(16)
      DOUBLE PRECISION HTR, ETR, DIFF
      INTEGER I, J, NFAIL

      NFAIL = 0
      WRITE(*,*) '=== Fortran 77 (trailing underscore) FFI Test ==='

      CALL GINT_OPEN('tables', 5, IH, IERR)
      IF (IERR .NE. 0) THEN
         WRITE(*,*) '  [FAIL] GINT_OPEN failed'
         STOP 1
      END IF

C     1. One-line named H2O / STO-3G
      IZ(1) = 8
      IZ(2) = 1
      IZ(3) = 1
      XYZ(1,1) =  0.0D0
      XYZ(2,1) =  0.0D0
      XYZ(3,1) =  0.0D0
      XYZ(1,2) =  0.0D0
      XYZ(2,2) =  1.4304D0
      XYZ(3,2) =  1.1072D0
      XYZ(1,3) =  0.0D0
      XYZ(2,3) = -1.4304D0
      XYZ(3,3) =  1.1072D0

      CALL GINT_SYS_CREATE(IH, 3, IZ, XYZ, 'STO-3G', ISYS, IERR)
      IF (IERR .NE. 0) THEN
         WRITE(*,*) '  [FAIL] GINT_SYS_CREATE failed'
         STOP 1
      END IF
      CALL GINT_SYS_INFO(ISYS, 1, NATM, NSH, NAO, NELEC, ENUC, HASMCP)
      WRITE(*,'(A,5I4,F12.6)') '  H2O/STO-3G info:',
     &     NATM, NSH, NAO, NELEC, HASMCP, ENUC
      IF (NATM .NE. 3 .OR. NAO .NE. 7 .OR. NELEC .NE. 10) THEN
         NFAIL = NFAIL + 1
      END IF

      CALL GINT_1E_OVL(IH, ISYS, 1, S, IERR)
      CALL GINT_1E_HCORE(IH, ISYS, 1, H, IERR)
      HTR = 0.0D0
      DO 10 I = 1, NAO
         HTR = HTR + H(I, I)
         IF (DABS(S(I, I) - 1.0D0) .GT. 1.0D-12) NFAIL = NFAIL + 1
   10 CONTINUE
      WRITE(*,'(A,F16.10)') '  tr(Hcore) = ', HTR

C     Test direct J/K with identity density
      DO 25 J = 1, NAO
         DO 20 I = 1, NAO
            D(I, J) = 0.0D0
   20    CONTINUE
         D(J, J) = 1.0D0
   25 CONTINUE
      CALL GINT_JK(IH, ISYS, 1, D, FJ, FK, IERR)
      IF (IERR .NE. 0) NFAIL = NFAIL + 1
      ETR = 0.0D0
      DO 30 I = 1, NAO
         ETR = ETR + FJ(I, I) - 0.5D0 * FK(I, I)
   30 CONTINUE
      WRITE(*,'(A,F16.10)') '  tr(J - 0.5*K) = ', ETR

C     2. C2v symmetry space & reduced 1e/2e integrals
      CALL GINT_SYM_CREATE(IH, ISYS, 'C2v', ISYM, IERR)
      IF (IERR .NE. 0) THEN
         WRITE(*,*) '  [FAIL] GINT_SYM_CREATE C2v failed'
         STOP 1
      END IF
      CALL GINT_SYM_INFO(ISYM, SNAO, SNSH, SNIRR, CERR, IERRS, OERR)
      CALL GINT_SYM_1E(IH, ISYM, 1, SRED, HRED, RESH, IERR)
      CALL GINT_SYM_2E(IH, ISYM, 0, IX2E, NQW, NQE, IERR)
      CALL GINT_X2E_STATS(IX2E, XCNT, XTR)
      WRITE(*,'(A,I6,A,E10.3,A,I6,A,F14.8)')
     &     '  C2v: nsh=', SNSH, ' res_h=', RESH,
     &     ' x2e=', XCNT, ' trace=', XTR
      IF (RESH .GT. 1.0D-11 .OR. CERR .GT. 1.0D-11) NFAIL = NFAIL + 1
      CALL GINT_X2E_DESTROY(IX2E)
      CALL GINT_SYM_DESTROY(ISYM)
      CALL GINT_SYS_DESTROY(ISYS)

C     3. Explicit builder (H2 / STO-3G)
      E1(1) = 3.42525091D0
      E1(2) = 0.62391373D0
      E1(3) = 0.16885540D0
      C1(1) = 0.15432897D0
      C1(2) = 0.53532814D0
      C1(3) = 0.44463454D0
      CALL GINT_BUILDER_NEW(IH, IBLD, IERR)
      CALL GINT_BUILDER_ADD_ATOM(IBLD, 1, 0.0D0, 0.0D0, 0.0D0,
     &     ' ', ' ', IATM, IERR)
      CALL GINT_BUILDER_ADD_SHELL(IBLD, IATM, 0, 3, E1, C1, 1, IERR)
      CALL GINT_BUILDER_ADD_ATOM(IBLD, 1, 0.0D0, 0.0D0, 1.4D0,
     &     ' ', ' ', IATM, IERR)
      CALL GINT_BUILDER_ADD_SHELL(IBLD, IATM, 0, 3, E1, C1, 1, IERR)
      CALL GINT_BUILDER_FINISH(IBLD, ISYS, IERR)
      CALL GINT_1E_OVL(IH, ISYS, 1, SH2, IERR)
      CALL GINT_1E_HCORE(IH, ISYS, 1, HH2, IERR)
      CALL GINT_2E_SHELL(IH, ISYS, 1, 1, 1, 1, 1, BUF, NVAL)
      DIFF = DABS(SH2(1, 2) - 0.6593182D0)
      WRITE(*,'(A,F12.8,A,F12.8)')
     &     '  Explicit H2: S12=', SH2(1,2), ' (11|11)=', BUF(1)
      IF (DIFF .GT. 1.0D-6 .OR. DABS(BUF(1) - 0.7746059D0) .GT. 1.0D-6)
     &     NFAIL = NFAIL + 1
      CALL GINT_SYS_DESTROY(ISYS)
      CALL GINT_CLOSE(IH)

      IF (NFAIL .EQ. 0) THEN
         WRITE(*,*) '  [PASS] Fortran 77 FFI all checks passed'
      ELSE
         WRITE(*,*) '  [FAIL] Fortran 77 FFI failures:', NFAIL
         STOP 1
      END IF
      END
