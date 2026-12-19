! ============================================================================
! test_f90.f90  --  Fortran 90/99/2003 (ISO_C_BINDING) verification test
! ============================================================================
program test_f90
  use, intrinsic :: iso_c_binding
  use gint_c
  implicit none

  type(gint_handle)  :: h
  type(gint_system)  :: sys
  type(gint_builder) :: bld
  type(gint_sym)     :: sym
  type(gint_x2e)     :: x2e

  integer :: iz(3), nao, nsh, nelec, iatm, nfail, i
  integer(c_long) :: nq_w, nq_eval, xcnt
  real(c_double) :: xyz(3, 3), res_h, c_err, i_err, o_err, xtr, buf(16)
  real(c_double), allocatable :: S(:,:), Hc(:,:), D(:,:), J(:,:), K(:,:)
  real(c_double), allocatable :: S_red(:,:), H_red(:,:)
  real(c_double) :: e1(3) = [3.42525091d0, 0.62391373d0, 0.16885540d0]
  real(c_double) :: c1(3) = [0.15432897d0, 0.53532814d0, 0.44463454d0]

  nfail = 0
  print *, "=== Fortran 90/99 (ISO_C_BINDING) FFI Test ==="

  h = gint_open("tables", 5)

  ! 1. One-line named H2O / STO-3G
  iz = [8, 1, 1]
  xyz(:,1) = [0.0d0,  0.0d0,    0.0d0]
  xyz(:,2) = [0.0d0,  1.4304d0, 1.1072d0]
  xyz(:,3) = [0.0d0, -1.4304d0, 1.1072d0]
  sys = gint_sys_create(h, iz, xyz, "STO-3G")
  nao   = gint_sys_nao(sys, .true.)
  nelec = gint_sys_nelec(sys)
  if (nao /= 7 .or. nelec /= 10 .or. gint_sys_has_mcp(sys)) nfail = nfail + 1

  allocate(S(nao, nao), Hc(nao, nao), D(nao, nao), J(nao, nao), K(nao, nao))
  call gint_1e_ovl(h, sys, S)
  call gint_1e_hcore(h, sys, Hc)
  D = 0.0d0
  do i = 1, nao
    if (abs(S(i,i) - 1.0d0) > 1.0d-12) nfail = nfail + 1
    D(i,i) = 1.0d0
  end do
  call gint_jk(h, sys, D, J, K)
  call gint_jengine(h, sys, D, Hc, .true., 1.0d-16)
  if (maxval(abs(Hc - J)) > 1.0d-12) nfail = nfail + 1
  call gint_1e_hcore(h, sys, Hc)
  print '(A,I4,A,F16.10)', "  H2O/STO-3G nao=", nao, " tr(Hcore)=", sum([(Hc(i,i), i=1,nao)])

  ! 2. C2v symmetry space & skeleton 1e/2e
  sym = gint_sym_create(h, sys, "C2v")
  nsh = gint_sym_nsh(sym)
  call gint_sym_diagnostics(sym, c_err, i_err, o_err)
  allocate(S_red(nsh, nsh), H_red(nsh, nsh))
  call gint_sym_1e_reduce(h, sym, S_red, H_red, res_h, .true.)
  x2e = gint_sym_2e_build(h, sym, 0, nq_w, nq_eval)
  xcnt = gint_x2e_count(x2e)
  xtr  = gint_x2e_trace_diag(x2e)
  print '(A,I4,A,ES10.3,A,I6,A,F14.8)', "  C2v: nsh=", nsh, " res_h=", res_h, &
        " x2e=", xcnt, " trace=", xtr
  if (res_h > 1.0d-11 .or. c_err > 1.0d-11 .or. o_err > 1.0d-11) nfail = nfail + 1
  call gint_x2e_destroy(x2e)
  call gint_sym_destroy(sym)
  call gint_sys_destroy(sys)
  deallocate(S, Hc, D, J, K, S_red, H_red)

  ! 3. Explicit builder (H2 / STO-3G)
  bld = gint_builder_new(h)
  iatm = gint_builder_add_atom(bld, 1, 0.0d0, 0.0d0, 0.0d0)
  i = gint_builder_add_shell(bld, iatm, 0, e1, c1, .true.)
  iatm = gint_builder_add_atom(bld, 1, 0.0d0, 0.0d0, 1.4d0)
  i = gint_builder_add_shell(bld, iatm, 0, e1, c1, .true.)
  sys = gint_builder_finish(bld)
  allocate(S(2, 2))
  call gint_1e_ovl(h, sys, S)
  i = gint_2e_shell(h, sys, 1, 1, 1, 1, buf)
  print '(A,F12.8,A,F12.8)', "  Explicit H2: S12=", S(1,2), " (11|11)=", buf(1)
  if (abs(S(1,2) - 0.6593182d0) > 1.0d-6 .or. abs(buf(1) - 0.7746059d0) > 1.0d-6) nfail = nfail + 1
  deallocate(S)
  call gint_sys_destroy(sys)
  call gint_close(h)

  if (nfail == 0) then
    print *, "  [PASS] Fortran 90/99 FFI all checks passed"
  else
    print *, "  [FAIL] Fortran 90/99 FFI failures:", nfail
    stop 1
  end if
end program test_f90
