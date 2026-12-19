! ============================================================================
! gint_mod.f90  --  Fortran 90/95/99/2003 ISO_C_BINDING module for SymGINT
! ============================================================================
! Compile & link example:
!   gfortran -O2 bindings/fortran/gint_mod.f90 myprog.f90 libsymgint.a -lm
! ============================================================================
module gint_c
  use, intrinsic :: iso_c_binding
  implicit none
  private

  ! Opaque handle wrappers (type-safe in Fortran)
  type, public :: gint_handle
    type(c_ptr) :: ptr = c_null_ptr
  end type gint_handle

  type, public :: gint_system
    type(c_ptr) :: ptr = c_null_ptr
  end type gint_system

  type, public :: gint_builder
    type(c_ptr) :: ptr = c_null_ptr
  end type gint_builder

  type, public :: gint_sym
    type(c_ptr) :: ptr = c_null_ptr
  end type gint_sym

  type, public :: gint_x2e
    type(c_ptr) :: ptr = c_null_ptr
  end type gint_x2e

  ! Public Fortran API
  public :: gint_open, gint_close, gint_load_gbas, gint_load_gmcp
  public :: gint_sys_create, gint_sys_destroy
  public :: gint_sys_natm, gint_sys_nshell, gint_sys_nao, gint_sys_nelec
  public :: gint_sys_enuc, gint_sys_has_mcp, gint_sys_use_sph
  public :: gint_builder_new, gint_builder_add_atom, gint_builder_add_shell
  public :: gint_builder_set_mcp_local, gint_builder_add_mcp_core, gint_builder_finish
  public :: gint_1e_ovl, gint_1e_kin, gint_1e_nuc, gint_1e_hcore, gint_1e_dipole
  public :: gint_2e_full, gint_2e_shell, gint_jk, gint_jengine
  public :: gint_sym_create, gint_sym_destroy, gint_sym_nao, gint_sym_nsh, gint_sym_nirr
  public :: gint_sym_diagnostics, gint_sym_1e_reduce, gint_sym_2e_build
  public :: gint_x2e_destroy, gint_x2e_count, gint_x2e_trace_diag, gint_x2e_get, gint_sym_jk

  ! Direct C ABI interfaces (gint_ffi.h)
  interface
    function c_gint_ffi_open(tdir, max_l) bind(c, name="gint_ffi_open")
      import :: c_ptr, c_char, c_int
      character(kind=c_char), intent(in) :: tdir(*)
      integer(c_int), value :: max_l
      type(c_ptr) :: c_gint_ffi_open
    end function

    subroutine c_gint_ffi_close(h) bind(c, name="gint_ffi_close")
      import :: c_ptr
      type(c_ptr), value :: h
    end subroutine

    function c_gint_ffi_load_gbas(h, path) bind(c, name="gint_ffi_load_gbas")
      import :: c_ptr, c_char, c_int
      type(c_ptr), value :: h
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: c_gint_ffi_load_gbas
    end function

    function c_gint_ffi_load_gmcp(h, path) bind(c, name="gint_ffi_load_gmcp")
      import :: c_ptr, c_char, c_int
      type(c_ptr), value :: h
      character(kind=c_char), intent(in) :: path(*)
      integer(c_int) :: c_gint_ffi_load_gmcp
    end function

    function c_gint_ffi_sys_create(h, natm, atm_z, atm_xyz, bname) &
        bind(c, name="gint_ffi_sys_create")
      import :: c_ptr, c_char, c_int, c_double
      type(c_ptr), value :: h
      integer(c_int), value :: natm
      integer(c_int), intent(in) :: atm_z(*)
      real(c_double), intent(in) :: atm_xyz(*)
      character(kind=c_char), intent(in) :: bname(*)
      type(c_ptr) :: c_gint_ffi_sys_create
    end function

    subroutine c_gint_ffi_sys_destroy(sys) bind(c, name="gint_ffi_sys_destroy")
      import :: c_ptr
      type(c_ptr), value :: sys
    end subroutine

    function c_gint_ffi_sys_natm(sys) bind(c, name="gint_ffi_sys_natm")
      import :: c_ptr, c_int
      type(c_ptr), value :: sys
      integer(c_int) :: c_gint_ffi_sys_natm
    end function

    function c_gint_ffi_sys_nshell(sys) bind(c, name="gint_ffi_sys_nshell")
      import :: c_ptr, c_int
      type(c_ptr), value :: sys
      integer(c_int) :: c_gint_ffi_sys_nshell
    end function

    function c_gint_ffi_sys_nao(sys, sph) bind(c, name="gint_ffi_sys_nao")
      import :: c_ptr, c_int
      type(c_ptr), value :: sys
      integer(c_int), value :: sph
      integer(c_int) :: c_gint_ffi_sys_nao
    end function

    function c_gint_ffi_sys_nelec(sys) bind(c, name="gint_ffi_sys_nelec")
      import :: c_ptr, c_int
      type(c_ptr), value :: sys
      integer(c_int) :: c_gint_ffi_sys_nelec
    end function

    function c_gint_ffi_sys_enuc(sys) bind(c, name="gint_ffi_sys_enuc")
      import :: c_ptr, c_double
      type(c_ptr), value :: sys
      real(c_double) :: c_gint_ffi_sys_enuc
    end function

    function c_gint_ffi_sys_has_mcp(sys) bind(c, name="gint_ffi_sys_has_mcp")
      import :: c_ptr, c_int
      type(c_ptr), value :: sys
      integer(c_int) :: c_gint_ffi_sys_has_mcp
    end function

    function c_gint_ffi_sys_use_sph(sys) bind(c, name="gint_ffi_sys_use_sph")
      import :: c_ptr, c_int
      type(c_ptr), value :: sys
      integer(c_int) :: c_gint_ffi_sys_use_sph
    end function

    function c_gint_ffi_builder_new(h) bind(c, name="gint_ffi_builder_new")
      import :: c_ptr
      type(c_ptr), value :: h
      type(c_ptr) :: c_gint_ffi_builder_new
    end function

    function c_gint_ffi_builder_add_atom(b, z, x, y, zc, bname, mname) &
        bind(c, name="gint_ffi_builder_add_atom")
      import :: c_ptr, c_char, c_int, c_double
      type(c_ptr), value :: b
      integer(c_int), value :: z
      real(c_double), value :: x, y, zc
      character(kind=c_char), intent(in) :: bname(*), mname(*)
      integer(c_int) :: c_gint_ffi_builder_add_atom
    end function

    function c_gint_ffi_builder_add_shell(b, iatm, l, nprim, ex, co, is_raw) &
        bind(c, name="gint_ffi_builder_add_shell")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: b
      integer(c_int), value :: iatm, l, nprim, is_raw
      real(c_double), intent(in) :: ex(*), co(*)
      integer(c_int) :: c_gint_ffi_builder_add_shell
    end function

    function c_gint_ffi_builder_set_mcp_local(b, iatm, zeff, nloc, npow, co, alp) &
        bind(c, name="gint_ffi_builder_set_mcp_local")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: b
      integer(c_int), value :: iatm, nloc
      real(c_double), value :: zeff
      integer(c_int), intent(in) :: npow(*)
      real(c_double), intent(in) :: co(*), alp(*)
      integer(c_int) :: c_gint_ffi_builder_set_mcp_local
    end function

    function c_gint_ffi_builder_add_mcp_core(b, iatm, l, bsh, nprim, ex, co) &
        bind(c, name="gint_ffi_builder_add_mcp_core")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: b
      integer(c_int), value :: iatm, l, nprim
      real(c_double), value :: bsh
      real(c_double), intent(in) :: ex(*), co(*)
      integer(c_int) :: c_gint_ffi_builder_add_mcp_core
    end function

    function c_gint_ffi_builder_finish(b) bind(c, name="gint_ffi_builder_finish")
      import :: c_ptr
      type(c_ptr), value :: b
      type(c_ptr) :: c_gint_ffi_builder_finish
    end function

    function c_gint_ffi_1e_ovl(h, sys, sph, S) bind(c, name="gint_ffi_1e_ovl")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sys
      integer(c_int), value :: sph
      real(c_double), intent(out) :: S(*)
      integer(c_int) :: c_gint_ffi_1e_ovl
    end function

    function c_gint_ffi_1e_kin(h, sys, sph, T) bind(c, name="gint_ffi_1e_kin")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sys
      integer(c_int), value :: sph
      real(c_double), intent(out) :: T(*)
      integer(c_int) :: c_gint_ffi_1e_kin
    end function

    function c_gint_ffi_1e_nuc(h, sys, sph, V) bind(c, name="gint_ffi_1e_nuc")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sys
      integer(c_int), value :: sph
      real(c_double), intent(out) :: V(*)
      integer(c_int) :: c_gint_ffi_1e_nuc
    end function

    function c_gint_ffi_1e_hcore(h, sys, sph, Hc) bind(c, name="gint_ffi_1e_hcore")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sys
      integer(c_int), value :: sph
      real(c_double), intent(out) :: Hc(*)
      integer(c_int) :: c_gint_ffi_1e_hcore
    end function

    function c_gint_ffi_1e_dipole(h, sys, sph, orig, D) bind(c, name="gint_ffi_1e_dipole")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sys
      integer(c_int), value :: sph
      real(c_double), intent(in) :: orig(3)
      real(c_double), intent(out) :: D(*)
      integer(c_int) :: c_gint_ffi_1e_dipole
    end function

    function c_gint_ffi_2e_full(h, sys, sph, eri) bind(c, name="gint_ffi_2e_full")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sys
      integer(c_int), value :: sph
      real(c_double), intent(out) :: eri(*)
      integer(c_int) :: c_gint_ffi_2e_full
    end function

    function c_gint_ffi_2e_shell(h, sys, P, Q, R, S, sph, buf) bind(c, name="gint_ffi_2e_shell")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sys
      integer(c_int), value :: P, Q, R, S, sph
      real(c_double), intent(out) :: buf(*)
      integer(c_int) :: c_gint_ffi_2e_shell
    end function

    function c_gint_ffi_jk(h, sys, sph, D, J, K) bind(c, name="gint_ffi_jk")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sys
      integer(c_int), value :: sph
      real(c_double), intent(in)  :: D(*)
      real(c_double), intent(out) :: J(*), K(*)
      integer(c_int) :: c_gint_ffi_jk
    end function

    function c_gint_ffi_jengine(h, sys, sph, thresh, D, J) bind(c, name="gint_ffi_jengine")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sys
      integer(c_int), value :: sph
      real(c_double), value :: thresh
      real(c_double), intent(in)  :: D(*)
      real(c_double), intent(out) :: J(*)
      integer(c_int) :: c_gint_ffi_jengine
    end function

    function c_gint_ffi_sym_create(h, sys, gname) bind(c, name="gint_ffi_sym_create")
      import :: c_ptr, c_char
      type(c_ptr), value :: h, sys
      character(kind=c_char), intent(in) :: gname(*)
      type(c_ptr) :: c_gint_ffi_sym_create
    end function

    subroutine c_gint_ffi_sym_destroy(sym) bind(c, name="gint_ffi_sym_destroy")
      import :: c_ptr
      type(c_ptr), value :: sym
    end subroutine

    function c_gint_ffi_sym_nao(sym) bind(c, name="gint_ffi_sym_nao")
      import :: c_ptr, c_int
      type(c_ptr), value :: sym
      integer(c_int) :: c_gint_ffi_sym_nao
    end function

    function c_gint_ffi_sym_nsh(sym) bind(c, name="gint_ffi_sym_nsh")
      import :: c_ptr, c_int
      type(c_ptr), value :: sym
      integer(c_int) :: c_gint_ffi_sym_nsh
    end function

    function c_gint_ffi_sym_nirr(sym) bind(c, name="gint_ffi_sym_nirr")
      import :: c_ptr, c_int
      type(c_ptr), value :: sym
      integer(c_int) :: c_gint_ffi_sym_nirr
    end function

    function c_gint_ffi_sym_diagnostics(sym, c_err, i_err, o_err) &
        bind(c, name="gint_ffi_sym_diagnostics")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: sym
      real(c_double), intent(out) :: c_err, i_err, o_err
      integer(c_int) :: c_gint_ffi_sym_diagnostics
    end function

    function c_gint_ffi_sym_1e_reduce(h, sym, use_skel, S_red, H_red, res_h) &
        bind(c, name="gint_ffi_sym_1e_reduce")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sym
      integer(c_int), value :: use_skel
      real(c_double), intent(out) :: S_red(*), H_red(*), res_h
      integer(c_int) :: c_gint_ffi_sym_1e_reduce
    end function

    function c_gint_ffi_sym_2e_build(h, sym, mode, nq_w, nq_eval) &
        bind(c, name="gint_ffi_sym_2e_build")
      import :: c_ptr, c_int, c_long
      type(c_ptr), value :: h, sym
      integer(c_int), value :: mode
      integer(c_long), intent(out) :: nq_w, nq_eval
      type(c_ptr) :: c_gint_ffi_sym_2e_build
    end function

    subroutine c_gint_ffi_x2e_destroy(x) bind(c, name="gint_ffi_x2e_destroy")
      import :: c_ptr
      type(c_ptr), value :: x
    end subroutine

    function c_gint_ffi_x2e_get(x, a, b, c, d, kappa) bind(c, name="gint_ffi_x2e_get")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: x
      integer(c_int), value :: a, b, c, d, kappa
      real(c_double) :: c_gint_ffi_x2e_get
    end function

    function c_gint_ffi_x2e_count(x) bind(c, name="gint_ffi_x2e_count")
      import :: c_ptr, c_long
      type(c_ptr), value :: x
      integer(c_long) :: c_gint_ffi_x2e_count
    end function

    function c_gint_ffi_x2e_trace_diag(x) bind(c, name="gint_ffi_x2e_trace_diag")
      import :: c_ptr, c_double
      type(c_ptr), value :: x
      real(c_double) :: c_gint_ffi_x2e_trace_diag
    end function

    function c_gint_ffi_sym_jk(h, sym, D_ao, use_skel, J_ao, K_ao) &
        bind(c, name="gint_ffi_sym_jk")
      import :: c_ptr, c_int, c_double
      type(c_ptr), value :: h, sym
      real(c_double), intent(in) :: D_ao(*)
      integer(c_int), value :: use_skel
      real(c_double), intent(out) :: J_ao(*), K_ao(*)
      integer(c_int) :: c_gint_ffi_sym_jk
    end function
  end interface

contains

  function gint_open(tables_dir, max_l) result(h)
    character(len=*), intent(in) :: tables_dir
    integer, intent(in), optional :: max_l
    type(gint_handle) :: h
    integer(c_int) :: ml
    ml = 6
    if (present(max_l)) ml = int(max_l, c_int)
    h%ptr = c_gint_ffi_open(trim(tables_dir) // c_null_char, ml)
  end function

  subroutine gint_close(h)
    type(gint_handle), intent(inout) :: h
    if (c_associated(h%ptr)) then
      call c_gint_ffi_close(h%ptr)
      h%ptr = c_null_ptr
    end if
  end subroutine

  function gint_load_gbas(h, path) result(rc)
    type(gint_handle), intent(in) :: h
    character(len=*), intent(in) :: path
    integer :: rc
    rc = int(c_gint_ffi_load_gbas(h%ptr, trim(path) // c_null_char))
  end function

  function gint_load_gmcp(h, path) result(rc)
    type(gint_handle), intent(in) :: h
    character(len=*), intent(in) :: path
    integer :: rc
    rc = int(c_gint_ffi_load_gmcp(h%ptr, trim(path) // c_null_char))
  end function

  function gint_sys_create(h, atm_z, atm_xyz, basis_name) result(sys)
    type(gint_handle), intent(in) :: h
    integer, intent(in) :: atm_z(:)
    real(c_double), intent(in) :: atm_xyz(3, *)
    character(len=*), intent(in) :: basis_name
    type(gint_system) :: sys
    integer(c_int), allocatable :: cz(:)
    integer :: natm
    natm = size(atm_z)
    allocate(cz(natm))
    cz = int(atm_z, c_int)
    sys%ptr = c_gint_ffi_sys_create(h%ptr, int(natm, c_int), cz, atm_xyz, &
                                    trim(basis_name) // c_null_char)
    deallocate(cz)
  end function

  subroutine gint_sys_destroy(sys)
    type(gint_system), intent(inout) :: sys
    if (c_associated(sys%ptr)) then
      call c_gint_ffi_sys_destroy(sys%ptr)
      sys%ptr = c_null_ptr
    end if
  end subroutine

  function gint_sys_natm(sys) result(n)
    type(gint_system), intent(in) :: sys
    integer :: n
    n = int(c_gint_ffi_sys_natm(sys%ptr))
  end function

  function gint_sys_nshell(sys) result(n)
    type(gint_system), intent(in) :: sys
    integer :: n
    n = int(c_gint_ffi_sys_nshell(sys%ptr))
  end function

  function gint_sys_nao(sys, sph) result(n)
    type(gint_system), intent(in) :: sys
    logical, intent(in), optional :: sph
    integer :: n
    integer(c_int) :: isph
    isph = 1_c_int
    if (present(sph)) then
      if (.not. sph) isph = 0_c_int
    end if
    n = int(c_gint_ffi_sys_nao(sys%ptr, isph))
  end function

  function gint_sys_nelec(sys) result(n)
    type(gint_system), intent(in) :: sys
    integer :: n
    n = int(c_gint_ffi_sys_nelec(sys%ptr))
  end function

  function gint_sys_enuc(sys) result(e)
    type(gint_system), intent(in) :: sys
    real(c_double) :: e
    e = c_gint_ffi_sys_enuc(sys%ptr)
  end function

  function gint_sys_has_mcp(sys) result(yes)
    type(gint_system), intent(in) :: sys
    logical :: yes
    yes = (c_gint_ffi_sys_has_mcp(sys%ptr) /= 0_c_int)
  end function

  function gint_sys_use_sph(sys) result(yes)
    type(gint_system), intent(in) :: sys
    logical :: yes
    yes = (c_gint_ffi_sys_use_sph(sys%ptr) /= 0_c_int)
  end function

  function gint_builder_new(h) result(b)
    type(gint_handle), intent(in) :: h
    type(gint_builder) :: b
    b%ptr = c_gint_ffi_builder_new(h%ptr)
  end function

  function gint_builder_add_atom(b, z, x, y, zc, basis_name, mcp_name) result(iatm)
    type(gint_builder), intent(in) :: b
    integer, intent(in) :: z
    real(c_double), intent(in) :: x, y, zc
    character(len=*), intent(in), optional :: basis_name, mcp_name
    integer :: iatm
    character(len=:), allocatable :: bn, mn
    if (present(basis_name)) then
      bn = trim(basis_name) // c_null_char
    else
      bn = c_null_char
    end if
    if (present(mcp_name)) then
      mn = trim(mcp_name) // c_null_char
    else
      mn = c_null_char
    end if
    ! Returns 1-based Fortran atom index
    iatm = int(c_gint_ffi_builder_add_atom(b%ptr, int(z, c_int), x, y, zc, bn, mn)) + 1
  end function

  function gint_builder_add_shell(b, iatm, l, ex, co, is_raw) result(rc)
    type(gint_builder), intent(in) :: b
    integer, intent(in) :: iatm, l
    real(c_double), intent(in) :: ex(:), co(:)
    logical, intent(in), optional :: is_raw
    integer :: rc
    integer(c_int) :: raw_i
    raw_i = 1_c_int
    if (present(is_raw)) then
      if (.not. is_raw) raw_i = 0_c_int
    end if
    rc = int(c_gint_ffi_builder_add_shell(b%ptr, int(iatm - 1, c_int), int(l, c_int), &
                                          int(size(ex), c_int), ex, co, raw_i))
  end function

  function gint_builder_set_mcp_local(b, iatm, zeff, npow, co, alp) result(rc)
    type(gint_builder), intent(in) :: b
    integer, intent(in) :: iatm, npow(:)
    real(c_double), intent(in) :: zeff, co(:), alp(:)
    integer :: rc
    integer(c_int), allocatable :: cnp(:)
    allocate(cnp(size(npow)))
    cnp = int(npow, c_int)
    rc = int(c_gint_ffi_builder_set_mcp_local(b%ptr, int(iatm - 1, c_int), zeff, &
                                              int(size(npow), c_int), cnp, co, alp))
    deallocate(cnp)
  end function

  function gint_builder_add_mcp_core(b, iatm, l, bsh, ex, co) result(rc)
    type(gint_builder), intent(in) :: b
    integer, intent(in) :: iatm, l
    real(c_double), intent(in) :: bsh, ex(:), co(:)
    integer :: rc
    rc = int(c_gint_ffi_builder_add_mcp_core(b%ptr, int(iatm - 1, c_int), int(l, c_int), &
                                             bsh, int(size(ex), c_int), ex, co))
  end function

  function gint_builder_finish(b) result(sys)
    type(gint_builder), intent(inout) :: b
    type(gint_system) :: sys
    sys%ptr = c_gint_ffi_builder_finish(b%ptr)
    b%ptr = c_null_ptr
  end function

  subroutine gint_1e_ovl(h, sys, S, sph)
    type(gint_handle), intent(in) :: h
    type(gint_system), intent(in) :: sys
    real(c_double), intent(out) :: S(:,:)
    logical, intent(in), optional :: sph
    integer(c_int) :: rc, isph
    isph = 1_c_int
    if (present(sph)) then; if (.not. sph) isph = 0_c_int; end if
    rc = c_gint_ffi_1e_ovl(h%ptr, sys%ptr, isph, S)
  end subroutine

  subroutine gint_1e_kin(h, sys, T, sph)
    type(gint_handle), intent(in) :: h
    type(gint_system), intent(in) :: sys
    real(c_double), intent(out) :: T(:,:)
    logical, intent(in), optional :: sph
    integer(c_int) :: rc, isph
    isph = 1_c_int
    if (present(sph)) then; if (.not. sph) isph = 0_c_int; end if
    rc = c_gint_ffi_1e_kin(h%ptr, sys%ptr, isph, T)
  end subroutine

  subroutine gint_1e_nuc(h, sys, V, sph)
    type(gint_handle), intent(in) :: h
    type(gint_system), intent(in) :: sys
    real(c_double), intent(out) :: V(:,:)
    logical, intent(in), optional :: sph
    integer(c_int) :: rc, isph
    isph = 1_c_int
    if (present(sph)) then; if (.not. sph) isph = 0_c_int; end if
    rc = c_gint_ffi_1e_nuc(h%ptr, sys%ptr, isph, V)
  end subroutine

  subroutine gint_1e_hcore(h, sys, Hc, sph)
    type(gint_handle), intent(in) :: h
    type(gint_system), intent(in) :: sys
    real(c_double), intent(out) :: Hc(:,:)
    logical, intent(in), optional :: sph
    integer(c_int) :: rc, isph
    isph = 1_c_int
    if (present(sph)) then; if (.not. sph) isph = 0_c_int; end if
    rc = c_gint_ffi_1e_hcore(h%ptr, sys%ptr, isph, Hc)
  end subroutine

  subroutine gint_1e_dipole(h, sys, orig, D, sph)
    type(gint_handle), intent(in) :: h
    type(gint_system), intent(in) :: sys
    real(c_double), intent(in) :: orig(3)
    real(c_double), intent(out) :: D(:,:,:)
    logical, intent(in), optional :: sph
    integer(c_int) :: rc, isph
    isph = 1_c_int
    if (present(sph)) then; if (.not. sph) isph = 0_c_int; end if
    rc = c_gint_ffi_1e_dipole(h%ptr, sys%ptr, isph, orig, D)
  end subroutine

  subroutine gint_2e_full(h, sys, eri, sph)
    type(gint_handle), intent(in) :: h
    type(gint_system), intent(in) :: sys
    real(c_double), intent(out) :: eri(:,:,:,:)
    logical, intent(in), optional :: sph
    integer(c_int) :: rc, isph
    isph = 1_c_int
    if (present(sph)) then; if (.not. sph) isph = 0_c_int; end if
    rc = c_gint_ffi_2e_full(h%ptr, sys%ptr, isph, eri)
  end subroutine

  function gint_2e_shell(h, sys, P, Q, R, S, buf, sph) result(nval)
    type(gint_handle), intent(in) :: h
    type(gint_system), intent(in) :: sys
    integer, intent(in) :: P, Q, R, S  ! 1-based Fortran shell indices
    real(c_double), intent(out) :: buf(*)
    logical, intent(in), optional :: sph
    integer :: nval
    integer(c_int) :: isph
    isph = 1_c_int
    if (present(sph)) then; if (.not. sph) isph = 0_c_int; end if
    nval = int(c_gint_ffi_2e_shell(h%ptr, sys%ptr, &
        int(P-1, c_int), int(Q-1, c_int), int(R-1, c_int), int(S-1, c_int), isph, buf))
  end function

  subroutine gint_jk(h, sys, D, J, K, sph)
    type(gint_handle), intent(in) :: h
    type(gint_system), intent(in) :: sys
    real(c_double), intent(in) :: D(:,:)
    real(c_double), intent(out) :: J(:,:), K(:,:)
    logical, intent(in), optional :: sph
    integer(c_int) :: rc, isph
    isph = 1_c_int
    if (present(sph)) then; if (.not. sph) isph = 0_c_int; end if
    rc = c_gint_ffi_jk(h%ptr, sys%ptr, isph, D, J, K)
  end subroutine

  subroutine gint_jengine(h, sys, D, J, sph, thresh)
    type(gint_handle), intent(in) :: h
    type(gint_system), intent(in) :: sys
    real(c_double), intent(in)  :: D(:,:)
    real(c_double), intent(out) :: J(:,:)
    logical, intent(in), optional :: sph
    real(c_double), intent(in), optional :: thresh
    integer(c_int) :: rc, isph
    real(c_double) :: thr
    isph = 1_c_int
    if (present(sph)) then; if (.not. sph) isph = 0_c_int; end if
    thr = 0.0_c_double
    if (present(thresh)) thr = thresh
    rc = c_gint_ffi_jengine(h%ptr, sys%ptr, isph, thr, D, J)
  end subroutine

  function gint_sym_create(h, sys, group_name) result(sym)
    type(gint_handle), intent(in) :: h
    type(gint_system), intent(in) :: sys
    character(len=*), intent(in) :: group_name
    type(gint_sym) :: sym
    sym%ptr = c_gint_ffi_sym_create(h%ptr, sys%ptr, trim(group_name) // c_null_char)
  end function

  subroutine gint_sym_destroy(sym)
    type(gint_sym), intent(inout) :: sym
    if (c_associated(sym%ptr)) then
      call c_gint_ffi_sym_destroy(sym%ptr)
      sym%ptr = c_null_ptr
    end if
  end subroutine

  function gint_sym_nao(sym) result(n)
    type(gint_sym), intent(in) :: sym
    integer :: n
    n = int(c_gint_ffi_sym_nao(sym%ptr))
  end function

  function gint_sym_nsh(sym) result(n)
    type(gint_sym), intent(in) :: sym
    integer :: n
    n = int(c_gint_ffi_sym_nsh(sym%ptr))
  end function

  function gint_sym_nirr(sym) result(n)
    type(gint_sym), intent(in) :: sym
    integer :: n
    n = int(c_gint_ffi_sym_nirr(sym%ptr))
  end function

  subroutine gint_sym_diagnostics(sym, comm_err, inter_err, ortho_err)
    type(gint_sym), intent(in) :: sym
    real(c_double), intent(out) :: comm_err, inter_err, ortho_err
    integer(c_int) :: rc
    rc = c_gint_ffi_sym_diagnostics(sym%ptr, comm_err, inter_err, ortho_err)
  end subroutine

  subroutine gint_sym_1e_reduce(h, sym, S_red, H_red, res_h, use_skeleton)
    type(gint_handle), intent(in) :: h
    type(gint_sym), intent(in) :: sym
    real(c_double), intent(out) :: S_red(:,:), H_red(:,:), res_h
    logical, intent(in), optional :: use_skeleton
    integer(c_int) :: rc, sk
    sk = 1_c_int
    if (present(use_skeleton)) then; if (.not. use_skeleton) sk = 0_c_int; end if
    rc = c_gint_ffi_sym_1e_reduce(h%ptr, sym%ptr, sk, S_red, H_red, res_h)
  end subroutine

  function gint_sym_2e_build(h, sym, mode, nq_w, nq_eval) result(x)
    type(gint_handle), intent(in) :: h
    type(gint_sym), intent(in) :: sym
    integer, intent(in), optional :: mode
    integer(c_long), intent(out), optional :: nq_w, nq_eval
    type(gint_x2e) :: x
    integer(c_int) :: m
    integer(c_long) :: w, ev
    m = 0_c_int
    if (present(mode)) m = int(mode, c_int)
    x%ptr = c_gint_ffi_sym_2e_build(h%ptr, sym%ptr, m, w, ev)
    if (present(nq_w))    nq_w    = w
    if (present(nq_eval)) nq_eval = ev
  end function

  subroutine gint_x2e_destroy(x)
    type(gint_x2e), intent(inout) :: x
    if (c_associated(x%ptr)) then
      call c_gint_ffi_x2e_destroy(x%ptr)
      x%ptr = c_null_ptr
    end if
  end subroutine

  function gint_x2e_count(x) result(n)
    type(gint_x2e), intent(in) :: x
    integer(c_long) :: n
    n = c_gint_ffi_x2e_count(x%ptr)
  end function

  function gint_x2e_trace_diag(x) result(t)
    type(gint_x2e), intent(in) :: x
    real(c_double) :: t
    t = c_gint_ffi_x2e_trace_diag(x%ptr)
  end function

  function gint_x2e_get(x, a, b, c, d, kappa) result(v)
    type(gint_x2e), intent(in) :: x
    integer, intent(in) :: a, b, c, d, kappa  ! 0-based shell/irrep indices
    real(c_double) :: v
    v = c_gint_ffi_x2e_get(x%ptr, int(a,c_int), int(b,c_int), int(c,c_int), &
                           int(d,c_int), int(kappa,c_int))
  end function

  subroutine gint_sym_jk(h, sym, D_ao, J_ao, K_ao, use_skeleton)
    type(gint_handle), intent(in) :: h
    type(gint_sym), intent(in) :: sym
    real(c_double), intent(in) :: D_ao(:,:)
    real(c_double), intent(out) :: J_ao(:,:), K_ao(:,:)
    logical, intent(in), optional :: use_skeleton
    integer(c_int) :: rc, sk
    sk = 1_c_int
    if (present(use_skeleton)) then; if (.not. use_skeleton) sk = 0_c_int; end if
    rc = c_gint_ffi_sym_jk(h%ptr, sym%ptr, D_ao, sk, J_ao, K_ao)
  end subroutine

end module gint_c
