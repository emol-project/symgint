# frozen_string_literal: true
# ============================================================================
# gint.rb  --  Ruby Fiddle FFI binding for SymGINT (libsymgint.so, stdlib only)
# ============================================================================
# Quick start:
#   require_relative "bindings/ruby/gint"
#   Gint.open(tables_dir: "tables") do |g|
#     sys = g.system(["O", "H", "H"], [[0,0,0], [0,1.4304,1.1072], [0,-1.4304,1.1072]], "MCP-DZP")
#     s_mat = sys.ovl     # 2D Array [nao][nao]
#     h_mat = sys.hcore   # 2D Array [nao][nao]
#     j, k  = sys.jk(d_mat)
#     sym   = sys.symmetry("C2v")
#   end
# ============================================================================

require "fiddle"
require "fiddle/import"

module Gint
  class Error < StandardError; end

  module Lib
    extend Fiddle::Importer

    def self.load_library!(lib_path = nil)
      return if @loaded
      path = lib_path || ENV["LIBSYMGINT_PATH"] || ENV["LIBGINT_C_PATH"]
      unless path && File.file?(path)
        here = File.expand_path(__dir__)
        [
          File.expand_path("../../libsymgint.so", here),
          File.expand_path("libsymgint.so", here),
          "libsymgint.so",
          File.expand_path("../../libgint_c.so", here)
        ].each do |cand|
          if File.file?(cand)
            path = cand
            break
          end
        end
        path ||= "libsymgint.so"
      end
      dlload path
      extern "void* gint_ffi_open(const char*, int)"
      extern "void  gint_ffi_close(void*)"
      extern "const char* gint_ffi_last_error(void*)"
      extern "int   gint_ffi_load_gbas(void*, const char*)"
      extern "int   gint_ffi_load_gmcp(void*, const char*)"
      extern "void* gint_ffi_sys_create(void*, int, const int*, const double*, const char*)"
      extern "void* gint_ffi_sys_create_sym(void*, int, const char**, const double*, const char*)"
      extern "void* gint_ffi_builder_new(void*)"
      extern "void  gint_ffi_builder_free(void*)"
      extern "int   gint_ffi_builder_add_atom(void*, int, double, double, double, const char*, const char*)"
      extern "int   gint_ffi_builder_add_shell(void*, int, int, int, const double*, const double*, int)"
      extern "int   gint_ffi_builder_set_mcp_local(void*, int, double, int, const int*, const double*, const double*)"
      extern "int   gint_ffi_builder_add_mcp_core(void*, int, int, double, int, const double*, const double*)"
      extern "void* gint_ffi_builder_finish(void*)"
      extern "void  gint_ffi_sys_destroy(void*)"
      extern "int   gint_ffi_sys_natm(void*)"
      extern "int   gint_ffi_sys_nshell(void*)"
      extern "int   gint_ffi_sys_nao(void*, int)"
      extern "int   gint_ffi_sys_nelec(void*)"
      extern "double gint_ffi_sys_enuc(void*)"
      extern "int   gint_ffi_sys_has_mcp(void*)"
      extern "int   gint_ffi_sys_use_sph(void*)"
      extern "int   gint_ffi_sys_shell_info(void*, int, int*, int*, int*)"
      extern "int   gint_ffi_1e_ovl(void*, void*, int, double*)"
      extern "int   gint_ffi_1e_kin(void*, void*, int, double*)"
      extern "int   gint_ffi_1e_nuc(void*, void*, int, double*)"
      extern "int   gint_ffi_1e_hcore(void*, void*, int, double*)"
      extern "int   gint_ffi_1e_dipole(void*, void*, int, const double*, double*)"
      extern "int   gint_ffi_2e_full(void*, void*, int, double*)"
      extern "int   gint_ffi_2e_shell(void*, void*, int, int, int, int, int, double*)"
      extern "int   gint_ffi_jk(void*, void*, int, const double*, double*, double*)"
      extern "int   gint_ffi_jengine(void*, void*, int, double, const double*, double*)"
      extern "void* gint_ffi_sym_create(void*, void*, const char*)"
      extern "void  gint_ffi_sym_destroy(void*)"
      extern "int   gint_ffi_sym_nao(void*)"
      extern "int   gint_ffi_sym_nsh(void*)"
      extern "int   gint_ffi_sym_nirr(void*)"
      extern "int   gint_ffi_sym_sh_info(void*, int, int*, int*, int*)"
      extern "int   gint_ffi_sym_find_irrep(void*, const char*)"
      extern "int   gint_ffi_sym_F(void*, double*)"
      extern "int   gint_ffi_sym_diagnostics(void*, double*, double*, double*)"
      extern "int   gint_ffi_sym_1e_reduce(void*, void*, int, double*, double*, double*)"
      extern "void* gint_ffi_sym_2e_build(void*, void*, int, long*, long*)"
      extern "void  gint_ffi_x2e_destroy(void*)"
      extern "double gint_ffi_x2e_get(void*, int, int, int, int, int)"
      extern "long  gint_ffi_x2e_count(void*)"
      extern "double gint_ffi_x2e_trace_diag(void*)"
      extern "int   gint_ffi_sym_jk(void*, void*, const double*, int, double*, double*)"
      @loaded = true
    end
  end

  def self.open(tables_dir: nil, max_l: 6, lib_path: nil)
    sess = Session.new(tables_dir: tables_dir, max_l: max_l, lib_path: lib_path)
    return sess unless block_given?
    begin
      yield sess
    ensure
      sess.close
    end
  end

  def self.unpack_mat(buf, n)
    flat = buf.unpack("d*")
    Array.new(n) { |i| flat[i * n, n] }
  end

  class SymX2e
    attr_reader :n_quartets_w, :n_quartets_eval

    def initialize(ptr, nq_w, nq_eval)
      @ptr = ptr
      @n_quartets_w = nq_w
      @n_quartets_eval = nq_eval
    end

    def close
      return unless @ptr && !@ptr.null?
      Lib.gint_ffi_x2e_destroy(@ptr)
      @ptr = nil
    end

    def count
      Lib.gint_ffi_x2e_count(@ptr)
    end

    def trace_diag
      Lib.gint_ffi_x2e_trace_diag(@ptr)
    end

    def get(a, b, c, d, kappa)
      Lib.gint_ffi_x2e_get(@ptr, a, b, c, d, kappa)
    end
  end

  class SymSpace
    def initialize(sess, sys, ptr)
      @sess = sess
      @sys  = sys
      @ptr  = ptr
    end

    def close
      return unless @ptr && !@ptr.null?
      Lib.gint_ffi_sym_destroy(@ptr)
      @ptr = nil
    end

    def nao;  Lib.gint_ffi_sym_nao(@ptr);  end
    def nsh;  Lib.gint_ffi_sym_nsh(@ptr);  end
    def nirr; Lib.gint_ffi_sym_nirr(@ptr); end

    def find_irrep(label)
      Lib.gint_ffi_sym_find_irrep(@ptr, label.to_s)
    end

    def diagnostics
      c = ("\0" * 8)
      i = ("\0" * 8)
      o = ("\0" * 8)
      Lib.gint_ffi_sym_diagnostics(@ptr, c, i, o)
      {
        comm_err_S: c.unpack1("d"),
        inter_err:  i.unpack1("d"),
        ortho_err:  o.unpack1("d")
      }
    end

    def reduce_1e(use_skeleton: true)
      n = nsh
      s_buf = "\0" * (n * n * 8)
      h_buf = "\0" * (n * n * 8)
      res   = "\0" * 8
      rc = Lib.gint_ffi_sym_1e_reduce(@sess._ptr, @ptr, use_skeleton ? 1 : 0, s_buf, h_buf, res)
      raise Error, @sess.last_error if rc != 0
      [Gint.unpack_mat(s_buf, n), Gint.unpack_mat(h_buf, n), res.unpack1("d")]
    end

    def build_2e(mode: 0)
      nw = "\0" * Fiddle::SIZEOF_LONG
      ne = "\0" * Fiddle::SIZEOF_LONG
      p  = Lib.gint_ffi_sym_2e_build(@sess._ptr, @ptr, mode, nw, ne)
      raise Error, @sess.last_error if p.null?
      SymX2e.new(p, nw.unpack1("l!"), ne.unpack1("l!"))
    end

    def jk(d_mat, use_skeleton: true)
      n = nao
      d_buf = d_mat.flatten.pack("d*")
      j_buf = "\0" * (n * n * 8)
      k_buf = "\0" * (n * n * 8)
      rc = Lib.gint_ffi_sym_jk(@sess._ptr, @ptr, d_buf, use_skeleton ? 1 : 0, j_buf, k_buf)
      raise Error, @sess.last_error if rc != 0
      [Gint.unpack_mat(j_buf, n), Gint.unpack_mat(k_buf, n)]
    end

    def jengine(d_mat, sph: true, thresh: 1e-14)
      n = nao(sph: sph)
      d_buf = d_mat.flatten.pack("d*")
      j_buf = "\0" * (n * n * 8)
      rc = Lib.gint_ffi_jengine(@sess._ptr, @ptr, sph ? 1 : 0, thresh.to_f, d_buf, j_buf)
      raise Error, @sess.last_error if rc != 0
      Gint.unpack_mat(j_buf, n)
    end
  end

  class System
    def initialize(sess, ptr)
      @sess = sess
      @ptr  = ptr
    end

    def close
      return unless @ptr && !@ptr.null?
      Lib.gint_ffi_sys_destroy(@ptr)
      @ptr = nil
    end

    def natm;     Lib.gint_ffi_sys_natm(@ptr);           end
    def nshell;   Lib.gint_ffi_sys_nshell(@ptr);         end
    def nelec;    Lib.gint_ffi_sys_nelec(@ptr);          end
    def e_nuc;    Lib.gint_ffi_sys_enuc(@ptr);           end
    def has_mcp?; Lib.gint_ffi_sys_has_mcp(@ptr) != 0;   end
    def use_sph?; Lib.gint_ffi_sys_use_sph(@ptr) != 0;   end
    def nao(sph: true); Lib.gint_ffi_sys_nao(@ptr, sph ? 1 : 0); end

    def ovl(sph: true);   mat1e(:gint_ffi_1e_ovl, sph);   end
    def kin(sph: true);   mat1e(:gint_ffi_1e_kin, sph);   end
    def nuc(sph: true);   mat1e(:gint_ffi_1e_nuc, sph);   end
    def hcore(sph: true); mat1e(:gint_ffi_1e_hcore, sph); end

    def eri_full(sph: true)
      n = nao(sph: sph)
      buf = "\0" * (n**4 * 8)
      rc = Lib.gint_ffi_2e_full(@sess._ptr, @ptr, sph ? 1 : 0, buf)
      raise Error, @sess.last_error if rc != 0
      buf.unpack("d*")
    end

    def jk(d_mat, sph: true)
      n = nao(sph: sph)
      d_buf = d_mat.flatten.pack("d*")
      j_buf = "\0" * (n * n * 8)
      k_buf = "\0" * (n * n * 8)
      rc = Lib.gint_ffi_jk(@sess._ptr, @ptr, sph ? 1 : 0, d_buf, j_buf, k_buf)
      raise Error, @sess.last_error if rc != 0
      [Gint.unpack_mat(j_buf, n), Gint.unpack_mat(k_buf, n)]
    end

    def jengine(d_mat, sph: true, thresh: 1e-14)
      n = nao(sph: sph)
      d_buf = d_mat.flatten.pack("d*")
      j_buf = "\0" * (n * n * 8)
      rc = Lib.gint_ffi_jengine(@sess._ptr, @ptr, sph ? 1 : 0, thresh.to_f, d_buf, j_buf)
      raise Error, @sess.last_error if rc != 0
      Gint.unpack_mat(j_buf, n)
    end

    def symmetry(group_name)
      p = Lib.gint_ffi_sym_create(@sess._ptr, @ptr, group_name.to_s)
      raise Error, @sess.last_error if p.null?
      SymSpace.new(@sess, self, p)
    end

    private

    def mat1e(sym, sph)
      n = nao(sph: sph)
      buf = "\0" * (n * n * 8)
      rc = Lib.public_send(sym, @sess._ptr, @ptr, sph ? 1 : 0, buf)
      raise Error, @sess.last_error if rc != 0
      Gint.unpack_mat(buf, n)
    end
  end

  class Builder
    def initialize(sess)
      @sess = sess
      @ptr  = Lib.gint_ffi_builder_new(sess._ptr)
    end

    def add_atom(z, xyz, basis: nil, mcp: nil)
      idx = Lib.gint_ffi_builder_add_atom(
        @ptr, z.to_i, xyz[0].to_f, xyz[1].to_f, xyz[2].to_f,
        basis ? basis.to_s : Fiddle::NULL,
        mcp   ? mcp.to_s   : Fiddle::NULL
      )
      raise Error, "add_atom failed" if idx < 0
      idx
    end

    def add_shell(atm_idx, l, exp, coef, is_raw: true)
      rc = Lib.gint_ffi_builder_add_shell(
        @ptr, atm_idx, l, exp.length, exp.pack("d*"), coef.pack("d*"), is_raw ? 1 : 0
      )
      raise Error, "add_shell failed" if rc != 0
    end

    def set_mcp_local(atm_idx, z_eff, n_power, coeff, alpha)
      rc = Lib.gint_ffi_builder_set_mcp_local(
        @ptr, atm_idx, z_eff.to_f, n_power.length,
        n_power.pack("i*"), coeff.pack("d*"), alpha.pack("d*")
      )
      raise Error, "set_mcp_local failed" if rc != 0
    end

    def add_mcp_core(atm_idx, l, b_shift, exp, coef)
      rc = Lib.gint_ffi_builder_add_mcp_core(
        @ptr, atm_idx, l, b_shift.to_f, exp.length, exp.pack("d*"), coef.pack("d*")
      )
      raise Error, "add_mcp_core failed" if rc != 0
    end

    def build
      p = Lib.gint_ffi_builder_finish(@ptr)
      @ptr = nil
      raise Error, @sess.last_error if p.null?
      System.new(@sess, p)
    end
  end

  class Session
    attr_reader :_ptr

    def initialize(tables_dir: nil, max_l: 6, lib_path: nil)
      Lib.load_library!(lib_path)
      @_ptr = Lib.gint_ffi_open(tables_dir ? tables_dir.to_s : Fiddle::NULL, max_l)
      raise Error, "gint_ffi_open failed" if @_ptr.null?
    end

    def close
      return unless @_ptr && !@_ptr.null?
      Lib.gint_ffi_close(@_ptr)
      @_ptr = nil
    end

    def last_error
      p = Lib.gint_ffi_last_error(@_ptr)
      p.null? ? "" : p.to_s
    end

    def load_gbas(path)
      raise Error, last_error if Lib.gint_ffi_load_gbas(@_ptr, path.to_s) != 0
    end

    def load_gmcp(path)
      raise Error, last_error if Lib.gint_ffi_load_gmcp(@_ptr, path.to_s) != 0
    end

    def system(atoms, coords_bohr, basis_name)
      xyz_buf = coords_bohr.flatten.pack("d*")
      if atoms.all? { |a| a.is_a?(String) }
        c_strs = atoms.map { |s| Fiddle::Pointer[s.encode("UTF-8") + "\0"] }
        ptr_arr = c_strs.map(&:to_i).pack("Q*")
        p = Lib.gint_ffi_sys_create_sym(@_ptr, atoms.length, ptr_arr, xyz_buf, basis_name.to_s)
      else
        z_buf = atoms.map(&:to_i).pack("i*")
        p = Lib.gint_ffi_sys_create(@_ptr, atoms.length, z_buf, xyz_buf, basis_name.to_s)
      end
      raise Error, last_error if p.null?
      System.new(self, p)
    end

    def builder
      Builder.new(self)
    end
  end
end
