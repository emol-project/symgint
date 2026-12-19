#!/usr/bin/env ruby
# frozen_string_literal: true
# test_ruby.rb -- End-to-end verification of Ruby Fiddle FFI for libgint_c.

require_relative "../bindings/ruby/gint"

root = File.expand_path("..", __dir__)
tables = File.join(root, "tables")

puts "=== Ruby (Fiddle) FFI Test ==="
Gint.open(tables_dir: tables) do |g|
  # 1. One-line named H2O / STO-3G
  xyz = [[0.0, 0.0, 0.0], [0.0, 1.4304, 1.1072], [0.0, -1.4304, 1.1072]]
  h2o = g.system(["O", "H", "H"], xyz, "STO-3G")
  raise "nelec mismatch" unless h2o.nao == 7 && h2o.nelec == 10 && !h2o.has_mcp?

  s = h2o.ovl
  h = h2o.hcore
  n = h2o.nao
  raise "S diag mismatch" unless (0...n).all? { |i| (s[i][i] - 1.0).abs < 1e-12 }
  tr_h = (0...n).sum { |i| h[i][i] }
  puts format("  H2O / STO-3G nao=%d, nelec=%d, tr(Hcore)=%.10f", n, h2o.nelec, tr_h)

  # Direct J/K vs eri_full
  d_mat = Array.new(n) { |i| Array.new(n) { |j| i == j ? 1.0 : 0.0 } }
  j_mat, k_mat = h2o.jk(d_mat)
  j_eng = h2o.jengine(d_mat, thresh: 1e-16)
  eri = h2o.eri_full
  j00 = (0...n).sum { |r| eri[((0 * n + 0) * n + r) * n + r] }
  k00 = (0...n).sum { |r| eri[((0 * n + r) * n + 0) * n + r] }
  raise "J00 mismatch" unless (j_mat[0][0] - j00).abs < 1e-12
  raise "K00 mismatch" unless (k_mat[0][0] - k00).abs < 1e-12
  raise "J-engine mismatch" unless (j_eng[0][0] - j_mat[0][0]).abs < 1e-12

  # 2. C2v symmetry space & reduced 1e/2e
  sym = h2o.symmetry("C2v")
  diag = sym.diagnostics
  _sr, _hr, res_h = sym.reduce_1e(use_skeleton: true)
  x2e = sym.build_2e(mode: 0)
  puts format("  H2O C2v: nsh=%d, res_h=%.2e, x2e=%d, trace=%.8f",
              sym.nsh, res_h, x2e.count, x2e.trace_diag)
  raise "C2v residual too large" unless res_h < 1e-11 && diag[:comm_err_S] < 1e-11
  x2e.close
  sym.close
  h2o.close

  # 3. Explicit builder (H2 / STO-3G)
  b = g.builder
  e1 = [3.42525091, 0.62391373, 0.16885540]
  c1 = [0.15432897, 0.53532814, 0.44463454]
  a0 = b.add_atom(1, [0.0, 0.0, 0.0])
  b.add_shell(a0, 0, e1, c1, is_raw: true)
  a1 = b.add_atom(1, [0.0, 0.0, 1.4])
  b.add_shell(a1, 0, e1, c1, is_raw: true)
  h2 = b.build
  sh2 = h2.ovl
  puts format("  Explicit H2: S12=%.8f", sh2[0][1])
  raise "H2 S12 mismatch" unless (sh2[0][1] - 0.6593182).abs < 1e-6
  h2.close
end
puts "  [PASS] Ruby FFI all checks passed"
