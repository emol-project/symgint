import GintFormal

/-!
# Axiom Audit for `GintFormal`
Confirms that every principal theorem depends ONLY on Lean's standard axioms
(`propext`, `Classical.choice`, `Quot.sound`) and NEVER on `sorryAx` or custom axioms.
-/

#print axioms GintFormal.gaussian_exponent_complete_square
#print axioms GintFormal.gaussian_product_1d
#print axioms GintFormal.gaussian_product_3d
#print axioms GintFormal.integral_gaussian_shifted
#print axioms GintFormal.gladStep_sound
#print axioms GintFormal.gladPoly_sound
#print axioms GintFormal.glad_deg2_example
#print axioms GintFormal.fiab_convolution_sound
#print axioms GintFormal.sasakiA_closed_form
#print axioms GintFormal.sasakiA_diag_doubleFactorial
#print axioms GintFormal.ginta_power_1d
#print axioms GintFormal.ginta_at_zero_even
#print axioms GintFormal.ginta_at_zero_odd
#print axioms GintFormal.gintaH_sound
#print axioms GintFormal.ginta_3d_factorization
#print axioms GintFormal.boys_zero
#print axioms GintFormal.hasDerivAt_boys
#print axioms GintFormal.iteratedDeriv_boys
#print axioms GintFormal.boys_Ds_action
#print axioms GintFormal.boys_recurrence
#print axioms GintFormal.boys_downward
#print axioms GintFormal.boys_upward
#print axioms GintFormal.inv_eq_laplace_gaussian
#print axioms GintFormal.double_gaussian_1d
#print axioms GintFormal.boys_laplace_substitution
#print axioms GintFormal.fundamental_I00_eq
#print axioms GintFormal.contact_prefactor_eq
#print axioms GintFormal.contact_Ds_action
#print axioms GintFormal.limit_mu_delta2_inf
#print axioms GintFormal.limit_pref_delta2_inf
#print axioms GintFormal.overlap_1d_deriv_kill
#print axioms GintFormal.overlap_1d_eq_q0
#print axioms GintFormal.kinetic_1d_deriv2
#print axioms GintFormal.kinetic_3d_mid_factor
#print axioms GintFormal.nuc_px_s_formula
#print axioms GintFormal.poisson_V00_eq
#print axioms GintFormal.mcp_three_center_gaussian
#print axioms GintFormal.mcpProjector_symm
#print axioms GintFormal.mcpProjector_psd
#print axioms GintFormal.gintaH_eq_sum_gintaMat
#print axioms GintFormal.gintaMat_zero_even
#print axioms GintFormal.gintaMat_zero_odd
#print axioms GintFormal.gintaMat_neg
#print axioms GintFormal.jengineAxisContract_eq_direct
#print axioms GintFormal.jengine_reverse_sign_identity
#print axioms GintFormal.jengine_full_equivalence
#print axioms GintFormal.finite_nucleus_prefactor_eq
#print axioms GintFormal.boys_diff_recurrence
#print axioms GintFormal.hasDerivAt_r12Kernel
#print axioms GintFormal.r12_Ds_action
#print axioms GintFormal.r12_laplacian_eq_two_coulomb
#print axioms GintFormal.hasDerivAt_prim1d
#print axioms GintFormal.hasDerivAt_iteratedDeriv_gauss1d_x
#print axioms GintFormal.hasDerivAt_hermiteEval
#print axioms GintFormal.stable_D10_sound
#print axioms GintFormal.stable_D11_sound
#print axioms GintFormal.pauli_dot_mul
#print axioms GintFormal.pauli_dot_swap
#print axioms GintFormal.quatUnit_trace_mul
#print axioms GintFormal.rkb_omega_cross_integral_zero
#print axioms GintFormal.rkb_omega_dot_eq_two_kinetic
#print axioms GintFormal.unified2eContract_eq_jengineAxisContract
#print axioms GintFormal.unified_j_five_component_eq
