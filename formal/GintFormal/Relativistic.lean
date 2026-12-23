import GintFormal.Integrals

/-!
# Relativistic Molecular Integral Identities in `GintFormal`

Formally verifies the key analytic identities added for 4-component Dirac–Coulomb–Breit
integrals in `SymGINT` (`src/gint_rel_1e.c`, `src/gint_rel_2e.c`):

1. **Finite Gaussian nucleus prefactor** (`finite_nucleus_prefactor_eq`):
   retaining `δ₂ = ξ > 0` in the 2-electron Coulomb formula with a normalized 3D
   Gaussian nuclear charge distribution `(ξ/π)^(3/2) exp(-ξ |r - R_C|^2)` yields
   `(2π / γ) * √(ξ / (ξ + γ))` and reduced exponent `μ' = γ ξ / (γ + ξ)` (whose
   `ξ → ∞` point-nucleus limit is already proved in `limit_mu_delta2_inf` and
   `limit_pref_delta2_inf`).
2. **Breit gauge `r₁₂` kernel radial weights** (`hasDerivAt_r12Kernel`, `r12_Ds_action`):
   for `r12Kernel μ u = ((1 + μ u) F₀(μ u) - μ u F₁(μ u)) / μ`, Sasaki's radial operator
   `D_s^k = 2^k d^k/du^k` satisfies for all `k ≥ 1`:
     `2^k * iteratedDeriv k (r12Kernel μ) u = (-2 μ)^(k - 1) * (F_{k-1}(μ u) - F_k(μ u))`.
3. **Exact 3D Laplacian identity `∇² r₁₂ = 2 / r₁₂`** (`r12_laplacian_eq_two_coulomb`):
   `3 * (2 f'(s²)) + s² * (4 f''(s²)) = 2 F₀(μ s²)`.
4. **Electronic coordinate derivative of a 1D Cartesian Gaussian primitive**
   (`hasDerivAt_prim1d`):
   `d/dx [(x - X)^n exp(-α (x - X)^2)] = n (x - X)^(n-1) exp(...) - 2α (x - X)^(n+1) exp(...)`.
-/

namespace GintFormal

open Real

-- ============================================================================
-- 1. Finite Gaussian Nucleus Prefactor (δ₂ = ξ > 0)
-- ============================================================================

/-- **Finite Gaussian Nucleus Prefactor Identity:**
    For `γ > 0` and Gaussian nuclear exponent `ξ > 0`, multiplying the 3D Gaussian
    normalization `(ξ / π)^(3/2)` by the 2-electron Coulomb prefactor
    `2 π^(5/2) / (γ ξ √(γ + ξ))` gives `(2 π / γ) √(ξ / (ξ + γ))`. -/
theorem finite_nucleus_prefactor_eq {γ ξ : ℝ} (hγ : 0 < γ) (hξ : 0 < ξ) :
    (ξ / Real.pi) ^ ((3 : ℝ) / 2) *
      (2 * Real.pi ^ ((5 : ℝ) / 2) / (γ * ξ * Real.sqrt (γ + ξ))) =
    (2 * Real.pi / γ) * Real.sqrt (ξ / (ξ + γ)) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hsum : 0 < γ + ξ := by linarith
  have hξ32 : ξ ^ ((3 : ℝ) / 2) = ξ * Real.sqrt ξ := by
    rw [Real.sqrt_eq_rpow, ← Real.rpow_one_add' (le_of_lt hξ) (by norm_num)]
    norm_num
  have hpi_ratio : Real.pi ^ ((5 : ℝ) / 2) / Real.pi ^ ((3 : ℝ) / 2) = Real.pi := by
    rw [← Real.rpow_sub hpi]
    norm_num
  have hsqrt_rat : Real.sqrt ξ / Real.sqrt (γ + ξ) = Real.sqrt (ξ / (ξ + γ)) := by
    rw [← Real.sqrt_div (le_of_lt hξ), add_comm γ ξ]
  rw [Real.div_rpow (le_of_lt hξ) (le_of_lt hpi), hξ32]
  have hpi32_ne : Real.pi ^ ((3 : ℝ) / 2) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos hpi _)
  have hsqrt_sum_ne : Real.sqrt (γ + ξ) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hsum)
  calc
    ξ * Real.sqrt ξ / Real.pi ^ ((3 : ℝ) / 2) *
        (2 * Real.pi ^ ((5 : ℝ) / 2) / (γ * ξ * Real.sqrt (γ + ξ)))
        = (2 * (Real.pi ^ ((5 : ℝ) / 2) / Real.pi ^ ((3 : ℝ) / 2)) / γ) *
            (Real.sqrt ξ / Real.sqrt (γ + ξ)) := by
            field_simp [hpi32_ne, ne_of_gt hγ, ne_of_gt hξ, hsqrt_sum_ne]
    _ = (2 * Real.pi / γ) * Real.sqrt (ξ / (ξ + γ)) := by
          rw [hpi_ratio, hsqrt_rat]

-- ============================================================================
-- 2. Breit Gauge `r₁₂` Kernel Weights `W_k` under Sasaki's `D_s^k`
-- ============================================================================

/-- The `k = 0` radial profile for the two-electron `r₁₂` operator:
    `r12Kernel μ u = [(1 + μ u) F₀(μ u) - μ u F₁(μ u)] / μ`, evaluated at `u = s²`. -/
noncomputable def r12Kernel (μ u : ℝ) : ℝ :=
  ((1 + μ * u) * boys 0 (μ * u) - μ * u * boys 1 (μ * u)) / μ

/-- Algebraic Boys identity `2 T (F₂(T) - F₁(T)) = 3 F₁(T) - F₀(T)` from
    the integration-by-parts recurrence at `k = 1` and `k = 2`. -/
theorem boys_diff_recurrence (T : ℝ) :
    2 * T * (boys 2 T - boys 1 T) = 3 * boys 1 T - boys 0 T := by
  have h1 := boys_recurrence 1 (by norm_num) T
  have h2 := boys_recurrence 2 (by norm_num) T
  norm_num at h1 h2
  linarith

/-- First derivative of `r12Kernel μ`:
    `d/du [r12Kernel μ u] = (1/2) (F₀(μ u) - F₁(μ u))` for `μ ≠ 0`. -/
theorem hasDerivAt_r12Kernel {μ : ℝ} (hμ : μ ≠ 0) (u : ℝ) :
    HasDerivAt (r12Kernel μ) ((boys 0 (μ * u) - boys 1 (μ * u)) / 2) u := by
  unfold r12Kernel
  have hlin : HasDerivAt (fun t : ℝ => μ * t) μ u := by
    simpa using (hasDerivAt_id' u).const_mul μ
  have h1p : HasDerivAt (fun t : ℝ => 1 + μ * t) (0 + μ) u :=
    (hasDerivAt_const u (1 : ℝ)).add hlin
  have hb0 : HasDerivAt (fun t : ℝ => boys 0 (μ * t)) (-boys 1 (μ * u) * μ) u :=
    (hasDerivAt_boys 0 (μ * u)).comp u hlin
  have hb1 : HasDerivAt (fun t : ℝ => boys 1 (μ * t)) (-boys 2 (μ * u) * μ) u :=
    (hasDerivAt_boys 1 (μ * u)).comp u hlin
  have hterm1 := h1p.mul hb0
  have hterm2 := hlin.mul hb1
  have hsub := (hterm1.sub hterm2).div_const μ
  have hrec := boys_diff_recurrence (μ * u)
  convert hsub using 1
  field_simp [hμ]
  have hrec_mul := congrArg (μ * ·) hrec
  linarith

/-- Helper: `n`-th derivative of `t ↦ boys ν (μ * t)` equals `(-μ)^n * boys (ν + n) (μ * u)`. -/
theorem iteratedDeriv_boys_scale (ν : ℕ) (μ : ℝ) : ∀ (n : ℕ) (u : ℝ),
    iteratedDeriv n (fun t => boys ν (μ * t)) u = (-μ) ^ n * boys (ν + n) (μ * u) := by
  intro n
  induction n with
  | zero =>
      intro u
      simp [iteratedDeriv_zero]
  | succ n ih =>
      intro u
      have hfun : iteratedDeriv n (fun t => boys ν (μ * t)) =
          fun t => (-μ) ^ n * boys (ν + n) (μ * t) := funext ih
      rw [iteratedDeriv_succ, hfun]
      have hlin : HasDerivAt (fun t : ℝ => μ * t) μ u := by
        simpa using (hasDerivAt_id' u).const_mul μ
      have hb : HasDerivAt (fun t : ℝ => boys (ν + n) (μ * t))
          (-boys (ν + n + 1) (μ * u) * μ) u :=
        (hasDerivAt_boys (ν + n) (μ * u)).comp u hlin
      have hd := hb.const_mul ((-μ) ^ n)
      rw [hd.deriv, Nat.add_assoc]
      ring

/-- **Action of Sasaki's `D_s^k` on the Breit gauge `r₁₂` kernel (`k ≥ 1`):**
    For `μ ≠ 0` and any `k ≥ 1`,
    `2^k * d^k/du^k [r12Kernel μ u] = (-2 μ)^(k - 1) * (F_{k-1}(μ u) - F_k(μ u))`. -/
theorem r12_Ds_action {μ : ℝ} (hμ : μ ≠ 0) (k : ℕ) (hk : 1 ≤ k) (u : ℝ) :
    (2 : ℝ) ^ k * iteratedDeriv k (r12Kernel μ) u =
      (-2 * μ) ^ (k - 1) * (boys (k - 1) (μ * u) - boys k (μ * u)) := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hk
  have hm1 : m + 1 - 1 = m := by omega
  rw [hm1]
  -- iteratedDeriv (m + 1) f = iteratedDeriv m (deriv f)
  have hderiv : deriv (r12Kernel μ) = fun t => (boys 0 (μ * t) - boys 1 (μ * t)) / 2 :=
    funext fun t => (hasDerivAt_r12Kernel hμ t).deriv
  have hiter : iteratedDeriv (m + 1) (r12Kernel μ) u =
      iteratedDeriv m (fun t => (boys 0 (μ * t) - boys 1 (μ * t)) / 2) u := by
    rw [iteratedDeriv_succ', hderiv]
  rw [hiter]
  -- Compute iteratedDeriv m of linear combination (F_0(μ t) - F_1(μ t)) / 2
  have hlin_iter : ∀ n : ℕ, ∀ x : ℝ,
      iteratedDeriv n (fun t => (boys 0 (μ * t) - boys 1 (μ * t)) / 2) x =
        (-μ) ^ n * (boys n (μ * x) - boys (n + 1) (μ * x)) / 2 := by
    intro n
    induction n with
    | zero =>
        intro x
        simp [iteratedDeriv_zero]
    | succ n ih =>
        intro x
        have hfun : iteratedDeriv n (fun t => (boys 0 (μ * t) - boys 1 (μ * t)) / 2) =
            fun t => (-μ) ^ n * (boys n (μ * t) - boys (n + 1) (μ * t)) / 2 := funext ih
        rw [iteratedDeriv_succ, hfun]
        have hlin : HasDerivAt (fun t : ℝ => μ * t) μ x := by
          simpa using (hasDerivAt_id' x).const_mul μ
        have hb0 : HasDerivAt (fun t : ℝ => boys n (μ * t)) (-boys (n + 1) (μ * x) * μ) x :=
          (hasDerivAt_boys n (μ * x)).comp x hlin
        have hb1 : HasDerivAt (fun t : ℝ => boys (n + 1) (μ * t))
            (-boys (n + 2) (μ * x) * μ) x :=
          (hasDerivAt_boys (n + 1) (μ * x)).comp x hlin
        have hsub : HasDerivAt (fun t : ℝ => boys n (μ * t) - boys (n + 1) (μ * t))
            (-boys (n + 1) (μ * x) * μ - -boys (n + 2) (μ * x) * μ) x :=
          hb0.sub hb1
        have hd := (hsub.const_mul ((-μ) ^ n)).div_const (2 : ℝ)
        rw [hd.deriv]
        ring
  rw [hlin_iter m u]
  have hpow : (-2 * μ) ^ m = (2 : ℝ) ^ m * (-μ) ^ m := by
    calc
      (-2 * μ) ^ m = (2 * (-μ)) ^ m := by ring_nf
      _ = (2 : ℝ) ^ m * (-μ) ^ m := mul_pow _ _ _
  rw [hpow, pow_succ]
  ring

-- ============================================================================
-- 3. Exact 3D Laplacian Identity `∇² r₁₂ = 2 / r₁₂`
-- ============================================================================

/-- **Exact 3D Radial Laplacian Identity (`∇² r₁₂ = 2 / r₁₂`):**
    For any smooth radial function `f(s²)` in 3D, `∇²[f(s²)] = 3·(2 f'(s²)) + s²·(4 f''(s²))`.
    For `f = r12Kernel μ`, this collapses identically to `2 F₀(μ s²)`. -/
theorem r12_laplacian_eq_two_coulomb {μ : ℝ} (hμ : μ ≠ 0) (s2 : ℝ) :
    3 * ((2 : ℝ) ^ 1 * iteratedDeriv 1 (r12Kernel μ) s2) +
      s2 * ((2 : ℝ) ^ 2 * iteratedDeriv 2 (r12Kernel μ) s2) =
    2 * boys 0 (μ * s2) := by
  rw [r12_Ds_action hμ 1 (by norm_num) s2, r12_Ds_action hμ 2 (by norm_num) s2]
  have hrec := boys_diff_recurrence (μ * s2)
  norm_num
  linarith

-- ============================================================================
-- 4. Electronic Coordinate Derivative of a 1D Cartesian Gaussian Primitive
-- ============================================================================

/-- **1D Bare Cartesian Gaussian Primitive Derivative:**
    `d/dx [(x - X)^n exp(-α (x - X)^2)] = n (x - X)^(n-1) exp(...) - 2α (x - X)^(n+1) exp(...)`. -/
theorem hasDerivAt_prim1d (α X : ℝ) (n : ℕ) (x : ℝ) :
    HasDerivAt (fun t : ℝ => (t - X) ^ n * Real.exp (-α * (t - X) ^ 2))
      (((n : ℝ) * (x - X) ^ (n - 1) - 2 * α * (x - X) ^ (n + 1)) *
        Real.exp (-α * (x - X) ^ 2)) x := by
  have hsub : HasDerivAt (fun t : ℝ => t - X) 1 x := (hasDerivAt_id' x).sub_const X
  have hpow : HasDerivAt (fun t : ℝ => (t - X) ^ n) ((n : ℝ) * (x - X) ^ (n - 1) * 1) x :=
    hsub.pow n
  have hsq : HasDerivAt (fun t : ℝ => -α * (t - X) ^ 2) (-α * (2 * (x - X) ^ (2 - 1) * 1)) x :=
    (hsub.pow 2).const_mul (-α)
  have hexp := hsq.exp
  convert hpow.mul hexp using 1
  rw [pow_succ]
  ring

end GintFormal
