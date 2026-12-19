import GintFormal.Prelude
import GintFormal.GaussianProduct
import GintFormal.Glad
import GintFormal.Ginta
import GintFormal.Boys

/-!
# Section 4: Two-Electron and One-Electron Integrals (Complete Formalization)

Formalizes every theorem of `gint_formulation.tex` Section 4:
1. Laplace Gaussian integral identity `1/r = (2/√π) ∫_0^∞ exp(-u^2 r^2) du` (`r > 0`).
2. 1D double Gaussian integral `J_α(u)` by two explicit completing-the-square steps.
3. Exact Boys substitution `t^2 = u^2 / (μ + u^2)`:
   `∫_0^∞ (μ + u^2)^{-3/2} exp(-(μ u^2 / (μ + u^2)) s^2) du = (1/μ) F_0(μ s^2)`.
4. Fundamental `(ss|ss)` two-electron integral `I_{00}(s) = (2 π^{5/2} / (γ₁ γ₂ √(γ₁ + γ₂))) F_0(μ s^2)`.
5. Two-electron Dirac contact integral `I_{00}^{contact}(s)` and `D_s^k` action on `exp(-μ s^2)`.
6. Exact analytic `δ₂ → ∞` limits for `μ → γ₁` and the ERI prefactor `→ 2π / γ₁`.
7. 1e Overlap integral: `∫_{-∞}^∞ ∂^k/∂X^k exp(-γ (x - X)^2) dx = √(π/γ) δ_{k,0}`.
8. 1e Kinetic energy: 1D second-derivative identity and 3D diagonal prefactor `2 L_a + 3`.
9. End-to-end textbook formula for `⟨p_x | r_C^{-1} | s⟩` from GLAD + GINTA + Boys.
10. Exact Poisson identity `∇_s^2 ((2π/γ) F_0(γ s^2)) = -4π exp(-γ s^2)` via GINTA + Boys recurrence.
-/

open MeasureTheory Real Filter Topology Set

namespace GintFormal

-- ============================================================================
-- 4.1 Fundamental (ss|ss) Integral I_00
-- ============================================================================

/-- **Step 1 (Laplace Gaussian representation of `1/r`, Eq. `eq:laplace_invr`):**
    For every `r > 0`, `1 / r = (2 / √π) * ∫ u in (0, ∞), exp(-u^2 * r^2)`. -/
theorem inv_eq_laplace_gaussian {r : ℝ} (hr : 0 < r) :
    1 / r = (2 / Real.sqrt Real.pi) * ∫ u in Set.Ioi (0 : ℝ), Real.exp (-(u ^ 2 * r ^ 2)) := by
  have hrew : (fun u : ℝ => Real.exp (-(u ^ 2 * r ^ 2))) =
      fun u => Real.exp (-(r ^ 2) * u ^ 2) := by
    funext u; congr 1; ring
  rw [hrew, integral_gaussian_Ioi (r ^ 2)]
  have hpi : 0 < Real.pi := Real.pi_pos
  have hsqrt_pi : Real.sqrt Real.pi ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hpi)
  have hsqrt_div : Real.sqrt (Real.pi / r ^ 2) = Real.sqrt Real.pi / r := by
    rw [Real.sqrt_div (le_of_lt hpi), Real.sqrt_sq (le_of_lt hr)]
  rw [hsqrt_div]
  field_simp [hsqrt_pi, ne_of_gt hr]

/-- **Step 2 (1D double Gaussian integral `J_α(u)`):**
    For `γ₁ > 0`, `γ₂ > 0`, and any `u, R₁, R₂ ∈ ℝ`, writing `μ = γ₁ γ₂ / (γ₁ + γ₂)` and
    `s = R₁ - R₂`,
    `∫ x₂, ∫ x₁, exp(-γ₁(x₁ - R₁)^2 - u^2(x₁ - x₂)^2 - γ₂(x₂ - R₂)^2)`
    `= (π / √((γ₁ + γ₂)(μ + u^2))) * exp(-(μ u^2 / (μ + u^2)) s^2)`. -/
theorem double_gaussian_1d {γ₁ γ₂ : ℝ} (hγ₁ : 0 < γ₁) (hγ₂ : 0 < γ₂) (u R₁ R₂ : ℝ) :
    (∫ x₂ : ℝ, ∫ x₁ : ℝ,
        Real.exp (-γ₁ * (x₁ - R₁) ^ 2 - u ^ 2 * (x₁ - x₂) ^ 2 - γ₂ * (x₂ - R₂) ^ 2)) =
      (Real.pi / Real.sqrt ((γ₁ + γ₂) * (reducedExp γ₁ γ₂ + u ^ 2))) *
        Real.exp (-(reducedExp γ₁ γ₂ * u ^ 2 / (reducedExp γ₁ γ₂ + u ^ 2)) * (R₁ - R₂) ^ 2) := by
  have hγ12_pos : 0 < γ₁ + γ₂ := by linarith
  have hγ1u_pos : 0 < γ₁ + u ^ 2 := by positivity
  have hγ1u_ne : γ₁ + u ^ 2 ≠ 0 := ne_of_gt hγ1u_pos
  have hγ12_ne : γ₁ + γ₂ ≠ 0 := ne_of_gt hγ12_pos
  let γtilde : ℝ := γ₁ * u ^ 2 / (γ₁ + u ^ 2)
  have hγtilde_nn : 0 ≤ γtilde := by dsimp [γtilde]; positivity
  have hγ2t_pos : 0 < γ₂ + γtilde := by linarith
  have hγ2t_ne : γ₂ + γtilde ≠ 0 := ne_of_gt hγ2t_pos
  let μ : ℝ := reducedExp γ₁ γ₂
  have hμ_pos : 0 < μ := by unfold μ reducedExp; positivity
  have hμu_pos : 0 < μ + u ^ 2 := by positivity
  have hμu_ne : μ + u ^ 2 ≠ 0 := ne_of_gt hμu_pos
  -- Evaluate the inner integral over x₁ for each fixed x₂ by completing the square
  have hinner : ∀ x₂ : ℝ,
      (∫ x₁ : ℝ, Real.exp (-γ₁ * (x₁ - R₁) ^ 2 - u ^ 2 * (x₁ - x₂) ^ 2 - γ₂ * (x₂ - R₂) ^ 2)) =
      Real.sqrt (Real.pi / (γ₁ + u ^ 2)) *
        Real.exp (-γtilde * (x₂ - R₁) ^ 2 - γ₂ * (x₂ - R₂) ^ 2) := by
    intro x₂
    have hsplit : ∀ x₁ : ℝ,
        Real.exp (-γ₁ * (x₁ - R₁) ^ 2 - u ^ 2 * (x₁ - x₂) ^ 2 - γ₂ * (x₂ - R₂) ^ 2) =
        Real.exp (-γtilde * (x₂ - R₁) ^ 2 - γ₂ * (x₂ - R₂) ^ 2) *
          Real.exp (-(γ₁ + u ^ 2) * (x₁ - centerAB γ₁ (u ^ 2) R₁ x₂) ^ 2) := by
      intro x₁
      rw [← Real.exp_add]
      congr 1
      have hcs := gaussian_exponent_complete_square γ₁ (u ^ 2) x₁ R₁ x₂ hγ1u_ne
      unfold gammaAB centerAB reducedExp at hcs
      dsimp [γtilde, centerAB]
      linear_combination -hcs
    simp_rw [hsplit]
    rw [MeasureTheory.integral_const_mul, integral_gaussian_shifted, mul_comm]
  simp_rw [hinner]
  rw [MeasureTheory.integral_const_mul]
  -- Evaluate the outer integral over x₂ by a second completing the square
  have houter_exp : ∀ x₂ : ℝ,
      Real.exp (-γtilde * (x₂ - R₁) ^ 2 - γ₂ * (x₂ - R₂) ^ 2) =
      Real.exp (-(γtilde * γ₂ / (γtilde + γ₂)) * (R₁ - R₂) ^ 2) *
        Real.exp (-(γtilde + γ₂) * (x₂ - centerAB γtilde γ₂ R₁ R₂) ^ 2) := by
    intro x₂
    have hgt2_ne : γtilde + γ₂ ≠ 0 := by linarith
    rw [← Real.exp_add]
    congr 1
    have hcs := gaussian_exponent_complete_square γtilde γ₂ x₂ R₁ R₂ hgt2_ne
    unfold gammaAB centerAB reducedExp at hcs
    dsimp [centerAB]
    linear_combination -hcs
  simp_rw [houter_exp]
  rw [MeasureTheory.integral_const_mul, integral_gaussian_shifted]
  -- Algebraic simplification of the two algebraic combinations
  have hexp_eq : γtilde * γ₂ / (γtilde + γ₂) = μ * u ^ 2 / (μ + u ^ 2) := by
    dsimp [γtilde, μ, reducedExp]
    field_simp [hγ1u_ne, hγ12_ne, hγ2t_ne, hμu_ne]
    ring
  have hden_eq : (γ₁ + u ^ 2) * (γtilde + γ₂) = (γ₁ + γ₂) * (μ + u ^ 2) := by
    dsimp [γtilde, μ, reducedExp]
    field_simp [hγ1u_ne, hγ12_ne]
    ring
  have hsqrt_prod :
      Real.sqrt (Real.pi / (γ₁ + u ^ 2)) * Real.sqrt (Real.pi / (γtilde + γ₂)) =
      Real.pi / Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) := by
    have hpi : 0 ≤ Real.pi := le_of_lt Real.pi_pos
    have hgt2_pos : 0 < γtilde + γ₂ := by linarith
    rw [Real.sqrt_div hpi, Real.sqrt_div hpi]
    calc
      (Real.sqrt Real.pi / Real.sqrt (γ₁ + u ^ 2)) * (Real.sqrt Real.pi / Real.sqrt (γtilde + γ₂))
          = (Real.sqrt Real.pi * Real.sqrt Real.pi) /
              (Real.sqrt (γ₁ + u ^ 2) * Real.sqrt (γtilde + γ₂)) := by ring
      _ = Real.pi / Real.sqrt ((γ₁ + u ^ 2) * (γtilde + γ₂)) := by
            rw [Real.mul_self_sqrt hpi, ← Real.sqrt_mul (le_of_lt hγ1u_pos)]
      _ = Real.pi / Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) := by rw [hden_eq]
  rw [hexp_eq]
  calc
    Real.sqrt (Real.pi / (γ₁ + u ^ 2)) *
        (Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ - R₂) ^ 2) * Real.sqrt (Real.pi / (γtilde + γ₂)))
        = (Real.sqrt (Real.pi / (γ₁ + u ^ 2)) * Real.sqrt (Real.pi / (γtilde + γ₂))) *
            Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ - R₂) ^ 2) := by ring
    _ = (Real.pi / Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2))) *
          Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ - R₂) ^ 2) := by rw [hsqrt_prod]

/-- **Step 3 (Exact Boys substitution `u = √μ * t / √(1 - t^2)`):**
    For every `μ > 0` and `s2 ∈ ℝ`,
    `∫ u in (0, ∞), (μ + u^2)^{-3/2} exp(-(μ u^2 / (μ + u^2)) s2) = (1 / μ) * F_0(μ * s2)`. -/
theorem boys_laplace_substitution {μ : ℝ} (hμ : 0 < μ) (s2 : ℝ) :
    (∫ u in Set.Ioi (0 : ℝ),
        ((μ + u ^ 2) ^ (-(3 : ℝ) / 2)) * Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * s2)) =
      (1 / μ) * boys 0 (μ * s2) := by
  let φ : ℝ → ℝ := fun t => Real.sqrt μ * t / Real.sqrt (1 - t ^ 2)
  let φ' : ℝ → ℝ := fun t => Real.sqrt μ / (1 - t ^ 2) ^ ((3 : ℝ) / 2)
  have hsqrt_μ : 0 < Real.sqrt μ := Real.sqrt_pos.mpr hμ
  -- 1. Derivative of φ on (0, 1)
  have hderiv : ∀ t ∈ Set.Ioo (0 : ℝ) 1, HasDerivWithinAt φ (φ' t) (Set.Ioo (0 : ℝ) 1) t := by
    intro t ht
    have h1mt : 0 < 1 - t ^ 2 := by nlinarith [ht.1, ht.2]
    have hsqrt_pos : 0 < Real.sqrt (1 - t ^ 2) := Real.sqrt_pos.mpr h1mt
    have hnum : HasDerivAt (fun x : ℝ => Real.sqrt μ * x) (Real.sqrt μ) t := by
      simpa using (hasDerivAt_id' t).const_mul (Real.sqrt μ)
    have hinner : HasDerivAt (fun x : ℝ => 1 - x ^ 2) (-2 * t) t := by
      have hsq : HasDerivAt (fun x : ℝ => x ^ 2) (2 * t ^ (2 - 1)) t := hasDerivAt_pow 2 t
      have hsub := (hasDerivAt_const t (1 : ℝ)).fun_sub hsq
      convert hsub using 1
      ring
    have hden : HasDerivAt (fun x : ℝ => Real.sqrt (1 - x ^ 2))
        ((-2 * t) / (2 * Real.sqrt (1 - t ^ 2))) t :=
      hinner.sqrt (ne_of_gt h1mt)
    have hquot := hnum.fun_div hden (ne_of_gt hsqrt_pos)
    refine hquot.hasDerivWithinAt.congr_deriv ?_
    dsimp [φ']
    have hpow32 : (1 - t ^ 2) ^ ((3 : ℝ) / 2) = (1 - t ^ 2) * Real.sqrt (1 - t ^ 2) := by
      rw [Real.sqrt_eq_rpow, ← Real.rpow_one_add' (le_of_lt h1mt) (by norm_num)]
      norm_num
    rw [hpow32, Real.sq_sqrt (le_of_lt h1mt)]
    field_simp [ne_of_gt h1mt, ne_of_gt hsqrt_pos]
    rw [Real.sq_sqrt (le_of_lt h1mt)]
    ring
  -- 2. φ is strictly increasing, hence injective on (0, 1)
  have hinj : Set.InjOn φ (Set.Ioo (0 : ℝ) 1) := by
    intro t₁ ht₁ t₂ ht₂ heq
    dsimp [φ] at heq
    have h1 : 0 < 1 - t₁ ^ 2 := by nlinarith [ht₁.1, ht₁.2]
    have h2 : 0 < 1 - t₂ ^ 2 := by nlinarith [ht₂.1, ht₂.2]
    have hsq1 : (φ t₁) ^ 2 = μ * t₁ ^ 2 / (1 - t₁ ^ 2) := by
      dsimp [φ]
      rw [div_pow, mul_pow, Real.sq_sqrt (le_of_lt hμ), Real.sq_sqrt (le_of_lt h1)]
    have hsq2 : (φ t₂) ^ 2 = μ * t₂ ^ 2 / (1 - t₂ ^ 2) := by
      dsimp [φ]
      rw [div_pow, mul_pow, Real.sq_sqrt (le_of_lt hμ), Real.sq_sqrt (le_of_lt h2)]
    have hsq_eq : μ * t₁ ^ 2 / (1 - t₁ ^ 2) = μ * t₂ ^ 2 / (1 - t₂ ^ 2) := by
      rw [← hsq1, ← hsq2]
      dsimp [φ]
      rw [heq]
    have hcross : μ * t₁ ^ 2 * (1 - t₂ ^ 2) = μ * t₂ ^ 2 * (1 - t₁ ^ 2) := by
      have := (div_eq_div_iff (ne_of_gt h1) (ne_of_gt h2)).mp hsq_eq
      linarith
    have ht_sq : t₁ ^ 2 = t₂ ^ 2 := by nlinarith
    nlinarith [ht₁.1, ht₂.1]
  -- 3. Image φ '' (0, 1) = (0, ∞)
  have himg : φ '' Set.Ioo (0 : ℝ) 1 = Set.Ioi (0 : ℝ) := by
    ext u
    simp only [Set.mem_image, Set.mem_Ioo, Set.mem_Ioi]
    constructor
    · rintro ⟨t, ⟨ht0, ht1⟩, rfl⟩
      dsimp [φ]
      have h1mt : 0 < 1 - t ^ 2 := by nlinarith
      positivity
    · intro hu
      let t := u / Real.sqrt (μ + u ^ 2)
      have hden_pos : 0 < μ + u ^ 2 := by positivity
      have hsqrt_den : 0 < Real.sqrt (μ + u ^ 2) := Real.sqrt_pos.mpr hden_pos
      have ht0 : 0 < t := div_pos hu hsqrt_den
      have ht1 : t < 1 := by
        dsimp [t]
        rw [div_lt_one hsqrt_den]
        have : u ^ 2 < μ + u ^ 2 := by linarith
        calc
          u = Real.sqrt (u ^ 2) := (Real.sqrt_sq (le_of_lt hu)).symm
          _ < Real.sqrt (μ + u ^ 2) := Real.sqrt_lt_sqrt (sq_nonneg u) this
      refine ⟨t, ⟨ht0, ht1⟩, ?_⟩
      dsimp [φ, t]
      have h1mt : 1 - (u / Real.sqrt (μ + u ^ 2)) ^ 2 = μ / (μ + u ^ 2) := by
        rw [div_pow, Real.sq_sqrt (le_of_lt hden_pos)]
        field_simp [ne_of_gt hden_pos]
        ring
      rw [h1mt, Real.sqrt_div (le_of_lt hμ)]
      field_simp [ne_of_gt hsqrt_μ, ne_of_gt hsqrt_den]
  -- 4. Apply 1D change of variables
  let g : ℝ → ℝ := fun u =>
    ((μ + u ^ 2) ^ (-(3 : ℝ) / 2)) * Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * s2)
  have hcov :=
    MeasureTheory.integral_image_eq_integral_abs_deriv_smul measurableSet_Ioo hderiv hinj g
  rw [himg] at hcov
  -- 5. Simplify integrand on (0, 1): |φ'(t)| * g(φ(t)) = (1 / μ) * exp(-μ * s2 * t^2)
  have hsimp : Set.EqOn (fun t => |φ' t| • g (φ t))
      (fun t => (1 / μ) * Real.exp (-(μ * s2) * t ^ 2)) (Set.Ioo (0 : ℝ) 1) := by
    intro t ht
    have h1mt : 0 < 1 - t ^ 2 := by nlinarith [ht.1, ht.2]
    have hφ'_pos : 0 < φ' t := by dsimp [φ']; positivity
    have hφsq : (φ t) ^ 2 = μ * t ^ 2 / (1 - t ^ 2) := by
      dsimp [φ]
      rw [div_pow, mul_pow, Real.sq_sqrt (le_of_lt hμ), Real.sq_sqrt (le_of_lt h1mt)]
    have hsum : μ + (φ t) ^ 2 = μ / (1 - t ^ 2) := by
      rw [hφsq]
      field_simp [ne_of_gt h1mt]
      ring
    have hratio : μ * (φ t) ^ 2 / (μ + (φ t) ^ 2) = μ * t ^ 2 := by
      rw [hsum, hφsq]
      field_simp [ne_of_gt hμ, ne_of_gt h1mt]
    have hpow_neg : (μ / (1 - t ^ 2)) ^ (-(3 : ℝ) / 2) =
        (1 - t ^ 2) ^ ((3 : ℝ) / 2) / μ ^ ((3 : ℝ) / 2) := by
      rw [show (-(3 : ℝ) / 2) = -((3 : ℝ) / 2) by ring, Real.rpow_neg (by positivity),
          Real.div_rpow (le_of_lt hμ) (le_of_lt h1mt), inv_div]
    have hμ32 : μ ^ ((3 : ℝ) / 2) = μ * Real.sqrt μ := by
      rw [Real.sqrt_eq_rpow, ← Real.rpow_one_add' (le_of_lt hμ) (by norm_num)]
      norm_num
    simp only [smul_eq_mul, abs_of_pos hφ'_pos]
    dsimp [g, φ']
    rw [hratio, hsum, hpow_neg, hμ32]
    have hpow_pos : (1 - t ^ 2) ^ ((3 : ℝ) / 2) ≠ 0 := ne_of_gt (by positivity)
    have hmul_eq :
        (Real.sqrt μ / (1 - t ^ 2) ^ ((3 : ℝ) / 2)) *
          ((1 - t ^ 2) ^ ((3 : ℝ) / 2) / (μ * Real.sqrt μ)) = 1 / μ := by
      field_simp [hpow_pos, ne_of_gt hμ, ne_of_gt hsqrt_μ]
    have hexp_arg : -(μ * t ^ 2) * s2 = -(μ * s2) * t ^ 2 := by ring
    rw [hexp_arg]
    calc
      Real.sqrt μ / (1 - t ^ 2) ^ ((3 : ℝ) / 2) *
          ((1 - t ^ 2) ^ ((3 : ℝ) / 2) / (μ * Real.sqrt μ) * Real.exp (-(μ * s2) * t ^ 2))
          = (Real.sqrt μ / (1 - t ^ 2) ^ ((3 : ℝ) / 2) *
              ((1 - t ^ 2) ^ ((3 : ℝ) / 2) / (μ * Real.sqrt μ))) *
              Real.exp (-(μ * s2) * t ^ 2) := by ring
      _ = (1 / μ) * Real.exp (-(μ * s2) * t ^ 2) := by rw [hmul_eq]
  rw [hcov, MeasureTheory.setIntegral_congr_fun measurableSet_Ioo hsimp,
      MeasureTheory.integral_const_mul]
  -- Convert ∫_{Ioo 0 1} to boys 0 (μ * s2) = ∫_{0..1}
  rw [boys_eq_setIntegral 0 (μ * s2)]
  simp only [mul_zero, pow_zero, one_mul]
  rw [MeasureTheory.integral_Ioc_eq_integral_Ioo]

/-- **Main Fundamental `(ss|ss)` Integral Theorem (Section 4.1, Eq. `eq:I00_final`):**
    Combining Steps 1–3 gives
    `(2 / √π) ∫_0^∞ J_x(u) J_y(u) J_z(u) du = (2 π^{5/2} / (γ₁ γ₂ √(γ₁ + γ₂))) * F_0(μ s^2)`. -/
theorem fundamental_I00_eq {γ₁ γ₂ : ℝ} (hγ₁ : 0 < γ₁) (hγ₂ : 0 < γ₂)
    (R₁ R₂ : Fin 3 → ℝ) :
    let μ := reducedExp γ₁ γ₂
    let J := fun (α : Fin 3) (u : ℝ) =>
      (Real.pi / Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2))) *
        Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ α - R₂ α) ^ 2)
    (2 / Real.sqrt Real.pi) * ∫ u in Set.Ioi (0 : ℝ), (∏ α : Fin 3, J α u) =
      (2 * Real.pi ^ ((5 : ℝ) / 2) / (γ₁ * γ₂ * Real.sqrt (γ₁ + γ₂))) *
        boys 0 (μ * sqDist3 R₁ R₂) := by
  intro μ J
  have hγ12 : 0 < γ₁ + γ₂ := by linarith
  have hμ : 0 < μ := by dsimp [μ, reducedExp]; positivity
  have hpi : 0 < Real.pi := Real.pi_pos
  have hprod : ∀ u : ℝ,
      (∏ α : Fin 3, J α u) =
      (Real.pi ^ 3 / (γ₁ + γ₂) ^ ((3 : ℝ) / 2)) *
        (((μ + u ^ 2) ^ (-(3 : ℝ) / 2)) * Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * sqDist3 R₁ R₂)) := by
    intro u
    have hμu : 0 < μ + u ^ 2 := by positivity
    simp only [Fin.prod_univ_three, J, sqDist3, Fin.sum_univ_three]
    have hsqrt_cube :
        Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) *
          Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) *
          Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) =
        (γ₁ + γ₂) ^ ((3 : ℝ) / 2) * (μ + u ^ 2) ^ ((3 : ℝ) / 2) := by
      have hpos : 0 ≤ (γ₁ + γ₂) * (μ + u ^ 2) := by positivity
      have hc : Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) ^ 3 =
          ((γ₁ + γ₂) * (μ + u ^ 2)) ^ ((3 : ℝ) / 2) := by
        rw [Real.sqrt_eq_rpow, ← Real.rpow_natCast, ← Real.rpow_mul hpos]
        norm_num
      rw [← Real.mul_rpow (le_of_lt hγ12) (le_of_lt hμu), ← hc]
      ring
    have hexp_prod :
        Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ 0 - R₂ 0) ^ 2) *
          Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ 1 - R₂ 1) ^ 2) *
          Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ 2 - R₂ 2) ^ 2) =
        Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) *
          ((R₁ 0 - R₂ 0) ^ 2 + (R₁ 1 - R₂ 1) ^ 2 + (R₁ 2 - R₂ 2) ^ 2)) := by
      rw [← Real.exp_add, ← Real.exp_add]
      congr 1; ring
    have hneg : (μ + u ^ 2) ^ (-(3 : ℝ) / 2) = ((μ + u ^ 2) ^ ((3 : ℝ) / 2))⁻¹ := by
      rw [show (-(3 : ℝ) / 2) = -((3 : ℝ) / 2) by ring, Real.rpow_neg (le_of_lt hμu)]
    rw [hneg]
    calc
      (Real.pi / Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) *
          Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ 0 - R₂ 0) ^ 2)) *
        (Real.pi / Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) *
          Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ 1 - R₂ 1) ^ 2)) *
        (Real.pi / Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) *
          Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ 2 - R₂ 2) ^ 2))
          = (Real.pi ^ 3 /
              (Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) *
                Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)) *
                Real.sqrt ((γ₁ + γ₂) * (μ + u ^ 2)))) *
              (Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ 0 - R₂ 0) ^ 2) *
                Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ 1 - R₂ 1) ^ 2) *
                Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) * (R₁ 2 - R₂ 2) ^ 2)) := by ring
      _ = (Real.pi ^ 3 / ((γ₁ + γ₂) ^ ((3 : ℝ) / 2) * (μ + u ^ 2) ^ ((3 : ℝ) / 2))) *
            Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) *
              ((R₁ 0 - R₂ 0) ^ 2 + (R₁ 1 - R₂ 1) ^ 2 + (R₁ 2 - R₂ 2) ^ 2)) := by
            rw [hsqrt_cube, hexp_prod]
      _ = Real.pi ^ 3 / (γ₁ + γ₂) ^ ((3 : ℝ) / 2) *
            (((μ + u ^ 2) ^ ((3 : ℝ) / 2))⁻¹ *
              Real.exp (-(μ * u ^ 2 / (μ + u ^ 2)) *
                ((R₁ 0 - R₂ 0) ^ 2 + (R₁ 1 - R₂ 1) ^ 2 + (R₁ 2 - R₂ 2) ^ 2))) := by
            field_simp [ne_of_gt (Real.rpow_pos_of_pos hγ12 _), ne_of_gt (Real.rpow_pos_of_pos hμu _)]
  simp_rw [hprod]
  rw [MeasureTheory.integral_const_mul, boys_laplace_substitution hμ (sqDist3 R₁ R₂)]
  -- Simplify the scalar prefactor: (2/√π) * (π^3 / (γ₁+γ₂)^{3/2}) * (1/μ) = 2 π^{5/2} / (γ₁ γ₂ √(γ₁+γ₂))
  have hpref :
      (2 / Real.sqrt Real.pi) * (Real.pi ^ 3 / (γ₁ + γ₂) ^ ((3 : ℝ) / 2)) * (1 / μ) =
      2 * Real.pi ^ ((5 : ℝ) / 2) / (γ₁ * γ₂ * Real.sqrt (γ₁ + γ₂)) := by
    have hpi52 : Real.pi ^ 3 / Real.sqrt Real.pi = Real.pi ^ ((5 : ℝ) / 2) := by
      rw [Real.sqrt_eq_rpow, ← Real.rpow_natCast, ← Real.rpow_sub hpi]
      norm_num
    have hγ32 : (γ₁ + γ₂) ^ ((3 : ℝ) / 2) = (γ₁ + γ₂) * Real.sqrt (γ₁ + γ₂) := by
      rw [Real.sqrt_eq_rpow, ← Real.rpow_one_add' (le_of_lt hγ12) (by norm_num)]
      norm_num
    dsimp [μ, reducedExp]
    rw [hγ32]
    have hsqrt_pi_ne : Real.sqrt Real.pi ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hpi)
    have hsqrt_g_ne : Real.sqrt (γ₁ + γ₂) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hγ12)
    calc
      2 / Real.sqrt Real.pi * (Real.pi ^ 3 / ((γ₁ + γ₂) * Real.sqrt (γ₁ + γ₂))) *
          (1 / (γ₁ * γ₂ / (γ₁ + γ₂)))
          = 2 * (Real.pi ^ 3 / Real.sqrt Real.pi) / (γ₁ * γ₂ * Real.sqrt (γ₁ + γ₂)) := by
              field_simp [hsqrt_pi_ne, hsqrt_g_ne, ne_of_gt hγ₁, ne_of_gt hγ₂, ne_of_gt hγ12]
      _ = 2 * Real.pi ^ ((5 : ℝ) / 2) / (γ₁ * γ₂ * Real.sqrt (γ₁ + γ₂)) := by rw [hpi52]
  calc
    2 / Real.sqrt Real.pi *
        (Real.pi ^ 3 / (γ₁ + γ₂) ^ ((3 : ℝ) / 2) * (1 / μ * boys 0 (μ * sqDist3 R₁ R₂)))
        = ((2 / Real.sqrt Real.pi) * (Real.pi ^ 3 / (γ₁ + γ₂) ^ ((3 : ℝ) / 2)) * (1 / μ)) *
            boys 0 (μ * sqDist3 R₁ R₂) := by ring
    _ = 2 * Real.pi ^ ((5 : ℝ) / 2) / (γ₁ * γ₂ * Real.sqrt (γ₁ + γ₂)) *
          boys 0 (μ * sqDist3 R₁ R₂) := by rw [hpref]

-- ============================================================================
-- 4.2 Two-Electron Dirac Contact Interaction (WOCI)
-- ============================================================================

/-- **Contact interaction prefactor identity (Section 4.2):**
    `(π / (γ₁ + γ₂))^{3/2} = (2 π^{5/2} / (γ₁ γ₂ √(γ₁ + γ₂))) * (μ / (2π))`. -/
theorem contact_prefactor_eq {γ₁ γ₂ : ℝ} (hγ₁ : 0 < γ₁) (hγ₂ : 0 < γ₂) :
    (Real.pi / (γ₁ + γ₂)) ^ ((3 : ℝ) / 2) =
      (2 * Real.pi ^ ((5 : ℝ) / 2) / (γ₁ * γ₂ * Real.sqrt (γ₁ + γ₂))) *
        (reducedExp γ₁ γ₂ / (2 * Real.pi)) := by
  have hγ12 : 0 < γ₁ + γ₂ := by linarith
  have hpi : 0 < Real.pi := Real.pi_pos
  have hpi32 : Real.pi ^ ((5 : ℝ) / 2) / Real.pi = Real.pi ^ ((3 : ℝ) / 2) := by
    rw [← Real.rpow_sub_one (ne_of_gt hpi)]
    norm_num
  have hγ32 : (γ₁ + γ₂) ^ ((3 : ℝ) / 2) = (γ₁ + γ₂) * Real.sqrt (γ₁ + γ₂) := by
    rw [Real.sqrt_eq_rpow, ← Real.rpow_one_add' (le_of_lt hγ12) (by norm_num)]
    norm_num
  rw [Real.div_rpow (le_of_lt hpi) (le_of_lt hγ12), hγ32]
  unfold reducedExp
  have hsqrt_g : Real.sqrt (γ₁ + γ₂) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hγ12)
  calc
    Real.pi ^ ((3 : ℝ) / 2) / ((γ₁ + γ₂) * Real.sqrt (γ₁ + γ₂))
        = (Real.pi ^ ((5 : ℝ) / 2) / Real.pi) / ((γ₁ + γ₂) * Real.sqrt (γ₁ + γ₂)) := by rw [hpi32]
    _ = (2 * Real.pi ^ ((5 : ℝ) / 2) / (γ₁ * γ₂ * Real.sqrt (γ₁ + γ₂))) *
          (γ₁ * γ₂ / (γ₁ + γ₂) / (2 * Real.pi)) := by
          field_simp [ne_of_gt hpi, ne_of_gt hγ₁, ne_of_gt hγ₂, ne_of_gt hγ12, hsqrt_g]

/-- **Action of `D_s^k` on the contact Gaussian `exp(-μ s^2)`:**
    `2^k * d^k/du^k [exp(-μ u)] = (-2 μ)^k * exp(-μ u)`. -/
theorem contact_Ds_action (μ : ℝ) (k : ℕ) (u : ℝ) :
    (2 : ℝ) ^ k * iteratedDeriv k (fun t => Real.exp (-μ * t)) u =
      (-2 * μ) ^ k * Real.exp (-μ * u) := by
  have hderiv : ∀ n : ℕ, ∀ x : ℝ,
      iteratedDeriv n (fun t => Real.exp (-μ * t)) x = (-μ) ^ n * Real.exp (-μ * x) := by
    intro n
    induction n with
    | zero => intro x; simp [iteratedDeriv_zero]
    | succ n ih =>
        intro x
        have hfun : iteratedDeriv n (fun t => Real.exp (-μ * t)) =
            fun t => (-μ) ^ n * Real.exp (-μ * t) := funext ih
        rw [iteratedDeriv_succ, hfun]
        have h1 : HasDerivAt (fun t : ℝ => -μ * t) (-μ) x := by
          simpa using (hasDerivAt_id' x).const_mul (-μ)
        have h2 := h1.exp.const_mul ((-μ) ^ n)
        rw [h2.deriv, pow_succ]
        ring
  rw [hderiv k u, ← mul_assoc, ← mul_pow]
  congr 2
  ring

-- ============================================================================
-- 4.3 Exact Analytic δ₂ → ∞ Limits for One-Electron Integrals
-- ============================================================================

/-- **Limit of the reduced exponent (Eq. `eq:lim_mu`):**
    `lim_{δ₂ → ∞} (γ₁ δ₂ / (γ₁ + δ₂)) = γ₁`. -/
theorem limit_mu_delta2_inf (γ₁ : ℝ) :
    Tendsto (fun δ₂ : ℝ => γ₁ * δ₂ / (γ₁ + δ₂)) atTop (𝓝 γ₁) := by
  have hrew : ∀ᶠ δ₂ : ℝ in atTop, γ₁ * δ₂ / (γ₁ + δ₂) = γ₁ / (γ₁ / δ₂ + 1) := by
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with δ₂ hδ₂
    have hne : δ₂ ≠ 0 := ne_of_gt hδ₂
    field_simp [hne]
  refine Tendsto.congr' (hrew.mono fun _ h => h.symm) ?_
  have hinv : Tendsto (fun δ₂ : ℝ => γ₁ / δ₂) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop tendsto_id
  have hden : Tendsto (fun δ₂ : ℝ => γ₁ / δ₂ + 1) atTop (𝓝 (0 + 1)) :=
    hinv.add tendsto_const_nhds
  have hq : Tendsto (fun δ₂ : ℝ => γ₁ / (γ₁ / δ₂ + 1)) atTop (𝓝 (γ₁ / (0 + 1))) :=
    tendsto_const_nhds.div hden (by norm_num : (0 : ℝ) + 1 ≠ 0)
  simpa using hq

/-- **Limit of the ERI prefactor multiplied by `(δ₂ / π)^{3/2}` (Eq. `eq:lim_pref`):**
    `lim_{δ₂ → ∞} (δ₂ / π)^{3/2} * (2 π^{5/2} / (γ₁ δ₂ √(γ₁ + δ₂))) = 2 π / γ₁`. -/
theorem limit_pref_delta2_inf {γ₁ : ℝ} (hγ₁ : 0 < γ₁) :
    Tendsto
      (fun δ₂ : ℝ => (δ₂ / Real.pi) ^ ((3 : ℝ) / 2) *
        (2 * Real.pi ^ ((5 : ℝ) / 2) / (γ₁ * δ₂ * Real.sqrt (γ₁ + δ₂))))
      atTop (𝓝 (2 * Real.pi / γ₁)) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have hrew : ∀ᶠ δ₂ : ℝ in atTop,
      (δ₂ / Real.pi) ^ ((3 : ℝ) / 2) *
        (2 * Real.pi ^ ((5 : ℝ) / 2) / (γ₁ * δ₂ * Real.sqrt (γ₁ + δ₂))) =
      (2 * Real.pi / γ₁) * Real.sqrt (1 / (γ₁ / δ₂ + 1)) := by
    filter_upwards [eventually_gt_atTop (0 : ℝ)] with δ₂ hδ₂
    have hsum : 0 < γ₁ + δ₂ := by linarith
    have hδ32 : δ₂ ^ ((3 : ℝ) / 2) = δ₂ * Real.sqrt δ₂ := by
      rw [Real.sqrt_eq_rpow, ← Real.rpow_one_add' (le_of_lt hδ₂) (by norm_num)]
      norm_num
    have hpi_ratio : Real.pi ^ ((5 : ℝ) / 2) / Real.pi ^ ((3 : ℝ) / 2) = Real.pi := by
      rw [← Real.rpow_sub hpi]
      norm_num
    have hsqrt_rat : Real.sqrt δ₂ / Real.sqrt (γ₁ + δ₂) = Real.sqrt (1 / (γ₁ / δ₂ + 1)) := by
      rw [← Real.sqrt_div (le_of_lt hδ₂)]
      congr 1
      field_simp [ne_of_gt hδ₂]
    rw [Real.div_rpow (le_of_lt hδ₂) (le_of_lt hpi), hδ32]
    have hpi32_ne : Real.pi ^ ((3 : ℝ) / 2) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos hpi _)
    have hsqrt_sum_ne : Real.sqrt (γ₁ + δ₂) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hsum)
    calc
      δ₂ * Real.sqrt δ₂ / Real.pi ^ ((3 : ℝ) / 2) *
          (2 * Real.pi ^ ((5 : ℝ) / 2) / (γ₁ * δ₂ * Real.sqrt (γ₁ + δ₂)))
          = (2 * (Real.pi ^ ((5 : ℝ) / 2) / Real.pi ^ ((3 : ℝ) / 2)) / γ₁) *
              (Real.sqrt δ₂ / Real.sqrt (γ₁ + δ₂)) := by
              field_simp [hpi32_ne, ne_of_gt hγ₁, ne_of_gt hδ₂, hsqrt_sum_ne]
      _ = (2 * Real.pi / γ₁) * Real.sqrt (1 / (γ₁ / δ₂ + 1)) := by
            rw [hpi_ratio, hsqrt_rat]
  refine Tendsto.congr' (hrew.mono fun _ h => h.symm) ?_
  have hinv : Tendsto (fun δ₂ : ℝ => γ₁ / δ₂) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop tendsto_id
  have hden : Tendsto (fun δ₂ : ℝ => γ₁ / δ₂ + 1) atTop (𝓝 (0 + 1)) :=
    hinv.add tendsto_const_nhds
  have hfrac : Tendsto (fun δ₂ : ℝ => 1 / (γ₁ / δ₂ + 1)) atTop (𝓝 1) := by
    have hq : Tendsto (fun δ₂ : ℝ => (1 : ℝ) / (γ₁ / δ₂ + 1)) atTop (𝓝 (1 / (0 + 1))) :=
      tendsto_const_nhds.div hden (by norm_num)
    simpa using hq
  have hsq : Tendsto (fun δ₂ : ℝ => Real.sqrt (1 / (γ₁ / δ₂ + 1))) atTop (𝓝 (Real.sqrt 1)) :=
    Real.continuous_sqrt.continuousAt.tendsto.comp hfrac
  have hmul : Tendsto (fun δ₂ : ℝ => (2 * Real.pi / γ₁) * Real.sqrt (1 / (γ₁ / δ₂ + 1)))
      atTop (𝓝 ((2 * Real.pi / γ₁) * Real.sqrt 1)) :=
    tendsto_const_nhds.mul hsq
  simpa using hmul

-- ============================================================================
-- 4.3.1 Overlap Integral (k ≥ 1 Derivatives Vanish Under Integration)
-- ============================================================================

/-- Every `k`-th `x`-derivative of `exp(-γ (x - X)^2)` is integrable on `ℝ` for `γ > 0`.
    In fact, it is a finite linear combination of `(x - X)^m exp(-γ (x - X)^2)`. -/
theorem integrable_pow_mul_gauss1d {γ : ℝ} (hγ : 0 < γ) (X : ℝ) (m : ℕ) :
    Integrable (fun x : ℝ => (x - X) ^ m * gauss1d γ x X) := by
  have h0 : Integrable (fun u : ℝ => u ^ m * Real.exp (-γ * u ^ 2)) := by
    -- Compare |u|^m exp(-γ u^2) ≤ C exp(-(γ/2) u^2)
    have hhalf : 0 < γ / 2 := by linarith
    have hint_half : Integrable (fun u : ℝ => Real.exp (-(γ / 2) * u ^ 2)) :=
      integrable_exp_neg_mul_sq hhalf
    -- Use that u^m exp(-(γ/2) u^2) → 0 as |u| → ∞, hence is bounded on ℝ
    have hcont : Continuous (fun u : ℝ => u ^ m * Real.exp (-(γ / 2) * u ^ 2)) := by fun_prop
    have htend_top : Tendsto (fun u : ℝ => u ^ m * Real.exp (-(γ / 2) * u ^ 2)) atTop (𝓝 0) := by
      have h1 : Tendsto (fun u : ℝ => (γ / 2) * u ^ 2) atTop atTop :=
        Filter.Tendsto.const_mul_atTop hhalf (tendsto_pow_atTop two_ne_zero)
      have h2 := (Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero m).comp h1
      -- Bound |u^m exp(-(γ/2) u^2)| via u ≤ u^2 for u ≥ 1
      refine squeeze_zero_norm' ?_ (by simpa using h2.const_mul ((2 / γ) ^ m))
      filter_upwards [eventually_ge_atTop (1 : ℝ)] with u hu
      have hu0 : 0 ≤ u := by linarith
      have hu_le : u ≤ u ^ 2 := by nlinarith
      rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
      have hpow : u ^ m ≤ (u ^ 2) ^ m := pow_le_pow_left₀ hu0 hu_le m
      have hexp_nn : 0 ≤ Real.exp (-((γ / 2) * u ^ 2)) := (Real.exp_pos _).le
      have hrew : -((γ / 2) * u ^ 2) = -(γ / 2) * u ^ 2 := by ring
      rw [← hrew]
      have hmul : (2 / γ) ^ m * (((γ / 2) * u ^ 2) ^ m * Real.exp (-((γ / 2) * u ^ 2))) =
          (u ^ 2) ^ m * Real.exp (-((γ / 2) * u ^ 2)) := by
        rw [← mul_assoc, ← mul_pow]
        have hcancel : (2 / γ) * ((γ / 2) * u ^ 2) = u ^ 2 := by field_simp [ne_of_gt hγ]
        rw [hcancel]
      rw [hmul]
      exact mul_le_mul_of_nonneg_right hpow hexp_nn
    have hlim_neg : Tendsto (fun u : ℝ => (-u) ^ m * Real.exp (-(γ / 2) * (-u) ^ 2)) atTop (𝓝 0) := by
      have : (fun u : ℝ => (-u) ^ m * Real.exp (-(γ / 2) * (-u) ^ 2)) =
          fun u => (-1 : ℝ) ^ m * (u ^ m * Real.exp (-(γ / 2) * u ^ 2)) := by
        funext u; simp only [neg_sq]; rw [neg_eq_neg_one_mul, mul_pow]; ring
      rw [this]
      simpa using htend_top.const_mul ((-1 : ℝ) ^ m)
    have hbdd : ∃ C : ℝ, ∀ u : ℝ, ‖u ^ m * Real.exp (-(γ / 2) * u ^ 2)‖ ≤ C := by
      obtain ⟨R₁, hR₁⟩ := (Metric.tendsto_atTop.mp htend_top 1 zero_lt_one)
      obtain ⟨R₂, hR₂⟩ := (Metric.tendsto_atTop.mp hlim_neg 1 zero_lt_one)
      let a := min (-R₂) 0
      let b := max R₁ 0
      have hcomp_bdd := isCompact_Icc.exists_bound_of_continuousOn
        (s := Set.Icc a b) hcont.continuousOn
      obtain ⟨M, hM⟩ := hcomp_bdd
      refine ⟨max M 1, fun u => ?_⟩
      by_cases h1 : u ≥ R₁
      · exact le_trans (le_of_lt (by simpa [Real.dist_eq] using hR₁ u h1)) (le_max_right M 1)
      · by_cases h2 : u ≤ -R₂
        · have hneg_ge : -u ≥ R₂ := by linarith
          have hdist := hR₂ (-u) hneg_ge
          simp only [Real.dist_eq, sub_zero, neg_neg] at hdist
          exact le_trans (le_of_lt hdist) (le_max_right M 1)
        · push Not at h1 h2
          have hmem : u ∈ Set.Icc a b := ⟨le_trans (min_le_left (-R₂) 0) (le_of_lt h2),
            le_trans (le_of_lt h1) (le_max_left R₁ 0)⟩
          exact le_trans (hM u hmem) (le_max_left M 1)
    obtain ⟨C, hC⟩ := hbdd
    refine (hint_half.const_mul (max C 0)).mono'
      (((continuous_pow m).mul
        (Real.continuous_exp.comp (continuous_const.mul (continuous_pow 2)))).aestronglyMeasurable)
      (Filter.Eventually.of_forall fun u => ?_)
    have hsplit : u ^ m * Real.exp (-γ * u ^ 2) =
        (u ^ m * Real.exp (-(γ / 2) * u ^ 2)) * Real.exp (-(γ / 2) * u ^ 2) := by
      rw [mul_assoc, ← Real.exp_add]
      congr 2; ring
    rw [hsplit, norm_mul, Real.norm_of_nonneg (Real.exp_pos _).le]
    exact mul_le_mul_of_nonneg_right (le_trans (hC u) (le_max_left C 0)) (Real.exp_pos _).le
  have hshift := h0.comp_sub_right X
  simpa [gauss1d] using hshift

/-- Helper: finite sums of integrable functions are integrable. -/
private theorem integrable_finset_sum_aux {ι : Type*} (s : Finset ι) (F : ι → ℝ → ℝ)
    (hF : ∀ i ∈ s, Integrable (F i)) : Integrable (fun x => ∑ i ∈ s, F i x) := by
  classical
  induction s using Finset.induction with
  | empty => simp
  | insert a s ha ih =>
      have h1 : Integrable (F a) := hF a (Finset.mem_insert_self a s)
      have h2 : Integrable (fun x => ∑ i ∈ s, F i x) :=
        ih fun i hi => hF i (Finset.mem_insert_of_mem hi)
      have hadd : Integrable (fun x => F a x + ∑ i ∈ s, F i x) := h1.add h2
      simpa [Finset.sum_insert ha] using hadd

/-- Helper: integral of a finite sum equals sum of integrals. -/
private theorem integral_finset_sum_aux {ι : Type*} (s : Finset ι) (F : ι → ℝ → ℝ)
    (hF : ∀ i ∈ s, Integrable (F i)) :
    (∫ x : ℝ, ∑ i ∈ s, F i x) = ∑ i ∈ s, ∫ x : ℝ, F i x := by
  classical
  induction s using Finset.induction with
  | empty => simp
  | insert a s ha ih =>
      have h1 : Integrable (F a) := hF a (Finset.mem_insert_self a s)
      have h2 : Integrable (fun x => ∑ i ∈ s, F i x) :=
        integrable_finset_sum_aux s F fun i hi => hF i (Finset.mem_insert_of_mem hi)
      simp_rw [Finset.sum_insert ha]
      rw [MeasureTheory.integral_add h1 h2, ih fun i hi => hF i (Finset.mem_insert_of_mem hi)]

/-- Every `k`-th `x`-derivative of `gauss1d γ x X` is integrable on `ℝ` for `γ > 0`. -/
theorem integrable_iteratedDeriv_gauss1d_x {γ : ℝ} (hγ : 0 < γ) (X : ℝ) :
    ∀ k : ℕ, Integrable (fun x : ℝ => iteratedDeriv k (fun u => gauss1d γ u X) x) := by
  suffices h : ∀ k : ℕ, ∃ (N : ℕ) (c : ℕ → ℝ),
      ∀ x : ℝ, iteratedDeriv k (fun u => gauss1d γ u X) x =
        ∑ m ∈ Finset.range N, c m * ((x - X) ^ m * gauss1d γ x X) by
    intro k
    obtain ⟨N, c, hc⟩ := h k
    have hfun : (fun x : ℝ => iteratedDeriv k (fun u => gauss1d γ u X) x) =
        fun x => ∑ m ∈ Finset.range N, c m * ((x - X) ^ m * gauss1d γ x X) := funext hc
    rw [hfun]
    exact integrable_finset_sum_aux _ _ fun m _ => (integrable_pow_mul_gauss1d hγ X m).const_mul (c m)
  intro k
  induction k with
  | zero =>
      refine ⟨1, fun _ => 1, fun x => ?_⟩
      simp [iteratedDeriv_zero]
  | succ k ih =>
      obtain ⟨N, c, hc⟩ := ih
      refine ⟨N + 2, fun j =>
        ((j + 1 : ℕ) : ℝ) * (if j + 1 < N then c (j + 1) else 0)
        + (if j = 0 then 0 else -2 * γ * (if j - 1 < N then c (j - 1) else 0)),
        fun x => ?_⟩
      have hfun : iteratedDeriv k (fun u => gauss1d γ u X) =
          fun u => ∑ m ∈ Finset.range N, c m * ((u - X) ^ m * gauss1d γ u X) := funext hc
      rw [iteratedDeriv_succ, hfun]
      have hd : ∀ m ∈ Finset.range N,
          HasDerivAt (fun u : ℝ => c m * ((u - X) ^ m * gauss1d γ u X))
            (c m * ((if m = 0 then 0 else (m : ℝ) * ((x - X) ^ (m - 1) * gauss1d γ x X))
                    + (-2 * γ) * ((x - X) ^ (m + 1) * gauss1d γ x X))) x := by
        intro m _
        have hsub : HasDerivAt (fun u : ℝ => u - X) 1 x := by
          simpa using (hasDerivAt_id' x).fun_sub (hasDerivAt_const x X)
        have hpow : HasDerivAt (fun u : ℝ => (u - X) ^ m)
            (if m = 0 then 0 else (m : ℝ) * (x - X) ^ (m - 1)) x := by
          cases m with
          | zero => simpa using hasDerivAt_const x (1 : ℝ)
          | succ m' =>
              have hp : HasDerivAt (fun u : ℝ => (u - X) ^ (m' + 1))
                  (((m' + 1 : ℕ) : ℝ) * (x - X) ^ m' * 1) x := hsub.fun_pow (m' + 1)
              simpa using hp
        have hg : HasDerivAt (fun u : ℝ => gauss1d γ u X) (-2 * γ * (x - X) * gauss1d γ x X) x := by
          unfold gauss1d
          have hsq : HasDerivAt (fun u : ℝ => (u - X) ^ 2) (2 * (x - X) ^ (2 - 1) * 1) x :=
            hsub.fun_pow 2
          have h1 := (hsq.const_mul (-γ)).exp
          convert h1 using 1
          ring
        have hmul := (hpow.fun_mul hg).const_mul (c m)
        convert hmul using 1
        cases m with
        | zero => simp only [↓reduceIte, zero_mul, zero_add, pow_zero, one_mul, zero_add, pow_one]; ring
        | succ m' => simp only [Nat.succ_ne_zero, ↓reduceIte, Nat.add_sub_cancel, pow_succ]; ring
      rw [(HasDerivAt.fun_sum hd).deriv]
      have hsplit :
          (∑ m ∈ Finset.range N,
            c m * ((if m = 0 then 0 else (m : ℝ) * ((x - X) ^ (m - 1) * gauss1d γ x X))
                    + (-2 * γ) * ((x - X) ^ (m + 1) * gauss1d γ x X))) =
          (∑ m ∈ Finset.range N,
            if m = 0 then 0 else (m : ℝ) * c m * ((x - X) ^ (m - 1) * gauss1d γ x X))
          + (∑ m ∈ Finset.range N,
            (-2 * γ * c m) * ((x - X) ^ (m + 1) * gauss1d γ x X)) := by
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun m _ => by split_ifs <;> ring
      rw [hsplit]
      have hrhs :
          (∑ j ∈ Finset.range (N + 2),
            (((j + 1 : ℕ) : ℝ) * (if j + 1 < N then c (j + 1) else 0)
             + (if j = 0 then 0 else -2 * γ * (if j - 1 < N then c (j - 1) else 0))) *
              ((x - X) ^ j * gauss1d γ x X)) =
          (∑ j ∈ Finset.range (N + 2),
            ((j + 1 : ℕ) : ℝ) * (if j + 1 < N then c (j + 1) else 0) *
              ((x - X) ^ j * gauss1d γ x X))
          + (∑ j ∈ Finset.range (N + 2),
            (if j = 0 then 0 else -2 * γ * (if j - 1 < N then c (j - 1) else 0)) *
              ((x - X) ^ j * gauss1d γ x X)) := by
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun j _ => by ring
      rw [hrhs]
      congr 1
      · cases N with
        | zero => simp
        | succ N' =>
            rw [Finset.sum_range_succ' (n := N')]
            simp only [↓reduceIte, add_zero, Nat.add_sub_cancel]
            rw [Finset.sum_range_succ (n := N' + 2), Finset.sum_range_succ (n := N' + 1),
                Finset.sum_range_succ (n := N')]
            have h1 : ¬ (N' + 2 + 1 < N' + 1) := by omega
            have h2 : ¬ (N' + 1 + 1 < N' + 1) := by omega
            have h3 : ¬ (N' + 1 < N' + 1) := by omega
            simp only [h1, h2, h3, ↓reduceIte, mul_zero, zero_mul, add_zero]
            refine Finset.sum_congr rfl fun j hj => ?_
            have hj' : j + 1 < N' + 1 := by
              have := Finset.mem_range.mp hj
              omega
            simp only [hj', Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceIte]
      · rw [Finset.sum_range_succ' (n := N + 1)]
        simp only [↓reduceIte, zero_mul, add_zero, Nat.add_sub_cancel]
        rw [Finset.sum_range_succ (n := N)]
        have hnot : ¬ (N < N) := by omega
        simp only [hnot, Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceIte, mul_zero,
          zero_mul, add_zero]
        refine Finset.sum_congr rfl fun m hm => ?_
        have hm' : m < N := Finset.mem_range.mp hm
        simp only [hm', ↓reduceIte]

/-- **1e Overlap Integral Vanishing for `k ≥ 1` (Section 4.3.1, Eq. `eq:ovl_1d_kill`):**
    `∫_{-∞}^{∞} ∂^k/∂X^k exp(-γ (x - X)^2) dx = √(π / γ)` if `k = 0`, and `0` if `k ≥ 1`. -/
theorem overlap_1d_deriv_kill {γ : ℝ} (hγ : 0 < γ) (X : ℝ) (k : ℕ) :
    (∫ x : ℝ, iteratedDeriv k (fun t => gauss1d γ x t) X) =
      if k = 0 then Real.sqrt (Real.pi / γ) else 0 := by
  cases k with
  | zero =>
      simp only [↓reduceIte, iteratedDeriv_zero]
      exact integral_gaussian_shifted γ X
  | succ k =>
      simp only [Nat.succ_ne_zero, ↓reduceIte]
      have hrew : (fun x : ℝ => iteratedDeriv (k + 1) (fun t => gauss1d γ x t) X) =
          fun x => (-1 : ℝ) ^ (k + 1) * iteratedDeriv (k + 1) (fun u => gauss1d γ u X) x := by
        funext x
        exact iteratedDeriv_gauss1d_X_eq_neg_x γ x X (k + 1)
      rw [hrew, MeasureTheory.integral_const_mul]
      have hzero : ∫ x : ℝ, iteratedDeriv (k + 1) (fun u => gauss1d γ u X) x = 0 := by
        have hderiv : ∀ x : ℝ, HasDerivAt (iteratedDeriv k (fun u => gauss1d γ u X))
            (iteratedDeriv (k + 1) (fun u => gauss1d γ u X) x) x := by
          intro x
          rw [iteratedDeriv_succ]
          exact (differentiableAt_iteratedDeriv_infty (contDiff_gauss1d_x γ X) k x).hasDerivAt
        exact MeasureTheory.integral_eq_zero_of_hasDerivAt_of_integrable
          hderiv (integrable_iteratedDeriv_gauss1d_x hγ X (k + 1))
          (integrable_iteratedDeriv_gauss1d_x hγ X k)
      rw [hzero, mul_zero]

/-- **1e Overlap Integral equals `√(π / γ) * q_0` (Eq. `eq:ovl_final`):**
    Integrating a 1D GLAD polynomial representation over `x ∈ (-∞, ∞)` leaves only `k = 0`. -/
theorem overlap_1d_eq_q0 {γ : ℝ} (hγ : 0 < γ) (X Xa Xb : ℝ) (la lb : ℕ) :
    (∫ x : ℝ, (x - Xa) ^ la * (x - Xb) ^ lb * gauss1d γ x X) =
      Real.sqrt (Real.pi / γ) * gladPoly la lb (X - Xa) (X - Xb) (1 / (2 * γ)) 0 := by
  have hrep : (fun x : ℝ => (x - Xa) ^ la * (x - Xb) ^ lb * gauss1d γ x X) =
      fun x => ∑ k ∈ Finset.range (la + lb + 1),
        gladPoly la lb (X - Xa) (X - Xb) (1 / (2 * γ)) k *
          iteratedDeriv k (fun t => gauss1d γ x t) X := by
    funext x
    exact gladPoly_sound γ x X Xa Xb (ne_of_gt hγ) la lb
  rw [hrep]
  have hint : ∀ k ∈ Finset.range (la + lb + 1),
      Integrable (fun x : ℝ => gladPoly la lb (X - Xa) (X - Xb) (1 / (2 * γ)) k *
        iteratedDeriv k (fun t => gauss1d γ x t) X) := by
    intro k _
    simp_rw [iteratedDeriv_gauss1d_X_eq_neg_x γ _ X k]
    exact ((integrable_iteratedDeriv_gauss1d_x hγ X k).const_mul _).const_mul _
  rw [integral_finset_sum_aux _ _ hint]
  simp_rw [MeasureTheory.integral_const_mul, overlap_1d_deriv_kill hγ X]
  rw [Finset.sum_range_succ']
  simp only [Nat.succ_ne_zero, ↓reduceIte, mul_zero, Finset.sum_const_zero, zero_add]
  ring

-- ============================================================================
-- 4.3.3 Kinetic Energy Integral
-- ============================================================================

/-- 1D primitive Cartesian Gaussian `φ_n(x) = (x - X_a)^n exp(-δ_a (x - X_a)^2)`. -/
noncomputable def prim1d (δa Xa : ℝ) (n : ℕ) (x : ℝ) : ℝ :=
  (x - Xa) ^ n * Real.exp (-δa * (x - Xa) ^ 2)

/-- **1D Kinetic Operator Identity (Section 4.3.3):**
    `-1/2 * d^2/dx^2 [φ_n(x)] = δ_a (2n + 1) φ_n(x) - 2 δ_a^2 φ_{n+2}(x) - (1/2) n(n-1) φ_{n-2}(x)`. -/
theorem kinetic_1d_deriv2 (δa Xa x : ℝ) (n : ℕ) :
    -(1 / 2 : ℝ) * iteratedDeriv 2 (prim1d δa Xa n) x =
      δa * ((2 * n + 1 : ℕ) : ℝ) * prim1d δa Xa n x
      - 2 * δa ^ 2 * prim1d δa Xa (n + 2) x
      - (1 / 2 : ℝ) * (n : ℝ) * ((n : ℝ) - 1) * prim1d δa Xa (n - 2) x := by
  have hdiff_prim : ∀ (m : ℕ) (u : ℝ), HasDerivAt (prim1d δa Xa m)
      ((if m = 0 then 0 else (m : ℝ) * prim1d δa Xa (m - 1) u)
        - 2 * δa * prim1d δa Xa (m + 1) u) u := by
    intro m u
    unfold prim1d
    have hsub : HasDerivAt (fun t : ℝ => t - Xa) 1 u := by
      simpa using (hasDerivAt_id' u).fun_sub (hasDerivAt_const u Xa)
    have hpow : HasDerivAt (fun t : ℝ => (t - Xa) ^ m)
        (if m = 0 then 0 else (m : ℝ) * (u - Xa) ^ (m - 1)) u := by
      cases m with
      | zero => simpa using hasDerivAt_const u (1 : ℝ)
      | succ m' =>
          have hp : HasDerivAt (fun t : ℝ => (t - Xa) ^ (m' + 1))
              (((m' + 1 : ℕ) : ℝ) * (u - Xa) ^ m' * 1) u := hsub.fun_pow (m' + 1)
          simpa using hp
    have hexp : HasDerivAt (fun t : ℝ => Real.exp (-δa * (t - Xa) ^ 2))
        (-2 * δa * (u - Xa) * Real.exp (-δa * (u - Xa) ^ 2)) u := by
      have hsq : HasDerivAt (fun t : ℝ => (t - Xa) ^ 2) (2 * (u - Xa) ^ (2 - 1) * 1) u :=
        hsub.fun_pow 2
      have h1 := (hsq.const_mul (-δa)).exp
      convert h1 using 1
      ring
    convert hpow.fun_mul hexp using 1
    cases m with
    | zero => simp [pow_succ]; ring
    | succ m' => simp [pow_succ]; ring
  have h2_eq : iteratedDeriv 2 (prim1d δa Xa n) x = deriv (deriv (prim1d δa Xa n)) x := by
    rw [iteratedDeriv_succ, iteratedDeriv_succ, iteratedDeriv_zero]
  have hd1_eq : deriv (prim1d δa Xa n) =
      fun u => (if n = 0 then 0 else (n : ℝ) * prim1d δa Xa (n - 1) u)
        - 2 * δa * prim1d δa Xa (n + 1) u :=
    funext fun u => (hdiff_prim n u).deriv
  rw [h2_eq, hd1_eq]
  have hterm2 := (hdiff_prim (n + 1) x).const_mul (2 * δa)
  cases n with
  | zero =>
      simp only [↓reduceIte, Nat.cast_zero, zero_add]
      have hzero : HasDerivAt (fun _ : ℝ => (0 : ℝ)) 0 x := hasDerivAt_const x 0
      rw [(hzero.fun_sub hterm2).deriv]
      simp [prim1d]
      ring
  | succ n' =>
      cases n' with
      | zero =>
          simp only [Nat.succ_ne_zero, ↓reduceIte, Nat.add_sub_cancel]
          have hterm1 := (hdiff_prim 0 x).const_mul (((0 + 1 : ℕ) : ℝ))
          rw [(hterm1.fun_sub hterm2).deriv]
          simp only [↓reduceIte, Nat.succ_ne_zero, Nat.add_sub_cancel, zero_add]
          push_cast
          ring
      | succ n'' =>
          have hterm1 := (hdiff_prim (n'' + 1) x).const_mul (((n'' + 1 + 1 : ℕ) : ℝ))
          simp only [Nat.succ_ne_zero, ↓reduceIte, Nat.add_sub_cancel]
          rw [(hterm1.fun_sub hterm2).deriv]
          simp only [Nat.succ_ne_zero, ↓reduceIte, Nat.add_sub_cancel]
          have hsub2 : n'' + 1 + 1 - 2 = n'' := by omega
          rw [hsub2]
          push_cast
          ring

/-- **3D Kinetic Diagonal Coefficient:** `(2 l_a + 1) + (2 m_a + 1) + (2 n_a + 1) = 2(l_a + m_a + n_a) + 3`. -/
theorem kinetic_3d_mid_factor (la ma na : ℕ) :
    (2 * la + 1) + (2 * ma + 1) + (2 * na + 1) = 2 * (la + ma + na) + 3 := by
  omega

-- ============================================================================
-- 4.3.4 End-to-End Hand Calculation: ⟨p_x | r_C^{-1} | s⟩
-- ============================================================================

/-- **End-to-end verification of `⟨p_x | r_C^{-1} | s⟩` (Section 4.3.4):**
    Applying GLAD (`la = 1, lb = 0`) → GINTA → Boys contraction to `V_{00}(s) = (2π/γ) F_0(γ s^2)`
    reproduces `(2π/γ) * [(X_ab - X_a) F_0(γ s^2) - (X_ab - X_C) F_1(γ s^2)]`. -/
theorem nuc_px_s_formula {γ : ℝ} (hγ : γ ≠ 0) (Xab Xa XC sy sz : ℝ) :
    let sx := Xab - XC
    let s2 := sx ^ 2 + sy ^ 2 + sz ^ 2
    let qx := gladPoly 1 0 (Xab - Xa) 0 (1 / (2 * γ))
    (2 * Real.pi / γ) *
      (∑ k ∈ Finset.range 2,
        gintaH qx 1 sx k * ((-2 * γ) ^ k * boys k (γ * s2))) =
    (2 * Real.pi / γ) * ((Xab - Xa) * boys 0 (γ * s2) - (Xab - XC) * boys 1 (γ * s2)) := by
  intro sx s2 qx
  congr 1
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add]
  have h0 : gintaH qx 1 sx 0 = Xab - Xa := by
    simp [gintaH, qx, gladPoly, gladStep, sasakiA, Finset.sum_range_succ]
  have h1 : gintaH qx 1 sx 1 = sx / (2 * γ) := by
    simp [gintaH, qx, gladPoly, gladStep, sasakiA, Finset.sum_range_succ]
    ring
  rw [h0, h1]
  simp only [pow_zero, pow_one, one_mul]
  dsimp [sx]
  field_simp [hγ]
  ring

-- ============================================================================
-- 4.3.5 Exact Poisson Identity via GINTA + Boys Downward Recurrence
-- ============================================================================

/-- **Exact Poisson Identity for `V_{00}(s) = (2π / γ) F_0(γ s^2)` (Section 4.3.5):**
    `(∂²/∂s_x² + ∂²/∂s_y² + ∂²/∂s_z²) [(2π / γ) F_0(γ (s_x² + s_y² + s_z²))]`
    `= -4π exp(-γ (s_x² + s_y² + s_z²))` for every `γ ≠ 0` and `(s_x, s_y, s_z) ∈ ℝ³`. -/
theorem poisson_V00_eq {γ : ℝ} (hγ : γ ≠ 0) (sx sy sz : ℝ) :
    let V00 : ℝ → ℝ → ℝ → ℝ := fun x y z =>
      (2 * Real.pi / γ) * boys 0 (γ * (x ^ 2 + y ^ 2 + z ^ 2))
    iteratedDeriv 2 (fun x => V00 x sy sz) sx +
    iteratedDeriv 2 (fun y => V00 sx y sz) sy +
    iteratedDeriv 2 (fun z => V00 sx sy z) sz =
      -4 * Real.pi * Real.exp (-γ * (sx ^ 2 + sy ^ 2 + sz ^ 2)) := by
  intro V00
  let f : ℝ → ℝ := fun u => boys 0 (γ * u)
  have hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f := by
    dsimp [f]
    exact (contDiff_boys 0).comp (contDiff_const.mul contDiff_id)
  -- Helper: ∂²/∂t² [f(t^2 + c)] = -2γ F_1(γ(t^2+c)) + 4 γ^2 t^2 F_2(γ(t^2+c))
  have haxis : ∀ t c : ℝ,
      iteratedDeriv 2 (fun u => f (u ^ 2 + c)) t =
        (-2 * γ) * boys 1 (γ * (t ^ 2 + c)) + (4 * γ ^ 2 * t ^ 2) * boys 2 (γ * (t ^ 2 + c)) := by
    intro t c
    rw [ginta_power_1d hf c 2 t]
    have hdiv : 2 / 2 = 1 := by norm_num
    rw [hdiv, Finset.sum_range_succ, Finset.sum_range_succ, Finset.sum_range_zero, zero_add]
    have hA20 : sasakiA 2 0 = 1 := rfl
    have hA21 : sasakiA 2 1 = 1 := rfl
    simp only [hA20, hA21, Nat.cast_one, one_mul, Nat.sub_zero, Nat.reduceMul, Nat.reduceSub,
      pow_zero]
    have hD1 := boys_Ds_action γ 1 (t ^ 2 + c)
    have hD2 := boys_Ds_action γ 2 (t ^ 2 + c)
    dsimp [f]
    calc
      t ^ 2 * (2 : ℝ) ^ 2 * iteratedDeriv 2 (fun u => boys 0 (γ * u)) (t ^ 2 + c) +
          (2 : ℝ) ^ 1 * iteratedDeriv 1 (fun u => boys 0 (γ * u)) (t ^ 2 + c)
          = t ^ 2 * ((2 : ℝ) ^ 2 * iteratedDeriv 2 (fun u => boys 0 (γ * u)) (t ^ 2 + c)) +
              ((2 : ℝ) ^ 1 * iteratedDeriv 1 (fun u => boys 0 (γ * u)) (t ^ 2 + c)) := by ring
      _ = t ^ 2 * ((-2 * γ) ^ 2 * boys 2 (γ * (t ^ 2 + c))) +
            ((-2 * γ) ^ 1 * boys 1 (γ * (t ^ 2 + c))) := by rw [hD2, hD1]
      _ = (-2 * γ) * boys 1 (γ * (t ^ 2 + c)) +
            (4 * γ ^ 2 * t ^ 2) * boys 2 (γ * (t ^ 2 + c)) := by ring
  -- Evaluate each of the three second partial derivatives
  have hx : iteratedDeriv 2 (fun x => V00 x sy sz) sx =
      (2 * Real.pi / γ) *
        ((-2 * γ) * boys 1 (γ * (sx ^ 2 + sy ^ 2 + sz ^ 2)) +
          (4 * γ ^ 2 * sx ^ 2) * boys 2 (γ * (sx ^ 2 + sy ^ 2 + sz ^ 2))) := by
    dsimp [V00]
    rw [iteratedDeriv_const_mul_field]
    congr 1
    have hrew : (fun x : ℝ => boys 0 (γ * (x ^ 2 + sy ^ 2 + sz ^ 2))) =
        fun x => f (x ^ 2 + (sy ^ 2 + sz ^ 2)) := by
      funext x; dsimp [f]; congr 2; ring
    rw [hrew, haxis sx (sy ^ 2 + sz ^ 2)]
    have : sx ^ 2 + (sy ^ 2 + sz ^ 2) = sx ^ 2 + sy ^ 2 + sz ^ 2 := by ring
    rw [this]
  have hy : iteratedDeriv 2 (fun y => V00 sx y sz) sy =
      (2 * Real.pi / γ) *
        ((-2 * γ) * boys 1 (γ * (sx ^ 2 + sy ^ 2 + sz ^ 2)) +
          (4 * γ ^ 2 * sy ^ 2) * boys 2 (γ * (sx ^ 2 + sy ^ 2 + sz ^ 2))) := by
    dsimp [V00]
    rw [iteratedDeriv_const_mul_field]
    congr 1
    have hrew : (fun y : ℝ => boys 0 (γ * (sx ^ 2 + y ^ 2 + sz ^ 2))) =
        fun y => f (y ^ 2 + (sx ^ 2 + sz ^ 2)) := by
      funext y; dsimp [f]; congr 2; ring
    rw [hrew, haxis sy (sx ^ 2 + sz ^ 2)]
    have : sy ^ 2 + (sx ^ 2 + sz ^ 2) = sx ^ 2 + sy ^ 2 + sz ^ 2 := by ring
    rw [this]
  have hz : iteratedDeriv 2 (fun z => V00 sx sy z) sz =
      (2 * Real.pi / γ) *
        ((-2 * γ) * boys 1 (γ * (sx ^ 2 + sy ^ 2 + sz ^ 2)) +
          (4 * γ ^ 2 * sz ^ 2) * boys 2 (γ * (sx ^ 2 + sy ^ 2 + sz ^ 2))) := by
    dsimp [V00]
    rw [iteratedDeriv_const_mul_field]
    congr 1
    have hrew : (fun z : ℝ => boys 0 (γ * (sx ^ 2 + sy ^ 2 + z ^ 2))) =
        fun z => f (z ^ 2 + (sx ^ 2 + sy ^ 2)) := by
      funext z; dsimp [f]; congr 2; ring
    rw [hrew, haxis sz (sx ^ 2 + sy ^ 2)]
    have : sz ^ 2 + (sx ^ 2 + sy ^ 2) = sx ^ 2 + sy ^ 2 + sz ^ 2 := by ring
    rw [this]
  -- Combine with the Boys downward recurrence for k = 2: 3 F_1(T) = 2 T F_2(T) + exp(-T)
  let T := γ * (sx ^ 2 + sy ^ 2 + sz ^ 2)
  have hrec := boys_recurrence 2 (by omega) T
  have h3F1 : 3 * boys 1 T = 2 * T * boys 2 T + Real.exp (-T) := by
    simpa [Nat.cast_ofNat] using hrec
  rw [hx, hy, hz]
  have hT_eq : -γ * (sx ^ 2 + sy ^ 2 + sz ^ 2) = -T := by dsimp [T]; ring
  rw [hT_eq]
  calc
    (2 * Real.pi / γ) * ((-2 * γ) * boys 1 T + 4 * γ ^ 2 * sx ^ 2 * boys 2 T) +
      (2 * Real.pi / γ) * ((-2 * γ) * boys 1 T + 4 * γ ^ 2 * sy ^ 2 * boys 2 T) +
      (2 * Real.pi / γ) * ((-2 * γ) * boys 1 T + 4 * γ ^ 2 * sz ^ 2 * boys 2 T)
        = 4 * Real.pi * (-3 * boys 1 T + 2 * T * boys 2 T) := by
            dsimp [T]
            field_simp [hγ]
            ring
    _ = 4 * Real.pi * (-(Real.exp (-T))) := by
            congr 1
            linarith
    _ = -4 * Real.pi * Real.exp (-T) := by ring

end GintFormal
