import GintFormal.Prelude

/-!
# Section 3.4: Boys Function `F_ν(T)` — Calculus, `D_s^k` Action, and Recurrences

Complete formalization of:
1. Definition `boys ν T = ∫ t in 0..1, t^{2ν} exp(-T t^2)`.
2. Special value `F_ν(0) = 1 / (2ν + 1)` and positivity/bounds for `T ≥ 0`.
3. Differentiation under the integral sign: `d/dT F_ν(T) = -F_{ν+1}(T)` for all `T ∈ ℝ`,
   smoothness `C^∞`, and `d^j/dT^j F_ν(T) = (-1)^j F_{ν+j}(T)`.
4. Action of Sasaki's radial operator `D_s^k`: `2^k d^k/du^k [F_0(μ u)] = (-2μ)^k F_k(μ u)`.
5. Integration-by-parts recurrence: `(2k - 1) F_{k-1}(T) = 2 T F_k(T) + exp(-T)` (`k ≥ 1`),
   giving both the downward and upward recurrences used in `gint_boys.c`.
-/

open MeasureTheory Real intervalIntegral Set

namespace GintFormal

/-- **Boys function** of order `ν : ℕ` and argument `T : ℝ`:
    `F_ν(T) = ∫_0^1 t^{2ν} exp(-T t^2) dt`. -/
noncomputable def boys (ν : ℕ) (T : ℝ) : ℝ :=
  ∫ t in (0 : ℝ)..1, t ^ (2 * ν) * Real.exp (-T * t ^ 2)

/-- Equivalent set-integral representation on `Ioc 0 1` (used for parametric differentiation). -/
theorem boys_eq_setIntegral (ν : ℕ) (T : ℝ) :
    boys ν T = ∫ t in Set.Ioc (0 : ℝ) 1, t ^ (2 * ν) * Real.exp (-T * t ^ 2) := by
  unfold boys
  rw [intervalIntegral.integral_of_le (by norm_num : (0 : ℝ) ≤ 1)]

/-- **Value at `T = 0`:** `F_ν(0) = 1 / (2ν + 1)`. -/
theorem boys_zero (ν : ℕ) : boys ν 0 = 1 / ((2 * ν + 1 : ℕ) : ℝ) := by
  unfold boys
  simp only [neg_zero, zero_mul, Real.exp_zero, mul_one]
  rw [integral_pow]
  simp [one_pow]

/-- **Non-negativity:** `0 ≤ F_ν(T)` for all `ν` and `T`. -/
theorem boys_nonneg (ν : ℕ) (T : ℝ) : 0 ≤ boys ν T := by
  unfold boys
  refine intervalIntegral.integral_nonneg (by norm_num : (0 : ℝ) ≤ 1) fun t ht => ?_
  have ht0 : 0 ≤ t := ht.1
  positivity

/-- **Upper bound for `T ≥ 0`:** `F_ν(T) ≤ 1 / (2ν + 1)`. -/
theorem boys_le_one_div (ν : ℕ) {T : ℝ} (hT : 0 ≤ T) :
    boys ν T ≤ 1 / ((2 * ν + 1 : ℕ) : ℝ) := by
  rw [← boys_zero ν]
  unfold boys
  refine intervalIntegral.integral_mono_on (by norm_num : (0 : ℝ) ≤ 1) ?_ ?_ fun t ht => ?_
  · exact ((continuous_pow (2 * ν)).mul
      (Real.continuous_exp.comp (continuous_const.mul (continuous_pow 2)))).intervalIntegrable 0 1
  · exact ((continuous_pow (2 * ν)).mul
      (Real.continuous_exp.comp (continuous_const.mul (continuous_pow 2)))).intervalIntegrable 0 1
  · simp only [neg_zero, zero_mul, Real.exp_zero, mul_one]
    have hexp : Real.exp (-T * t ^ 2) ≤ 1 := by
      rw [Real.exp_le_one_iff]
      have hsq : 0 ≤ t ^ 2 := sq_nonneg t
      nlinarith
    have hpow : 0 ≤ t ^ (2 * ν) := pow_nonneg ht.1 (2 * ν)
    nlinarith

/-- **Differentiation under the integral sign (Section 3.4, Eq. `eq:boys_dT`):**
    `d/dT F_ν(T) = -F_{ν+1}(T)` for every `ν : ℕ` and every `T ∈ ℝ`. -/
theorem hasDerivAt_boys (ν : ℕ) (T₀ : ℝ) :
    HasDerivAt (boys ν) (-boys (ν + 1) T₀) T₀ := by
  have hfun : boys ν = fun T => ∫ t in Set.Ioc (0 : ℝ) 1, t ^ (2 * ν) * Real.exp (-T * t ^ 2) :=
    funext (boys_eq_setIntegral ν)
  rw [hfun, boys_eq_setIntegral (ν + 1) T₀]
  let μ := volume.restrict (Set.Ioc (0 : ℝ) 1)
  let F : ℝ → ℝ → ℝ := fun T t => t ^ (2 * ν) * Real.exp (-T * t ^ 2)
  let F' : ℝ → ℝ → ℝ := fun T t => -(t ^ (2 * (ν + 1)) * Real.exp (-T * t ^ 2))
  let B : ℝ → ℝ := fun _ => Real.exp (|T₀| + 1)
  have hmeas_F : ∀ᶠ T in nhds T₀, AEStronglyMeasurable (F T) μ := by
    refine Filter.Eventually.of_forall fun T => ?_
    exact ((continuous_pow (2 * ν)).mul
      (Real.continuous_exp.comp (continuous_const.mul (continuous_pow 2)))).aestronglyMeasurable
  have hint_F : Integrable (F T₀) μ := by
    have hcont : Continuous (F T₀) :=
      (continuous_pow (2 * ν)).mul
        (Real.continuous_exp.comp (continuous_const.mul (continuous_pow 2)))
    exact hcont.integrableOn_Ioc
  have hmeas_F' : AEStronglyMeasurable (F' T₀) μ := by
    exact (((continuous_pow (2 * (ν + 1))).mul
      (Real.continuous_exp.comp (continuous_const.mul (continuous_pow 2)))).neg).aestronglyMeasurable
  have hint_B : Integrable B μ := by
    exact continuous_const.integrableOn_Ioc
  have hbound : ∀ᵐ t ∂μ, ∀ T ∈ Metric.ball T₀ 1, ‖F' T t‖ ≤ B t := by
    filter_upwards [ae_restrict_mem measurableSet_Ioc] with t ht T hT
    have ht0 : 0 ≤ t := le_of_lt ht.1
    have ht1 : t ≤ 1 := ht.2
    have hTdist : |T - T₀| < 1 := by simpa [Real.dist_eq] using Metric.mem_ball.mp hT
    have hTabs : -T ≤ |T₀| + 1 := by
      have : -T ≤ |T| := neg_le_abs T
      have htri : |T| ≤ |T₀| + |T - T₀| := by
        calc
          |T| = |T₀ + (T - T₀)| := by ring_nf
          _ ≤ |T₀| + |T - T₀| := abs_add_le T₀ (T - T₀)
      linarith
    have hpow_le : t ^ (2 * (ν + 1)) ≤ 1 := pow_le_one₀ ht0 ht1
    have hpow_nn : 0 ≤ t ^ (2 * (ν + 1)) := pow_nonneg ht0 _
    have hsq_le : t ^ 2 ≤ 1 := pow_le_one₀ ht0 ht1
    have hsq_nn : 0 ≤ t ^ 2 := sq_nonneg t
    have hexp_le : Real.exp (-T * t ^ 2) ≤ Real.exp (|T₀| + 1) := by
      refine Real.exp_le_exp.mpr ?_
      have hBpos : 0 ≤ |T₀| + 1 := by positivity
      calc
        -T * t ^ 2 ≤ (|T₀| + 1) * t ^ 2 := by nlinarith
        _ ≤ (|T₀| + 1) * 1 := by nlinarith
        _ = |T₀| + 1 := mul_one _
    have hexp_nn : 0 ≤ Real.exp (-T * t ^ 2) := (Real.exp_pos _).le
    rw [Real.norm_eq_abs]
    dsimp [F', B]
    rw [abs_neg, abs_of_nonneg (mul_nonneg hpow_nn hexp_nn)]
    calc
      t ^ (2 * (ν + 1)) * Real.exp (-T * t ^ 2)
          ≤ 1 * Real.exp (-T * t ^ 2) := by nlinarith
      _ = Real.exp (-T * t ^ 2) := one_mul _
      _ ≤ Real.exp (|T₀| + 1) := hexp_le
  have hdiff : ∀ᵐ t ∂μ, ∀ T ∈ Metric.ball T₀ 1, HasDerivAt (fun x => F x t) (F' T t) T := by
    refine Filter.Eventually.of_forall fun t T _ => ?_
    dsimp [F, F']
    have h1 : HasDerivAt (fun x : ℝ => -x * t ^ 2) (-t ^ 2) T := by
      have := (hasDerivAt_id T).neg.mul_const (t ^ 2)
      simpa using this
    have h2 : HasDerivAt (fun x : ℝ => Real.exp (-x * t ^ 2))
        (Real.exp (-T * t ^ 2) * (-t ^ 2)) T := h1.exp
    have h3 := h2.const_mul (t ^ (2 * ν))
    convert h3 using 1
    rw [mul_add, mul_one, pow_add]
    ring
  have hmain :=
    (hasDerivAt_integral_of_dominated_loc_of_deriv_le
      (Metric.ball_mem_nhds T₀ zero_lt_one)
      hmeas_F hint_F hmeas_F' hbound hint_B hdiff).2
  have hneg : ∫ t in Set.Ioc (0 : ℝ) 1, F' T₀ t =
      -(∫ t in Set.Ioc (0 : ℝ) 1, t ^ (2 * (ν + 1)) * Real.exp (-T₀ * t ^ 2)) := by
    dsimp [F']
    rw [MeasureTheory.integral_neg]
  convert hmain using 1
  rw [← hneg]

theorem deriv_boys (ν : ℕ) (T : ℝ) : deriv (boys ν) T = -boys (ν + 1) T :=
  (hasDerivAt_boys ν T).deriv

/-- Every Boys function `boys ν` is infinitely differentiable (`C^∞`) on `ℝ`. -/
theorem contDiff_boys_nat : ∀ (n ν : ℕ), ContDiff ℝ (n : ℕ) (boys ν) := by
  intro n
  induction n with
  | zero =>
      intro ν
      rw [Nat.cast_zero, contDiff_zero]
      exact continuous_iff_continuousAt.mpr fun T => (hasDerivAt_boys ν T).continuousAt
  | succ n ih =>
      intro ν
      rw [Nat.cast_succ, contDiff_succ_iff_deriv]
      refine ⟨fun T => (hasDerivAt_boys ν T).differentiableAt, ?_, ?_⟩
      · exact by simp
      · have hd : deriv (boys ν) = fun T => -boys (ν + 1) T := funext (deriv_boys ν)
        rw [hd]
        exact (ih (ν + 1)).neg

theorem contDiff_boys (ν : ℕ) : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (boys ν) := by
  rw [contDiff_infty]
  intro n
  exact contDiff_boys_nat n ν

/-- **Higher derivatives of the Boys function:**
    `d^j/dT^j F_ν(T) = (-1)^j F_{ν + j}(T)`. -/
theorem iteratedDeriv_boys : ∀ (j ν : ℕ) (T : ℝ),
    iteratedDeriv j (boys ν) T = (-1 : ℝ) ^ j * boys (ν + j) T := by
  intro j
  induction j with
  | zero =>
      intro ν T
      simp [iteratedDeriv_zero]
  | succ j ih =>
      intro ν T
      have hfun : iteratedDeriv j (boys ν) = fun t => (-1 : ℝ) ^ j * boys (ν + j) t :=
        funext (ih ν)
      rw [iteratedDeriv_succ, hfun]
      have hd := (hasDerivAt_boys (ν + j) T).const_mul ((-1 : ℝ) ^ j)
      rw [hd.deriv, Nat.add_assoc]
      ring

/-- **Action of Sasaki's radial operator `D_s^k` on `F_0(μ s^2)` (Section 3.4, Eq. `eq:boys_Ds`):**
    Writing `f(u) = F_0(μ u)` (so `g(s) = f(s^2) = F_0(μ s^2)` and `D_s^k g(s) = 2^k f^{(k)}(s^2)`),
    `2^k * d^k/du^k [F_0(μ u)] = (-2 μ)^k * F_k(μ u)`. -/
theorem boys_Ds_action (μ : ℝ) (k : ℕ) (u : ℝ) :
    (2 : ℝ) ^ k * iteratedDeriv k (fun t => boys 0 (μ * t)) u =
      (-2 * μ) ^ k * boys k (μ * u) := by
  have hcomp : ∀ n : ℕ, ∀ x : ℝ,
      iteratedDeriv n (fun t => boys 0 (μ * t)) x =
        μ ^ n * iteratedDeriv n (boys 0) (μ * x) := by
    intro n
    induction n with
    | zero => intro x; simp [iteratedDeriv_zero]
    | succ n ih =>
        intro x
        have hfun : iteratedDeriv n (fun t => boys 0 (μ * t)) =
            fun t => μ ^ n * iteratedDeriv n (boys 0) (μ * t) := funext ih
        rw [iteratedDeriv_succ, hfun]
        have hdiff : DifferentiableAt ℝ (iteratedDeriv n (boys 0)) (μ * x) :=
          ((contDiff_infty.mp (contDiff_boys 0) (n + 1)).differentiable_iteratedDeriv' n).differentiableAt
        have hlin : HasDerivAt (fun t : ℝ => μ * t) μ x := by
          simpa using (hasDerivAt_id' x).const_mul μ
        have hd : HasDerivAt (fun t : ℝ => μ ^ n * iteratedDeriv n (boys 0) (μ * t))
            (μ ^ n * (deriv (iteratedDeriv n (boys 0)) (μ * x) * μ)) x :=
          (hdiff.hasDerivAt.comp x hlin).const_mul (μ ^ n)
        rw [hd.deriv, ← iteratedDeriv_succ]
        ring
  calc
    (2 : ℝ) ^ k * iteratedDeriv k (fun t => boys 0 (μ * t)) u
        = (2 : ℝ) ^ k * (μ ^ k * iteratedDeriv k (boys 0) (μ * u)) := by rw [hcomp k u]
    _ = (2 : ℝ) ^ k * (μ ^ k * ((-1 : ℝ) ^ k * boys (0 + k) (μ * u))) := by
          rw [iteratedDeriv_boys k 0 (μ * u)]
    _ = (-2 * μ) ^ k * boys k (μ * u) := by
          rw [zero_add]
          have hpow : (-2 * μ) ^ k = (2 : ℝ) ^ k * (μ ^ k * (-1 : ℝ) ^ k) := by
            calc
              (-2 * μ) ^ k = (2 * (μ * (-1 : ℝ))) ^ k := by ring_nf
              _ = (2 : ℝ) ^ k * (μ * (-1 : ℝ)) ^ k := mul_pow _ _ _
              _ = (2 : ℝ) ^ k * (μ ^ k * (-1 : ℝ) ^ k) := by rw [mul_pow]
          rw [hpow]
          ring

/-- **Boys Function Integration-by-Parts Recurrence (Section 3.4, Eq. `eq:boys_rec`):**
    For all `k ≥ 1` and all `T ∈ ℝ`:
    `(2k - 1) F_{k-1}(T) = 2 T F_k(T) + exp(-T)`. -/
theorem boys_recurrence (k : ℕ) (hk : 1 ≤ k) (T : ℝ) :
    ((2 * k - 1 : ℕ) : ℝ) * boys (k - 1) T = 2 * T * boys k T + Real.exp (-T) := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hk
  -- Now k = m + 1, so k - 1 = m, 2*k - 1 = 2*m + 1
  have h2k : 2 * (m + 1) - 1 = 2 * m + 1 := by omega
  have hkm1 : m + 1 - 1 = m := by omega
  rw [h2k, hkm1]
  let c : ℝ := ((2 * m + 1 : ℕ) : ℝ)
  have hc_ne : c ≠ 0 := by positivity
  -- Apply integration by parts on [0, 1] with u(t) = exp(-T t^2), v(t) = t^{2m+1} / (2m+1)
  let u : ℝ → ℝ := fun t => Real.exp (-T * t ^ 2)
  let u' : ℝ → ℝ := fun t => -2 * T * t * Real.exp (-T * t ^ 2)
  let v : ℝ → ℝ := fun t => t ^ (2 * m + 1) / c
  let v' : ℝ → ℝ := fun t => t ^ (2 * m)
  have hu : ∀ t ∈ Set.uIcc (0 : ℝ) 1, HasDerivAt u (u' t) t := by
    intro t _
    dsimp [u, u']
    have h1 : HasDerivAt (fun x : ℝ => -T * x ^ 2) (-T * (2 * t ^ (2 - 1))) t :=
      (hasDerivAt_pow 2 t).const_mul (-T)
    convert h1.exp using 1
    ring
  have hv : ∀ t ∈ Set.uIcc (0 : ℝ) 1, HasDerivAt v (v' t) t := by
    intro t _
    dsimp [v, v']
    have h1 : HasDerivAt (fun x : ℝ => x ^ (2 * m + 1)) (c * t ^ (2 * m)) t := by
      simpa [c] using hasDerivAt_pow (2 * m + 1) t
    have h2 := h1.div_const c
    convert h2 using 1
    field_simp [hc_ne]
  have hu' : IntervalIntegrable u' volume 0 1 := by
    dsimp [u']
    exact (((continuous_const.mul continuous_id).mul
      (Real.continuous_exp.comp (continuous_const.mul (continuous_pow 2))))).intervalIntegrable 0 1
  have hv' : IntervalIntegrable v' volume 0 1 := by
    dsimp [v']
    exact (continuous_pow (2 * m)).intervalIntegrable 0 1
  have hibp := intervalIntegral.integral_mul_deriv_eq_deriv_mul hu hv hu' hv'
  -- Rewrite LHS as boys m T and RHS in terms of boys (m + 1) T
  have hlhs : (∫ t in (0 : ℝ)..1, u t * v' t) = boys m T := by
    unfold boys
    refine intervalIntegral.integral_congr fun t _ => by dsimp [u, v']; ring
  have hrhs_int : (∫ t in (0 : ℝ)..1, u' t * v t) = -(2 * T / c) * boys (m + 1) T := by
    unfold boys
    calc
      (∫ t in (0 : ℝ)..1, u' t * v t)
          = ∫ t in (0 : ℝ)..1, (-(2 * T / c)) * (t ^ (2 * (m + 1)) * Real.exp (-T * t ^ 2)) := by
              refine intervalIntegral.integral_congr fun t _ => ?_
              dsimp [u', v]
              have hpow : t * t ^ (2 * m + 1) = t ^ (2 * (m + 1)) := by
                have : 2 * (m + 1) = (2 * m + 1) + 1 := by omega
                rw [this, pow_succ]
                ring
              field_simp [hc_ne]
              linear_combination -2 * T * Real.exp (-T * t ^ 2) * hpow
      _ = -(2 * T / c) * ∫ t in (0 : ℝ)..1, t ^ (2 * (m + 1)) * Real.exp (-T * t ^ 2) := by
              rw [intervalIntegral.integral_const_mul]
  have hbdry : u 1 * v 1 - u 0 * v 0 = Real.exp (-T) / c := by
    dsimp [u, v]
    simp [one_pow, zero_pow (Nat.succ_ne_zero (2 * m)), div_eq_mul_inv]
  rw [hlhs, hbdry, hrhs_int] at hibp
  -- Multiply both sides of hibp by c = 2m + 1
  calc
    c * boys m T
        = c * (Real.exp (-T) / c - -(2 * T / c) * boys (m + 1) T) := by rw [hibp]
    _ = 2 * T * boys (m + 1) T + Real.exp (-T) := by
          field_simp [hc_ne]
          ring

/-- **Downward Boys recurrence** (unconditionally stable for `0 ≤ T < T_cut`). -/
theorem boys_downward (k : ℕ) (hk : 1 ≤ k) (T : ℝ) :
    boys (k - 1) T = (2 * T * boys k T + Real.exp (-T)) / ((2 * k - 1 : ℕ) : ℝ) := by
  have hden : ((2 * k - 1 : ℕ) : ℝ) ≠ 0 := by
    have : 0 < 2 * k - 1 := by omega
    positivity
  rw [eq_div_iff hden, mul_comm]
  exact boys_recurrence k hk T

/-- **Upward Boys recurrence** (used for large `T ≥ T_cut`). -/
theorem boys_upward (k : ℕ) (hk : 1 ≤ k) {T : ℝ} (hT : T ≠ 0) :
    boys k T = (((2 * k - 1 : ℕ) : ℝ) * boys (k - 1) T - Real.exp (-T)) / (2 * T) := by
  have hden : 2 * T ≠ 0 := by positivity
  rw [eq_div_iff hden]
  have hrec := boys_recurrence k hk T
  linarith

end GintFormal
