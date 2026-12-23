import GintFormal.Integrals
import GintFormal.JEngine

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

-- ============================================================================
-- 5. A2: Numerically Stable 1D Derivative Expansion (`gint_rpair.c`)
-- ============================================================================

/-- Hermite-index shift operator `t · q`: `(hermiteShift q) 0 = 0`, `(hermiteShift q) (k + 1) = q k`,
    representing multiplication by the Hermite derivative variable `t = ∂/∂P` in `gint_rpair.c`. -/
def hermiteShift (q : ℕ → ℝ) : ℕ → ℝ
  | 0 => 0
  | k + 1 => q k

/-- Evaluate a 1D Hermite/GLAD expansion `∑_{k=0}^{deg} q(k) * ∂_P^k exp(-γ (x - P)^2)`. -/
noncomputable def hermiteEval (γ P : ℝ) (q : ℕ → ℝ) (deg : ℕ) (x : ℝ) : ℝ :=
  ∑ k ∈ Finset.range (deg + 1), q k * iteratedDeriv k (fun p => gauss1d γ x p) P

/-- Helper: `∂_x [∂_P^k exp(-γ (x - P)^2)] = -∂_P^{k+1} exp(-γ (x - P)^2)`
    because `gauss1d γ x p = exp(-γ (x - p)^2)` depends only on `x - p`. -/
theorem hasDerivAt_iteratedDeriv_gauss1d_x (γ P : ℝ) : ∀ (k : ℕ) (x : ℝ),
    HasDerivAt (fun t => iteratedDeriv k (fun p => gauss1d γ t p) P)
      (-iteratedDeriv (k + 1) (fun p => gauss1d γ x p) P) x := by
  -- Use translation invariance: `iteratedDeriv k (fun p => g (t - p)) P = (-1)^k * iteratedDeriv k g (t - P)`
  have htrans : ∀ (k : ℕ) (t p : ℝ),
      iteratedDeriv k (fun q => gauss1d γ t q) p =
        (-1 : ℝ) ^ k * iteratedDeriv k (fun u => Real.exp (-γ * u ^ 2)) (t - p) := by
    intro k
    induction k with
    | zero =>
        intro t p
        simp [iteratedDeriv_zero, gauss1d]
    | succ k ih =>
        intro t p
        have hfun : iteratedDeriv k (fun q => gauss1d γ t q) =
            fun q => (-1 : ℝ) ^ k * iteratedDeriv k (fun u => Real.exp (-γ * u ^ 2)) (t - q) :=
          funext (ih t)
        rw [iteratedDeriv_succ, hfun]
        have hsmooth : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞)
            (fun u : ℝ => Real.exp (-γ * u ^ 2)) := by fun_prop
        have hd_k : HasDerivAt (iteratedDeriv k (fun u => Real.exp (-γ * u ^ 2)))
            (iteratedDeriv (k + 1) (fun u => Real.exp (-γ * u ^ 2)) (t - p)) (t - p) := by
          rw [iteratedDeriv_succ]
          exact (differentiableAt_iteratedDeriv_infty hsmooth k (t - p)).hasDerivAt
        have hsub : HasDerivAt (fun q : ℝ => t - q) (-1 : ℝ) p := by
          simpa using (hasDerivAt_const p t).fun_sub (hasDerivAt_id' p)
        have hcomp : HasDerivAt
            (fun q : ℝ => (-1 : ℝ) ^ k * iteratedDeriv k (fun u => Real.exp (-γ * u ^ 2)) (t - q))
            ((-1 : ℝ) ^ k * (iteratedDeriv (k + 1) (fun u => Real.exp (-γ * u ^ 2)) (t - p) * -1)) p :=
          (hd_k.comp p hsub).const_mul ((-1 : ℝ) ^ k)
        rw [hcomp.deriv, pow_succ]
        ring
  intro k x
  have hfun_x : (fun t => iteratedDeriv k (fun p => gauss1d γ t p) P) =
      fun t => (-1 : ℝ) ^ k * iteratedDeriv k (fun u => Real.exp (-γ * u ^ 2)) (t - P) :=
    funext fun t => htrans k t P
  rw [hfun_x, htrans (k + 1) x P]
  have hsmooth : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞)
      (fun u : ℝ => Real.exp (-γ * u ^ 2)) := by fun_prop
  have hd_k : HasDerivAt (iteratedDeriv k (fun u => Real.exp (-γ * u ^ 2)))
      (iteratedDeriv (k + 1) (fun u => Real.exp (-γ * u ^ 2)) (x - P)) (x - P) := by
    rw [iteratedDeriv_succ]
    exact (differentiableAt_iteratedDeriv_infty hsmooth k (x - P)).hasDerivAt
  have hsub : HasDerivAt (fun t : ℝ => t - P) 1 x := (hasDerivAt_id' x).sub_const P
  have hcomp : HasDerivAt
      (fun t : ℝ => (-1 : ℝ) ^ k * iteratedDeriv k (fun u => Real.exp (-γ * u ^ 2)) (t - P))
      ((-1 : ℝ) ^ k * (iteratedDeriv (k + 1) (fun u => Real.exp (-γ * u ^ 2)) (x - P) * 1)) x :=
    (hd_k.comp x hsub).const_mul ((-1 : ℝ) ^ k)
  convert hcomp using 1
  rw [pow_succ]
  ring

/-- **Electronic derivative of a Hermite expansion equals `-t · q`:**
    `d/dx [hermiteEval γ P q deg x] = hermiteEval γ P (fun k => -hermiteShift q k) (deg + 1) x`. -/
theorem hasDerivAt_hermiteEval (γ P : ℝ) (q : ℕ → ℝ) (deg : ℕ) (x : ℝ) :
    HasDerivAt (hermiteEval γ P q deg)
      (hermiteEval γ P (fun k => -hermiteShift q k) (deg + 1) x) x := by
  unfold hermiteEval
  have hsum : HasDerivAt
      (fun t => ∑ k ∈ Finset.range (deg + 1), q k * iteratedDeriv k (fun p => gauss1d γ t p) P)
      (∑ k ∈ Finset.range (deg + 1),
        q k * (-iteratedDeriv (k + 1) (fun p => gauss1d γ x p) P)) x := by
    refine HasDerivAt.fun_sum fun k _ => ?_
    exact (hasDerivAt_iteratedDeriv_gauss1d_x γ P k x).const_mul (q k)
  convert hsum using 1
  rw [Finset.sum_range_succ']
  simp only [hermiteShift, neg_zero, zero_mul, add_zero]
  refine Finset.sum_congr rfl fun k _ => by ring

/-- **A2-1 (Stable `D10` Identity, `gint_rpair.c`):**
    If `Q` expands `f · g` and `D01` expands `f · g'`, then `D10 = -t · Q - D01` expands
    `f' · g` without ever differentiating the steeper factor `f` directly. -/
theorem stable_D10_sound {γ P : ℝ} {f g : ℝ → ℝ} {Q D01 : ℕ → ℝ} {deg : ℕ}
    (hf : ∀ x, DifferentiableAt ℝ f x) (hg : ∀ x, DifferentiableAt ℝ g x)
    (hQ : ∀ x, f x * g x = hermiteEval γ P Q deg x)
    (hD01 : ∀ x, f x * deriv g x = hermiteEval γ P D01 (deg + 1) x) (x : ℝ) :
    deriv f x * g x =
      hermiteEval γ P (fun k => -hermiteShift Q k - D01 k) (deg + 1) x := by
  have hprod : HasDerivAt (fun t => f t * g t) (deriv f x * g x + f x * deriv g x) x :=
    (hf x).hasDerivAt.mul (hg x).hasDerivAt
  have hprod_eq : (fun t => f t * g t) = hermiteEval γ P Q deg := funext hQ
  rw [hprod_eq] at hprod
  have h1 := hprod.unique (hasDerivAt_hermiteEval γ P Q deg x)
  have hlin : hermiteEval γ P (fun k => -hermiteShift Q k - D01 k) (deg + 1) x =
      hermiteEval γ P (fun k => -hermiteShift Q k) (deg + 1) x -
      hermiteEval γ P D01 (deg + 1) x := by
    unfold hermiteEval
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun k _ => by ring
  rw [hlin, ← hD01 x]
  linarith

/-- **A2-2 (Stable `D11` Identity, `gint_rpair.c`):**
    Applying `stable_D10_sound` to `(f, g')` shows that if `D01` expands `f · g'` and
    `D02` expands `f · g''`, then `D11 = -t · D01 - D02` expands `f' · g'`. -/
theorem stable_D11_sound {γ P : ℝ} {f g : ℝ → ℝ} {D01 D02 : ℕ → ℝ} {deg : ℕ}
    (hf : ∀ x, DifferentiableAt ℝ f x) (hg' : ∀ x, DifferentiableAt ℝ (deriv g) x)
    (hD01 : ∀ x, f x * deriv g x = hermiteEval γ P D01 deg x)
    (hD02 : ∀ x, f x * deriv (deriv g) x = hermiteEval γ P D02 (deg + 1) x) (x : ℝ) :
    deriv f x * deriv g x =
      hermiteEval γ P (fun k => -hermiteShift D01 k - D02 k) (deg + 1) x :=
  stable_D10_sound hf hg' hD01 hD02 x

-- ============================================================================
-- 6. A3: Pauli 2×2 Algebra & Real Quaternion Spin Trace (`gint_rint.c`, `gint_sym_rjk.c`)
-- ============================================================================

/-- Minimal complex number `(re, im) ∈ ℝ × ℝ` (avoids pulling extra Mathlib modules). -/
@[ext]
structure C2 where
  re : ℝ
  im : ℝ

namespace C2
def zero : C2 := ⟨0, 0⟩
def one  : C2 := ⟨1, 0⟩
def I    : C2 := ⟨0, 1⟩
def neg  (z : C2) : C2 := ⟨-z.re, -z.im⟩
def add  (z w : C2) : C2 := ⟨z.re + w.re, z.im + w.im⟩
def sub  (z w : C2) : C2 := ⟨z.re - w.re, z.im - w.im⟩
def mul  (z w : C2) : C2 := ⟨z.re * w.re - z.im * w.im, z.re * w.im + z.im * w.re⟩
def ofReal (r : ℝ) : C2 := ⟨r, 0⟩
end C2

/-- Minimal 2×2 complex matrix for exact verification of Pauli & quaternion identities. -/
@[ext]
structure Mat2C where
  a00 : C2
  a01 : C2
  a10 : C2
  a11 : C2

namespace Mat2C
def one : Mat2C := ⟨C2.one, C2.zero, C2.zero, C2.one⟩
def add (A B : Mat2C) : Mat2C :=
  ⟨C2.add A.a00 B.a00, C2.add A.a01 B.a01, C2.add A.a10 B.a10, C2.add A.a11 B.a11⟩
def sub (A B : Mat2C) : Mat2C :=
  ⟨C2.sub A.a00 B.a00, C2.sub A.a01 B.a01, C2.sub A.a10 B.a10, C2.sub A.a11 B.a11⟩
def smul (z : C2) (A : Mat2C) : Mat2C :=
  ⟨C2.mul z A.a00, C2.mul z A.a01, C2.mul z A.a10, C2.mul z A.a11⟩
def mul (A B : Mat2C) : Mat2C :=
  ⟨C2.add (C2.mul A.a00 B.a00) (C2.mul A.a01 B.a10),
   C2.add (C2.mul A.a00 B.a01) (C2.mul A.a01 B.a11),
   C2.add (C2.mul A.a10 B.a00) (C2.mul A.a11 B.a10),
   C2.add (C2.mul A.a10 B.a01) (C2.mul A.a11 B.a11)⟩
def trace (A : Mat2C) : C2 := C2.add A.a00 A.a11
end Mat2C

/-- 2×2 Pauli matrices `σ_1, σ_2, σ_3`. -/
def pauliX : Mat2C := ⟨C2.zero, C2.one, C2.one, C2.zero⟩
def pauliY : Mat2C := ⟨C2.zero, C2.neg C2.I, C2.I, C2.zero⟩
def pauliZ : Mat2C := ⟨C2.one, C2.zero, C2.zero, C2.neg C2.one⟩

/-- Real quaternion basis units `e_0 = I, e_k = i σ_k` used in `SymGINT` 4-component matrices. -/
def quatUnit : Fin 4 → Mat2C
  | 0 => Mat2C.one
  | 1 => Mat2C.smul C2.I pauliX
  | 2 => Mat2C.smul C2.I pauliY
  | 3 => Mat2C.smul C2.I pauliZ

/-- `σ · u = u₀ σ_x + u₁ σ_y + u₂ σ_z`. -/
def pauliDot (u : Fin 3 → C2) : Mat2C :=
  Mat2C.add (Mat2C.add (Mat2C.smul (u 0) pauliX) (Mat2C.smul (u 1) pauliY))
            (Mat2C.smul (u 2) pauliZ)

/-- 3D vector cross product `u × v`. -/
def cross3 (u v : Fin 3 → C2) : Fin 3 → C2
  | 0 => C2.sub (C2.mul (u 1) (v 2)) (C2.mul (u 2) (v 1))
  | 1 => C2.sub (C2.mul (u 2) (v 0)) (C2.mul (u 0) (v 2))
  | 2 => C2.sub (C2.mul (u 0) (v 1)) (C2.mul (u 1) (v 0))

/-- **A3-1 (Fundamental Pauli Product Identity):**
    `(σ · u)(σ · v) = (u · v) I + i σ · (u × v)`.
    Underlies `Ω_0 = ∇μ · ∇ν` and `Ω_k = (∇μ × ∇ν)_k` in `gint_rpair.c`. -/
theorem pauli_dot_mul (u v : Fin 3 → C2) :
    Mat2C.mul (pauliDot u) (pauliDot v) =
      Mat2C.add
        (Mat2C.smul (C2.add (C2.add (C2.mul (u 0) (v 0)) (C2.mul (u 1) (v 1)))
                            (C2.mul (u 2) (v 2))) Mat2C.one)
        (Mat2C.smul C2.I (pauliDot (cross3 u v))) := by
  apply Mat2C.ext <;> apply C2.ext <;>
    simp [pauliDot, pauliX, pauliY, pauliZ, cross3,
          Mat2C.mul, Mat2C.add, Mat2C.smul, Mat2C.one,
          C2.mul, C2.add, C2.sub, C2.neg, C2.one, C2.zero, C2.I] <;>
    ring

/-- **A3-2 (Exchange Sign of `(σ · u)(σ · v)`):**
    Swapping `u ↔ v` leaves the scalar part `u · v` invariant and negates the vector part `u × v`. -/
theorem pauli_dot_swap (u v : Fin 3 → C2) :
    Mat2C.mul (pauliDot v) (pauliDot u) =
      Mat2C.sub
        (Mat2C.smul (C2.add (C2.add (C2.mul (u 0) (v 0)) (C2.mul (u 1) (v 1)))
                            (C2.mul (u 2) (v 2))) Mat2C.one)
        (Mat2C.smul C2.I (pauliDot (cross3 u v))) := by
  apply Mat2C.ext <;> apply C2.ext <;>
    simp [pauliDot, pauliX, pauliY, pauliZ, cross3,
          Mat2C.mul, Mat2C.add, Mat2C.sub, Mat2C.smul, Mat2C.one,
          C2.mul, C2.add, C2.sub, C2.neg, C2.one, C2.zero, C2.I] <;>
    ring

/-- **A3-3 (Spin Trace Orthogonality of Quaternion Basis Units):**
    `tr(e_p e_q) = 2 * z_p * δ_{pq}` with `z = (+1, -1, -1, -1)`.
    Justifies the `2 * z_q` weight in the 5-component unified Coulomb J-engine (`gint_sym_rjk.c`). -/
theorem quatUnit_trace_mul (p q : Fin 4) :
    Mat2C.trace (Mat2C.mul (quatUnit p) (quatUnit q)) =
      if p = q then (if p = 0 then C2.ofReal 2 else C2.ofReal (-2)) else C2.zero := by
  fin_cases p <;> fin_cases q <;>
    (apply C2.ext <;>
      norm_num [quatUnit, pauliX, pauliY, pauliZ,
                Mat2C.trace, Mat2C.mul, Mat2C.smul, Mat2C.one,
                C2.mul, C2.add, C2.neg, C2.one, C2.zero, C2.I, C2.ofReal])

-- ============================================================================
-- 7. A4: RKB Small-Component Metric Reduction (`∫ Ω_k = 0`, `∫ Ω_0 = 2 T`)
-- ============================================================================

/-- **A4-1 (1D Integration by Parts from Vanishing Boundary Product):**
    Whenever `∫ (f' g + f g') = 0`, we have `∫ f' g = -∫ f g'`. -/
theorem ibp_1d_of_kill {f g : ℝ → ℝ}
    (hkill : ∫ x : ℝ, (deriv f x * g x + f x * deriv g x) = 0)
    (hi1 : MeasureTheory.Integrable (fun x => deriv f x * g x))
    (hi2 : MeasureTheory.Integrable (fun x => f x * deriv g x)) :
    (∫ x : ℝ, deriv f x * g x) = -(∫ x : ℝ, f x * deriv g x) := by
  rw [MeasureTheory.integral_add hi1 hi2] at hkill
  linarith

/-- **A4-2 (RKB Small-Component Cross-Product Integral Vanishes, `∫ Ω_k = 0`):**
    For any separable 3D orbitals `f(x,y,z) = fx(x) fy(y) fz(z)` and `g(x,y,z) = gx(x) gy(y) gz(z)`
    whose 1D boundary integrals vanish (`∫ (fa' ga + fa ga') = 0` on each axis),
    the antisymmetric cross-product integral `(∂_a f)(∂_b g) - (∂_b f)(∂_a g)` integrates to `0`.
    Consequently the 3 vector components `Ω_x, Ω_y, Ω_z` of the RKB overlap matrix vanish identically. -/
theorem rkb_omega_cross_integral_zero
    {fa ga fb gb : ℝ → ℝ}
    (hka : ∫ x : ℝ, (deriv fa x * ga x + fa x * deriv ga x) = 0)
    (hkb : ∫ y : ℝ, (deriv fb y * gb y + fb y * deriv gb y) = 0)
    (ha1 : MeasureTheory.Integrable (fun x => deriv fa x * ga x))
    (ha2 : MeasureTheory.Integrable (fun x => fa x * deriv ga x))
    (hb1 : MeasureTheory.Integrable (fun y => deriv fb y * gb y))
    (hb2 : MeasureTheory.Integrable (fun y => fb y * deriv gb y)) :
    (∫ x : ℝ, deriv fa x * ga x) * (∫ y : ℝ, fb y * deriv gb y) -
    (∫ x : ℝ, fa x * deriv ga x) * (∫ y : ℝ, deriv fb y * gb y) = 0 := by
  rw [ibp_1d_of_kill hka ha1 ha2, ibp_1d_of_kill hkb hb1 hb2]
  ring

/-- **A4-3 (RKB Small-Component Scalar Integral Equals `2 T`, `∫ Ω_0 = 2 T`):**
    Under the same vanishing boundary condition on each axis `x, y, z`,
    `∫ (∇f · ∇g) = 2 * (-1/2 ∫ f ∇² g) = 2 T`, so the 4-component RKB metric reduces
    to the single scalar block `S_SS = T / (2 c²) · I₂`. -/
theorem rkb_omega_dot_eq_two_kinetic
    {fx gx fy gy fz gz : ℝ → ℝ}
    (hkx : ∫ x : ℝ, (deriv fx x * deriv gx x + fx x * deriv (deriv gx) x) = 0)
    (hky : ∫ y : ℝ, (deriv fy y * deriv gy y + fy y * deriv (deriv gy) y) = 0)
    (hkz : ∫ z : ℝ, (deriv fz z * deriv gz z + fz z * deriv (deriv gz) z) = 0)
    (hx1 : MeasureTheory.Integrable (fun x => deriv fx x * deriv gx x))
    (hx2 : MeasureTheory.Integrable (fun x => fx x * deriv (deriv gx) x))
    (hy1 : MeasureTheory.Integrable (fun y => deriv fy y * deriv gy y))
    (hy2 : MeasureTheory.Integrable (fun y => fy y * deriv (deriv gy) y))
    (hz1 : MeasureTheory.Integrable (fun z => deriv fz z * deriv gz z))
    (hz2 : MeasureTheory.Integrable (fun z => fz z * deriv (deriv gz) z)) :
    let Sx := ∫ x : ℝ, fx x * gx x
    let Sy := ∫ y : ℝ, fy y * gy y
    let Sz := ∫ z : ℝ, fz z * gz z
    let Tx := -((1 : ℝ) / 2) * (∫ x : ℝ, fx x * deriv (deriv gx) x)
    let Ty := -((1 : ℝ) / 2) * (∫ y : ℝ, fy y * deriv (deriv gy) y)
    let Tz := -((1 : ℝ) / 2) * (∫ z : ℝ, fz z * deriv (deriv gz) z)
    (∫ x : ℝ, deriv fx x * deriv gx x) * Sy * Sz +
    Sx * (∫ y : ℝ, deriv fy y * deriv gy y) * Sz +
    Sx * Sy * (∫ z : ℝ, deriv fz z * deriv gz z) =
    2 * (Tx * Sy * Sz + Sx * Ty * Sz + Sx * Sy * Tz) := by
  intro Sx Sy Sz Tx Ty Tz
  rw [ibp_1d_of_kill hkx hx1 hx2, ibp_1d_of_kill hky hy1 hy2, ibp_1d_of_kill hkz hz1 hz2]
  dsimp only [Tx, Ty, Tz]
  ring

-- ============================================================================
-- 8. A5 & A6: Unified Hermite Kernel & 5-Component Unified Coulomb J-Engine
-- ============================================================================

/-- **Unified 3D Hermite Kernel `R[tx, ty, tz]` (`gint_rkernel.c`):**
    Assembled from 1D `GINTA` matrices `𝒢(s_α)` and arbitrary radial weights `W`
    (Coulomb `1/r₁₂`, Gaussian nucleus, Breit `r₁₂`, or contact `δ`). -/
def hermiteKernel3D (W : ℕ → ℝ) (sx sy sz : ℝ) (M tx ty tz : ℕ) : ℝ :=
  ∑ kx ∈ Finset.range (M + 1), ∑ ky ∈ Finset.range (M + 1), ∑ kz ∈ Finset.range (M + 1),
    gintaMat sx tx kx * gintaMat sy ty ky * gintaMat sz tz kz * W (kx + ky + kz)

/-- **Unified 2-Electron Contraction `(E1 | W | E2)` (`gint_rint.c`):**
    Contracts any bra Hermite table `E1` and ket Hermite table `E2` against ONE kernel `R`
    with ket parity `(-1)^{t₂+u₂+v₂}`. -/
def unified2eContract (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ)
    (E1 E2 : ℕ → ℕ → ℕ → ℝ) : ℝ :=
  ∑ t1 ∈ Finset.range (L1 + 1), ∑ u1 ∈ Finset.range (L1 + 1), ∑ v1 ∈ Finset.range (L1 + 1),
    E1 t1 u1 v1 *
      ∑ t2 ∈ Finset.range (L2 + 1), ∑ u2 ∈ Finset.range (L2 + 1), ∑ v2 ∈ Finset.range (L2 + 1),
        (-1 : ℝ) ^ (t2 + u2 + v2) *
          hermiteKernel3D W sx sy sz (L1 + L2) (t1 + t2) (u1 + u2) (v1 + v2) *
          E2 t2 u2 v2

/-- **A5 (Unified Hermite Kernel Equals Axis-Separated `jengineAxisContract`):**
    For any bra/ket Hermite expansions `E1, E2` and any radial weight sequence `W`,
    the single-kernel contraction `unified2eContract` coincides identically with
    Sasaki's 1D `GINTA` axis-separated contraction `jengineAxisContract`. -/
theorem unified2eContract_eq_jengineAxisContract
    (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ)
    (E1 E2 : ℕ → ℕ → ℕ → ℝ) :
    unified2eContract W sx sy sz L1 L2 E1 E2 =
      ∑ t1 ∈ Finset.range (L1 + 1), ∑ u1 ∈ Finset.range (L1 + 1), ∑ v1 ∈ Finset.range (L1 + 1),
        E1 t1 u1 v1 * jengineAxisContract W sx sy sz L1 L2 E2 t1 u1 v1 := by
  unfold unified2eContract
  refine Finset.sum_congr rfl fun t1 _ => Finset.sum_congr rfl fun u1 _ =>
    Finset.sum_congr rfl fun v1 _ => ?_
  rw [jengineAxisContract_eq_direct]
  refine congrArg (E1 t1 u1 v1 * ·) ?_
  refine Finset.sum_congr rfl fun t2 _ => Finset.sum_congr rfl fun u2 _ =>
    Finset.sum_congr rfl fun v2 _ => ?_
  unfold hermiteKernel3D
  simp only [Finset.mul_sum, Finset.sum_mul]
  refine Finset.sum_congr rfl fun kx _ => Finset.sum_congr rfl fun ky _ =>
    Finset.sum_congr rfl fun kz _ => ?_
  rw [pow_add, pow_add]
  ring

private theorem unified2eContract_add (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ)
    (E_bra A B : ℕ → ℕ → ℕ → ℝ) :
    unified2eContract W sx sy sz L1 L2 E_bra (fun t u v => A t u v + B t u v) =
    unified2eContract W sx sy sz L1 L2 E_bra A +
    unified2eContract W sx sy sz L1 L2 E_bra B := by
  unfold unified2eContract
  simp only [mul_add, Finset.sum_add_distrib]

private theorem unified2eContract_smul (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ)
    (E_bra : ℕ → ℕ → ℕ → ℝ) (a : ℝ) (A : ℕ → ℕ → ℕ → ℝ) :
    unified2eContract W sx sy sz L1 L2 E_bra (fun t u v => a * A t u v) =
    a * unified2eContract W sx sy sz L1 L2 E_bra A := by
  unfold unified2eContract
  simp only [Finset.mul_sum]
  refine Finset.sum_congr rfl fun t1 _ => Finset.sum_congr rfl fun u1 _ =>
    Finset.sum_congr rfl fun v1 _ => Finset.sum_congr rfl fun t2 _ =>
      Finset.sum_congr rfl fun u2 _ => Finset.sum_congr rfl fun v2 _ => by ring

private theorem unified2eContract_sum {α : Type*} (s : Finset α)
    (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ)
    (E_bra : ℕ → ℕ → ℕ → ℝ) (F : α → ℕ → ℕ → ℕ → ℝ) :
    unified2eContract W sx sy sz L1 L2 E_bra (fun t u v => ∑ i ∈ s, F i t u v) =
    ∑ i ∈ s, unified2eContract W sx sy sz L1 L2 E_bra (F i) := by
  induction s using Finset.cons_induction with
  | empty =>
      unfold unified2eContract
      simp
  | cons a s ha ih =>
      simp only [Finset.sum_cons]
      rw [unified2eContract_add, ih]

/-- **A6 (5-Component Unified Coulomb J-Engine Equivalence, `gint_sym_rjk.c`):**
    Combining the 1-component large-component density `D_LL` and 4-component small-component
    density `D_SS` (with spin-trace signs `z_q = (+1, -1, -1, -1)` and factor `c_SS = 1/(4c²)`)
    into ONE Hermite density `ρ_tot(t₂,u₂,v₂)` and contracting once against `hermiteKernel3D`
    yields the exact sum of the 5 separate Coulomb J contractions. -/
theorem unified_j_five_component_eq {ι : Type*} (S_ket : Finset ι)
    (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ)
    (c_ss : ℝ) (z_q : Fin 4 → ℝ)
    (E_bra : ℕ → ℕ → ℕ → ℝ)
    (D_ll : ι → ℝ) (E_ll : ι → ℕ → ℕ → ℕ → ℝ)
    (D_ss : Fin 4 → ι → ℝ) (E_ss : Fin 4 → ι → ℕ → ℕ → ℕ → ℝ) :
    unified2eContract W sx sy sz L1 L2 E_bra
      (fun t2 u2 v2 =>
        ∑ c ∈ S_ket,
          (D_ll c * E_ll c t2 u2 v2 +
           c_ss * ∑ q : Fin 4, z_q q * D_ss q c * E_ss q c t2 u2 v2)) =
      (∑ c ∈ S_ket, D_ll c * unified2eContract W sx sy sz L1 L2 E_bra (E_ll c)) +
      c_ss * ∑ q : Fin 4, z_q q *
        (∑ c ∈ S_ket, D_ss q c * unified2eContract W sx sy sz L1 L2 E_bra (E_ss q c)) := by
  rw [unified2eContract_sum S_ket W sx sy sz L1 L2 E_bra
        (fun c t2 u2 v2 => D_ll c * E_ll c t2 u2 v2 +
          c_ss * ∑ q : Fin 4, z_q q * D_ss q c * E_ss q c t2 u2 v2)]
  have hterm : ∀ c : ι,
      unified2eContract W sx sy sz L1 L2 E_bra
        (fun t2 u2 v2 => D_ll c * E_ll c t2 u2 v2 +
          c_ss * ∑ q : Fin 4, z_q q * D_ss q c * E_ss q c t2 u2 v2) =
      D_ll c * unified2eContract W sx sy sz L1 L2 E_bra (E_ll c) +
      c_ss * ∑ q : Fin 4, z_q q * (D_ss q c * unified2eContract W sx sy sz L1 L2 E_bra (E_ss q c)) := by
    intro c
    rw [unified2eContract_add W sx sy sz L1 L2 E_bra
          (fun t2 u2 v2 => D_ll c * E_ll c t2 u2 v2)
          (fun t2 u2 v2 => c_ss * ∑ q : Fin 4, z_q q * D_ss q c * E_ss q c t2 u2 v2)]
    rw [unified2eContract_smul W sx sy sz L1 L2 E_bra (D_ll c) (E_ll c)]
    rw [unified2eContract_smul W sx sy sz L1 L2 E_bra c_ss
          (fun t2 u2 v2 => ∑ q : Fin 4, z_q q * D_ss q c * E_ss q c t2 u2 v2)]
    rw [unified2eContract_sum (Finset.univ : Finset (Fin 4)) W sx sy sz L1 L2 E_bra
          (fun q t2 u2 v2 => z_q q * D_ss q c * E_ss q c t2 u2 v2)]
    refine congrArg (D_ll c * unified2eContract W sx sy sz L1 L2 E_bra (E_ll c) + c_ss * ·) ?_
    refine Finset.sum_congr rfl fun q _ => ?_
    rw [unified2eContract_smul W sx sy sz L1 L2 E_bra (z_q q * D_ss q c) (E_ss q c), mul_assoc]
  simp_rw [hterm, Finset.sum_add_distrib, ← Finset.mul_sum]
  refine congrArg ((∑ c ∈ S_ket, D_ll c * unified2eContract W sx sy sz L1 L2 E_bra (E_ll c)) + c_ss * ·) ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun q _ => ?_
  rw [← Finset.mul_sum]

end GintFormal
