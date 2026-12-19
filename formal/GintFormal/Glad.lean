import GintFormal.Prelude

/-!
# Section 3.1: Sasaki's GLAD Recurrence (`FIAD` / `gint_glad_step`)

Complete step-by-step formalization of Sasaki's differential-operator algebra for
replacing Cartesian polynomial factors `(x - X_a)^{l_a} (x - X_b)^{l_b}` by center
derivatives `∂^k / ∂X^k` acting on `exp(-γ (x - X)^2)`.
-/

open Real

namespace GintFormal

noncomputable section

/-- 1D primitive Gaussian centered at `X` with exponent `γ`: `exp(-γ (x - X)^2)`. -/
def gauss1d (γ x X : ℝ) : ℝ :=
  Real.exp (-γ * (x - X) ^ 2)

/-- Helper: `deriv f` of a `C^∞` function is `C^∞`. -/
theorem contDiff_deriv_infty {f : ℝ → ℝ} (hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f) :
    ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (deriv f) :=
  contDiff_infty.mpr fun n => (contDiff_infty.mp hf (n + 1)).deriv'

/-- Helper: `iteratedDeriv k f` of a `C^∞` function is `C^∞`. -/
theorem contDiff_iteratedDeriv_infty {f : ℝ → ℝ} (hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f) :
    ∀ k : ℕ, ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (iteratedDeriv k f)
  | 0 => by simpa [iteratedDeriv_zero] using hf
  | k + 1 => by
      rw [iteratedDeriv_succ]
      exact contDiff_deriv_infty (contDiff_iteratedDeriv_infty hf k)

/-- Helper: `iteratedDeriv k f` of a `C^∞` function is differentiable at every point. -/
theorem differentiableAt_iteratedDeriv_infty {f : ℝ → ℝ}
    (hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f) (k : ℕ) (x : ℝ) :
    DifferentiableAt ℝ (iteratedDeriv k f) x :=
  ((contDiff_infty.mp hf (k + 1)).differentiable_iteratedDeriv' k).differentiableAt

/-- `X ↦ exp(-γ (x - X)^2)` is smooth (`C^∞`) on `ℝ`. -/
theorem contDiff_gauss1d_X (γ x : ℝ) :
    ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (fun X : ℝ => gauss1d γ x X) := by
  unfold gauss1d
  fun_prop

/-- `x ↦ exp(-γ (x - X)^2)` is smooth (`C^∞`) on `ℝ`. -/
theorem contDiff_gauss1d_x (γ X : ℝ) :
    ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (fun x : ℝ => gauss1d γ x X) := by
  unfold gauss1d
  fun_prop

/-- **Step 1a:** First derivative of `exp(-γ (x - X)^2)` with respect to the center `X`:
    `∂/∂X exp(-γ (x - X)^2) = 2 γ (x - X) exp(-γ (x - X)^2)`. -/
theorem hasDerivAt_gauss1d_X (γ x X : ℝ) :
    HasDerivAt (fun t : ℝ => gauss1d γ x t) (2 * γ * (x - X) * gauss1d γ x X) X := by
  unfold gauss1d
  have h1 : HasDerivAt (fun t : ℝ => x - t) (-1 : ℝ) X := by
    simpa using (hasDerivAt_const X x).fun_sub (hasDerivAt_id' X)
  have h2 : HasDerivAt (fun t : ℝ => (x - t) ^ 2) (2 * (x - X) ^ (2 - 1) * (-1)) X :=
    h1.pow 2
  have h3 : HasDerivAt (fun t : ℝ => -γ * (x - t) ^ 2)
      (-γ * (2 * (x - X) ^ (2 - 1) * (-1))) X :=
    h2.const_mul (-γ)
  have h4 := h3.exp
  convert h4 using 1
  ring

theorem deriv_gauss1d_X (γ x X : ℝ) :
    deriv (fun t : ℝ => gauss1d γ x t) X = 2 * γ * (x - X) * gauss1d γ x X :=
  (hasDerivAt_gauss1d_X γ x X).deriv

/-- **Step 1b (Fundamental multiplication identity):**
    `(x - X) exp(-γ (x - X)^2) = (1 / (2γ)) (∂/∂X) exp(-γ (x - X)^2)` for `γ ≠ 0`. -/
theorem mul_x_sub_X_gauss1d (γ x X : ℝ) (hγ : γ ≠ 0) :
    (x - X) * gauss1d γ x X = (1 / (2 * γ)) * deriv (fun t : ℝ => gauss1d γ x t) X := by
  rw [deriv_gauss1d_X]
  field_simp [hγ]

/-- **Step 1c (Shifted center identity):**
    `(x - A) exp(-γ (x - X)^2) = (X - A) exp(-γ (x - X)^2) + (1 / (2γ)) (∂/∂X) exp(-γ (x - X)^2)`. -/
theorem mul_x_sub_A_gauss1d (γ x X A : ℝ) (hγ : γ ≠ 0) :
    (x - A) * gauss1d γ x X =
      (X - A) * gauss1d γ x X + (1 / (2 * γ)) * deriv (fun t : ℝ => gauss1d γ x t) X := by
  calc
    (x - A) * gauss1d γ x X
        = ((X - A) + (x - X)) * gauss1d γ x X := by ring
    _ = (X - A) * gauss1d γ x X + (x - X) * gauss1d γ x X := by ring
    _ = (X - A) * gauss1d γ x X + (1 / (2 * γ)) * deriv (fun t : ℝ => gauss1d γ x t) X := by
          rw [mul_x_sub_X_gauss1d γ x X hγ]

/-- **Relation between center derivatives `∂^k/∂X^k` and coordinate derivatives `∂^k/∂x^k`:**
    For any smooth function `f : ℝ → ℝ`, `d^k/dX^k [f(x - X)] = (-1)^k f^{(k)}(x - X)`. -/
theorem iteratedDeriv_comp_const_sub {f : ℝ → ℝ} (hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f)
    (c : ℝ) (k : ℕ) :
    ∀ X : ℝ, iteratedDeriv k (fun t => f (c - t)) X = (-1 : ℝ) ^ k * iteratedDeriv k f (c - X) := by
  induction k with
  | zero =>
      intro X
      simp [iteratedDeriv_zero]
  | succ k ih =>
      intro X
      have hfun : iteratedDeriv k (fun t => f (c - t)) =
          fun t => (-1 : ℝ) ^ k * iteratedDeriv k f (c - t) := funext ih
      rw [iteratedDeriv_succ, hfun]
      have hdiff : DifferentiableAt ℝ (iteratedDeriv k f) (c - X) :=
        differentiableAt_iteratedDeriv_infty hf k (c - X)
      have hsub : HasDerivAt (fun t : ℝ => c - t) (-1 : ℝ) X := by
        simpa using (hasDerivAt_const X c).fun_sub (hasDerivAt_id' X)
      have hcomp : HasDerivAt (fun t : ℝ => iteratedDeriv k f (c - t))
          (deriv (iteratedDeriv k f) (c - X) * (-1)) X :=
        HasDerivAt.comp X hdiff.hasDerivAt hsub
      have hmul := hcomp.const_mul ((-1 : ℝ) ^ k)
      rw [hmul.deriv, ← iteratedDeriv_succ]
      ring

/-- In particular, `∂^k/∂X^k exp(-γ (x - X)^2) = (-1)^k ∂^k/∂x^k exp(-γ (x - X)^2)`. -/
theorem iteratedDeriv_gauss1d_X_eq_neg_x (γ x X : ℝ) (k : ℕ) :
    iteratedDeriv k (fun t => gauss1d γ x t) X =
      (-1 : ℝ) ^ k * iteratedDeriv k (fun u => gauss1d γ u X) x := by
  let f : ℝ → ℝ := fun u => Real.exp (-γ * u ^ 2)
  have hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f := by
    dsimp [f]
    fun_prop
  have hX : iteratedDeriv k (fun t => f (x - t)) X = (-1 : ℝ) ^ k * iteratedDeriv k f (x - X) :=
    iteratedDeriv_comp_const_sub hf x k X
  have hx : ∀ k', ∀ u, iteratedDeriv k' (fun t => f (t - X)) u = iteratedDeriv k' f (u - X) := by
    intro k'
    induction k' with
    | zero => intro u; simp [iteratedDeriv_zero]
    | succ k' ih' =>
        intro u
        have hfun' : iteratedDeriv k' (fun t => f (t - X)) = fun t => iteratedDeriv k' f (t - X) :=
          funext ih'
        rw [iteratedDeriv_succ, hfun']
        have hdiff' : DifferentiableAt ℝ (iteratedDeriv k' f) (u - X) :=
          differentiableAt_iteratedDeriv_infty hf k' (u - X)
        have hsub' : HasDerivAt (fun t : ℝ => t - X) (1 : ℝ) u := by
          simpa using (hasDerivAt_id' u).fun_sub (hasDerivAt_const u X)
        have hcomp' : HasDerivAt (fun t : ℝ => iteratedDeriv k' f (t - X))
            (deriv (iteratedDeriv k' f) (u - X) * 1) u := by
          simpa [Function.comp_def] using hdiff'.hasDerivAt.comp u hsub'
        rw [hcomp'.deriv, mul_one, ← iteratedDeriv_succ]
  have hfx : (fun u => gauss1d γ u X) = fun u => f (u - X) := rfl
  have hfX : (fun t => gauss1d γ x t) = fun t => f (x - t) := rfl
  rw [hfX, hfx, hX, hx k x]

/-- **Two-term Leibniz identity for multiplying by a linear factor `(X - A)`:**
    `d^k/dX^k [(X - A) f(X)] = (X - A) f^{(k)}(X) + k f^{(k-1)}(X)`. -/
theorem iteratedDeriv_linear_mul {f : ℝ → ℝ} (hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f) (A : ℝ) :
    ∀ (k : ℕ) (X : ℝ),
      iteratedDeriv k (fun t => (t - A) * f t) X =
        (X - A) * iteratedDeriv k f X +
        (if k = 0 then 0 else (k : ℝ) * iteratedDeriv (k - 1) f X) := by
  intro k
  induction k with
  | zero =>
      intro X
      simp [iteratedDeriv_zero]
  | succ k ih =>
      intro X
      have hfun : iteratedDeriv k (fun t => (t - A) * f t) =
          fun t => (t - A) * iteratedDeriv k f t +
            (if k = 0 then 0 else (k : ℝ) * iteratedDeriv (k - 1) f t) := funext ih
      rw [iteratedDeriv_succ, hfun]
      have hd_k : HasDerivAt (iteratedDeriv k f) (iteratedDeriv (k + 1) f X) X := by
        rw [iteratedDeriv_succ]
        exact (differentiableAt_iteratedDeriv_infty hf k X).hasDerivAt
      have hlin : HasDerivAt (fun t : ℝ => t - A) (1 : ℝ) X := by
        simpa using (hasDerivAt_id' X).fun_sub (hasDerivAt_const X A)
      have hterm1 : HasDerivAt (fun t : ℝ => (t - A) * iteratedDeriv k f t)
          (1 * iteratedDeriv k f X + (X - A) * iteratedDeriv (k + 1) f X) X :=
        hlin.mul hd_k
      cases k with
      | zero =>
          simp only [↓reduceIte, add_zero, Nat.add_eq_zero_iff, one_ne_zero, and_false,
            Nat.add_sub_cancel]
          rw [hterm1.deriv]
          ring
      | succ k' =>
          simp only [Nat.succ_ne_zero, ↓reduceIte, Nat.add_sub_cancel]
          have hd_prev : HasDerivAt (iteratedDeriv k' f) (iteratedDeriv (k' + 1) f X) X := by
            rw [iteratedDeriv_succ]
            exact (differentiableAt_iteratedDeriv_infty hf k' X).hasDerivAt
          have hterm2 : HasDerivAt (fun t : ℝ => ((k' + 1 : ℕ) : ℝ) * iteratedDeriv k' f t)
              (((k' + 1 : ℕ) : ℝ) * iteratedDeriv (k' + 1) f X) X :=
            hd_prev.const_mul _
          rw [(hterm1.fun_add hterm2).deriv]
          push_cast
          ring

/-- **Sasaki's single GLAD recurrence step** (`FIAD` / `gint_glad_step`):
    `q'_k = (k + 1) q_{k+1} + shift * q_k + inv2g * q_{k-1}` (with `q_{-1} = 0`). -/
def gladStep (q : ℕ → ℝ) (shift inv2g : ℝ) (k : ℕ) : ℝ :=
  ((k + 1 : ℕ) : ℝ) * q (k + 1) + shift * q k + (if k = 0 then 0 else inv2g * q (k - 1))

/-- Degree preservation: if `q k = 0` for `k > d`, then `gladStep q shift inv2g k = 0` for `k > d + 1`. -/
theorem gladStep_eq_zero_of_gt {q : ℕ → ℝ} {d : ℕ} (hq : ∀ k > d, q k = 0)
    (shift inv2g : ℝ) {k : ℕ} (hk : k > d + 1) :
    gladStep q shift inv2g k = 0 := by
  unfold gladStep
  have h1 : q (k + 1) = 0 := hq (k + 1) (by omega)
  have h2 : q k = 0 := hq k (by omega)
  have h3 : k ≠ 0 := by omega
  have h4 : q (k - 1) = 0 := hq (k - 1) (by omega)
  simp [h1, h2, h3, h4]

/-- **Core GLAD Soundness Theorem (Section 3.1, Eq. `eq:glad`):**
    If `P(x) exp(-γ(x-X)^2) = ∑_{k=0}^d q_k ∂^k/∂X^k exp(-γ(x-X)^2)` for all `X` (where `q_k`
    are scalar coefficients with `q_k = 0` for `k > d`), then multiplying by `(x - A)` yields
    `(x - A) P(x) exp(-γ(x-X)^2) = ∑_{k=0}^{d+1} q'_k ∂^k/∂X^k exp(-γ(x-X)^2)`
    with `q'_k = gladStep q (X - A) (1 / (2γ)) k`. -/
theorem gladStep_sound
    {γ x X A : ℝ} (hγ : γ ≠ 0) {d : ℕ} {q : ℕ → ℝ} (hq : ∀ k > d, q k = 0)
    {P_val : ℝ}
    (hP : P_val * gauss1d γ x X =
      ∑ k ∈ Finset.range (d + 1), q k * iteratedDeriv k (fun t => gauss1d γ x t) X) :
    (x - A) * (P_val * gauss1d γ x X) =
      ∑ k ∈ Finset.range (d + 2),
        gladStep q (X - A) (1 / (2 * γ)) k * iteratedDeriv k (fun t => gauss1d γ x t) X := by
  have hg : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (fun t : ℝ => gauss1d γ x t) := contDiff_gauss1d_X γ x
  -- Step 1: Move (x - A) inside ∂^k/∂X^k and apply the shifted identity + two-term Leibniz rule.
  have hterm : ∀ k : ℕ,
      (x - A) * iteratedDeriv k (fun t => gauss1d γ x t) X =
        (if k = 0 then 0 else (k : ℝ) * iteratedDeriv (k - 1) (fun t => gauss1d γ x t) X)
        + (X - A) * iteratedDeriv k (fun t => gauss1d γ x t) X
        + (1 / (2 * γ)) * iteratedDeriv (k + 1) (fun t => gauss1d γ x t) X := by
    intro k
    have hcomm : (x - A) * iteratedDeriv k (fun t => gauss1d γ x t) X =
        iteratedDeriv k (fun t => (x - A) * gauss1d γ x t) X := by
      rw [iteratedDeriv_const_mul_field]
    have hrew : (fun t => (x - A) * gauss1d γ x t) =
        fun t => (t - A) * gauss1d γ x t + (1 / (2 * γ)) * deriv (fun u => gauss1d γ x u) t := by
      funext t
      exact mul_x_sub_A_gauss1d γ x t A hγ
    have h1 : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (fun t => (t - A) * gauss1d γ x t) := by
      have : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (fun t : ℝ => t - A) := by fun_prop
      exact this.mul hg
    have h2 : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞)
        (fun t => (1 / (2 * γ)) * deriv (fun u => gauss1d γ x u) t) := by
      have hd : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (deriv (fun u => gauss1d γ x u)) :=
        contDiff_deriv_infty hg
      exact contDiff_const.mul hd
    have hadd : iteratedDeriv k
        (fun t => (t - A) * gauss1d γ x t + (1 / (2 * γ)) * deriv (fun u => gauss1d γ x u) t) X =
        iteratedDeriv k (fun t => (t - A) * gauss1d γ x t) X
        + iteratedDeriv k (fun t => (1 / (2 * γ)) * deriv (fun u => gauss1d γ x u) t) X := by
      -- Prove iteratedDeriv of a sum of smooth functions by induction on k
      have aux : ∀ n : ℕ, ∀ f₁ f₂ : ℝ → ℝ,
          ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f₁ → ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f₂ →
          ∀ y, iteratedDeriv n (fun t => f₁ t + f₂ t) y =
            iteratedDeriv n f₁ y + iteratedDeriv n f₂ y := by
        intro n
        induction n with
        | zero => intro f₁ f₂ _ _ y; simp [iteratedDeriv_zero]
        | succ n ihn =>
            intro f₁ f₂ hf₁ hf₂ y
            have hf_eq : iteratedDeriv n (fun t => f₁ t + f₂ t) =
                fun t => iteratedDeriv n f₁ t + iteratedDeriv n f₂ t :=
              funext (ihn f₁ f₂ hf₁ hf₂)
            rw [iteratedDeriv_succ, hf_eq]
            have d1 := (differentiableAt_iteratedDeriv_infty hf₁ n y).hasDerivAt
            have d2 := (differentiableAt_iteratedDeriv_infty hf₂ n y).hasDerivAt
            rw [(d1.fun_add d2).deriv, ← iteratedDeriv_succ, ← iteratedDeriv_succ]
      exact aux k _ _ h1 h2 X
    have hderiv_shift :
        iteratedDeriv k (fun t => (1 / (2 * γ)) * deriv (fun u => gauss1d γ x u) t) X =
        (1 / (2 * γ)) * iteratedDeriv (k + 1) (fun t => gauss1d γ x t) X := by
      rw [iteratedDeriv_const_mul_field, ← iteratedDeriv_succ']
    calc
      (x - A) * iteratedDeriv k (fun t => gauss1d γ x t) X
          = iteratedDeriv k (fun t => (x - A) * gauss1d γ x t) X := hcomm
      _ = iteratedDeriv k
            (fun t => (t - A) * gauss1d γ x t + (1 / (2 * γ)) * deriv (fun u => gauss1d γ x u) t) X := by
              rw [hrew]
      _ = iteratedDeriv k (fun t => (t - A) * gauss1d γ x t) X
            + iteratedDeriv k (fun t => (1 / (2 * γ)) * deriv (fun u => gauss1d γ x u) t) X := hadd
      _ = ((X - A) * iteratedDeriv k (fun t => gauss1d γ x t) X
            + (if k = 0 then 0 else (k : ℝ) * iteratedDeriv (k - 1) (fun t => gauss1d γ x t) X))
            + (1 / (2 * γ)) * iteratedDeriv (k + 1) (fun t => gauss1d γ x t) X := by
              rw [iteratedDeriv_linear_mul hg A k X, hderiv_shift]
      _ = (if k = 0 then 0 else (k : ℝ) * iteratedDeriv (k - 1) (fun t => gauss1d γ x t) X)
            + (X - A) * iteratedDeriv k (fun t => gauss1d γ x t) X
            + (1 / (2 * γ)) * iteratedDeriv (k + 1) (fun t => gauss1d γ x t) X := by ring
  -- Step 2: Substitute hterm into the sum and re-index each of the three sums.
  let D : ℕ → ℝ := fun k => iteratedDeriv k (fun t => gauss1d γ x t) X
  have hsum1 :
      ∑ k ∈ Finset.range (d + 1), q k * (if k = 0 then 0 else (k : ℝ) * D (k - 1)) =
      ∑ k ∈ Finset.range (d + 2), (((k + 1 : ℕ) : ℝ) * q (k + 1)) * D k := by
    rw [Finset.sum_range_succ']
    simp only [↓reduceIte, mul_zero, add_zero, Nat.add_sub_cancel]
    rw [Finset.sum_range_succ, Finset.sum_range_succ]
    have hqd1 : q (d + 1) = 0 := hq (d + 1) (by omega)
    have hqd2 : q (d + 2) = 0 := hq (d + 2) (by omega)
    simp only [hqd1, hqd2, mul_zero, zero_mul, add_zero]
    refine Finset.sum_congr rfl fun k _ => ?_
    simp only [Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceIte]
    ring
  have hsum2 :
      ∑ k ∈ Finset.range (d + 1), q k * ((X - A) * D k) =
      ∑ k ∈ Finset.range (d + 2), ((X - A) * q k) * D k := by
    rw [Finset.sum_range_succ (n := d + 1)]
    have hqd1 : q (d + 1) = 0 := hq (d + 1) (by omega)
    simp only [hqd1, mul_zero, zero_mul, add_zero]
    refine Finset.sum_congr rfl fun k _ => by ring
  have hsum3 :
      ∑ k ∈ Finset.range (d + 1), q k * ((1 / (2 * γ)) * D (k + 1)) =
      ∑ k ∈ Finset.range (d + 2), (if k = 0 then 0 else (1 / (2 * γ)) * q (k - 1)) * D k := by
    rw [Finset.sum_range_succ' (n := d + 1)]
    simp only [↓reduceIte, zero_mul, add_zero, Nat.add_sub_cancel]
    refine Finset.sum_congr rfl fun k _ => ?_
    simp only [Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceIte]
    ring
  calc
    (x - A) * (P_val * gauss1d γ x X)
        = (x - A) * ∑ k ∈ Finset.range (d + 1), q k * D k := by rw [hP]
    _ = ∑ k ∈ Finset.range (d + 1), q k * ((x - A) * D k) := by
          rw [Finset.mul_sum]
          refine Finset.sum_congr rfl fun k _ => by ring
    _ = ∑ k ∈ Finset.range (d + 1),
          (q k * (if k = 0 then 0 else (k : ℝ) * D (k - 1))
           + q k * ((X - A) * D k)
           + q k * ((1 / (2 * γ)) * D (k + 1))) := by
          refine Finset.sum_congr rfl fun k _ => ?_
          rw [hterm k]
          ring
    _ = (∑ k ∈ Finset.range (d + 1), q k * (if k = 0 then 0 else (k : ℝ) * D (k - 1)))
        + (∑ k ∈ Finset.range (d + 1), q k * ((X - A) * D k))
        + (∑ k ∈ Finset.range (d + 1), q k * ((1 / (2 * γ)) * D (k + 1))) := by
          rw [Finset.sum_add_distrib, Finset.sum_add_distrib]
    _ = (∑ k ∈ Finset.range (d + 2), (((k + 1 : ℕ) : ℝ) * q (k + 1)) * D k)
        + (∑ k ∈ Finset.range (d + 2), ((X - A) * q k) * D k)
        + (∑ k ∈ Finset.range (d + 2), (if k = 0 then 0 else (1 / (2 * γ)) * q (k - 1)) * D k) := by
          rw [hsum1, hsum2, hsum3]
    _ = ∑ k ∈ Finset.range (d + 2),
          gladStep q (X - A) (1 / (2 * γ)) k * D k := by
          rw [← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
          refine Finset.sum_congr rfl fun k _ => ?_
          unfold gladStep
          ring

/-- Iterated GLAD polynomial for `(x - X_a)^{l_a} (x - X_b)^{l_b}` starting from `q^{(0,0)} = δ_{k,0}`. -/
def gladPoly (la lb : ℕ) (shiftA shiftB inv2g : ℝ) : ℕ → ℝ :=
  match la, lb with
  | 0, 0 => fun k => if k = 0 then 1 else 0
  | la + 1, 0 => gladStep (gladPoly la 0 shiftA shiftB inv2g) shiftA inv2g
  | la, lb + 1 => gladStep (gladPoly la lb shiftA shiftB inv2g) shiftB inv2g

/-- Degree bound for `gladPoly`: all coefficients with `k > la + lb` vanish. -/
theorem gladPoly_eq_zero_of_gt (la lb : ℕ) (shiftA shiftB inv2g : ℝ) :
    ∀ k > la + lb, gladPoly la lb shiftA shiftB inv2g k = 0 := by
  induction lb generalizing la with
  | zero =>
      induction la with
      | zero =>
          intro k hk
          simp [gladPoly]
          omega
      | succ la ih =>
          intro k hk
          simpa [gladPoly] using gladStep_eq_zero_of_gt ih shiftA inv2g (by omega)
  | succ lb ih =>
      intro k hk
      simpa [gladPoly, Nat.add_assoc] using
        gladStep_eq_zero_of_gt (ih la) shiftB inv2g (by omega)

/-- **Full 1D GLAD Representation Theorem:**
    `(x - X_a)^{l_a} (x - X_b)^{l_b} exp(-γ (x - X)^2) = ∑_{k=0}^{l_a + l_b} Q_k ∂^k/∂X^k exp(-γ (x - X)^2)`. -/
theorem gladPoly_sound (γ x X Xa Xb : ℝ) (hγ : γ ≠ 0) (la lb : ℕ) :
    (x - Xa) ^ la * (x - Xb) ^ lb * gauss1d γ x X =
      ∑ k ∈ Finset.range (la + lb + 1),
        gladPoly la lb (X - Xa) (X - Xb) (1 / (2 * γ)) k *
          iteratedDeriv k (fun t => gauss1d γ x t) X := by
  induction lb generalizing la with
  | zero =>
      induction la with
      | zero =>
          simp [gladPoly, iteratedDeriv_zero]
      | succ la ih =>
          have hstep := gladStep_sound hγ
            (gladPoly_eq_zero_of_gt la 0 (X - Xa) (X - Xb) (1 / (2 * γ)))
            (A := Xa) (P_val := (x - Xa) ^ la * (x - Xb) ^ 0) ih
          calc
            (x - Xa) ^ (la + 1) * (x - Xb) ^ 0 * gauss1d γ x X
                = (x - Xa) * ((x - Xa) ^ la * (x - Xb) ^ 0 * gauss1d γ x X) := by ring
            _ = ∑ k ∈ Finset.range (la + 0 + 2),
                  gladStep (gladPoly la 0 (X - Xa) (X - Xb) (1 / (2 * γ))) (X - Xa) (1 / (2 * γ)) k
                    * iteratedDeriv k (fun t => gauss1d γ x t) X := hstep
            _ = ∑ k ∈ Finset.range (la + 1 + 0 + 1),
                  gladPoly (la + 1) 0 (X - Xa) (X - Xb) (1 / (2 * γ)) k
                    * iteratedDeriv k (fun t => gauss1d γ x t) X := by
                  simp [gladPoly, Nat.add_assoc]
  | succ lb ih =>
      have hstep := gladStep_sound hγ
        (gladPoly_eq_zero_of_gt la lb (X - Xa) (X - Xb) (1 / (2 * γ)))
        (A := Xb) (P_val := (x - Xa) ^ la * (x - Xb) ^ lb) (ih la)
      calc
        (x - Xa) ^ la * (x - Xb) ^ (lb + 1) * gauss1d γ x X
            = (x - Xb) * ((x - Xa) ^ la * (x - Xb) ^ lb * gauss1d γ x X) := by ring
        _ = ∑ k ∈ Finset.range (la + lb + 2),
              gladStep (gladPoly la lb (X - Xa) (X - Xb) (1 / (2 * γ))) (X - Xb) (1 / (2 * γ)) k
                * iteratedDeriv k (fun t => gauss1d γ x t) X := hstep
        _ = ∑ k ∈ Finset.range (la + (lb + 1) + 1),
              gladPoly la (lb + 1) (X - Xa) (X - Xb) (1 / (2 * γ)) k
                * iteratedDeriv k (fun t => gauss1d γ x t) X := by
              simp [gladPoly, Nat.add_assoc]

/-- **Worked example verification (`d = 0 → 1 → 2` in Section 3.1):**
    `Q^{(2,0)}_0 = (X - A)^2 + 1/(2γ)`, `Q^{(2,0)}_1 = (X - A)/γ`, `Q^{(2,0)}_2 = 1/(4γ^2)`. -/
theorem glad_deg2_example (shift γ : ℝ) (hγ : γ ≠ 0) :
    gladPoly 2 0 shift 0 (1 / (2 * γ)) 0 = shift ^ 2 + 1 / (2 * γ) ∧
    gladPoly 2 0 shift 0 (1 / (2 * γ)) 1 = shift / γ ∧
    gladPoly 2 0 shift 0 (1 / (2 * γ)) 2 = 1 / (4 * γ ^ 2) := by
  refine ⟨?_, ?_, ?_⟩ <;>
  · simp [gladPoly, gladStep]
    field_simp [hγ]
    ring

end

end GintFormal
