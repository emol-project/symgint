import GintFormal.Prelude
import GintFormal.Convolution

/-!
# Section 3.3: GINTA Transformation (`FFNTA`) and Sasaki Coefficients `A_{n,p}`

Complete formalization of:
1. Sasaki's combinatorial coefficients `A_{n,p}` (recurrence, closed form, and diagonal `(2p-1)!!`).
2. 1D GINTA identity for any smooth radial profile `g(s) = f(s_x^2 + s_y^2 + s_z^2)`, valid
   everywhere including `s = 0` via the non-singular form `D_s = (1/s) d/ds = 2 d/d(s^2)`.
3. Linear-molecule / mirror-plane fast path at `s_α = 0`.
4. 3D axis factorization theorem proving `Q_x Q_y Q_z f(x^2 + y^2 + z^2) = H(D_s) f` with
   `H = H_x * H_y * H_z`.
-/

open Nat

namespace GintFormal

/-- **Sasaki's universal combinatorial coefficients `A_{n,p}`**, defined by the Pascal-like
    recurrence `A_{0,0} = 1`, `A_{n+1, p} = A_{n, p} + (n - 2p + 2) A_{n, p-1}`. -/
def sasakiA : ℕ → ℕ → ℕ
  | 0, 0 => 1
  | 0, _ + 1 => 0
  | _ + 1, 0 => 1
  | n + 1, p + 1 => sasakiA n (p + 1) + (n - 2 * p) * sasakiA n p

/-- `A_{n,0} = 1` for all `n`. -/
theorem sasakiA_zero (n : ℕ) : sasakiA n 0 = 1 := by
  cases n <;> rfl

/-- Boundary vanishing: `A_{n,p} = 0` whenever `2 * p > n`. -/
theorem sasakiA_eq_zero_of_gt : ∀ n p : ℕ, n < 2 * p → sasakiA n p = 0 := by
  intro n
  induction n with
  | zero =>
      intro p hp
      cases p with
      | zero => omega
      | succ p => rfl
  | succ n ih =>
      intro p hp
      cases p with
      | zero => omega
      | succ p =>
          simp only [sasakiA]
          have h1 : sasakiA n (p + 1) = 0 := ih (p + 1) (by omega)
          by_cases hle : n < 2 * p
          · have h2 : sasakiA n p = 0 := ih p hle
            simp [h1, h2]
          · have hsub : n - 2 * p = 0 := by omega
            simp [h1, hsub]

/-- **Exact closed form (integer identity):**
    `2^p * p! * (n - 2p)! * A_{n,p} = n!` for all `2 * p ≤ n`. -/
theorem sasakiA_closed_form_nat :
    ∀ n p : ℕ, 2 * p ≤ n → 2 ^ p * p ! * (n - 2 * p)! * sasakiA n p = n ! := by
  intro n
  induction n with
  | zero =>
      intro p hp
      have hp0 : p = 0 := by omega
      subst hp0
      simp [sasakiA]
  | succ n ih =>
      intro p hp
      cases p with
      | zero =>
          simp [sasakiA]
      | succ p =>
          simp only [sasakiA]
          have hp_prev : 2 * p ≤ n := by omega
          have hprev := ih p hp_prev
          by_cases hcase : 2 * (p + 1) ≤ n
          · have hcur := ih (p + 1) hcase
            have heq1 : n + 1 - 2 * (p + 1) = (n - 2 * (p + 1)) + 1 := by omega
            have heq2 : n - 2 * p = (n - 2 * (p + 1)) + 2 := by omega
            have hfact1 : (n + 1 - 2 * (p + 1))! =
                (n + 1 - 2 * (p + 1)) * (n - 2 * (p + 1))! := by
              rw [heq1, Nat.factorial_succ]
            have hfact2 : (n - 2 * p)! =
                (n - 2 * p) * (n + 1 - 2 * (p + 1)) * (n - 2 * (p + 1))! := by
              have hstepA : n - 2 * p = (n + 1 - 2 * (p + 1)) + 1 := by omega
              rw [hstepA, Nat.factorial_succ, hfact1, ← hstepA, mul_assoc]
            calc
              2 ^ (p + 1) * (p + 1)! * (n + 1 - 2 * (p + 1))! *
                  (sasakiA n (p + 1) + (n - 2 * p) * sasakiA n p)
                  = (n + 1 - 2 * (p + 1)) *
                      (2 ^ (p + 1) * (p + 1)! * (n - 2 * (p + 1))! * sasakiA n (p + 1))
                    + 2 * (p + 1) *
                      (2 ^ p * p ! * ((n - 2 * p) * (n + 1 - 2 * (p + 1)) * (n - 2 * (p + 1))!)
                        * sasakiA n p) := by
                        rw [hfact1, Nat.pow_succ, Nat.factorial_succ]
                        ring
              _ = (n + 1 - 2 * (p + 1)) * n ! + 2 * (p + 1) * n ! := by
                    rw [hcur, ← hfact2, hprev]
              _ = (n + 1) * n ! := by
                    have hsum : (n + 1 - 2 * (p + 1)) + 2 * (p + 1) = n + 1 := by omega
                    rw [← Nat.add_mul, hsum]
              _ = (n + 1)! := (Nat.factorial_succ n).symm
          · -- Boundary case: n + 1 = 2 * (p + 1), so n = 2 * p + 1 and sasakiA n (p + 1) = 0
            have hn : n = 2 * p + 1 := by omega
            have hzero : sasakiA n (p + 1) = 0 := sasakiA_eq_zero_of_gt n (p + 1) (by omega)
            rw [hzero, zero_add]
            have hsub1 : n + 1 - 2 * (p + 1) = 0 := by omega
            have hsub2 : n - 2 * p = 1 := by omega
            rw [hsub1, hsub2, Nat.factorial_zero, mul_one, one_mul]
            calc
              2 ^ (p + 1) * (p + 1)! * sasakiA n p
                  = (2 * (p + 1)) * (2 ^ p * p ! * (n - 2 * p)! * sasakiA n p) := by
                      rw [hsub2, Nat.factorial_one, mul_one, Nat.pow_succ, Nat.factorial_succ]
                      ring
              _ = (n + 1) * n ! := by
                    rw [hprev]
                    have : 2 * (p + 1) = n + 1 := by omega
                    rw [this]
              _ = (n + 1)! := (Nat.factorial_succ n).symm

/-- **Real-valued closed form (Section 3.3, Eq. `eq:anp`):**
    `A_{n,p} = n! / (2^p * p! * (n - 2p)!)` for `2p ≤ n`. -/
theorem sasakiA_closed_form (n p : ℕ) (hp : 2 * p ≤ n) :
    (sasakiA n p : ℝ) = (n ! : ℝ) / ((2 : ℝ) ^ p * (p ! : ℝ) * ((n - 2 * p)! : ℝ)) := by
  have hden : ((2 : ℝ) ^ p * (p ! : ℝ) * ((n - 2 * p)! : ℝ)) ≠ 0 := by positivity
  rw [eq_div_iff hden]
  have hnat := sasakiA_closed_form_nat n p hp
  have hcast : ((2 ^ p * p ! * (n - 2 * p)! * sasakiA n p : ℕ) : ℝ) = (n ! : ℝ) := by
    exact_mod_cast hnat
  push_cast at hcast
  linarith

/-- **Diagonal identity (`s_α = 0` fast path):** `A_{2p, p} = (2p - 1)!!`.
    (In Mathlib, `(2 * p - 1)‼` is `1` for `p = 0` since `0‼ = 1`, matching `(-1)!! = 1`.) -/
theorem sasakiA_diag_doubleFactorial (p : ℕ) :
    sasakiA (2 * p) p = (2 * p - 1)‼ := by
  induction p with
  | zero =>
      simp [sasakiA]
  | succ p ih =>
      have hzero : sasakiA (2 * p + 1) (p + 1) = 0 :=
        sasakiA_eq_zero_of_gt (2 * p + 1) (p + 1) (by omega)
      have hsub1 : (2 * p + 1) - 2 * p = 1 := by omega
      have hstep1 : sasakiA (2 * (p + 1)) (p + 1) =
          sasakiA (2 * p + 1) (p + 1) + ((2 * p + 1) - 2 * p) * sasakiA (2 * p + 1) p := rfl
      have hstep2 : sasakiA (2 * p + 1) p = (2 * p + 1) * sasakiA (2 * p) p := by
        -- Prove directly from the closed form!
        have h1 := sasakiA_closed_form_nat (2 * p + 1) p (by omega)
        have h2 := sasakiA_closed_form_nat (2 * p) p (by omega)
        have hsubA : 2 * p + 1 - 2 * p = 1 := by omega
        have hsubB : 2 * p - 2 * p = 0 := by omega
        rw [hsubA, Nat.factorial_one, mul_one] at h1
        rw [hsubB, Nat.factorial_zero, mul_one] at h2
        have hpos : 0 < 2 ^ p * p ! := by positivity
        have hmul : 2 ^ p * p ! * sasakiA (2 * p + 1) p =
            2 ^ p * p ! * ((2 * p + 1) * sasakiA (2 * p) p) := by
          calc
            2 ^ p * p ! * sasakiA (2 * p + 1) p = (2 * p + 1)! := h1
            _ = (2 * p + 1) * (2 * p)! := Nat.factorial_succ (2 * p)
            _ = (2 * p + 1) * (2 ^ p * p ! * sasakiA (2 * p) p) := by rw [h2]
            _ = 2 ^ p * p ! * ((2 * p + 1) * sasakiA (2 * p) p) := by ring
        exact Nat.eq_of_mul_eq_mul_left hpos hmul
      rw [hstep1, hzero, zero_add, hsub1, one_mul, hstep2, ih]
      cases p with
      | zero => simp
      | succ p' =>
          have heq : 2 * (p' + 1 + 1) - 1 = (2 * (p' + 1) - 1) + 2 := by omega
          rw [heq, Nat.doubleFactorial_add_two]
          have : 2 * (p' + 1) - 1 + 2 = 2 * (p' + 1) + 1 := by omega
          rw [this]

/-- **1D GINTA Power Identity (Section 3.3, Eq. `eq:ginta_power`):**
    For any smooth radial profile `f : ℝ → ℝ` (so `g(s) = f(s_x^2 + s_y^2 + s_z^2)` and
    `D_s^k g(s) = 2^k f^{(k)}(s^2)` everywhere including `s = 0`) and any constant `c : ℝ`
    (representing the sum of squares of the other two axes),
    `(d/dx)^n [f(x^2 + c)] = ∑_{p=0}^{⌊n/2⌋} A_{n,p} * x^{n - 2p} * 2^{n - p} * f^{(n - p)}(x^2 + c)`. -/
theorem ginta_power_1d {f : ℝ → ℝ} (hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f) (c : ℝ) :
    ∀ (n : ℕ) (x : ℝ),
      iteratedDeriv n (fun t => f (t ^ 2 + c)) x =
        ∑ p ∈ Finset.range (n / 2 + 1),
          (sasakiA n p : ℝ) * x ^ (n - 2 * p) * (2 : ℝ) ^ (n - p) *
            iteratedDeriv (n - p) f (x ^ 2 + c) := by
  intro n
  induction n with
  | zero =>
      intro x
      simp [sasakiA, iteratedDeriv_zero]
  | succ n ih =>
      intro x
      have hfun : iteratedDeriv n (fun t => f (t ^ 2 + c)) =
          fun t => ∑ p ∈ Finset.range (n / 2 + 1),
            (sasakiA n p : ℝ) * t ^ (n - 2 * p) * (2 : ℝ) ^ (n - p) *
              iteratedDeriv (n - p) f (t ^ 2 + c) := funext ih
      rw [iteratedDeriv_succ, hfun]
      -- Differentiate each summand using product rule + chain rule
      have hterm_deriv : ∀ p ∈ Finset.range (n / 2 + 1),
          HasDerivAt
            (fun t : ℝ => (sasakiA n p : ℝ) * t ^ (n - 2 * p) * (2 : ℝ) ^ (n - p) *
              iteratedDeriv (n - p) f (t ^ 2 + c))
            ((sasakiA n p : ℝ) *
              (((n - 2 * p : ℕ) : ℝ) * x ^ (n - 2 * p - 1) * (2 : ℝ) ^ (n - p) *
                iteratedDeriv (n - p) f (x ^ 2 + c)
               + x ^ (n - 2 * p + 1) * (2 : ℝ) ^ (n - p + 1) *
                iteratedDeriv (n - p + 1) f (x ^ 2 + c))) x := by
        intro p _
        have hsq : HasDerivAt (fun t : ℝ => t ^ 2 + c) (2 * x) x := by
          have h1 : HasDerivAt (fun t : ℝ => t ^ 2) (2 * x ^ (2 - 1)) x :=
            hasDerivAt_pow 2 x
          simpa using h1.fun_add (hasDerivAt_const x c)
        have hfp : HasDerivAt (iteratedDeriv (n - p) f)
            (iteratedDeriv (n - p + 1) f (x ^ 2 + c)) (x ^ 2 + c) := by
          rw [iteratedDeriv_succ]
          exact (differentiableAt_iteratedDeriv_infty hf (n - p) (x ^ 2 + c)).hasDerivAt
        have hcomp : HasDerivAt (fun t => iteratedDeriv (n - p) f (t ^ 2 + c))
            (iteratedDeriv (n - p + 1) f (x ^ 2 + c) * (2 * x)) x := by
          simpa [Function.comp_def] using hfp.comp x hsq
        have hpow : HasDerivAt (fun t : ℝ => t ^ (n - 2 * p))
            (((n - 2 * p : ℕ) : ℝ) * x ^ (n - 2 * p - 1)) x := by
          simpa using hasDerivAt_pow (n - 2 * p) x
        have hmul := (hpow.fun_mul hcomp).const_mul ((sasakiA n p : ℝ) * (2 : ℝ) ^ (n - p))
        have hfun_eq : (fun t : ℝ => (sasakiA n p : ℝ) * t ^ (n - 2 * p) * (2 : ℝ) ^ (n - p) *
            iteratedDeriv (n - p) f (t ^ 2 + c)) =
          fun t => ((sasakiA n p : ℝ) * (2 : ℝ) ^ (n - p)) *
            (t ^ (n - 2 * p) * iteratedDeriv (n - p) f (t ^ 2 + c)) := by
          funext t; ring
        rw [hfun_eq]
        convert hmul using 1
        rw [pow_succ x (n - 2 * p), pow_succ (2 : ℝ) (n - p)]
        ring
      rw [(HasDerivAt.fun_sum hterm_deriv).deriv]
      -- Split into the two sums (derivative hits x^{n-2p} vs derivative hits f^{(n-p)}(x^2+c))
      have hsplit :
          (∑ p ∈ Finset.range (n / 2 + 1),
            (sasakiA n p : ℝ) *
              (((n - 2 * p : ℕ) : ℝ) * x ^ (n - 2 * p - 1) * (2 : ℝ) ^ (n - p) *
                iteratedDeriv (n - p) f (x ^ 2 + c)
               + x ^ (n - 2 * p + 1) * (2 : ℝ) ^ (n - p + 1) *
                iteratedDeriv (n - p + 1) f (x ^ 2 + c))) =
          (∑ p ∈ Finset.range (n / 2 + 1),
            ((n - 2 * p : ℕ) : ℝ) * (sasakiA n p : ℝ) * x ^ (n - 2 * p - 1) *
              (2 : ℝ) ^ (n - p) * iteratedDeriv (n - p) f (x ^ 2 + c))
          + (∑ p ∈ Finset.range (n / 2 + 1),
            (sasakiA n p : ℝ) * x ^ (n - 2 * p + 1) * (2 : ℝ) ^ (n - p + 1) *
              iteratedDeriv (n - p + 1) f (x ^ 2 + c)) := by
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun p _ => by ring
      rw [hsplit]
      -- Expand RHS via sasakiA recurrence: p = 0 separately, then p + 1
      let term : ℕ → ℝ := fun p =>
        (sasakiA (n + 1) p : ℝ) * x ^ (n + 1 - 2 * p) * (2 : ℝ) ^ (n + 1 - p) *
          iteratedDeriv (n + 1 - p) f (x ^ 2 + c)
      -- Split both sides by parity of n: either (n+1)/2 = n/2 (n even) or (n+1)/2 = n/2 + 1 (n odd)
      rcases Nat.even_or_odd n with ⟨m, rfl⟩ | ⟨m, rfl⟩
      · -- Even case: n = m + m
        have h1 : (m + m) / 2 = m := by omega
        have h2 : (m + m + 1) / 2 = m := by omega
        rw [h1, h2]
        -- In first sum, the last term p = m has (m + m - 2 * m) = 0
        rw [Finset.sum_range_succ (f := fun p =>
          ((m + m - 2 * p : ℕ) : ℝ) * (sasakiA (m + m) p : ℝ) * x ^ (m + m - 2 * p - 1) *
            (2 : ℝ) ^ (m + m - p) * iteratedDeriv (m + m - p) f (x ^ 2 + c))]
        have hlast : m + m - 2 * m = 0 := by omega
        simp only [hlast, Nat.cast_zero, zero_mul, add_zero]
        -- Shift both the second sum on LHS and the sum on RHS using sum_range_succ'
        rw [Finset.sum_range_succ' (n := m), Finset.sum_range_succ' (n := m)]
        -- Combine the two sums over range m on LHS and match p = 0 term
        have hp0 : (sasakiA (m + m) 0 : ℝ) * x ^ (m + m - 2 * 0 + 1) * (2 : ℝ) ^ (m + m - 0 + 1) *
            iteratedDeriv (m + m - 0 + 1) f (x ^ 2 + c) =
            (sasakiA (m + m + 1) 0 : ℝ) * x ^ (m + m + 1 - 2 * 0) * (2 : ℝ) ^ (m + m + 1 - 0) *
              iteratedDeriv (m + m + 1 - 0) f (x ^ 2 + c) := by
          simp [sasakiA_zero]
        rw [← add_assoc, ← Finset.sum_add_distrib, hp0]
        congr 1
        refine Finset.sum_congr rfl fun p hp => ?_
        have hp' : p < m := Finset.mem_range.mp hp
        have heq1 : m + m - 2 * p - 1 = m + m + 1 - 2 * (p + 1) := by omega
        have heq2 : m + m - p = m + m + 1 - (p + 1) := by omega
        have heq3 : m + m - 2 * (p + 1) + 1 = m + m + 1 - 2 * (p + 1) := by omega
        have heq4 : m + m - (p + 1) + 1 = m + m + 1 - (p + 1) := by omega
        rw [heq1, heq2, heq3, heq4]
        simp only [sasakiA, Nat.cast_add, Nat.cast_mul]
        ring
      · -- Odd case: n = 2 * m + 1
        have h1 : (2 * m + 1) / 2 = m := by omega
        have h2 : (2 * m + 1 + 1) / 2 = m + 1 := by omega
        rw [h1, h2]
        -- Shift RHS using sum_range_succ'
        rw [Finset.sum_range_succ' (n := m + 1)]
        -- Extend second sum on LHS to m + 1 using sasakiA (2m+1) (m+1) = 0
        have hzero : sasakiA (2 * m + 1) (m + 1) = 0 :=
          sasakiA_eq_zero_of_gt (2 * m + 1) (m + 1) (by omega)
        have hsum2_ext :
            (∑ p ∈ Finset.range (m + 1),
              (sasakiA (2 * m + 1) p : ℝ) * x ^ (2 * m + 1 - 2 * p + 1) *
                (2 : ℝ) ^ (2 * m + 1 - p + 1) *
                iteratedDeriv (2 * m + 1 - p + 1) f (x ^ 2 + c)) =
            (∑ p ∈ Finset.range (m + 1),
              (sasakiA (2 * m + 1) (p + 1) : ℝ) * x ^ (2 * m + 1 + 1 - 2 * (p + 1)) *
                (2 : ℝ) ^ (2 * m + 1 + 1 - (p + 1)) *
                iteratedDeriv (2 * m + 1 + 1 - (p + 1)) f (x ^ 2 + c))
            + (sasakiA (2 * m + 1 + 1) 0 : ℝ) * x ^ (2 * m + 1 + 1 - 2 * 0) *
                (2 : ℝ) ^ (2 * m + 1 + 1 - 0) *
                iteratedDeriv (2 * m + 1 + 1 - 0) f (x ^ 2 + c) := by
          rw [Finset.sum_range_succ' (n := m), Finset.sum_range_succ (n := m)]
          simp only [hzero, Nat.cast_zero, zero_mul, add_zero, sasakiA_zero]
          congr 1
          refine Finset.sum_congr rfl fun p hp => ?_
          have hp' : p < m := Finset.mem_range.mp hp
          have heq3 : 2 * m + 1 - 2 * (p + 1) + 1 = 2 * m + 1 + 1 - 2 * (p + 1) := by omega
          have heq4 : 2 * m + 1 - (p + 1) + 1 = 2 * m + 1 + 1 - (p + 1) := by omega
          rw [heq3, heq4]
        rw [hsum2_ext, ← add_assoc, ← Finset.sum_add_distrib]
        congr 1
        refine Finset.sum_congr rfl fun p hp => ?_
        have hp' : p ≤ m := Nat.lt_succ_iff.mp (Finset.mem_range.mp hp)
        have heq1 : 2 * m + 1 - 2 * p - 1 = 2 * m + 1 + 1 - 2 * (p + 1) := by omega
        have heq2 : 2 * m + 1 - p = 2 * m + 1 + 1 - (p + 1) := by omega
        rw [heq1, heq2]
        simp only [sasakiA, Nat.cast_add, Nat.cast_mul]
        ring

/-- **Linear-molecule / mirror-plane fast path (`s_α = 0`):**
    At `x = 0`, odd derivatives of `f(x^2 + c)` vanish identically, and even derivatives
    satisfy `(d/dx)^{2k}[f(x^2 + c)]|_{x=0} = (2k - 1)!! * 2^k * f^{(k)}(c)`. -/
theorem ginta_at_zero_even {f : ℝ → ℝ} (hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f) (c : ℝ) (k : ℕ) :
    iteratedDeriv (2 * k) (fun t => f (t ^ 2 + c)) 0 =
      (((2 * k - 1)‼ : ℕ) : ℝ) * (2 : ℝ) ^ k * iteratedDeriv k f c := by
  rw [ginta_power_1d hf c (2 * k) 0]
  have hdiv : 2 * k / 2 = k := by omega
  rw [hdiv, Finset.sum_range_succ]
  have hzero_sum :
      ∑ p ∈ Finset.range k,
        (sasakiA (2 * k) p : ℝ) * (0 : ℝ) ^ (2 * k - 2 * p) * (2 : ℝ) ^ (2 * k - p) *
          iteratedDeriv (2 * k - p) f (0 ^ 2 + c) = 0 := by
    refine Finset.sum_eq_zero fun p hp => ?_
    have hp' : p < k := Finset.mem_range.mp hp
    have hpos : 2 * k - 2 * p ≠ 0 := by omega
    simp [zero_pow hpos]
  rw [hzero_sum, zero_add]
  have hsub1 : 2 * k - 2 * k = 0 := by omega
  have hsub2 : 2 * k - k = k := by omega
  rw [hsub1, hsub2, pow_zero, mul_one, zero_pow two_ne_zero, zero_add, sasakiA_diag_doubleFactorial]

theorem ginta_at_zero_odd {f : ℝ → ℝ} (hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f) (c : ℝ) (k : ℕ) :
    iteratedDeriv (2 * k + 1) (fun t => f (t ^ 2 + c)) 0 = 0 := by
  rw [ginta_power_1d hf c (2 * k + 1) 0]
  refine Finset.sum_eq_zero fun p hp => ?_
  have hp' : p ≤ k := by
    have := Finset.mem_range.mp hp
    omega
  have hpos : 2 * k + 1 - 2 * p ≠ 0 := by omega
  simp [zero_pow hpos]

/-- **1D GINTA polynomial coefficients `h_{α,k}(s_α)` (`FFNTA` / `gint_ginta_to_H`):**
    `h[k] = ∑_{n=0}^{deg} ∑_{p=0}^{⌊n/2⌋} [n - p = k] * q[n] * A_{n,p} * s_α^{n - 2p}`. -/
noncomputable def gintaH (q : ℕ → ℝ) (deg : ℕ) (s_comp : ℝ) (k : ℕ) : ℝ :=
  ∑ n ∈ Finset.range (deg + 1),
    if k ≤ n ∧ 2 * (n - k) ≤ n then
      q n * (sasakiA n (n - k) : ℝ) * s_comp ^ (2 * k - n)
    else 0

/-- **1D GINTA Operator Identity:**
    `∑_{n=0}^{deg} q[n] (d/dx)^n [f(x^2 + c)] = ∑_{k=0}^{deg} gintaH q deg x k * 2^k * f^{(k)}(x^2 + c)`. -/
theorem gintaH_sound {f : ℝ → ℝ} (hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f)
    (q : ℕ → ℝ) (deg : ℕ) (c x : ℝ) :
    (∑ n ∈ Finset.range (deg + 1), q n * iteratedDeriv n (fun t => f (t ^ 2 + c)) x) =
      ∑ k ∈ Finset.range (deg + 1),
        gintaH q deg x k * (2 : ℝ) ^ k * iteratedDeriv k f (x ^ 2 + c) := by
  unfold gintaH
  symm
  simp_rw [Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun n hn => ?_
  have hn' : n ≤ deg := Nat.lt_succ_iff.mp (Finset.mem_range.mp hn)
  rw [ginta_power_1d hf c n x, Finset.mul_sum]
  -- Restrict ∑ k ∈ range (deg + 1) to {k | k ≤ n ∧ 2 * (n - k) ≤ n} and biject with p = n - k
  have hdrop :
      (∑ k ∈ Finset.range (deg + 1),
        (if k ≤ n ∧ 2 * (n - k) ≤ n then
          q n * (sasakiA n (n - k) : ℝ) * x ^ (2 * k - n)
        else 0) * (2 : ℝ) ^ k * iteratedDeriv k f (x ^ 2 + c)) =
      ∑ k ∈ (Finset.range (deg + 1)).filter (fun k => k ≤ n ∧ 2 * (n - k) ≤ n),
        q n * (sasakiA n (n - k) : ℝ) * x ^ (2 * k - n) * (2 : ℝ) ^ k *
          iteratedDeriv k f (x ^ 2 + c) := by
    rw [Finset.sum_filter]
    refine Finset.sum_congr rfl fun k _ => ?_
    split_ifs <;> ring
  rw [hdrop]
  symm
  refine Finset.sum_nbij (fun p => n - p) ?_ ?_ ?_ ?_
  · intro p hp
    have hp' : p ≤ n / 2 := Nat.lt_succ_iff.mp (Finset.mem_range.mp hp)
    simp only [Finset.mem_filter, Finset.mem_range]
    omega
  · intro p₁ hp₁ p₂ hp₂ heq
    have h1 : p₁ ≤ n / 2 := Nat.lt_succ_iff.mp (Finset.mem_range.mp hp₁)
    have h2 : p₂ ≤ n / 2 := Nat.lt_succ_iff.mp (Finset.mem_range.mp hp₂)
    dsimp only at heq
    omega
  · intro k hk
    simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_range] at hk
    refine ⟨n - k, ?_, by dsimp only; omega⟩
    simp only [Finset.mem_coe, Finset.mem_range]
    omega
  · intro p hp
    have hp' : p ≤ n / 2 := Nat.lt_succ_iff.mp (Finset.mem_range.mp hp)
    have heq1 : n - (n - p) = p := by omega
    have heq2 : 2 * (n - p) - n = n - 2 * p := by omega
    rw [heq1, heq2]
    ring

/-- **1D polynomial product (`gint_poly_mul`):** `(a * b)[k] = ∑_{i+j=k} a[i] b[j]`. -/
noncomputable def polyMul (a b : ℕ → ℝ) (da db : ℕ) (k : ℕ) : ℝ :=
  ∑ i ∈ Finset.range (da + 1),
    if i ≤ k ∧ k - i ≤ db then a i * b (k - i) else 0

/-- **3D Axis Factorization Theorem (Section 3.3, Eq. `eq:ginta_3d`):**
    Even though `D_s` does not commute with `s_α`, coordinate independence (`∂s_y/∂s_x = 0`, etc.)
    implies that applying `Q_x(∂/∂s_x) Q_y(∂/∂s_y) Q_z(∂/∂s_z)` to any radial profile
    `f(s_x^2 + s_y^2 + s_z^2)` equals `∑_{k=0}^{Nx+Ny+Nz} h[k] * 2^k * f^{(k)}(s_x^2 + s_y^2 + s_z^2)`
    where `h = polyMul (polyMul H_x H_y Nx Ny) H_z (Nx + Ny) Nz`. -/
theorem ginta_3d_factorization {f : ℝ → ℝ} (hf : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) f)
    (qx qy qz : ℕ → ℝ) (Nx Ny Nz : ℕ) (sx sy sz : ℝ) :
    (∑ nx ∈ Finset.range (Nx + 1), qx nx *
      iteratedDeriv nx (fun x =>
        ∑ ny ∈ Finset.range (Ny + 1), qy ny *
          iteratedDeriv ny (fun y =>
            ∑ nz ∈ Finset.range (Nz + 1), qz nz *
              iteratedDeriv nz (fun z => f (x ^ 2 + y ^ 2 + z ^ 2)) sz) sy) sx) =
    ∑ k ∈ Finset.range (Nx + Ny + Nz + 1),
      polyMul (polyMul (gintaH qx Nx sx) (gintaH qy Ny sy) Nx Ny) (gintaH qz Nz sz) (Nx + Ny) Nz k *
        (2 : ℝ) ^ k * iteratedDeriv k f (sx ^ 2 + sy ^ 2 + sz ^ 2) := by
  let Hx := gintaH qx Nx sx
  let Hy := gintaH qy Ny sy
  let Hz := gintaH qz Nz sz
  -- Step 1: Apply 1D GINTA along z (holding x, y fixed).
  have hstep_z : ∀ x y : ℝ,
      (∑ nz ∈ Finset.range (Nz + 1), qz nz *
        iteratedDeriv nz (fun z => f (x ^ 2 + y ^ 2 + z ^ 2)) sz) =
      ∑ kz ∈ Finset.range (Nz + 1),
        Hz kz * (2 : ℝ) ^ kz * iteratedDeriv kz f (x ^ 2 + y ^ 2 + sz ^ 2) := by
    intro x y
    have hcomm : (fun z : ℝ => f (x ^ 2 + y ^ 2 + z ^ 2)) =
        fun z => f (z ^ 2 + (x ^ 2 + y ^ 2)) := by
      funext z; congr 1; ring
    have hz := gintaH_sound hf qz Nz (x ^ 2 + y ^ 2) sz
    rw [hcomm]
    simpa [Hz, add_comm, add_left_comm, add_assoc] using hz
  -- Step 2: Apply 1D GINTA along y (Hz kz is independent of y!).
  have hstep_yz : ∀ x : ℝ,
      (∑ ny ∈ Finset.range (Ny + 1), qy ny *
        iteratedDeriv ny (fun y =>
          ∑ nz ∈ Finset.range (Nz + 1), qz nz *
            iteratedDeriv nz (fun z => f (x ^ 2 + y ^ 2 + z ^ 2)) sz) sy) =
      ∑ kz ∈ Finset.range (Nz + 1), ∑ ky ∈ Finset.range (Ny + 1),
        Hy ky * Hz kz * (2 : ℝ) ^ (ky + kz) *
          iteratedDeriv (ky + kz) f (x ^ 2 + sy ^ 2 + sz ^ 2) := by
    intro x
    have hrew : (fun y => ∑ nz ∈ Finset.range (Nz + 1), qz nz *
          iteratedDeriv nz (fun z => f (x ^ 2 + y ^ 2 + z ^ 2)) sz) =
        fun y => ∑ kz ∈ Finset.range (Nz + 1),
          Hz kz * (2 : ℝ) ^ kz * iteratedDeriv kz f (y ^ 2 + (x ^ 2 + sz ^ 2)) := by
      funext y
      rw [hstep_z x y]
      refine Finset.sum_congr rfl fun kz _ => by congr 1; congr 1; ring
    rw [hrew]
    have hsm_y : ∀ kz ∈ Finset.range (Nz + 1),
        ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞)
          (fun y : ℝ => Hz kz * (2 : ℝ) ^ kz * iteratedDeriv kz f (y ^ 2 + (x ^ 2 + sz ^ 2))) := by
      intro kz _
      have hfk : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (iteratedDeriv kz f) :=
        contDiff_iteratedDeriv_infty hf kz
      have hpoly : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (fun y : ℝ => y ^ 2 + (x ^ 2 + sz ^ 2)) := by
        fun_prop
      exact contDiff_const.mul (hfk.comp hpoly)
    calc
      (∑ ny ∈ Finset.range (Ny + 1), qy ny *
        iteratedDeriv ny (fun y => ∑ kz ∈ Finset.range (Nz + 1),
          Hz kz * (2 : ℝ) ^ kz * iteratedDeriv kz f (y ^ 2 + (x ^ 2 + sz ^ 2))) sy)
          = ∑ ny ∈ Finset.range (Ny + 1), qy ny *
              ∑ kz ∈ Finset.range (Nz + 1),
                Hz kz * (2 : ℝ) ^ kz *
                  iteratedDeriv ny (fun y => iteratedDeriv kz f (y ^ 2 + (x ^ 2 + sz ^ 2))) sy := by
              refine Finset.sum_congr rfl fun ny _ => ?_
              rw [iteratedDeriv_finset_sum (Finset.range (Nz + 1)) _ hsm_y ny sy]
              congr 1
              refine Finset.sum_congr rfl fun kz _ => by
                rw [iteratedDeriv_const_mul_field]
      _ = ∑ kz ∈ Finset.range (Nz + 1),
            Hz kz * (2 : ℝ) ^ kz *
              (∑ ny ∈ Finset.range (Ny + 1), qy ny *
                iteratedDeriv ny (fun y => iteratedDeriv kz f (y ^ 2 + (x ^ 2 + sz ^ 2))) sy) := by
              simp_rw [Finset.mul_sum]
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun kz _ => by
                refine Finset.sum_congr rfl fun ny _ => by ring
      _ = ∑ kz ∈ Finset.range (Nz + 1),
            Hz kz * (2 : ℝ) ^ kz *
              (∑ ky ∈ Finset.range (Ny + 1),
                Hy ky * (2 : ℝ) ^ ky *
                  iteratedDeriv ky (iteratedDeriv kz f) (sy ^ 2 + (x ^ 2 + sz ^ 2))) := by
              refine Finset.sum_congr rfl fun kz _ => ?_
              have hfk : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (iteratedDeriv kz f) :=
                contDiff_iteratedDeriv_infty hf kz
              rw [gintaH_sound hfk qy Ny (x ^ 2 + sz ^ 2) sy]
      _ = ∑ kz ∈ Finset.range (Nz + 1), ∑ ky ∈ Finset.range (Ny + 1),
            Hy ky * Hz kz * (2 : ℝ) ^ (ky + kz) *
              iteratedDeriv (ky + kz) f (x ^ 2 + sy ^ 2 + sz ^ 2) := by
              refine Finset.sum_congr rfl fun kz _ => ?_
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl fun ky _ => ?_
              rw [iteratedDeriv_iteratedDeriv_eq, pow_add]
              have harg : sy ^ 2 + (x ^ 2 + sz ^ 2) = x ^ 2 + sy ^ 2 + sz ^ 2 := by ring
              rw [harg]
              ring
  -- Step 3: Apply 1D GINTA along x (Hy ky * Hz kz is independent of x!).
  have hstep_xyz :
      (∑ nx ∈ Finset.range (Nx + 1), qx nx *
        iteratedDeriv nx (fun x =>
          ∑ ny ∈ Finset.range (Ny + 1), qy ny *
            iteratedDeriv ny (fun y =>
              ∑ nz ∈ Finset.range (Nz + 1), qz nz *
                iteratedDeriv nz (fun z => f (x ^ 2 + y ^ 2 + z ^ 2)) sz) sy) sx) =
      ∑ kz ∈ Finset.range (Nz + 1), ∑ ky ∈ Finset.range (Ny + 1), ∑ kx ∈ Finset.range (Nx + 1),
        Hx kx * Hy ky * Hz kz * (2 : ℝ) ^ (kx + ky + kz) *
          iteratedDeriv (kx + ky + kz) f (sx ^ 2 + sy ^ 2 + sz ^ 2) := by
    have hrew : (fun x => ∑ ny ∈ Finset.range (Ny + 1), qy ny *
          iteratedDeriv ny (fun y => ∑ nz ∈ Finset.range (Nz + 1), qz nz *
            iteratedDeriv nz (fun z => f (x ^ 2 + y ^ 2 + z ^ 2)) sz) sy) =
        fun x => ∑ kz ∈ Finset.range (Nz + 1), ∑ ky ∈ Finset.range (Ny + 1),
          Hy ky * Hz kz * (2 : ℝ) ^ (ky + kz) *
            iteratedDeriv (ky + kz) f (x ^ 2 + (sy ^ 2 + sz ^ 2)) := by
      funext x
      rw [hstep_yz x]
      refine Finset.sum_congr rfl fun kz _ => Finset.sum_congr rfl fun ky _ => by
        congr 1; congr 1; ring
    rw [hrew]
    have hsm_x : ∀ kz ∈ Finset.range (Nz + 1),
        ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞)
          (fun x : ℝ => ∑ ky ∈ Finset.range (Ny + 1),
            Hy ky * Hz kz * (2 : ℝ) ^ (ky + kz) *
              iteratedDeriv (ky + kz) f (x ^ 2 + (sy ^ 2 + sz ^ 2))) := by
      intro kz _
      refine ContDiff.sum fun ky _ => ?_
      have hfk : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (iteratedDeriv (ky + kz) f) :=
        contDiff_iteratedDeriv_infty hf (ky + kz)
      have hpoly : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (fun x : ℝ => x ^ 2 + (sy ^ 2 + sz ^ 2)) := by
        fun_prop
      exact contDiff_const.mul (hfk.comp hpoly)
    have hsm_xy : ∀ kz : ℕ, ∀ ky ∈ Finset.range (Ny + 1),
        ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞)
          (fun x : ℝ => Hy ky * Hz kz * (2 : ℝ) ^ (ky + kz) *
            iteratedDeriv (ky + kz) f (x ^ 2 + (sy ^ 2 + sz ^ 2))) := by
      intro kz ky _
      have hfk : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (iteratedDeriv (ky + kz) f) :=
        contDiff_iteratedDeriv_infty hf (ky + kz)
      have hpoly : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (fun x : ℝ => x ^ 2 + (sy ^ 2 + sz ^ 2)) := by
        fun_prop
      exact contDiff_const.mul (hfk.comp hpoly)
    calc
      (∑ nx ∈ Finset.range (Nx + 1), qx nx *
        iteratedDeriv nx (fun x => ∑ kz ∈ Finset.range (Nz + 1), ∑ ky ∈ Finset.range (Ny + 1),
          Hy ky * Hz kz * (2 : ℝ) ^ (ky + kz) *
            iteratedDeriv (ky + kz) f (x ^ 2 + (sy ^ 2 + sz ^ 2))) sx)
          = ∑ nx ∈ Finset.range (Nx + 1), qx nx *
              ∑ kz ∈ Finset.range (Nz + 1), ∑ ky ∈ Finset.range (Ny + 1),
                Hy ky * Hz kz * (2 : ℝ) ^ (ky + kz) *
                  iteratedDeriv nx (fun x =>
                    iteratedDeriv (ky + kz) f (x ^ 2 + (sy ^ 2 + sz ^ 2))) sx := by
              refine Finset.sum_congr rfl fun nx _ => ?_
              rw [iteratedDeriv_finset_sum (Finset.range (Nz + 1)) _ hsm_x nx sx]
              congr 1
              refine Finset.sum_congr rfl fun kz _ => ?_
              rw [iteratedDeriv_finset_sum (Finset.range (Ny + 1)) _ (hsm_xy kz) nx sx]
              refine Finset.sum_congr rfl fun ky _ => by
                rw [iteratedDeriv_const_mul_field]
      _ = ∑ kz ∈ Finset.range (Nz + 1), ∑ ky ∈ Finset.range (Ny + 1),
            Hy ky * Hz kz * (2 : ℝ) ^ (ky + kz) *
              (∑ nx ∈ Finset.range (Nx + 1), qx nx *
                iteratedDeriv nx (fun x =>
                  iteratedDeriv (ky + kz) f (x ^ 2 + (sy ^ 2 + sz ^ 2))) sx) := by
              simp_rw [Finset.mul_sum]
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun kz _ => ?_
              rw [Finset.sum_comm]
              refine Finset.sum_congr rfl fun ky _ => by
                refine Finset.sum_congr rfl fun nx _ => by ring
      _ = ∑ kz ∈ Finset.range (Nz + 1), ∑ ky ∈ Finset.range (Ny + 1),
            Hy ky * Hz kz * (2 : ℝ) ^ (ky + kz) *
              (∑ kx ∈ Finset.range (Nx + 1),
                Hx kx * (2 : ℝ) ^ kx *
                  iteratedDeriv kx (iteratedDeriv (ky + kz) f) (sx ^ 2 + (sy ^ 2 + sz ^ 2))) := by
              refine Finset.sum_congr rfl fun kz _ => Finset.sum_congr rfl fun ky _ => ?_
              have hfk : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (iteratedDeriv (ky + kz) f) :=
                contDiff_iteratedDeriv_infty hf (ky + kz)
              rw [gintaH_sound hfk qx Nx (sy ^ 2 + sz ^ 2) sx]
      _ = ∑ kz ∈ Finset.range (Nz + 1), ∑ ky ∈ Finset.range (Ny + 1), ∑ kx ∈ Finset.range (Nx + 1),
            Hx kx * Hy ky * Hz kz * (2 : ℝ) ^ (kx + ky + kz) *
              iteratedDeriv (kx + ky + kz) f (sx ^ 2 + sy ^ 2 + sz ^ 2) := by
              refine Finset.sum_congr rfl fun kz _ => Finset.sum_congr rfl fun ky _ => ?_
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl fun kx _ => ?_
              rw [iteratedDeriv_iteratedDeriv_eq]
              have hidx : kx + (ky + kz) = kx + ky + kz := by omega
              rw [hidx, pow_add, pow_add]
              have harg : sx ^ 2 + (sy ^ 2 + sz ^ 2) = sx ^ 2 + sy ^ 2 + sz ^ 2 := by ring
              rw [harg]
              ring
  -- Step 4: Group the triple sum by k = kx + ky + kz using polyMul twice.
  have hpoly_collect : ∀ (A B : ℕ → ℝ) (da db : ℕ) (W : ℕ → ℝ),
      (∑ i ∈ Finset.range (da + 1), ∑ j ∈ Finset.range (db + 1), A i * B j * W (i + j)) =
      ∑ k ∈ Finset.range (da + db + 1), polyMul A B da db k * W k := by
    intro A B da db W
    symm
    unfold polyMul
    simp_rw [Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i hi => ?_
    have hi' : i ≤ da := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
    have hite :
        (∑ k ∈ Finset.range (da + db + 1),
          (if i ≤ k ∧ k - i ≤ db then A i * B (k - i) else 0) * W k) =
        ∑ k ∈ (Finset.range (da + db + 1)).filter (fun k => i ≤ k ∧ k - i ≤ db),
          A i * B (k - i) * W k := by
      rw [Finset.sum_filter]
      refine Finset.sum_congr rfl fun k _ => ?_
      split_ifs <;> ring
    rw [hite]
    symm
    refine Finset.sum_nbij (fun j => i + j) ?_ ?_ ?_ ?_
    · intro j hj
      simp only [Finset.mem_filter, Finset.mem_range] at hj ⊢
      omega
    · intro j₁ _ j₂ _ h
      exact Nat.add_left_cancel h
    · intro k hk
      simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_range] at hk
      exact ⟨k - i, by simp only [Finset.mem_coe, Finset.mem_range]; omega, by dsimp only; omega⟩
    · intro j _
      simp only [Nat.add_sub_cancel_left]
  rw [hstep_xyz]
  let W : ℕ → ℝ := fun k => (2 : ℝ) ^ k * iteratedDeriv k f (sx ^ 2 + sy ^ 2 + sz ^ 2)
  calc
    (∑ kz ∈ Finset.range (Nz + 1), ∑ ky ∈ Finset.range (Ny + 1), ∑ kx ∈ Finset.range (Nx + 1),
      Hx kx * Hy ky * Hz kz * (2 : ℝ) ^ (kx + ky + kz) *
        iteratedDeriv (kx + ky + kz) f (sx ^ 2 + sy ^ 2 + sz ^ 2))
        = ∑ kz ∈ Finset.range (Nz + 1),
            (∑ kx ∈ Finset.range (Nx + 1), ∑ ky ∈ Finset.range (Ny + 1),
              Hx kx * Hy ky * (Hz kz * W ((kx + ky) + kz))) := by
            refine Finset.sum_congr rfl fun kz _ => ?_
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl fun kx _ => Finset.sum_congr rfl fun ky _ => ?_
            dsimp [W]
            ring
    _ = ∑ kz ∈ Finset.range (Nz + 1),
          ∑ kxy ∈ Finset.range (Nx + Ny + 1),
            polyMul Hx Hy Nx Ny kxy * (Hz kz * W (kxy + kz)) := by
            refine Finset.sum_congr rfl fun kz _ => ?_
            exact hpoly_collect Hx Hy Nx Ny (fun kxy => Hz kz * W (kxy + kz))
    _ = ∑ kxy ∈ Finset.range (Nx + Ny + 1), ∑ kz ∈ Finset.range (Nz + 1),
          polyMul Hx Hy Nx Ny kxy * Hz kz * W (kxy + kz) := by
            rw [Finset.sum_comm]
            refine Finset.sum_congr rfl fun kxy _ => Finset.sum_congr rfl fun kz _ => by ring
    _ = ∑ k ∈ Finset.range (Nx + Ny + Nz + 1),
          polyMul (polyMul Hx Hy Nx Ny) Hz (Nx + Ny) Nz k * W k := by
            exact hpoly_collect (polyMul Hx Hy Nx Ny) Hz (Nx + Ny) Nz W
    _ = ∑ k ∈ Finset.range (Nx + Ny + Nz + 1),
          polyMul (polyMul Hx Hy Nx Ny) Hz (Nx + Ny) Nz k *
            (2 : ℝ) ^ k * iteratedDeriv k f (sx ^ 2 + sy ^ 2 + sz ^ 2) := by
            refine Finset.sum_congr rfl fun k _ => by dsimp [W]; ring

end GintFormal
