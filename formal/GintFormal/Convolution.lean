import GintFormal.Prelude
import GintFormal.Glad

/-!
# Section 3.2: Relative-Coordinate Operator Convolution (`FIAB` / `gint_poly_mul_neg`)

Formalizes the change of variables from `(R_ab, R_cd)` to the relative displacement
`s = R_ab - R_cd` and proves that the bra-ket operator product collapses into the
alternating-sign 1D polynomial convolution `gint_poly_mul_neg`.
-/

namespace GintFormal

noncomputable section

/-- **Alternating-sign 1D polynomial product (`FIAB` / `gint_poly_mul_neg`):**
    `out(t) = a(t) * b(-t)`, i.e. `out[n] = ∑_{i+j=n} (-1)^j a[i] b[j]`. -/
def polyMulNeg (a b : ℕ → ℝ) (da db : ℕ) (n : ℕ) : ℝ :=
  ∑ i ∈ Finset.range (da + 1),
    if i ≤ n ∧ n - i ≤ db then (-1 : ℝ) ^ (n - i) * a i * b (n - i) else 0

/-- **Chain rule for left shift:** `d^i/dX₁^i [g(X₁ - X₂)] = g^{(i)}(X₁ - X₂)`. -/
theorem iteratedDeriv_comp_sub_const {g : ℝ → ℝ} (hg : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) g)
    (c : ℝ) (i : ℕ) :
    ∀ X : ℝ, iteratedDeriv i (fun t => g (t - c)) X = iteratedDeriv i g (X - c) := by
  induction i with
  | zero =>
      intro X
      simp [iteratedDeriv_zero]
  | succ i ih =>
      intro X
      have hfun : iteratedDeriv i (fun t => g (t - c)) = fun t => iteratedDeriv i g (t - c) :=
        funext ih
      rw [iteratedDeriv_succ, hfun]
      have hdiff : DifferentiableAt ℝ (iteratedDeriv i g) (X - c) :=
        differentiableAt_iteratedDeriv_infty hg i (X - c)
      have hsub : HasDerivAt (fun t : ℝ => t - c) (1 : ℝ) X := by
        simpa using (hasDerivAt_id' X).fun_sub (hasDerivAt_const X c)
      have hcomp : HasDerivAt (fun t : ℝ => iteratedDeriv i g (t - c))
          (deriv (iteratedDeriv i g) (X - c) * 1) X := by
        simpa [Function.comp_def] using hdiff.hasDerivAt.comp X hsub
      rw [hcomp.deriv, mul_one, ← iteratedDeriv_succ]

/-- **Iterated derivative of a finite linear combination of smooth functions.** -/
theorem iteratedDeriv_finset_sum {ι : Type*} (s : Finset ι) (F : ι → ℝ → ℝ)
    (hF : ∀ j ∈ s, ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (F j)) (n : ℕ) :
    ∀ x : ℝ, iteratedDeriv n (fun t => ∑ j ∈ s, F j t) x =
      ∑ j ∈ s, iteratedDeriv n (F j) x := by
  induction n with
  | zero =>
      intro x
      simp [iteratedDeriv_zero]
  | succ n ih =>
      intro x
      have hfun : iteratedDeriv n (fun t => ∑ j ∈ s, F j t) =
          fun t => ∑ j ∈ s, iteratedDeriv n (F j) t := funext ih
      rw [iteratedDeriv_succ, hfun]
      have hd : ∀ j ∈ s, HasDerivAt (iteratedDeriv n (F j)) (iteratedDeriv (n + 1) (F j) x) x := by
        intro j hj
        rw [iteratedDeriv_succ]
        exact (differentiableAt_iteratedDeriv_infty (hF j hj) n x).hasDerivAt
      rw [(HasDerivAt.fun_sum hd).deriv]

/-- **Composing iterated derivatives:** `iteratedDeriv i (iteratedDeriv j g) = iteratedDeriv (i + j) g`. -/
theorem iteratedDeriv_iteratedDeriv_eq (g : ℝ → ℝ) (i j : ℕ) :
    iteratedDeriv i (iteratedDeriv j g) = iteratedDeriv (i + j) g := by
  induction i with
  | zero =>
      simp [iteratedDeriv_zero]
  | succ i ih =>
      rw [iteratedDeriv_succ, ih, Nat.succ_add, ← iteratedDeriv_succ]

/-- **Main `FIAB` Relative-Coordinate Convolution Theorem (Section 3.2):**
    For any smooth `g : ℝ → ℝ`,
    `∑_{i=0}^{da} a_i ∂^i/∂X₁^i (∑_{j=0}^{db} b_j ∂^j/∂X₂^j g(X₁ - X₂))`
    `= ∑_{n=0}^{da + db} (polyMulNeg a b da db n) * g^{(n)}(X₁ - X₂)`. -/
theorem fiab_convolution_sound
    {g : ℝ → ℝ} (hg : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) g)
    (a b : ℕ → ℝ) (da db : ℕ) (X₁ X₂ : ℝ) :
    (∑ i ∈ Finset.range (da + 1),
      a i * iteratedDeriv i
        (fun t₁ => ∑ j ∈ Finset.range (db + 1),
          b j * iteratedDeriv j (fun t₂ => g (t₁ - t₂)) X₂) X₁) =
    ∑ n ∈ Finset.range (da + db + 1),
      polyMulNeg a b da db n * iteratedDeriv n g (X₁ - X₂) := by
  -- Step 1: Evaluate the inner ket derivatives ∂^j/∂X₂^j g(t₁ - X₂) = (-1)^j g^{(j)}(t₁ - X₂).
  have hinner : ∀ t₁ : ℝ,
      (∑ j ∈ Finset.range (db + 1), b j * iteratedDeriv j (fun t₂ => g (t₁ - t₂)) X₂) =
      ∑ j ∈ Finset.range (db + 1), ((-1 : ℝ) ^ j * b j) * iteratedDeriv j g (t₁ - X₂) := by
    intro t₁
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [iteratedDeriv_comp_const_sub hg t₁ j X₂]
    ring
  -- Step 2: Apply ∂^i/∂X₁^i term-by-term using linearity and shift invariance.
  have houter : ∀ i : ℕ,
      iteratedDeriv i
        (fun t₁ => ∑ j ∈ Finset.range (db + 1),
          ((-1 : ℝ) ^ j * b j) * iteratedDeriv j g (t₁ - X₂)) X₁ =
      ∑ j ∈ Finset.range (db + 1),
        ((-1 : ℝ) ^ j * b j) * iteratedDeriv (i + j) g (X₁ - X₂) := by
    intro i
    have hsm : ∀ j ∈ Finset.range (db + 1),
        ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞)
          (fun t₁ => ((-1 : ℝ) ^ j * b j) * iteratedDeriv j g (t₁ - X₂)) := by
      intro j _
      have hgj : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (iteratedDeriv j g) :=
        contDiff_iteratedDeriv_infty hg j
      have hsub : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (fun t₁ : ℝ => t₁ - X₂) := by fun_prop
      exact contDiff_const.mul (hgj.comp hsub)
    rw [iteratedDeriv_finset_sum (Finset.range (db + 1)) _ hsm i X₁]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [iteratedDeriv_const_mul_field]
    have hgj : ContDiff ℝ ((⊤ : ℕ∞) : WithTop ℕ∞) (iteratedDeriv j g) :=
      contDiff_iteratedDeriv_infty hg j
    rw [iteratedDeriv_comp_sub_const hgj X₂ i X₁, iteratedDeriv_iteratedDeriv_eq]
  -- Step 3: Collect terms with the same total derivative order n = i + j.
  calc
    (∑ i ∈ Finset.range (da + 1),
      a i * iteratedDeriv i
        (fun t₁ => ∑ j ∈ Finset.range (db + 1),
          b j * iteratedDeriv j (fun t₂ => g (t₁ - t₂)) X₂) X₁)
        = ∑ i ∈ Finset.range (da + 1),
            a i * iteratedDeriv i
              (fun t₁ => ∑ j ∈ Finset.range (db + 1),
                ((-1 : ℝ) ^ j * b j) * iteratedDeriv j g (t₁ - X₂)) X₁ := by
              refine Finset.sum_congr rfl fun i _ => ?_
              congr 1
              exact congrArg (fun F => iteratedDeriv i F X₁) (funext hinner)
    _ = ∑ i ∈ Finset.range (da + 1),
          ∑ j ∈ Finset.range (db + 1),
            ((-1 : ℝ) ^ j * a i * b j) * iteratedDeriv (i + j) g (X₁ - X₂) := by
          refine Finset.sum_congr rfl fun i _ => ?_
          rw [houter i, Finset.mul_sum]
          refine Finset.sum_congr rfl fun j _ => by ring
    _ = ∑ n ∈ Finset.range (da + db + 1),
          polyMulNeg a b da db n * iteratedDeriv n g (X₁ - X₂) := by
          symm
          unfold polyMulNeg
          simp_rw [Finset.sum_mul]
          rw [Finset.sum_comm]
          refine Finset.sum_congr rfl fun i hi => ?_
          have hi' : i ≤ da := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
          have hite :
              (∑ n ∈ Finset.range (da + db + 1),
                (if i ≤ n ∧ n - i ≤ db then (-1 : ℝ) ^ (n - i) * a i * b (n - i) else 0)
                  * iteratedDeriv n g (X₁ - X₂)) =
              ∑ n ∈ (Finset.range (da + db + 1)).filter (fun n => i ≤ n ∧ n - i ≤ db),
                ((-1 : ℝ) ^ (n - i) * a i * b (n - i)) * iteratedDeriv n g (X₁ - X₂) := by
            rw [Finset.sum_filter]
            refine Finset.sum_congr rfl fun n _ => ?_
            split_ifs <;> ring
          rw [hite]
          symm
          refine Finset.sum_nbij (fun j => i + j) ?_ ?_ ?_ ?_
          · intro j hj
            simp only [Finset.mem_filter, Finset.mem_range] at hj ⊢
            omega
          · intro j₁ _ j₂ _ h
            exact Nat.add_left_cancel h
          · intro n hn
            simp only [Finset.mem_coe, Finset.mem_filter, Finset.mem_range] at hn
            exact ⟨n - i, by simp only [Finset.mem_coe, Finset.mem_range]; omega, by dsimp only; omega⟩
          · intro j _
            simp only [Nat.add_sub_cancel_left]

end

end GintFormal
