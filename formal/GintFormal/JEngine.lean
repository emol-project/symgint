import GintFormal.Ginta
import GintFormal.Convolution

/-!
# Pure-Sasaki 1D `GINTA` Sum-Factorization J-Engine (`gint_jengine.c`)

Machine-checked proof that the AO Coulomb matrix
`J_{αβ} = ∑_{γ,δ} (αβ | γδ) D_{γδ}`
can be evaluated directly via Sasaki's 1D `GLAD` pre- and post-contraction and 1D `GINTA`
axis-separated sum-factorization (`x → y → z`), **without** constructing a 3D
McMurchie–Davidson auxiliary table `R_{T,U,V}^{(m)}`.

All theorems are verified with zero `sorry` and depend only on standard Lean axioms.
-/

open Finset

namespace GintFormal

/-- **1D `GINTA` matrix element `𝒢(s)[n, k]`** mapping `(d/ds_α)^n` to `D_s^k`:
    `𝒢(s)[n, k] = A_{n, n - k} * s^{2k - n}` when `k ≤ n` and `2*(n - k) ≤ n`, else `0`. -/
def gintaMat (s : ℝ) (n k : ℕ) : ℝ :=
  if k ≤ n ∧ 2 * (n - k) ≤ n then
    (sasakiA n (n - k) : ℝ) * s ^ (2 * k - n)
  else 0

/-- `gintaH` is the exact linear action of `gintaMat` on a 1D polynomial `q`. -/
theorem gintaH_eq_sum_gintaMat (q : ℕ → ℝ) (deg : ℕ) (s : ℝ) (k : ℕ) :
    gintaH q deg s k = ∑ n ∈ range (deg + 1), q n * gintaMat s n k := by
  unfold gintaH gintaMat
  refine Finset.sum_congr rfl fun n _ => ?_
  split_ifs <;> ring

/-- Support bound: `gintaMat s n k = 0` whenever `k > n`. -/
theorem gintaMat_eq_zero_of_gt (s : ℝ) {n k : ℕ} (h : n < k) :
    gintaMat s n k = 0 := by
  unfold gintaMat
  split_ifs with hc
  · omega
  · rfl

/-- Mirror-plane / linear-axis fast path (even `n = 2r`, `k = r`):
    `𝒢(0)[2r, r] = A_{2r, r} = (2r - 1)!!`. -/
theorem gintaMat_zero_even (r : ℕ) :
    gintaMat 0 (2 * r) r = (Nat.doubleFactorial (2 * r - 1) : ℝ) := by
  unfold gintaMat
  have hcond : r ≤ 2 * r ∧ 2 * (2 * r - r) ≤ 2 * r := by omega
  have hsub1 : 2 * r - r = r := by omega
  simp [hcond, hsub1, sasakiA_diag_doubleFactorial]

/-- Mirror-plane / linear-axis fast path (even `n = 2r`, `k ≠ r`): `𝒢(0)[2r, k] = 0`. -/
theorem gintaMat_zero_even_ne (r k : ℕ) (hk : k ≠ r) :
    gintaMat 0 (2 * r) k = 0 := by
  unfold gintaMat
  split_ifs with hc
  · have hpos : 2 * k - 2 * r ≠ 0 := by omega
    rw [zero_pow hpos, mul_zero]
  · rfl

/-- Mirror-plane / linear-axis fast path (odd `n = 2r + 1`): `𝒢(0)[2r + 1, k] = 0` for all `k`. -/
theorem gintaMat_zero_odd (r k : ℕ) :
    gintaMat 0 (2 * r + 1) k = 0 := by
  unfold gintaMat
  split_ifs with hc
  · have hpos : 2 * k - (2 * r + 1) ≠ 0 := by omega
    rw [zero_pow hpos, mul_zero]
  · rfl

/-- **Sign-reversal parity law of 1D `GINTA`:**
    `𝒢(-s)[n, k] = (-1)^n * 𝒢(s)[n, k]`.
    This exact parity allows symmetric shell-pair pairs `(ab, cd)` and `(cd, ab)` to share
    a single Boys and 1D `GINTA` evaluation. -/
theorem gintaMat_neg (s : ℝ) (n k : ℕ) :
    gintaMat (-s) n k = (-1 : ℝ) ^ n * gintaMat s n k := by
  unfold gintaMat
  split_ifs with h
  · have heven : 2 * k - n + 2 * (n - k) = n := by omega
    have hpow : (-s) ^ (2 * k - n) = (-1 : ℝ) ^ (2 * k - n) * s ^ (2 * k - n) := by
      rw [neg_eq_neg_one_mul, mul_pow]
    have hneg1 : (-1 : ℝ) ^ n = (-1 : ℝ) ^ (2 * k - n) := by
      calc
        (-1 : ℝ) ^ n = (-1 : ℝ) ^ (2 * k - n + 2 * (n - k)) := by rw [heven]
        _ = (-1 : ℝ) ^ (2 * k - n) * ((-1 : ℝ) ^ 2) ^ (n - k) := by rw [pow_add, pow_mul]
        _ = (-1 : ℝ) ^ (2 * k - n) := by norm_num
    rw [hpow, hneg1]
    ring
  · ring

private theorem neg_one_pow_cancel (a b : ℕ) :
    (-1 : ℝ) ^ a * (-1 : ℝ) ^ (a + b) = (-1 : ℝ) ^ b := by
  calc
    (-1 : ℝ) ^ a * (-1 : ℝ) ^ (a + b)
        = (-1 : ℝ) ^ a * ((-1 : ℝ) ^ a * (-1 : ℝ) ^ b) := by rw [pow_add]
    _ = ((-1 : ℝ) ^ 2) ^ a * (-1 : ℝ) ^ b := by rw [← mul_assoc, ← pow_add, ← two_mul, pow_mul]
    _ = (-1 : ℝ) ^ b := by norm_num

private theorem sum_mul_sum_mul_sum {α β γ : Type*}
    (A : Finset α) (B : Finset β) (C : Finset γ)
    (f : α → ℝ) (g : β → ℝ) (h : γ → ℝ) (w : ℝ) :
    (∑ a ∈ A, f a) * (∑ b ∈ B, g b) * (∑ c ∈ C, h c) * w =
      ∑ a ∈ A, ∑ b ∈ B, ∑ c ∈ C, f a * g b * h c * w := by
  have h1 : (∑ a ∈ A, f a) * (∑ b ∈ B, g b) * (∑ c ∈ C, h c) * w =
      (∑ a ∈ A, f a) * ((∑ b ∈ B, g b) * ((∑ c ∈ C, h c) * w)) := by ring
  rw [h1, Finset.sum_mul]
  refine Finset.sum_congr rfl fun a _ => ?_
  have h1b : f a * ((∑ b ∈ B, g b) * ((∑ c ∈ C, h c) * w)) =
      (∑ b ∈ B, g b) * (f a * ((∑ c ∈ C, h c) * w)) := by ring
  rw [h1b, Finset.sum_mul]
  refine Finset.sum_congr rfl fun b _ => ?_
  have h2 : g b * (f a * ((∑ c ∈ C, h c) * w)) =
      (f a * g b * w) * (∑ c ∈ C, h c) := by ring
  rw [h2, Finset.mul_sum]
  refine Finset.sum_congr rfl fun c _ => by ring

/-- **Pre-contracted x-axis Boys kernel `K_x[n_x, k_yz]`:**
    `K_x[n_x, k_yz] = ∑_{k_x=0}^{M} 𝒢(s_x)[n_x, k_x] * W(k_x + k_yz)`. -/
def jengineKx (W : ℕ → ℝ) (sx : ℝ) (M nx kyz : ℕ) : ℝ :=
  ∑ kx ∈ range (M + 1), gintaMat sx nx kx * W (kx + kyz)

/-- **3-stage 1D `GINTA` axis-separated kernel (`contract_ginta_1d`):**
    Contracts `d_in(t₂, u₂, v₂)` into `j_out(t₁, u₁, v₁)` along `x → y → z` without ever
    forming a 3D `R_{T,U,V}^{(0)}` table. -/
def jengineAxisContract (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ)
    (d_in : ℕ → ℕ → ℕ → ℝ) (t1 u1 v1 : ℕ) : ℝ :=
  let M := L1 + L2
  let T1 : ℕ → ℕ → ℕ → ℝ := fun u2 v2 kyz =>
    ∑ t2 ∈ range (L2 + 1),
      jengineKx W sx M (t1 + t2) kyz * ((-1 : ℝ) ^ (t2 + u2 + v2) * d_in t2 u2 v2)
  let T2 : ℕ → ℕ → ℝ := fun v2 kz =>
    ∑ u2 ∈ range (L2 + 1), ∑ ky ∈ range (M + 1),
      gintaMat sy (u1 + u2) ky * T1 u2 v2 (ky + kz)
  ∑ v2 ∈ range (L2 + 1), ∑ kz ∈ range (M + 1),
    gintaMat sz (v1 + v2) kz * T2 v2 kz

/-- **Core 1D Axis-Separation Identity:**
    The 3-stage `x → y → z` contraction `jengineAxisContract` equals the exact 6-fold sum
    of 1D `GINTA` matrices contracted against the radial Boys vector `W(k_x + k_y + k_z)`. -/
theorem jengineAxisContract_eq_direct (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ)
    (d_in : ℕ → ℕ → ℕ → ℝ) (t1 u1 v1 : ℕ) :
    jengineAxisContract W sx sy sz L1 L2 d_in t1 u1 v1 =
      ∑ t2 ∈ range (L2 + 1), ∑ u2 ∈ range (L2 + 1), ∑ v2 ∈ range (L2 + 1),
        ((-1 : ℝ) ^ (t2 + u2 + v2) * d_in t2 u2 v2) *
          (∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
            gintaMat sx (t1 + t2) kx * gintaMat sy (u1 + u2) ky * gintaMat sz (v1 + v2) kz *
              W (kx + ky + kz)) := by
  unfold jengineAxisContract jengineKx
  dsimp only
  simp_rw [Finset.mul_sum, Finset.sum_mul, Finset.mul_sum]
  conv_lhs =>
    arg 2; ext v2; arg 2; ext kz; arg 2; ext u2; rw [Finset.sum_comm]
  conv_lhs =>
    arg 2; ext v2; arg 2; ext kz; rw [Finset.sum_comm]
  conv_lhs =>
    arg 2; ext v2; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun t2 _ => ?_
  conv_lhs =>
    arg 2; ext v2; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun u2 _ => ?_
  refine Finset.sum_congr rfl fun v2 _ => ?_
  conv_lhs =>
    arg 2; ext kz; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun kx _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun ky _ => ?_
  refine Finset.sum_congr rfl fun kz _ => ?_
  have hadd : kx + (ky + kz) = kx + ky + kz := by omega
  rw [hadd]
  ring

/-- Linearity of `jengineAxisContract` over finite ket sums. -/
theorem jengineAxisContract_sum {ι : Type*} (S : Finset ι)
    (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ)
    (d_fam : ι → ℕ → ℕ → ℕ → ℝ) (t1 u1 v1 : ℕ) :
    jengineAxisContract W sx sy sz L1 L2 (fun t2 u2 v2 => ∑ c ∈ S, d_fam c t2 u2 v2) t1 u1 v1 =
      ∑ c ∈ S, jengineAxisContract W sx sy sz L1 L2 (d_fam c) t1 u1 v1 := by
  simp_rw [jengineAxisContract_eq_direct]
  -- Move ∑ c ∈ S out of (t2, u2, v2)
  have hterm : ∀ t2 u2 v2 : ℕ,
      ((-1 : ℝ) ^ (t2 + u2 + v2) * ∑ c ∈ S, d_fam c t2 u2 v2) *
        (∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
          gintaMat sx (t1 + t2) kx * gintaMat sy (u1 + u2) ky * gintaMat sz (v1 + v2) kz *
            W (kx + ky + kz)) =
      ∑ c ∈ S,
        ((-1 : ℝ) ^ (t2 + u2 + v2) * d_fam c t2 u2 v2) *
          (∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
            gintaMat sx (t1 + t2) kx * gintaMat sy (u1 + u2) ky * gintaMat sz (v1 + v2) kz *
              W (kx + ky + kz)) := by
    intro t2 u2 v2
    conv_lhs => arg 1; rw [Finset.mul_sum]
    rw [Finset.sum_mul]
  simp_rw [hterm]
  conv_lhs => arg 2; ext t2; arg 2; ext u2; rw [Finset.sum_comm]
  conv_lhs => arg 2; ext t2; rw [Finset.sum_comm]
  rw [Finset.sum_comm]

/-- **Exact Reverse-Direction Parity Theorem (`ab ↔ cd` simultaneous update):**
    Reversing the pair displacement `s ↦ -s` and swapping bra/ket roles produces the exact
    same `x → y → z` contraction with `Kx, Gy, Gz` unchanged, raw (unsigned) ket input `d_p`,
    and a single parity sign `(-1)^{t₂ + u₂ + v₂}` on the output `j_q(t₂, u₂, v₂)`. -/
theorem jengine_reverse_sign_identity (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ)
    (d_p : ℕ → ℕ → ℕ → ℝ) (t2 u2 v2 : ℕ) :
    jengineAxisContract W (-sx) (-sy) (-sz) L2 L1 d_p t2 u2 v2 =
      (-1 : ℝ) ^ (t2 + u2 + v2) *
        (∑ t1 ∈ range (L1 + 1), ∑ u1 ∈ range (L1 + 1), ∑ v1 ∈ range (L1 + 1),
          d_p t1 u1 v1 *
            (∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
              gintaMat sx (t1 + t2) kx * gintaMat sy (u1 + u2) ky * gintaMat sz (v1 + v2) kz *
                W (kx + ky + kz))) := by
  rw [jengineAxisContract_eq_direct]
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun t1 _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun u1 _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun v1 _ => ?_
  have hcomm_L : L2 + L1 = L1 + L2 := Nat.add_comm L2 L1
  rw [hcomm_L]
  have hinner :
      (∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
        gintaMat (-sx) (t2 + t1) kx * gintaMat (-sy) (u2 + u1) ky * gintaMat (-sz) (v2 + v1) kz *
          W (kx + ky + kz)) =
      (-1 : ℝ) ^ ((t1 + u1 + v1) + (t2 + u2 + v2)) *
        (∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
          gintaMat sx (t1 + t2) kx * gintaMat sy (u1 + u2) ky * gintaMat sz (v1 + v2) kz *
            W (kx + ky + kz)) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun kx _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun ky _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun kz _ => ?_
    rw [gintaMat_neg, gintaMat_neg, gintaMat_neg,
        Nat.add_comm t2 t1, Nat.add_comm u2 u1, Nat.add_comm v2 v1]
    have hexp : (t1 + t2) + (u1 + u2) + (v1 + v2) = (t1 + u1 + v1) + (t2 + u2 + v2) := by omega
    rw [← hexp, pow_add, pow_add]
    ring
  rw [hinner]
  have hsq := neg_one_pow_cancel (t1 + u1 + v1) (t2 + u2 + v2)
  calc
    (-1 : ℝ) ^ (t1 + u1 + v1) * d_p t1 u1 v1 *
        ((-1 : ℝ) ^ ((t1 + u1 + v1) + (t2 + u2 + v2)) *
          ∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
            gintaMat sx (t1 + t2) kx * gintaMat sy (u1 + u2) ky * gintaMat sz (v1 + v2) kz *
              W (kx + ky + kz))
        = ((-1 : ℝ) ^ (t1 + u1 + v1) * (-1 : ℝ) ^ ((t1 + u1 + v1) + (t2 + u2 + v2))) *
            (d_p t1 u1 v1 *
              ∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
                gintaMat sx (t1 + t2) kx * gintaMat sy (u1 + u2) ky * gintaMat sz (v1 + v2) kz *
                  W (kx + ky + kz)) := by ring
    _ = (-1 : ℝ) ^ (t2 + u2 + v2) *
          (d_p t1 u1 v1 *
            ∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
              gintaMat sx (t1 + t2) kx * gintaMat sy (u1 + u2) ky * gintaMat sz (v1 + v2) kz *
                W (kx + ky + kz)) := by rw [hsq]

/-- **Single-Ket Pure-Sasaki J-Engine Equivalence:**
    For a single bra `(q1x, q1y, q1z)` and ket `(q2x, q2y, q2z)`, the direct 3D GINT ERI equals
    the `GLAD` post-contraction of `jengineAxisContract` applied to the separable ket tensor
    `d(t₂,u₂,v₂) = q2x(t₂) * q2y(u₂) * q2z(v₂)`. -/
theorem jengine_single_ket_eq
    (q1x q1y q1z q2x q2y q2z : ℕ → ℝ)
    (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ) :
    (∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
      gintaH (polyMulNeg q1x q2x L1 L2) (L1 + L2) sx kx *
      gintaH (polyMulNeg q1y q2y L1 L2) (L1 + L2) sy ky *
      gintaH (polyMulNeg q1z q2z L1 L2) (L1 + L2) sz kz *
      W (kx + ky + kz)) =
    ∑ t1 ∈ range (L1 + 1), ∑ u1 ∈ range (L1 + 1), ∑ v1 ∈ range (L1 + 1),
      q1x t1 * q1y u1 * q1z v1 *
        jengineAxisContract W sx sy sz L1 L2 (fun t2 u2 v2 => q2x t2 * q2y u2 * q2z v2) t1 u1 v1 := by
  have h1d : ∀ (a b : ℕ → ℝ) (s : ℝ) (k : ℕ),
      gintaH (polyMulNeg a b L1 L2) (L1 + L2) s k =
        ∑ i ∈ range (L1 + 1), ∑ j ∈ range (L2 + 1),
          a i * ((-1 : ℝ) ^ j * b j) * gintaMat s (i + j) k := by
    intro a b s k
    rw [gintaH_eq_sum_gintaMat]
    unfold polyMulNeg
    simp_rw [Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i hi => ?_
    have hi' : i ≤ L1 := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
    have hfilt :
        (∑ n ∈ range (L1 + L2 + 1),
          (if i ≤ n ∧ n - i ≤ L2 then (-1 : ℝ) ^ (n - i) * a i * b (n - i) else 0) *
            gintaMat s n k) =
        ∑ n ∈ (range (L1 + L2 + 1)).filter (fun n => i ≤ n ∧ n - i ≤ L2),
          (-1 : ℝ) ^ (n - i) * a i * b (n - i) * gintaMat s n k := by
      rw [Finset.sum_filter]
      refine Finset.sum_congr rfl fun n _ => by split_ifs <;> ring
    rw [hfilt]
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
      ring
  -- Rewrite LHS integrand for fixed (kx, ky, kz) into 6-fold sum over (t1, u1, v1, t2, u2, v2)
  have hexp_k : ∀ kx ky kz : ℕ,
      gintaH (polyMulNeg q1x q2x L1 L2) (L1 + L2) sx kx *
      gintaH (polyMulNeg q1y q2y L1 L2) (L1 + L2) sy ky *
      gintaH (polyMulNeg q1z q2z L1 L2) (L1 + L2) sz kz *
      W (kx + ky + kz) =
      ∑ t1 ∈ range (L1 + 1), ∑ u1 ∈ range (L1 + 1), ∑ v1 ∈ range (L1 + 1),
        ∑ t2 ∈ range (L2 + 1), ∑ u2 ∈ range (L2 + 1), ∑ v2 ∈ range (L2 + 1),
          q1x t1 * q1y u1 * q1z v1 *
            (((-1 : ℝ) ^ (t2 + u2 + v2) * (q2x t2 * q2y u2 * q2z v2)) *
              (gintaMat sx (t1 + t2) kx * gintaMat sy (u1 + u2) ky * gintaMat sz (v1 + v2) kz *
                W (kx + ky + kz))) := by
    intro kx ky kz
    rw [h1d q1x q2x sx kx, h1d q1y q2y sy ky, h1d q1z q2z sz kz]
    rw [sum_mul_sum_mul_sum]
    refine Finset.sum_congr rfl fun t1 _ => ?_
    refine Finset.sum_congr rfl fun u1 _ => ?_
    refine Finset.sum_congr rfl fun v1 _ => ?_
    rw [sum_mul_sum_mul_sum]
    refine Finset.sum_congr rfl fun t2 _ => ?_
    refine Finset.sum_congr rfl fun u2 _ => ?_
    refine Finset.sum_congr rfl fun v2 _ => ?_
    rw [pow_add, pow_add]
    ring
  simp_rw [hexp_k]
  -- Swap (kx, ky, kz) inside (t1, u1, v1, t2, u2, v2) directly
  conv_lhs => arg 2; ext kx; arg 2; ext ky; rw [Finset.sum_comm]
  conv_lhs => arg 2; ext kx; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun t1 _ => ?_
  conv_lhs => arg 2; ext kx; arg 2; ext ky; rw [Finset.sum_comm]
  conv_lhs => arg 2; ext kx; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun u1 _ => ?_
  conv_lhs => arg 2; ext kx; arg 2; ext ky; rw [Finset.sum_comm]
  conv_lhs => arg 2; ext kx; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun v1 _ => ?_
  rw [jengineAxisContract_eq_direct]
  rw [Finset.mul_sum]
  conv_lhs => arg 2; ext kx; arg 2; ext ky; rw [Finset.sum_comm]
  conv_lhs => arg 2; ext kx; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun t2 _ => ?_
  rw [Finset.mul_sum]
  conv_lhs => arg 2; ext kx; arg 2; ext ky; rw [Finset.sum_comm]
  conv_lhs => arg 2; ext kx; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun u2 _ => ?_
  rw [Finset.mul_sum]
  conv_lhs => arg 2; ext kx; arg 2; ext ky; rw [Finset.sum_comm]
  conv_lhs => arg 2; ext kx; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun v2 _ => ?_
  simp_rw [Finset.mul_sum]

/-- **Full AO-to-AO Pure-Sasaki J-Engine Equivalence Theorem:**
    For any finite ket basis block (`S_ket` with density `D_ket`) and 1D `GLAD` polynomials
    `q1x, q1y, q1z` (degree ≤ `L1`) and `q2x, q2y, q2z` (degree ≤ `L2`), the direct 4-index
    Coulomb contraction `∑_{c ∈ S_ket} D_ket(c) * I_GINT(bra | c)` equals the 3-stage
    pure-Sasaki J-engine:
      1. `GLAD` pre-contraction `d_in(t₂,u₂,v₂) = ∑_{c} D_ket(c) * q2x(c,t₂) q2y(c,u₂) q2z(c,v₂)`
      2. 1D `GINTA` axis-separated contraction `j_out = jengineAxisContract(..., d_in)`
      3. `GLAD` post-contraction `∑_{t₁,u₁,v₁} q1x(t₁) q1y(u₁) q1z(v₁) * j_out(t₁,u₁,v₁)`. -/
theorem jengine_full_equivalence {ι : Type*} (S_ket : Finset ι)
    (D_ket : ι → ℝ)
    (q1x q1y q1z : ℕ → ℝ)
    (q2x q2y q2z : ι → ℕ → ℝ)
    (W : ℕ → ℝ) (sx sy sz : ℝ) (L1 L2 : ℕ) :
    let d_in : ℕ → ℕ → ℕ → ℝ := fun t2 u2 v2 =>
      ∑ c ∈ S_ket, D_ket c * (q2x c t2 * q2y c u2 * q2z c v2)
    let eri_direct : ι → ℝ := fun c =>
      ∑ kx ∈ range (L1 + L2 + 1), ∑ ky ∈ range (L1 + L2 + 1), ∑ kz ∈ range (L1 + L2 + 1),
        gintaH (polyMulNeg q1x (q2x c) L1 L2) (L1 + L2) sx kx *
        gintaH (polyMulNeg q1y (q2y c) L1 L2) (L1 + L2) sy ky *
        gintaH (polyMulNeg q1z (q2z c) L1 L2) (L1 + L2) sz kz *
        W (kx + ky + kz)
    (∑ c ∈ S_ket, D_ket c * eri_direct c) =
      ∑ t1 ∈ range (L1 + 1), ∑ u1 ∈ range (L1 + 1), ∑ v1 ∈ range (L1 + 1),
        q1x t1 * q1y u1 * q1z v1 *
          jengineAxisContract W sx sy sz L1 L2 d_in t1 u1 v1 := by
  intro d_in eri_direct
  -- First pull ∑ c ∈ S_ket out of jengineAxisContract via linearity
  have hlin : ∀ t1 u1 v1 : ℕ,
      jengineAxisContract W sx sy sz L1 L2 d_in t1 u1 v1 =
        ∑ c ∈ S_ket, D_ket c *
          jengineAxisContract W sx sy sz L1 L2 (fun t2 u2 v2 => q2x c t2 * q2y c u2 * q2z c v2)
            t1 u1 v1 := by
    intro t1 u1 v1
    dsimp only [d_in]
    rw [jengineAxisContract_sum]
    refine Finset.sum_congr rfl fun c _ => ?_
    simp_rw [jengineAxisContract_eq_direct]
    rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun t2 _ => ?_
    rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun u2 _ => ?_
    rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun v2 _ => by ring
  simp_rw [hlin, Finset.mul_sum]
  -- Swap ∑ c ∈ S_ket outside (t1, u1, v1)
  conv_rhs => arg 2; ext t1; arg 2; ext u1; rw [Finset.sum_comm]
  conv_rhs => arg 2; ext t1; rw [Finset.sum_comm]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun c _ => ?_
  dsimp only [eri_direct]
  rw [jengine_single_ket_eq]
  rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun t1 _ => ?_
  rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun u1 _ => ?_
  rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun v1 _ => by ring

end GintFormal
