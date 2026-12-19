import GintFormal.Prelude
import GintFormal.GaussianProduct

/-!
# Section 6: Generalized Model Core Potentials (MCP)

Formalizes:
1. Three-center Gaussian reduction for local MCP terms (`FVALUM` generalization):
   `exp(-γ_ab |r - R_ab|^2) * exp(-α |r - R_C|^2) = K_3 * exp(-γ_3 |r - P_3|^2)`.
2. Symmetry and positive semidefiniteness of the spherical-harmonic core projector
   `V_{proj,C}(a, b) = ∑_c B_{C,c} ∑_m S_{a;c,m} S_{b;c,m}` for `B_{C,c} ≥ 0`.
-/

namespace GintFormal

/-- **Three-center Gaussian reduction for local MCP terms (Section 6.1):**
    Combining the primitive overlap Gaussian `exp(-γ_ab |r - R_ab|^2)` with the MCP potential
    Gaussian `exp(-α |r - R_C|^2)` gives a single Gaussian centered at
    `P_3 = (γ_ab R_ab + α R_C) / (γ_ab + α)` with exponent `γ_3 = γ_ab + α` and prefactor
    `K_3 = exp(-(γ_ab α / γ_3) |R_ab - R_C|^2)`. -/
theorem mcp_three_center_gaussian
    (γab α : ℝ) (r Rab RC : Fin 3 → ℝ) (hγ3 : γab + α ≠ 0) :
    Real.exp (-γab * sqDist3 r Rab) * Real.exp (-α * sqDist3 r RC) =
      prefactorK3D γab α Rab RC * Real.exp (-gammaAB γab α * sqDist3 r (centerAB3 γab α Rab RC)) :=
  gaussian_product_3d γab α r Rab RC hγ3

/-- **Spherical-harmonic core projector matrix element (Section 6.2):**
    `P(a, b) = ∑ c, B c * ∑ m, S a c m * S b c m`. -/
noncomputable def mcpProjector {ι_ao ι_core ι_m : Type*} [Fintype ι_core] [Fintype ι_m]
    (B : ι_core → ℝ) (S : ι_ao → ι_core → ι_m → ℝ) (a b : ι_ao) : ℝ :=
  ∑ c : ι_core, B c * ∑ m : ι_m, S a c m * S b c m

/-- The MCP core projector is symmetric: `P(a, b) = P(b, a)`. -/
theorem mcpProjector_symm {ι_ao ι_core ι_m : Type*} [Fintype ι_core] [Fintype ι_m]
    (B : ι_core → ℝ) (S : ι_ao → ι_core → ι_m → ℝ) (a b : ι_ao) :
    mcpProjector B S a b = mcpProjector B S b a := by
  unfold mcpProjector
  refine Finset.sum_congr rfl fun c _ => ?_
  congr 1
  refine Finset.sum_congr rfl fun m _ => mul_comm _ _

/-- **Positive semidefiniteness of the MCP core projector:**
    Whenever the level-shift parameters satisfy `B_c ≥ 0` (physically `B_c ≈ -2 ε_c > 0`),
    for any AO coefficient vector `v`, `∑_{a,b} v_a P(a, b) v_b ≥ 0` (preventing variational
    collapse into core states). -/
theorem mcpProjector_psd {ι_ao ι_core ι_m : Type*}
    [Fintype ι_ao] [Fintype ι_core] [Fintype ι_m]
    (B : ι_core → ℝ) (hB : ∀ c, 0 ≤ B c) (S : ι_ao → ι_core → ι_m → ℝ) (v : ι_ao → ℝ) :
    0 ≤ ∑ a : ι_ao, ∑ b : ι_ao, v a * mcpProjector B S a b * v b := by
  have hrewrite :
      (∑ a : ι_ao, ∑ b : ι_ao, v a * mcpProjector B S a b * v b) =
      ∑ c : ι_core, B c * ∑ m : ι_m, (∑ a : ι_ao, v a * S a c m) ^ 2 := by
    unfold mcpProjector
    calc
      (∑ a : ι_ao, ∑ b : ι_ao, v a * (∑ c : ι_core, B c * ∑ m : ι_m, S a c m * S b c m) * v b)
          = ∑ a : ι_ao, ∑ b : ι_ao, ∑ c : ι_core, ∑ m : ι_m,
              B c * ((v a * S a c m) * (v b * S b c m)) := by
              refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
              rw [Finset.mul_sum, Finset.sum_mul]
              refine Finset.sum_congr rfl fun c _ => ?_
              rw [Finset.mul_sum, Finset.mul_sum, Finset.sum_mul]
              refine Finset.sum_congr rfl fun m _ => by ring
      _ = ∑ c : ι_core, ∑ m : ι_m, ∑ a : ι_ao, ∑ b : ι_ao,
              B c * ((v a * S a c m) * (v b * S b c m)) := by
              -- Move c past b, then past a; move m past b, then past a
              calc
                (∑ a : ι_ao, ∑ b : ι_ao, ∑ c : ι_core, ∑ m : ι_m,
                  B c * ((v a * S a c m) * (v b * S b c m)))
                    = ∑ a : ι_ao, ∑ c : ι_core, ∑ b : ι_ao, ∑ m : ι_m,
                        B c * ((v a * S a c m) * (v b * S b c m)) := by
                        refine Finset.sum_congr rfl fun a _ => Finset.sum_comm
                _ = ∑ c : ι_core, ∑ a : ι_ao, ∑ b : ι_ao, ∑ m : ι_m,
                        B c * ((v a * S a c m) * (v b * S b c m)) := Finset.sum_comm
                _ = ∑ c : ι_core, ∑ a : ι_ao, ∑ m : ι_m, ∑ b : ι_ao,
                        B c * ((v a * S a c m) * (v b * S b c m)) := by
                        refine Finset.sum_congr rfl fun c _ =>
                          Finset.sum_congr rfl fun a _ => Finset.sum_comm
                _ = ∑ c : ι_core, ∑ m : ι_m, ∑ a : ι_ao, ∑ b : ι_ao,
                        B c * ((v a * S a c m) * (v b * S b c m)) := by
                        refine Finset.sum_congr rfl fun c _ => Finset.sum_comm
      _ = ∑ c : ι_core, B c * ∑ m : ι_m, (∑ a : ι_ao, v a * S a c m) ^ 2 := by
              refine Finset.sum_congr rfl fun c _ => ?_
              rw [Finset.mul_sum]
              refine Finset.sum_congr rfl fun m _ => ?_
              rw [sq, Finset.sum_mul, Finset.mul_sum]
              refine Finset.sum_congr rfl fun a _ => ?_
              rw [Finset.mul_sum, Finset.mul_sum]
  rw [hrewrite]
  exact Finset.sum_nonneg fun c _ =>
    mul_nonneg (hB c) (Finset.sum_nonneg fun m _ => sq_nonneg _)

end GintFormal
