import GintFormal.Prelude

/-!
# Section 2: Gaussian Product Theorem and 1D Gaussian Integral

Complete step-by-step formalization of the Gaussian product theorem (1D and 3D)
and the 1D shifted Gaussian integral, matching `gint_formulation.tex` Section 2.
Every algebraic step is written as an explicit `calc` chain without skipping
intermediate expressions.
-/

open MeasureTheory Real

namespace GintFormal

noncomputable section

/-- Combined exponent `γ_ab = δ_a + δ_b`. -/
def gammaAB (δa δb : ℝ) : ℝ := δa + δb

/-- 1D product center `X_ab = (δ_a X_a + δ_b X_b) / (δ_a + δ_b)`. -/
def centerAB (δa δb Xa Xb : ℝ) : ℝ := (δa * Xa + δb * Xb) / (δa + δb)

/-- 1D reduced exponent `μ_ab = δ_a δ_b / (δ_a + δ_b)`. -/
def reducedExp (δa δb : ℝ) : ℝ := (δa * δb) / (δa + δb)

/-- 1D exponential prefactor `K_ab^{(1D)} = exp(- (δ_a δ_b / (δ_a + δ_b)) (X_a - X_b)^2)`. -/
def prefactorK1D (δa δb Xa Xb : ℝ) : ℝ :=
  Real.exp (-reducedExp δa δb * (Xa - Xb) ^ 2)

/-- **Step-by-step completing the square for 1D Gaussian exponents.**
    `δ_a (x - X_a)^2 + δ_b (x - X_b)^2 = γ_ab (x - X_ab)^2 + (δ_a δ_b / γ_ab) (X_a - X_b)^2`. -/
theorem gaussian_exponent_complete_square
    (δa δb x Xa Xb : ℝ) (hγ : δa + δb ≠ 0) :
    δa * (x - Xa) ^ 2 + δb * (x - Xb) ^ 2 =
      gammaAB δa δb * (x - centerAB δa δb Xa Xb) ^ 2 +
      reducedExp δa δb * (Xa - Xb) ^ 2 := by
  unfold gammaAB centerAB reducedExp
  calc
    δa * (x - Xa) ^ 2 + δb * (x - Xb) ^ 2
        = (δa + δb) * x ^ 2 - 2 * (δa * Xa + δb * Xb) * x + (δa * Xa ^ 2 + δb * Xb ^ 2) := by
            ring
    _ = (δa + δb) * (x - (δa * Xa + δb * Xb) / (δa + δb)) ^ 2
          + ((δa * Xa ^ 2 + δb * Xb ^ 2)
             - (δa * Xa + δb * Xb) ^ 2 / (δa + δb)) := by
            field_simp [hγ]
            ring
    _ = (δa + δb) * (x - (δa * Xa + δb * Xb) / (δa + δb)) ^ 2
          + (δa * δb / (δa + δb)) * (Xa - Xb) ^ 2 := by
            field_simp [hγ]
            ring

/-- **1D Gaussian product theorem:**
    `exp(-δ_a (x - X_a)^2) * exp(-δ_b (x - X_b)^2) = K_ab^{(1D)} * exp(-γ_ab (x - X_ab)^2)`. -/
theorem gaussian_product_1d
    (δa δb x Xa Xb : ℝ) (hγ : δa + δb ≠ 0) :
    Real.exp (-δa * (x - Xa) ^ 2) * Real.exp (-δb * (x - Xb) ^ 2) =
      prefactorK1D δa δb Xa Xb * Real.exp (-gammaAB δa δb * (x - centerAB δa δb Xa Xb) ^ 2) := by
  unfold prefactorK1D
  calc
    Real.exp (-δa * (x - Xa) ^ 2) * Real.exp (-δb * (x - Xb) ^ 2)
        = Real.exp (-(δa * (x - Xa) ^ 2 + δb * (x - Xb) ^ 2)) := by
            rw [← Real.exp_add]
            congr 1
            ring
    _ = Real.exp (-(gammaAB δa δb * (x - centerAB δa δb Xa Xb) ^ 2
                    + reducedExp δa δb * (Xa - Xb) ^ 2)) := by
            rw [gaussian_exponent_complete_square δa δb x Xa Xb hγ]
    _ = Real.exp (-reducedExp δa δb * (Xa - Xb) ^ 2
                  + (-gammaAB δa δb * (x - centerAB δa δb Xa Xb) ^ 2)) := by
            congr 1
            ring
    _ = Real.exp (-reducedExp δa δb * (Xa - Xb) ^ 2)
          * Real.exp (-gammaAB δa δb * (x - centerAB δa δb Xa Xb) ^ 2) := by
            rw [Real.exp_add]

/-- Squared Euclidean distance in ℝ³ represented as `Fin 3 → ℝ`. -/
def sqDist3 (r R : Fin 3 → ℝ) : ℝ :=
  ∑ α : Fin 3, (r α - R α) ^ 2

/-- 3D product center `R_ab = (δ_a R_a + δ_b R_b) / (δ_a + δ_b)`. -/
def centerAB3 (δa δb : ℝ) (Ra Rb : Fin 3 → ℝ) : Fin 3 → ℝ :=
  fun α => centerAB δa δb (Ra α) (Rb α)

/-- 3D exponential prefactor `K_ab = exp(-(δ_a δ_b / (δ_a + δ_b)) |R_a - R_b|^2)`. -/
def prefactorK3D (δa δb : ℝ) (Ra Rb : Fin 3 → ℝ) : ℝ :=
  Real.exp (-reducedExp δa δb * sqDist3 Ra Rb)

/-- **3D Gaussian product theorem:**
    `exp(-δ_a |r - R_a|^2) * exp(-δ_b |r - R_b|^2) = K_ab * exp(-γ_ab |r - R_ab|^2)`. -/
theorem gaussian_product_3d
    (δa δb : ℝ) (r Ra Rb : Fin 3 → ℝ) (hγ : δa + δb ≠ 0) :
    Real.exp (-δa * sqDist3 r Ra) * Real.exp (-δb * sqDist3 r Rb) =
      prefactorK3D δa δb Ra Rb * Real.exp (-gammaAB δa δb * sqDist3 r (centerAB3 δa δb Ra Rb)) := by
  unfold prefactorK3D sqDist3 centerAB3
  have hexp :
      δa * (∑ α : Fin 3, (r α - Ra α) ^ 2) + δb * (∑ α : Fin 3, (r α - Rb α) ^ 2) =
        gammaAB δa δb * (∑ α : Fin 3, (r α - centerAB δa δb (Ra α) (Rb α)) ^ 2)
        + reducedExp δa δb * (∑ α : Fin 3, (Ra α - Rb α) ^ 2) := by
    calc
      δa * (∑ α : Fin 3, (r α - Ra α) ^ 2) + δb * (∑ α : Fin 3, (r α - Rb α) ^ 2)
          = ∑ α : Fin 3, (δa * (r α - Ra α) ^ 2 + δb * (r α - Rb α) ^ 2) := by
              rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      _ = ∑ α : Fin 3, (gammaAB δa δb * (r α - centerAB δa δb (Ra α) (Rb α)) ^ 2
                        + reducedExp δa δb * (Ra α - Rb α) ^ 2) := by
              refine Finset.sum_congr rfl fun α _ => ?_
              exact gaussian_exponent_complete_square δa δb (r α) (Ra α) (Rb α) hγ
      _ = gammaAB δa δb * (∑ α : Fin 3, (r α - centerAB δa δb (Ra α) (Rb α)) ^ 2)
          + reducedExp δa δb * (∑ α : Fin 3, (Ra α - Rb α) ^ 2) := by
              rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
  calc
    Real.exp (-δa * ∑ α : Fin 3, (r α - Ra α) ^ 2)
      * Real.exp (-δb * ∑ α : Fin 3, (r α - Rb α) ^ 2)
        = Real.exp (-(δa * (∑ α : Fin 3, (r α - Ra α) ^ 2)
                      + δb * (∑ α : Fin 3, (r α - Rb α) ^ 2))) := by
            rw [← Real.exp_add]
            congr 1
            ring
    _ = Real.exp (-(gammaAB δa δb * (∑ α : Fin 3, (r α - centerAB δa δb (Ra α) (Rb α)) ^ 2)
                    + reducedExp δa δb * (∑ α : Fin 3, (Ra α - Rb α) ^ 2))) := by
            rw [hexp]
    _ = Real.exp (-reducedExp δa δb * (∑ α : Fin 3, (Ra α - Rb α) ^ 2)
                  + (-gammaAB δa δb * (∑ α : Fin 3, (r α - centerAB δa δb (Ra α) (Rb α)) ^ 2))) := by
            congr 1
            ring
    _ = Real.exp (-reducedExp δa δb * ∑ α : Fin 3, (Ra α - Rb α) ^ 2)
          * Real.exp (-gammaAB δa δb * ∑ α : Fin 3, (r α - centerAB δa δb (Ra α) (Rb α)) ^ 2) := by
            rw [Real.exp_add]

/-- **1D shifted Gaussian integral** (independent of the center `X`):
    `∫_{-∞}^{∞} exp(-γ (x - X)^2) dx = √(π / γ)`. -/
theorem integral_gaussian_shifted (γ X : ℝ) :
    ∫ x : ℝ, Real.exp (-γ * (x - X) ^ 2) = Real.sqrt (Real.pi / γ) := by
  calc
    ∫ x : ℝ, Real.exp (-γ * (x - X) ^ 2)
        = ∫ u : ℝ, Real.exp (-γ * u ^ 2) := by
            exact MeasureTheory.integral_sub_right_eq_self (fun u => Real.exp (-γ * u ^ 2)) X
    _ = Real.sqrt (Real.pi / γ) := integral_gaussian γ

end

end GintFormal
