-- SPDX-License-Identifier: MIT
-- Copyright (c) 2026 Timothy E. Herbin / Scuba Research Collective (ScubaRC)
/-!
# Auxiliary Exact-Integer Algebraic Checks for Saddle Tidal Linearization and Curl Identities
Checked in **Lean 4.34.1** (`-DwarningAsError=true`) with `#print axioms` verification.

This auxiliary script checks three discrete algebraic identities referenced in the numerical
gradiometry study:
  1. `thm1_product_rule_rescaling_nonzero_curl`: Discrete product-rule curl identity showing
     `(dnx * gy + nu * dgy_dx) - (dny * gx + nu * dgx_dy) ≠ 0` whenever baseline curl
     `dgy_dx - dgx_dy = 0` and `dnx * gy ≠ dny * gx` (`∇ν ∦ g_N`), illustrating why conservative
     elliptic PDEs (AQUAL / QUMOND) are required around an anisotropic saddle.
  2. `thm2_axisymmetric_saddle_traceless_and_invertible`: For `γ > 0`, the linearized 3D
     axisymmetric tidal matrix `T(γ) = diag(2γ, -γ, -γ)` satisfies `trace(T) = 0`,
     `det(T) = 2γ³ > 0`, and admits a unique shifted root `rStar = (-gx, 2*gy, 2*gz)` solving
     `T(γ) · r + (2γ) • gExt = 0`.
  3. `thm3_like_for_like_axial_vs_transverse_tidal_ratio`: Integer cross-multiplication identity
     `(2 * gSad) * gSat = gSad * (2 * gSat)` confirming component consistency of like-for-like
     axial-to-axial and transverse-to-transverse tidal curvature ratios.
-/

set_option autoImplicit false

namespace VacuumStiffnessSaddleTheorems

/-- 3D vector over exact integers. -/
structure Vec3 where
  x : Int
  y : Int
  z : Int
  deriving DecidableEq, Repr

def vecAdd (u v : Vec3) : Vec3 :=
  { x := u.x + v.x, y := u.y + v.y, z := u.z + v.z }

def zeroVec : Vec3 := { x := 0, y := 0, z := 0 }

/-- Linearized 3D axisymmetric Newtonian tidal saddle operator `T(γ) · r = (2γ x, -γ y, -γ z)`. -/
def saddleTidalApply (gamma : Int) (r : Vec3) : Vec3 :=
  { x := 2 * gamma * r.x, y := -gamma * r.y, z := -gamma * r.z }

def saddleTrace (gamma : Int) : Int :=
  (2 * gamma) + (-gamma) + (-gamma)

def saddleDet (gamma : Int) : Int :=
  (2 * gamma) * (-gamma) * (-gamma)

/-- Theorem 1: Discrete Product-Rule Curl Non-Vanishing Under Misaligned Scalar Rescaling. -/
theorem thm1_product_rule_rescaling_nonzero_curl
    (nu gx gy dnx dny dgx_dy dgy_dx : Int)
    (hBaseCurlFree : dgy_dx - dgx_dy = 0)
    (hMisaligned : dnx * gy ≠ dny * gx) :
    let curlNaive := (dnx * gy + nu * dgy_dx) - (dny * gx + nu * dgx_dy)
    curlNaive ≠ 0 := by
  dsimp only
  have h1 : (dnx * gy + nu * dgy_dx) - (dny * gx + nu * dgx_dy) =
      (dnx * gy - dny * gx) + nu * (dgy_dx - dgx_dy) := by grind
  rw [h1, hBaseCurlFree]
  grind

/-- Theorem 2: Linearized 3D Axisymmetric Saddle Tracelessness, Positive Determinant, and Unique Shifted Root. -/
theorem thm2_axisymmetric_saddle_traceless_and_invertible
    (gamma : Int) (hg : gamma > 0) (gExt r : Vec3) :
    let rStar : Vec3 := { x := -gExt.x, y := 2 * gExt.y, z := 2 * gExt.z }
    let scaledExt : Vec3 := { x := 2 * gamma * gExt.x, y := 2 * gamma * gExt.y, z := 2 * gamma * gExt.z }
    saddleTrace gamma = 0 ∧
    saddleDet gamma > 0 ∧
    vecAdd (saddleTidalApply gamma rStar) scaledExt = zeroVec ∧
    (vecAdd (saddleTidalApply gamma r) scaledExt = zeroVec → r = rStar) := by
  dsimp only
  unfold saddleTrace saddleDet saddleTidalApply vecAdd zeroVec
  have hg2 : gamma * gamma > 0 := Int.mul_pos hg hg
  have hg3 : 2 * gamma * (-gamma) * (-gamma) > 0 := by
    have h2g : 2 * gamma > 0 := by grind
    have hm : (-gamma) * (-gamma) = gamma * gamma := by grind
    rw [Int.mul_assoc, hm]
    exact Int.mul_pos h2g hg2
  refine ⟨by grind, hg3, ?_, ?_⟩
  · congr 1 <;> grind
  · intro hZero
    cases r with
    | mk rx ry rz =>
      dsimp at hZero
      have hx : 2 * gamma * rx + 2 * gamma * gExt.x = 0 := congrArg Vec3.x hZero
      have hy : -gamma * ry + 2 * gamma * gExt.y = 0 := congrArg Vec3.y hZero
      have hz : -gamma * rz + 2 * gamma * gExt.z = 0 := congrArg Vec3.z hZero
      have hx2 : (2 * gamma) * (rx + gExt.x) = 0 := by grind
      have hy2 : gamma * (-ry + 2 * gExt.y) = 0 := by grind
      have hz2 : gamma * (-rz + 2 * gExt.z) = 0 := by grind
      have h2g_ne : 2 * gamma ≠ 0 := by grind
      have hg_ne : gamma ≠ 0 := by grind
      have rx_eq : rx + gExt.x = 0 := by
        cases Int.mul_eq_zero.mp hx2 with
        | inl h => exact False.elim (h2g_ne h)
        | inr h => exact h
      have ry_eq : -ry + 2 * gExt.y = 0 := by
        cases Int.mul_eq_zero.mp hy2 with
        | inl h => exact False.elim (hg_ne h)
        | inr h => exact h
      have rz_eq : -rz + 2 * gExt.z = 0 := by
        cases Int.mul_eq_zero.mp hz2 with
        | inl h => exact False.elim (hg_ne h)
        | inr h => exact h
      congr 1 <;> grind

/-- Theorem 3: Component Invariance of Like-for-Like Axial vs. Transverse Tidal Curvature Ratios. -/
theorem thm3_like_for_like_axial_vs_transverse_tidal_ratio (gSad gSat : Int) :
    (2 * gSad) * gSat = gSad * (2 * gSat) := by
  grind

#print axioms thm1_product_rule_rescaling_nonzero_curl
#print axioms thm2_axisymmetric_saddle_traceless_and_invertible
#print axioms thm3_like_for_like_axial_vs_transverse_tidal_ratio

end VacuumStiffnessSaddleTheorems
