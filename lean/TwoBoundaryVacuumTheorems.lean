/-!
# Auxiliary Exact-Integer Dimensional and Polynomial Consistency Checks
Checked in **Lean 4.34.1** (`-DwarningAsError=true`) with `#print axioms` verification.

This auxiliary script checks discrete integer-exponent and polynomial identities referenced
in the exploratory working note:
  1. `thm1_uv_ir_one_parameter_dimensional_family`: Over SI base dimensions `[M, L, T]`
     (scaled by `2` so half-integer exponents of `(ℏ, c, G₀, H₀)` are exact integers),
     verifies `[c⁴ / G₀] = Force`, `[c H₀] = Acceleration`, `[ℓ_P] = [(ℏ G₀ / c³)^(1/2)] = Length`,
     `[R_H] = [c / H₀] = Length`, and proves that ANY convex integer-weighted combination
     `a • [ℓ_P] + b • [R_H]` with `a + b = k` has dimension `k • Length` (the 1-parameter
     Buckingham-Π family `ℓ_P^(1-β) R_H^β`), with `a = 1, b = 1, k = 2` (`β = 1/2`) giving
     the geometric-mean ansatz `√(ℓ_P R_H)`.
  2. `thm2_positive_definite_strain_gradient_quad`: Discrete non-negativity of `gradSq + lcSq * lap²`.
  3. `thm3_local_fourth_order_partial_fraction_split`: Algebraic numerator identity
     `(kSq + mSq) * (+1) + kSq * (-1) = mSq` illustrating opposite-sign residues `(+1, -1)`.
  4. `thm4_cubic_taylor_core_cancellation`: Polynomial cancellation `(3u - u³) - 3u(1 - u²) = 2u³`
     for the leading cubic Taylor term of `erf(u) - (2/√π) u exp(-u²)`.
  5. `thm5_bilayer_autocorrelation_continuity_and_zero_monopole`: Knot continuity and exact zero
     trapezoidal sum of the 4-segment piecewise-linear bilayer slab weight `W(u)` on `[0, 4H]`.
-/

set_option autoImplicit false

namespace TwoBoundaryVacuumTheorems

/-- SI dimension vector `[M, L, T]` scaled by `2` so square-root exponents are exact integers. -/
structure Dim2 where
  m : Int
  l : Int
  t : Int
  deriving DecidableEq, Repr

def dimAdd (a b : Dim2) : Dim2 := { m := a.m + b.m, l := a.l + b.l, t := a.t + b.t }
def dimSub (a b : Dim2) : Dim2 := { m := a.m - b.m, l := a.l - b.l, t := a.t - b.t }
def dimScale (k : Int) (a : Dim2) : Dim2 := { m := k * a.m, l := k * a.l, t := k * a.t }

def dimHbar : Dim2 := { m := 2,  l := 4,  t := -2 }
def dimC    : Dim2 := { m := 0,  l := 2,  t := -2 }
def dimG    : Dim2 := { m := -2, l := 6,  t := -4 }
def dimH0   : Dim2 := { m := 0,  l := 0,  t := -2 }

def dimLength : Dim2 := { m := 0, l := 2, t := 0 }
def dimAccel  : Dim2 := { m := 0, l := 2, t := -4 }
def dimForce  : Dim2 := { m := 2, l := 2, t := -4 }

/-- Planck length dimension `[ℓ_P] = (1/2)([ℏ] + [G₀] - 3[c])` in `2×`-scaled SI units. -/
def dimPlanckLength : Dim2 :=
  { m := (dimHbar.m + dimG.m - 3 * dimC.m) / 2,
    l := (dimHbar.l + dimG.l - 3 * dimC.l) / 2,
    t := (dimHbar.t + dimG.t - 3 * dimC.t) / 2 }

/-- Hubble radius dimension `[R_H] = [c] - [H₀]` in `2×`-scaled SI units. -/
def dimHubbleRadius : Dim2 := dimSub dimC dimH0

/-- Theorem 1: Buckingham-Π 1-Parameter Length Family `ℓ_P^(1-β) R_H^β` and `β = 1/2` Specialization.
    Four constants `(ℏ, c, G₀, H₀)` across three SI base dimensions `[M, L, T]` span a 1-parameter
    family of length scales: for every integer weight pair `(a, b)` with `a + b = k`,
    `a • [ℓ_P] + b • [R_H] = k • [Length]`. The geometric-mean specialization `a = 1, b = 1` (`k = 2`,
    corresponding to `β = 1/2`) yields `[ℓ_P] + [R_H] = 2 • [Length]`. -/
theorem thm1_uv_ir_one_parameter_dimensional_family (a b k : Int) (hsum : a + b = k) :
    dimSub (dimScale 4 dimC) dimG = dimForce ∧
    dimAdd dimC dimH0 = dimAccel ∧
    dimPlanckLength = dimLength ∧
    dimHubbleRadius = dimLength ∧
    dimAdd (dimScale a dimPlanckLength) (dimScale b dimHubbleRadius) = dimScale k dimLength ∧
    dimAdd dimPlanckLength dimHubbleRadius = dimScale 2 dimLength := by
  dsimp [dimHubbleRadius, dimPlanckLength, dimHbar, dimSub, dimAdd, dimScale, dimC, dimG, dimH0,
         dimForce, dimAccel, dimLength]
  refine ⟨rfl, rfl, rfl, rfl, ?_, rfl⟩
  congr 1 <;> grind

/-- Theorem 2: Non-Negativity of Discrete Quadratic Strain-Gradient Form `gradSq + lcSq * lap²`. -/
theorem thm2_positive_definite_strain_gradient_quad
    (gradSq lcSq lap : Int) (hGrad : gradSq ≥ 0) (hLc : lcSq > 0) :
    let E := gradSq + lcSq * (lap * lap)
    E ≥ 0 ∧ (E = 0 ↔ (gradSq = 0 ∧ lap = 0)) := by
  dsimp only
  have hLapSq : lap * lap ≥ 0 := by
    cases Int.le_total 0 lap with
    | inl h => exact Int.mul_nonneg h h
    | inr h =>
      have hn : -lap ≥ 0 := by grind
      have hprod : (-lap) * (-lap) ≥ 0 := Int.mul_nonneg hn hn
      grind
  have hTerm2 : lcSq * (lap * lap) ≥ 0 := Int.mul_nonneg (Int.le_of_lt hLc) hLapSq
  refine ⟨by grind, ?_⟩
  constructor
  · intro hZero
    have hg0 : gradSq = 0 := by grind
    have ht0 : lcSq * (lap * lap) = 0 := by grind
    have hLcNe : lcSq ≠ 0 := by grind
    have hls0 : lap * lap = 0 := by
      cases Int.mul_eq_zero.mp ht0 with
      | inl h => exact False.elim (hLcNe h)
      | inr h => exact h
    have hl0 : lap = 0 := by
      cases Int.mul_eq_zero.mp hls0 with
      | inl h => exact h
      | inr h => exact h
    exact ⟨hg0, hl0⟩
  · intro hBoth
    rcases hBoth with ⟨hg0, hl0⟩
    subst hg0; subst hl0
    grind

/-- Theorem 3: Partial-Fraction Numerator Identity `(kSq + mSq) * (+1) + kSq * (-1) = mSq`. -/
theorem thm3_local_fourth_order_partial_fraction_split (kSq mSq : Int) :
    let resMassless : Int := 1
    let resMassive  : Int := -1
    (kSq + mSq) * resMassless + kSq * resMassive = mSq ∧
    resMassless + resMassive = 0 ∧
    resMassless > 0 ∧
    resMassive < 0 := by
  dsimp only
  refine ⟨by grind, by decide, by decide, by decide⟩

/-- Theorem 4: Polynomial Cancellation `(3u - u³) - 3u(1 - u²) = 2u³`. -/
theorem thm4_cubic_taylor_core_cancellation (x u : Int) :
    (1 + x) * (1 - x) = 1 - x * x ∧
    (3 * u - u * u * u) - 3 * u * (1 - u * u) = 2 * (u * u * u) := by
  refine ⟨by grind, by grind⟩

/-- Piecewise-linear 4-segment bilayer slab cross-correlation weight `W(u)` on `[0, 4H]`:
    `w1(u) = u`, `w2(u) = 4H - 3u`, `w3(u) = 3u - 8H`, `w4(u) = 4H - u`. -/
def wSeg1 (u : Int) : Int := u
def wSeg2 (h u : Int) : Int := 4 * h - 3 * u
def wSeg3 (h u : Int) : Int := 3 * u - 8 * h
def wSeg4 (h u : Int) : Int := 4 * h - u

/-- Theorem 5: Bilayer Cross-Correlation Knot Continuity & Zero Trapezoidal Monopole Sum. -/
theorem thm5_bilayer_autocorrelation_continuity_and_zero_monopole (h : Int) :
    wSeg1 0 = 0 ∧
    wSeg1 h = wSeg2 h h ∧
    wSeg2 h (2 * h) = wSeg3 h (2 * h) ∧
    wSeg3 h (3 * h) = wSeg4 h (3 * h) ∧
    wSeg4 h (4 * h) = 0 ∧
    h * (wSeg1 0 + wSeg1 h) +
    h * (wSeg2 h h + wSeg2 h (2 * h)) +
    h * (wSeg3 h (2 * h) + wSeg3 h (3 * h)) +
    h * (wSeg4 h (3 * h) + wSeg4 h (4 * h)) = 0 := by
  unfold wSeg1 wSeg2 wSeg3 wSeg4
  refine ⟨by decide, by grind, by grind, by grind, by grind, by grind⟩

#print axioms thm1_uv_ir_one_parameter_dimensional_family
#print axioms thm2_positive_definite_strain_gradient_quad
#print axioms thm3_local_fourth_order_partial_fraction_split
#print axioms thm4_cubic_taylor_core_cancellation
#print axioms thm5_bilayer_autocorrelation_continuity_and_zero_monopole

end TwoBoundaryVacuumTheorems
