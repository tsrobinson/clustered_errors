/-
  ClaimC4.lean
  Pure Lean 4 core formalization of Claim C4 (Proposition 4 & Remark 5)
  from theory/results.tex (v1.2):
    - Exact finite-sample OLS normal equations for arbitrary unequal J_i
    - Exact algebraic partial derivatives of u_{ij}(theta) and c_i(theta)
    - Compact unequal-J_i plug-in derivative identities for G1_hat, G0_hat, GammaD_hat
    - Exact empirical influence-function centering: mean(psi_hat_un) = sigma_hat_tau^2
    - Population derivative identities (G0 = -G1, balanced G1 = G0 = 0) and E[psi_i^un]
    - Constant-effect null variance Var_D(c_i^*) and local-power non-centrality identity
    - Remark 5 balanced-design orthogonal-projection Pythagorean conservatism
  Zero Mathlib, zero sorry, zero custom axioms.
-/
import TheoryLean.Foundations

namespace TheoryLean

private theorem c4_div_mul_assoc {a b c : Rat} (hb : b ≠ 0) :
    (a / b) * (b * c) = a * c := by
  have h1 : (a / b) * (b * c) = ((a / b) * b) * c := by grind
  rw [h1, rat_div_mul_cancel hb]

private theorem c4_mul_div_cancel_left {a b : Rat} (ha : a ≠ 0) :
    a * (b / a) = b := by
  have h1 : a * (b / a) = (b / a) * a := by grind
  rw [h1, rat_div_mul_cancel ha]

/-! ### 1. Exact Finite-Sample OLS Normal Equations (Unequal `J_i`) -/

/-- Exact OLS normal equations and score orthogonality identities for arbitrary
    respondent round counts `J_i` and binary treatments `D_{ij} ∈ {0, 1}`. -/
theorem prop4_ols_normal_eqs (N : Nat) (J : Nat → Nat)
    (D Y : Nat → Nat → Rat)
    (hD : ∀ i j, i < N → j < J i → D i j = 0 ∨ D i j = 1)
    (hnS : sumN N (fun i => (J i : Rat)) ≠ 0)
    (hN1 : sumN N (fun i => sumN (J i) (fun j => D i j)) ≠ 0)
    (hN0 : sumN N (fun i => (J i : Rat)) - sumN N (fun i => sumN (J i) (fun j => D i j)) ≠ 0) :
    let nS := sumN N (fun i => (J i : Rat))
    let N1 := sumN N (fun i => sumN (J i) (fun j => D i j))
    let N0 := nS - N1
    let Dbar := N1 / nS
    let Y1bar := sumN N (fun i => sumN (J i) (fun j => D i j * Y i j)) / N1
    let Y0bar := sumN N (fun i => sumN (J i) (fun j => (1 - D i j) * Y i j)) / N0
    let ehat := fun i j => Y i j - (D i j * Y1bar + (1 - D i j) * Y0bar)
    let u := fun i j => (D i j - Dbar) * ehat i j
    sumN N (fun i => sumN (J i) (fun j => D i j * ehat i j)) = 0 ∧
    sumN N (fun i => sumN (J i) (fun j => (1 - D i j) * ehat i j)) = 0 ∧
    sumN N (fun i => sumN (J i) (fun j => ehat i j)) = 0 ∧
    sumN N (fun i => sumN (J i) (fun j => D i j * u i j)) = 0 ∧
    sumN N (fun i => sumN (J i) (fun j => (1 - D i j) * u i j)) = 0 ∧
    sumN N (fun i => sumN (J i) (fun j => u i j)) = 0 ∧
    sumN N (fun i => sumN (J i) (fun j => D i j) - (J i : Rat) * Dbar) = 0 := by
  intro nS N1 N0 Dbar Y1bar Y0bar ehat u
  have hDe : sumN N (fun i => sumN (J i) (fun j => D i j * ehat i j)) = 0 := by
    have hpt : ∀ i, i < N →
        sumN (J i) (fun j => D i j * ehat i j) =
        sumN (J i) (fun j => D i j * Y i j) - sumN (J i) (fun j => D i j) * Y1bar := by
      intro i hi
      rw [← sumN_mul_right, ← sumN_sub]
      apply sumN_congr
      intro j hj
      dsimp only [ehat]
      rcases hD i j hi hj with h0 | h1
      · rw [h0]; grind
      · rw [h1]; grind
    rw [sumN_congr hpt, sumN_sub, sumN_mul_right]
    dsimp only [Y1bar]
    rw [c4_mul_div_cancel_left hN1]
    grind
  have h1De : sumN N (fun i => sumN (J i) (fun j => (1 - D i j) * ehat i j)) = 0 := by
    have hN0_eq : sumN N (fun i => sumN (J i) (fun j => 1 - D i j)) = N0 := by
      have h1 : ∀ i, i < N → sumN (J i) (fun j => 1 - D i j) =
          (J i : Rat) - sumN (J i) (fun j => D i j) := by
        intro i _
        rw [sumN_sub, sumN_const]
        grind
      rw [sumN_congr h1, sumN_sub]
    have hpt : ∀ i, i < N →
        sumN (J i) (fun j => (1 - D i j) * ehat i j) =
        sumN (J i) (fun j => (1 - D i j) * Y i j) -
        sumN (J i) (fun j => 1 - D i j) * Y0bar := by
      intro i hi
      rw [← sumN_mul_right, ← sumN_sub]
      apply sumN_congr
      intro j hj
      dsimp only [ehat]
      rcases hD i j hi hj with h0 | h1
      · rw [h0]; grind
      · rw [h1]; grind
    rw [sumN_congr hpt, sumN_sub, sumN_mul_right, hN0_eq]
    dsimp only [Y0bar]
    rw [c4_mul_div_cancel_left hN0]
    grind
  have he : sumN N (fun i => sumN (J i) (fun j => ehat i j)) = 0 := by
    have hsplit : sumN N (fun i => sumN (J i) (fun j => ehat i j)) =
        sumN N (fun i => sumN (J i) (fun j => D i j * ehat i j + (1 - D i j) * ehat i j)) := by
      apply sumN_congr; intro i _
      apply sumN_congr; intro j _
      grind
    rw [hsplit]
    have hadd : ∀ i, i < N →
        sumN (J i) (fun j => D i j * ehat i j + (1 - D i j) * ehat i j) =
        sumN (J i) (fun j => D i j * ehat i j) + sumN (J i) (fun j => (1 - D i j) * ehat i j) :=
      fun i _ => sumN_add (J i) _ _
    rw [sumN_congr hadd, sumN_add, hDe, h1De]
    grind
  have hDu : sumN N (fun i => sumN (J i) (fun j => D i j * u i j)) = 0 := by
    have hpt : ∀ i, i < N →
        sumN (J i) (fun j => D i j * u i j) =
        (1 - Dbar) * sumN (J i) (fun j => D i j * ehat i j) := by
      intro i hi
      rw [← sumN_mul_left]
      apply sumN_congr; intro j hj
      dsimp only [u]
      rcases hD i j hi hj with h0 | h1
      · rw [h0]; grind
      · rw [h1]; grind
    rw [sumN_congr hpt, sumN_mul_left, hDe]
    grind
  have h1Du : sumN N (fun i => sumN (J i) (fun j => (1 - D i j) * u i j)) = 0 := by
    have hpt : ∀ i, i < N →
        sumN (J i) (fun j => (1 - D i j) * u i j) =
        (-Dbar) * sumN (J i) (fun j => (1 - D i j) * ehat i j) := by
      intro i hi
      rw [← sumN_mul_left]
      apply sumN_congr; intro j hj
      dsimp only [u]
      rcases hD i j hi hj with h0 | h1
      · rw [h0]; grind
      · rw [h1]; grind
    rw [sumN_congr hpt, sumN_mul_left, h1De]
    grind
  have hu : sumN N (fun i => sumN (J i) (fun j => u i j)) = 0 := by
    have hsplit : sumN N (fun i => sumN (J i) (fun j => u i j)) =
        sumN N (fun i => sumN (J i) (fun j => D i j * u i j + (1 - D i j) * u i j)) := by
      apply sumN_congr; intro i _
      apply sumN_congr; intro j _
      grind
    rw [hsplit]
    have hadd : ∀ i, i < N →
        sumN (J i) (fun j => D i j * u i j + (1 - D i j) * u i j) =
        sumN (J i) (fun j => D i j * u i j) + sumN (J i) (fun j => (1 - D i j) * u i j) :=
      fun i _ => sumN_add (J i) _ _
    rw [sumN_congr hadd, sumN_add, hDu, h1Du]
    grind
  have hK : sumN N (fun i => sumN (J i) (fun j => D i j) - (J i : Rat) * Dbar) = 0 := by
    rw [sumN_sub, sumN_mul_right]
    dsimp only [Dbar]
    rw [c4_mul_div_cancel_left hnS]
    grind
  exact ⟨hDe, h1De, he, hDu, h1Du, hu, hK⟩

/-! ### 2. Exact Partial Derivatives of `u_{ij}(θ)` and Compact `G1_hat`, `G0_hat`, `GammaD_hat` -/

/-- Parameterized observation score `u_{ij}(θ_D, θ_1, θ_0)`. -/
def scoreParam (θD θ1 θ0 d y : Rat) : Rat :=
  (d - θD) * (d * (y - θ1) + (1 - d) * (y - θ0))

/-- Proposition 4(d) proof: Exact first-order Taylor expansion of `u_{ij}(θ + h) - u_{ij}(θ)`
    for binary `d ∈ {0, 1}`, certifying the partial derivatives
    `∂u/∂θ_D = -(d(y - θ_1) + (1 - d)(y - θ_0))`, `∂u/∂θ_1 = -(1 - θ_D) d`, `∂u/∂θ_0 = θ_D (1 - d)`. -/
theorem prop4d_score_partial_derivatives (θD θ1 θ0 hD h1 h0 d y : Rat)
    (hd : d = 0 ∨ d = 1) :
    scoreParam (θD + hD) (θ1 + h1) (θ0 + h0) d y - scoreParam θD θ1 θ0 d y =
    hD * (-(d * (y - θ1) + (1 - d) * (y - θ0))) +
    h1 * (-(1 - θD) * d) +
    h0 * (θD * (1 - d)) +
    hD * (h1 * d + h0 * (1 - d)) := by
  unfold scoreParam
  rcases hd with rfl | rfl <;> grind

/-- Proposition 4(d), Eq. (G1_G0_hat): Exact reduction of the sample `θ_1`-derivative
    `N^{-1} ∑_i ∂c_i/∂θ_1|_{θ_hat}` to `-(2(1 - Dbar)/N) ∑_i K_i U_i` via the OLS normal equation
    `∑_{i,j} D_{ij} u_{ij} = 0`. -/
theorem prop4d_G1_hat_exact (N : Nat) (J : Nat → Nat)
    (D Y : Nat → Nat → Rat)
    (hD : ∀ i j, i < N → j < J i → D i j = 0 ∨ D i j = 1)
    (hnS : sumN N (fun i => (J i : Rat)) ≠ 0)
    (hN1 : sumN N (fun i => sumN (J i) (fun j => D i j)) ≠ 0)
    (hN0 : sumN N (fun i => (J i : Rat)) - sumN N (fun i => sumN (J i) (fun j => D i j)) ≠ 0) :
    let nS := sumN N (fun i => (J i : Rat))
    let N1 := sumN N (fun i => sumN (J i) (fun j => D i j))
    let N0 := nS - N1
    let Dbar := N1 / nS
    let Y1bar := sumN N (fun i => sumN (J i) (fun j => D i j * Y i j)) / N1
    let Y0bar := sumN N (fun i => sumN (J i) (fun j => (1 - D i j) * Y i j)) / N0
    let ehat := fun i j => Y i j - (D i j * Y1bar + (1 - D i j) * Y0bar)
    let u := fun i j => (D i j - Dbar) * ehat i j
    let K := fun i => sumN (J i) (fun j => D i j)
    let U := fun i => sumN (J i) (fun j => u i j)
    (1 / (N : Rat)) * sumN N (fun i => -2 * (1 - Dbar) * offDiagSum (J i) (fun j k => D i j * u i k)) =
    (-(2 * (1 - Dbar)) / (N : Rat)) * sumN N (fun i => K i * U i) := by
  intro nS N1 N0 Dbar Y1bar Y0bar ehat u K U
  have hnorm := prop4_ols_normal_eqs N J D Y hD hnS hN1 hN0
  have hDu : sumN N (fun i => sumN (J i) (fun j => D i j * u i j)) = 0 := hnorm.2.2.2.1
  have hoff : ∀ i, i < N →
      offDiagSum (J i) (fun j k => D i j * u i k) =
      K i * U i - sumN (J i) (fun j => D i j * u i j) := by
    intro i _
    have hd := double_sum_eq_diag_add_offDiag (J i) (fun j k => D i j * u i k)
    have hp := sumN_mul_sumN (J i) (J i) (fun j => D i j) (fun k => u i k)
    dsimp only [K, U]
    grind
  rw [sumN_mul_left, sumN_congr hoff, sumN_sub, hDu]
  grind

/-- Proposition 4(d), Eq. (G1_G0_hat): Exact reduction of the sample `θ_0`-derivative
    `N^{-1} ∑_i ∂c_i/∂θ_0|_{θ_hat}` to `(2 Dbar / N) ∑_i (J_i - K_i) U_i` via the OLS normal equation
    `∑_{i,j} (1 - D_{ij}) u_{ij} = 0`. -/
theorem prop4d_G0_hat_exact (N : Nat) (J : Nat → Nat)
    (D Y : Nat → Nat → Rat)
    (hD : ∀ i j, i < N → j < J i → D i j = 0 ∨ D i j = 1)
    (hnS : sumN N (fun i => (J i : Rat)) ≠ 0)
    (hN1 : sumN N (fun i => sumN (J i) (fun j => D i j)) ≠ 0)
    (hN0 : sumN N (fun i => (J i : Rat)) - sumN N (fun i => sumN (J i) (fun j => D i j)) ≠ 0) :
    let nS := sumN N (fun i => (J i : Rat))
    let N1 := sumN N (fun i => sumN (J i) (fun j => D i j))
    let N0 := nS - N1
    let Dbar := N1 / nS
    let Y1bar := sumN N (fun i => sumN (J i) (fun j => D i j * Y i j)) / N1
    let Y0bar := sumN N (fun i => sumN (J i) (fun j => (1 - D i j) * Y i j)) / N0
    let ehat := fun i j => Y i j - (D i j * Y1bar + (1 - D i j) * Y0bar)
    let u := fun i j => (D i j - Dbar) * ehat i j
    let K := fun i => sumN (J i) (fun j => D i j)
    let U := fun i => sumN (J i) (fun j => u i j)
    (1 / (N : Rat)) * sumN N (fun i => 2 * Dbar * offDiagSum (J i) (fun j k => (1 - D i j) * u i k)) =
    ((2 * Dbar) / (N : Rat)) * sumN N (fun i => ((J i : Rat) - K i) * U i) := by
  intro nS N1 N0 Dbar Y1bar Y0bar ehat u K U
  have hnorm := prop4_ols_normal_eqs N J D Y hD hnS hN1 hN0
  have h1Du : sumN N (fun i => sumN (J i) (fun j => (1 - D i j) * u i j)) = 0 := hnorm.2.2.2.2.1
  have hoff : ∀ i, i < N →
      offDiagSum (J i) (fun j k => (1 - D i j) * u i k) =
      ((J i : Rat) - K i) * U i - sumN (J i) (fun j => (1 - D i j) * u i j) := by
    intro i _
    have hd := double_sum_eq_diag_add_offDiag (J i) (fun j k => (1 - D i j) * u i k)
    have hp := sumN_mul_sumN (J i) (J i) (fun j => 1 - D i j) (fun k => u i k)
    have hsum1D : sumN (J i) (fun j => 1 - D i j) = (J i : Rat) - K i := by
      rw [sumN_sub, sumN_const]; dsimp only [K]; grind
    dsimp only [K, U] at *
    grind
  rw [sumN_mul_left, sumN_congr hoff, sumN_sub, h1Du]
  grind

/-- Proposition 4(d), Eq. (psi_hat): Exact representation of the sample `θ_D`-derivative
    `GammaD_hat^un` as `-(2/N) ∑_i [(∑_j ehat_{ij}) U_i - ∑_j ehat_{ij} u_{ij}]`. -/
theorem prop4d_GammaD_hat_exact (N : Nat) (J : Nat → Nat)
    (ehat u : Nat → Nat → Rat) :
    (1 / (N : Rat)) * sumN N (fun i => -2 * offDiagSum (J i) (fun j k => ehat i j * u i k)) =
    (-(2 : Rat) / (N : Rat)) * sumN N (fun i =>
      sumN (J i) (fun j => ehat i j) * sumN (J i) (fun j => u i j) -
      sumN (J i) (fun j => ehat i j * u i j)) := by
  have hoff : ∀ i, i < N →
      offDiagSum (J i) (fun j k => ehat i j * u i k) =
      sumN (J i) (fun j => ehat i j) * sumN (J i) (fun j => u i j) -
      sumN (J i) (fun j => ehat i j * u i j) := by
    intro i _
    have hd := double_sum_eq_diag_add_offDiag (J i) (fun j k => ehat i j * u i k)
    have hp := sumN_mul_sumN (J i) (J i) (fun j => ehat i j) (fun k => u i k)
    grind
  rw [sumN_mul_left, sumN_congr hoff]
  grind

/-! ### 3. Exact Empirical Influence-Function Mean Identity (`mean(psi_hat_un) = sigma_hat_tau^2`) -/

/-- Proposition 4(d), Eq. (psi_un_hat): For arbitrary unequal `J_i`, the sample average of the
    full unequal-`J_i` empirical influence function `psi_hat_i^un` equals `sigma_hat_tau^2`
    identically on every sample (for any values of the nuisance-derivative coefficients
    `gammaD_hat`, `G1_hat`, `G0_hat`). -/
theorem prop4d_psi_hat_un_mean_eq_sigma_hat (N : Nat) (J : Nat → Nat)
    (D Y : Nat → Nat → Rat) (gammaD_hat G1_hat G0_hat : Rat)
    (hD : ∀ i j, i < N → j < J i → D i j = 0 ∨ D i j = 1)
    (hN : (N : Rat) ≠ 0)
    (hnS : sumN N (fun i => (J i : Rat)) ≠ 0)
    (hN1 : sumN N (fun i => sumN (J i) (fun j => D i j)) ≠ 0)
    (hN0 : sumN N (fun i => (J i : Rat)) - sumN N (fun i => sumN (J i) (fun j => D i j)) ≠ 0) :
    let nS := sumN N (fun i => (J i : Rat))
    let N1 := sumN N (fun i => sumN (J i) (fun j => D i j))
    let N0 := nS - N1
    let Dbar := N1 / nS
    let Y1bar := sumN N (fun i => sumN (J i) (fun j => D i j * Y i j)) / N1
    let Y0bar := sumN N (fun i => sumN (J i) (fun j => (1 - D i j) * Y i j)) / N0
    let ehat := fun i j => Y i j - (D i j * Y1bar + (1 - D i j) * Y0bar)
    let u := fun i j => (D i j - Dbar) * ehat i j
    let K := fun i => sumN (J i) (fun j => D i j)
    let c := fun i => sumN (J i) (fun j => u i j) * sumN (J i) (fun j => u i j) -
                      sumN (J i) (fun j => u i j * u i j)
    let P := fun i => (J i : Rat) * ((J i : Rat) - 1)
    let PS := sumN N P
    let Pbar := PS / (N : Rat)
    let kappa_un := Pbar * Dbar * Dbar * (1 - Dbar) * (1 - Dbar)
    let sigma_hat := (sumN N c / (N : Rat)) / kappa_un
    let psi_hat := fun i =>
      c i / kappa_un
      - ((P i - Pbar) / Pbar) * sigma_hat
      + gammaD_hat * ((K i - (J i : Rat) * Dbar) / (nS / (N : Rat)))
      + (G1_hat / kappa_un) * ((N : Rat) / N1) * sumN (J i) (fun j => D i j * ehat i j)
      + (G0_hat / kappa_un) * ((N : Rat) / N0) * sumN (J i) (fun j => (1 - D i j) * ehat i j)
    (1 / (N : Rat)) * sumN N psi_hat = sigma_hat := by
  intro nS N1 N0 Dbar Y1bar Y0bar ehat u K c P PS Pbar kappa_un sigma_hat psi_hat
  have hnorm := prop4_ols_normal_eqs N J D Y hD hnS hN1 hN0
  have hDe : sumN N (fun i => sumN (J i) (fun j => D i j * ehat i j)) = 0 := hnorm.1
  have h1De : sumN N (fun i => sumN (J i) (fun j => (1 - D i j) * ehat i j)) = 0 := hnorm.2.1
  have hK : sumN N (fun i => K i - (J i : Rat) * Dbar) = 0 := hnorm.2.2.2.2.2.2
  have hP0 : sumN N (fun i => P i - Pbar) = 0 := by
    rw [sumN_sub, sumN_const]
    dsimp only [Pbar, PS]
    rw [c4_mul_div_cancel_left hN]
    grind
  -- Split sumN N psi_hat term by term
  dsimp only [psi_hat]
  rw [sumN_add, sumN_add, sumN_add, sumN_sub]
  -- Term 2: -∑ ((P i - Pbar) / Pbar) * sigma_hat = 0
  have ht2 : sumN N (fun i => ((P i - Pbar) / Pbar) * sigma_hat) = 0 := by
    rw [sumN_mul_right, sumN_div, hP0]
    grind
  -- Term 3: ∑ gammaD_hat * ((K i - J_i * Dbar) / (nS / N)) = 0
  have ht3 : sumN N (fun i => gammaD_hat * ((K i - (J i : Rat) * Dbar) / (nS / (N : Rat)))) = 0 := by
    rw [sumN_mul_left, sumN_div, hK]
    grind
  -- Term 4: ∑ (G1_hat / kappa_un) * (N / N1) * ∑ D_ij ehat_ij = 0
  have ht4 : sumN N (fun i => (G1_hat / kappa_un) * ((N : Rat) / N1) *
      sumN (J i) (fun j => D i j * ehat i j)) = 0 := by
    rw [sumN_mul_left, hDe]
    grind
  -- Term 5: ∑ (G0_hat / kappa_un) * (N / N0) * ∑ (1 - D_ij) ehat_ij = 0
  have ht5 : sumN N (fun i => (G0_hat / kappa_un) * ((N : Rat) / N0) *
      sumN (J i) (fun j => (1 - D i j) * ehat i j)) = 0 := by
    rw [sumN_mul_left, h1De]
    grind
  rw [ht2, ht3, ht4, ht5, sumN_div]
  dsimp only [sigma_hat]
  clear hnorm hDe h1De hK hP0 ht2 ht3 ht4 ht5 hD hnS hN1 hN0
  grind

/-! ### 4. Population Derivative Identities (`G0 = -G1`, Balanced `G1 = G0 = 0`, `E[psi_i^un]`) -/

/-- Population score `u_{ij}^*(d)` at centered potential outcomes `(y1, y0)` and treatment probability `p`. -/
def popScoreC4 (p y1 y0 : Rat) (d : Bool) : Rat :=
  (b2r d - p) * (b2r d * y1 + (1 - b2r d) * y0)

/-- Proposition 4(d) proof: Exact Bernoulli(`p`) pair expectations for the three nuisance
    derivatives `∂c_i/∂θ_1`, `∂c_i/∂θ_0`, and `∂c_i/∂θ_D`. -/
theorem prop4d_pop_pair_deriv_expectations (p y1j y0j y1k y0k : Rat) :
    bernExp2 p (fun dj dk => -2 * (1 - p) * b2r dj * popScoreC4 p y1k y0k dk) =
      -2 * p * p * (1 - p) * (1 - p) * (y1k - y0k) ∧
    bernExp2 p (fun dj dk => 2 * p * (1 - b2r dj) * popScoreC4 p y1k y0k dk) =
      2 * p * p * (1 - p) * (1 - p) * (y1k - y0k) ∧
    bernExp2 p (fun dj dk =>
        -2 * (b2r dj * y1j + (1 - b2r dj) * y0j) * popScoreC4 p y1k y0k dk) =
      -2 * p * (1 - p) * (p * y1j + (1 - p) * y0j) * (y1k - y0k) := by
  unfold bernExp2 bernExp popScoreC4 b2r
  simp only [↓reduceIte, Bool.false_eq_true]
  refine ⟨by grind, by grind, by grind⟩

/-- Proposition 4(d), lines 610–620: Summing the exact population pair expectations over `j ≠ k`
    for respondent `i` yields `G_{1,i} = -2 p^2(1-p)^2 (J_i - 1) ∑_k τ_{ik}`, `G_{0,i} = -G_{1,i}`,
    and under balanced `J_i ≡ J` with zero-sum centered effects, `G_1 = G_0 = 0` identically. -/
theorem prop4d_pop_G1_G0_and_balanced_zero (M : Nat) (J : Nat → Nat) (p : Rat)
    (tau : Nat → Nat → Rat) :
    let G1_i := fun i => offDiagSum (J i) (fun _ k => -2 * p * p * (1 - p) * (1 - p) * tau i k)
    let G0_i := fun i => offDiagSum (J i) (fun _ k => 2 * p * p * (1 - p) * (1 - p) * tau i k)
    (∀ i, G1_i i = -2 * p * p * (1 - p) * (1 - p) * (((J i : Rat) - 1) * sumN (J i) (fun k => tau i k))) ∧
    (∀ i, G0_i i = -G1_i i) ∧
    sumN M G0_i = -sumN M G1_i ∧
    (∀ J0 : Nat, (∀ i, i < M → J i = J0) →
      sumN M (fun i => sumN (J i) (fun k => tau i k)) = 0 →
      sumN M G1_i = 0 ∧ sumN M G0_i = 0) := by
  intro G1_i G0_i
  have hG1 : ∀ i, G1_i i =
      -2 * p * p * (1 - p) * (1 - p) * (((J i : Rat) - 1) * sumN (J i) (fun k => tau i k)) := by
    intro i
    dsimp only [G1_i]
    have hd := double_sum_eq_diag_add_offDiag (J i)
      (fun _ k => -2 * p * p * (1 - p) * (1 - p) * tau i k)
    have hconst : sumN (J i) (fun _ => sumN (J i) (fun k => -2 * p * p * (1 - p) * (1 - p) * tau i k)) =
        (J i : Rat) * (-2 * p * p * (1 - p) * (1 - p) * sumN (J i) (fun k => tau i k)) := by
      rw [sumN_const, sumN_mul_left]
    have hdiag : sumN (J i) (fun j => -2 * p * p * (1 - p) * (1 - p) * tau i j) =
        -2 * p * p * (1 - p) * (1 - p) * sumN (J i) (fun k => tau i k) := by
      rw [sumN_mul_left]
    grind
  have hG0 : ∀ i, G0_i i = -G1_i i := by
    intro i
    dsimp only [G0_i, G1_i, offDiagSum]
    rw [← sumN_neg]
    apply sumN_congr; intro j _
    rw [← sumN_neg]
    apply sumN_congr; intro k _
    by_cases hjk : j = k <;> simp [hjk] <;> grind
  have hsum : sumN M G0_i = -sumN M G1_i := by
    rw [sumN_congr (fun i _ => hG0 i), sumN_neg]
  refine ⟨hG1, hG0, hsum, ?_⟩
  intro J0 hbal hzero
  have h1 : sumN M G1_i =
      (-2 * p * p * (1 - p) * (1 - p) * ((J0 : Rat) - 1)) *
      sumN M (fun i => sumN (J i) (fun k => tau i k)) := by
    rw [← sumN_mul_left]
    apply sumN_congr; intro i hi
    rw [hG1 i, hbal i hi]
    grind
  rw [h1, hzero] at hsum ⊢
  exact ⟨by grind, by grind⟩

/-- Proposition 4(d), Eq. (psi_un): Exact averaging of the unequal-`J_i` population IF
    expectation `μ_{ψ,i}^un = (P_i / Pbar) σ_{τ,i}^2 - ((P_i - Pbar) / Pbar) σ_τ^2` to `σ_τ^2`. -/
theorem prop4d_pop_psi_un_mean (M : Nat) (P sig_i : Nat → Rat)
    (hM : (M : Rat) ≠ 0) (hPM : sumN M P ≠ 0) :
    let PM := sumN M P
    let Pbar := PM / (M : Rat)
    let sig_tau := sumN M (fun i => P i * sig_i i) / PM
    let mu_psi := fun i => (P i / Pbar) * sig_i i - ((P i - Pbar) / Pbar) * sig_tau
    (1 / (M : Rat)) * sumN M mu_psi = sig_tau := by
  intro PM Pbar sig_tau mu_psi
  have hP0 : sumN M (fun i => P i - Pbar) = 0 := by
    rw [sumN_sub, sumN_const]
    dsimp only [Pbar, PM]
    rw [c4_mul_div_cancel_left hM]
    grind
  have hPbar_ne : Pbar ≠ 0 := by
    intro h
    have h1 : Pbar * (M : Rat) = PM := rat_div_mul_cancel hM
    grind
  dsimp only [mu_psi]
  rw [sumN_sub]
  have ht2 : sumN M (fun i => ((P i - Pbar) / Pbar) * sig_tau) = 0 := by
    rw [sumN_mul_right, sumN_div, hP0]
    grind
  have ht1 : sumN M (fun i => (P i / Pbar) * sig_i i) =
      sumN M (fun i => P i * sig_i i) / Pbar := by
    rw [← sumN_div]
    apply sumN_congr; intro i _
    grind
  rw [ht2, ht1]
  have hrel : (1 / (M : Rat)) * (sumN M (fun i => P i * sig_i i) / Pbar) =
      sumN M (fun i => P i * sig_i i) / PM := by
    apply rat_eq_of_mul_right hPM
    rw [rat_div_mul_cancel hPM]
    have hPM_eq : sumN M P = (M : Rat) * Pbar := by
      dsimp only [Pbar, PM]
      rw [c4_mul_div_cancel_left hM]
    have h1 : (1 / (M : Rat)) * (sumN M (fun i => P i * sig_i i) / Pbar) * ((M : Rat) * Pbar) =
        ((1 / (M : Rat)) * (M : Rat)) * ((sumN M (fun i => P i * sig_i i) / Pbar) * Pbar) := by
      clear hP0 hPM_eq hPM hPbar_ne hM
      grind
    rw [hPM_eq, h1, rat_div_mul_cancel hM, rat_div_mul_cancel hPbar_ne]
    grind
  rw [show sumN M (fun i => P i * sig_i i) / Pbar - 0 =
      sumN M (fun i => P i * sig_i i) / Pbar by grind, hrel]

/-! ### 5. Constant-Effect Null Variance `Var_D(c_i^*)` & Local Power Identity (Prop. 4(c)) -/

/-- Proposition 4(c), lines 630–636: Under constant effects (`Y_1 = Y_0 = Y`), exact Bernoulli(`p`)
    moments show `E[u_j^*] = 0`, `E[(u_j^* u_k^*)^2] = p^2(1-p)^2 Y_j^2 Y_k^2`, and all cross-pair
    terms with 3 or 4 distinct rounds vanish identically; hence
    `Omega_sigma(0) = 2 eta_4 sigma_Y^4 / (J (J - 1) p^2 (1 - p)^2)` and the squared
    non-centrality parameter equals `h^2 p^2 (1 - p)^2 J (J - 1) / (2 eta_4 sigma_Y^4)`. -/
theorem prop4c_const_effect_null_var_and_ncp (p yj yk ya yb h J eta4 sY : Rat)
    (hJ : J ≠ 0) (hJ1 : J - 1 ≠ 0) (hp : p ≠ 0) (hp1 : 1 - p ≠ 0)
    (heta : eta4 ≠ 0) (hsY : sY ≠ 0) :
    bernExp p (fun dj => popScoreC4 p yj yj dj) = 0 ∧
    bernExp2 p (fun dj dk =>
      (popScoreC4 p yj yj dj * popScoreC4 p yk yk dk) *
      (popScoreC4 p yj yj dj * popScoreC4 p yk yk dk)) =
      p * p * (1 - p) * (1 - p) * (yj * yj) * (yk * yk) ∧
    bernExp3 p (fun dj dk da =>
      (popScoreC4 p yj yj dj * popScoreC4 p yk yk dk) *
      (popScoreC4 p yj yj dj * popScoreC4 p ya ya da)) = 0 ∧
    bernExp4 p (fun dj dk da db =>
      (popScoreC4 p yj yj dj * popScoreC4 p yk yk dk) *
      (popScoreC4 p ya ya da * popScoreC4 p yb yb db)) = 0 ∧
    let kappa := J * (J - 1) * p * p * (1 - p) * (1 - p)
    let var_c := 2 * J * (J - 1) * p * p * (1 - p) * (1 - p) * eta4 * (sY * sY * sY * sY)
    let omega0 := var_c / (kappa * kappa)
    omega0 = (2 * eta4 * (sY * sY * sY * sY)) / (J * (J - 1) * p * p * (1 - p) * (1 - p)) ∧
    (h * h) / omega0 =
      (h * h * p * p * (1 - p) * (1 - p) * J * (J - 1)) / (2 * eta4 * (sY * sY * sY * sY)) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · unfold bernExp popScoreC4 b2r; simp only [↓reduceIte, Bool.false_eq_true]; grind
  · unfold bernExp2 bernExp popScoreC4 b2r; simp only [↓reduceIte, Bool.false_eq_true]; grind
  · unfold bernExp3 bernExp2 bernExp popScoreC4 b2r; simp only [↓reduceIte, Bool.false_eq_true]; grind
  · unfold bernExp4 bernExp3 bernExp2 bernExp popScoreC4 b2r
    simp only [↓reduceIte, Bool.false_eq_true]; grind
  · have hkap : J * (J - 1) * p * p * (1 - p) * (1 - p) ≠ 0 :=
      rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero
        (rat_mul_ne_zero hJ hJ1) hp) hp) hp1) hp1
    have hkap2 : (J * (J - 1) * p * p * (1 - p) * (1 - p)) *
        (J * (J - 1) * p * p * (1 - p) * (1 - p)) ≠ 0 := rat_mul_ne_zero hkap hkap
    apply rat_eq_of_mul_right hkap2
    rw [rat_div_mul_cancel hkap2, c4_div_mul_assoc hkap]
    clear hkap hkap2 hJ hJ1 hp hp1 heta hsY
    grind
  · have hkap : J * (J - 1) * p * p * (1 - p) * (1 - p) ≠ 0 :=
      rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero
        (rat_mul_ne_zero hJ hJ1) hp) hp) hp1) hp1
    have hkap2 : (J * (J - 1) * p * p * (1 - p) * (1 - p)) *
        (J * (J - 1) * p * p * (1 - p) * (1 - p)) ≠ 0 := rat_mul_ne_zero hkap hkap
    have hsY4 : sY * sY * sY * sY ≠ 0 :=
      rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero hsY hsY) hsY) hsY
    have h2es : 2 * eta4 * (sY * sY * sY * sY) ≠ 0 :=
      rat_mul_ne_zero (rat_mul_ne_zero (by decide) heta) hsY4
    have hom_eq : (2 * J * (J - 1) * p * p * (1 - p) * (1 - p) * eta4 * (sY * sY * sY * sY)) /
        ((J * (J - 1) * p * p * (1 - p) * (1 - p)) * (J * (J - 1) * p * p * (1 - p) * (1 - p))) =
        (2 * eta4 * (sY * sY * sY * sY)) / (J * (J - 1) * p * p * (1 - p) * (1 - p)) := by
      apply rat_eq_of_mul_right hkap2
      rw [rat_div_mul_cancel hkap2, c4_div_mul_assoc hkap]
      clear hkap hkap2 hsY4 h2es hJ hJ1 hp hp1 heta hsY; grind
    rw [hom_eq]
    have hom_ne : (2 * eta4 * (sY * sY * sY * sY)) /
        (J * (J - 1) * p * p * (1 - p) * (1 - p)) ≠ 0 := by
      intro hz
      have h1 : ((2 * eta4 * (sY * sY * sY * sY)) /
          (J * (J - 1) * p * p * (1 - p) * (1 - p))) *
          (J * (J - 1) * p * p * (1 - p) * (1 - p)) = 2 * eta4 * (sY * sY * sY * sY) :=
        rat_div_mul_cancel hkap
      rw [hz] at h1
      exact h2es (by grind)
    apply rat_eq_of_mul_right h2es
    rw [rat_div_mul_cancel h2es]
    let A := 2 * eta4 * (sY * sY * sY * sY)
    let K := J * (J - 1) * p * p * (1 - p) * (1 - p)
    have hAK : (A / K) * K = A := rat_div_mul_cancel hkap
    have hmul : ((h * h) / (A / K)) * A = (((h * h) / (A / K)) * (A / K)) * K := by
      calc ((h * h) / (A / K)) * A
          = ((h * h) / (A / K)) * ((A / K) * K) := by rw [hAK]
        _ = (((h * h) / (A / K)) * (A / K)) * K := by
            clear hAK hom_eq hom_ne hkap hkap2 hsY4 h2es hJ hJ1 hp hp1 heta hsY; grind
    change ((h * h) / (A / K)) * A = h * h * p * p * (1 - p) * (1 - p) * J * (J - 1)
    rw [hmul, rat_div_mul_cancel hom_ne]
    dsimp only [K]
    clear hmul hAK hom_eq hom_ne hkap hkap2 hsY4 h2es hJ hJ1 hp hp1 heta hsY A
    grind

/-! ### 6. Remark 5: Balanced-Design Orthogonal-Projection Pythagorean Conservatism -/

/-- Remark 5, line 669–672: Exact round-level design covariance identity
    `E[(D - p) u^*] = p(1 - p) [(p Y_1 + (1 - p) Y_0) + (1 - 2p)(Y_1 - Y_0)]`. -/
theorem prop4_rem5_round_cov_identity (p y1 y0 : Rat) :
    bernExp p (fun d => (b2r d - p) * popScoreC4 p y1 y0 d) =
    p * (1 - p) * ((p * y1 + (1 - p) * y0) + (1 - 2 * p) * (y1 - y0)) := by
  unfold bernExp popScoreC4 b2r
  simp only [↓reduceIte, Bool.false_eq_true]
  grind

/-- Remark 5, lines 673–678: Exact respondent-level orthogonal-projection identity
    `Cov_D(c_i^* / kappa_p, Dbar_i - p) = -gamma_{D,i} * (p(1 - p) / J)` for balanced `J ≥ 2`. -/
theorem prop4_rem5_respondent_cov_eq_neg_gamma_var (J : Nat) (p : Rat)
    (Y1 Y0 : Nat → Rat)
    (hJ : (J : Rat) ≠ 0) (hJ1 : (J : Rat) - 1 ≠ 0)
    (hp : p ≠ 0) (hp1 : 1 - p ≠ 0) :
    let kappa := (J : Rat) * ((J : Rat) - 1) * p * p * (1 - p) * (1 - p)
    let GammaDi := -2 * p * (1 - p) *
      offDiagSum J (fun j k => (p * Y1 j + (1 - p) * Y0 j) * (Y1 k - Y0 k))
    let sig_i := offDiagSum J (fun j k => (Y1 j - Y0 j) * (Y1 k - Y0 k)) /
      ((J : Rat) * ((J : Rat) - 1))
    let gammaDi := GammaDi / kappa - (2 * (1 - 2 * p) / (p * (1 - p))) * sig_i
    let cov_i := (1 / (kappa * (J : Rat))) *
      offDiagSum J (fun j k =>
        2 * bernExp p (fun dj => (b2r dj - p) * popScoreC4 p (Y1 j) (Y0 j) dj) *
            bernExp p (fun dk => popScoreC4 p (Y1 k) (Y0 k) dk))
    cov_i = -gammaDi * (p * (1 - p) / (J : Rat)) := by
  intro kappa GammaDi sig_i gammaDi cov_i
  have hEu : ∀ k, bernExp p (fun dk => popScoreC4 p (Y1 k) (Y0 k) dk) =
      p * (1 - p) * (Y1 k - Y0 k) := by
    intro k; unfold bernExp popScoreC4 b2r; simp only [↓reduceIte, Bool.false_eq_true]; grind
  -- Expand the off-diagonal sum inside cov_i
  have hsum : offDiagSum J (fun j k =>
        2 * bernExp p (fun dj => (b2r dj - p) * popScoreC4 p (Y1 j) (Y0 j) dj) *
            bernExp p (fun dk => popScoreC4 p (Y1 k) (Y0 k) dk)) =
      2 * p * p * (1 - p) * (1 - p) *
        offDiagSum J (fun j k => (p * Y1 j + (1 - p) * Y0 j) * (Y1 k - Y0 k)) +
      2 * p * p * (1 - p) * (1 - p) * (1 - 2 * p) *
        offDiagSum J (fun j k => (Y1 j - Y0 j) * (Y1 k - Y0 k)) := by
    unfold offDiagSum
    rw [← sumN_mul_left, ← sumN_mul_left, ← sumN_add]
    apply sumN_congr; intro j _
    rw [← sumN_mul_left, ← sumN_mul_left, ← sumN_add]
    apply sumN_congr; intro k _
    by_cases hjk : j = k
    · simp only [hjk, ↓reduceIte]; grind
    · simp only [hjk, ↓reduceIte]
      rw [prop4_rem5_round_cov_identity, hEu]
      grind
  dsimp only [cov_i]
  rw [hsum]
  let S1 := offDiagSum J (fun j k => (p * Y1 j + (1 - p) * Y0 j) * (Y1 k - Y0 k))
  let S2 := offDiagSum J (fun j k => (Y1 j - Y0 j) * (Y1 k - Y0 k))
  have hJJ1 : (J : Rat) * ((J : Rat) - 1) ≠ 0 := rat_mul_ne_zero hJ hJ1
  have hpp1 : p * (1 - p) ≠ 0 := rat_mul_ne_zero hp hp1
  have hkap : kappa ≠ 0 := by
    dsimp only [kappa]
    exact rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero
      (rat_mul_ne_zero hJ hJ1) hp) hp) hp1) hp1
  have hkapJ : kappa * (J : Rat) ≠ 0 := rat_mul_ne_zero hkap hJ
  apply rat_eq_of_mul_right hkapJ
  have hLHS : (1 / (kappa * (J : Rat))) *
      (2 * p * p * (1 - p) * (1 - p) * S1 + 2 * p * p * (1 - p) * (1 - p) * (1 - 2 * p) * S2) *
      (kappa * (J : Rat)) =
      2 * p * p * (1 - p) * (1 - p) * S1 + 2 * p * p * (1 - p) * (1 - p) * (1 - 2 * p) * S2 := by
    have hre : ∀ a b c : Rat, (1 / c) * a * c = a * ((1 / c) * c) := fun a b c => by grind
    rw [hre _ 0 (kappa * (J : Rat)), rat_div_mul_cancel hkapJ]
    grind
  rw [hLHS]
  -- Simplify RHS * (kappa * J)
  have hR1 : (GammaDi / kappa) * (p * (1 - p) / (J : Rat)) * (kappa * (J : Rat)) =
      GammaDi * (p * (1 - p)) := by
    have hre : (GammaDi / kappa) * (p * (1 - p) / (J : Rat)) * (kappa * (J : Rat)) =
        ((GammaDi / kappa) * kappa) * ((p * (1 - p) / (J : Rat)) * (J : Rat)) := by
      clear hsum hLHS hEu hJJ1 hpp1 hkap hkapJ hJ hJ1 hp hp1; grind
    rw [hre, rat_div_mul_cancel hkap, rat_div_mul_cancel hJ]
  have hR2 : ((2 * (1 - 2 * p) / (p * (1 - p))) * sig_i) *
      (p * (1 - p) / (J : Rat)) * (kappa * (J : Rat)) =
      2 * (1 - 2 * p) * p * p * (1 - p) * (1 - p) * S2 := by
    have hkap_eq : kappa = ((J : Rat) * ((J : Rat) - 1)) * (p * p * (1 - p) * (1 - p)) := by
      dsimp only [kappa]; clear hsum hLHS hR1 hEu hJJ1 hpp1 hkap hkapJ hJ hJ1 hp hp1; grind
    have hre : ((2 * (1 - 2 * p) / (p * (1 - p))) * sig_i) *
        (p * (1 - p) / (J : Rat)) * (kappa * (J : Rat)) =
        ((2 * (1 - 2 * p) / (p * (1 - p))) * (p * (1 - p))) *
        ((sig_i * ((J : Rat) * ((J : Rat) - 1))) *
         (((1 / (J : Rat)) * (J : Rat)) * (p * p * (1 - p) * (1 - p)))) := by
      rw [hkap_eq]
      clear hkap_eq hsum hLHS hR1 hEu hJJ1 hpp1 hkap hkapJ hJ hJ1 hp hp1
      grind
    have hsig : sig_i * ((J : Rat) * ((J : Rat) - 1)) = S2 := rat_div_mul_cancel hJJ1
    rw [hre, rat_div_mul_cancel hpp1, hsig, rat_div_mul_cancel hJ]
    clear hre hsig hkap_eq hsum hLHS hR1 hEu hJJ1 hpp1 hkap hkapJ hJ hJ1 hp hp1
    grind
  have hRsplit : (-gammaDi * (p * (1 - p) / (J : Rat))) * (kappa * (J : Rat)) =
      -((GammaDi / kappa) * (p * (1 - p) / (J : Rat)) * (kappa * (J : Rat))) +
      ((2 * (1 - 2 * p) / (p * (1 - p))) * sig_i) *
      (p * (1 - p) / (J : Rat)) * (kappa * (J : Rat)) := by
    dsimp only [gammaDi]
    clear hsum hLHS hR1 hR2 hEu hJJ1 hpp1 hkap hkapJ hJ hJ1 hp hp1
    grind
  rw [hRsplit, hR1, hR2]
  dsimp only [GammaDi]
  change 2 * p * p * (1 - p) * (1 - p) * S1 + 2 * p * p * (1 - p) * (1 - p) * (1 - 2 * p) * S2 =
    -(-2 * p * (1 - p) * S1 * (p * (1 - p))) + 2 * (1 - 2 * p) * p * p * (1 - p) * (1 - p) * S2
  clear hRsplit hR1 hR2 hsum hLHS hEu hJJ1 hpp1 hkap hkapJ hJ hJ1 hp hp1
  grind

/-- Remark 5, lines 679–686: Exact Pythagorean variance reduction under balanced `J`:
    averaging `Var_D(psi_i) = V_naive_i + 2 gamma_D Cov_D(c_i^*/kappa, Dbar_i - p) + gamma_D^2 Var_D(Dbar_i - p)`
    with `Cov_D(c_i^*/kappa, Dbar_i - p) = -gamma_{D,i} * (p(1 - p)/J)` yields
    `Omega_sigma = Omega_naive - gamma_D^2 * (p(1 - p)/J) ≤ Omega_naive`. -/
theorem prop4_rem5_pythagorean_conservatism (M : Nat) (J p : Rat)
    (V_naive gammaD_i : Nat → Rat) (V_between : Rat)
    (hM : (M : Rat) ≠ 0) (hJ : 0 < J) (hp : 0 ≤ p) (hp1 : 0 ≤ 1 - p) :
    let gammaD := sumN M gammaD_i / (M : Rat)
    let varD := p * (1 - p) / J
    let V_psi_i := fun i => V_naive i + 2 * gammaD * (-gammaD_i i * varD) + gammaD * gammaD * varD
    let Omega_sigma := sumN M V_psi_i / (M : Rat) + V_between
    let Omega_naive := sumN M V_naive / (M : Rat) + V_between
    Omega_sigma = Omega_naive - gammaD * gammaD * varD ∧
    Omega_sigma ≤ Omega_naive := by
  intro gammaD varD V_psi_i Omega_sigma Omega_naive
  have hEq : Omega_sigma = Omega_naive - gammaD * gammaD * varD := by
    dsimp only [Omega_sigma, Omega_naive, V_psi_i]
    rw [sumN_add, sumN_add, sumN_const]
    have hmid : sumN M (fun i => 2 * gammaD * (-gammaD_i i * varD)) =
        -(2 * gammaD * varD) * sumN M gammaD_i := by
      rw [← sumN_mul_left]
      apply sumN_congr; intro i _
      grind
    rw [hmid]
    have hS : sumN M gammaD_i = (M : Rat) * gammaD := by
      dsimp only [gammaD]
      rw [c4_mul_div_cancel_left hM]
    rw [hS]
    have hdivM : (sumN M V_naive + -(2 * gammaD * varD) * ((M : Rat) * gammaD) +
        (M : Rat) * (gammaD * gammaD * varD)) / (M : Rat) =
        sumN M V_naive / (M : Rat) - gammaD * gammaD * varD := by
      apply rat_eq_of_mul_right hM
      rw [rat_div_mul_cancel hM]
      have h1 : (sumN M V_naive / (M : Rat) - gammaD * gammaD * varD) * (M : Rat) =
          (sumN M V_naive / (M : Rat)) * (M : Rat) - gammaD * gammaD * varD * (M : Rat) := by
        clear hmid hS hM hJ hp hp1; grind
      rw [h1, rat_div_mul_cancel hM]
      clear h1 hmid hS hM hJ hp hp1; grind
    rw [hdivM]
    clear hdivM hmid hS hM hJ hp hp1
    grind
  refine ⟨hEq, ?_⟩
  have hvarD : 0 ≤ varD := rat_div_nonneg (Rat.mul_nonneg hp hp1) (by grind)
  have hsq : 0 ≤ gammaD * gammaD * varD := Rat.mul_nonneg (rat_sq_nonneg gammaD) hvarD
  rw [hEq]
  grind

end TheoryLean
