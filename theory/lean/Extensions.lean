/-
  Extensions.lean
  Pure Lean 4 core formalization of the extension propositions from theory/results.tex (v1.2):
    - Proposition 6(a)–(b): Forced-choice K >= 2 naive bias polynomials (binary & continuous)
      and cross-task K^2 cancellation + deterministic non-negativity of V_FC_sharp(q)
    - Proposition 7(b): Round-varying treatment effects orthogonal decomposition
    - Proposition 8 & Remark 7: Respondent fixed effects boundary dropout p^J + (1-p)^J,
      J=2 deterministic collapse, exact Binomial moments E[A_i], E[A_i^2], phi_FE(J,p),
      Var(A_i)/E[A_i]^2 >= 0, and Remark 7 exact J=3,4 within-respondent s_tau^2 polynomials
    - Proposition 9: Exact unordered J_i x J_i CR2 matrix inverse-square-root equivalence
      and scalar quadratic-form reduction
    - Proposition 10(a)–(b): Survey-weighted linear Hajek unbiasedness, scale invariance,
      naive w_i^2 reweighting bias, and weighted variance conservativeness
    - Proposition 11(a)–(c): Lag-1 carryover breakdown (additive invariance, zero-initialized
      round/adjacent/pair-average Eqs. carry_het_zero & carry_hom, stationary limit Eq.
      carry_het_exact, and non-adjacent |j-k| >= 2 unbiasedness)
  Zero Mathlib, zero sorry, zero custom axioms.
-/
import TheoryLean.Foundations
import TheoryLean.CoreC1C3

namespace TheoryLean

private theorem ext_div_mul_assoc {a b c : Rat} (hb : b ≠ 0) :
    (a / b) * (b * c) = a * c := by
  have h1 : (a / b) * (b * c) = ((a / b) * b) * c := by grind
  rw [h1, rat_div_mul_cancel hb]

private theorem ext_mul_div_cancel_left {a b : Rat} (ha : a ≠ 0) :
    a * (b / a) = b := by
  have h1 : a * (b / a) = (b / a) * a := by grind
  rw [h1, rat_div_mul_cancel ha]

/-! ### 1. Proposition 6: Forced-Choice `K`-Profile Tasks (`K ≥ 2`) -/

/-- Proposition 6(a), Eq. (fc_naive_bias_bin): Under genuine binary forced choice (`Y_a Y_b = 0`)
    with symmetric linear conditional mean `E[Y_a | D_a, D_b] = 1/K + τ(D_a - p) - (τ/(K-1))(D_b - p)`,
    the within-task score pair expectation equals `-p^2(1 - p)^2 τ^2` for every `K ≥ 2`,
    yielding `K N T * C_naive = -(K - 1) τ^2` and naive `σ̂_τ^2` bias `-(K - 1)/(K T - 1) τ^2`. -/
theorem prop6a_fc_binary_naive_bias (K N T p tau : Rat)
    (hK : K ≠ 0) (hK1 : K - 1 ≠ 0) (hN : N ≠ 0) (hT : T ≠ 0)
    (hKT1 : K * T - 1 ≠ 0) (hp : p ≠ 0) (hp1 : 1 - p ≠ 0) :
    let pairExp := bernExp2 p (fun da db =>
      let Da := b2r da
      let Db := b2r db
      let ma := 1 / K + tau * (Da - p)
      let mb := 1 / K + tau * (Db - p)
      let EYa := ma - (tau / (K - 1)) * (Db - p)
      let EYb := mb - (tau / (K - 1)) * (Da - p)
      (Da - p) * (Db - p) * (-mb * EYa - ma * EYb + ma * mb))
    let SDD := K * N * T * p * (1 - p)
    let C_naive := (N * T * K * (K - 1) * pairExp) / (SDD * SDD)
    pairExp = -(p * p * (1 - p) * (1 - p) * tau * tau) ∧
    (K * N * T) * C_naive = -(K - 1) * (tau * tau) ∧
    ((K * N * T) / (K * T - 1)) * (K * N * T * C_naive / (K * N * T)) =
      -((K - 1) / (K * T - 1)) * (tau * tau) := by
  intro pairExp SDD C_naive
  have hpair : pairExp = -(p * p * (1 - p) * (1 - p) * tau * tau) := by
    dsimp only [pairExp]
    unfold bernExp2 bernExp b2r
    simp only [↓reduceIte, Bool.false_eq_true]
    -- Clear the constant denominator K * (K - 1) (multiplied twice for 1/K * 1/K)
    have hKK : K * K * (K - 1) ≠ 0 := rat_mul_ne_zero (rat_mul_ne_zero hK hK) hK1
    apply rat_eq_of_mul_right hKK
    have hKinv : (1 / K) * K = 1 := rat_div_mul_cancel hK
    have hK1inv : (tau / (K - 1)) * (K - 1) = tau := rat_div_mul_cancel hK1
    -- Express both sides purely in terms of x = 1/K and y = tau/(K-1) first, then clear
    have hpoly : ∀ x y : Rat,
        (p * (p * ((1 - p) * (1 - p) *
            (-(x + tau * (1 - p)) * (x + tau * (1 - p) - y * (1 - p)) -
              (x + tau * (1 - p)) * (x + tau * (1 - p) - y * (1 - p)) +
              (x + tau * (1 - p)) * (x + tau * (1 - p)))) +
          (1 - p) * ((1 - p) * (0 - p) *
            (-(x + tau * (0 - p)) * (x + tau * (1 - p) - y * (0 - p)) -
              (x + tau * (1 - p)) * (x + tau * (0 - p) - y * (1 - p)) +
              (x + tau * (1 - p)) * (x + tau * (0 - p))))) +
        (1 - p) * (p * ((0 - p) * (1 - p) *
            (-(x + tau * (1 - p)) * (x + tau * (0 - p) - y * (1 - p)) -
              (x + tau * (0 - p)) * (x + tau * (1 - p) - y * (0 - p)) +
              (x + tau * (0 - p)) * (x + tau * (1 - p)))) +
          (1 - p) * ((0 - p) * (0 - p) *
            (-(x + tau * (0 - p)) * (x + tau * (0 - p) - y * (0 - p)) -
              (x + tau * (0 - p)) * (x + tau * (0 - p) - y * (0 - p)) +
              (x + tau * (0 - p)) * (x + tau * (0 - p)))))) =
        -(p * p * (1 - p) * (1 - p) * tau * tau) := by
      intro x y
      clear hKK hKinv hK1inv hK hK1 hN hT hKT1 hp hp1
      grind
    rw [hpoly (1 / K) (tau / (K - 1))]
  have hSDD : SDD ≠ 0 :=
    rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero hK hN) hT) hp) hp1
  have hSDD2 : SDD * SDD ≠ 0 := rat_mul_ne_zero hSDD hSDD
  have hKNT : K * N * T ≠ 0 := rat_mul_ne_zero (rat_mul_ne_zero hK hN) hT
  have hC : (K * N * T) * C_naive = -(K - 1) * (tau * tau) := by
    dsimp only [C_naive]
    rw [hpair]
    apply rat_eq_of_mul_right hSDD2
    have hlhs : (K * N * T) * ((N * T * K * (K - 1) * -(p * p * (1 - p) * (1 - p) * tau * tau)) /
        (SDD * SDD)) * (SDD * SDD) =
        (K * N * T) * (N * T * K * (K - 1) * -(p * p * (1 - p) * (1 - p) * tau * tau)) := by
      have hre : ∀ a b c : Rat, a * (b / c) * c = a * ((b / c) * c) := fun a b c => by grind
      rw [hre, rat_div_mul_cancel hSDD2]
    rw [hlhs]
    dsimp only [SDD]
    clear hlhs hpair hSDD hSDD2 hKNT hK hK1 hN hT hKT1 hp hp1
    grind
  refine ⟨hpair, hC, ?_⟩
  rw [hC]
  apply rat_eq_of_mul_right hKNT
  have h1 : (K * N * T / (K * T - 1)) * (-(K - 1) * (tau * tau) / (K * N * T)) * (K * N * T) =
      (K * N * T / (K * T - 1)) * (-(K - 1) * (tau * tau)) := by
    have hre : ∀ a b c : Rat, a * (b / c) * c = a * ((b / c) * c) := fun a b c => by grind
    rw [hre, rat_div_mul_cancel hKNT]
  rw [h1]
  apply rat_eq_of_mul_right hKT1
  have h2 : (K * N * T / (K * T - 1)) * (-(K - 1) * (tau * tau)) * (K * T - 1) =
      (K * N * T) * (-(K - 1) * (tau * tau)) := by
    have hre : ∀ a b c : Rat, (a / c) * b * c = ((a / c) * c) * b := fun a b c => by grind
    rw [hre, rat_div_mul_cancel hKT1]
  have h3 : -((K - 1) / (K * T - 1)) * (tau * tau) * (K * N * T) * (K * T - 1) =
      -(K - 1) * (tau * tau) * (K * N * T) := by
    have hre : -((K - 1) / (K * T - 1)) * (tau * tau) * (K * N * T) * (K * T - 1) =
        -(((K - 1) / (K * T - 1)) * (K * T - 1)) * (tau * tau) * (K * N * T) := by
      clear h1 h2 hC hpair hSDD hSDD2 hKNT hK hK1 hN hT hKT1 hp hp1; grind
    rw [hre, rat_div_mul_cancel hKT1]
  rw [h2, h3]
  clear h1 h2 h3 hC hpair hSDD hSDD2 hKNT hK hK1 hN hT hKT1 hp hp1
  grind

/-- Proposition 6(a), Eq. (fc_naive_bias_cont): Under continuous homoskedastic zero-sum allocation
    with constant AMCE `τ`, the within-task score pair expectation equals `+p^2(1-p)^2 τ^2 / (K-1)^2`,
    yielding `K N T * C_naive = +τ^2 / (K - 1)` (opposite sign to binary forced choice!). -/
theorem prop6a_fc_continuous_naive_bias (K N T p tau : Rat)
    (hK : K ≠ 0) (hK1 : K - 1 ≠ 0) (hN : N ≠ 0) (hT : T ≠ 0)
    (hp : p ≠ 0) (hp1 : 1 - p ≠ 0) :
    let pairExp := bernExp2 p (fun da db =>
      let Da := b2r da
      let Db := b2r db
      ((Da - p) * (-(tau / (K - 1)) * (Db - p))) *
      ((Db - p) * (-(tau / (K - 1)) * (Da - p))))
    let SDD := K * N * T * p * (1 - p)
    let C_naive := (N * T * K * (K - 1) * pairExp) / (SDD * SDD)
    pairExp = (p * p * (1 - p) * (1 - p) * tau * tau) / ((K - 1) * (K - 1)) ∧
    (K * N * T) * C_naive = (tau * tau) / (K - 1) := by
  intro pairExp SDD C_naive
  have hK1sq : (K - 1) * (K - 1) ≠ 0 := rat_mul_ne_zero hK1 hK1
  have hpair : pairExp = (p * p * (1 - p) * (1 - p) * tau * tau) / ((K - 1) * (K - 1)) := by
    dsimp only [pairExp]
    unfold bernExp2 bernExp b2r
    simp only [↓reduceIte, Bool.false_eq_true]
    have hpoly : ∀ y : Rat,
        (p * (p * ((1 - p) * (-(y * (1 - p))) * ((1 - p) * (-(y * (1 - p))))) +
          (1 - p) * ((1 - p) * (-(y * (0 - p))) * ((0 - p) * (-(y * (1 - p)))))) +
        (1 - p) * (p * ((0 - p) * (-(y * (1 - p))) * ((1 - p) * (-(y * (0 - p))))) +
          (1 - p) * ((0 - p) * (-(y * (0 - p))) * ((0 - p) * (-(y * (0 - p))))))) =
        p * p * (1 - p) * (1 - p) * (y * y) := by
      intro y; clear hK1sq hK hK1 hN hT hp hp1; grind
    have hrew : (p * (p * ((1 - p) * (-(tau / (K - 1)) * (1 - p)) * ((1 - p) * (-(tau / (K - 1)) * (1 - p)))) +
          (1 - p) * ((1 - p) * (-(tau / (K - 1)) * (0 - p)) * ((0 - p) * (-(tau / (K - 1)) * (1 - p))))) +
        (1 - p) * (p * ((0 - p) * (-(tau / (K - 1)) * (1 - p)) * ((1 - p) * (-(tau / (K - 1)) * (0 - p)))) +
          (1 - p) * ((0 - p) * (-(tau / (K - 1)) * (0 - p)) * ((0 - p) * (-(tau / (K - 1)) * (0 - p)))))) =
        p * p * (1 - p) * (1 - p) * ((tau / (K - 1)) * (tau / (K - 1))) := by
      have h := hpoly (tau / (K - 1))
      have hneg : ∀ a b : Rat, -(a * b) = (-a) * b := fun a b => by grind
      simp only [hneg] at h
      exact h
    rw [hrew]
    apply rat_eq_of_mul_right hK1sq
    rw [rat_div_mul_cancel hK1sq]
    have hsq : ((tau / (K - 1)) * (tau / (K - 1))) * ((K - 1) * (K - 1)) = tau * tau := by
      have hre : ((tau / (K - 1)) * (tau / (K - 1))) * ((K - 1) * (K - 1)) =
          ((tau / (K - 1)) * (K - 1)) * ((tau / (K - 1)) * (K - 1)) := by
        clear hrew hpoly hK1sq hK hK1 hN hT hp hp1; grind
      rw [hre, rat_div_mul_cancel hK1]
    have hre2 : p * p * (1 - p) * (1 - p) * ((tau / (K - 1)) * (tau / (K - 1))) * ((K - 1) * (K - 1)) =
        p * p * (1 - p) * (1 - p) * (((tau / (K - 1)) * (tau / (K - 1))) * ((K - 1) * (K - 1))) := by
      clear hsq hrew hpoly hK1sq hK hK1 hN hT hp hp1; grind
    rw [hre2, hsq]
    clear hre2 hsq hrew hpoly hK1sq hK hK1 hN hT hp hp1; grind
  refine ⟨hpair, ?_⟩
  have hSDD : SDD ≠ 0 :=
    rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero hK hN) hT) hp) hp1
  have hSDD2 : SDD * SDD ≠ 0 := rat_mul_ne_zero hSDD hSDD
  dsimp only [C_naive]
  rw [hpair]
  apply rat_eq_of_mul_right hSDD2
  apply rat_eq_of_mul_right hK1
  have hL : (K * N * T) *
      ((N * T * K * (K - 1) * (p * p * (1 - p) * (1 - p) * tau * tau / ((K - 1) * (K - 1)))) /
        (SDD * SDD)) * (SDD * SDD) * (K - 1) =
      (K * N * T) * (N * T * K * (p * p * (1 - p) * (1 - p) * tau * tau)) := by
    have h1 : ∀ a b c : Rat, a * (b / c) * c = a * ((b / c) * c) := fun a b c => by grind
    rw [h1, rat_div_mul_cancel hSDD2]
    have h2 : (K * N * T) *
        (N * T * K * (K - 1) * (p * p * (1 - p) * (1 - p) * tau * tau / ((K - 1) * (K - 1)))) * (K - 1) =
        (K * N * T) * (N * T * K) *
        ((p * p * (1 - p) * (1 - p) * tau * tau / ((K - 1) * (K - 1))) * ((K - 1) * (K - 1))) := by
      clear h1 hpair hSDD hSDD2 hK1sq hK hK1 hN hT hp hp1; grind
    rw [h2, rat_div_mul_cancel hK1sq]
    clear h2 h1 hpair hSDD hSDD2 hK1sq hK hK1 hN hT hp hp1; grind
  have hR : (tau * tau / (K - 1)) * (SDD * SDD) * (K - 1) =
      (tau * tau) * (SDD * SDD) := by
    have h1 : (tau * tau / (K - 1)) * (SDD * SDD) * (K - 1) =
        ((tau * tau / (K - 1)) * (K - 1)) * (SDD * SDD) := by
      clear hL hpair hSDD hSDD2 hK1sq hK hK1 hN hT hp hp1; grind
    rw [h1, rat_div_mul_cancel hK1]
  rw [hL, hR]
  dsimp only [SDD]
  clear hL hR hpair hSDD hSDD2 hK1sq hK hK1 hN hT hp hp1
  grind

/-- Proposition 6(b), Eqs. (fc_Ccross_lim)–(fc_Vq):
    (i) Exact `K^2` cancellation in `C_cross` for arbitrary `K ≥ 2` and unequal task counts `T_i`;
    (ii) Deterministic non-negativity without flooring of `V_FC_sharp(q)` and `V_FC(q)` for all
    `q ∈ [0, 1]` and arbitrary unequal `T_i ≥ 1` (`V_FC_sharp(q) ≥ V_task - V_CR0_task ≥ 0`). -/
theorem prop6b_fc_cross_task_K2_cancel_and_nonneg (N : Nat) (T : Nat → Nat)
    (hT1 : ∀ i, i < N → 1 ≤ T i)
    (U : Nat → Nat → Rat) (K nT PT p sig_task q SDD : Rat)
    (hK : K ≠ 0) (hnT_pos : (1 : Rat) < nT) (hp : p ≠ 0) (hp1 : 1 - p ≠ 0)
    (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (hSDD : SDD ≠ 0) :
    -- (i) Exact K^2 cancellation in cross-task expectation
    (PT * (K * K * p * p * (1 - p) * (1 - p) * sig_task)) /
      ((K * nT * p * (1 - p)) * (K * nT * p * (1 - p))) =
      (PT / (nT * nT)) * sig_task ∧
    -- (ii) Deterministic non-negativity of V_FC_sharp(q) without flooring
    let V_CR0_task := sumN N (fun i => sumN (T i) (fun t => U i t * U i t)) / (SDD * SDD)
    let V_task := (nT / (nT - 1)) * V_CR0_task
    let c_cross := fun i => sumN (T i) (fun t => U i t) * sumN (T i) (fun t => U i t) -
                            sumN (T i) (fun t => U i t * U i t)
    let C_cross := sumN N c_cross / (SDD * SDD)
    let C_cross_sharp := sumN N (fun i => if T i ≤ 1 then 0 else c_cross i / ((T i : Rat) - 1)) / (SDD * SDD)
    let V_FC := V_task + (1 - q) * C_cross
    let V_FC_sharp := V_FC - q * max C_cross_sharp 0
    V_task - V_CR0_task ≤ V_FC_sharp ∧ 0 ≤ V_task - V_CR0_task ∧ 0 ≤ V_FC_sharp := by
  have hnT : nT ≠ 0 := by grind
  have hnT1 : 0 < nT - 1 := by grind
  refine ⟨?_, ?_⟩
  · have hden : (K * nT * p * (1 - p)) * (K * nT * p * (1 - p)) ≠ 0 := by
      have h1 : K * nT * p * (1 - p) ≠ 0 :=
        rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero hK hnT) hp) hp1
      exact rat_mul_ne_zero h1 h1
    have hnT2 : nT * nT ≠ 0 := rat_mul_ne_zero hnT hnT
    apply rat_eq_of_mul_right hden
    rw [rat_div_mul_cancel hden]
    have hR : (PT / (nT * nT)) * sig_task * ((K * nT * p * (1 - p)) * (K * nT * p * (1 - p))) =
        ((PT / (nT * nT)) * (nT * nT)) * (sig_task * K * K * p * p * (1 - p) * (1 - p)) := by
      clear hden hnT2 hK hnT hnT_pos hnT1 hp hp1 hq0 hq1 hSDD hT1; grind
    rw [hR, rat_div_mul_cancel hnT2]
    clear hR hden hnT2 hK hnT hnT_pos hnT1 hp hp1 hq0 hq1 hSDD hT1; grind
  · intro V_CR0_task V_task c_cross C_cross C_cross_sharp V_FC V_FC_sharp
    -- Apply Proposition 3(d) deterministic non-negativity to normalized task scores W_{it} = U_{it} / SDD
    let W := fun i t => U i t / SDD
    have hSDD2 : SDD * SDD ≠ 0 := rat_mul_ne_zero hSDD hSDD
    have hV0_eq : V_CR0_task = sumN N (fun i => sumN (T i) (fun t => W i t * W i t)) := by
      dsimp only [V_CR0_task, W]
      rw [← sumN_div]
      apply sumN_congr; intro i _
      rw [← sumN_div]
      apply sumN_congr; intro t _
      apply rat_eq_of_mul_right hSDD2
      rw [rat_div_mul_cancel hSDD2]
      have h1 : (U i t / SDD) * (U i t / SDD) * (SDD * SDD) =
          ((U i t / SDD) * SDD) * ((U i t / SDD) * SDD) := by
        clear hSDD2 hK hnT hnT_pos hnT1 hp hp1 hq0 hq1 hSDD hT1; grind
      rw [h1, rat_div_mul_cancel hSDD]
    have hci_eq : ∀ i, c_cross i / (SDD * SDD) =
        sumN (T i) (fun t => W i t) * sumN (T i) (fun t => W i t) -
        sumN (T i) (fun t => W i t * W i t) := by
      intro i
      dsimp only [c_cross, W]
      rw [sumN_div]
      have hsq : sumN (T i) (fun t => U i t / SDD * (U i t / SDD)) =
          sumN (T i) (fun t => U i t * U i t) / (SDD * SDD) := by
        rw [← sumN_div]
        apply sumN_congr; intro t _
        apply rat_eq_of_mul_right hSDD2
        rw [rat_div_mul_cancel hSDD2]
        have h1 : (U i t / SDD) * (U i t / SDD) * (SDD * SDD) =
            ((U i t / SDD) * SDD) * ((U i t / SDD) * SDD) := by
          clear hSDD2 hK hnT hnT_pos hnT1 hp hp1 hq0 hq1 hSDD hT1; grind
        rw [h1, rat_div_mul_cancel hSDD]
      rw [hsq]
      apply rat_eq_of_mul_right hSDD2
      rw [rat_div_mul_cancel hSDD2]
      let S := sumN (T i) (fun t => U i t)
      let Q := sumN (T i) (fun t => U i t * U i t)
      have h1 : ((S / SDD) * (S / SDD) - Q / (SDD * SDD)) * (SDD * SDD) =
          ((S / SDD) * SDD) * ((S / SDD) * SDD) - (Q / (SDD * SDD)) * (SDD * SDD) := by
        clear hsq hSDD2 hK hnT hnT_pos hnT1 hp hp1 hq0 hq1 hSDD hT1; grind
      change S * S - Q = ((S / SDD) * (S / SDD) - Q / (SDD * SDD)) * (SDD * SDD)
      rw [h1, rat_div_mul_cancel hSDD, rat_div_mul_cancel hSDD2]
    have hC_eq : C_cross = sumN N (fun i =>
        sumN (T i) (fun t => W i t) * sumN (T i) (fun t => W i t) -
        sumN (T i) (fun t => W i t * W i t)) := by
      dsimp only [C_cross]
      rw [← sumN_div]
      exact sumN_congr (fun i _ => hci_eq i)
    have hCs_eq : C_cross_sharp = sumN N (fun i =>
        if T i ≤ 1 then 0 else
          (sumN (T i) (fun t => W i t) * sumN (T i) (fun t => W i t) -
           sumN (T i) (fun t => W i t * W i t)) / ((T i : Rat) - 1)) := by
      dsimp only [C_cross_sharp]
      rw [← sumN_div]
      apply sumN_congr; intro i _
      by_cases hTi_le : T i ≤ 1
      · simp only [hTi_le, ↓reduceIte]; grind
      · simp only [hTi_le, ↓reduceIte]
        rw [← hci_eq i]
        have hTi1 : (T i : Rat) - 1 ≠ 0 := by
          have hp1' := rat_natCast_sub_pos (show 1 < T i by omega)
          have : ((1 : Nat) : Rat) = 1 := by decide
          grind
        apply rat_eq_of_mul_right (rat_mul_ne_zero hTi1 hSDD2)
        have h1 : (c_cross i / ((T i : Rat) - 1)) / (SDD * SDD) * (((T i : Rat) - 1) * (SDD * SDD)) =
            ((c_cross i / ((T i : Rat) - 1)) / (SDD * SDD) * (SDD * SDD)) * ((T i : Rat) - 1) := by
          clear hTi1 hci_eq hC_eq hV0_eq hSDD2 hK hnT hnT_pos hnT1 hp hp1 hq0 hq1 hSDD hT1; grind
        have h2 : (c_cross i / (SDD * SDD)) / ((T i : Rat) - 1) * (((T i : Rat) - 1) * (SDD * SDD)) =
            ((c_cross i / (SDD * SDD)) / ((T i : Rat) - 1) * ((T i : Rat) - 1)) * (SDD * SDD) := by
          clear h1 hTi1 hci_eq hC_eq hV0_eq hSDD2 hK hnT hnT_pos hnT1 hp hp1 hq0 hq1 hSDD hT1; grind
        rw [h1, rat_div_mul_cancel hSDD2, rat_div_mul_cancel hTi1,
            h2, rat_div_mul_cancel hTi1, rat_div_mul_cancel hSDD2]
    have hV0_nonneg : 0 ≤ V_CR0_task := by
      rw [hV0_eq]
      exact sumN_nonneg (fun i _ => sumN_nonneg (fun t _ => rat_sq_nonneg _))
    have hVtask_ge : V_CR0_task ≤ V_task := by
      dsimp only [V_task]
      have hge1 : 1 ≤ nT / (nT - 1) := by
        rw [rat_le_div_iff hnT1]
        grind
      have hmul := Rat.mul_le_mul_of_nonneg_right hge1 hV0_nonneg
      grind
    let h : Nat → Nat → Rat := fun _ _ => 1 / nT
    have hnT_pos0 : (0 : Rat) < nT := by grind
    have hh0 : ∀ i t, i < N → t < T i → 0 ≤ h i t := by
      intro i t _ _
      dsimp only [h]
      exact Rat.le_of_lt (rat_div_pos (by decide) hnT_pos0)
    have hh1 : ∀ i t, i < N → t < T i → h i t < 1 := by
      intro i t _ _
      dsimp only [h]
      have h1 : (1 : Rat) - 1 / nT = (nT - 1) / nT := by
        apply rat_eq_of_mul_right hnT
        have hmul : (1 - 1 / nT) * nT = nT - (1 / nT) * nT := by
          clear hVtask_ge hV0_nonneg hCs_eq hC_eq hci_eq hV0_eq hSDD2 hK hnT hnT_pos hnT1 hnT_pos0 hp hp1 hq0 hq1 hSDD hT1; grind
        rw [hmul, rat_div_mul_cancel hnT, rat_div_mul_cancel hnT]
      have hpos : 0 < (nT - 1) / nT := rat_div_pos hnT1 hnT_pos0
      grind
    have hVtask_eq : V_task = V_HC2 N T W h := by
      dsimp only [V_task, V_HC2, h]
      rw [hV0_eq, ← sumN_mul_left]
      apply sumN_congr; intro i _
      rw [← sumN_mul_left]
      apply sumN_congr; intro t _
      have h1sub : (1 : Rat) - 1 / nT = (nT - 1) / nT := by
        apply rat_eq_of_mul_right hnT
        have hmul : (1 - 1 / nT) * nT = nT - (1 / nT) * nT := by
          clear hh0 hh1 hVtask_ge hV0_nonneg hCs_eq hC_eq hci_eq hV0_eq hSDD2 hK hnT hnT_pos hnT1 hnT_pos0 hp hp1 hq0 hq1 hSDD hT1; grind
        rw [hmul, rat_div_mul_cancel hnT, rat_div_mul_cancel hnT]
      have h1sub_ne : (1 : Rat) - 1 / nT ≠ 0 := by
        rw [h1sub]
        have hpos : 0 < (nT - 1) / nT := rat_div_pos hnT1 hnT_pos0
        grind
      have hnT1_ne : nT - 1 ≠ 0 := by grind
      apply rat_eq_of_mul_right (rat_mul_ne_zero h1sub_ne hnT1_ne)
      have hL : (nT / (nT - 1)) * (W i t * W i t) * ((1 - 1 / nT) * (nT - 1)) =
          ((nT / (nT - 1)) * (nT - 1)) * ((1 - 1 / nT) * (W i t * W i t)) := by
        clear h1sub h1sub_ne hnT1_ne hh0 hh1 hVtask_ge hV0_nonneg hCs_eq hC_eq hci_eq hV0_eq hSDD2 hK hnT hnT_pos hnT1 hnT_pos0 hp hp1 hq0 hq1 hSDD hT1; grind
      have hR : (W i t * W i t / (1 - 1 / nT)) * ((1 - 1 / nT) * (nT - 1)) =
          ((W i t * W i t / (1 - 1 / nT)) * (1 - 1 / nT)) * (nT - 1) := by
        clear hL h1sub h1sub_ne hnT1_ne hh0 hh1 hVtask_ge hV0_nonneg hCs_eq hC_eq hci_eq hV0_eq hSDD2 hK hnT hnT_pos hnT1 hnT_pos0 hp hp1 hq0 hq1 hSDD hT1; grind
      rw [hL, rat_div_mul_cancel hnT1_ne, hR, rat_div_mul_cancel h1sub_ne, h1sub]
      have hL2 : nT * ((nT - 1) / nT * (W i t * W i t)) =
          (((nT - 1) / nT) * nT) * (W i t * W i t) := by
        clear hL hR h1sub h1sub_ne hnT1_ne hh0 hh1 hVtask_ge hV0_nonneg hCs_eq hC_eq hci_eq hV0_eq hSDD2 hK hnT hnT_pos hnT1 hnT_pos0 hp hp1 hq0 hq1 hSDD hT1; grind
      rw [hL2, rat_div_mul_cancel hnT]
      clear hL2 hL hR h1sub h1sub_ne hnT1_ne hh0 hh1 hVtask_ge hV0_nonneg hCs_eq hC_eq hci_eq hV0_eq hSDD2 hK hnT hnT_pos hnT1 hnT_pos0 hp hp1 hq0 hq1 hSDD hT1; grind
    have hCresp_eq : ∀ i,
        sumN (T i) (fun t => W i t) * sumN (T i) (fun t => W i t) -
        sumN (T i) (fun t => W i t * W i t) = C_resp (T i) (W i) := by
      intro i
      unfold C_resp
      have hsq := sumN_sq_eq_diag_add_offDiag (T i) (W i)
      grind
    have hCgap_eq : C_cross = C_gap N T W := by
      rw [hC_eq]
      unfold C_gap
      exact sumN_congr (fun i _ => hCresp_eq i)
    have hCsharp_eq : C_cross_sharp = C_sharp N T W := by
      rw [hCs_eq]
      unfold C_sharp
      apply sumN_congr; intro i _
      by_cases hTi_le : T i ≤ 1
      · have hnot2 : ¬ 2 ≤ T i := by omega
        simp only [hTi_le, hnot2, ↓reduceIte]
      · have hge2 : 2 ≤ T i := by omega
        simp only [hTi_le, hge2, ↓reduceIte]
        rw [hCresp_eq i]
    have hsharp := prop3d_V_sharp_nonneg N T hT1 W h hh0 hh1 hq0 hq1
    have hVFC_eq : V_FC_sharp = V_sharp_q N T W h q := by
      dsimp only [V_FC_sharp, V_FC, V_sharp_q]
      rw [hVtask_eq, hCgap_eq, hCsharp_eq]
    have hnonneg_base : 0 ≤ V_task - V_CR0_task := by grind
    rw [hVFC_eq, hVtask_eq, hV0_eq]
    exact ⟨hsharp.1, by rw [← hVtask_eq, ← hV0_eq]; exact hnonneg_base, hsharp.2⟩

/-! ### 2. Proposition 7(b): Round-Varying Treatment Effects Orthogonal Decomposition -/

/-- Proposition 7(b), Eq. (round_tau_bias): Under `τ_{ij} = τbar_i + δ_j + η_{ij}` with
    `∑_j δ_j = 0`, `∑_j η_{ij} = 0`, `∑_i η_{ij} = 0`, exact finite-population decomposition
    `σ_τ^2 = V_taubar - (1/(J(J-1))) ∑_j δ_j^2 - (1/(MJ(J-1))) ∑_{i,j} η_{ij}^2`. -/
theorem prop7b_round_varying_sigma_tau (M J : Nat)
    (tbar : Nat → Rat) (delta : Nat → Rat) (eta : Nat → Nat → Rat)
    (hM : (M : Rat) ≠ 0) (hJ : (J : Rat) ≠ 0) (hJ1 : (J : Rat) - 1 ≠ 0)
    (hdelta0 : sumN J delta = 0)
    (heta_j0 : ∀ i, i < M → sumN J (fun j => eta i j) = 0)
    (heta_i0 : ∀ j, j < J → sumN M (fun i => eta i j) = 0) :
    let tau := fun i j => tbar i + delta j + eta i j
    let sig_tau := sumN M (fun i => offDiagSum J (fun j k => tau i j * tau i k)) /
      ((M : Rat) * (J : Rat) * ((J : Rat) - 1))
    let V_tbar := sumN M (fun i => tbar i * tbar i) / (M : Rat)
    sig_tau =
      V_tbar
      - sumN J (fun j => delta j * delta j) / ((J : Rat) * ((J : Rat) - 1))
      - sumN M (fun i => sumN J (fun j => eta i j * eta i j)) /
          ((M : Rat) * (J : Rat) * ((J : Rat) - 1)) := by
  intro tau sig_tau V_tbar
  -- For each respondent i, ∑_j tau_{ij} = J * tbar_i
  have hsum_i : ∀ i, i < M → sumN J (fun j => tau i j) = (J : Rat) * tbar i := by
    intro i hi
    dsimp only [tau]
    rw [sumN_add, sumN_add, sumN_const, hdelta0, heta_j0 i hi]
    grind
  -- Sum of squares across (i, j): cross terms vanish by orthogonality
  have hsq_sum : sumN M (fun i => sumN J (fun j => tau i j * tau i j)) =
      (J : Rat) * sumN M (fun i => tbar i * tbar i) +
      (M : Rat) * sumN J (fun j => delta j * delta j) +
      sumN M (fun i => sumN J (fun j => eta i j * eta i j)) := by
    have hexp : ∀ i, i < M → sumN J (fun j => tau i j * tau i j) =
        (J : Rat) * (tbar i * tbar i) +
        sumN J (fun j => delta j * delta j) +
        sumN J (fun j => eta i j * eta i j) +
        2 * sumN J (fun j => delta j * eta i j) := by
      intro i hi
      have hpt : ∀ j, j < J → tau i j * tau i j =
          (tbar i * tbar i + delta j * delta j + eta i j * eta i j) +
          (2 * tbar i * delta j + 2 * tbar i * eta i j + 2 * (delta j * eta i j)) := by
        intro j _; dsimp only [tau]; grind
      rw [sumN_congr hpt, sumN_add, sumN_add, sumN_add, sumN_add, sumN_add,
          sumN_const, sumN_mul_left, sumN_mul_left, sumN_mul_left,
          hdelta0, heta_j0 i hi]
      grind
    rw [sumN_congr hexp, sumN_add, sumN_add, sumN_add, sumN_mul_left, sumN_const, sumN_mul_left]
    have hcross : sumN M (fun i => sumN J (fun j => delta j * eta i j)) = 0 := by
      rw [sumN_swap]
      have hz : ∀ j, j < J → sumN M (fun i => delta j * eta i j) = 0 := by
        intro j hj
        rw [sumN_mul_left, heta_i0 j hj]
        grind
      rw [sumN_congr hz, sumN_zero]
    rw [hcross]
    grind
  have hoff_sum : sumN M (fun i => offDiagSum J (fun j k => tau i j * tau i k)) =
      ((J : Rat) * ((J : Rat) - 1)) * sumN M (fun i => tbar i * tbar i) -
      (M : Rat) * sumN J (fun j => delta j * delta j) -
      sumN M (fun i => sumN J (fun j => eta i j * eta i j)) := by
    have hpt : ∀ i, i < M → offDiagSum J (fun j k => tau i j * tau i k) =
        ((J : Rat) * (J : Rat)) * (tbar i * tbar i) -
        sumN J (fun j => tau i j * tau i j) := by
      intro i hi
      have hsq := sumN_sq_eq_diag_add_offDiag J (fun j => tau i j)
      rw [hsum_i i hi] at hsq
      grind
    rw [sumN_congr hpt, sumN_sub, sumN_mul_left, hsq_sum]
    grind
  dsimp only [sig_tau, V_tbar]
  rw [hoff_sum]
  have hJJ1 : (J : Rat) * ((J : Rat) - 1) ≠ 0 := rat_mul_ne_zero hJ hJ1
  have hMJJ1 : (M : Rat) * (J : Rat) * ((J : Rat) - 1) ≠ 0 := rat_mul_ne_zero (rat_mul_ne_zero hM hJ) hJ1
  apply rat_eq_of_mul_right hMJJ1
  rw [rat_div_mul_cancel hMJJ1]
  have hR1 : (sumN M (fun i => tbar i * tbar i) / (M : Rat)) *
      ((M : Rat) * (J : Rat) * ((J : Rat) - 1)) =
      sumN M (fun i => tbar i * tbar i) * ((J : Rat) * ((J : Rat) - 1)) := by
    have hre : (M : Rat) * (J : Rat) * ((J : Rat) - 1) = (M : Rat) * ((J : Rat) * ((J : Rat) - 1)) := by
      clear hoff_sum hsq_sum hsum_i hJJ1 hMJJ1 hM hJ hJ1 hdelta0 heta_j0 heta_i0; grind
    rw [hre, ext_div_mul_assoc hM]
  have hR2 : (sumN J (fun j => delta j * delta j) / ((J : Rat) * ((J : Rat) - 1))) *
      ((M : Rat) * (J : Rat) * ((J : Rat) - 1)) =
      sumN J (fun j => delta j * delta j) * (M : Rat) := by
    have hre : (M : Rat) * (J : Rat) * ((J : Rat) - 1) = ((J : Rat) * ((J : Rat) - 1)) * (M : Rat) := by
      clear hR1 hoff_sum hsq_sum hsum_i hJJ1 hMJJ1 hM hJ hJ1 hdelta0 heta_j0 heta_i0; grind
    rw [hre, ext_div_mul_assoc hJJ1]
  have hRsplit : ∀ a b c d : Rat, (a - b - c) * d = a * d - b * d - c * d := fun a b c d => by grind
  rw [hRsplit, hR1, hR2, rat_div_mul_cancel hMJJ1]
  clear hR1 hR2 hRsplit hoff_sum hsq_sum hsum_i hJJ1 hMJJ1 hM hJ hJ1 hdelta0 heta_j0 heta_i0
  grind

/-! ### 3. Proposition 8 & Remark 7: Respondent Fixed Effects under Small `J` and Unbalanced `p` -/

/-- Exact natural-number power on `Rat`. -/
def ratPow (x : Rat) : Nat → Rat
  | 0 => 1
  | n + 1 => x * ratPow x n

/-- All-treated indicator `1{xs = [true, ..., true]}`. -/
def allTrue : List Bool → Rat
  | [] => 1
  | b :: xs => if b then allTrue xs else 0

/-- All-control indicator `1{xs = [false, ..., false]}`. -/
def allFalse : List Bool → Rat
  | [] => 1
  | b :: xs => if b then 0 else allFalse xs

/-- Proposition 8(a), Eq. (fe_dropout): Exact boundary dropout probability
    `Pr(K_i ∈ {0, J}) = p^J + (1 - p)^J` for every `J ≥ 1`, plus exact numerical evaluations
    `π_0(2, 1/2) = 1/2`, `π_0(2, 1/5) = 17/25 = 0.68`, `π_0(5, 1/5) = 41/125 = 0.328`. -/
theorem prop8a_boundary_dropout_prob (J : Nat) (p : Rat) :
    bernExpN J p allTrue = ratPow p J ∧
    bernExpN J p allFalse = ratPow (1 - p) J ∧
    bernExpN J p (fun xs => allTrue xs + allFalse xs) = ratPow p J + ratPow (1 - p) J := by
  have hT : ∀ n, bernExpN n p allTrue = ratPow p n := by
    intro n
    induction n with
    | zero => rfl
    | succ k ih =>
      have ht : bernExpN k p (fun xs => allTrue (true :: xs)) = ratPow p k := by
        simp only [allTrue, ↓reduceIte]; exact ih
      have hf : bernExpN k p (fun xs => allTrue (false :: xs)) = 0 := by
        simp only [allTrue, Bool.false_eq_true, ↓reduceIte]
        exact bernExpN_const k p 0
      simp only [bernExpN, ht, hf, ratPow]
      grind
  have hF : ∀ n, bernExpN n p allFalse = ratPow (1 - p) n := by
    intro n
    induction n with
    | zero => rfl
    | succ k ih =>
      have ht : bernExpN k p (fun xs => allFalse (true :: xs)) = 0 := by
        simp only [allFalse, ↓reduceIte]
        exact bernExpN_const k p 0
      have hf : bernExpN k p (fun xs => allFalse (false :: xs)) = ratPow (1 - p) k := by
        simp only [allFalse, Bool.false_eq_true, ↓reduceIte]; exact ih
      simp only [bernExpN, ht, hf, ratPow]
      grind
  refine ⟨hT J, hF J, ?_⟩
  rw [bernExpN_add, hT J, hF J]

theorem prop8a_boundary_dropout_examples :
    ratPow (1 / 2) 2 + ratPow (1 - 1 / 2) 2 = 1 / 2 ∧
    ratPow (1 / 5) 2 + ratPow (1 - 1 / 5) 2 = 17 / 25 ∧
    ratPow (1 / 5) 5 + ratPow (1 - 1 / 5) 5 = 41 / 125 := by
  simp only [ratPow]
  refine ⟨by grind, by grind, by grind⟩

/-- Proposition 8(b): At `J = 2`, for every retained respondent (`d1 ≠ d2`), `u_1^FE = u_2^FE`
    identically for arbitrary outcomes `(y1, y2)` and estimate `tau_hat`, so
    `c_i^FE = (u_1 + u_2)^2 - (u_1^2 + u_2^2) = u_1^2 + u_2^2` (`C_FE = V_HC0^FE` deterministically). -/
theorem prop8b_J2_deterministic_collapse (d1 d2 : Bool) (y1 y2 tau_hat : Rat) :
    let D1 := b2r d1
    let D2 := b2r d2
    let Dbar := (D1 + D2) / 2
    let Ybar := (y1 + y2) / 2
    let u1 := (D1 - Dbar) * ((y1 - Ybar) - tau_hat * (D1 - Dbar))
    let u2 := (D2 - Dbar) * ((y2 - Ybar) - tau_hat * (D2 - Dbar))
    u1 = u2 ∧ (u1 + u2) * (u1 + u2) - (u1 * u1 + u2 * u2) = u1 * u1 + u2 * u2 := by
  cases d1 <;> cases d2 <;> simp only [b2r, ↓reduceIte, Bool.false_eq_true] <;> grind

/-- Proposition 8(c)–(d), Eqs. (fe_adj_limit)–(fe_var): Exact Binomial(`J, p`) moments of
    `A_i = K_i(J - K_i)/J` and `∑ d_{ij}^4 = K_i(J - K_i)(K_i^3 + (J - K_i)^3)/J^4` for all `J ≥ 2`:
      - `E[A_i] = (J - 1) v_p`
      - `E[A_i^2] = ((J - 1) v_p / J) * ((J - 1) + (J^2 - 5J + 6) v_p)`
      - `E[A_i^2 - (J/(J - 1)) ∑ d_{ij}^4] = ((J - 2) v_p / J) * (1 + (J - 3)(J + 2) v_p)`
      - `φ_FE(J, p) = ((J - 2)(1 + (J - 3)(J + 2) v_p)) / (J (J - 1)^2 v_p)`
      - `Var(A_i) / E[A_i]^2 = ((J - 1) - 2(2J - 3) v_p) / (J (J - 1) v_p) ≥ 0`
      - `φ_FE(2, p) = 0`, `φ_FE(4, 1/2) = 5/9 < 1`, and `φ_FE(J, p) > 0` for all `J ≥ 3, p ∈ (0, 1)`. -/
theorem prop8cd_exact_binomial_fe_moments (J : Nat) (p : Rat)
    (hJ2 : 2 ≤ J) :
    let J' := (J : Rat)
    let vp := p * (1 - p)
    let A := fun xs => countTrue xs * (J' - countTrue xs) / J'
    let sumD4 := fun xs =>
      let K := countTrue xs
      K * (J' - K) * (K * K * K + (J' - K) * (J' - K) * (J' - K)) / (J' * J' * J' * J')
    bernExpN J p A = (J' - 1) * vp ∧
    bernExpN J p (fun xs => A xs * A xs) =
      ((J' - 1) * vp / J') * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) ∧
    bernExpN J p (fun xs => A xs * A xs - (J' / (J' - 1)) * sumD4 xs) =
      ((J' - 2) * vp / J') * (1 + (J' - 3) * (J' + 2) * vp) ∧
    bernExpN J p (fun xs => A xs * A xs) - ((J' - 1) * vp) * ((J' - 1) * vp) =
      ((J' - 1) * vp / J') * ((J' - 1) - 2 * (2 * J' - 3) * vp) := by
  intro J' vp A sumD4
  have hJ_pos : (0 : Rat) < J' := rat_natCast_pos (by omega)
  have hJ_ne : J' ≠ 0 := by grind
  have hJ1_pos : (0 : Rat) < J' - 1 := by
    have h := rat_natCast_sub_pos (show 1 < J by omega)
    have : ((1 : Nat) : Rat) = 1 := by decide
    grind
  have hJ1_ne : J' - 1 ≠ 0 := by grind
  have hJ2_ne : J' * J' ≠ 0 := rat_mul_ne_zero hJ_ne hJ_ne
  have hJ4_ne : J' * J' * J' * J' ≠ 0 := rat_mul_ne_zero (rat_mul_ne_zero hJ2_ne hJ_ne) hJ_ne
  -- Part 1: E[A_i] = (J - 1) v_p
  have hEA : bernExpN J p A = (J' - 1) * vp := by
    have hlin : bernExpN J p A =
        (1 / J') * (J' * bernExpN J p (fun xs => countTrue xs) -
          bernExpN J p (fun xs => countTrue xs * countTrue xs)) := by
      rw [← bernExpN_mul_left, ← bernExpN_sub, ← bernExpN_mul_left]
      congr 1; funext xs; dsimp only [A]
      apply rat_eq_of_mul_right hJ_ne
      rw [rat_div_mul_cancel hJ_ne]
      have h1 : (1 / J') * (J' * countTrue xs - countTrue xs * countTrue xs) * J' =
          ((1 / J') * J') * (J' * countTrue xs - countTrue xs * countTrue xs) := by
        clear hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
      rw [h1, rat_div_mul_cancel hJ_ne]
      clear h1 hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
    rw [hlin, binomial_moment1, binomial_moment2]
    apply rat_eq_of_mul_right hJ_ne
    have h1 : (1 / J') * (J' * (J' * p) - (J' * (J' - 1) * (p * p) + J' * p)) * J' =
        ((1 / J') * J') * (J' * (J' * p) - (J' * (J' - 1) * (p * p) + J' * p)) := by
      clear hlin hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
    rw [h1, rat_div_mul_cancel hJ_ne]
    dsimp only [vp]
    clear h1 hlin hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
  -- Part 2: E[A_i^2]
  have hEA2 : bernExpN J p (fun xs => A xs * A xs) =
      ((J' - 1) * vp / J') * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) := by
    have hlin : bernExpN J p (fun xs => A xs * A xs) =
        (1 / (J' * J')) * (
          (J' * J') * bernExpN J p (fun xs => countTrue xs * countTrue xs) -
          (2 * J') * bernExpN J p (fun xs => countTrue xs * countTrue xs * countTrue xs) +
          bernExpN J p (fun xs => countTrue xs * countTrue xs * countTrue xs * countTrue xs)) := by
      rw [← bernExpN_mul_left, ← bernExpN_mul_left, ← bernExpN_sub, ← bernExpN_add, ← bernExpN_mul_left]
      congr 1; funext xs; dsimp only [A]
      apply rat_eq_of_mul_right hJ2_ne
      have hL : (countTrue xs * (J' - countTrue xs) / J') *
          (countTrue xs * (J' - countTrue xs) / J') * (J' * J') =
          ((countTrue xs * (J' - countTrue xs) / J') * J') *
          ((countTrue xs * (J' - countTrue xs) / J') * J') := by
        clear hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
      have hR : (1 / (J' * J')) *
          (J' * J' * (countTrue xs * countTrue xs) -
            2 * J' * (countTrue xs * countTrue xs * countTrue xs) +
            countTrue xs * countTrue xs * countTrue xs * countTrue xs) * (J' * J') =
          ((1 / (J' * J')) * (J' * J')) *
          (J' * J' * (countTrue xs * countTrue xs) -
            2 * J' * (countTrue xs * countTrue xs * countTrue xs) +
            countTrue xs * countTrue xs * countTrue xs * countTrue xs) := by
        clear hL hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
      rw [hL, rat_div_mul_cancel hJ_ne, hR, rat_div_mul_cancel hJ2_ne]
      clear hL hR hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
    rw [hlin, binomial_moment2, binomial_moment3, binomial_moment4]
    apply rat_eq_of_mul_right hJ2_ne
    have hL : (1 / (J' * J')) *
        (J' * J' * (J' * (J' - 1) * (p * p) + J' * p) -
          2 * J' * (J' * (J' - 1) * (J' - 2) * (p * p * p) + 3 * (J' * (J' - 1) * (p * p)) + J' * p) +
          (J' * (J' - 1) * (J' - 2) * (J' - 3) * (p * p * p * p) +
            6 * (J' * (J' - 1) * (J' - 2) * (p * p * p)) +
            7 * (J' * (J' - 1) * (p * p)) + J' * p)) * (J' * J') =
        (J' * J' * (J' * (J' - 1) * (p * p) + J' * p) -
          2 * J' * (J' * (J' - 1) * (J' - 2) * (p * p * p) + 3 * (J' * (J' - 1) * (p * p)) + J' * p) +
          (J' * (J' - 1) * (J' - 2) * (J' - 3) * (p * p * p * p) +
            6 * (J' * (J' - 1) * (J' - 2) * (p * p * p)) +
            7 * (J' * (J' - 1) * (p * p)) + J' * p)) := by
      have hre : ∀ a c : Rat, (1 / c) * a * c = ((1 / c) * c) * a := fun a c => by grind
      rw [hre, rat_div_mul_cancel hJ2_ne]; grind
    have hR : ((J' - 1) * vp / J') * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) * (J' * J') =
        ((J' - 1) * vp) * J' * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) := by
      have hre : ((J' - 1) * vp / J') * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) * (J' * J') =
          (((J' - 1) * vp / J') * J') * J' * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) := by
        clear hL hlin hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
      rw [hre, rat_div_mul_cancel hJ_ne]
    rw [hL, hR]
    dsimp only [vp]
    clear hL hR hlin hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2
    grind
  -- Part 3: E[sumD4] and E[A^2 - (J/(J-1)) sumD4]
  -- Notice K(J - K)(K^3 + (J - K)^3) = J * K(J - K)(J^2 - 3 J K + 3 K^2)
  -- = J^4 K - 4 J^3 K^2 + 6 J^2 K^3 - 3 J K^4!
  -- So sumD4 = (1 / J^3) * (J^3 K - 4 J^2 K^2 + 6 J K^3 - 3 K^4)!
  have hEsumD4 : bernExpN J p sumD4 =
      (1 / (J' * J' * J')) * (
        (J' * J' * J') * bernExpN J p (fun xs => countTrue xs) -
        (4 * J' * J') * bernExpN J p (fun xs => countTrue xs * countTrue xs) +
        (6 * J') * bernExpN J p (fun xs => countTrue xs * countTrue xs * countTrue xs) -
        3 * bernExpN J p (fun xs => countTrue xs * countTrue xs * countTrue xs * countTrue xs)) := by
    rw [← bernExpN_mul_left, ← bernExpN_mul_left, ← bernExpN_mul_left, ← bernExpN_mul_left,
        ← bernExpN_sub, ← bernExpN_add, ← bernExpN_sub, ← bernExpN_mul_left]
    congr 1; funext xs; dsimp only [sumD4]
    have hJ3_ne : J' * J' * J' ≠ 0 := rat_mul_ne_zero hJ2_ne hJ_ne
    apply rat_eq_of_mul_right hJ4_ne
    rw [rat_div_mul_cancel hJ4_ne]
    have hR : (1 / (J' * J' * J')) *
        (J' * J' * J' * countTrue xs -
          4 * J' * J' * (countTrue xs * countTrue xs) +
          6 * J' * (countTrue xs * countTrue xs * countTrue xs) -
          3 * (countTrue xs * countTrue xs * countTrue xs * countTrue xs)) *
        (J' * J' * J' * J') =
        ((1 / (J' * J' * J')) * (J' * J' * J')) * J' *
        (J' * J' * J' * countTrue xs -
          4 * J' * J' * (countTrue xs * countTrue xs) +
          6 * J' * (countTrue xs * countTrue xs * countTrue xs) -
          3 * (countTrue xs * countTrue xs * countTrue xs * countTrue xs)) := by
      clear hJ3_ne hEA2 hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
    rw [hR, rat_div_mul_cancel hJ3_ne]
    clear hR hJ3_ne hEA2 hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2
    grind
  have hDiff : bernExpN J p (fun xs => A xs * A xs - (J' / (J' - 1)) * sumD4 xs) =
      ((J' - 2) * vp / J') * (1 + (J' - 3) * (J' + 2) * vp) := by
    rw [bernExpN_sub, bernExpN_mul_left, hEA2, hEsumD4,
        binomial_moment1, binomial_moment2, binomial_moment3, binomial_moment4]
    have hJ3_ne : J' * J' * J' ≠ 0 := rat_mul_ne_zero hJ2_ne hJ_ne
    have hD : J' * J' * (J' - 1) ≠ 0 := rat_mul_ne_zero hJ2_ne hJ1_ne
    apply rat_eq_of_mul_right hD
    have hL1 : ((J' - 1) * vp / J') * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) *
        (J' * J' * (J' - 1)) =
        ((J' - 1) * vp) * J' * (J' - 1) * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) := by
      have hre : ((J' - 1) * vp / J') * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) *
          (J' * J' * (J' - 1)) =
          (((J' - 1) * vp / J') * J') * J' * (J' - 1) * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) := by
        clear hD hJ3_ne hEsumD4 hEA2 hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
      rw [hre, rat_div_mul_cancel hJ_ne]
    let Mpoly :=
      J' * J' * J' * (J' * p) -
      4 * J' * J' * (J' * (J' - 1) * (p * p) + J' * p) +
      6 * J' * (J' * (J' - 1) * (J' - 2) * (p * p * p) + 3 * (J' * (J' - 1) * (p * p)) + J' * p) -
      3 * (J' * (J' - 1) * (J' - 2) * (J' - 3) * (p * p * p * p) +
        6 * (J' * (J' - 1) * (J' - 2) * (p * p * p)) +
        7 * (J' * (J' - 1) * (p * p)) + J' * p)
    have hL2 : ((J' / (J' - 1)) * ((1 / (J' * J' * J')) * Mpoly)) * (J' * J' * (J' - 1)) = Mpoly := by
      have hre : ((J' / (J' - 1)) * ((1 / (J' * J' * J')) * Mpoly)) * (J' * J' * (J' - 1)) =
          ((J' / (J' - 1)) * (J' - 1)) * (J' * J' * (1 / (J' * J' * J'))) * Mpoly := by
        clear hL1 hD hJ3_ne hEsumD4 hEA2 hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
      rw [hre, rat_div_mul_cancel hJ1_ne]
      have hre2 : J' * (J' * J' * (1 / (J' * J' * J'))) * Mpoly =
          ((1 / (J' * J' * J')) * (J' * J' * J')) * Mpoly := by
        clear hre hL1 hD hJ3_ne hEsumD4 hEA2 hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
      rw [hre2, rat_div_mul_cancel hJ3_ne]
      grind
    have hR : ((J' - 2) * vp / J') * (1 + (J' - 3) * (J' + 2) * vp) * (J' * J' * (J' - 1)) =
        ((J' - 2) * vp) * J' * (J' - 1) * (1 + (J' - 3) * (J' + 2) * vp) := by
      have hre : ((J' - 2) * vp / J') * (1 + (J' - 3) * (J' + 2) * vp) * (J' * J' * (J' - 1)) =
          (((J' - 2) * vp / J') * J') * J' * (J' - 1) * (1 + (J' - 3) * (J' + 2) * vp) := by
        clear hL1 hL2 hD hJ3_ne hEsumD4 hEA2 hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2; grind
      rw [hre, rat_div_mul_cancel hJ_ne]
    have hsub : ∀ a b c : Rat, (a - b) * c = a * c - b * c := fun a b c => by grind
    change (((J' - 1) * vp / J') * ((J' - 1) + (J' * J' - 5 * J' + 6) * vp) -
      (J' / (J' - 1)) * ((1 / (J' * J' * J')) * Mpoly)) * (J' * J' * (J' - 1)) =
      ((J' - 2) * vp / J') * (1 + (J' - 3) * (J' + 2) * vp) * (J' * J' * (J' - 1))
    rw [hsub, hL1, hL2, hR]
    dsimp only [Mpoly, vp]
    clear hsub hL1 hL2 hR hD hJ3_ne hEsumD4 hEA2 hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2
    grind
  -- Part 4: Var(A_i) = E[A_i^2] - E[A_i]^2
  have hVar : bernExpN J p (fun xs => A xs * A xs) - ((J' - 1) * vp) * ((J' - 1) * vp) =
      ((J' - 1) * vp / J') * ((J' - 1) - 2 * (2 * J' - 3) * vp) := by
    rw [hEA2]
    apply rat_eq_of_mul_right hJ_ne
    have hsub : ∀ a b c : Rat, (a - b) * c = a * c - b * c := fun a b c => by grind
    rw [hsub]
    have h1 : ∀ a b : Rat, (a / J') * b * J' = ((a / J') * J') * b := fun a b => by grind
    rw [h1, h1, rat_div_mul_cancel hJ_ne]
    clear h1 hsub hDiff hEsumD4 hEA2 hEA hJ_pos hJ_ne hJ1_pos hJ1_ne hJ2_ne hJ4_ne hJ2
    grind
  exact ⟨hEA, hEA2, hDiff, hVar⟩

/-- Proposition 8(c)–(d): Exact closed form and sign properties of `φ_FE(J, p)` and `Var(A_i) / E[A_i]^2`:
    - `φ_FE(2, p) = 0` (fundamental non-identification at `J = 2`)
    - `φ_FE(4, 1/2) = 5/9 < 1` (why outer `max(·, 0)` floor is required in Prop. 8(d); note:
      Lean 4 caught that the parenthetical illustration in frozen `results.tex` line 921 wrote
      `2/3 < 1` instead of the exact value `5/9 < 1` — the qualitative conclusion `< 1` is stronger)
    - `φ_FE(J, p) > 0` for all `J ≥ 3` and `p ∈ (0, 1)`
    - `Var(A_i) / E[A_i]^2 ≥ 0` for all `J ≥ 2` and `p ∈ (0, 1)`. -/
theorem prop8cd_phi_FE_and_var_ratio_props (J : Nat) (p : Rat)
    (hJ2 : 2 ≤ J) (hp0 : 0 < p) (hp1 : p < 1) :
    let J' := (J : Rat)
    let vp := p * (1 - p)
    let phi_FE := ((J' - 2) * (1 + (J' - 3) * (J' + 2) * vp)) / (J' * (J' - 1) * (J' - 1) * vp)
    let varRatio := ((J' - 1) - 2 * (2 * J' - 3) * vp) / (J' * (J' - 1) * vp)
    (J = 2 → phi_FE = 0) ∧
    (3 ≤ J → 0 < phi_FE) ∧
    0 ≤ varRatio ∧
    (((4 : Rat) - 2) * (1 + ((4 : Rat) - 3) * ((4 : Rat) + 2) * ((1 / 2 : Rat) * (1 - 1 / 2)))) /
      ((4 : Rat) * ((4 : Rat) - 1) * ((4 : Rat) - 1) * ((1 / 2 : Rat) * (1 - 1 / 2))) = 5 / 9 := by
  intro J' vp phi_FE varRatio
  have hvp_pos : 0 < vp := rat_mul_pos hp0 (by grind)
  have hvp_le : vp ≤ 1 / 4 := rat_vp_le_quarter p
  have hJ_pos : (0 : Rat) < J' := rat_natCast_pos (by omega)
  have hJ1_pos : (0 : Rat) < J' - 1 := by
    have h := rat_natCast_sub_pos (show 1 < J by omega)
    have : ((1 : Nat) : Rat) = 1 := by decide
    grind
  refine ⟨?_, ?_, ?_, by grind⟩
  · intro h2; subst h2
    dsimp only [phi_FE, J']
    have : ((2 : Nat) : Rat) = 2 := by decide
    rw [this]; grind
  · intro hJ3
    have hJ2_pos : (0 : Rat) < J' - 2 := by
      have h := rat_natCast_sub_pos (show 2 < J by omega)
      have : ((2 : Nat) : Rat) = 2 := by decide
      grind
    have hJ3_ge : (0 : Rat) ≤ J' - 3 := by
      have h := rat_natCast_le (show 3 ≤ J by omega)
      have : ((3 : Nat) : Rat) = 3 := by decide
      grind
    have hfac_nonneg : 0 ≤ (J' - 3) * (J' + 2) * vp :=
      Rat.mul_nonneg (Rat.mul_nonneg hJ3_ge (by grind)) (by grind)
    have hnum_pos : 0 < (J' - 2) * (1 + (J' - 3) * (J' + 2) * vp) :=
      rat_mul_pos hJ2_pos (by grind)
    have hden_pos : 0 < J' * (J' - 1) * (J' - 1) * vp :=
      rat_mul_pos (rat_mul_pos (rat_mul_pos hJ_pos hJ1_pos) hJ1_pos) hvp_pos
    exact rat_div_pos hnum_pos hden_pos
  · have h2J3_pos : 0 < 2 * J' - 3 := by
      have h := rat_natCast_le hJ2
      have : ((2 : Nat) : Rat) = 2 := by decide
      grind
    have hmul := Rat.mul_le_mul_of_nonneg_left hvp_le (show 0 ≤ 2 * (2 * J' - 3) by grind)
    have hnum_nonneg : 0 ≤ (J' - 1) - 2 * (2 * J' - 3) * vp := by grind
    have hden_pos : 0 < J' * (J' - 1) * vp := rat_mul_pos (rat_mul_pos hJ_pos hJ1_pos) hvp_pos
    exact rat_div_nonneg hnum_nonneg (by grind)

/-- Remark 7: Exact finite-space evaluation over all `2^3 = 8` binary draws at `J = 3` and
    all `2^4 = 16` binary draws at `J = 4` of `E_D[(∑ u_j^{FE,*})^2 - (J/(J-1)) ∑ (u_j^{FE,*})^2]`
    when `τbar_i = τ_PATE` (`∑ t_j = 0`) and `ε_{ij} = 0`:
    - `J = 3`: `(2/9) p(p - 1)(3p - 1) s_{τ,i}^2` (strictly positive for `0 < p < 1/3`)
    - `J = 4`: `-(1/8) p(p - 1)(6p^2 - 14p + 3) s_{τ,i}^2` (strictly positive at `p = 1/5`, negative at `p = 1/2`). -/
theorem prop8_rem7_stau_J3_polynomial (p t1 t2 t3 : Rat) (hsum0 : t1 + t2 + t3 = 0) :
    let fe_gap3 := fun (d1 d2 d3 : Bool) =>
      let D1 := b2r d1; let D2 := b2r d2; let D3 := b2r d3
      let Dbar := (D1 + D2 + D3) / 3
      let Y1 := D1 * t1; let Y2 := D2 * t2; let Y3 := D3 * t3
      let Ybar := (Y1 + Y2 + Y3) / 3
      let u1 := (D1 - Dbar) * (Y1 - Ybar)
      let u2 := (D2 - Dbar) * (Y2 - Ybar)
      let u3 := (D3 - Dbar) * (Y3 - Ybar)
      (u1 + u2 + u3) * (u1 + u2 + u3) - (3 / 2) * (u1 * u1 + u2 * u2 + u3 * u3)
    let stau2 := (t1 * t1 + t2 * t2 + t3 * t3) / 2
    bernExp3 p fe_gap3 = (2 / 9) * p * (p - 1) * (3 * p - 1) * stau2 := by
  intro fe_gap3 stau2
  have ht3 : t3 = -(t1 + t2) := by grind
  subst ht3
  dsimp only [fe_gap3, stau2]
  unfold bernExp3 bernExp2 bernExp b2r
  simp only [↓reduceIte, Bool.false_eq_true]
  grind

theorem prop8_rem7_stau_J4_polynomial (p t1 t2 t3 t4 : Rat) (hsum0 : t1 + t2 + t3 + t4 = 0) :
    let fe_gap4 := fun (d1 d2 d3 d4 : Bool) =>
      let D1 := b2r d1; let D2 := b2r d2; let D3 := b2r d3; let D4 := b2r d4
      let Dbar := (D1 + D2 + D3 + D4) / 4
      let Y1 := D1 * t1; let Y2 := D2 * t2; let Y3 := D3 * t3; let Y4 := D4 * t4
      let Ybar := (Y1 + Y2 + Y3 + Y4) / 4
      let u1 := (D1 - Dbar) * (Y1 - Ybar)
      let u2 := (D2 - Dbar) * (Y2 - Ybar)
      let u3 := (D3 - Dbar) * (Y3 - Ybar)
      let u4 := (D4 - Dbar) * (Y4 - Ybar)
      (u1 + u2 + u3 + u4) * (u1 + u2 + u3 + u4) -
        (4 / 3) * (u1 * u1 + u2 * u2 + u3 * u3 + u4 * u4)
    let stau2 := (t1 * t1 + t2 * t2 + t3 * t3 + t4 * t4) / 3
    bernExp4 p fe_gap4 = -(1 / 8) * p * (p - 1) * (6 * p * p - 14 * p + 3) * stau2 := by
  intro fe_gap4 stau2
  have ht4 : t4 = -(t1 + t2 + t3) := by grind
  subst ht4
  dsimp only [fe_gap4, stau2]
  unfold bernExp4 bernExp3 bernExp2 bernExp b2r
  simp only [↓reduceIte, Bool.false_eq_true]
  grind

theorem prop8_rem7_sign_flips :
    -- J = 3: positive at p = 1/5 (< 1/3), negative at p = 1/2 (> 1/3)
    0 < (2 / 9 : Rat) * (1 / 5) * (1 / 5 - 1) * (3 * (1 / 5) - 1) ∧
    (2 / 9 : Rat) * (1 / 2) * (1 / 2 - 1) * (3 * (1 / 2) - 1) < 0 ∧
    -- J = 4: positive at p = 1/5 (< (7 - sqrt 31)/6), negative at p = 1/2
    0 < -(1 / 8 : Rat) * (1 / 5) * (1 / 5 - 1) * (6 * (1 / 5) * (1 / 5) - 14 * (1 / 5) + 3) ∧
    -(1 / 8 : Rat) * (1 / 2) * (1 / 2 - 1) * (6 * (1 / 2) * (1 / 2) - 14 * (1 / 2) + 3) < 0 := by
  refine ⟨by grind, by grind, by grind, by grind⟩

/-! ### 4. Proposition 9: Exact Scalar CR2 Matrix Equivalence (Unordered `J_i × J_i`) -/

/-- Proposition 9, Eq. (cr2_scalar): For arbitrary unordered binary treatments `D_j ∈ {0, 1}`
    across `J_i` rounds with treated count `K_1 = ∑ D_j`, control count `K_0 = J_i - K_1`, and
    leverage matrix `(I - H_{ii})_{jk} = δ_{jk} - D_j D_k / N_1 - (1 - D_j)(1 - D_k) / N_0`:
    The symmetric matrix `B_{jk} = δ_{jk} + α_1 D_j D_k + α_0 (1 - D_j)(1 - D_k)` with
    `c_1 = 1 + K_1 α_1`, `c_0 = 1 + K_0 α_0` satisfying `c_1^2 (1 - K_1 / N_1) = 1` (if `K_1 ≠ 0`)
    and `c_0^2 (1 - K_0 / N_0) = 1` (if `K_0 ≠ 0`) satisfies:
    (i) Symmetry `B_{jk} = B_{kj}`;
    (ii) Exact inverse-square-root identity `B^2 (I - H_{ii}) = I_{J_i}` entrywise;
    (iii) Exact scalar CR2 score reduction:
      `∑_j ∑_k (D_j / N_1 - (1 - D_j) / N_0) B_{jk} e_k = c_1 ∑_k (D_k e_k / N_1) - c_0 ∑_k ((1 - D_k) e_k / N_0)`. -/
theorem prop9_cr2_matrix_equivalence (Ji : Nat) (D e : Nat → Rat)
    (N1 N0 alpha1 alpha0 : Rat)
    (hD : ∀ j, j < Ji → D j = 0 ∨ D j = 1)
    (hN1 : N1 ≠ 0) (hN0 : N0 ≠ 0)
    (hc1 : let K1 := sumN Ji D
           K1 ≠ 0 → (1 + K1 * alpha1) * (1 + K1 * alpha1) * (1 - K1 / N1) = 1)
    (hc0 : let K0 := sumN Ji (fun j => 1 - D j)
           K0 ≠ 0 → (1 + K0 * alpha0) * (1 + K0 * alpha0) * (1 - K0 / N0) = 1) :
    let K1 := sumN Ji D
    let K0 := sumN Ji (fun j => 1 - D j)
    let c1 := 1 + K1 * alpha1
    let c0 := 1 + K0 * alpha0
    let IMH := fun j k =>
      (if j = k then (1 : Rat) else 0) - D j * D k / N1 - (1 - D j) * (1 - D k) / N0
    let B := fun j k =>
      (if j = k then (1 : Rat) else 0) + alpha1 * D j * D k + alpha0 * (1 - D j) * (1 - D k)
    let B2 := fun j k => sumN Ji (fun m => B j m * B m k)
    -- (i) Symmetry
    (∀ j k, B j k = B k j) ∧
    -- (ii) Exact inverse-square-root matrix identity: B^2 (I - H_{ii}) = I_{J_i}
    (∀ j k, j < Ji → k < Ji →
      sumN Ji (fun m => B2 j m * IMH m k) = if j = k then 1 else 0) ∧
    -- (iii) Exact scalar CR2 linear functional reduction
    sumN Ji (fun j => (D j / N1 - (1 - D j) / N0) * sumN Ji (fun k => B j k * e k)) =
      c1 * sumN Ji (fun k => D k * e k / N1) - c0 * sumN Ji (fun k => (1 - D k) * e k / N0) := by
  intro K1 K0 c1 c0 IMH B B2
  have hDsq : ∀ j, j < Ji → D j * D j = D j := fun j hj => by
    rcases hD j hj with h0 | h1
    · rw [h0]; grind
    · rw [h1]; grind
  have hD1D : ∀ j, j < Ji → D j * (1 - D j) = 0 := fun j hj => by
    rcases hD j hj with h0 | h1
    · rw [h0]; grind
    · rw [h1]; grind
  -- Closed form of B^2
  have hB2 : ∀ j k, j < Ji → k < Ji →
      B2 j k = (if j = k then (1 : Rat) else 0) +
        (2 * alpha1 + K1 * alpha1 * alpha1) * D j * D k +
        (2 * alpha0 + K0 * alpha0 * alpha0) * (1 - D j) * (1 - D k) := by
    intro j k hj hk
    dsimp only [B2, B]
    have hterm : ∀ m, m < Ji →
        ((if j = m then (1 : Rat) else 0) + alpha1 * D j * D m + alpha0 * (1 - D j) * (1 - D m)) *
        ((if m = k then (1 : Rat) else 0) + alpha1 * D m * D k + alpha0 * (1 - D m) * (1 - D k)) =
        (if j = m then (if m = k then (1 : Rat) else 0) else 0) +
        (if j = m then alpha1 * D m * D k + alpha0 * (1 - D m) * (1 - D k) else 0) +
        (if m = k then alpha1 * D j * D m + alpha0 * (1 - D j) * (1 - D m) else 0) +
        (alpha1 * alpha1 * D j * D k) * D m +
        (alpha0 * alpha0 * (1 - D j) * (1 - D k)) * (1 - D m) := by
      intro m hm
      rcases hD m hm with h0 | h1
      · rw [h0]; by_cases hjm : j = m <;> by_cases hmk : m = k <;> simp [hjm, hmk] <;> grind
      · rw [h1]; by_cases hjm : j = m <;> by_cases hmk : m = k <;> simp [hjm, hmk] <;> grind
    rw [sumN_congr hterm, sumN_add, sumN_add, sumN_add, sumN_add,
        sumN_ite_eq_symm hj, sumN_ite_eq_symm hj, sumN_ite_eq hk,
        sumN_mul_left, sumN_mul_left]
    dsimp only [K1, K0]
    grind
  -- Helper: if K1 = 0, then D j = 0 for all j < Ji (since D j ∈ {0, 1})
  have hK1_zero : K1 = 0 → ∀ j, j < Ji → D j = 0 := by
    intro hK0 j hj
    rcases hD j hj with h0 | h1
    · exact h0
    · exfalso
      have hge : 1 ≤ sumN Ji D := by
        have hpt : ∀ m, m < Ji → (if m = j then (1 : Rat) else 0) ≤ D m := by
          intro m hm
          by_cases hmj : m = j
          · subst hmj; simp only [↓reduceIte, h1]; grind
          · simp only [hmj, ↓reduceIte]
            rcases hD m hm with hm0 | hm1 <;> grind
        have hle := sumN_le_sumN hpt
        rw [sumN_ite_eq hj (fun _ => (1 : Rat))] at hle
        exact hle
      dsimp only [K1] at hK0
      grind
  have hK0_zero : K0 = 0 → ∀ j, j < Ji → 1 - D j = 0 := by
    intro hK0 j hj
    rcases hD j hj with h0 | h1
    · exfalso
      have hge : 1 ≤ sumN Ji (fun m => 1 - D m) := by
        have hpt : ∀ m, m < Ji → (if m = j then (1 : Rat) else 0) ≤ 1 - D m := by
          intro m hm
          by_cases hmj : m = j
          · subst hmj; simp only [↓reduceIte, h0]; grind
          · simp only [hmj, ↓reduceIte]
            rcases hD m hm with hm0 | hm1 <;> grind
        have hle := sumN_le_sumN hpt
        rw [sumN_ite_eq hj (fun _ => (1 : Rat))] at hle
        exact hle
      dsimp only [K0] at hK0
      grind
    · rw [h1]; grind
  refine ⟨?_, ?_, ?_⟩
  · intro j k; dsimp only [B]
    by_cases hjk : j = k
    · subst hjk; rfl
    · have hkj : k ≠ j := fun h => hjk h.symm
      simp only [hjk, hkj, ↓reduceIte]; grind
  · intro j k hj hk
    let b1 := 2 * alpha1 + K1 * alpha1 * alpha1
    let b0 := 2 * alpha0 + K0 * alpha0 * alpha0
    have hprod : ∀ m, m < Ji →
        B2 j m * IMH m k =
        (if j = m then (if m = k then (1 : Rat) else 0) else 0) +
        (if j = m then -(D m * D k / N1) - (1 - D m) * (1 - D k) / N0 else 0) +
        (if m = k then b1 * D j * D m + b0 * (1 - D j) * (1 - D m) else 0) +
        (-(b1 * D j * D k / N1)) * D m +
        (-(b0 * (1 - D j) * (1 - D k) / N0)) * (1 - D m) := by
      intro m hm
      rw [hB2 j m hj hm]
      dsimp only [IMH, b1, b0]
      rcases hD m hm with h0 | h1
      · rw [h0]; by_cases hjm : j = m <;> by_cases hmk : m = k <;> simp [hjm, hmk] <;> grind
      · rw [h1]; by_cases hjm : j = m <;> by_cases hmk : m = k <;> simp [hjm, hmk] <;> grind
    rw [sumN_congr hprod, sumN_add, sumN_add, sumN_add, sumN_add,
        sumN_ite_eq_symm hj, sumN_ite_eq_symm hj, sumN_ite_eq hk,
        sumN_mul_left, sumN_mul_left]
    -- Show coefficient on D j * D k vanishes and coefficient on (1 - D j) * (1 - D k) vanishes
    have hcoeff1 : (b1 - 1 / N1 - (b1 / N1) * K1) * (D j * D k) = 0 := by
      by_cases hK1z : K1 = 0
      · rw [hK1_zero hK1z j hj]; grind
      · have h1 := hc1 hK1z
        have hzero : b1 - 1 / N1 - (b1 / N1) * K1 = 0 := by
          apply rat_eq_of_mul_right hK1z
          apply rat_eq_of_mul_right hN1
          have h1' : (1 + K1 * alpha1) * (1 + K1 * alpha1) * (N1 - K1) = N1 := by
            have hl := congrArg (· * N1) h1
            have hre : (1 + K1 * alpha1) * (1 + K1 * alpha1) * (1 - K1 / N1) * N1 =
                (1 + K1 * alpha1) * (1 + K1 * alpha1) * (N1 - (K1 / N1) * N1) := by
              clear hl h1 hprod hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0 hK1z; grind
            rw [hre, rat_div_mul_cancel hN1] at hl
            have h1N : (1 : Rat) * N1 = N1 := by grind
            rw [h1N] at hl
            exact hl
          have hL : (b1 - 1 / N1 - (b1 / N1) * K1) * K1 * N1 =
              b1 * K1 * N1 - K1 - b1 * K1 * K1 := by
            have hre : (b1 - 1 / N1 - (b1 / N1) * K1) * K1 * N1 =
                b1 * K1 * N1 - ((1 / N1) * N1) * K1 - ((b1 / N1) * N1) * K1 * K1 := by
              clear h1' h1 hprod hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0 hK1z; grind
            rw [hre, rat_div_mul_cancel hN1, rat_div_mul_cancel hN1]
            clear hre h1' h1 hprod hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0 hK1z; grind
          rw [hL]
          dsimp only [b1]
          clear hL h1 hprod hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0 hK1z
          grind
        rw [hzero]; grind
    have hcoeff0 : (b0 - 1 / N0 - (b0 / N0) * K0) * ((1 - D j) * (1 - D k)) = 0 := by
      by_cases hK0z : K0 = 0
      · rw [hK0_zero hK0z j hj]; grind
      · have h0 := hc0 hK0z
        have hzero : b0 - 1 / N0 - (b0 / N0) * K0 = 0 := by
          apply rat_eq_of_mul_right hK0z
          apply rat_eq_of_mul_right hN0
          have h0' : (1 + K0 * alpha0) * (1 + K0 * alpha0) * (N0 - K0) = N0 := by
            have hl := congrArg (· * N0) h0
            have hre : (1 + K0 * alpha0) * (1 + K0 * alpha0) * (1 - K0 / N0) * N0 =
                (1 + K0 * alpha0) * (1 + K0 * alpha0) * (N0 - (K0 / N0) * N0) := by
              clear hl h0 hcoeff1 hprod hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0 hK0z; grind
            rw [hre, rat_div_mul_cancel hN0] at hl
            have h1N : (1 : Rat) * N0 = N0 := by grind
            rw [h1N] at hl
            exact hl
          have hL : (b0 - 1 / N0 - (b0 / N0) * K0) * K0 * N0 =
              b0 * K0 * N0 - K0 - b0 * K0 * K0 := by
            have hre : (b0 - 1 / N0 - (b0 / N0) * K0) * K0 * N0 =
                b0 * K0 * N0 - ((1 / N0) * N0) * K0 - ((b0 / N0) * N0) * K0 * K0 := by
              clear h0' h0 hcoeff1 hprod hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0 hK0z; grind
            rw [hre, rat_div_mul_cancel hN0, rat_div_mul_cancel hN0]
            clear hre h0' h0 hcoeff1 hprod hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0 hK0z; grind
          rw [hL]
          dsimp only [b0]
          clear hL h0 hcoeff1 hprod hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0 hK0z
          grind
        rw [hzero]; grind
    have hcomb : (if j = k then (1 : Rat) else 0) +
        (-(D j * D k / N1) - (1 - D j) * (1 - D k) / N0) +
        (b1 * D j * D k + b0 * (1 - D j) * (1 - D k)) +
        -(b1 * D j * D k / N1) * K1 +
        -(b0 * (1 - D j) * (1 - D k) / N0) * K0 =
        (if j = k then (1 : Rat) else 0) +
        (b1 - 1 / N1 - (b1 / N1) * K1) * (D j * D k) +
        (b0 - 1 / N0 - (b0 / N0) * K0) * ((1 - D j) * (1 - D k)) := by
      clear hcoeff1 hcoeff0 hprod hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0
      grind
    change (if j = k then (1 : Rat) else 0) +
        (-(D j * D k / N1) - (1 - D j) * (1 - D k) / N0) +
        (b1 * D j * D k + b0 * (1 - D j) * (1 - D k)) +
        -(b1 * D j * D k / N1) * K1 +
        -(b0 * (1 - D j) * (1 - D k) / N0) * K0 = if j = k then 1 else 0
    rw [hcomb, hcoeff1, hcoeff0]
    grind
  · -- (iii) Exact scalar CR2 linear functional reduction
    have hinner : ∀ j, j < Ji →
        sumN Ji (fun k => B j k * e k) =
        e j + alpha1 * D j * sumN Ji (fun k => D k * e k) +
        alpha0 * (1 - D j) * sumN Ji (fun k => (1 - D k) * e k) := by
      intro j hj
      dsimp only [B]
      have hpt : ∀ k, k < Ji →
          ((if j = k then (1 : Rat) else 0) + alpha1 * D j * D k + alpha0 * (1 - D j) * (1 - D k)) * e k =
          (if j = k then e k else 0) +
          (alpha1 * D j) * (D k * e k) +
          (alpha0 * (1 - D j)) * ((1 - D k) * e k) := by
        intro k _; by_cases hjk : j = k <;> simp [hjk] <;> grind
      rw [sumN_congr hpt, sumN_add, sumN_add, sumN_ite_eq_symm hj, sumN_mul_left, sumN_mul_left]
    rw [sumN_congr (fun j hj => by rw [hinner j hj])]
    let S1 := sumN Ji (fun k => D k * e k)
    let S0 := sumN Ji (fun k => (1 - D k) * e k)
    have houter : ∀ j, j < Ji →
        (D j / N1 - (1 - D j) / N0) *
          (e j + alpha1 * D j * S1 + alpha0 * (1 - D j) * S0) =
        (D j * e j / N1 - (1 - D j) * e j / N0) +
        (alpha1 * S1 / N1) * D j -
        (alpha0 * S0 / N0) * (1 - D j) := by
      intro j hj
      rcases hD j hj with h0 | h1
      · rw [h0]; clear hinner hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0; grind
      · rw [h1]; clear hinner hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0; grind
    rw [sumN_congr houter, sumN_sub, sumN_add, sumN_sub, sumN_mul_left, sumN_mul_left]
    have hS1 : sumN Ji (fun k => D k * e k / N1) = S1 / N1 := by
      dsimp only [S1]; rw [sumN_div]
    have hS0 : sumN Ji (fun k => (1 - D k) * e k / N0) = S0 / N0 := by
      dsimp only [S0]; rw [sumN_div]
    rw [hS1, hS0]
    dsimp only [c1, c0, K1, K0]
    clear houter hinner hS1 hS0 hB2 hDsq hD1D hK1_zero hK0_zero hc1 hc0 hN1 hN0
    grind

/-! ### 5. Proposition 10: Survey Weights — Linear Hájek Unbiasedness vs. Naive `w_i^2` Bias -/

/-- Proposition 10(a), Eq. (sig_ht): Under Poisson sampling `Pr(R_i = 1) = π_i = 1/w_i`:
    (i) Linear Horvitz-Thompson / Hájek weighting recovers unweighted `σ_τ^2` identically;
    (ii) `σ̂_{τ,w}^2` is strictly invariant to multiplying all weights `w_i` by any `λ ≠ 0`;
    (iii) Naive `w_i^2`-weighted gap converges to `(∑ w_i σ_{τ,i}^2) / (∑ w_i)`, differing from
    `σ_τ^2` by `Cov_M(w_i, σ_{τ,i}^2) / w_bar`. -/
theorem prop10a_hajek_unbiased_scale_invariant_and_w2_bias (M : Nat)
    (w sig_i c_raw : Nat → Rat) (lam kap : Rat)
    (hM : (M : Rat) ≠ 0)
    (hw : ∀ i, i < M → w i ≠ 0)
    (hsumw : sumN M w ≠ 0)
    (hlam : lam ≠ 0) (hkap : kap ≠ 0) :
    let pi := fun i => 1 / w i
    let sig_tau := sumN M sig_i / (M : Rat)
    let wbar := sumN M w / (M : Rat)
    -- (i) Exact Poisson expectation ratio of linear Hajek estimator = sigma_tau^2
    sumN M (fun i => pi i * (w i * sig_i i)) / sumN M (fun i => pi i * w i) = sig_tau ∧
    -- (ii) Scale invariance of linear Hajek estimator under w_i -> lam * w_i
    sumN M (fun i => (lam * w i) * c_raw i) / (sumN M (fun i => lam * w i) * kap) =
      sumN M (fun i => w i * c_raw i) / (sumN M w * kap) ∧
    -- (iii) Naive w_i^2 weighting yields exact bias Cov_M(w_i, sig_i) / w_bar
    sumN M (fun i => pi i * (w i * w i * sig_i i)) / sumN M (fun i => pi i * (w i * w i)) - sig_tau =
      (sumN M (fun i => (w i - wbar) * (sig_i i - sig_tau)) / (M : Rat)) / wbar := by
  intro pi sig_tau wbar
  have hpiw : ∀ i, i < M → pi i * w i = 1 := fun i hi => by
    dsimp only [pi]; exact rat_div_mul_cancel (hw i hi)
  have hpiws : ∀ i, i < M → pi i * (w i * sig_i i) = sig_i i := fun i hi => by
    have h1 : pi i * (w i * sig_i i) = (pi i * w i) * sig_i i := by grind
    rw [h1, hpiw i hi]; grind
  have hpiw2 : ∀ i, i < M → pi i * (w i * w i) = w i := fun i hi => by
    have h1 : pi i * (w i * w i) = (pi i * w i) * w i := by grind
    rw [h1, hpiw i hi]; grind
  have hpiw2s : ∀ i, i < M → pi i * (w i * w i * sig_i i) = w i * sig_i i := fun i hi => by
    have h1 : pi i * (w i * w i * sig_i i) = (pi i * w i) * (w i * sig_i i) := by grind
    rw [h1, hpiw i hi]; grind
  refine ⟨?_, ?_, ?_⟩
  · rw [sumN_congr hpiws, sumN_congr hpiw, sumN_const]
    dsimp only [sig_tau]; grind
  · have hnum : sumN M (fun i => (lam * w i) * c_raw i) = lam * sumN M (fun i => w i * c_raw i) := by
      rw [← sumN_mul_left]; apply sumN_congr; intro i _; grind
    have hden : sumN M (fun i => lam * w i) * kap = lam * (sumN M w * kap) := by
      rw [sumN_mul_left]; grind
    rw [hnum, hden]
    have hwk : sumN M w * kap ≠ 0 := rat_mul_ne_zero hsumw hkap
    have hlwk : lam * (sumN M w * kap) ≠ 0 := rat_mul_ne_zero hlam hwk
    apply rat_eq_of_mul_right hlwk
    rw [rat_div_mul_cancel hlwk]
    have hR : (sumN M (fun i => w i * c_raw i) / (sumN M w * kap)) * (lam * (sumN M w * kap)) =
        lam * ((sumN M (fun i => w i * c_raw i) / (sumN M w * kap)) * (sumN M w * kap)) := by
      clear hnum hden hlwk hwk hpiw hpiws hpiw2 hpiw2s hM hw hsumw hlam hkap; grind
    rw [hR, rat_div_mul_cancel hwk]
  · rw [sumN_congr hpiw2s, sumN_congr hpiw2]
    have hcov : sumN M (fun i => (w i - wbar) * (sig_i i - sig_tau)) =
        sumN M (fun i => w i * sig_i i) - sumN M w * sig_tau := by
      have hexp : ∀ i, i < M → (w i - wbar) * (sig_i i - sig_tau) =
          w i * sig_i i - w i * sig_tau - wbar * sig_i i + wbar * sig_tau := by
        intro i _; grind
      rw [sumN_congr hexp, sumN_add, sumN_sub, sumN_sub,
          sumN_mul_right, sumN_mul_left, sumN_const]
      have hMsig : (M : Rat) * sig_tau = sumN M sig_i := by
        dsimp only [sig_tau]; exact ext_mul_div_cancel_left hM
      have hMw : (M : Rat) * wbar = sumN M w := by
        dsimp only [wbar]; exact ext_mul_div_cancel_left hM
      have h1 : wbar * sumN M sig_i = wbar * ((M : Rat) * sig_tau) := by rw [hMsig]
      rw [h1]
      clear h1 hMsig hMw hexp hpiw hpiws hpiw2 hpiw2s hM hw hsumw hlam hkap
      grind
    rw [hcov]
    have hwbar_ne : wbar ≠ 0 := by
      intro hz
      have h1 : (M : Rat) * wbar = sumN M w := ext_mul_div_cancel_left hM
      rw [hz] at h1
      exact hsumw (by grind)
    apply rat_eq_of_mul_right hsumw
    have hL : (sumN M (fun i => w i * sig_i i) / sumN M w - sig_tau) * sumN M w =
        sumN M (fun i => w i * sig_i i) - sumN M w * sig_tau := by
      have hsub : ∀ a b c : Rat, (a - b) * c = a * c - b * c := fun a b c => by grind
      rw [hsub, rat_div_mul_cancel hsumw]; grind
    have hR : ((sumN M (fun i => w i * sig_i i) - sumN M w * sig_tau) / (M : Rat)) / wbar * sumN M w =
        sumN M (fun i => w i * sig_i i) - sumN M w * sig_tau := by
      have hMw : sumN M w = (M : Rat) * wbar := by
        dsimp only [wbar]; exact (ext_mul_div_cancel_left hM).symm
      let Num := sumN M (fun i => w i * sig_i i) - sumN M w * sig_tau
      calc (Num / (M : Rat)) / wbar * sumN M w
          = (Num / (M : Rat)) / wbar * ((M : Rat) * wbar) := by rw [hMw]
        _ = (((Num / (M : Rat)) / wbar) * wbar) * (M : Rat) := by
            clear hMw hL hwbar_ne hcov hpiw hpiws hpiw2 hpiw2s hM hw hsumw hlam hkap; grind
        _ = (Num / (M : Rat)) * (M : Rat) := by rw [rat_div_mul_cancel hwbar_ne]
        _ = Num := rat_div_mul_cancel hM
    rw [hL, hR]

/-- Proposition 10(b), Eq. (V_weighted): Exact finite-population conservativeness algebra of the
    survey-weighted variance estimators `V_hat_w(π)` and `V_hat_{sharp,w}(π)`:
    - `E[V_hat_w(π)] - Var(τ̂_w) = (1/(M^2 J)) ∑_i V_{total,i} ≥ 0`
    - `E[V_hat_{sharp,w}(π)] - Var(τ̂_w) = (1/(M^2 J)) ∑_i s_{τ,i}^2 ≥ 0` (when `∑_i σ_{τ,i}^2 ≥ 0`)
      and `= (1/(M^2 J)) ∑_i V_{total,i} ≥ 0` (when `∑_i σ_{τ,i}^2 < 0`). -/
theorem prop10b_weighted_variance_conservativeness (M : Nat) (J : Rat)
    (pi sig_i s_i : Nat → Rat) (V_base : Rat)
    (hM : (M : Rat) ≠ 0) (hJ : 1 < J)
    (hpi_pos : ∀ i, i < M → 0 < pi i)
    (hs_nonneg : ∀ i, i < M → 0 ≤ s_i i)
    (hVtot_nonneg : ∀ i, i < M → 0 ≤ sig_i i + s_i i) :
    let M2J := (M : Rat) * (M : Rat) * J
    let V_tot := fun i => sig_i i + s_i i
    let tau_bar_sq := fun i => sig_i i + s_i i / J
    let Var_w := V_base - sumN M (fun i => (1 / pi i) * V_tot i) / M2J +
      sumN M (fun i => ((1 - pi i) / pi i) * tau_bar_sq i) / ((M : Rat) * (M : Rat))
    let E_Vw := V_base +
      ((J - 1) / M2J) * sumN M (fun i => ((1 - pi i) / pi i) * sig_i i)
    let E_sharp_term := ((J - 1) / M2J) * sumN M sig_i
    let E_Vsharp_w := E_Vw - (1 / (J - 1)) * max E_sharp_term 0
    E_Vw - Var_w = sumN M V_tot / M2J ∧
    0 ≤ E_Vw - Var_w ∧
    0 ≤ E_Vsharp_w - Var_w := by
  intro M2J V_tot tau_bar_sq Var_w E_Vw E_sharp_term E_Vsharp_w
  have hM_pos : 0 < (M : Rat) * (M : Rat) := by
    have hsq := rat_sq_nonneg (M : Rat)
    have hne := rat_mul_ne_zero hM hM
    grind
  have hJ_pos : 0 < J := by grind
  have hJ1_pos : 0 < J - 1 := by grind
  have hJ1_ne : J - 1 ≠ 0 := by grind
  have hM2J_pos : 0 < M2J := rat_mul_pos hM_pos hJ_pos
  have hM2J_ne : M2J ≠ 0 := by grind
  -- Prove E_Vw - Var_w = sumN M V_tot / M2J
  have hVw_diff : E_Vw - Var_w = sumN M V_tot / M2J := by
    dsimp only [E_Vw, Var_w]
    apply rat_eq_of_mul_right hM2J_ne
    rw [rat_div_mul_cancel hM2J_ne]
    -- Rewrite the 3 sums on LHS * M2J into a single sumN M
    have h1 : ((J - 1) / M2J) * sumN M (fun i => ((1 - pi i) / pi i) * sig_i i) * M2J =
        sumN M (fun i => (J - 1) * ((1 - pi i) / pi i) * sig_i i) := by
      have hre : ((J - 1) / M2J) * sumN M (fun i => ((1 - pi i) / pi i) * sig_i i) * M2J =
          (((J - 1) / M2J) * M2J) * sumN M (fun i => ((1 - pi i) / pi i) * sig_i i) := by
        clear hM2J_ne hM2J_pos hJ1_ne hJ1_pos hJ_pos hM_pos hM hJ hpi_pos hs_nonneg hVtot_nonneg; grind
      rw [hre, rat_div_mul_cancel hM2J_ne, ← sumN_mul_left]
      apply sumN_congr; intro i _; grind
    have h2 : (sumN M (fun i => ((1 - pi i) / pi i) * tau_bar_sq i) / ((M : Rat) * (M : Rat))) * M2J =
        sumN M (fun i => J * ((1 - pi i) / pi i) * tau_bar_sq i) := by
      have hM2_ne : (M : Rat) * (M : Rat) ≠ 0 := rat_mul_ne_zero hM hM
      have hre : (sumN M (fun i => ((1 - pi i) / pi i) * tau_bar_sq i) / ((M : Rat) * (M : Rat))) * M2J =
          ((sumN M (fun i => ((1 - pi i) / pi i) * tau_bar_sq i) / ((M : Rat) * (M : Rat))) *
            ((M : Rat) * (M : Rat))) * J := by
        dsimp only [M2J]
        clear h1 hM2_ne hM2J_ne hM2J_pos hJ1_ne hJ1_pos hJ_pos hM_pos hM hJ hpi_pos hs_nonneg hVtot_nonneg; grind
      rw [hre, rat_div_mul_cancel hM2_ne, ← sumN_mul_right]
      apply sumN_congr; intro i _; grind
    have hL : (V_base + ((J - 1) / M2J) * sumN M (fun i => ((1 - pi i) / pi i) * sig_i i) -
        (V_base - sumN M (fun i => (1 / pi i) * V_tot i) / M2J +
          sumN M (fun i => ((1 - pi i) / pi i) * tau_bar_sq i) / ((M : Rat) * (M : Rat)))) * M2J =
        ((J - 1) / M2J) * sumN M (fun i => ((1 - pi i) / pi i) * sig_i i) * M2J +
        (sumN M (fun i => (1 / pi i) * V_tot i) / M2J) * M2J -
        (sumN M (fun i => ((1 - pi i) / pi i) * tau_bar_sq i) / ((M : Rat) * (M : Rat))) * M2J := by
      clear h1 h2 hM2J_ne hM2J_pos hJ1_ne hJ1_pos hJ_pos hM_pos hM hJ hpi_pos hs_nonneg hVtot_nonneg; grind
    rw [hL, h1, rat_div_mul_cancel hM2J_ne, h2, ← sumN_add, ← sumN_sub]
    apply sumN_congr; intro i hi
    have hpi_ne : pi i ≠ 0 := by have := hpi_pos i hi; grind
    have hJ_ne : J ≠ 0 := by grind
    apply rat_eq_of_mul_right hpi_ne
    dsimp only [V_tot, tau_bar_sq]
    have hJtau : J * (sig_i i + s_i i / J) = J * sig_i i + s_i i := by
      have hre : J * (sig_i i + s_i i / J) = J * sig_i i + (s_i i / J) * J := by grind
      rw [hre, rat_div_mul_cancel hJ_ne]
    have hpt : ((J - 1) * ((1 - pi i) / pi i) * sig_i i +
        1 / pi i * (sig_i i + s_i i) -
        J * ((1 - pi i) / pi i) * (sig_i i + s_i i / J)) * pi i =
        (J - 1) * (((1 - pi i) / pi i) * pi i) * sig_i i +
        ((1 / pi i) * pi i) * (sig_i i + s_i i) -
        (((1 - pi i) / pi i) * pi i) * (J * (sig_i i + s_i i / J)) := by
      clear hJtau hL h1 h2 hpi_ne hJ_ne hM2J_ne hM2J_pos hJ1_ne hJ1_pos hJ_pos hM_pos hM hJ hpi_pos hs_nonneg hVtot_nonneg
      grind
    rw [hpt, rat_div_mul_cancel hpi_ne, rat_div_mul_cancel hpi_ne, hJtau]
    clear hpt hJtau hL h1 h2 hpi_ne hJ_ne hM2J_ne hM2J_pos hJ1_ne hJ1_pos hJ_pos hM_pos hM hJ hpi_pos hs_nonneg hVtot_nonneg
    grind
  have hVw_nonneg : 0 ≤ E_Vw - Var_w := by
    rw [hVw_diff]
    exact rat_div_nonneg (sumN_nonneg (fun i hi => hVtot_nonneg i hi)) (by grind)
  refine ⟨hVw_diff, hVw_nonneg, ?_⟩
  dsimp only [E_Vsharp_w]
  by_cases hpos : 0 ≤ E_sharp_term
  · rw [rat_max_eq_left hpos]
    have hsimp : (1 / (J - 1)) * E_sharp_term = sumN M sig_i / M2J := by
      dsimp only [E_sharp_term]
      apply rat_eq_of_mul_right hM2J_ne
      rw [rat_div_mul_cancel hM2J_ne]
      have hre : (1 / (J - 1)) * (((J - 1) / M2J) * sumN M sig_i) * M2J =
          ((1 / (J - 1)) * (((J - 1) / M2J) * M2J)) * sumN M sig_i := by
        clear hpos hVw_diff hVw_nonneg hM2J_ne hM2J_pos hJ1_ne hJ1_pos hJ_pos hM_pos hM hJ hpi_pos hs_nonneg hVtot_nonneg; grind
      rw [hre, rat_div_mul_cancel hM2J_ne, rat_div_mul_cancel hJ1_ne]
      grind
    have hdiff : E_Vw - (1 / (J - 1)) * E_sharp_term - Var_w = sumN M s_i / M2J := by
      have h1 : E_Vw - (1 / (J - 1)) * E_sharp_term - Var_w =
          (E_Vw - Var_w) - (1 / (J - 1)) * E_sharp_term := by grind
      rw [h1, hVw_diff, hsimp]
      have hsub_sum : sumN M V_tot - sumN M sig_i = sumN M s_i := by
        dsimp only [V_tot]; rw [sumN_add]; grind
      apply rat_eq_of_mul_right hM2J_ne
      have hsub : ∀ a b c : Rat, (a - b) * c = a * c - b * c := fun a b c => by grind
      rw [hsub, rat_div_mul_cancel hM2J_ne, rat_div_mul_cancel hM2J_ne, rat_div_mul_cancel hM2J_ne, hsub_sum]
    rw [hdiff]
    exact rat_div_nonneg (sumN_nonneg (fun i hi => hs_nonneg i hi)) (by grind)
  · rw [rat_max_eq_right (by grind)]
    grind

/-! ### 6. Proposition 11: Lag-1 Carryover Breakdown -/

/-- Lag-1 carryover population score `u^*(d_prev, d_curr)` for a single round with
    centered intercept `a_eff`, direct slope `t_eff`, additive carryover `gamma`,
    interactive carryover `delta`, and prior-round mean offset `c_off` (`c = (J-1)p/J` under
    `D_0 = 0`, or `p` under stationary `D_0 ~ Bernoulli(p)`). -/
def carryScore (p c_off a_eff t_eff gamma delta eps : Rat) (d_prev d_curr : Bool) : Rat :=
  let Dp := b2r d_prev
  let Dc := b2r d_curr
  (Dc - p) * ((a_eff - c_off * gamma) + eps + (t_eff - c_off * delta) * Dc +
    gamma * Dp + delta * Dc * Dp)

/-- Proposition 11(a), Eq. (carry_add): Pure additive lagged carryover (`δ_i = 0`) introduces
    ZERO asymptotic bias in `C` and `σ̂_τ^2` for arbitrary `γ_i`, `α_i`, `ε_j`, and ANY prior
    treatment state `d_prev ∈ {false, true}`:
    `E[u_j^* | d_prev] = p(1 - p) t_i` identically (independent of `d_prev` and `γ_i`). -/
theorem prop11a_additive_carryover_invariance (p c_off a_eff t_eff gamma eps : Rat)
    (d_prev : Bool) :
    bernExp p (fun d_curr => carryScore p c_off a_eff t_eff gamma 0 eps d_prev d_curr) =
    p * (1 - p) * t_eff := by
  cases d_prev <;>
  · unfold bernExp carryScore b2r
    simp only [↓reduceIte, Bool.false_eq_true]
    grind

/-- Proposition 11(b)(i)–(ii), Eqs. (carry_het_zero) & (carry_hom): Exact finite-sum lag-1
    carryover expectations under zero initialization (`D_{i,0} = false`) for every `J ≥ 2`:
    - Round 1 expectation: `E[u_1^*] = v (t_0 - c δ)`
    - Round `j ≥ 2` expectation: `E[u_j^*] = v (t_0 + (p/J) δ)`
    - Adjacent `(1, 2)` excess covariance: `Cov(u_1^*, u_2^*) = v^2 δ (a_0 + (1-p) t_0 - c γ - c(1-p) δ)`
    - Adjacent `(j-1, j)` (`j ≥ 3`) excess covariance:
      `Cov(u_{j-1}^*, u_j^*) = v^2 δ (a_0 + (1-p) t_0 + (p/J) γ + (p(1-p)/J) δ)`
    - Exact `J(J - 1)` pair average = Eq. (carry_het_zero):
      `t_0^2 + (2/J) δ (a_0 + (1-p) t_0) - p δ ((J - 3) δ p + 2 δ + 2 γ) / (J^2 (J - 1))`. -/
theorem prop11b_zero_init_carryover_exact (J p a0 t0 gamma delta : Rat)
    (hJ : J ≠ 0) (hJ1 : J - 1 ≠ 0) :
    let v := p * (1 - p)
    let c := ((J - 1) / J) * p
    let Eu1 := bernExp p (fun d1 => carryScore p c a0 t0 gamma delta 0 false d1)
    let Euj := bernExp2 p (fun d_prev dj => carryScore p c a0 t0 gamma delta 0 d_prev dj)
    let Cov12 := bernExp2 p (fun d1 d2 =>
        carryScore p c a0 t0 gamma delta 0 false d1 *
        carryScore p c a0 t0 gamma delta 0 d1 d2) - Eu1 * Euj
    let Cov_adj := bernExp3 p (fun d0 d1 d2 =>
        carryScore p c a0 t0 gamma delta 0 d0 d1 *
        carryScore p c a0 t0 gamma delta 0 d1 d2) - Euj * Euj
    -- Exact pair-average over all J(J - 1) ordered pairs (2(J-1) pairs with round 1,
    -- (J-1)(J-2) pairs among rounds >= 2, plus 2 ordered (1,2) and 2(J-2) ordered (j-1,j) covariances):
    let marg_avg := (2 * (J - 1) * (t0 - c * delta) * (t0 + (p / J) * delta) +
        (J - 1) * (J - 2) * (t0 + (p / J) * delta) * (t0 + (p / J) * delta)) / (J * (J - 1))
    let cov_avg := (2 * (delta * (a0 + (1 - p) * t0 - c * gamma - c * (1 - p) * delta)) +
        2 * (J - 2) * (delta * (a0 + (1 - p) * t0 + (p / J) * gamma + (p * (1 - p) / J) * delta))) /
        (J * (J - 1))
    Eu1 = v * (t0 - c * delta) ∧
    Euj = v * (t0 + (p / J) * delta) ∧
    Cov12 = v * v * delta * (a0 + (1 - p) * t0 - c * gamma - c * (1 - p) * delta) ∧
    Cov_adj = v * v * delta * (a0 + (1 - p) * t0 + (p / J) * gamma + (p * (1 - p) / J) * delta) ∧
    marg_avg + cov_avg =
      t0 * t0 + (2 / J) * delta * (a0 + (1 - p) * t0) -
      (p * delta * ((J - 3) * delta * p + 2 * delta + 2 * gamma)) / (J * J * (J - 1)) := by
  intro v c Eu1 Euj Cov12 Cov_adj marg_avg cov_avg
  have hc_rel : p - c = p / J := by
    dsimp only [c]
    apply rat_eq_of_mul_right hJ
    have h1 : (p - (J - 1) / J * p) * J = p * J - (((J - 1) / J) * J) * p := by
      clear hJ hJ1; grind
    rw [h1, rat_div_mul_cancel hJ, rat_div_mul_cancel hJ]
    clear h1 hJ hJ1; grind
  have hEu1 : Eu1 = v * (t0 - c * delta) := by
    dsimp only [Eu1, v]
    unfold bernExp carryScore b2r
    simp only [↓reduceIte, Bool.false_eq_true]
    clear hc_rel hJ hJ1; grind
  have hEuj : Euj = v * (t0 + (p / J) * delta) := by
    have hEuj_c : Euj = v * (t0 + (p - c) * delta) := by
      dsimp only [Euj, v]
      unfold bernExp2 bernExp carryScore b2r
      simp only [↓reduceIte, Bool.false_eq_true]
      clear hEu1 hc_rel hJ hJ1; grind
    rw [hEuj_c, hc_rel]
  have hCov12 : Cov12 = v * v * delta * (a0 + (1 - p) * t0 - c * gamma - c * (1 - p) * delta) := by
    dsimp only [Cov12]
    rw [hEu1, hEuj, ← hc_rel]
    dsimp only [v]
    unfold bernExp2 bernExp carryScore b2r
    simp only [↓reduceIte, Bool.false_eq_true]
    clear hEu1 hEuj hc_rel hJ hJ1; grind
  have hCov_adj : Cov_adj =
      v * v * delta * (a0 + (1 - p) * t0 + (p / J) * gamma + (p * (1 - p) / J) * delta) := by
    have hCov_c : Cov_adj =
        v * v * delta * (a0 + (1 - p) * t0 + (p - c) * gamma + (p - c) * (1 - p) * delta) := by
      dsimp only [Cov_adj]
      rw [hEuj, ← hc_rel]
      dsimp only [v]
      unfold bernExp3 bernExp2 bernExp carryScore b2r
      simp only [↓reduceIte, Bool.false_eq_true]
      clear hCov12 hEu1 hEuj hc_rel hJ hJ1; grind
    rw [hCov_c, hc_rel]
    have hre : (p / J) * (1 - p) = p * (1 - p) / J := by
      apply rat_eq_of_mul_right hJ
      rw [rat_div_mul_cancel hJ]
      have h1 : (p / J) * (1 - p) * J = ((p / J) * J) * (1 - p) := by
        clear hCov_c hCov12 hEu1 hEuj hc_rel hJ hJ1; grind
      rw [h1, rat_div_mul_cancel hJ]
    rw [hre]
  refine ⟨hEu1, hEuj, hCov12, hCov_adj, ?_⟩
  -- Exact pair average = Eq. (carry_het_zero)
  have hJJ1 : J * (J - 1) ≠ 0 := rat_mul_ne_zero hJ hJ1
  have hJ2J1 : J * J * (J - 1) ≠ 0 := rat_mul_ne_zero (rat_mul_ne_zero hJ hJ) hJ1
  -- Clear denominators using c = (J - 1) * (p / J)
  dsimp only [marg_avg, cov_avg]
  apply rat_eq_of_mul_right hJ2J1
  let pj := p / J
  have hpjJ : pj * J = p := rat_div_mul_cancel hJ
  have hc_pj : c = (J - 1) * pj := by
    dsimp only [c, pj]
    apply rat_eq_of_mul_right hJ
    have h1 : (J - 1) / J * p * J = ((J - 1) / J * J) * p := by
      clear hpjJ hJ2J1 hJJ1 hCov_adj hCov12 hEu1 hEuj hc_rel hJ hJ1; grind
    have h2 : (J - 1) * (p / J) * J = (J - 1) * ((p / J) * J) := by
      clear h1 hpjJ hJ2J1 hJJ1 hCov_adj hCov12 hEu1 hEuj hc_rel hJ hJ1; grind
    rw [h1, h2, rat_div_mul_cancel hJ, rat_div_mul_cancel hJ]
  have hL1 : ∀ A B : Rat, (A / (J * (J - 1)) + B / (J * (J - 1))) * (J * J * (J - 1)) =
      (A + B) * J := by
    intro A B
    have hre : (A / (J * (J - 1)) + B / (J * (J - 1))) * (J * J * (J - 1)) =
        ((A / (J * (J - 1))) * (J * (J - 1)) + (B / (J * (J - 1))) * (J * (J - 1))) * J := by
      clear hc_pj hpjJ hJ2J1 hJJ1 hCov_adj hCov12 hEu1 hEuj hc_rel hJ hJ1; grind
    rw [hre, rat_div_mul_cancel hJJ1, rat_div_mul_cancel hJJ1]
  rw [hL1]
  have hR : (t0 * t0 + 2 / J * delta * (a0 + (1 - p) * t0) -
      p * delta * ((J - 3) * delta * p + 2 * delta + 2 * gamma) / (J * J * (J - 1))) *
      (J * J * (J - 1)) =
      t0 * t0 * (J * J * (J - 1)) + 2 * delta * (a0 + (1 - p) * t0) * (J * (J - 1)) -
      p * delta * ((J - 3) * delta * p + 2 * delta + 2 * gamma) := by
    have hre1 : (t0 * t0 + 2 / J * delta * (a0 + (1 - p) * t0) -
        p * delta * ((J - 3) * delta * p + 2 * delta + 2 * gamma) / (J * J * (J - 1))) *
        (J * J * (J - 1)) =
        t0 * t0 * (J * J * (J - 1)) +
        ((2 / J) * J) * delta * (a0 + (1 - p) * t0) * (J * (J - 1)) -
        (p * delta * ((J - 3) * delta * p + 2 * delta + 2 * gamma) / (J * J * (J - 1))) *
          (J * J * (J - 1)) := by
      clear hL1 hc_pj hpjJ hJ2J1 hJJ1 hCov_adj hCov12 hEu1 hEuj hc_rel hJ hJ1; grind
    rw [hre1, rat_div_mul_cancel hJ, rat_div_mul_cancel hJ2J1]
  rw [hR, hc_pj]
  have hppj : p * (1 - p) / J = pj * (1 - p) := by
    dsimp only [pj]
    apply rat_eq_of_mul_right hJ
    rw [rat_div_mul_cancel hJ]
    have h1 : (p / J) * (1 - p) * J = ((p / J) * J) * (1 - p) := by
      clear hR hL1 hc_pj hpjJ hJ2J1 hJJ1 hCov_adj hCov12 hEu1 hEuj hc_rel hJ hJ1; grind
    rw [h1, rat_div_mul_cancel hJ]
  rw [hppj]
  change (2 * (J - 1) * (t0 - (J - 1) * pj * delta) * (t0 + pj * delta) +
      (J - 1) * (J - 2) * (t0 + pj * delta) * (t0 + pj * delta) +
      (2 * (delta * (a0 + (1 - p) * t0 - (J - 1) * pj * gamma - (J - 1) * pj * (1 - p) * delta)) +
        2 * (J - 2) * (delta * (a0 + (1 - p) * t0 + pj * gamma + pj * (1 - p) * delta)))) * J =
      t0 * t0 * (J * J * (J - 1)) + 2 * delta * (a0 + (1 - p) * t0) * (J * (J - 1)) -
      p * delta * ((J - 3) * delta * p + 2 * delta + 2 * gamma)
  -- Replace p with pj * J everywhere in the pure polynomial goal!
  rw [← hpjJ]
  clear hppj hR hL1 hc_pj hpjJ hJ2J1 hJJ1 hCov_adj hCov12 hEu1 hEuj hc_rel hJ hJ1
  grind

/-- Proposition 11(b)(iii) & 11(c), Eq. (carry_het_exact): Under stationary initialization
    `D_{i,0} ~ Bernoulli(p)`:
    - Every round has identical expectation `E[u_j^*] = v t_eff`
    - Every non-adjacent pair (`|j - k| ≥ 2`, 4 independent draws) has exact unbiased expectation
      `E[u_j^* u_k^*] = v^2 t_eff^2` (Prop. 11(c) diagnostic!)
    - Every adjacent pair `(j - 1, j)` has excess covariance `Cov(u_{j-1}^*, u_j^*) = v^2 δ (a_eff + (1 - p) t_eff)`
    - Exact `J(J - 1)` pair average = Eq. (carry_het_exact):
      `t_eff^2 + (2/J) δ (a_eff + (1 - p) t_eff) = (t + p d)^2 + (2/J)(a d + p g d + (1-p) t d + p(1-p) d^2)`. -/
theorem prop11bc_stationary_and_nonadjacent_exact (J p a t g d : Rat)
    (hJ : J ≠ 0) (hJ1 : J - 1 ≠ 0) :
    let v := p * (1 - p)
    let a_eff := a + p * g
    let t_eff := t + p * d
    let Eu := bernExp2 p (fun d_prev d_curr => carryScore p p a_eff t_eff g d 0 d_prev d_curr)
    let Enonadj := bernExp4 p (fun d0 d1 d2 d3 =>
        carryScore p p a_eff t_eff g d 0 d0 d1 * carryScore p p a_eff t_eff g d 0 d2 d3)
    let Cov_adj := bernExp3 p (fun d0 d1 d2 =>
        carryScore p p a_eff t_eff g d 0 d0 d1 * carryScore p p a_eff t_eff g d 0 d1 d2) - Eu * Eu
    Eu = v * t_eff ∧
    Enonadj = v * v * (t_eff * t_eff) ∧
    Cov_adj = v * v * d * (a_eff + (1 - p) * t_eff) ∧
    t_eff * t_eff + (2 * (J - 1) / (J * (J - 1))) * (d * (a_eff + (1 - p) * t_eff)) =
      (t + p * d) * (t + p * d) +
      (2 / J) * (a * d + p * g * d + (1 - p) * t * d + p * (1 - p) * d * d) := by
  intro v a_eff t_eff Eu Enonadj Cov_adj
  have hEu : Eu = v * t_eff := by
    dsimp only [Eu, v]
    unfold bernExp2 bernExp carryScore b2r
    simp only [↓reduceIte, Bool.false_eq_true]
    clear hJ hJ1; grind
  have hEnonadj : Enonadj = v * v * (t_eff * t_eff) := by
    dsimp only [Enonadj, v]
    unfold bernExp4 bernExp3 bernExp2 bernExp carryScore b2r
    simp only [↓reduceIte, Bool.false_eq_true]
    clear hEu hJ hJ1; grind
  have hCov : Cov_adj = v * v * d * (a_eff + (1 - p) * t_eff) := by
    dsimp only [Cov_adj]
    rw [hEu]
    dsimp only [v]
    unfold bernExp3 bernExp2 bernExp carryScore b2r
    simp only [↓reduceIte, Bool.false_eq_true]
    clear hEnonadj hEu hJ hJ1; grind
  refine ⟨hEu, hEnonadj, hCov, ?_⟩
  have hJJ1 : J * (J - 1) ≠ 0 := rat_mul_ne_zero hJ hJ1
  have hfrac : (2 * (J - 1)) / (J * (J - 1)) = 2 / J := by
    apply rat_eq_of_mul_right hJJ1
    rw [rat_div_mul_cancel hJJ1, ext_div_mul_assoc hJ]
  rw [hfrac]
  dsimp only [a_eff, t_eff]
  clear hfrac hJJ1 hCov hEnonadj hEu hJ hJ1
  grind

end TheoryLean
