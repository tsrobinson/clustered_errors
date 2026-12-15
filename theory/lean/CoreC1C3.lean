/-
  CoreC1C3.lean
  Formal verification of Lemma 1 and Propositions 1-3 (Claims C1-C3)
  from theory/results.tex (v1.2), including Abadie et al. (2022) Table 2
  specialization and respondent-scaled unequal-J_i sharpening C_sharp.
-/
import TheoryLean.Foundations

namespace TheoryLean

/-! ### Lemma 1(a): Exact Score Simplification and CR0 - HC0 = C -/

/-- Lemma 1(a), Eq. (wij): Exact pooled two-arm score simplification. -/
theorem lemma1a_score_simplification
    (D : Bool) (Y1 Y0 Ybar1 Ybar0 N1 N0 : Rat)
    (hN1 : N1 ≠ 0) (hN0 : N0 ≠ 0) (hN : N1 + N0 ≠ 0) :
    let nS := N1 + N0
    let Dbar := N1 / nS
    let SDD := N1 * N0 / nS
    let ehat := b2r D * (Y1 - Ybar1) + (1 - b2r D) * (Y0 - Ybar0)
    ((b2r D - Dbar) * ehat) / SDD =
    (b2r D / N1) * (Y1 - Ybar1) - ((1 - b2r D) / N0) * (Y0 - Ybar0) := by
  have hN10 : N1 * N0 ≠ 0 := rat_mul_ne_zero hN1 hN0
  cases D <;> simp only [b2r, ↓reduceIte, Bool.false_eq_true] <;> grind

/-- Unadjusted heteroskedasticity-robust variance estimator `V_HC0`. -/
def V_HC0 (N : Nat) (J : Nat → Nat) (w : Nat → Nat → Rat) : Rat :=
  sumN N (fun i => sumN (J i) (fun j => w i j * w i j))

/-- Unadjusted respondent-clustered variance estimator `V_CR0`. -/
def V_CR0 (N : Nat) (J : Nat → Nat) (w : Nat → Nat → Rat) : Rat :=
  sumN N (fun i => sumN (J i) (w i) * sumN (J i) (w i))

/-- Respondent-level off-diagonal cross-product sum `C_i = ∑_{j ≠ k} w_{ij} w_{ik}`. -/
def C_resp (Ji : Nat) (wi : Nat → Rat) : Rat :=
  offDiagSum Ji (fun j k => wi j * wi k)

/-- Global clustered-minus-robust gap `C = ∑_i C_i`. -/
def C_gap (N : Nat) (J : Nat → Nat) (w : Nat → Nat → Rat) : Rat :=
  sumN N (fun i => C_resp (J i) (w i))

/-- Lemma 1(a), Eq. (C_wij): Exact identity `V_CR0 - V_HC0 = C` for arbitrary unequal `J_i`. -/
theorem lemma1a_cr0_minus_hc0_eq_C (N : Nat) (J : Nat → Nat) (w : Nat → Nat → Rat) :
    V_CR0 N J w - V_HC0 N J w = C_gap N J w := by
  unfold V_CR0 V_HC0 C_gap C_resp
  rw [← sumN_sub]
  apply sumN_congr
  intro i _
  have h := sumN_sq_eq_diag_add_offDiag (J i) (w i)
  grind

/-! ### Lemma 1(b): Exact Finite-Population Effect ANOVA Identities -/

/-- Respondent-level mean of treatment effects `τ̄_i`. -/
def respMean (Ji : Nat) (tau : Nat → Rat) : Rat :=
  sumN Ji tau / (Ji : Rat)

/-- Respondent-level within-respondent sample variance `s²_{τ,i}` for `J_i ≥ 2`. -/
def respVarWithin (Ji : Nat) (tau : Nat → Rat) : Rat :=
  let mbar := respMean Ji tau
  sumN Ji (fun j => (tau j - mbar) * (tau j - mbar)) / ((Ji : Rat) - 1)

/-- Respondent-level cross-round effect covariance `σ²_{τ,i}` for `J_i ≥ 2`. -/
def respSigmaTau (Ji : Nat) (tau : Nat → Rat) (tau_pate : Rat) : Rat :=
  offDiagSum Ji (fun j k => (tau j - tau_pate) * (tau k - tau_pate)) /
    ((Ji : Rat) * ((Ji : Rat) - 1))

/-- Sum of within-respondent deviations vanishes identically. -/
theorem sumN_centered_zero {Ji : Nat} (hJ : 0 < Ji) (tau : Nat → Rat) :
    sumN Ji (fun j => tau j - respMean Ji tau) = 0 := by
  unfold respMean
  rw [sumN_sub, sumN_const]
  have hJne : (Ji : Rat) ≠ 0 := rat_natCast_ne_zero (by omega)
  grind

/-- Lemma 1(b), respondent-level exact ANOVA identities for arbitrary `J_i ≥ 2`. -/
theorem lemma1b_respondent_anova {Ji : Nat} (hJ : 2 ≤ Ji)
    (tau : Nat → Rat) (tau_pate : Rat) :
    let mbar := respMean Ji tau
    let ssq := respVarWithin Ji tau
    let sig := respSigmaTau Ji tau tau_pate
    let sumSq := sumN Ji (fun j => (tau j - tau_pate) * (tau j - tau_pate))
    let offSq := offDiagSum Ji (fun j k => (tau j - tau_pate) * (tau k - tau_pate))
    sumSq = (Ji : Rat) * ((mbar - tau_pate) * (mbar - tau_pate)) + ((Ji : Rat) - 1) * ssq ∧
    offSq = (Ji : Rat) * ((Ji : Rat) - 1) * ((mbar - tau_pate) * (mbar - tau_pate) - ssq / (Ji : Rat)) ∧
    sumSq / (Ji : Rat) = sig + ssq := by
  have hJne : (Ji : Rat) ≠ 0 := rat_natCast_ne_zero (by omega)
  have hJ1ne : (Ji : Rat) - 1 ≠ 0 := by
    have h2 : (2 : Rat) ≤ (Ji : Rat) := rat_natCast_le hJ
    grind
  have hJJ1 : (Ji : Rat) * ((Ji : Rat) - 1) ≠ 0 := rat_mul_ne_zero hJne hJ1ne
  have hcent : sumN Ji (fun j => tau j - respMean Ji tau) = 0 :=
    sumN_centered_zero (by omega) tau
  have hsum_eq : sumN Ji (fun j => (tau j - tau_pate) * (tau j - tau_pate)) =
      (Ji : Rat) * ((respMean Ji tau - tau_pate) * (respMean Ji tau - tau_pate)) +
      sumN Ji (fun j => (tau j - respMean Ji tau) * (tau j - respMean Ji tau)) := by
    have hexp : ∀ j,
        (tau j - tau_pate) * (tau j - tau_pate) =
        (respMean Ji tau - tau_pate) * (respMean Ji tau - tau_pate) +
        2 * (respMean Ji tau - tau_pate) * (tau j - respMean Ji tau) +
        (tau j - respMean Ji tau) * (tau j - respMean Ji tau) := by
      intro j; grind
    rw [sumN_congr (fun j _ => hexp j), sumN_add, sumN_add, sumN_const,
        sumN_mul_left Ji (2 * (respMean Ji tau - tau_pate)), hcent]
    grind
  have hssq : ((Ji : Rat) - 1) * respVarWithin Ji tau =
      sumN Ji (fun j => (tau j - respMean Ji tau) * (tau j - respMean Ji tau)) := by
    unfold respVarWithin
    grind
  have h1 : sumN Ji (fun j => (tau j - tau_pate) * (tau j - tau_pate)) =
      (Ji : Rat) * ((respMean Ji tau - tau_pate) * (respMean Ji tau - tau_pate)) +
      ((Ji : Rat) - 1) * respVarWithin Ji tau := by
    rw [hsum_eq, hssq]
  have htot : sumN Ji (fun j => tau j - tau_pate) = (Ji : Rat) * (respMean Ji tau - tau_pate) := by
    rw [sumN_sub, sumN_const]
    unfold respMean
    grind
  have hsq_split := sumN_sq_eq_diag_add_offDiag Ji (fun j => tau j - tau_pate)
  rw [htot] at hsq_split
  have h2 : offDiagSum Ji (fun j k => (tau j - tau_pate) * (tau k - tau_pate)) =
      (Ji : Rat) * ((Ji : Rat) - 1) *
      ((respMean Ji tau - tau_pate) * (respMean Ji tau - tau_pate) -
       respVarWithin Ji tau / (Ji : Rat)) := by
    grind
  have h3 : sumN Ji (fun j => (tau j - tau_pate) * (tau j - tau_pate)) / (Ji : Rat) =
      respSigmaTau Ji tau tau_pate + respVarWithin Ji tau := by
    unfold respSigmaTau
    grind
  exact ⟨h1, h2, h3⟩

/-- Lemma 1(b), Eq. (anova): Exact population-level ANOVA identities for balanced `M ≥ 1, J ≥ 2`. -/
theorem lemma1b_population_anova {M J : Nat} (hM : 1 ≤ M) (hJ : 2 ≤ J)
    (tau : Nat → Nat → Rat) (tau_pate : Rat) :
    let V_total := sumN M (fun i => sumN J (fun j =>
        (tau i j - tau_pate) * (tau i j - tau_pate))) / ((M : Rat) * (J : Rat))
    let V_taubar := sumN M (fun i =>
        (respMean J (tau i) - tau_pate) * (respMean J (tau i) - tau_pate)) / (M : Rat)
    let sbar_sq := sumN M (fun i => respVarWithin J (tau i)) / (M : Rat)
    let sigma_tau_sq := sumN M (fun i => offDiagSum J (fun j k =>
        (tau i j - tau_pate) * (tau i k - tau_pate))) /
        ((M : Rat) * (J : Rat) * ((J : Rat) - 1))
    V_total = V_taubar + (((J : Rat) - 1) / (J : Rat)) * sbar_sq ∧
    sigma_tau_sq = V_taubar - (1 / (J : Rat)) * sbar_sq ∧
    V_total = sigma_tau_sq + sbar_sq := by
  have hMne : (M : Rat) ≠ 0 := rat_natCast_ne_zero (by omega)
  have hJne : (J : Rat) ≠ 0 := rat_natCast_ne_zero (by omega)
  have hJ1ne : (J : Rat) - 1 ≠ 0 := by
    have h2 : (2 : Rat) ≤ (J : Rat) := rat_natCast_le hJ
    grind
  have hMJ : (M : Rat) * (J : Rat) ≠ 0 := rat_mul_ne_zero hMne hJne
  have hMJJ1 : (M : Rat) * (J : Rat) * ((J : Rat) - 1) ≠ 0 := rat_mul_ne_zero hMJ hJ1ne
  have hsum1 : sumN M (fun i => sumN J (fun j => (tau i j - tau_pate) * (tau i j - tau_pate))) =
      (J : Rat) * sumN M (fun i => (respMean J (tau i) - tau_pate) * (respMean J (tau i) - tau_pate)) +
      ((J : Rat) - 1) * sumN M (fun i => respVarWithin J (tau i)) := by
    have hcongr : sumN M (fun i => sumN J (fun j => (tau i j - tau_pate) * (tau i j - tau_pate))) =
        sumN M (fun i =>
          (J : Rat) * ((respMean J (tau i) - tau_pate) * (respMean J (tau i) - tau_pate)) +
          ((J : Rat) - 1) * respVarWithin J (tau i)) := by
      apply sumN_congr
      intro i _
      exact (lemma1b_respondent_anova hJ (tau i) tau_pate).1
    rw [hcongr, sumN_add, sumN_mul_left, sumN_mul_left]
  have hsum2 : sumN M (fun i => offDiagSum J (fun j k => (tau i j - tau_pate) * (tau i k - tau_pate))) =
      (J : Rat) * ((J : Rat) - 1) *
      (sumN M (fun i => (respMean J (tau i) - tau_pate) * (respMean J (tau i) - tau_pate)) -
       sumN M (fun i => respVarWithin J (tau i)) / (J : Rat)) := by
    have hcongr : sumN M (fun i => offDiagSum J (fun j k => (tau i j - tau_pate) * (tau i k - tau_pate))) =
        sumN M (fun i =>
          (J : Rat) * ((J : Rat) - 1) *
          ((respMean J (tau i) - tau_pate) * (respMean J (tau i) - tau_pate) -
           respVarWithin J (tau i) / (J : Rat))) := by
      apply sumN_congr
      intro i _
      exact (lemma1b_respondent_anova hJ (tau i) tau_pate).2.1
    rw [hcongr, sumN_mul_left, sumN_sub, sumN_div]
  refine ⟨?_, ?_, ?_⟩ <;> grind

/-! ### Proposition 1 (Claim C1): Exact Finite-Sample Expectation and Remainder -/

def deltaN (n : Rat) : Rat := n * (n - 1) * (n - 2) * (n - 3)

def kappaB1 (n m : Rat) : Rat :=
  ((m - 1) * (m * m * (n - 1) * (n - 2) - 2 * m * (n * n - n - 1) + 2 * n * (n - 1))) /
    (m * m * m * deltaN n)

def kappaB0 (n m : Rat) : Rat := kappaB1 n (n - m)

def kappaB10 (n m : Rat) : Rat :=
  -(2 * (m - 1) * (n - m - 1)) / (m * (n - m) * n * (n - 3))

def kappaW1 (n m : Rat) : Rat :=
  -(2 * (m - 1) * (n - m) * (m * n - m - n - 1)) / (m * m * m * deltaN n)

def kappaW0 (n m : Rat) : Rat := kappaW1 n (n - m)

def kappaW10 (n m : Rat) : Rat :=
  -(4 * (m - 1) * (n - m - 1)) / (m * (n - m) * n * (n - 2) * (n - 3))

def kappaS1 (n m : Rat) : Rat :=
  ((m - 1) * (m - 2) * (n - m)) / (m * m * m * deltaN n)

def kappaS0 (n m : Rat) : Rat := kappaS1 n (n - m)

def kappaS10 (n m : Rat) : Rat :=
  (2 * (m - 1) * (n - m - 1)) / (m * (n - m) * deltaN n)

private theorem rat_div_mul_assoc (a b c : Rat) (hb : b ≠ 0) : (a / b) * (b * c) = a * c := by
  grind

/-- Proposition 1(a): Exact `T_{11}(a, b)` conditional expectation from SRSWOR moments. -/
theorem prop1a_T11_exact_coeffs (n m ya yb S1 : Rat)
    (hn0 : n ≠ 0) (hn1 : n - 1 ≠ 0) (hn2 : n - 2 ≠ 0) (hn3 : n - 3 ≠ 0)
    (hm : m ≠ 0) :
    let U1 := -(ya + yb)
    let Q1 := S1 - ya * ya - yb * yb
    let EZ1 := ((m - 2) / (n - 2)) * U1
    let EZ1sq := ((m - 2) / (n - 2)) * Q1 +
                 (((m - 2) * (m - 3)) / ((n - 2) * (n - 3))) * (U1 * U1 - Q1)
    let EDelta1 := (ya + yb + EZ1) / m
    let EDelta1sq := ((ya + yb) * (ya + yb) + 2 * (ya + yb) * EZ1 + EZ1sq) / (m * m)
    let T11 := ((m * (m - 1)) / (n * (n - 1))) *
               ((ya * yb - (ya + yb) * EDelta1 + EDelta1sq) / (m * m))
    T11 = kappaB1 n m * (ya * yb) +
          (kappaW1 n m / 2) * (ya * ya + yb * yb) +
          kappaS1 n m * S1 := by
  intro U1 Q1 EZ1 EZ1sq EDelta1 EDelta1sq T11
  have hnn1 : n * (n - 1) ≠ 0 := rat_mul_ne_zero hn0 hn1
  have hn23 : (n - 2) * (n - 3) ≠ 0 := rat_mul_ne_zero hn2 hn3
  have hd : deltaN n ≠ 0 := by
    unfold deltaN
    exact rat_mul_ne_zero (rat_mul_ne_zero hnn1 hn2) hn3
  have hm2 : m * m ≠ 0 := rat_mul_ne_zero hm hm
  have hm3 : m * m * m ≠ 0 := rat_mul_ne_zero hm2 hm
  have hden : m * m * m * deltaN n ≠ 0 := rat_mul_ne_zero hm3 hd
  have hEZ1 : EZ1 * (n - 2) = (m - 2) * U1 := by
    dsimp only [EZ1]
    have : ((m - 2) / (n - 2)) * U1 * (n - 2) = ((m - 2) / (n - 2)) * (n - 2) * U1 := by grind
    rw [this, rat_div_mul_cancel hn2]
  have hEZ1sq : EZ1sq * ((n - 2) * (n - 3)) =
      (m - 2) * (n - 3) * Q1 + (m - 2) * (m - 3) * (U1 * U1 - Q1) := by
    dsimp only [EZ1sq]
    have h1 : (((m - 2) / (n - 2)) * Q1) * ((n - 2) * (n - 3)) = (m - 2) * (n - 3) * Q1 := by
      have : (((m - 2) / (n - 2)) * Q1) * ((n - 2) * (n - 3)) =
          ((m - 2) / (n - 2)) * ((n - 2) * ((n - 3) * Q1)) := by grind
      rw [this, rat_div_mul_assoc _ _ _ hn2]; grind
    have h2 : ((((m - 2) * (m - 3)) / ((n - 2) * (n - 3))) * (U1 * U1 - Q1)) * ((n - 2) * (n - 3)) =
        (m - 2) * (m - 3) * (U1 * U1 - Q1) := by
      have : ((((m - 2) * (m - 3)) / ((n - 2) * (n - 3))) * (U1 * U1 - Q1)) * ((n - 2) * (n - 3)) =
          (((m - 2) * (m - 3)) / ((n - 2) * (n - 3))) * ((n - 2) * (n - 3)) * (U1 * U1 - Q1) := by grind
      rw [this, rat_div_mul_cancel hn23]
    rw [Rat.add_mul, h1, h2]
  have hED1 : EDelta1 * (m * (n - 2)) = (ya + yb) * (n - 2) + (m - 2) * U1 := by
    have h1 : EDelta1 * m = ya + yb + EZ1 := by dsimp only [EDelta1]; exact rat_div_mul_cancel hm
    calc EDelta1 * (m * (n - 2))
        = (EDelta1 * m) * (n - 2) := by grind
      _ = (ya + yb + EZ1) * (n - 2) := by rw [h1]
      _ = (ya + yb) * (n - 2) + EZ1 * (n - 2) := by grind
      _ = (ya + yb) * (n - 2) + (m - 2) * U1 := by rw [hEZ1]
  have hED1sq : EDelta1sq * (m * m * ((n - 2) * (n - 3))) =
      (ya + yb) * (ya + yb) * ((n - 2) * (n - 3)) +
      2 * (ya + yb) * ((m - 2) * U1 * (n - 3)) +
      ((m - 2) * (n - 3) * Q1 + (m - 2) * (m - 3) * (U1 * U1 - Q1)) := by
    have h1 : EDelta1sq * (m * m) = (ya + yb) * (ya + yb) + 2 * (ya + yb) * EZ1 + EZ1sq := by
      dsimp only [EDelta1sq]; exact rat_div_mul_cancel hm2
    calc EDelta1sq * (m * m * ((n - 2) * (n - 3)))
        = (EDelta1sq * (m * m)) * ((n - 2) * (n - 3)) := by grind
      _ = ((ya + yb) * (ya + yb) + 2 * (ya + yb) * EZ1 + EZ1sq) * ((n - 2) * (n - 3)) := by rw [h1]
      _ = (ya + yb) * (ya + yb) * ((n - 2) * (n - 3)) +
          2 * (ya + yb) * ((EZ1 * (n - 2)) * (n - 3)) +
          EZ1sq * ((n - 2) * (n - 3)) := by grind
      _ = _ := by rw [hEZ1, hEZ1sq]
  have hT11 : T11 * (m * m * m * deltaN n) =
      (m - 1) * (
        m * m * (n - 2) * (n - 3) * (ya * yb) -
        m * (n - 3) * (ya + yb) * ((ya + yb) * (n - 2) + (m - 2) * U1) +
        ((ya + yb) * (ya + yb) * ((n - 2) * (n - 3)) +
         2 * (ya + yb) * ((m - 2) * U1 * (n - 3)) +
         ((m - 2) * (n - 3) * Q1 + (m - 2) * (m - 3) * (U1 * U1 - Q1)))) := by
    have hstep1 : T11 * (n * (n - 1) * (m * m)) =
        m * (m - 1) * (ya * yb - (ya + yb) * EDelta1 + EDelta1sq) := by
      dsimp only [T11]
      have hre : ((m * (m - 1)) / (n * (n - 1))) *
          ((ya * yb - (ya + yb) * EDelta1 + EDelta1sq) / (m * m)) * (n * (n - 1) * (m * m)) =
          (((m * (m - 1)) / (n * (n - 1))) * (n * (n - 1))) *
          (((ya * yb - (ya + yb) * EDelta1 + EDelta1sq) / (m * m)) * (m * m)) := by grind
      rw [hre, rat_div_mul_cancel hnn1, rat_div_mul_cancel hm2]
    have hstep2 : T11 * (m * m * m * deltaN n) * m =
        (T11 * (n * (n - 1) * (m * m))) * (m * m * ((n - 2) * (n - 3))) := by
      unfold deltaN; grind
    apply rat_eq_of_mul_right hm
    rw [hstep2, hstep1]
    have hre : m * (m - 1) * (ya * yb - (ya + yb) * EDelta1 + EDelta1sq) *
          (m * m * ((n - 2) * (n - 3))) =
        m * (m - 1) * (
          m * m * (n - 2) * (n - 3) * (ya * yb) -
          m * (n - 3) * (ya + yb) * (EDelta1 * (m * (n - 2))) +
          EDelta1sq * (m * m * ((n - 2) * (n - 3)))) := by grind
    rw [hre, hED1, hED1sq]
    clear hstep1 hstep2 hre hED1 hED1sq hEZ1 hEZ1sq
    grind
  unfold kappaB1 kappaW1 kappaS1 at *
  apply rat_eq_of_mul_right hden
  have hR :
      (((m - 1) * (m * m * (n - 1) * (n - 2) - 2 * m * (n * n - n - 1) + 2 * n * (n - 1))) /
          (m * m * m * deltaN n) * (ya * yb) +
       (-(2 * (m - 1) * (n - m) * (m * n - m - n - 1)) /
          (m * m * m * deltaN n) / 2) * (ya * ya + yb * yb) +
       ((m - 1) * (m - 2) * (n - m)) /
          (m * m * m * deltaN n) * S1) * (m * m * m * deltaN n) =
      (m - 1) * (m * m * (n - 1) * (n - 2) - 2 * m * (n * n - n - 1) + 2 * n * (n - 1)) * (ya * yb) -
      (m - 1) * (n - m) * (m * n - m - n - 1) * (ya * ya + yb * yb) +
      (m - 1) * (m - 2) * (n - m) * S1 := by
    have h1 : ∀ a b : Rat, (a / (m * m * m * deltaN n) * b) * (m * m * m * deltaN n) = a * b := by
      intro a b
      have : (a / (m * m * m * deltaN n) * b) * (m * m * m * deltaN n) =
          (a / (m * m * m * deltaN n) * (m * m * m * deltaN n)) * b := by grind
      rw [this, rat_div_mul_cancel hden]
    have h2 : ∀ a b : Rat, (a / (m * m * m * deltaN n) / 2 * b) * (m * m * m * deltaN n) = (a / 2) * b := by
      intro a b
      have : (a / (m * m * m * deltaN n) / 2 * b) * (m * m * m * deltaN n) =
          ((a / (m * m * m * deltaN n)) * (m * m * m * deltaN n)) / 2 * b := by grind
      rw [this, rat_div_mul_cancel hden]
    rw [Rat.add_mul, Rat.add_mul, h1, h2, h1]
    clear h1 h2 hT11 hED1 hED1sq hEZ1 hEZ1sq
    grind
  rw [hT11, hR]
  dsimp only [U1, Q1]
  clear hT11 hR hED1 hED1sq hEZ1 hEZ1sq hden hm3 hm2 hd hn23 hnn1
  grind

/-- Proposition 1(a): Exact `T_{10}(a, b) + T_{01}(a, b)` conditional expectation from SRSWOR moments. -/
theorem prop1a_T10_T01_exact_coeffs (n m ya1 yb1 ya0 yb0 S10 : Rat)
    (hn0 : n ≠ 0) (hn1 : n - 1 ≠ 0) (hn2 : n - 2 ≠ 0) (hn3 : n - 3 ≠ 0)
    (hm : m ≠ 0) (hm0 : n - m ≠ 0) :
    let m0 := n - m
    let U1 := -(ya1 + yb1)
    let U0 := -(ya0 + yb0)
    let Q10 := S10 - ya1 * ya0 - yb1 * yb0
    let EZ1 := ((m - 1) / (n - 2)) * U1
    let EZ0 := ((m0 - 1) / (n - 2)) * U0
    let EZ1Z0 := (((m - 1) * (m0 - 1)) / ((n - 2) * (n - 3))) * (U1 * U0 - Q10)
    let EDelta1_10 := (ya1 + EZ1) / m
    let EDelta0_10 := (yb0 + EZ0) / m0
    let EDelta1Delta0_10 := (ya1 * yb0 + ya1 * EZ0 + yb0 * EZ1 + EZ1Z0) / (m * m0)
    let T10 := -((m * m0) / (n * (n - 1))) *
               ((ya1 * yb0 - ya1 * EDelta0_10 - yb0 * EDelta1_10 + EDelta1Delta0_10) / (m * m0))
    let EDelta1_01 := (yb1 + EZ1) / m
    let EDelta0_01 := (ya0 + EZ0) / m0
    let EDelta1Delta0_01 := (yb1 * ya0 + yb1 * EZ0 + ya0 * EZ1 + EZ1Z0) / (m * m0)
    let T01 := -((m * m0) / (n * (n - 1))) *
               ((yb1 * ya0 - yb1 * EDelta0_01 - ya0 * EDelta1_01 + EDelta1Delta0_01) / (m * m0))
    T10 + T01 =
      (kappaB10 n m / 2) * (ya1 * yb0 + yb1 * ya0) +
      (kappaW10 n m / 2) * (ya1 * ya0 + yb1 * yb0) +
      kappaS10 n m * S10 := by
  intro m0 U1 U0 Q10 EZ1 EZ0 EZ1Z0 EDelta1_10 EDelta0_10 EDelta1Delta0_10 T10
    EDelta1_01 EDelta0_01 EDelta1Delta0_01 T01
  have hnn1 : n * (n - 1) ≠ 0 := rat_mul_ne_zero hn0 hn1
  have hn23 : (n - 2) * (n - 3) ≠ 0 := rat_mul_ne_zero hn2 hn3
  have hd : deltaN n ≠ 0 := by
    unfold deltaN
    exact rat_mul_ne_zero (rat_mul_ne_zero hnn1 hn2) hn3
  have hmm0 : m * m0 ≠ 0 := rat_mul_ne_zero hm hm0
  have hdB10 : m * m0 * n * (n - 3) ≠ 0 :=
    rat_mul_ne_zero (rat_mul_ne_zero hmm0 hn0) hn3
  have hdW10 : m * m0 * n * (n - 2) * (n - 3) ≠ 0 :=
    rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero hmm0 hn0) hn2) hn3
  have hden : m * m0 * deltaN n ≠ 0 := rat_mul_ne_zero hmm0 hd
  have hEZ1 : EZ1 * (n - 2) = (m - 1) * U1 := by
    dsimp only [EZ1]
    have : ((m - 1) / (n - 2)) * U1 * (n - 2) = ((m - 1) / (n - 2)) * (n - 2) * U1 := by grind
    rw [this, rat_div_mul_cancel hn2]
  have hEZ0 : EZ0 * (n - 2) = (m0 - 1) * U0 := by
    dsimp only [EZ0]
    have : ((m0 - 1) / (n - 2)) * U0 * (n - 2) = ((m0 - 1) / (n - 2)) * (n - 2) * U0 := by grind
    rw [this, rat_div_mul_cancel hn2]
  have hEZ1Z0 : EZ1Z0 * ((n - 2) * (n - 3)) = (m - 1) * (m0 - 1) * (U1 * U0 - Q10) := by
    dsimp only [EZ1Z0]
    have : (((m - 1) * (m0 - 1)) / ((n - 2) * (n - 3))) * (U1 * U0 - Q10) * ((n - 2) * (n - 3)) =
        (((m - 1) * (m0 - 1)) / ((n - 2) * (n - 3))) * ((n - 2) * (n - 3)) * (U1 * U0 - Q10) := by grind
    rw [this, rat_div_mul_cancel hn23]
  have hT_clear : ∀ (x1 x0 : Rat),
      let ED1 := (x1 + EZ1) / m
      let ED0 := (x0 + EZ0) / m0
      let ED10 := (x1 * x0 + x1 * EZ0 + x0 * EZ1 + EZ1Z0) / (m * m0)
      let Tab := -((m * m0) / (n * (n - 1))) *
                 ((x1 * x0 - x1 * ED0 - x0 * ED1 + ED10) / (m * m0))
      Tab * (m * m0 * deltaN n) =
        -(m * m0 * (n - 2) * (n - 3) * (x1 * x0) -
          m * (n - 3) * x1 * (x0 * (n - 2) + (m0 - 1) * U0) -
          m0 * (n - 3) * x0 * (x1 * (n - 2) + (m - 1) * U1) +
          x1 * x0 * ((n - 2) * (n - 3)) +
          x1 * ((m0 - 1) * U0) * (n - 3) +
          x0 * ((m - 1) * U1) * (n - 3) +
          (m - 1) * (m0 - 1) * (U1 * U0 - Q10)) := by
    intro x1 x0 ED1 ED0 ED10 Tab
    have hED1 : ED1 * (m * (n - 2)) = x1 * (n - 2) + (m - 1) * U1 := by
      have h1 : ED1 * m = x1 + EZ1 := by dsimp only [ED1]; exact rat_div_mul_cancel hm
      calc ED1 * (m * (n - 2)) = (ED1 * m) * (n - 2) := by grind
        _ = (x1 + EZ1) * (n - 2) := by rw [h1]
        _ = x1 * (n - 2) + EZ1 * (n - 2) := by grind
        _ = x1 * (n - 2) + (m - 1) * U1 := by rw [hEZ1]
    have hED0 : ED0 * (m0 * (n - 2)) = x0 * (n - 2) + (m0 - 1) * U0 := by
      have h1 : ED0 * m0 = x0 + EZ0 := by dsimp only [ED0]; exact rat_div_mul_cancel hm0
      calc ED0 * (m0 * (n - 2)) = (ED0 * m0) * (n - 2) := by grind
        _ = (x0 + EZ0) * (n - 2) := by rw [h1]
        _ = x0 * (n - 2) + EZ0 * (n - 2) := by grind
        _ = x0 * (n - 2) + (m0 - 1) * U0 := by rw [hEZ0]
    have hED10 : ED10 * (m * m0 * ((n - 2) * (n - 3))) =
        x1 * x0 * ((n - 2) * (n - 3)) + x1 * ((m0 - 1) * U0) * (n - 3) +
        x0 * ((m - 1) * U1) * (n - 3) + (m - 1) * (m0 - 1) * (U1 * U0 - Q10) := by
      have h1 : ED10 * (m * m0) = x1 * x0 + x1 * EZ0 + x0 * EZ1 + EZ1Z0 := by
        dsimp only [ED10]; exact rat_div_mul_cancel hmm0
      calc ED10 * (m * m0 * ((n - 2) * (n - 3)))
          = (ED10 * (m * m0)) * ((n - 2) * (n - 3)) := by grind
        _ = (x1 * x0 + x1 * EZ0 + x0 * EZ1 + EZ1Z0) * ((n - 2) * (n - 3)) := by rw [h1]
        _ = x1 * x0 * ((n - 2) * (n - 3)) + x1 * (EZ0 * (n - 2)) * (n - 3) +
            x0 * (EZ1 * (n - 2)) * (n - 3) + EZ1Z0 * ((n - 2) * (n - 3)) := by grind
        _ = _ := by rw [hEZ0, hEZ1, hEZ1Z0]
    have hstep1 : Tab * (n * (n - 1)) = -(x1 * x0 - x1 * ED0 - x0 * ED1 + ED10) := by
      dsimp only [Tab]
      have hre : -((m * m0) / (n * (n - 1))) *
            ((x1 * x0 - x1 * ED0 - x0 * ED1 + ED10) / (m * m0)) * (n * (n - 1)) =
          -((((m * m0) / (n * (n - 1))) * (n * (n - 1))) *
            ((x1 * x0 - x1 * ED0 - x0 * ED1 + ED10) / (m * m0))) := by grind
      rw [hre, rat_div_mul_cancel hnn1]
      have hre2 : (m * m0) * ((x1 * x0 - x1 * ED0 - x0 * ED1 + ED10) / (m * m0)) =
          ((x1 * x0 - x1 * ED0 - x0 * ED1 + ED10) / (m * m0)) * (m * m0) := by grind
      rw [hre2, rat_div_mul_cancel hmm0]
    have hstep2 : Tab * (m * m0 * deltaN n) =
        (Tab * (n * (n - 1))) * (m * m0 * ((n - 2) * (n - 3))) := by
      unfold deltaN; grind
    rw [hstep2, hstep1]
    have hre : -(x1 * x0 - x1 * ED0 - x0 * ED1 + ED10) * (m * m0 * ((n - 2) * (n - 3))) =
        -(m * m0 * (n - 2) * (n - 3) * (x1 * x0) -
          m * (n - 3) * x1 * (ED0 * (m0 * (n - 2))) -
          m0 * (n - 3) * x0 * (ED1 * (m * (n - 2))) +
          ED10 * (m * m0 * ((n - 2) * (n - 3)))) := by grind
    rw [hre, hED0, hED1, hED10]
    simp only [Rat.add_assoc]
  have hT10 := hT_clear ya1 yb0
  have hT01 := hT_clear yb1 ya0
  unfold kappaB10 kappaW10 kappaS10 at *
  apply rat_eq_of_mul_right hden
  have hR :
      ((-(2 * (m - 1) * (m0 - 1)) / (m * m0 * n * (n - 3)) / 2) * (ya1 * yb0 + yb1 * ya0) +
       (-(4 * (m - 1) * (m0 - 1)) / (m * m0 * n * (n - 2) * (n - 3)) / 2) * (ya1 * ya0 + yb1 * yb0) +
       ((2 * (m - 1) * (m0 - 1)) / (m * m0 * deltaN n)) * S10) * (m * m0 * deltaN n) =
      -((m - 1) * (m0 - 1) * (n - 1) * (n - 2)) * (ya1 * yb0 + yb1 * ya0) -
      2 * (m - 1) * (m0 - 1) * (n - 1) * (ya1 * ya0 + yb1 * yb0) +
      2 * (m - 1) * (m0 - 1) * S10 := by
    have hD1 : m * m0 * deltaN n = (m * m0 * n * (n - 3)) * ((n - 1) * (n - 2)) := by
      unfold deltaN; grind
    have hD2 : m * m0 * deltaN n = (m * m0 * n * (n - 2) * (n - 3)) * (n - 1) := by
      unfold deltaN; grind
    have hr1 : (-(2 * (m - 1) * (m0 - 1)) / (m * m0 * n * (n - 3)) / 2) * (ya1 * yb0 + yb1 * ya0) *
        (m * m0 * deltaN n) =
        -((m - 1) * (m0 - 1) * (n - 1) * (n - 2)) * (ya1 * yb0 + yb1 * ya0) := by
      rw [hD1]
      have hre : (-(2 * (m - 1) * (m0 - 1)) / (m * m0 * n * (n - 3)) / 2) * (ya1 * yb0 + yb1 * ya0) *
            ((m * m0 * n * (n - 3)) * ((n - 1) * (n - 2))) =
          ((-(2 * (m - 1) * (m0 - 1)) / (m * m0 * n * (n - 3))) *
            ((m * m0 * n * (n - 3)) * ((n - 1) * (n - 2)))) / 2 * (ya1 * yb0 + yb1 * ya0) := by grind
      rw [hre, rat_div_mul_assoc _ _ _ hdB10]; clear hre hD1 hD2; grind
    have hr2 : (-(4 * (m - 1) * (m0 - 1)) / (m * m0 * n * (n - 2) * (n - 3)) / 2) *
        (ya1 * ya0 + yb1 * yb0) * (m * m0 * deltaN n) =
        -(2 * (m - 1) * (m0 - 1) * (n - 1)) * (ya1 * ya0 + yb1 * yb0) := by
      rw [hD2]
      have hre : (-(4 * (m - 1) * (m0 - 1)) / (m * m0 * n * (n - 2) * (n - 3)) / 2) *
            (ya1 * ya0 + yb1 * yb0) * ((m * m0 * n * (n - 2) * (n - 3)) * (n - 1)) =
          ((-(4 * (m - 1) * (m0 - 1)) / (m * m0 * n * (n - 2) * (n - 3))) *
            ((m * m0 * n * (n - 2) * (n - 3)) * (n - 1))) / 2 * (ya1 * ya0 + yb1 * yb0) := by grind
      rw [hre, rat_div_mul_assoc _ _ _ hdW10]; clear hre hD1 hD2; grind
    have hr3 : ((2 * (m - 1) * (m0 - 1)) / (m * m0 * deltaN n)) * S10 * (m * m0 * deltaN n) =
        2 * (m - 1) * (m0 - 1) * S10 := by
      have hre : ((2 * (m - 1) * (m0 - 1)) / (m * m0 * deltaN n)) * S10 * (m * m0 * deltaN n) =
          (((2 * (m - 1) * (m0 - 1)) / (m * m0 * deltaN n)) * (m * m0 * deltaN n)) * S10 := by grind
      rw [hre, rat_div_mul_cancel hden]
    rw [Rat.add_mul, Rat.add_mul, hr1, hr2, hr3]
    clear hr1 hr2 hr3 hD1 hD2 hT10 hT01 hT_clear hEZ1 hEZ0 hEZ1Z0
    grind
  rw [Rat.add_mul, hT10, hT01, hR]
  dsimp only [m0, U1, U0, Q10]
  clear hT10 hT01 hT_clear hR hEZ1 hEZ0 hEZ1Z0 hden hdW10 hdB10 hmm0 hd hn23 hnn1
  grind

/-- Helper: off-diagonal sum of a constant equals `J*(J-1)*c`. -/
theorem offDiagSum_const (J : Nat) (c : Rat) :
    offDiagSum J (fun _ _ => c) = (J : Rat) * ((J : Rat) - 1) * c := by
  have h := double_sum_eq_diag_add_offDiag J (fun _ _ => c)
  rw [sumN_congr (g := fun _ => (J : Rat) * c) (fun _ _ => sumN_const J c),
      sumN_const, sumN_const] at h
  grind

/-- Helper: off-diagonal sum of `f j + f k` equals `2*(J-1)*∑ f_j`. -/
theorem offDiagSum_add_symm (J : Nat) (f : Nat → Rat) :
    offDiagSum J (fun j k => f j + f k) = 2 * ((J : Rat) - 1) * sumN J f := by
  have h := double_sum_eq_diag_add_offDiag J (fun j k => f j + f k)
  have h1 : sumN J (fun j => sumN J (fun k => f j + f k)) = 2 * (J : Rat) * sumN J f := by
    have hinner : ∀ j, j < J → sumN J (fun k => f j + f k) = (J : Rat) * f j + sumN J f := by
      intro j _
      rw [sumN_add, sumN_const]
    rw [sumN_congr hinner, sumN_add, sumN_mul_left, sumN_const]
    grind
  have h2 : sumN J (fun j => f j + f j) = 2 * sumN J f := by
    rw [sumN_add]; grind
  rw [h1, h2] at h
  grind

/-- Helper: off-diagonal sum of `f j * g k + f k * g j` equals `2 * offDiagSum (f j * g k)`. -/
theorem offDiagSum_symm_prod (J : Nat) (f g : Nat → Rat) :
    offDiagSum J (fun j k => f j * g k + f k * g j) =
    2 * offDiagSum J (fun j k => f j * g k) := by
  unfold offDiagSum
  have hsplit : sumN J (fun j => sumN J (fun k => if j = k then 0 else f j * g k + f k * g j)) =
      sumN J (fun j => sumN J (fun k => if j = k then 0 else f j * g k)) +
      sumN J (fun j => sumN J (fun k => if j = k then 0 else f k * g j)) := by
    rw [← sumN_add]
    apply sumN_congr
    intro j _
    rw [← sumN_add]
    apply sumN_congr
    intro k _
    by_cases h : j = k <;> simp [h] <;> grind
  rw [hsplit, sumN_swap J J (fun j k => if j = k then 0 else f k * g j)]
  have hswap : sumN J (fun k => sumN J (fun j => if j = k then 0 else f k * g j)) =
      sumN J (fun j => sumN J (fun k => if j = k then 0 else f j * g k)) := by
    apply sumN_congr
    intro j _
    apply sumN_congr
    intro k _
    by_cases h : k = j
    · subst h; simp
    · have hne : j ≠ k := Ne.symm h
      simp [h, hne]
  rw [hswap]
  grind

/-- Proposition 1(a), Eq. (C1_exact_m): Full ordered-pair sum over unequal `J_i`
    aggregates pair terms into `B_d, B_{10}, W_d, W_{10}, S_d, S_{10}, P_S`. -/
theorem prop1a_full_pair_sum (N : Nat) (J : Nat → Nat)
    (Y1 Y0 : Nat → Nat → Rat) (n m : Rat) :
    let B1 := sumN N (fun i => offDiagSum (J i) (fun j k => Y1 i j * Y1 i k))
    let B0 := sumN N (fun i => offDiagSum (J i) (fun j k => Y0 i j * Y0 i k))
    let B10 := sumN N (fun i => offDiagSum (J i) (fun j k => Y1 i j * Y0 i k))
    let W1 := sumN N (fun i => ((J i : Rat) - 1) * sumN (J i) (fun j => Y1 i j * Y1 i j))
    let W0 := sumN N (fun i => ((J i : Rat) - 1) * sumN (J i) (fun j => Y0 i j * Y0 i j))
    let W10 := sumN N (fun i => ((J i : Rat) - 1) * sumN (J i) (fun j => Y1 i j * Y0 i j))
    let S1 := sumN N (fun i => sumN (J i) (fun j => Y1 i j * Y1 i j))
    let S0 := sumN N (fun i => sumN (J i) (fun j => Y0 i j * Y0 i j))
    let S10 := sumN N (fun i => sumN (J i) (fun j => Y1 i j * Y0 i j))
    let PS := sumN N (fun i => (J i : Rat) * ((J i : Rat) - 1))
    sumN N (fun i => offDiagSum (J i) (fun j k =>
      (kappaB1 n m * (Y1 i j * Y1 i k) +
       (kappaW1 n m / 2) * (Y1 i j * Y1 i j + Y1 i k * Y1 i k) +
       kappaS1 n m * S1) +
      (kappaB0 n m * (Y0 i j * Y0 i k) +
       (kappaW0 n m / 2) * (Y0 i j * Y0 i j + Y0 i k * Y0 i k) +
       kappaS0 n m * S0) +
      ((kappaB10 n m / 2) * (Y1 i j * Y0 i k + Y1 i k * Y0 i j) +
       (kappaW10 n m / 2) * (Y1 i j * Y0 i j + Y1 i k * Y0 i k) +
       kappaS10 n m * S10))) =
    kappaB1 n m * B1 + kappaB0 n m * B0 + kappaB10 n m * B10 +
    kappaW1 n m * W1 + kappaW0 n m * W0 + kappaW10 n m * W10 +
    PS * (kappaS1 n m * S1 + kappaS0 n m * S0 + kappaS10 n m * S10) := by
  intro B1 B0 B10 W1 W0 W10 S1 S0 S10 PS
  have hterm : ∀ i, i < N →
      offDiagSum (J i) (fun j k =>
        (kappaB1 n m * (Y1 i j * Y1 i k) +
         (kappaW1 n m / 2) * (Y1 i j * Y1 i j + Y1 i k * Y1 i k) +
         kappaS1 n m * S1) +
        (kappaB0 n m * (Y0 i j * Y0 i k) +
         (kappaW0 n m / 2) * (Y0 i j * Y0 i j + Y0 i k * Y0 i k) +
         kappaS0 n m * S0) +
        ((kappaB10 n m / 2) * (Y1 i j * Y0 i k + Y1 i k * Y0 i j) +
         (kappaW10 n m / 2) * (Y1 i j * Y0 i j + Y1 i k * Y0 i k) +
         kappaS10 n m * S10)) =
      kappaB1 n m * offDiagSum (J i) (fun j k => Y1 i j * Y1 i k) +
      kappaB0 n m * offDiagSum (J i) (fun j k => Y0 i j * Y0 i k) +
      kappaB10 n m * offDiagSum (J i) (fun j k => Y1 i j * Y0 i k) +
      kappaW1 n m * (((J i : Rat) - 1) * sumN (J i) (fun j => Y1 i j * Y1 i j)) +
      kappaW0 n m * (((J i : Rat) - 1) * sumN (J i) (fun j => Y0 i j * Y0 i j)) +
      kappaW10 n m * (((J i : Rat) - 1) * sumN (J i) (fun j => Y1 i j * Y0 i j)) +
      ((J i : Rat) * ((J i : Rat) - 1)) * (kappaS1 n m * S1 + kappaS0 n m * S0 + kappaS10 n m * S10) := by
    intro i _
    have hoff_add : ∀ (a b : Nat → Nat → Rat),
        offDiagSum (J i) (fun j k => a j k + b j k) =
        offDiagSum (J i) a + offDiagSum (J i) b := by
      intro a b; unfold offDiagSum
      rw [← sumN_add]; apply sumN_congr; intro j _
      rw [← sumN_add]; apply sumN_congr; intro k _
      by_cases h : j = k <;> simp [h] <;> grind
    have hoff_mul : ∀ (c : Rat) (a : Nat → Nat → Rat),
        offDiagSum (J i) (fun j k => c * a j k) = c * offDiagSum (J i) a := by
      intro c a; unfold offDiagSum
      rw [← sumN_mul_left]; apply sumN_congr; intro j _
      rw [← sumN_mul_left]; apply sumN_congr; intro k _
      by_cases h : j = k <;> simp [h] <;> grind
    repeat rw [hoff_add]
    repeat rw [hoff_mul]
    rw [offDiagSum_add_symm (J i) (fun j => Y1 i j * Y1 i j),
        offDiagSum_add_symm (J i) (fun j => Y0 i j * Y0 i j),
        offDiagSum_add_symm (J i) (fun j => Y1 i j * Y0 i j),
        offDiagSum_symm_prod (J i) (Y1 i) (Y0 i),
        offDiagSum_const (J i) S1,
        offDiagSum_const (J i) S0,
        offDiagSum_const (J i) S10]
    grind
  rw [sumN_congr hterm]
  repeat rw [sumN_add]
  repeat rw [sumN_mul_left]
  rw [sumN_mul_right]

/-- Exact algebraic identity `B1 + B0 - 2*B10 = P_S * σ²_{τ, S}`. -/
theorem prop1a_B_combination_eq_P_sigma (N : Nat) (J : Nat → Nat) (Y1 Y0 : Nat → Nat → Rat) :
    sumN N (fun i => offDiagSum (J i) (fun j k => Y1 i j * Y1 i k)) +
    sumN N (fun i => offDiagSum (J i) (fun j k => Y0 i j * Y0 i k)) -
    2 * sumN N (fun i => offDiagSum (J i) (fun j k => Y1 i j * Y0 i k)) =
    sumN N (fun i => offDiagSum (J i) (fun j k => (Y1 i j - Y0 i j) * (Y1 i k - Y0 i k))) := by
  have h : ∀ i, i < N →
      offDiagSum (J i) (fun j k => (Y1 i j - Y0 i j) * (Y1 i k - Y0 i k)) =
      offDiagSum (J i) (fun j k => Y1 i j * Y1 i k) +
      offDiagSum (J i) (fun j k => Y0 i j * Y0 i k) -
      2 * offDiagSum (J i) (fun j k => Y1 i j * Y0 i k) := by
    intro i _
    have hexp : offDiagSum (J i) (fun j k => (Y1 i j - Y0 i j) * (Y1 i k - Y0 i k)) =
        offDiagSum (J i) (fun j k => Y1 i j * Y1 i k) +
        offDiagSum (J i) (fun j k => Y0 i j * Y0 i k) -
        offDiagSum (J i) (fun j k => Y1 i j * Y0 i k + Y1 i k * Y0 i j) := by
      unfold offDiagSum
      dsimp only
      rw [← sumN_add, ← sumN_sub]
      apply sumN_congr; intro j _
      rw [← sumN_add, ← sumN_sub]
      apply sumN_congr; intro k _
      by_cases hjk : j = k <;> simp [hjk] <;> grind
    rw [hexp, offDiagSum_symm_prod]
  rw [sumN_congr h, sumN_sub, sumN_add, sumN_mul_left]

/-- Proposition 1(b): Exact two-order rational expansions of all 9 coefficients at `m = p * n`,
    certifying exact cancellation of the `n^{-2}` and `n^{-3}` (or `n^{-4}`) numerator orders. -/
theorem prop1b_coeff_leading_expansion (n p : Rat)
    (hn0 : n ≠ 0) (hn1 : n - 1 ≠ 0) (hn2 : n - 2 ≠ 0) (hn3 : n - 3 ≠ 0)
    (hp : p ≠ 0) (hp1 : 1 - p ≠ 0) :
    let m := p * n
    (kappaB1 n m - (1 / (n * n) - 3 * (1 - p) / (n * n * n * p))) *
      (p * p * p * n * n * n * (n - 1) * (n - 2) * (n - 3)) =
      (9 * p * p * p - 13 * p * p + 4 * p) * n * n +
      (-27 * p * p * p + 33 * p * p - 4 * p - 2) * n +
      (18 * p * p * p - 18 * p * p - 2 * p + 2) ∧
    (kappaB10 n m - (-(2 / (n * n)) + (2 / (n * n * n)) * (1 / (p * (1 - p)) - 3))) *
      (p * (1 - p) * n * n * n * (n - 3)) =
      18 * p * p - 18 * p + 4 ∧
    (kappaW1 n m - (-(2 * (1 - p)) / (n * n * n * p))) *
      (p * p * p * n * n * n * (n - 1) * (n - 2) * (n - 3)) =
      (10 * p * p * p - 14 * p * p + 4 * p) * n * n +
      (-22 * p * p * p + 22 * p * p + 2 * p - 2) * n +
      (12 * p * p * p - 12 * p * p + 2 * p - 2) ∧
    (kappaW10 n m - (-(4 / (n * n * n)))) *
      (p * (1 - p) * n * n * n * (n - 2) * (n - 3)) =
      (20 * p * p - 20 * p + 4) * n + (-24 * p * p + 24 * p - 4) ∧
    (kappaS1 n m - ((1 - p) / (n * n * n * n * p))) *
      (p * p * p * n * n * n * n * (n - 1) * (n - 2) * (n - 3)) =
      (-6 * p * p * p + 9 * p * p - 3 * p) * n * n +
      (11 * p * p * p - 11 * p * p - 2 * p + 2) * n +
      (-6 * p * p * p + 6 * p * p) ∧
    (kappaS10 n m - (2 / (n * n * n * n))) *
      (p * (1 - p) * n * n * n * n * (n - 1) * (n - 2) * (n - 3)) =
      (-12 * p * p + 12 * p - 2) * n * n +
      (22 * p * p - 22 * p + 2) * n +
      (-12 * p * p + 12 * p) := by
  have hn2p : n * n ≠ 0 := rat_mul_ne_zero hn0 hn0
  have hn3p : n * n * n ≠ 0 := rat_mul_ne_zero hn2p hn0
  have hn4p : n * n * n * n ≠ 0 := rat_mul_ne_zero hn3p hn0
  have hpp1 : p * (1 - p) ≠ 0 := rat_mul_ne_zero hp hp1
  have hpn : p * n ≠ 0 := rat_mul_ne_zero hp hn0
  have hqpn : n - p * n ≠ 0 := by
    have h : n - p * n = (1 - p) * n := by grind
    rw [h]; exact rat_mul_ne_zero hp1 hn0
  have hd : deltaN n ≠ 0 := by
    unfold deltaN
    exact rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero hn0 hn1) hn2) hn3
  have hm3d : (p * n) * (p * n) * (p * n) * deltaN n ≠ 0 :=
    rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero hpn hpn) hpn) hd
  have h3p : n * n * n * p ≠ 0 := rat_mul_ne_zero hn3p hp
  have h4p : n * n * n * n * p ≠ 0 := rat_mul_ne_zero hn4p hp
  have hB10d : (p * n) * (n - p * n) * n * (n - 3) ≠ 0 :=
    rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero hpn hqpn) hn0) hn3
  have hW10d : (p * n) * (n - p * n) * n * (n - 2) * (n - 3) ≠ 0 :=
    rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero (rat_mul_ne_zero hpn hqpn) hn0) hn2) hn3
  have hS10d : (p * n) * (n - p * n) * deltaN n ≠ 0 :=
    rat_mul_ne_zero (rat_mul_ne_zero hpn hqpn) hd
  unfold kappaB1 kappaB10 kappaW1 kappaW10 kappaS1 kappaS10 deltaN at *
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · -- kappaB1
    apply rat_eq_of_mul_right hn0
    let D := p * p * p * n * n * n * (n - 1) * (n - 2) * (n - 3) * n
    have hD1 : D = (p * n) * (p * n) * (p * n) * (n * (n - 1) * (n - 2) * (n - 3)) := by grind
    have hD2 : D = (n * n) * (p * p * p * n * n * (n - 1) * (n - 2) * (n - 3)) := by grind
    have hD3 : D = (n * n * n * p) * (p * p * n * (n - 1) * (n - 2) * (n - 3)) := by grind
    have h1 : (((p * n - 1) * ((p * n) * (p * n) * (n - 1) * (n - 2) -
        2 * (p * n) * (n * n - n - 1) + 2 * n * (n - 1))) /
        ((p * n) * (p * n) * (p * n) * (n * (n - 1) * (n - 2) * (n - 3)))) * D =
        (p * n - 1) * ((p * n) * (p * n) * (n - 1) * (n - 2) -
        2 * (p * n) * (n * n - n - 1) + 2 * n * (n - 1)) := by
      rw [hD1, rat_div_mul_cancel hm3d]
    have h2 : (1 / (n * n)) * D = p * p * p * n * n * (n - 1) * (n - 2) * (n - 3) := by
      rw [hD2, rat_div_mul_assoc _ _ _ hn2p]; clear hD1 hD2 hD3 h1; grind
    have h3 : (3 * (1 - p) / (n * n * n * p)) * D =
        3 * (1 - p) * (p * p * n * (n - 1) * (n - 2) * (n - 3)) := by
      rw [hD3, rat_div_mul_assoc _ _ _ h3p]
    have hL : ∀ a b c : Rat, (a - (b - c)) * (p * p * p * n * n * n * (n - 1) * (n - 2) * (n - 3)) * n =
        a * D - b * D + c * D := fun a b c => by
      clear h1 h2 h3 hD1 hD2 hD3 hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd
      grind
    rw [hL, h1, h2, h3]
    clear h1 h2 h3 hL hD1 hD2 hD3 D hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd hn0 hn1 hn2 hn3 hp hp1
    grind
  · -- kappaB10
    let D := p * (1 - p) * n * n * n * (n - 3)
    have hD1 : D = (p * n) * (n - p * n) * n * (n - 3) := by grind
    have hD2 : D = (n * n) * (p * (1 - p) * n * (n - 3)) := by grind
    have h1 : (-(2 * (p * n - 1) * (n - p * n - 1)) / ((p * n) * (n - p * n) * n * (n - 3))) * D =
        -(2 * (p * n - 1) * (n - p * n - 1)) := by
      rw [hD1, rat_div_mul_cancel hB10d]
    have h2 : (-(2 / (n * n))) * D = -(2 * (p * (1 - p) * n * (n - 3))) := by
      have h2' : (2 / (n * n)) * D = 2 * (p * (1 - p) * n * (n - 3)) := by
        rw [hD2, rat_div_mul_assoc _ _ _ hn2p]
      rw [Rat.neg_mul, h2']
    have h3 : ((2 / (n * n * n)) * (1 / (p * (1 - p)) - 3)) * D =
        2 * (1 - 3 * p * (1 - p)) * (n - 3) := by
      have h3a : (2 / (n * n * n)) * (n * n * n) = 2 := rat_div_mul_cancel hn3p
      have h3b : (1 / (p * (1 - p)) - 3) * (p * (1 - p)) = 1 - 3 * p * (1 - p) := by
        have h3b1 : (1 / (p * (1 - p))) * (p * (1 - p)) = 1 := rat_div_mul_cancel hpp1
        clear h1 h2 hD1 hD2 h3a hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd
        grind
      have hre : ((2 / (n * n * n)) * (1 / (p * (1 - p)) - 3)) * D =
          ((2 / (n * n * n)) * (n * n * n)) * ((1 / (p * (1 - p)) - 3) * (p * (1 - p))) * (n - 3) := by
        clear h1 h2 hD1 hD2 h3a h3b hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd
        grind
      rw [hre, h3a, h3b]
    have hL : ∀ a b c : Rat, (a - (b + c)) * D = a * D - b * D - c * D := fun a b c => by
      clear h1 h2 h3 hD1 hD2 hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd
      grind
    rw [hL, h1, h2, h3]
    clear h1 h2 h3 hL hD1 hD2 D hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd hn0 hn1 hn2 hn3 hp hp1
    grind
  · -- kappaW1
    apply rat_eq_of_mul_right hn0
    let D := p * p * p * n * n * n * (n - 1) * (n - 2) * (n - 3) * n
    have hD1 : D = (p * n) * (p * n) * (p * n) * (n * (n - 1) * (n - 2) * (n - 3)) := by grind
    have hD2 : D = (n * n * n * p) * (p * p * n * (n - 1) * (n - 2) * (n - 3)) := by grind
    have h1 : (-(2 * (p * n - 1) * (n - p * n) * ((p * n) * n - p * n - n - 1)) /
        ((p * n) * (p * n) * (p * n) * (n * (n - 1) * (n - 2) * (n - 3)))) * D =
        -(2 * (p * n - 1) * (n - p * n) * ((p * n) * n - p * n - n - 1)) := by
      rw [hD1, rat_div_mul_cancel hm3d]
    have h2 : (-(2 * (1 - p)) / (n * n * n * p)) * D =
        -(2 * (1 - p)) * (p * p * n * (n - 1) * (n - 2) * (n - 3)) := by
      rw [hD2, rat_div_mul_assoc _ _ _ h3p]
    have hL : ∀ a b : Rat, (a - b) * (p * p * p * n * n * n * (n - 1) * (n - 2) * (n - 3)) * n =
        a * D - b * D := fun a b => by
      clear h1 h2 hD1 hD2 hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd
      grind
    rw [hL, h1, h2]
    clear h1 h2 hL hD1 hD2 D hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd hn0 hn1 hn2 hn3 hp hp1
    grind
  · -- kappaW10
    let D := p * (1 - p) * n * n * n * (n - 2) * (n - 3)
    have hD1 : D = (p * n) * (n - p * n) * n * (n - 2) * (n - 3) := by grind
    have hD2 : D = (n * n * n) * (p * (1 - p) * (n - 2) * (n - 3)) := by grind
    have h1 : (-(4 * (p * n - 1) * (n - p * n - 1)) /
        ((p * n) * (n - p * n) * n * (n - 2) * (n - 3))) * D =
        -(4 * (p * n - 1) * (n - p * n - 1)) := by
      rw [hD1, rat_div_mul_cancel hW10d]
    have h2 : (-(4 / (n * n * n))) * D = -(4 * (p * (1 - p) * (n - 2) * (n - 3))) := by
      have h2' : (4 / (n * n * n)) * D = 4 * (p * (1 - p) * (n - 2) * (n - 3)) := by
        rw [hD2, rat_div_mul_assoc _ _ _ hn3p]
      rw [Rat.neg_mul, h2']
    have hL : ∀ a b : Rat, (a - b) * D = a * D - b * D := fun a b => by
      clear h1 h2 hD1 hD2 hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd
      grind
    rw [hL, h1, h2]
    clear h1 h2 hL hD1 hD2 D hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd hn0 hn1 hn2 hn3 hp hp1
    grind
  · -- kappaS1
    let D := p * p * p * n * n * n * n * (n - 1) * (n - 2) * (n - 3)
    have hD1 : D = (p * n) * (p * n) * (p * n) * (n * (n - 1) * (n - 2) * (n - 3)) := by grind
    have hD2 : D = (n * n * n * n * p) * (p * p * (n - 1) * (n - 2) * (n - 3)) := by grind
    have h1 : (((p * n - 1) * (p * n - 2) * (n - p * n)) /
        ((p * n) * (p * n) * (p * n) * (n * (n - 1) * (n - 2) * (n - 3)))) * D =
        (p * n - 1) * (p * n - 2) * (n - p * n) := by
      rw [hD1, rat_div_mul_cancel hm3d]
    have h2 : ((1 - p) / (n * n * n * n * p)) * D =
        (1 - p) * (p * p * (n - 1) * (n - 2) * (n - 3)) := by
      rw [hD2, rat_div_mul_assoc _ _ _ h4p]
    have hL : ∀ a b : Rat, (a - b) * D = a * D - b * D := fun a b => by
      clear h1 h2 hD1 hD2 hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd
      grind
    rw [hL, h1, h2]
    clear h1 h2 hL hD1 hD2 D hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd hn0 hn1 hn2 hn3 hp hp1
    grind
  · -- kappaS10
    let D := p * (1 - p) * n * n * n * n * (n - 1) * (n - 2) * (n - 3)
    have hD1 : D = ((p * n) * (n - p * n) * (n * (n - 1) * (n - 2) * (n - 3))) * n := by grind
    have hD2 : D = (n * n * n * n) * (p * (1 - p) * (n - 1) * (n - 2) * (n - 3)) := by grind
    have h1 : ((2 * (p * n - 1) * (n - p * n - 1)) /
        ((p * n) * (n - p * n) * (n * (n - 1) * (n - 2) * (n - 3)))) * D =
        (2 * (p * n - 1) * (n - p * n - 1)) * n := by
      rw [hD1, rat_div_mul_assoc _ _ _ hS10d]
    have h2 : (2 / (n * n * n * n)) * D =
        2 * (p * (1 - p) * (n - 1) * (n - 2) * (n - 3)) := by
      rw [hD2, rat_div_mul_assoc _ _ _ hn4p]
    have hL : ∀ a b : Rat, (a - b) * D = a * D - b * D := fun a b => by
      clear h1 h2 hD1 hD2 hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd
      grind
    rw [hL, h1, h2]
    clear h1 h2 hL hD1 hD2 D hm3d hB10d hW10d hS10d h3p h4p hn2p hn3p hn4p hpp1 hpn hqpn hd hn0 hn1 hn2 hn3 hp hp1
    grind

/-- Proposition 1(b), Eq. (C1_remainder): Exact algebraic grouping of the O(n_S^-2) bias into `R_C(S)`. -/
theorem prop1b_remainder_grouping (nS PS p B1 B0 B10 W1 W0 W10 S1 S0 S10 : Rat)
    (hnS : nS ≠ 0) (hp : p ≠ 0) (hp1 : 1 - p ≠ 0) :
    let BZ := ((1 - p) / p) * B1 + (p / (1 - p)) * B0 + 2 * B10
    let WZ := ((1 - p) / p) * W1 + (p / (1 - p)) * W0 + 2 * W10
    let SZ := ((1 - p) / p) * S1 + (p / (1 - p)) * S0 + 2 * S10
    (-(3 * (1 - p)) / (nS * nS * nS * p)) * B1 +
    (-(3 * p) / (nS * nS * nS * (1 - p))) * B0 +
    ((2 / (nS * nS * nS)) * (1 / (p * (1 - p)) - 3)) * B10 +
    (-(2 * (1 - p)) / (nS * nS * nS * p)) * W1 +
    (-(2 * p) / (nS * nS * nS * (1 - p))) * W0 +
    (-(4 / (nS * nS * nS))) * W10 +
    PS * (((1 - p) / (nS * nS * nS * nS * p)) * S1 +
          (p / (nS * nS * nS * nS * (1 - p))) * S0 +
          (2 / (nS * nS * nS * nS)) * S10) =
    (1 / (nS * nS * nS)) *
      (-3 * BZ + (2 / (p * (1 - p))) * B10 - 2 * WZ + (PS / nS) * SZ) := by
  have hn2 : nS * nS ≠ 0 := rat_mul_ne_zero hnS hnS
  have hn3 : nS * nS * nS ≠ 0 := rat_mul_ne_zero hn2 hnS
  have hn4 : nS * nS * nS * nS ≠ 0 := rat_mul_ne_zero hn3 hnS
  have hpp1 : p * (1 - p) ≠ 0 := rat_mul_ne_zero hp hp1
  have h3p : nS * nS * nS * p ≠ 0 := rat_mul_ne_zero hn3 hp
  have h3q : nS * nS * nS * (1 - p) ≠ 0 := rat_mul_ne_zero hn3 hp1
  have h4p : nS * nS * nS * nS * p ≠ 0 := rat_mul_ne_zero hn4 hp
  have h4q : nS * nS * nS * nS * (1 - p) ≠ 0 := rat_mul_ne_zero hn4 hp1
  have hden : nS * nS * nS * nS * (p * (1 - p)) ≠ 0 := rat_mul_ne_zero hn4 hpp1
  apply rat_eq_of_mul_right hden
  grind

/-- Proposition 1(c), Eq. (C1_const_bias): Exact constant-effect simplification of `R_C(S)`. -/
theorem prop1c_const_effect_remainder (nS J p S0 rho : Rat)
    (hnS : nS ≠ 0) (hp : p ≠ 0) (hp1 : 1 - p ≠ 0) :
    let B0 := (J - 1) * rho * S0
    let W0 := (J - 1) * S0
    let PS := nS * (J - 1)
    let BZ := ((1 - p) / p + p / (1 - p) + 2) * B0
    let WZ := ((1 - p) / p + p / (1 - p) + 2) * W0
    let SZ := ((1 - p) / p + p / (1 - p) + 2) * S0
    (1 / (nS * nS * nS)) *
      (-3 * BZ + (2 / (p * (1 - p))) * B0 - 2 * WZ + (PS / nS) * SZ) =
    -((J - 1) * (1 + rho) * S0) / (nS * nS * nS * p * (1 - p)) := by
  have hn3 : nS * nS * nS ≠ 0 := rat_mul_ne_zero (rat_mul_ne_zero hnS hnS) hnS
  have hpp1 : p * (1 - p) ≠ 0 := rat_mul_ne_zero hp hp1
  have hden : nS * nS * nS * p * (1 - p) ≠ 0 := rat_mul_ne_zero (rat_mul_ne_zero hn3 hp) hp1
  apply rat_eq_of_mul_right hden
  grind

/-- Population Bernoulli score `u*_{ij} = (D_{ij} - p) * (D_{ij}*Ỹ_{ij}(1) + (1-D_{ij})*Ỹ_{ij}(0))`. -/
def popScore (p y1 y0 : Rat) (D : Bool) : Rat :=
  (b2r D - p) * (b2r D * y1 + (1 - b2r D) * y0)

/-- Exact first-principles Bernoulli expectations of `u*_{ij}` and `u*_{ij} u*_{ik}` (`j ≠ k`). -/
theorem prop1_bernoulli_pop_score_expectation (p y1j y0j y1k y0k : Rat) :
    bernExp p (popScore p y1j y0j) = p * (1 - p) * (y1j - y0j) ∧
    bernExp2 p (fun dj dk => popScore p y1j y0j dj * popScore p y1k y0k dk) =
      (p * (1 - p)) * (p * (1 - p)) * (y1j - y0j) * (y1k - y0k) := by
  unfold bernExp2 bernExp popScore b2r
  simp only [↓reduceIte, Bool.false_eq_true]
  constructor <;> grind

/-! ### Proposition 2 (Claim C2) & Abadie et al. (2022) Table 2 Specialization -/

/-- Proposition 2(b), Eqs. (v_q_limit) and (convex_comb): Exact normalized variance and SATE/PATE limits. -/
theorem prop2b_variance_limit_and_convex_comb
    (v_HC2 sigma_tau_sq sbar_sq J q : Rat) (hJ : J ≠ 0) :
    let V_taubar := sigma_tau_sq + sbar_sq / J
    let V_total := sigma_tau_sq + sbar_sq
    let v_q := v_HC2 - V_total + (1 - q) * J * V_taubar
    let v_1 := v_HC2 - V_total
    let v_CR0 := v_HC2 + (J - 1) * sigma_tau_sq
    v_q = v_HC2 + ((1 - q) * (J - 1) - q) * sigma_tau_sq - q * sbar_sq ∧
    v_q = q * v_1 + (1 - q) * v_CR0 := by
  constructor <;> grind

/-- Proposition 2, Table 2: Exact specialization of Abadie et al. (2022) Eq. (2)-(7), (14)
    at `p_k = 1, σ²_k = 0, n_{k,m} = J, μ_k = p, q_k = q`. -/
theorem prop2_aaiw_table2_specialization
    (sigma1_sq sigma0_sq sigma_tau_sq sbar_sq J p q : Rat)
    (hJ : J ≠ 0) :
    let p_k : Rat := 1
    let sigma_k_sq : Rat := 0
    let v_robust := sigma1_sq / p + sigma0_sq / (1 - p)
    let V_total := sigma_tau_sq + sbar_sq
    let V_taubar := sigma_tau_sq + sbar_sq / J
    let term1 := v_robust
    let term2 := -p_k * V_total
    let term3 := -p_k * sigma_k_sq * (sigma1_sq + sigma0_sq)
    let term4 := p_k * (1 - q) * J * V_taubar
    let term5 := p_k * sigma_k_sq * J * V_taubar
    let v_aaiw := term1 + term2 + term3 + term4 + term5
    let v_cluster := v_robust - p_k * V_total + p_k * J * V_taubar
    term3 = 0 ∧
    term5 = 0 ∧
    term4 = (1 - q) * (J * sigma_tau_sq + sbar_sq) ∧
    v_cluster = v_robust + (J - 1) * sigma_tau_sq ∧
    v_cluster - v_robust = (J - 1) * sigma_tau_sq ∧
    v_cluster - v_aaiw = q * (J * sigma_tau_sq + sbar_sq) ∧
    v_aaiw = v_robust + ((1 - q) * (J - 1) - q) * sigma_tau_sq - q * sbar_sq := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> grind

/-- Proposition 2(c), Eq. (C2_bias): Asymptotic conservativeness of `V(q)`. -/
theorem prop2c_V_q_conservativeness
    (v_HC2 sigma_tau_sq sbar_sq J q : Rat)
    (hq : 0 ≤ q) (hVtot : 0 ≤ sigma_tau_sq + sbar_sq) :
    let v_q := v_HC2 + ((1 - q) * (J - 1) - q) * sigma_tau_sq - q * sbar_sq
    let v_est := v_HC2 + (1 - q) * (J - 1) * sigma_tau_sq
    v_est - v_q = q * (sigma_tau_sq + sbar_sq) ∧
    0 ≤ v_est - v_q := by
  constructor
  · grind
  · have h := Rat.mul_nonneg hq hVtot
    grind

/-! ### Proposition 3 (Claim C3): Bounds, Non-Negativity, Unequal-J_i C_sharp, Conservativeness -/

/-- Respondent-scaled sharpening statistic `C_sharp = ∑_{i: J_i ≥ 2} C_i / (J_i - 1)`. -/
def C_sharp (N : Nat) (J : Nat → Nat) (w : Nat → Nat → Rat) : Rat :=
  sumN N (fun i => if 2 ≤ J i then C_resp (J i) (w i) / ((J i : Rat) - 1) else 0)

/-- Leverage-adjusted heteroskedasticity-robust variance estimator `V_HC2`. -/
def V_HC2 (N : Nat) (J : Nat → Nat) (w h : Nat → Nat → Rat) : Rat :=
  sumN N (fun i => sumN (J i) (fun j => (w i j * w i j) / (1 - h i j)))

/-- Unsharpened C2 variance estimator `V(q) = V_HC2 + (1 - q) C`. -/
def V_est_q (N : Nat) (J : Nat → Nat) (w h : Nat → Nat → Rat) (q : Rat) : Rat :=
  V_HC2 N J w h + (1 - q) * C_gap N J w

/-- Untruncated linear sharper variance estimator `V_lin(q) = V_HC2 + (1 - q) C - q C_sharp`. -/
def V_lin_q (N : Nat) (J : Nat → Nat) (w h : Nat → Nat → Rat) (q : Rat) : Rat :=
  V_HC2 N J w h + (1 - q) * C_gap N J w - q * C_sharp N J w

/-- Truncated sharper variance estimator `V_sharp(q) = V_HC2 + (1 - q) C - q max(C_sharp, 0)`. -/
def V_sharp_q (N : Nat) (J : Nat → Nat) (w h : Nat → Nat → Rat) (q : Rat) : Rat :=
  V_HC2 N J w h + (1 - q) * C_gap N J w - q * max (C_sharp N J w) 0

/-- Proposition 3(a)/(d): Respondent-level Cauchy-Schwarz bounds
    `-∑ w_{ij}^2 ≤ C_i ≤ (J_i - 1) ∑ w_{ij}^2` for every `J_i ≥ 1`. -/
theorem prop3a_respondent_CS_bounds {Ji : Nat} (wi : Nat → Rat) :
    let sumSq := sumN Ji (fun j => wi j * wi j);
    -sumSq ≤ C_resp Ji wi ∧ C_resp Ji wi ≤ ((Ji : Rat) - 1) * sumSq := by
  have hsplit : sumN Ji wi * sumN Ji wi =
      sumN Ji (fun j => wi j * wi j) + C_resp Ji wi :=
    sumN_sq_eq_diag_add_offDiag Ji wi
  have hsq : 0 ≤ sumN Ji wi * sumN Ji wi := rat_sq_nonneg _
  have hcs : sumN Ji wi * sumN Ji wi ≤ (Ji : Rat) * sumN Ji (fun j => wi j * wi j) :=
    sumN_sq_le_card_mul_sum_sq Ji wi
  constructor <;> grind

/-- Proposition 3(a), Eq. (C_CS_bounds): Global balanced bounds `-V_HC0 ≤ C ≤ (J - 1) V_HC0`. -/
theorem prop3a_global_CS_bounds (N : Nat) (J : Nat) (w : Nat → Nat → Rat) :
    -V_HC0 N (fun _ => J) w ≤ C_gap N (fun _ => J) w ∧
    C_gap N (fun _ => J) w ≤ ((J : Rat) - 1) * V_HC0 N (fun _ => J) w := by
  unfold V_HC0 C_gap
  constructor
  · rw [← sumN_neg]
    exact sumN_le_sumN (fun i _ => (prop3a_respondent_CS_bounds (w i)).1)
  · rw [← sumN_mul_left]
    exact sumN_le_sumN (fun i _ => (prop3a_respondent_CS_bounds (w i)).2)

/-- Exact identity and non-negativity of `V_HC2 - V_HC0` whenever `0 ≤ h_{ij} < 1`. -/
theorem prop3d_hc2_sub_hc0_nonneg (N : Nat) (J : Nat → Nat) (w h : Nat → Nat → Rat)
    (hh0 : ∀ i j, i < N → j < J i → 0 ≤ h i j)
    (hh1 : ∀ i j, i < N → j < J i → h i j < 1) :
    V_HC2 N J w h - V_HC0 N J w =
      sumN N (fun i => sumN (J i) (fun j => (h i j / (1 - h i j)) * (w i j * w i j))) ∧
    0 ≤ V_HC2 N J w h - V_HC0 N J w := by
  have heq : V_HC2 N J w h - V_HC0 N J w =
      sumN N (fun i => sumN (J i) (fun j => (h i j / (1 - h i j)) * (w i j * w i j))) := by
    unfold V_HC2 V_HC0
    rw [← sumN_sub]
    apply sumN_congr
    intro i hi
    rw [← sumN_sub]
    apply sumN_congr
    intro j hj
    have hlt : h i j < 1 := hh1 i j hi hj
    have hne : 1 - h i j ≠ 0 := by grind
    grind
  refine ⟨heq, ?_⟩
  rw [heq]
  apply sumN_nonneg
  intro i hi
  apply sumN_nonneg
  intro j hj
  have h0 := hh0 i j hi hj
  have h1 := hh1 i j hi hj
  exact Rat.mul_nonneg (rat_div_nonneg h0 (by grind)) (rat_sq_nonneg _)

/-- Proposition 3(d): Coefficient `α_i(q) = 1 - q - q/(J_i - 1)` lies in `[-1/(J_i - 1), 1]`
    for every `J_i ≥ 2` and `q ∈ [0, 1]`. -/
theorem prop3d_alpha_bounds {Ji : Nat} (hJ : 2 ≤ Ji) {q : Rat} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) :
    let alpha := 1 - q - q / ((Ji : Rat) - 1);
    -(1 / ((Ji : Rat) - 1)) ≤ alpha ∧ alpha ≤ 1 := by
  have hJ1pos : (0 : Rat) < (Ji : Rat) - 1 := by
    have h2 : (2 : Rat) ≤ (Ji : Rat) := rat_natCast_le hJ
    grind
  have hqdiv_nonneg : 0 ≤ q / ((Ji : Rat) - 1) := rat_div_nonneg hq0 (by grind)
  have hqdiv_le : q / ((Ji : Rat) - 1) ≤ 1 / ((Ji : Rat) - 1) :=
    rat_div_le_div_of_nonneg hq1 hJ1pos
  constructor
  · have h1 : 0 ≤ 1 - q := by grind
    have h2 : -(1 / ((Ji : Rat) - 1)) ≤ -(q / ((Ji : Rat) - 1)) := by grind
    grind
  · grind

/-- Respondent-level unequal-`J_i` sharpening inequality: for every `J_i ≥ 1` and `q ∈ [0, 1]`,
    `∑ w_{ij}^2 + (1 - q) C_i - q (C_i / (J_i - 1) if J_i ≥ 2 else 0) ≥ 0`. -/
theorem prop3d_resp_lin_nonneg {Ji : Nat} (hJ : 1 ≤ Ji) (wi : Nat → Rat)
    {q : Rat} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) :
    let sumSq := sumN Ji (fun j => wi j * wi j)
    let ci := C_resp Ji wi
    let csi := if 2 ≤ Ji then ci / ((Ji : Rat) - 1) else 0
    0 ≤ sumSq + (1 - q) * ci - q * csi := by
  intro sumSq ci csi
  have hsumSq_nonneg : 0 ≤ sumSq := sumN_nonneg (fun j _ => rat_sq_nonneg _)
  have ⟨hlo, hhi⟩ := @prop3a_respondent_CS_bounds Ji wi
  by_cases hJ2 : 2 ≤ Ji
  · have hcsi : csi = ci / ((Ji : Rat) - 1) := by simp [csi, hJ2]
    have hJ1pos : (0 : Rat) < (Ji : Rat) - 1 := by
      have h2 : (2 : Rat) ≤ (Ji : Rat) := rat_natCast_le hJ2
      grind
    have hJ1ne : (Ji : Rat) - 1 ≠ 0 := by grind
    let alpha : Rat := 1 - q - q / ((Ji : Rat) - 1)
    have hrewrite : (1 - q) * ci - q * csi = alpha * ci := by
      rw [hcsi]; grind
    have ⟨ha_lo, ha_hi⟩ := prop3d_alpha_bounds hJ2 hq0 hq1
    have hbound : -sumSq ≤ alpha * ci := by
      by_cases hci : 0 ≤ ci
      · have h1 : -(1 / ((Ji : Rat) - 1)) * ci ≤ alpha * ci :=
          Rat.mul_le_mul_of_nonneg_right ha_lo hci
        have h2 : ci / ((Ji : Rat) - 1) ≤ sumSq := by
          rw [rat_div_le_iff hJ1pos]
          grind
        have h3 : -(1 / ((Ji : Rat) - 1)) * ci = -(ci / ((Ji : Rat) - 1)) := by grind
        grind
      · have hci_neg : 0 ≤ -ci := by grind
        have h1 : alpha * (-ci) ≤ 1 * (-ci) :=
          Rat.mul_le_mul_of_nonneg_right ha_hi hci_neg
        grind
    grind
  · have hJeq1 : Ji = 1 := by omega
    subst hJeq1
    have hci0 : ci = 0 := offDiagSum_one _
    have hcsi0 : csi = 0 := by simp [csi]
    rw [hci0, hcsi0]
    grind

/-- Unequal-`J_i` `C_sharp` inequality: `V_HC0 + C - C_sharp ≥ 0` deterministically
    for arbitrary unequal `J_i ≥ 1` and arbitrary scores `w_{ij}`. -/
theorem prop3d_Vhc0_add_C_sub_Csharp_nonneg (N : Nat) (J : Nat → Nat)
    (hJ : ∀ i, i < N → 1 ≤ J i) (w : Nat → Nat → Rat) :
    0 ≤ V_HC0 N J w + C_gap N J w - C_sharp N J w := by
  unfold V_HC0 C_gap C_sharp
  rw [← sumN_add, ← sumN_sub]
  apply sumN_nonneg
  intro i hi
  have hJi := hJ i hi
  have hsumSq_nonneg : 0 ≤ sumN (J i) (fun j => w i j * w i j) :=
    sumN_nonneg (fun j _ => rat_sq_nonneg _)
  have ⟨hlo, _hhi⟩ := @prop3a_respondent_CS_bounds (J i) (w i)
  by_cases hJ2 : 2 ≤ J i
  · simp only [hJ2, ↓reduceIte]
    have h2 : (2 : Rat) ≤ (J i : Rat) := rat_natCast_le hJ2
    have hJ1pos : (0 : Rat) < (J i : Rat) - 1 := by grind
    have hJ1ne : (J i : Rat) - 1 ≠ 0 := by grind
    let ci := C_resp (J i) (w i)
    let coeff : Rat := ((J i : Rat) - 2) / ((J i : Rat) - 1)
    have hrew : ci - ci / ((J i : Rat) - 1) = coeff * ci := by grind
    have hcoeff0 : 0 ≤ coeff := rat_div_nonneg (by grind) (by grind)
    have hcoeff1 : coeff ≤ 1 := by
      rw [rat_div_le_iff hJ1pos]; grind
    have hmul : coeff * (-sumN (J i) (fun j => w i j * w i j)) ≤ coeff * ci :=
      Rat.mul_le_mul_of_nonneg_left hlo hcoeff0
    have hmul2 : coeff * sumN (J i) (fun j => w i j * w i j) ≤
        1 * sumN (J i) (fun j => w i j * w i j) :=
      Rat.mul_le_mul_of_nonneg_right hcoeff1 hsumSq_nonneg
    grind
  · have hJeq1 : J i = 1 := by omega
    simp only [hJ2, ↓reduceIte]
    have hci0 : C_resp (J i) (w i) = 0 := by rw [hJeq1]; exact offDiagSum_one _
    rw [hci0]
    grind

/-- Proposition 3(d)(i): Deterministic non-negativity of unequal-`J_i` `V_lin(q)` without flooring:
    `V_lin(q) ≥ V_HC2 - V_HC0 ≥ 0` for all `J_i ≥ 1`, `q ∈ [0, 1]`, `0 ≤ h_{ij} < 1`. -/
theorem prop3d_V_lin_nonneg (N : Nat) (J : Nat → Nat)
    (hJ : ∀ i, i < N → 1 ≤ J i) (w h : Nat → Nat → Rat)
    (hh0 : ∀ i j, i < N → j < J i → 0 ≤ h i j)
    (hh1 : ∀ i j, i < N → j < J i → h i j < 1)
    {q : Rat} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) :
    V_HC2 N J w h - V_HC0 N J w ≤ V_lin_q N J w h q ∧
    0 ≤ V_lin_q N J w h q := by
  have hlin_sum : 0 ≤ V_HC0 N J w + (1 - q) * C_gap N J w - q * C_sharp N J w := by
    unfold V_HC0 C_gap C_sharp
    rw [← sumN_mul_left, ← sumN_mul_left, ← sumN_add, ← sumN_sub]
    exact sumN_nonneg (fun i hi => prop3d_resp_lin_nonneg (hJ i hi) (w i) hq0 hq1)
  have hhc2 := (prop3d_hc2_sub_hc0_nonneg N J w h hh0 hh1).2
  unfold V_lin_q
  constructor <;> grind

/-- Proposition 3(d)(i): Deterministic non-negativity of unequal-`J_i` `V_sharp(q)` without flooring
    (including draws where `C < 0` and `C_sharp > 0` simultaneously!):
    `V_sharp(q) ≥ V_HC2 - V_HC0 ≥ 0` for all `J_i ≥ 1`, `q ∈ [0, 1]`, `0 ≤ h_{ij} < 1`. -/
theorem prop3d_V_sharp_nonneg (N : Nat) (J : Nat → Nat)
    (hJ : ∀ i, i < N → 1 ≤ J i) (w h : Nat → Nat → Rat)
    (hh0 : ∀ i j, i < N → j < J i → 0 ≤ h i j)
    (hh1 : ∀ i j, i < N → j < J i → h i j < 1)
    {q : Rat} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) :
    V_HC2 N J w h - V_HC0 N J w ≤ V_sharp_q N J w h q ∧
    0 ≤ V_sharp_q N J w h q := by
  have hhc2 := (prop3d_hc2_sub_hc0_nonneg N J w h hh0 hh1).2
  by_cases hcs : 0 ≤ C_sharp N J w
  · have hmax : max (C_sharp N J w) 0 = C_sharp N J w := rat_max_eq_left hcs
    have hlin := prop3d_V_lin_nonneg N J hJ w h hh0 hh1 hq0 hq1
    unfold V_sharp_q V_lin_q at *
    rw [hmax]
    exact hlin
  · have hmax : max (C_sharp N J w) 0 = 0 := rat_max_eq_right (by grind)
    have hC_ge : -V_HC0 N J w ≤ C_gap N J w := by
      unfold V_HC0 C_gap
      rw [← sumN_neg]
      exact sumN_le_sumN (fun i _ => (prop3a_respondent_CS_bounds (w i)).1)
    have hV0_nonneg : 0 ≤ V_HC0 N J w :=
      sumN_nonneg (fun i _ => sumN_nonneg (fun j _ => rat_sq_nonneg _))
    have h1qC : -V_HC0 N J w ≤ (1 - q) * C_gap N J w := by
      by_cases hC : 0 ≤ C_gap N J w
      · have hmul : 0 ≤ (1 - q) * C_gap N J w := Rat.mul_nonneg (by grind) hC
        grind
      · have hnegC : 0 ≤ -C_gap N J w := by grind
        have hmul : (1 - q) * (-C_gap N J w) ≤ 1 * (-C_gap N J w) :=
          Rat.mul_le_mul_of_nonneg_right (by grind) hnegC
        grind
    unfold V_sharp_q
    rw [hmax]
    constructor <;> grind

/-- Proposition 3(a): `V_sharp(q) ≤ V(q)` holds everywhere for `q ≥ 0`. -/
theorem prop3a_V_sharp_le_V_q (N : Nat) (J : Nat → Nat) (w h : Nat → Nat → Rat)
    {q : Rat} (hq0 : 0 ≤ q) :
    V_sharp_q N J w h q ≤ V_est_q N J w h q := by
  unfold V_sharp_q V_est_q
  have hmax : (0 : Rat) ≤ max (C_sharp N J w) 0 := rat_le_max_right _ _
  have hmul : 0 ≤ q * max (C_sharp N J w) 0 := Rat.mul_nonneg hq0 hmax
  grind

/-- Proposition 3(b): Exact balanced asymptotic conservativeness of `V_sharp(q)`. -/
theorem prop3b_balanced_conservativeness
    (v_HC2 sigma_tau_sq sbar_sq J q : Rat)
    (hq : 0 ≤ q) (hsbar : 0 ≤ sbar_sq) (hVtot : 0 ≤ sigma_tau_sq + sbar_sq) :
    let v_q := v_HC2 + ((1 - q) * (J - 1) - q) * sigma_tau_sq - q * sbar_sq
    let v_sharp := v_HC2 + (1 - q) * (J - 1) * sigma_tau_sq - q * max sigma_tau_sq 0
    v_sharp - v_q = q * (sigma_tau_sq - max sigma_tau_sq 0) + q * sbar_sq ∧
    0 ≤ v_sharp - v_q := by
  constructor
  · grind
  · by_cases hs : 0 ≤ sigma_tau_sq
    · rw [rat_max_eq_left hs]
      have h := Rat.mul_nonneg hq hsbar
      grind
    · rw [rat_max_eq_right (by grind)]
      have h := Rat.mul_nonneg hq hVtot
      grind

/-- Proposition 3(d)(ii): Respondent-level exact identity for unequal `J_i ≥ 2`. -/
theorem prop3d_unequal_J_respondent_identity {Ji : Nat} (hJ : 2 ≤ Ji)
    (tau : Nat → Rat) (tau_pate q : Rat) :
    let mbar_t := respMean Ji tau - tau_pate
    let sumSq := sumN Ji (fun j => (tau j - tau_pate) * (tau j - tau_pate))
    let sig_i := respSigmaTau Ji tau tau_pate
    let s_i := respVarWithin Ji tau
    (1 - q) * ((Ji : Rat) * (Ji : Rat)) * (mbar_t * mbar_t) - sumSq =
    (1 - q) * (Ji : Rat) * ((Ji : Rat) - 1) * sig_i - q * (Ji : Rat) * (sig_i + s_i) := by
  have ⟨h1, h2, h3⟩ := lemma1b_respondent_anova hJ tau tau_pate
  have hJne : (Ji : Rat) ≠ 0 := rat_natCast_ne_zero (by omega)
  have hJ1ne : (Ji : Rat) - 1 ≠ 0 := by
    have h2r : (2 : Rat) ≤ (Ji : Rat) := rat_natCast_le hJ
    grind
  have hJJ1 : (Ji : Rat) * ((Ji : Rat) - 1) ≠ 0 := rat_mul_ne_zero hJne hJ1ne
  unfold respSigmaTau at *
  grind

/-- Proposition 3(d)(ii): Full unequal-`J_i` asymptotic conservativeness algebra for
    both `V_lin(q)` and `V_sharp(q)` over arbitrary unequal `J_i ≥ 1` and `q ≥ 0`. -/
theorem prop3d_unequal_J_conservativeness (M : Nat) (J : Nat → Nat)
    (hJ : ∀ i, i < M → 1 ≤ J i)
    (tau : Nat → Nat → Rat) (tau_pate v_HC2 nM q : Rat)
    (hnM : 0 < nM) (hq : 0 ≤ q) :
    let lim_C := sumN M (fun i => if 2 ≤ J i then
        (J i : Rat) * ((J i : Rat) - 1) * respSigmaTau (J i) (tau i) tau_pate else 0) / nM
    let lim_Csharp := sumN M (fun i => if 2 ≤ J i then
        (J i : Rat) * respSigmaTau (J i) (tau i) tau_pate else 0) / nM
    let v_un := v_HC2 +
        ((1 - q) * sumN M (fun i =>
          ((J i : Rat) * (J i : Rat)) * ((respMean (J i) (tau i) - tau_pate) *
            (respMean (J i) (tau i) - tau_pate))) -
         sumN M (fun i => sumN (J i) (fun j => (tau i j - tau_pate) * (tau i j - tau_pate)))) / nM
    let v_lin := v_HC2 + (1 - q) * lim_C - q * lim_Csharp
    let v_sharp := v_HC2 + (1 - q) * lim_C - q * max lim_Csharp 0
    let excess_within := sumN M (fun i => if 2 ≤ J i then
        (J i : Rat) * respVarWithin (J i) (tau i)
      else (tau i 0 - tau_pate) * (tau i 0 - tau_pate)) / nM
    v_lin - v_un = q * excess_within ∧
    0 ≤ v_lin - v_un ∧
    v_sharp - v_un = q * (lim_Csharp - max lim_Csharp 0) + q * excess_within ∧
    0 ≤ v_sharp - v_un := by
  intro lim_C lim_Csharp v_un v_lin v_sharp excess_within
  have hnMne : nM ≠ 0 := by grind
  have hterm : ∀ i, i < M →
      ((1 - q) * (if 2 ≤ J i then (J i : Rat) * ((J i : Rat) - 1) * respSigmaTau (J i) (tau i) tau_pate else 0) -
       q * (if 2 ≤ J i then (J i : Rat) * respSigmaTau (J i) (tau i) tau_pate else 0)) -
      ((1 - q) * (((J i : Rat) * (J i : Rat)) *
          ((respMean (J i) (tau i) - tau_pate) * (respMean (J i) (tau i) - tau_pate))) -
       sumN (J i) (fun j => (tau i j - tau_pate) * (tau i j - tau_pate))) =
      q * (if 2 ≤ J i then (J i : Rat) * respVarWithin (J i) (tau i)
           else (tau i 0 - tau_pate) * (tau i 0 - tau_pate)) := by
    intro i hi
    by_cases hJ2 : 2 ≤ J i
    · simp only [hJ2, ↓reduceIte]
      have hid := prop3d_unequal_J_respondent_identity hJ2 (tau i) tau_pate q
      grind
    · have hJi1 : J i = 1 := by have := hJ i hi; omega
      simp only [hJ2, ↓reduceIte]
      rw [hJi1]
      unfold respMean
      simp only [sumN]
      have h1cast : ((1 : Nat) : Rat) = 1 := by grind
      grind
  have hsum_lin : v_lin - v_un = q * excess_within := by
    have hnum :
        ((1 - q) * sumN M (fun i => if 2 ≤ J i then
            (J i : Rat) * ((J i : Rat) - 1) * respSigmaTau (J i) (tau i) tau_pate else 0) -
         q * sumN M (fun i => if 2 ≤ J i then
            (J i : Rat) * respSigmaTau (J i) (tau i) tau_pate else 0)) -
        ((1 - q) * sumN M (fun i => ((J i : Rat) * (J i : Rat)) *
            ((respMean (J i) (tau i) - tau_pate) * (respMean (J i) (tau i) - tau_pate))) -
         sumN M (fun i => sumN (J i) (fun j => (tau i j - tau_pate) * (tau i j - tau_pate)))) =
        q * sumN M (fun i => if 2 ≤ J i then (J i : Rat) * respVarWithin (J i) (tau i)
            else (tau i 0 - tau_pate) * (tau i 0 - tau_pate)) := by
      rw [← sumN_mul_left M (1 - q), ← sumN_mul_left M q, ← sumN_mul_left M (1 - q),
          ← sumN_mul_left M q, ← sumN_sub, ← sumN_sub, ← sumN_sub]
      exact sumN_congr hterm
    grind
  have hexcess_nonneg : 0 ≤ excess_within := by
    apply rat_div_nonneg _ (by grind)
    apply sumN_nonneg
    intro i _
    by_cases hJ2 : 2 ≤ J i
    · simp only [hJ2, ↓reduceIte]
      have hJpos : (0 : Rat) ≤ (J i : Rat) := rat_natCast_nonneg _
      have hJ1pos : (0 : Rat) ≤ (J i : Rat) - 1 := by
        have h2 := rat_natCast_le hJ2; grind
      have hs_nonneg : 0 ≤ respVarWithin (J i) (tau i) := by
        unfold respVarWithin
        exact rat_div_nonneg (sumN_nonneg (fun j _ => rat_sq_nonneg _)) hJ1pos
      exact Rat.mul_nonneg hJpos hs_nonneg
    · simp only [hJ2, ↓reduceIte]
      exact rat_sq_nonneg _
  have hlin_nonneg : 0 ≤ v_lin - v_un := by
    rw [hsum_lin]
    exact Rat.mul_nonneg hq hexcess_nonneg
  have hsharp_eq : v_sharp - v_un = q * (lim_Csharp - max lim_Csharp 0) + q * excess_within := by
    grind
  have hsharp_nonneg : 0 ≤ v_sharp - v_un := by
    rw [hsharp_eq]
    by_cases hc : 0 ≤ lim_Csharp
    · rw [rat_max_eq_left hc]
      have h := Rat.mul_nonneg hq hexcess_nonneg
      grind
    · rw [rat_max_eq_right (by grind)]
      have htot_eq : lim_Csharp + excess_within =
          sumN M (fun i => sumN (J i) (fun j => (tau i j - tau_pate) * (tau i j - tau_pate))) / nM := by
        have hadd : sumN M (fun i => if 2 ≤ J i then (J i : Rat) * respSigmaTau (J i) (tau i) tau_pate else 0) +
            sumN M (fun i => if 2 ≤ J i then (J i : Rat) * respVarWithin (J i) (tau i)
                              else (tau i 0 - tau_pate) * (tau i 0 - tau_pate)) =
            sumN M (fun i => sumN (J i) (fun j => (tau i j - tau_pate) * (tau i j - tau_pate))) := by
          rw [← sumN_add]
          apply sumN_congr
          intro i hi
          by_cases hJ2 : 2 ≤ J i
          · simp only [hJ2, ↓reduceIte]
            have h3 := (lemma1b_respondent_anova hJ2 (tau i) tau_pate).2.2
            have hJne : (J i : Rat) ≠ 0 := rat_natCast_ne_zero (by omega)
            grind
          · have hJi1 : J i = 1 := by have := hJ i hi; omega
            simp only [hJ2, ↓reduceIte]
            rw [hJi1]
            simp only [sumN]
        grind
      have htot_nonneg : 0 ≤ lim_Csharp + excess_within := by
        rw [htot_eq]
        exact rat_div_nonneg
          (sumN_nonneg (fun i _ => sumN_nonneg (fun j _ => rat_sq_nonneg _)))
          (by grind)
      have h := Rat.mul_nonneg hq htot_nonneg
      grind
  exact ⟨hsum_lin, hlin_nonneg, hsharp_eq, hsharp_nonneg⟩

/-- Proposition 3(d)(ii): Verified counterexample demonstrating that naive global-ratio sharpening
    `q * (n_M / P_M) * C` is strictly anti-conservative when `J_i` correlates positively with
    `σ²_{τ,i}` (`J = (2, 2, 10, 10)`, `τ_i = (0, 0, 3, -3)`, `s²_{τ,i} = 0`, `q = 1`). -/
theorem prop3d_global_ratio_anticonservative_witness :
    let J1 : Rat := 2
    let J2 : Rat := 10
    let sig1 : Rat := 0
    let sig2 : Rat := 9
    let nM : Rat := 2 * J1 + 2 * J2
    let PM : Rat := 2 * J1 * (J1 - 1) + 2 * J2 * (J2 - 1)
    let lim_C : Rat := (2 * J1 * (J1 - 1) * sig1 + 2 * J2 * (J2 - 1) * sig2) / nM
    let lim_Csharp : Rat := (2 * J1 * sig1 + 2 * J2 * sig2) / nM
    let lim_global_ratio : Rat := (nM / PM) * lim_C
    -- At q = 1 and s^2 = 0, true sharpening target is lim_Csharp = 15/2,
    -- whereas naive global-ratio subtracts 405/46 > 15/2, yielding strict negative bias -30/23 < 0!
    lim_Csharp = 15 / 2 ∧
    lim_global_ratio = 405 / 46 ∧
    lim_Csharp - lim_global_ratio = -(30 / 23) ∧
    lim_Csharp - lim_global_ratio < 0 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> grind

end TheoryLean
