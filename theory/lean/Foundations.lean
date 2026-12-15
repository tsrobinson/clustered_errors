/-
  Foundations.lean
  Self-contained pure Lean 4 core (zero Mathlib, zero custom axioms)
  library for exact rational finite sums, Cauchy-Schwarz inequalities,
  and exact finite-space Bernoulli / Binomial expectations.
-/
import Std

namespace TheoryLean

/-! ### Basic Ordered-Field Helpers on `Rat` -/

theorem rat_sq_nonneg (x : Rat) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have hn : 0 ≤ -x := by grind
    have hmul : 0 ≤ (-x) * (-x) := Rat.mul_nonneg hn hn
    grind

theorem rat_inv_nonneg {x : Rat} (hx : 0 ≤ x) : 0 ≤ x⁻¹ := by
  by_cases h0 : x = 0
  · subst h0; grind
  · by_cases hinv : 0 ≤ x⁻¹
    · exact hinv
    · have hpos : 0 < x := by grind
      have hneg : 0 < -x⁻¹ := by grind
      have hmul : 0 ≤ x * (-x⁻¹) := Rat.mul_nonneg (by grind) (by grind)
      have heq : x * (-x⁻¹) = -1 := by grind
      grind

theorem rat_inv_pos {x : Rat} (hx : 0 < x) : 0 < x⁻¹ := by
  have hge : 0 ≤ x⁻¹ := rat_inv_nonneg (by grind)
  have hne : x⁻¹ ≠ 0 := by
    intro h
    have : x * x⁻¹ = 1 := by grind
    grind
  grind

theorem rat_div_nonneg {a b : Rat} (ha : 0 ≤ a) (hb : 0 ≤ b) : 0 ≤ a / b := by
  have hdiv : a / b = a * b⁻¹ := by grind
  rw [hdiv]
  exact Rat.mul_nonneg ha (rat_inv_nonneg hb)

theorem rat_div_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  have hge : 0 ≤ a / b := rat_div_nonneg (by grind) (by grind)
  have hne : a / b ≠ 0 := by
    intro h
    have : (a / b) * b = a := by grind
    grind
  grind

theorem rat_mul_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a * b := by
  have hge : 0 ≤ a * b := Rat.mul_nonneg (by grind) (by grind)
  have hne : a * b ≠ 0 := by
    intro h
    have h1 : a ≠ 0 := by grind
    have h2 : b ≠ 0 := by grind
    have : a⁻¹ * (a * b) = b := by grind
    grind
  grind

theorem rat_mul_ne_zero {a b : Rat} (ha : a ≠ 0) (hb : b ≠ 0) : a * b ≠ 0 := by
  intro h
  have : a⁻¹ * (a * b) = b := by grind
  grind

theorem rat_eq_of_mul_right {a b c : Rat} (hc : c ≠ 0) (h : a * c = b * c) : a = b := by
  have h1 : (a * c) * c⁻¹ = a := by grind
  have h2 : (b * c) * c⁻¹ = b := by grind
  grind

theorem rat_div_mul_cancel {a b : Rat} (hb : b ≠ 0) : (a / b) * b = a := by
  grind

theorem rat_max_eq_left {a b : Rat} (h : b ≤ a) : max a b = a := by
  simp only [max, Max.max]
  split <;> grind

theorem rat_max_eq_right {a b : Rat} (h : a ≤ b) : max a b = b := by
  simp only [max, Max.max]
  split <;> grind

theorem rat_le_max_right (a b : Rat) : b ≤ max a b := by
  simp only [max, Max.max]
  split <;> grind

theorem rat_le_max_left (a b : Rat) : a ≤ max a b := by
  simp only [max, Max.max]
  split <;> grind

theorem rat_le_div_iff {a b c : Rat} (hc : 0 < c) : a ≤ b / c ↔ a * c ≤ b := by
  constructor
  · intro h
    have h1 := Rat.mul_le_mul_of_nonneg_right h (show 0 ≤ c by grind)
    have h2 : (b / c) * c = b := by grind
    grind
  · intro h
    have h1 := Rat.mul_le_mul_of_nonneg_right h (rat_inv_nonneg (show 0 ≤ c by grind))
    have h2 : (a * c) * c⁻¹ = a := by grind
    have h3 : b * c⁻¹ = b / c := by grind
    grind

theorem rat_div_le_iff {a b c : Rat} (hc : 0 < c) : a / c ≤ b ↔ a ≤ b * c := by
  constructor
  · intro h
    have h1 := Rat.mul_le_mul_of_nonneg_right h (show 0 ≤ c by grind)
    have h2 : (a / c) * c = a := by grind
    grind
  · intro h
    have h1 := Rat.mul_le_mul_of_nonneg_right h (rat_inv_nonneg (show 0 ≤ c by grind))
    have h2 : a * c⁻¹ = a / c := by grind
    have h3 : (b * c) * c⁻¹ = b := by grind
    grind

theorem rat_div_le_div_of_nonneg {a b c : Rat} (hab : a ≤ b) (hc : 0 < c) :
    a / c ≤ b / c := by
  have h1 := Rat.mul_le_mul_of_nonneg_right hab (rat_inv_nonneg (show 0 ≤ c by grind))
  have h2 : a * c⁻¹ = a / c := by grind
  have h3 : b * c⁻¹ = b / c := by grind
  grind

theorem rat_natCast_nonneg (n : Nat) : (0 : Rat) ≤ (n : Rat) := by
  induction n with
  | zero => decide
  | succ k ih =>
    have h : ((k + 1 : Nat) : Rat) = (k : Rat) + 1 := by grind
    grind

theorem rat_natCast_pos {n : Nat} (hn : 0 < n) : (0 : Rat) < (n : Rat) := by
  cases n with
  | zero => omega
  | succ k =>
    have h0 : (0 : Rat) ≤ (k : Rat) := rat_natCast_nonneg k
    have h1 : ((k + 1 : Nat) : Rat) = (k : Rat) + 1 := by grind
    grind

theorem rat_natCast_ne_zero {n : Nat} (hn : n ≠ 0) : (n : Rat) ≠ 0 := by
  have h := rat_natCast_pos (Nat.pos_of_ne_zero hn)
  grind

theorem rat_natCast_le {m n : Nat} (h : m ≤ n) : (m : Rat) ≤ (n : Rat) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le h
  have hk := rat_natCast_nonneg k
  have hadd : ((m + k : Nat) : Rat) = (m : Rat) + (k : Rat) := by grind
  grind

theorem rat_natCast_sub_pos {m n : Nat} (h : m < n) : (0 : Rat) < (n : Rat) - (m : Rat) := by
  obtain ⟨k, hk⟩ := Nat.exists_eq_add_of_lt h
  have hpos : (0 : Rat) ≤ (k : Rat) := rat_natCast_nonneg k
  have hcast : (n : Rat) = (m : Rat) + 1 + (k : Rat) := by
    rw [hk]
    grind
  grind

theorem rat_vp_le_quarter (p : Rat) : p * (1 - p) ≤ 1 / 4 := by
  have h := rat_sq_nonneg (p - 1 / 2)
  grind

/-! ### Exact Finite Sums over `0 .. n-1` -/

/-- Exact rational sum `∑_{i=0}^{n-1} f i`. -/
def sumN : Nat → (Nat → Rat) → Rat
  | 0, _ => 0
  | n + 1, f => sumN n f + f n

/-- Off-diagonal double sum `∑_{j=0}^{J-1} ∑_{k=0, k≠j}^{J-1} f j k`. -/
def offDiagSum (J : Nat) (f : Nat → Nat → Rat) : Rat :=
  sumN J (fun j => sumN J (fun k => if j = k then 0 else f j k))

/-- Exact indicator `1` for `true`, `0` for `false`. -/
def b2r (b : Bool) : Rat := if b then 1 else 0

theorem b2r_sq (b : Bool) : b2r b * b2r b = b2r b := by
  cases b <;> simp [b2r]

theorem b2r_mul_one_sub (b : Bool) : b2r b * (1 - b2r b) = 0 := by
  cases b <;> simp [b2r] <;> grind

theorem sumN_zero (n : Nat) : sumN n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ k ih => simp only [sumN, ih]; grind

theorem sumN_congr {n : Nat} {f g : Nat → Rat} (h : ∀ i, i < n → f i = g i) :
    sumN n f = sumN n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumN]
    rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

theorem sumN_add (n : Nat) (f g : Nat → Rat) :
    sumN n (fun i => f i + g i) = sumN n f + sumN n g := by
  induction n with
  | zero => simp only [sumN]; grind
  | succ k ih => simp only [sumN, ih]; grind

theorem sumN_sub (n : Nat) (f g : Nat → Rat) :
    sumN n (fun i => f i - g i) = sumN n f - sumN n g := by
  induction n with
  | zero => simp only [sumN]; grind
  | succ k ih => simp only [sumN, ih]; grind

theorem sumN_neg (n : Nat) (f : Nat → Rat) :
    sumN n (fun i => -f i) = -sumN n f := by
  induction n with
  | zero => simp only [sumN]; grind
  | succ k ih => simp only [sumN, ih]; grind

theorem sumN_mul_left (n : Nat) (c : Rat) (f : Nat → Rat) :
    sumN n (fun i => c * f i) = c * sumN n f := by
  induction n with
  | zero => simp only [sumN]; grind
  | succ k ih => simp only [sumN, ih]; grind

theorem sumN_mul_right (n : Nat) (f : Nat → Rat) (c : Rat) :
    sumN n (fun i => f i * c) = sumN n f * c := by
  induction n with
  | zero => simp only [sumN]; grind
  | succ k ih => simp only [sumN, ih]; grind

theorem sumN_div (n : Nat) (f : Nat → Rat) (c : Rat) :
    sumN n (fun i => f i / c) = sumN n f / c := by
  induction n with
  | zero => simp only [sumN]; grind
  | succ k ih => simp only [sumN, ih]; grind

theorem sumN_const (n : Nat) (c : Rat) :
    sumN n (fun _ => c) = (n : Rat) * c := by
  induction n with
  | zero => simp [sumN]
  | succ k ih =>
    simp only [sumN, ih]
    have h : ((k + 1 : Nat) : Rat) = (k : Rat) + 1 := by grind
    grind

theorem sumN_swap (m n : Nat) (f : Nat → Nat → Rat) :
    sumN m (fun i => sumN n (fun j => f i j)) =
    sumN n (fun j => sumN m (fun i => f i j)) := by
  induction m with
  | zero =>
    simp only [sumN]
    symm
    exact sumN_zero n
  | succ k ih =>
    simp only [sumN, ih]
    rw [← sumN_add]

theorem sumN_nonneg {n : Nat} {f : Nat → Rat} (h : ∀ i, i < n → 0 ≤ f i) :
    0 ≤ sumN n f := by
  induction n with
  | zero => simp [sumN]
  | succ k ih =>
    simp only [sumN]
    have h1 := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    have h2 := h k (Nat.lt_succ_self k)
    grind

theorem sumN_le_sumN {n : Nat} {f g : Nat → Rat} (h : ∀ i, i < n → f i ≤ g i) :
    sumN n f ≤ sumN n g := by
  have hsub : 0 ≤ sumN n (fun i => g i - f i) :=
    sumN_nonneg (fun i hi => by have := h i hi; grind)
  rw [sumN_sub] at hsub
  grind

theorem sumN_ite_eq {n k : Nat} (hk : k < n) (f : Nat → Rat) :
    sumN n (fun i => if i = k then f i else 0) = f k := by
  induction n with
  | zero => omega
  | succ m ih =>
    simp only [sumN]
    by_cases hkm : m = k
    · subst hkm
      have hprev : sumN m (fun i => if i = m then f i else 0) = 0 := by
        rw [sumN_congr (g := fun _ => 0) (fun i hi => by simp [Nat.ne_of_lt hi])]
        exact sumN_zero m
      simp only [hprev, ↓reduceIte]; grind
    · have hlt : k < m := by omega
      simp only [hkm, ↓reduceIte, ih hlt]; grind

theorem sumN_ite_eq_symm {n k : Nat} (hk : k < n) (f : Nat → Rat) :
    sumN n (fun i => if k = i then f i else 0) = f k := by
  have h : sumN n (fun i => if k = i then f i else 0) =
      sumN n (fun i => if i = k then f i else 0) :=
    sumN_congr (fun i _ => by by_cases h : k = i <;> simp [h, eq_comm])
  rw [h]
  exact sumN_ite_eq hk f

/-- Product of two sums equals the double sum of products. -/
theorem sumN_mul_sumN (m n : Nat) (f g : Nat → Rat) :
    sumN m f * sumN n g = sumN m (fun i => sumN n (fun j => f i * g j)) := by
  rw [← sumN_mul_right]
  apply sumN_congr
  intro i _
  rw [← sumN_mul_left]

/-- Exact split of a double sum into diagonal plus off-diagonal sums. -/
theorem double_sum_eq_diag_add_offDiag (J : Nat) (f : Nat → Nat → Rat) :
    sumN J (fun j => sumN J (fun k => f j k)) =
    sumN J (fun j => f j j) + offDiagSum J f := by
  unfold offDiagSum
  rw [← sumN_add]
  apply sumN_congr
  intro j hj
  have hsplit : sumN J (fun k => f j k) =
      sumN J (fun k => (if j = k then f j k else 0) + (if j = k then 0 else f j k)) := by
    apply sumN_congr
    intro k _
    by_cases h : j = k <;> simp [h] <;> grind
  rw [hsplit, sumN_add, sumN_ite_eq_symm hj]

/-- Square of a sum equals sum of squares plus off-diagonal cross-products. -/
theorem sumN_sq_eq_diag_add_offDiag (J : Nat) (w : Nat → Rat) :
    sumN J w * sumN J w =
    sumN J (fun j => w j * w j) + offDiagSum J (fun j k => w j * w k) := by
  rw [sumN_mul_sumN, double_sum_eq_diag_add_offDiag]

/-- Off-diagonal sum when `J = 0` or `J = 1` vanishes identically. -/
theorem offDiagSum_zero (f : Nat → Nat → Rat) : offDiagSum 0 f = 0 := by
  simp [offDiagSum, sumN]

theorem offDiagSum_one (f : Nat → Nat → Rat) : offDiagSum 1 f = 0 := by
  simp only [offDiagSum, sumN, ↓reduceIte]; grind

/-- Lagrange identity for finite sums over `Rat`. -/
theorem lagrange_identity (n : Nat) (a b : Nat → Rat) :
    sumN n (fun i => sumN n (fun j => (a i * b j - a j * b i) * (a i * b j - a j * b i))) =
    2 * (sumN n (fun i => a i * a i) * sumN n (fun j => b j * b j) -
         sumN n (fun i => a i * b i) * sumN n (fun i => a i * b i)) := by
  have hexp : ∀ i j,
      (a i * b j - a j * b i) * (a i * b j - a j * b i) =
      (a i * a i) * (b j * b j) + (a j * a j) * (b i * b i) - 2 * ((a i * b i) * (a j * b j)) := by
    intro i j; grind
  have h1 : sumN n (fun i => sumN n (fun j => (a i * b j - a j * b i) * (a i * b j - a j * b i))) =
      sumN n (fun i => sumN n (fun j => (a i * a i) * (b j * b j))) +
      sumN n (fun i => sumN n (fun j => (a j * a j) * (b i * b i))) -
      2 * sumN n (fun i => sumN n (fun j => (a i * b i) * (a j * b j))) := by
    have hs1 : sumN n (fun i => sumN n (fun j => (a i * b j - a j * b i) * (a i * b j - a j * b i))) =
        sumN n (fun i =>
          sumN n (fun j => (a i * a i) * (b j * b j)) +
          sumN n (fun j => (a j * a j) * (b i * b i)) -
          2 * sumN n (fun j => (a i * b i) * (a j * b j))) := by
      apply sumN_congr
      intro i _
      rw [sumN_congr (fun j _ => hexp i j), sumN_sub, sumN_add, sumN_mul_left n 2]
    rw [hs1, sumN_sub, sumN_add, sumN_mul_left n 2]
  rw [h1]
  have hp1 : sumN n (fun i => sumN n (fun j => (a i * a i) * (b j * b j))) =
      sumN n (fun i => a i * a i) * sumN n (fun j => b j * b j) := by
    rw [← sumN_mul_sumN]
  have hp2 : sumN n (fun i => sumN n (fun j => (a j * a j) * (b i * b i))) =
      sumN n (fun i => a i * a i) * sumN n (fun j => b j * b j) := by
    rw [sumN_swap, ← sumN_mul_sumN]
  have hp3 : sumN n (fun i => sumN n (fun j => (a i * b i) * (a j * b j))) =
      sumN n (fun i => a i * b i) * sumN n (fun j => a j * b j) := by
    rw [← sumN_mul_sumN]
  rw [hp1, hp2, hp3]
  grind

/-- Finite-sum Cauchy-Schwarz inequality over `Rat`. -/
theorem cauchy_schwarz_sumN (n : Nat) (a b : Nat → Rat) :
    sumN n (fun i => a i * b i) * sumN n (fun i => a i * b i) ≤
    sumN n (fun i => a i * a i) * sumN n (fun i => b i * b i) := by
  have hnonneg : 0 ≤ sumN n (fun i => sumN n (fun j =>
      (a i * b j - a j * b i) * (a i * b j - a j * b i))) :=
    sumN_nonneg (fun i _ => sumN_nonneg (fun j _ => rat_sq_nonneg _))
  rw [lagrange_identity] at hnonneg
  grind

/-- Special case of Cauchy-Schwarz: `(∑ w_j)^2 ≤ J ∑ w_j^2`. -/
theorem sumN_sq_le_card_mul_sum_sq (J : Nat) (w : Nat → Rat) :
    sumN J w * sumN J w ≤ (J : Rat) * sumN J (fun j => w j * w j) := by
  have hcs := cauchy_schwarz_sumN J (fun _ => 1) w
  have h1 : sumN J (fun i => (1 : Rat) * w i) = sumN J w :=
    sumN_congr (fun i _ => by grind)
  have h2 : sumN J (fun _ => (1 : Rat) * 1) = (J : Rat) := by
    rw [sumN_congr (g := fun _ => (1 : Rat)) (fun _ _ => by grind), sumN_const]
    grind
  rw [h1, h2] at hcs
  exact hcs

/-! ### Exact Finite-Space Bernoulli & Binomial Expectations -/

/-- Exact expectation under a single `Bernoulli(p)` draw. -/
def bernExp (p : Rat) (f : Bool → Rat) : Rat :=
  p * f true + (1 - p) * f false

/-- Exact expectation under 2 independent `Bernoulli(p)` draws. -/
def bernExp2 (p : Rat) (f : Bool → Bool → Rat) : Rat :=
  bernExp p (fun d1 => bernExp p (fun d2 => f d1 d2))

/-- Exact expectation under 3 independent `Bernoulli(p)` draws. -/
def bernExp3 (p : Rat) (f : Bool → Bool → Bool → Rat) : Rat :=
  bernExp p (fun d1 => bernExp2 p (fun d2 d3 => f d1 d2 d3))

/-- Exact expectation under 4 independent `Bernoulli(p)` draws. -/
def bernExp4 (p : Rat) (f : Bool → Bool → Bool → Bool → Rat) : Rat :=
  bernExp p (fun d1 => bernExp3 p (fun d2 d3 d4 => f d1 d2 d3 d4))

/-- Exact expectation over `J` i.i.d. `Bernoulli(p)` draws, represented as a `List Bool` of length `J`. -/
def bernExpN : Nat → Rat → (List Bool → Rat) → Rat
  | 0, _, f => f []
  | n + 1, p, f =>
      p * bernExpN n p (fun xs => f (true :: xs)) +
      (1 - p) * bernExpN n p (fun xs => f (false :: xs))

theorem bernExpN_const (J : Nat) (p c : Rat) :
    bernExpN J p (fun _ => c) = c := by
  induction J with
  | zero => rfl
  | succ k ih =>
    simp only [bernExpN, ih]
    grind

theorem bernExpN_add (J : Nat) (p : Rat) (f g : List Bool → Rat) :
    bernExpN J p (fun xs => f xs + g xs) = bernExpN J p f + bernExpN J p g := by
  induction J generalizing f g with
  | zero => rfl
  | succ k ih =>
    simp only [bernExpN, ih]
    grind

theorem bernExpN_sub (J : Nat) (p : Rat) (f g : List Bool → Rat) :
    bernExpN J p (fun xs => f xs - g xs) = bernExpN J p f - bernExpN J p g := by
  induction J generalizing f g with
  | zero => rfl
  | succ k ih =>
    simp only [bernExpN, ih]
    grind

theorem bernExpN_mul_left (J : Nat) (p c : Rat) (f : List Bool → Rat) :
    bernExpN J p (fun xs => c * f xs) = c * bernExpN J p f := by
  induction J generalizing f with
  | zero => rfl
  | succ k ih =>
    simp only [bernExpN, ih]
    grind

/-- Count of treated rounds `K(xs) = ∑ D_j` for `xs : List Bool`. -/
def countTrue : List Bool → Rat
  | [] => 0
  | b :: xs => b2r b + countTrue xs

/-- Exact first four falling-factorial moments of `K ~ Binomial(J, p)` proved by induction on `J`. -/
theorem binomial_moment1 (J : Nat) (p : Rat) :
    bernExpN J p (fun xs => countTrue xs) = (J : Rat) * p := by
  induction J with
  | zero => simp [bernExpN, countTrue]
  | succ k ih =>
    have ht : bernExpN k p (fun xs => countTrue (true :: xs)) = 1 + (k : Rat) * p := by
      simp only [countTrue, b2r, ↓reduceIte]
      rw [bernExpN_add, bernExpN_const, ih]
    have hf : bernExpN k p (fun xs => countTrue (false :: xs)) = (k : Rat) * p := by
      simp only [countTrue, b2r, Bool.false_eq_true, ↓reduceIte]
      rw [bernExpN_add, bernExpN_const, ih]
      grind
    simp only [bernExpN, ht, hf]
    have hcast : ((k + 1 : Nat) : Rat) = (k : Rat) + 1 := by grind
    grind

theorem binomial_falling2 (J : Nat) (p : Rat) :
    bernExpN J p (fun xs => countTrue xs * (countTrue xs - 1)) =
    (J : Rat) * ((J : Rat) - 1) * (p * p) := by
  induction J with
  | zero => simp [bernExpN, countTrue]
  | succ k ih =>
    have ht : bernExpN k p (fun xs => countTrue (true :: xs) * (countTrue (true :: xs) - 1)) =
        bernExpN k p (fun xs => countTrue xs * (countTrue xs - 1) + 2 * countTrue xs) := by
      congr 1; funext xs; simp only [countTrue, b2r, ↓reduceIte]; grind
    have hf : bernExpN k p (fun xs => countTrue (false :: xs) * (countTrue (false :: xs) - 1)) =
        bernExpN k p (fun xs => countTrue xs * (countTrue xs - 1)) := by
      congr 1; funext xs; simp only [countTrue, b2r, Bool.false_eq_true, ↓reduceIte]; grind
    simp only [bernExpN, ht, hf, bernExpN_add, bernExpN_mul_left, ih, binomial_moment1]
    have hcast : ((k + 1 : Nat) : Rat) = (k : Rat) + 1 := by grind
    grind

theorem binomial_falling3 (J : Nat) (p : Rat) :
    bernExpN J p (fun xs => countTrue xs * (countTrue xs - 1) * (countTrue xs - 2)) =
    (J : Rat) * ((J : Rat) - 1) * ((J : Rat) - 2) * (p * p * p) := by
  induction J with
  | zero => simp [bernExpN, countTrue]
  | succ k ih =>
    have ht : bernExpN k p (fun xs =>
          countTrue (true :: xs) * (countTrue (true :: xs) - 1) * (countTrue (true :: xs) - 2)) =
        bernExpN k p (fun xs =>
          countTrue xs * (countTrue xs - 1) * (countTrue xs - 2) +
          3 * (countTrue xs * (countTrue xs - 1))) := by
      congr 1; funext xs; simp only [countTrue, b2r, ↓reduceIte]; grind
    have hf : bernExpN k p (fun xs =>
          countTrue (false :: xs) * (countTrue (false :: xs) - 1) * (countTrue (false :: xs) - 2)) =
        bernExpN k p (fun xs =>
          countTrue xs * (countTrue xs - 1) * (countTrue xs - 2)) := by
      congr 1; funext xs; simp only [countTrue, b2r, Bool.false_eq_true, ↓reduceIte]; grind
    simp only [bernExpN, ht, hf, bernExpN_add, bernExpN_mul_left, ih, binomial_falling2]
    have hcast : ((k + 1 : Nat) : Rat) = (k : Rat) + 1 := by grind
    grind

theorem binomial_falling4 (J : Nat) (p : Rat) :
    bernExpN J p (fun xs =>
      countTrue xs * (countTrue xs - 1) * (countTrue xs - 2) * (countTrue xs - 3)) =
    (J : Rat) * ((J : Rat) - 1) * ((J : Rat) - 2) * ((J : Rat) - 3) * (p * p * p * p) := by
  induction J with
  | zero => simp [bernExpN, countTrue]
  | succ k ih =>
    have ht : bernExpN k p (fun xs =>
          countTrue (true :: xs) * (countTrue (true :: xs) - 1) *
          (countTrue (true :: xs) - 2) * (countTrue (true :: xs) - 3)) =
        bernExpN k p (fun xs =>
          countTrue xs * (countTrue xs - 1) * (countTrue xs - 2) * (countTrue xs - 3) +
          4 * (countTrue xs * (countTrue xs - 1) * (countTrue xs - 2))) := by
      congr 1; funext xs; simp only [countTrue, b2r, ↓reduceIte]; grind
    have hf : bernExpN k p (fun xs =>
          countTrue (false :: xs) * (countTrue (false :: xs) - 1) *
          (countTrue (false :: xs) - 2) * (countTrue (false :: xs) - 3)) =
        bernExpN k p (fun xs =>
          countTrue xs * (countTrue xs - 1) * (countTrue xs - 2) * (countTrue xs - 3)) := by
      congr 1; funext xs; simp only [countTrue, b2r, Bool.false_eq_true, ↓reduceIte]; grind
    simp only [bernExpN, ht, hf, bernExpN_add, bernExpN_mul_left, ih, binomial_falling3]
    have hcast : ((k + 1 : Nat) : Rat) = (k : Rat) + 1 := by grind
    grind

/-- Raw moments `E[K^2]`, `E[K^3]`, `E[K^4]` derived directly from falling factorials. -/
theorem binomial_moment2 (J : Nat) (p : Rat) :
    bernExpN J p (fun xs => countTrue xs * countTrue xs) =
    (J : Rat) * ((J : Rat) - 1) * (p * p) + (J : Rat) * p := by
  have h : bernExpN J p (fun xs => countTrue xs * countTrue xs) =
      bernExpN J p (fun xs => countTrue xs * (countTrue xs - 1) + countTrue xs) := by
    congr 1; funext xs; grind
  rw [h, bernExpN_add, binomial_falling2, binomial_moment1]

theorem binomial_moment3 (J : Nat) (p : Rat) :
    bernExpN J p (fun xs => countTrue xs * countTrue xs * countTrue xs) =
    (J : Rat) * ((J : Rat) - 1) * ((J : Rat) - 2) * (p * p * p) +
    3 * ((J : Rat) * ((J : Rat) - 1) * (p * p)) +
    (J : Rat) * p := by
  have h : bernExpN J p (fun xs => countTrue xs * countTrue xs * countTrue xs) =
      bernExpN J p (fun xs =>
        countTrue xs * (countTrue xs - 1) * (countTrue xs - 2) +
        3 * (countTrue xs * (countTrue xs - 1)) +
        countTrue xs) := by
    congr 1; funext xs; grind
  rw [h, bernExpN_add, bernExpN_add, bernExpN_mul_left,
      binomial_falling3, binomial_falling2, binomial_moment1]

theorem binomial_moment4 (J : Nat) (p : Rat) :
    bernExpN J p (fun xs => countTrue xs * countTrue xs * countTrue xs * countTrue xs) =
    (J : Rat) * ((J : Rat) - 1) * ((J : Rat) - 2) * ((J : Rat) - 3) * (p * p * p * p) +
    6 * ((J : Rat) * ((J : Rat) - 1) * ((J : Rat) - 2) * (p * p * p)) +
    7 * ((J : Rat) * ((J : Rat) - 1) * (p * p)) +
    (J : Rat) * p := by
  have h : bernExpN J p (fun xs => countTrue xs * countTrue xs * countTrue xs * countTrue xs) =
      bernExpN J p (fun xs =>
        countTrue xs * (countTrue xs - 1) * (countTrue xs - 2) * (countTrue xs - 3) +
        6 * (countTrue xs * (countTrue xs - 1) * (countTrue xs - 2)) +
        7 * (countTrue xs * (countTrue xs - 1)) +
        countTrue xs) := by
    congr 1; funext xs; grind
  rw [h, bernExpN_add, bernExpN_add, bernExpN_add,
      bernExpN_mul_left, bernExpN_mul_left,
      binomial_falling4, binomial_falling3, binomial_falling2, binomial_moment1]

end TheoryLean
