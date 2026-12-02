/-
  The Limits of Falsifiability (BioSystems 258, 105608, 2025) — Formal Layer.

  Core Lean 4 only (no Mathlib, no lake, every statement proved, no custom axioms).
  Every statement targets the published Version of Record (DOI 10.1016/j.biosystems.2025.105608)
  and the verified Version-of-Record audit correction candidates F1 and F2.

  Where a claim in the paper requires real analysis, continuous probability, or quantum Hilbert
  spaces, this file proves the honest discrete/combinatorial or exact-rational shadow and
  FORMAL.md marks the full continuous claim accordingly. Where a published claim fails to hold
  (F1, F2, and the §7.4 N-fold vs √N-fold inconsistency), the counterexample or discrepancy is
  proved explicitly here.
-/

namespace Falsifiability

universe u v w

/-! ## 0. Small core-Rat helpers -/

private theorem rat_div_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  rw [Rat.div_def]
  exact Rat.mul_pos ha (Rat.inv_pos.mpr hb)

private theorem rat_div_lt_div_of_pos {a b : Rat} (ha : 0 < a) (hab : a < b) :
    (1 : Rat) / b < (1 : Rat) / a := by
  have hb : 0 < b := by grind
  have hab_inv : a * a⁻¹ = 1 := by grind
  have hbb_inv : b * b⁻¹ = 1 := by grind
  have hpos_prod : 0 < a⁻¹ * b⁻¹ := Rat.mul_pos (Rat.inv_pos.mpr ha) (Rat.inv_pos.mpr hb)
  have hmul : a * (a⁻¹ * b⁻¹) < b * (a⁻¹ * b⁻¹) :=
    Rat.mul_lt_mul_of_pos_right hab hpos_prod
  rw [Rat.div_def, Rat.div_def]
  grind

private theorem rat_mul_le_mul_of_nonneg_left {a b c : Rat} (hab : a ≤ b) (hc : 0 ≤ c) :
    c * a ≤ c * b := by
  have h := Rat.mul_le_mul_of_nonneg_right hab hc
  grind

private theorem rat_mul_lt_mul_of_pos_left {a b c : Rat} (hab : a < b) (hc : 0 < c) :
    c * a < c * b := by
  have h := Rat.mul_lt_mul_of_pos_right hab hc
  grind

private theorem rat_div_le_of_le_mul {a b c : Rat} (hb : 0 < b) (h : a ≤ c * b) : a / b ≤ c := by
  have hinv : 0 ≤ b⁻¹ := by
    have := Rat.inv_pos.mpr hb
    grind
  have hmul := Rat.mul_le_mul_of_nonneg_right h hinv
  rw [Rat.div_def]
  grind

private theorem rat_le_mul_of_div_le {a b c : Rat} (hb : 0 < b) (h : a / b ≤ c) : a ≤ c * b := by
  have hnn : 0 ≤ b := by grind
  have hmul := Rat.mul_le_mul_of_nonneg_right h hnn
  rw [Rat.div_def] at hmul
  grind

private theorem rat_lt_mul_of_div_lt {a b c : Rat} (hb : 0 < b) (h : a / b < c) : a < c * b := by
  have hmul := Rat.mul_lt_mul_of_pos_right h hb
  rw [Rat.div_def] at hmul
  grind

private theorem rat_lt_div_of_mul_lt {a b c : Rat} (hb : 0 < b) (h : a * b < c) : a < c / b := by
  have hinv : 0 < b⁻¹ := Rat.inv_pos.mpr hb
  have hmul := Rat.mul_lt_mul_of_pos_right h hinv
  rw [Rat.div_def]
  grind

private theorem rat_div_lt_of_lt_mul {a b c : Rat} (hb : 0 < b) (h : a < c * b) : a / b < c := by
  have hinv : 0 < b⁻¹ := Rat.inv_pos.mpr hb
  have hmul := Rat.mul_lt_mul_of_pos_right h hinv
  rw [Rat.div_def]
  grind

private theorem rat_sq_nonneg (x : Rat) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Rat.mul_nonneg hx hx
  · have hneg : 0 ≤ -x := by grind
    have h := Rat.mul_nonneg hneg hneg
    grind

private theorem rat_pow_add (a : Rat) (t m : Nat) : a ^ (t + m) = a ^ t * a ^ m := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Nat.add_succ, Rat.pow_succ, Rat.pow_succ, ih]
    grind

private theorem rat_exists_nat_gt (q : Rat) : ∃ N : Nat, 1 ≤ N ∧ q < (N : Rat) := by
  let k : Int := q.floor + 1
  let N : Nat := k.natAbs + 1
  refine ⟨N, by omega, ?_⟩
  have h1 : q < (k : Rat) := Rat.lt_floor_add_one q
  have h2 : k ≤ (N : Int) := by omega
  have h3 : (k : Rat) ≤ (N : Rat) := by exact_mod_cast h2
  grind


/-! ## 1. High dimensionality and binary projection (§3.1, Eq. 1) -/

/-- Total microstate count Ω = k^n for `n` degrees of freedom each with `k` states (§3.1). -/
def microstates (k n : Nat) : Nat := k ^ n

/-- Published Eq. (1): state-space fraction Ω_preserved / Ω_total = 1 / k^n. -/
def eq1Fraction (k n : Nat) : Rat := 1 / ((k ^ n : Nat) : Rat)

/-- Auxiliary: `1 ≤ k ^ n` whenever `k ≥ 1`. -/
theorem pow_pos_of_pos (k n : Nat) (hk : 1 ≤ k) : 1 ≤ k ^ n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.pow_succ]
    exact Nat.mul_le_mul ih hk

/-- `k ^ n` strictly increases with `n` for `k ≥ 2`. -/
theorem microstates_strict_mono_n (k n : Nat) (hk : 2 ≤ k) :
    microstates k n < microstates k (n + 1) := by
  unfold microstates
  rw [Nat.pow_succ]
  have hpos : 1 ≤ k ^ n := pow_pos_of_pos k n (by omega)
  have h1 : k ^ n * 1 < k ^ n * k := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  simpa using h1

/-- `k ^ n` strictly increases with `k` for `n ≥ 1`. -/
theorem microstates_strict_mono_k (k₁ k₂ n : Nat) (hk : k₁ < k₂) (hn : 1 ≤ n) :
    microstates k₁ n < microstates k₂ n := by
  unfold microstates
  cases n with
  | zero => omega
  | succ m =>
    clear hn
    induction m with
    | zero => simpa using hk
    | succ m ih =>
      rw [Nat.pow_succ, Nat.pow_succ]
      by_cases h0 : k₁ = 0
      · subst h0
        simp only [Nat.mul_zero]
        exact Nat.mul_pos (pow_pos_of_pos k₂ (m + 1) (by omega)) (by omega)
      · have h1 : k₁ ^ (m + 1) * k₁ < k₂ ^ (m + 1) * k₁ :=
          Nat.mul_lt_mul_of_pos_right ih (Nat.pos_of_ne_zero h0)
        have h2 : k₂ ^ (m + 1) * k₁ < k₂ ^ (m + 1) * k₂ :=
          Nat.mul_lt_mul_of_pos_left hk (pow_pos_of_pos k₂ (m + 1) (by omega))
        exact Nat.lt_trans h1 h2

/-- Published Eq. (1) fraction `1 / k^n` is strictly positive for `k ≥ 1`. -/
theorem eq1Fraction_pos (k n : Nat) (hk : 1 ≤ k) : 0 < eq1Fraction k n := by
  unfold eq1Fraction
  have hpos : (0 : Rat) < ((k ^ n : Nat) : Rat) :=
    Rat.natCast_pos.mpr (pow_pos_of_pos k n hk)
  exact rat_div_pos (by grind) hpos

/-- Published Eq. (1) fraction `1 / k^n` strictly decreases as dimension `n` grows (`k ≥ 2`). -/
theorem eq1Fraction_strict_anti_n (k n : Nat) (hk : 2 ≤ k) :
    eq1Fraction k (n + 1) < eq1Fraction k n := by
  unfold eq1Fraction
  have hlt : ((k ^ n : Nat) : Rat) < ((k ^ (n + 1) : Nat) : Rat) :=
    Rat.natCast_lt_natCast.mpr (microstates_strict_mono_n k n hk)
  have hpos1 : (0 : Rat) < ((k ^ n : Nat) : Rat) :=
    Rat.natCast_pos.mpr (pow_pos_of_pos k n (by omega))
  exact rat_div_lt_div_of_pos hpos1 hlt

/-- Concrete check of §3.1 example (`n = 100, k = 10`): `Ω = 10^100` and `eq1Fraction 10 100 = 1 / 10^100`. -/
theorem eq1_example_n100_k10 :
    microstates 10 100 = 10 ^ 100 ∧ eq1Fraction 10 100 = 1 / ((10 ^ 100 : Nat) : Rat) :=
  ⟨rfl, rfl⟩

/-- Pigeonhole on binary tests: any deterministic binary map `B : Fin m → Bool` collapses at least
    two distinct microstates whenever `m ≥ 3` (cannot specify microstates individually). -/
theorem binary_test_collides (m : Nat) (hm : 3 ≤ m) (B : Fin m → Bool) :
    ∃ x y : Fin m, x ≠ y ∧ B x = B y := by
  let x0 : Fin m := ⟨0, by omega⟩
  let x1 : Fin m := ⟨1, by omega⟩
  let x2 : Fin m := ⟨2, by omega⟩
  have h01 : x0 ≠ x1 := fun h => by have := congrArg Fin.val h; simp [x0, x1] at this
  have h02 : x0 ≠ x2 := fun h => by have := congrArg Fin.val h; simp [x0, x2] at this
  have h12 : x1 ≠ x2 := fun h => by have := congrArg Fin.val h; simp [x1, x2] at this
  cases h0 : B x0 <;> cases h1 : B x1 <;> cases h2 : B x2
  · exact ⟨x0, x1, h01, by rw [h0, h1]⟩
  · exact ⟨x0, x1, h01, by rw [h0, h1]⟩
  · exact ⟨x0, x2, h02, by rw [h0, h2]⟩
  · exact ⟨x1, x2, h12, by rw [h1, h2]⟩
  · exact ⟨x1, x2, h12, by rw [h1, h2]⟩
  · exact ⟨x0, x2, h02, by rw [h0, h2]⟩
  · exact ⟨x0, x1, h01, by rw [h0, h1]⟩
  · exact ⟨x0, x1, h01, by rw [h0, h1]⟩

/-- Counting cells of a binary partition: every element falls into the `true` fiber or the
    `false` fiber, so the two fiber sizes sum to `l.length` and at least one fiber has size
    `≥ l.length / 2`. -/
theorem binary_partition_fiber_sum {α : Type u} (B : α → Bool) (l : List α) :
    (l.filter (fun x => B x)).length + (l.filter (fun x => !B x)).length = l.length := by
  induction l with
  | nil => simp
  | cons a t ih =>
    cases h : B a <;> simp [h] <;> omega

theorem binary_partition_large_fiber {α : Type u} (B : α → Bool) (l : List α) :
    l.length ≤ 2 * (l.filter (fun x => B x)).length ∨
    l.length ≤ 2 * (l.filter (fun x => !B x)).length := by
  have h := binary_partition_fiber_sum B l
  omega


/-! ## 2. Version-of-Record Audit F1: Eq. (1) is not information preserved, and high dimension alone does not preclude binary falsification -/

/-- A test/description `d` *closes* a target `target` if states indistinguishable to `d` always
    agree on `target` (zero loss of target-relevant information; exact deterministic sufficiency). -/
def Closes {X : Type u} {C : Type v} {T : Type w} (d : X → C) (target : X → T) : Prop :=
  ∀ x y, d x = d y → target x = target y

/-- **F1 quantitative discrepancy (entropy fraction vs state-count fraction at `n = 100, k = 10`).**
    For uniform `k`-ary coordinates, `H(X) = n log₂ k`, so a 1-bit statistic retains at most
    `1 / (n log₂ k)` of microstate entropy. Since `2^332 < 10^100 < 2^333`, we have
    `332 < 100 log₂ 10 < 333`, hence the entropy-fraction upper bound lies strictly in
    `(1/333, 1/332)` (≈ `0.00301`), exceeding Eq. (1)'s `10^-100` by more than 97 orders of
    magnitude. -/
theorem f1_log2_ten_to_100_bounds : 2 ^ 332 < 10 ^ 100 ∧ 10 ^ 100 < 2 ^ 333 := by
  have hlo_half : 2 ^ 166 < 10 ^ 50 := by decide
  have hlo : (2 ^ 166) * (2 ^ 166) < (10 ^ 50) * (10 ^ 50) :=
    Nat.mul_lt_mul'' hlo_half hlo_half
  have hhi_sq : (10 ^ 50) * (10 ^ 50) < 2 * ((2 ^ 166) * (2 ^ 166)) := by decide
  have hp2 : (2 ^ 166) * (2 ^ 166) = 2 ^ 332 := (Nat.pow_add 2 166 166).symm
  have hp10 : (10 ^ 50) * (10 ^ 50) = 10 ^ 100 := (Nat.pow_add 10 50 50).symm
  have hp2_333 : 2 * (2 ^ 332) = 2 ^ 333 := by
    rw [show 2 ^ 333 = 2 ^ 332 * 2 from rfl, Nat.mul_comm]
  constructor
  · rw [← hp2, ← hp10]; exact hlo
  · rw [← hp10, ← hp2_333, ← hp2]; exact hhi_sq

theorem f1_entropy_fraction_vastly_exceeds_eq1 :
    (1 : Rat) / 333 > ((10 ^ 97 : Nat) : Rat) * eq1Fraction 10 100 := by
  unfold eq1Fraction
  have h1 : (10 ^ 97 : Nat) * 333 < 10 ^ 100 := by decide
  have hpos : (0 : Rat) < ((10 ^ 100 : Nat) : Rat) :=
    Rat.natCast_pos.mpr (pow_pos_of_pos 10 100 (by omega))
  have hcast : ((10 ^ 97 : Nat) : Rat) * 333 < ((10 ^ 100 : Nat) : Rat) := by
    exact_mod_cast h1
  grind

/-- **F1 counterexample (sufficient binary statistic in arbitrarily high dimension).**
    Take microstate space `X = Bool × Fin (k ^ n)`, binary target hypothesis `Y (y, _) = y`,
    and nuisance structure of cardinality `k ^ n` (arbitrarily large). The single binary test
    `B (y, _) = y` closes `Y` with zero error (`I(Y; B) = I(Y; X) = 1 bit`), even though each
    binary fiber collapses `k ^ n` microstates. -/
def f1Target {k n : Nat} (x : Bool × Fin (k ^ n)) : Bool := x.1
def f1Test   {k n : Nat} (x : Bool × Fin (k ^ n)) : Bool := x.1

theorem f1_sufficient_binary_test_closes_target (k n : Nat) :
    Closes (f1Test (k := k) (n := n)) (f1Target (k := k) (n := n)) := by
  intro x y hxy
  exact hxy

/-- Simultaneously, the F1 binary test collapses `k ^ n` distinct microstates into each binary
    outcome cell (`true` and `false` fibers each have exact cardinality `k ^ n`). -/
theorem f1_binary_fiber_size (k n : Nat) (b : Bool) :
    ((List.finRange (k ^ n)).map (fun z => (b, z))).length = k ^ n ∧
    ∀ x ∈ (List.finRange (k ^ n)).map (fun z => (b, z)), f1Test x = b := by
  constructor
  · rw [List.length_map, List.length_finRange]
  · intro x hx
    rw [List.mem_map] at hx
    rcases hx with ⟨z, _, rfl⟩
    rfl

/-- Hence high dimension (`n` arbitrarily large, `k ≥ 2`) alone does NOT rule out an exact
    binary test for a binary hypothesis: `f1Test` closes `f1Target` while `Ω = 2 * k^n ≥ k^n`. -/
theorem f1_high_dim_alone_does_not_preclude_binary_test (k n : Nat) (hk : 2 ≤ k) :
    ∃ (X : Type) (Y : X → Bool) (B : X → Bool) (fiberTrue : List X),
      Closes B Y ∧
      fiberTrue.Nodup ∧
      fiberTrue.length = k ^ n ∧
      (∀ x ∈ fiberTrue, B x = true) ∧
      1 ≤ k ^ n := by
  refine ⟨Bool × Fin (k ^ n), f1Target, f1Test,
    (List.finRange (k ^ n)).map (fun z => (true, z)),
    f1_sufficient_binary_test_closes_target k n, ?_, ?_, ?_, pow_pos_of_pos k n (by omega)⟩
  · have hnd : (List.finRange (k ^ n)).Nodup := List.nodup_finRange (k ^ n)
    unfold List.Nodup at *
    rw [List.pairwise_map]
    exact List.Pairwise.imp (fun {a b} hab heq => hab (Prod.mk.inj heq).2) hnd
  · rw [List.length_map, List.length_finRange]
  · intro x hx
    rw [List.mem_map] at hx
    rcases hx with ⟨z, _, rfl⟩
    rfl

/-- **Positive counterpart to F1 (when low-dimensional projections DO lose target information,
    §§3.1 & 8.2.3).** `parity` of `n` bits changes when any single coordinate flips, so no
    observation blind to any coordinate can close `parity`. -/
def parity (l : List Bool) : Bool := l.foldr xor false

theorem parity_append (a b : List Bool) : parity (a ++ b) = xor (parity a) (parity b) := by
  induction a with
  | nil => simp [parity]
  | cons x l ih =>
    simp only [parity, List.cons_append, List.foldr_cons] at *
    rw [ih, Bool.xor_assoc]

theorem parity_flip (l₁ l₂ : List Bool) (b : Bool) :
    parity (l₁ ++ b :: l₂) ≠ parity (l₁ ++ (!b) :: l₂) := by
  rw [parity_append, parity_append]
  simp only [parity, List.foldr_cons]
  cases b <;> cases List.foldr xor false l₁ <;> cases List.foldr xor false l₂ <;> decide

theorem blind_description_misses_parity {C : Type} (d : List Bool → C) (l₁ l₂ : List Bool) (b : Bool)
    (hblind : d (l₁ ++ b :: l₂) = d (l₁ ++ (!b) :: l₂)) : ¬ Closes d parity :=
  fun hc => parity_flip l₁ l₂ b (hc _ _ hblind)

/-- **Higher-order interactions invisible to all single-coordinate and pairwise observations
    (§8.2.3 Ecology & F1 positive case).** Even-parity and odd-parity triples in `Bool³` are
    completely disjoint (100% separable by 3-way parity), yet every single-variable marginal
    and every pairwise marginal count is identical across both distributions. -/
def evenTriples : List (Bool × Bool × Bool) :=
  [(false, false, false), (false, true, true), (true, false, true), (true, true, false)]

def oddTriples : List (Bool × Bool × Bool) :=
  [(false, false, true), (false, true, false), (true, false, false), (true, true, true)]

theorem higher_order_disjoint_supports :
    ∀ x ∈ evenTriples, x ∉ oddTriples := by decide

theorem higher_order_identical_1way_marginals :
    (∀ b : Bool, (evenTriples.filter (fun x => x.1 == b)).length =
                 (oddTriples.filter  (fun x => x.1 == b)).length) ∧
    (∀ b : Bool, (evenTriples.filter (fun x => x.2.1 == b)).length =
                 (oddTriples.filter  (fun x => x.2.1 == b)).length) ∧
    (∀ b : Bool, (evenTriples.filter (fun x => x.2.2 == b)).length =
                 (oddTriples.filter  (fun x => x.2.2 == b)).length) := by decide

theorem higher_order_identical_2way_marginals :
    (∀ a b : Bool, (evenTriples.filter (fun x => x.1 == a && x.2.1 == b)).length =
                   (oddTriples.filter  (fun x => x.1 == a && x.2.1 == b)).length) ∧
    (∀ a b : Bool, (evenTriples.filter (fun x => x.1 == a && x.2.2 == b)).length =
                   (oddTriples.filter  (fun x => x.1 == a && x.2.2 == b)).length) ∧
    (∀ a b : Bool, (evenTriples.filter (fun x => x.2.1 == a && x.2.2 == b)).length =
                   (oddTriples.filter  (fun x => x.2.1 == a && x.2.2 == b)).length) := by decide


/-! ## 3. Measurement collapse / erasure shadow (§3.2) -/

/-- A measurement collapses pre-measurement states onto outcome `rec` if the post-measurement
    state `P x` depends on `x` only through `rec x`. -/
def CollapsesOnto {X : Type u} {S : Type v} (rec : X → S) (P : X → X) : Prop :=
  ∀ x y, rec x = rec y → P x = P y

/-- Once a measurement collapses the state onto a binary readout, every subsequent observable
    `next` evaluated on the post-measurement state is closed on that binary readout — pre-collapse
    distinctions inside each fiber are erased. -/
theorem collapse_erases_fiber_distinction {X : Type u} {S : Type v} {F : Type w}
    (rec : X → S) (P : X → X) (next : X → F) (hc : CollapsesOnto rec P) :
    Closes rec (fun x => next (P x)) := by
  intro x y hxy
  show next (P x) = next (P y)
  rw [hc x y hxy]


/-! ## 4. Thermodynamic energy scales (§3.3 Eq. 2, §4.2 Remark, §6.2 Eq. 6, §7.2 Eq. 7) and VoR Audit F2 -/

/-- Exact SI Boltzmann constant `k_B = 1.380649 × 10⁻²³ J/K`. -/
def kB_SI : Rat := 1380649 / (10 ^ 29 : Nat)

/-- Physiological temperature `T = 310 K` (§3.3). -/
def T_phys : Rat := 310

/-- Published rounded Landauer energy `3.0 × 10⁻²¹ J` (§3.3, Eq. 2). -/
def E_Landauer_pub : Rat := 3 / (10 ^ 21 : Nat)

/-- Published energy scales (in Joules): Eq. (6) window lower edge, Eq. (7) photosynthetic
    coherence, §3.3 ATP hydrolysis, §3.3 synaptic vesicle release. -/
def E_window_lo : Rat := 1 / (10 ^ 22 : Nat)
def E_photo_coh : Rat := 1 / (10 ^ 21 : Nat)
def E_ATP       : Rat := 5 / (10 ^ 20 : Nat)
def E_vesicle   : Rat := 1 / (10 ^ 19 : Nat)

/-- Exact rational bracket on `k_B · 310 · ln 2`: for any rational `ln2 ∈ (0.693147, 0.693148)`,
    `k_B * 310 * ln2` lies strictly between `2.9666 × 10⁻²¹ J` and `2.9667 × 10⁻²¹ J` (just below
    the published `3.0 × 10⁻²¹ J`), and `E_ATP / E_Landauer` lies strictly between `16` and `17`
    (matching the paper's "approximately 17 times", exact ≈ `16.85`). -/
theorem landauer_310K_bracket (ln2 : Rat)
    (hlo : (693147 : Rat) / 1000000 < ln2) (hhi : ln2 < (693148 : Rat) / 1000000) :
    (29666 : Rat) / (10 ^ 25 : Nat) < kB_SI * T_phys * ln2 ∧
    kB_SI * T_phys * ln2 < (29667 : Rat) / (10 ^ 25 : Nat) ∧
    (16 : Rat) < E_ATP / (kB_SI * T_phys * ln2) ∧
    E_ATP / (kB_SI * T_phys * ln2) < (17 : Rat) := by
  unfold kB_SI T_phys E_ATP
  have hpos : (0 : Rat) < (1380649 : Rat) / (10 ^ 29 : Nat) * 310 * ln2 := by grind
  refine ⟨by grind, by grind, ?_, ?_⟩
  · exact rat_lt_div_of_mul_lt hpos (by grind)
  · exact rat_div_lt_of_lt_mul hpos (by grind)

/-- Ordering of the paper's published biological energy scales:
    `10⁻²² J < 10⁻²¹ J (coherence) < 3×10⁻²¹ J (Landauer) < 5×10⁻²⁰ J (ATP) < 10⁻¹⁹ J (vesicle)`. -/
theorem published_energy_hierarchy :
    E_window_lo < E_photo_coh ∧
    E_photo_coh < E_Landauer_pub ∧
    E_Landauer_pub < E_ATP ∧
    E_ATP < E_vesicle ∧
    E_ATP / E_Landauer_pub = (50 : Rat) / 3 := by
  unfold E_window_lo E_photo_coh E_Landauer_pub E_ATP E_vesicle
  refine ⟨by grind, by grind, by grind, by grind, by grind⟩

/-- §4.2 Remark: minimal erasure dissipation `E_min = I_erased · E_Landauer` scales linearly
    with the number of erased bits `I_erased` (not with specification bits `I_required` unless
    reusable binary registration/reset is enforced). -/
def erasureMinEnergy (I_erased : Rat) (E_L : Rat) : Rat := I_erased * E_L

theorem erasureMinEnergy_mono (I₁ I₂ E_L : Rat) (hL : 0 < E_L) (hI : I₁ ≤ I₂) :
    erasureMinEnergy I₁ E_L ≤ erasureMinEnergy I₂ E_L := by
  unfold erasureMinEnergy
  exact Rat.mul_le_mul_of_nonneg_right hI (by grind)

theorem spec_bits_without_erasure_zero_reset_cost (E_L : Rat) :
    erasureMinEnergy 0 E_L = 0 := by
  unfold erasureMinEnergy
  grind

/-- **Version-of-Record Audit F2: Separation of signal energy, memory-reset erasure heat, and
    target back-action.** A physical measurement protocol has distinct non-negative energy scales:
    the signal's own energy `eSig`, the detector memory's erasure dissipation `eErase` (obeying
    Landauer's bound `eErase ≥ eLandauer`), the disturbance deposited in the target `eBackaction`,
    and the target's destruction threshold `eDestroy`. -/
structure MeasurementProtocol where
  eLandauer   : Rat
  eSig        : Rat
  eErase      : Rat
  eBackaction : Rat
  eDestroy    : Rat
  hL_pos      : 0 < eLandauer
  hSig_nn     : 0 ≤ eSig
  hErase_law  : eLandauer ≤ eErase
  hBack_nn    : 0 ≤ eBackaction
  hDest_pos   : 0 < eDestroy

/-- **F2 formal refutation:** Landauer's reset bound (`eErase ≥ eLandauer`) together with a
    sub-Landauer signal (`eSig < eLandauer`) does NOT entail that measurement injects more
    energy than the signal contains (`eBackaction > eSig`) or destroys the target
    (`eBackaction ≥ eDestroy`). Witnessed by an externally powered / weak-coupling detector
    that dissipates `eLandauer` to its own thermal bath while depositing `eBackaction < eSig`. -/
theorem f2_erasure_does_not_force_target_destruction (E_L : Rat) (hL : 0 < E_L) :
    ∃ p : MeasurementProtocol,
      p.eLandauer = E_L ∧
      p.eSig < p.eLandauer ∧
      p.eLandauer ≤ p.eErase ∧
      p.eBackaction < p.eSig ∧
      p.eBackaction < p.eDestroy := by
  refine ⟨{
    eLandauer   := E_L
    eSig        := E_L / 4
    eErase      := E_L
    eBackaction := E_L / 100
    eDestroy    := E_L / 2
    hL_pos      := hL
    hSig_nn     := by grind
    hErase_law  := by grind
    hBack_nn    := by grind
    hDest_pos   := by grind
  }, rfl, by grind, by grind, by grind, by grind⟩


/-! ## 5. Analytical bounds on predictability and specification (§4.1 Eqs. 3–4, §4.2 Eq. 5) -/

/-- Discrete exponential error growth `δ(t) = δ₀ · a^t` (discrete shadow of `δ₀ exp(λ t)` with
    `a = exp(λ) > 1`). -/
def errAt (d0 a : Rat) (t : Nat) : Rat := d0 * a ^ t

theorem rat_pow_pos (a : Rat) (t : Nat) (ha : 0 < a) : 0 < a ^ t := by
  induction t with
  | zero => simp; grind
  | succ t ih =>
    rw [Rat.pow_succ]
    exact Rat.mul_pos ih ha

/-- Bernoulli's inequality over `Rat`: for `x ≥ 0`, `(1 + x)^t ≥ 1 + t · x`. -/
theorem rat_bernoulli (x : Rat) (t : Nat) (hx : 0 ≤ x) :
    1 + (t : Rat) * x ≤ (1 + x) ^ t := by
  induction t with
  | zero => simp; grind
  | succ t ih =>
    rw [Rat.pow_succ]
    have h1 : 0 ≤ 1 + x := by grind
    have hmul : (1 + (t : Rat) * x) * (1 + x) ≤ (1 + x) ^ t * (1 + x) :=
      Rat.mul_le_mul_of_nonneg_right ih h1
    have hsq : 0 ≤ (t : Rat) * (x * x) :=
      Rat.mul_nonneg (by grind) (rat_sq_nonneg x)
    have hcast : ((t + 1 : Nat) : Rat) = (t : Rat) + 1 := by grind
    grind

/-- Chaotic error strictly increases at every step when `d0 > 0` and `a > 1`. -/
theorem errAt_strict_mono_t (d0 a : Rat) (t : Nat) (hd : 0 < d0) (ha : 1 < a) :
    errAt d0 a t < errAt d0 a (t + 1) := by
  unfold errAt
  rw [Rat.pow_succ]
  have hpos : 0 < d0 * a ^ t := Rat.mul_pos hd (rat_pow_pos a t (by grind))
  have h1 : (d0 * a ^ t) * 1 < (d0 * a ^ t) * a := rat_mul_lt_mul_of_pos_left ha hpos
  grind

/-- **Finite predictability horizon shadow (Eq. 3):** for any initial error `d0 > 0`, per-step
    amplification `a > 1`, and system size `L`, error crosses `L` in finite time `T`. -/
theorem chaos_finite_horizon (d0 a L : Rat) (hd : 0 < d0) (ha : 1 < a) :
    ∃ T : Nat, L ≤ errAt d0 a T := by
  let x : Rat := a - 1
  have hx : 0 < x := by grind
  obtain ⟨T, _, hq_lt_T⟩ := rat_exists_nat_gt ((L / d0) / x)
  refine ⟨T, ?_⟩
  unfold errAt
  have hbern : 1 + (T : Rat) * x ≤ a ^ T := by
    have h := rat_bernoulli x T (by grind)
    have hax : 1 + x = a := by grind
    rwa [hax] at h
  have hL_le_Tx : L / d0 ≤ (T : Rat) * x :=
    rat_le_mul_of_div_le hx (by grind)
  have hL_le : L ≤ ((T : Rat) * x) * d0 :=
    rat_le_mul_of_div_le hd hL_le_Tx
  have hd_bern : d0 * (1 + (T : Rat) * x) ≤ d0 * a ^ T :=
    rat_mul_le_mul_of_nonneg_left hbern (by grind)
  grind

/-- **Logarithmic scaling shadow (Eq. 3):** sharpening initial precision multiplicatively by
    `a^m` (`d0 ↦ d0 / a^m`) shifts the error trajectory by exactly `+m` steps — exponential
    precision gains yield only additive horizon gains. -/
theorem precision_refinement_additive_horizon (d0 a : Rat) (t m : Nat) (ha : 0 < a) :
    errAt (d0 / a ^ m) a (t + m) = errAt d0 a t := by
  unfold errAt
  have hne : a ^ m ≠ 0 := by
    have := rat_pow_pos a m ha
    grind
  rw [rat_pow_add]
  grind

/-- **Quantum precision floor shadow (Eq. 4):** if measurement error cannot be reduced below
    `δmin > 0`, any horizon bound proved at `δmin` holds universally for every physically
    realisable precision `Δx ≥ δmin`. -/
theorem quantum_floor_caps_horizon (dx dmin a L : Rat) (T : Nat)
    (ha : 0 < a) (hfloor : dmin ≤ dx) (hcross : L ≤ errAt dmin a T) :
    L ≤ errAt dx a T := by
  unfold errAt at *
  have hpos : 0 ≤ a ^ T := by
    have := rat_pow_pos a T ha
    grind
  have hmul : dmin * a ^ T ≤ dx * a ^ T := Rat.mul_le_mul_of_nonneg_right hfloor hpos
  grind

/-- **Factor-of-2 check between Heisenberg bound and Eq. (4):** §4.1 states
    `Δx ≥ ħ / (2 Δp)` and substitutes `Δx ~ ħ / Δp` into Eq. (4); the two ratios `L / Δx`
    differ by an exact factor of `2` (a shift of `(ln 2) / λ` in `T_pred`). -/
theorem heisenberg_factor_two_ratio (L hbar dp : Rat) (hh : 0 < hbar) (hp : 0 < dp) :
    L / (hbar / (2 * dp)) = 2 * (L / (hbar / dp)) := by
  grind

/-- **Eq. (5) counting shadow (`I_required = n log₂(L/Δx)`):** with `2^b` distinguishable
    precision cells per coordinate across `n` degrees of freedom, the total cell count is
    `(2^b)^n = 2^(b * n)`, requiring `b * n` bits. -/
theorem spec_cells_eq_pow_two (b n : Nat) : (2 ^ b) ^ n = 2 ^ (b * n) :=
  (Nat.pow_mul 2 b n).symm

/-- Pigeonhole for Eq. (5): any deterministic encoding of `2^(b * n)` cells into `B < b * n`
    bits must collide on two distinct cells (`Fin (2^B)` has strictly fewer states). -/
theorem nat_two_pow_lt_of_lt (B M : Nat) (h : B < M) : 2 ^ B < 2 ^ M := by
  induction h with
  | refl =>
    rw [Nat.pow_succ]
    have hpos : 1 ≤ 2 ^ B := pow_pos_of_pos 2 B (by omega)
    omega
  | @step m _ ih =>
    rw [Nat.pow_succ]
    have hpos : 1 ≤ 2 ^ m := pow_pos_of_pos 2 m (by omega)
    omega

theorem spec_encoder_collides (b n B : Nat) (hB : B < b * n)
    (enc : Fin ((2 ^ b) ^ n) → Fin (2 ^ B)) :
    ∃ x y : Fin ((2 ^ b) ^ n), x ≠ y ∧ enc x = enc y := by
  apply Classical.byContradiction
  intro h
  have hinj : ∀ x y : Fin ((2 ^ b) ^ n), enc x = enc y → x = y := by
    intro x y hxy
    apply Classical.byContradiction
    intro hne
    exact h ⟨x, y, hne, hxy⟩
  let xs := List.finRange ((2 ^ b) ^ n)
  have hnd : (xs.map enc).Nodup := by
    unfold List.Nodup
    rw [List.pairwise_map]
    exact List.Pairwise.imp (fun {a c} hac heq => hac (hinj a c heq)) (List.nodup_finRange _)
  have hsub : xs.map enc ⊆ List.finRange (2 ^ B) := fun a _ => List.mem_finRange a
  have hle := List.Nodup.length_le_of_subset hnd hsub
  rw [List.length_map, List.length_finRange, List.length_finRange, spec_cells_eq_pow_two] at hle
  have hlt := nat_two_pow_lt_of_lt B (b * n) hB
  omega


/-! ## 6. Definition 1: Sub-Landauer biological pattern vs thermal noise (§7.1) -/

/-- Abstract biological structure capturing the four conditions of Definition 1 (§7.1). -/
structure BioStructure where
  energy             : Rat
  tauCoh             : Rat
  tauTherm           : Rat
  hasCausalEffect    : Prop
  bitMeasureDestroys : Prop

/-- Definition 1 (§7.1): Sub-Landauer biological pattern at Landauer scale `E_L`. -/
def IsSubLandauer (E_L : Rat) (P : BioStructure) : Prop :=
  P.energy < E_L ∧
  P.tauTherm < P.tauCoh ∧
  P.hasCausalEffect ∧
  P.bitMeasureDestroys

/-- Thermal noise (§7.1, "Distinction from thermal noise"): lacks phase persistence beyond
    thermal relaxation (`τ_coh ≤ τ_therm`) and averages to zero with no causal macro-effect. -/
def IsThermalNoise (P : BioStructure) : Prop :=
  P.tauCoh ≤ P.tauTherm ∧ ¬ P.hasCausalEffect

/-- Definition 1 cleanly separates sub-Landauer patterns from thermal noise. -/
theorem subLandauer_disjoint_from_noise (E_L : Rat) (P : BioStructure)
    (hSub : IsSubLandauer E_L P) : ¬ IsThermalNoise P := by
  intro hNoise
  exact hNoise.2 hSub.2.2.1

/-- **F2 independence inside Definition 1:** Condition 4 (`bitMeasureDestroys`) does NOT follow
    logically from Conditions 1–3 (`energy < E_L`, `tauTherm < tauCoh`, `hasCausalEffect`). -/
theorem def1_cond4_independent_of_cond1_to_3 (E_L : Rat) (hL : 0 < E_L) :
    ∃ P : BioStructure,
      P.energy < E_L ∧
      P.tauTherm < P.tauCoh ∧
      P.hasCausalEffect ∧
      ¬ P.bitMeasureDestroys :=
  ⟨{ energy := E_L / 4
     tauCoh := 2
     tauTherm := 1
     hasCausalEffect := True
     bitMeasureDestroys := False },
   by grind, by grind, trivial, id⟩


/-! ## 7. Stochastic resonance and population pooling (§7.4, Eqs. 8–9 & Consequence) -/

/-- **Eq. (8) threshold crossing:** for any sub-threshold signal `0 < E_sig < E_thr`, there exists
    sub-threshold noise `0 < E_noise < E_thr` whose sum exceeds `E_thr`. -/
theorem sr_threshold_crossing_exists (eSig eThr : Rat) (hSig : 0 < eSig) (hSub : eSig < eThr) :
    ∃ eNoise : Rat, 0 < eNoise ∧ eNoise < eThr ∧ eThr < eSig + eNoise := by
  refine ⟨eThr - eSig / 2, by grind, by grind, by grind⟩

/-- **Eq. (9) exact variance-ratio algebra:** for `N` units with identical signal covariance `c`
    and independent noise variance `v`, the pooled sum `∑ y_i` has signal `N·c` and variance
    `N·v`. Its **power SNR** (squared signal over variance, i.e., `SNR_amp²`) is `(N c)² / (N v)`. -/
def pooledPowerSNR (c v : Rat) (N : Nat) : Rat :=
  (((N : Rat) * c) * ((N : Rat) * c)) / ((N : Rat) * v)

/-- **Power SNR scales linearly as `N`** (`SNR_pow(N) = N · SNR_pow(1)`), and consequently
    **amplitude SNR scales as `√N`** (`SNR_amp(N)² = N · SNR_amp(1)²`). -/
theorem pooledPowerSNR_linear (c v : Rat) (N : Nat) (hN : 1 ≤ N) (hv : 0 < v) :
    pooledPowerSNR c v N = (N : Rat) * (c * c / v) := by
  unfold pooledPowerSNR
  have hNpos : (0 : Rat) < (N : Rat) := Rat.natCast_pos.mpr hN
  grind

/-- **Eq. (9) Consequence (population threshold crossing):** for any sub-threshold signal
    `0 < eSig < eThr`, there exists a finite population size `N ≥ 1` such that
    `eSig > eThr / √N` (stated without square roots as `eThr² < N · eSig²`). -/
theorem population_threshold_eventually_crossed (eSig eThr : Rat) (hSig : 0 < eSig) :
    ∃ N : Nat, 1 ≤ N ∧ eThr * eThr < (N : Rat) * (eSig * eSig) := by
  have hSigSq : 0 < eSig * eSig := Rat.mul_pos hSig hSig
  obtain ⟨N, hN1, hlt⟩ := rat_exists_nat_gt ((eThr * eThr) / (eSig * eSig))
  refine ⟨N, hN1, ?_⟩
  exact rat_lt_mul_of_div_lt hSigSq hlt

/-- **Discrepancy proved (§7.4 prose "$N$-fold weaker" vs Eq. 9 "$E_threshold / √N$"):**
    For every `N ≥ 2`, the independent-noise amplitude enhancement squared is `N`, which is
    strictly smaller than `N²` (`√N < N`). Thus independent-noise pooling cannot detect
    signals `N`-fold weaker in amplitude; it detects signals `√N`-fold weaker in amplitude
    (and `N`-fold weaker in power). -/
theorem sqrt_N_strictly_less_than_N (N : Nat) (hN : 2 ≤ N) :
    N < N * N := by
  have h := Nat.mul_lt_mul_of_pos_left (show 1 < N by omega) (show 0 < N by omega)
  simpa using h

/-- **CHANGELOG 2026-06-11 check (`N = 500` vs `N = 100`):**
    Power SNR ratio is `500 / 100 = 5`, whereas the amplitude SNR ratio `√5` satisfies
    `2.23 < √5 < 2.24` (strictly below `5` and strictly below the `135/30 = 4.5` ratio from
    the v1.0 power-SNR simulation). -/
theorem sr_ratio_500_vs_100_power_vs_amp :
    ((500 : Rat) / 100 = 5) ∧
    ((223 : Rat) / 100) * ((223 : Rat) / 100) < 5 ∧
    (5 : Rat) < ((224 : Rat) / 100) * ((224 : Rat) / 100) ∧
    ((224 : Rat) / 100 < (135 : Rat) / 30) := by
  refine ⟨by grind, by grind, by grind, by grind⟩


/-! ## 8. Principle 1: Biological Scale-Dependent Falsifiability (§9.1) -/

/-- Principle 1 (§9.1): `E > max(E_Landauer, E_coherence(S), E_coupling(S))`. -/
def FalsifiableAtScale (E E_L E_coh E_coup : Rat) : Prop :=
  max E_L (max E_coh E_coup) < E

theorem falsifiable_iff_gt_all (E E_L E_coh E_coup : Rat) :
    FalsifiableAtScale E E_L E_coh E_coup ↔ (E_L < E ∧ E_coh < E ∧ E_coup < E) := by
  unfold FalsifiableAtScale
  grind

theorem falsifiable_mono_energy (E₁ E₂ E_L E_coh E_coup : Rat)
    (h : FalsifiableAtScale E₁ E_L E_coh E_coup) (hle : E₁ ≤ E₂) :
    FalsifiableAtScale E₂ E_L E_coh E_coup := by
  unfold FalsifiableAtScale at *
  grind

theorem falsifiable_antimono_thresholds (E E_L₁ E_L₂ E_coh₁ E_coh₂ E_coup₁ E_coup₂ : Rat)
    (h : FalsifiableAtScale E E_L₂ E_coh₂ E_coup₂)
    (h1 : E_L₁ ≤ E_L₂) (h2 : E_coh₁ ≤ E_coh₂) (h3 : E_coup₁ ≤ E_coup₂) :
    FalsifiableAtScale E E_L₁ E_coh₁ E_coup₁ := by
  unfold FalsifiableAtScale at *
  grind

/-- Any Definition 1 sub-Landauer pattern fails Principle 1's criterion at its own energy scale. -/
theorem subLandauer_fails_principle1 (E_L E_coh E_coup : Rat) (P : BioStructure)
    (hSub : IsSubLandauer E_L P) :
    ¬ FalsifiableAtScale P.energy E_L E_coh E_coup := by
  rw [falsifiable_iff_gt_all]
  intro ⟨hgt, _, _⟩
  have hlt := hSub.1
  grind

/-- Classical macroscopic special case (§1, §9.1, §10): when coherence and coupling thresholds
    do not exceed `E_L`, any `E > E_L` satisfies Principle 1. -/
theorem classical_regime_falsifiable (E E_L E_coh E_coup : Rat)
    (hcoh : E_coh ≤ E_L) (hcoup : E_coup ≤ E_L) (hE : E_L < E) :
    FalsifiableAtScale E E_L E_coh E_coup := by
  rw [falsifiable_iff_gt_all]
  grind

/-- **Cross-link (F1 + Principle 1):** Satisfying Principle 1's energy inequality
    (`E > max(E_L, E_coh, E_coup)`) does NOT by itself guarantee binary falsifiability of a
    high-dimensional target — a system above all energy thresholds can still have an
    irreducible parity target that no partial observation closes. -/
theorem principle1_energy_not_sufficient_for_irreducible_target
    (E E_L E_coh E_coup : Rat) (hP1 : FalsifiableAtScale E E_L E_coh E_coup)
    (d : List Bool → Bool) (l₁ l₂ : List Bool) (b : Bool)
    (hblind : d (l₁ ++ b :: l₂) = d (l₁ ++ (!b) :: l₂)) :
    FalsifiableAtScale E E_L E_coh E_coup ∧ ¬ Closes d parity :=
  ⟨hP1, blind_description_misses_parity d l₁ l₂ b hblind⟩

/-- **Cross-link (F2 + §7.4 + Principle 1):** A sub-Landauer signal (`0 < eSig < E_L`) fails
    Principle 1 at the single-unit energy scale, yet under Eq. (9)'s own population pooling
    mechanism there always exists a finite population `N` for which `eSig > E_thr / √N`. -/
theorem subLandauer_fails_principle1_yet_pooled_detectable
    (eSig E_L E_coh E_coup E_thr : Rat)
    (hPos : 0 < eSig) (hSub : eSig < E_L) :
    ¬ FalsifiableAtScale eSig E_L E_coh E_coup ∧
    ∃ N : Nat, 1 ≤ N ∧ E_thr * E_thr < (N : Rat) * (eSig * eSig) := by
  constructor
  · rw [falsifiable_iff_gt_all]
    intro ⟨hgt, _, _⟩
    grind
  · exact population_threshold_eventually_crossed eSig E_thr hPos

end Falsifiability

#print axioms Falsifiability.pow_pos_of_pos
#print axioms Falsifiability.microstates_strict_mono_n
#print axioms Falsifiability.microstates_strict_mono_k
#print axioms Falsifiability.eq1Fraction_pos
#print axioms Falsifiability.eq1Fraction_strict_anti_n
#print axioms Falsifiability.eq1_example_n100_k10
#print axioms Falsifiability.binary_test_collides
#print axioms Falsifiability.binary_partition_fiber_sum
#print axioms Falsifiability.binary_partition_large_fiber
#print axioms Falsifiability.f1_log2_ten_to_100_bounds
#print axioms Falsifiability.f1_entropy_fraction_vastly_exceeds_eq1
#print axioms Falsifiability.f1_sufficient_binary_test_closes_target
#print axioms Falsifiability.f1_binary_fiber_size
#print axioms Falsifiability.f1_high_dim_alone_does_not_preclude_binary_test
#print axioms Falsifiability.parity_append
#print axioms Falsifiability.parity_flip
#print axioms Falsifiability.blind_description_misses_parity
#print axioms Falsifiability.higher_order_disjoint_supports
#print axioms Falsifiability.higher_order_identical_1way_marginals
#print axioms Falsifiability.higher_order_identical_2way_marginals
#print axioms Falsifiability.collapse_erases_fiber_distinction
#print axioms Falsifiability.landauer_310K_bracket
#print axioms Falsifiability.published_energy_hierarchy
#print axioms Falsifiability.erasureMinEnergy_mono
#print axioms Falsifiability.spec_bits_without_erasure_zero_reset_cost
#print axioms Falsifiability.f2_erasure_does_not_force_target_destruction
#print axioms Falsifiability.rat_pow_pos
#print axioms Falsifiability.rat_bernoulli
#print axioms Falsifiability.errAt_strict_mono_t
#print axioms Falsifiability.chaos_finite_horizon
#print axioms Falsifiability.precision_refinement_additive_horizon
#print axioms Falsifiability.quantum_floor_caps_horizon
#print axioms Falsifiability.heisenberg_factor_two_ratio
#print axioms Falsifiability.spec_cells_eq_pow_two
#print axioms Falsifiability.nat_two_pow_lt_of_lt
#print axioms Falsifiability.spec_encoder_collides
#print axioms Falsifiability.subLandauer_disjoint_from_noise
#print axioms Falsifiability.def1_cond4_independent_of_cond1_to_3
#print axioms Falsifiability.sr_threshold_crossing_exists
#print axioms Falsifiability.pooledPowerSNR_linear
#print axioms Falsifiability.population_threshold_eventually_crossed
#print axioms Falsifiability.sqrt_N_strictly_less_than_N
#print axioms Falsifiability.sr_ratio_500_vs_100_power_vs_amp
#print axioms Falsifiability.falsifiable_iff_gt_all
#print axioms Falsifiability.falsifiable_mono_energy
#print axioms Falsifiability.falsifiable_antimono_thresholds
#print axioms Falsifiability.subLandauer_fails_principle1
#print axioms Falsifiability.classical_regime_falsifiable
#print axioms Falsifiability.principle1_energy_not_sufficient_for_irreducible_target
#print axioms Falsifiability.subLandauer_fails_principle1_yet_pooled_detectable
