module
public import CryptoQUBO.OlderIntegerProgram
public import CryptoQUBO.QuboPopulation
@[expose] public section
namespace CryptoQUBO

def olderSynthesisVector {α : Type} {n : Nat} (entries : List α)
    (h : entries.length=n) : Fin n → α :=
  fun i => entries.get (i.cast h.symm)

theorem older_synthesis_mccormick_exact (s : Bool) (c w C : Int)
    (hl : -C≤c) (hu : c≤C) :
    (-w-C*bit s≤0 ∧ -w+C*bit s+c≤C ∧
      w-C*bit s≤0 ∧ w+C*bit s-c≤C) ↔ w=c*bit s := by
  cases s <;> simp [bit] <;> omega

theorem older_synthesis_fortet_exact (a b s : Bool) :
    (bit s≤bit a ∧ bit s≤bit b ∧ bit a+bit b-1≤bit s) ↔ s=(a&&b) := by
  cases a <;> cases b <;> cases s <;> decide

theorem older_synthesis_signed_upper_row (energy required : Int) :
    -energy≤-required ↔ required≤energy := by omega

def olderSynthesisMaskFlip {m : Nat} (mask chosen : Assignment m) : Assignment m :=
  fun i => Bool.xor (mask i) (chosen i)

theorem older_synthesis_mask_involutive {m : Nat} (mask chosen : Assignment m) :
    olderSynthesisMaskFlip mask (olderSynthesisMaskFlip mask chosen)=chosen := by
  funext i
  change Bool.xor (mask i) (Bool.xor (mask i) (chosen i))=chosen i
  cases mask i <;> cases chosen i <;> rfl

theorem older_synthesis_mask_unchanged_iff {m : Nat} (mask chosen : Assignment m) :
    olderSynthesisMaskFlip mask chosen=chosen ↔ mask=(fun _ => false) := by
  constructor
  · intro h
    funext i
    have hi:=congrFun h i
    cases hm : mask i <;> cases hc : chosen i <;>
      simp [olderSynthesisMaskFlip,hm,hc] at hi ⊢
  · intro h
    subst mask
    funext i
    change Bool.xor false (chosen i)=chosen i
    cases chosen i <;> rfl

theorem older_synthesis_mask_surjective {m : Nat} (chosen target : Assignment m) :
    ∃ mask, olderSynthesisMaskFlip mask chosen=target := by
  refine ⟨olderSynthesisMaskFlip target chosen,?_⟩
  funext i
  change Bool.xor (Bool.xor (target i) (chosen i)) (chosen i)=target i
  cases target i <;> cases chosen i <;> rfl

theorem older_synthesis_prescribed_rows_encode {X A : Type}
    (energy : X → A → Int) (relation : X → Prop) [DecidablePred relation]
    (chosen : X → A)
    (good : ∀ x, relation x → energy x (chosen x)=0)
    (other : ∀ x a, ¬relation x ∨ a≠chosen x →
      (if relation x then 0 else 1)≤energy x a) :
    Encodes energy relation := by
  constructor
  · intro x a
    by_cases hx : relation x
    · by_cases ha : a=chosen x
      · subst a
        rw [good x hx]
        exact Int.le_refl 0
      · simpa [hx] using other x a (Or.inr ha)
    · have h:=other x a (Or.inl hx)
      simp only [ite_eq_right hx] at h
      omega
  · intro x
    constructor
    · rintro ⟨a,ha⟩
      apply Classical.byContradiction
      intro hx
      have h:=other x a (Or.inl hx)
      simp only [ite_eq_right hx] at h
      omega
    · intro hx
      exact ⟨chosen x,good x hx⟩

theorem older_synthesis_parsimonious_rows_exact {X A : Type}
    (energy : X → A → Int) (relation : X → Prop)
    (chosen : X → A)
    (good : ∀ x, relation x → energy x (chosen x)=0)
    (other : ∀ x a, ¬relation x ∨ a≠chosen x → 1≤energy x a) :
    ∀ x a, energy x a=0 ↔ relation x ∧ a=chosen x := by
  intro x a
  constructor
  · intro hz
    constructor
    · apply Classical.byContradiction
      intro hx
      have h:=other x a (Or.inl hx)
      omega
    · apply Classical.byContradiction
      intro ha
      have h:=other x a (Or.inr ha)
      omega
  · rintro ⟨hx,ha⟩
    subst a
    exact good x hx

def olderExampleFeature (a b c s : Bool) : Fin 11 → Int :=
  (olderSynthesisVector [bit a,bit b,bit c,bit a*bit b,bit a*bit c,bit b*bit c,
    bit a*bit s,bit b*bit s,bit c*bit s,bit s,1] rfl)

def olderExampleCoefficient : Fin 11 → Int :=
  (olderSynthesisVector [3,3,-1,2,-2,-2,-4,-4,4,0,1] rfl)

def olderExampleEnergy (a b c s : Bool) : Int :=
  olderIntegerDot olderExampleCoefficient (olderExampleFeature a b c s)

theorem older_synthesis_example_nonnegative (a b c s : Bool) :
    0≤olderExampleEnergy a b c s := by
  have h : ∀ a b c s : Bool,0≤olderExampleEnergy a b c s := by decide
  exact h a b c s

theorem older_synthesis_example_zero_iff (a b c s : Bool) :
    olderExampleEnergy a b c s=0 ↔ Bool.xor (Bool.xor a b) c=true ∧ s=(a||b) := by
  have h : ∀ a b c s : Bool,
    olderExampleEnergy a b c s=0 ↔ Bool.xor (Bool.xor a b) c=true ∧ s=(a||b) := by decide
  exact h a b c s

def olderExampleVector : Fin 32 → Int :=
  (olderSynthesisVector [3,3,-1,2,-2,-2,-4,-4,4,0,1,
    3,3,1,2,2,2,4,4,4,0,
    1,1,1,1,1,1,1,1,1,0,1] rfl)

def olderExampleExtendFeature (a b c s : Bool) (j : Fin 32) : Int :=
  if h : j.val<11 then olderExampleFeature a b c s ⟨j.val,h⟩ else 0

def olderExampleEqRows : Fin 4 → Fin 32 → Int :=
  (olderSynthesisVector [olderExampleExtendFeature false false true false,
    olderExampleExtendFeature false true false true,
    olderExampleExtendFeature true false false true,
    olderExampleExtendFeature true true true true] rfl)

def olderExampleRejectRows : Fin 12 → Fin 32 → Int :=
  (olderSynthesisVector [olderExampleExtendFeature false false false false,
    olderExampleExtendFeature false false false true,
    olderExampleExtendFeature false false true true,
    olderExampleExtendFeature false true false false,
    olderExampleExtendFeature false true true true,
    olderExampleExtendFeature false true true false,
    olderExampleExtendFeature true false false false,
    olderExampleExtendFeature true false true true,
    olderExampleExtendFeature true false true false,
    olderExampleExtendFeature true true false true,
    olderExampleExtendFeature true true false false,
    olderExampleExtendFeature true true true false] rfl)

def olderExampleUbRows (i : Fin 43) (j : Fin 32) : Int :=
  if h : i.val<12 then -olderExampleRejectRows ⟨i.val,h⟩ j
  else if i.val<32 then
    let k:=(i.val-12)/2
    (if j.val=k then (if (i.val-12)%2=0 then -1 else 1) else 0) +
    (if j.val=11+k then -1 else 0)
  else if i.val<42 then
    let k:=i.val-32
    (if j.val=11+k then 1 else 0) + (if j.val=21+k then -12 else 0)
  else (if 17≤j.val ∧ j.val<21 then 1 else 0) + (if j.val=31 then -48 else 0)

def olderExampleUbRhs (i : Fin 43) : Int :=
  if h : i.val<12 then ((olderSynthesisVector [(-1),-1,0,0,-1,-1,0,-1,-1,-1,-1,0] rfl) : Fin 12 → Int) ⟨i.val,h⟩
  else 0

def olderExampleObjective (j : Fin 32) : Int :=
  if 11≤j.val ∧ j.val<21 then 1
  else if 21≤j.val ∧ j.val<31 then 120
  else if j.val=31 then 1200 else 0

def olderExampleProgram : OlderIntegerProgram 32 43 4 where
  objective:=olderExampleObjective
  lower:=fun j => if j.val<10 then -12 else 0
  upper:=fun j => if j.val<10 then 12 else if j.val=10 then 24
    else if j.val<21 then 12 else 1
  ubMatrix:=olderExampleUbRows
  ubRhs:=olderExampleUbRhs
  eqMatrix:=olderExampleEqRows
  eqRhs:=fun _ => 0

set_option maxRecDepth 10000 in
set_option maxHeartbeats 3000000 in
theorem older_synthesis_example_feasible :
    olderIntegerProgramFeasible olderExampleProgram olderExampleVector := by
  apply (older_integer_program_feasible_components _ _).mpr
  decide

set_option maxRecDepth 10000 in
set_option maxHeartbeats 3000000 in
theorem older_synthesis_example_objective :
    olderIntegerProgramObjective olderExampleProgram olderExampleVector=2305 := by decide

theorem older_synthesis_auxiliary_abs_group_bound (y₀ y₁ y₂ y₃ C : Int)
    (h₀ : y₀≤C) (h₁ : y₁≤C) (h₂ : y₂≤C) (h₃ : y₃≤C) :
    y₀+y₁+y₂+y₃≤4*C := by omega

theorem older_synthesis_example_auxiliary_abs_group :
    (olderExampleVector 17+olderExampleVector 18+
      olderExampleVector 19+olderExampleVector 20)=12 ∧
    olderExampleVector 31=1 ∧ (12 : Int)≤4*12 := by decide

end CryptoQUBO
