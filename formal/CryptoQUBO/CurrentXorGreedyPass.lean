module
public import CryptoQUBO.CurrentAffineProjection
public import Mathlib.Data.Finset.Card
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped symmDiff

def currentXorGreedyScore (inputs : Finset String) (pivot : Finset String × Bool) : Int :=
  2 * (inputs ∩ pivot.1).card - (pivot.1.card : Int)

/-- First maximum positive score in candidate insertion order. -/
def currentXorGreedyBest (inputs : Finset String)
    (bank : List (Finset String × Bool)) : Option (Finset String × Bool) :=
  match bank with
  | [] => none
  | pivot::rest =>
    match currentXorGreedyBest inputs rest with
    | none => if 0 < currentXorGreedyScore inputs pivot then some pivot else none
    | some best => if currentXorGreedyScore inputs best ≤ currentXorGreedyScore inputs pivot
        then some pivot else some best

theorem current_xor_greedy_best_sound (inputs : Finset String)
    (bank : List (Finset String × Bool)) (pivot : Finset String × Bool)
    (chosen : currentXorGreedyBest inputs bank=some pivot) :
    pivot∈bank ∧ 0<currentXorGreedyScore inputs pivot := by
  induction bank generalizing pivot with
  | nil => simp [currentXorGreedyBest] at chosen
  | cons head rest ih =>
    cases hb : currentXorGreedyBest inputs rest with
    | none =>
      simp only [currentXorGreedyBest,hb] at chosen
      split at chosen
      · next positive => cases chosen;exact ⟨by simp,positive⟩
      · contradiction
    | some best =>
      have good := ih best hb
      simp only [currentXorGreedyBest,hb] at chosen
      split at chosen
      · next better => cases chosen;exact ⟨by simp,lt_of_lt_of_le good.2 better⟩
      · cases chosen;exact ⟨by simp [good.1],good.2⟩

theorem current_xor_greedy_score_descent (inputs : Finset String)
    (pivot : Finset String × Bool) (positive : 0<currentXorGreedyScore inputs pivot) :
    (inputs ∆ pivot.1).card < inputs.card := by
  have hu : (inputs ∆ pivot.1)∪(inputs∩pivot.1)=inputs∪pivot.1 := by
    ext name
    simp only [Finset.mem_union,Finset.mem_inter,Finset.mem_symmDiff]
    tauto
  have hi : (inputs ∆ pivot.1)∩(inputs∩pivot.1)=∅ := by
    ext name
    simp only [Finset.mem_inter,Finset.mem_symmDiff,Finset.notMem_empty,iff_false]
    tauto
  have h0 := Finset.card_union_add_card_inter (inputs ∆ pivot.1) (inputs∩pivot.1)
  have h1 := Finset.card_union_add_card_inter inputs pivot.1
  rw [hu,hi,Finset.card_empty,Nat.add_zero] at h0
  unfold currentXorGreedyScore at positive
  omega

/-- Finite greedy loop; every actual reduction strictly decreases input weight. -/
def currentXorGreedyReduce (bank : List (Finset String × Bool))
    (row : Finset String × Bool) : Finset String × Bool :=
  match _chosen : currentXorGreedyBest row.1 bank with
  | none => row
  | some pivot => currentXorGreedyReduce bank (currentAffineAddRows row pivot)
termination_by row.1.card
decreasing_by
  exact current_xor_greedy_score_descent row.1 pivot
    (current_xor_greedy_best_sound row.1 bank pivot _chosen).2

/-- A full equation cancels a repeated output; union/OR is not this operation. -/
def currentXorGreedyEquation (output : String) (row : Finset String × Bool) :
    Finset String × Bool := (row.1 ∆ {output},row.2)

theorem current_xor_greedy_equation_add (output : String)
    (row pivot : Finset String × Bool) (value : String → Bool)
    (valid : currentAffineRowTruth pivot value) :
    currentAffineRowTruth (currentXorGreedyEquation output (currentAffineAddRows row pivot)) value ↔
      currentAffineRowTruth (currentXorGreedyEquation output row) value := by
  have equation : currentXorGreedyEquation output (currentAffineAddRows row pivot)=
      currentAffineAddRows (currentXorGreedyEquation output row) pivot := by
    apply Prod.ext
    · dsimp [currentXorGreedyEquation,currentAffineAddRows]
      ext name
      simp only [Finset.mem_symmDiff,Finset.mem_singleton]
      tauto
    · rfl
  rw [equation]
  exact current_affine_row_addition _ _ value valid

theorem current_xor_greedy_reduce_correct (bank : List (Finset String × Bool))
    (value : String → Bool) (valid : currentAffineSystemTruth bank value) (output : String)
    (row : Finset String × Bool) :
    currentAffineRowTruth (currentXorGreedyEquation output (currentXorGreedyReduce bank row)) value ↔
      currentAffineRowTruth (currentXorGreedyEquation output row) value := by
  have correct : ∀ n,∀ row : Finset String × Bool,row.1.card=n →
      (currentAffineRowTruth (currentXorGreedyEquation output (currentXorGreedyReduce bank row)) value ↔
        currentAffineRowTruth (currentXorGreedyEquation output row) value) := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      intro row hn
      rw [currentXorGreedyReduce]
      split
      · rfl
      · next pivot chosen =>
        have good := current_xor_greedy_best_sound row.1 bank pivot chosen
        have smaller := current_xor_greedy_score_descent row.1 pivot good.2
        exact (ih _ (by simpa only [← hn,currentAffineAddRows] using smaller) _ rfl).trans
          (current_xor_greedy_equation_add output row pivot value (valid pivot good.1))
  exact correct _ row rfl

def CurrentXorGreedyTruth (rows : List (String × (Finset String × Bool)))
    (value : String → Bool) : Prop :=
  ∀ row∈rows,currentAffineRowTruth (currentXorGreedyEquation row.1 row.2) value

/-- Append BOTH full equations, in exactly original-then-rewritten order. -/
def currentXorGreedyPass (bank : List (Finset String × Bool)) :
    List (String × (Finset String × Bool)) → List (String × (Finset String × Bool))
  | [] => []
  | row::rest =>
    let reduced := currentXorGreedyReduce bank row.2
    (row.1,reduced)::currentXorGreedyPass
      (bank++[currentXorGreedyEquation row.1 row.2,currentXorGreedyEquation row.1 reduced]) rest

theorem current_xor_greedy_pass_correct (bank : List (Finset String × Bool))
    (rows : List (String × (Finset String × Bool))) (value : String → Bool)
    (valid : currentAffineSystemTruth bank value) :
    CurrentXorGreedyTruth (currentXorGreedyPass bank rows) value ↔
      CurrentXorGreedyTruth rows value := by
  induction rows generalizing bank with
  | nil => simp [currentXorGreedyPass,CurrentXorGreedyTruth]
  | cons row rest ih =>
    let reduced := currentXorGreedyReduce bank row.2
    let originalEquation := currentXorGreedyEquation row.1 row.2
    let reducedEquation := currentXorGreedyEquation row.1 reduced
    have eqv := current_xor_greedy_reduce_correct bank value valid row.1 row.2
    simp only [currentXorGreedyPass,CurrentXorGreedyTruth,List.forall_mem_cons]
    change (currentAffineRowTruth reducedEquation value ∧
        CurrentXorGreedyTruth (currentXorGreedyPass (bank++[originalEquation,reducedEquation]) rest) value) ↔
      (currentAffineRowTruth originalEquation value ∧ CurrentXorGreedyTruth rest value)
    have extend (old : currentAffineRowTruth originalEquation value)
        (new : currentAffineRowTruth reducedEquation value) :
        currentAffineSystemTruth (bank++[originalEquation,reducedEquation]) value := by
      intro candidate member
      rcases List.mem_append.mp member with prior | later
      · exact valid candidate prior
      · simp at later
        rcases later with rfl | rfl
        · exact old
        · exact new
    constructor
    · rintro ⟨new,tail⟩
      have old := eqv.mp new
      exact ⟨old,(ih _ (extend old new)).mp tail⟩
    · rintro ⟨old,tail⟩
      have new := eqv.mpr old
      exact ⟨new,(ih _ (extend old new)).mpr tail⟩

theorem current_xor_greedy_pass_output_order (bank : List (Finset String × Bool))
    (rows : List (String × (Finset String × Bool))) :
    (currentXorGreedyPass bank rows).map Prod.fst=rows.map Prod.fst := by
  induction rows generalizing bank with
  | nil => rfl
  | cons row rest ih => simp only [currentXorGreedyPass,List.map_cons,ih]

theorem current_xor_greedy_empty_bank_complete
    (rows : List (String × (Finset String × Bool))) (value : String → Bool) :
    CurrentXorGreedyTruth (currentXorGreedyPass [] rows) value ↔ CurrentXorGreedyTruth rows value := by
  exact current_xor_greedy_pass_correct [] rows value (by intro row h;simp at h)

theorem current_xor_greedy_overlap_corrected (a b c o p : Bool) :
    (o=Bool.xor a b ∧ o=Bool.xor (Bool.xor a b) c ∧ p=Bool.xor o c) ↔
      (o=Bool.xor a b ∧ o=Bool.xor o c ∧ p=o) := by
  cases a <;> cases b <;> cases c <;> cases o <;> cases p <;> decide

theorem current_xor_greedy_overlap_OR_counterexample :
    (true=Bool.xor true false ∧ true=Bool.xor (Bool.xor true false) false ∧
      true=Bool.xor true false) ∧
      ¬(true=Bool.xor true false ∧ true=Bool.xor true false ∧ true=false) := by
  decide

end CryptoQUBO
