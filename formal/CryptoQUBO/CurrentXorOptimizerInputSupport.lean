module
public import CryptoQUBO.CurrentXorCanonicalCaller
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Full original output equation, including repeated/aliased input names. -/
def CurrentXorOptimizerTupleTruth (row : String × (List String × Bool))
    (value : String → Bool) : Prop :=
  value row.1=Bool.xor (currentXorListParity row.2.1 value) row.2.2

/-- Corrected source calls the EXISTING toggle loop on output followed by inputs. -/
def currentXorOptimizerFullSupport (row : String × (List String × Bool)) : Finset String :=
  currentXorOddSupport (row.1::row.2.1)

/-- Historical source conversion; retained solely for the precise failing scope. -/
def currentXorOptimizerUnionSupport (row : String × (List String × Bool)) : Finset String :=
  insert row.1 row.2.1.toFinset

theorem current_xor_optimizer_full_support_truth (row : String × (List String × Bool))
    (value : String → Bool) :
    (currentXorSetParity (currentXorOptimizerFullSupport row) value=row.2.2) ↔
      CurrentXorOptimizerTupleTruth row value := by
  rw [currentXorOptimizerFullSupport,current_xor_odd_support_parity]
  change (Bool.xor (value row.1) (currentXorListParity row.2.1 value)=row.2.2) ↔
    value row.1=Bool.xor (currentXorListParity row.2.1 value) row.2.2
  cases value row.1 <;> cases currentXorListParity row.2.1 value <;> cases row.2.2 <;> decide

/-- BOTH zero-support cases are conserved; parity=true is not silently dropped. -/
theorem current_xor_optimizer_empty_support_truth (row : String × (List String × Bool))
    (empty : currentXorOptimizerFullSupport row=∅) (value : String → Bool) :
    CurrentXorOptimizerTupleTruth row value ↔ row.2.2=false := by
  rw [← current_xor_optimizer_full_support_truth,empty]
  change (false=row.2.2) ↔ row.2.2=false
  exact eq_comm

theorem current_xor_optimizer_full_support_raw_inventory
    (row : String × (List String × Bool)) :
    currentXorOptimizerFullSupport row ⊆ (row.1::row.2.1).toFinset := by
  have foldSubset (names : List String) (initial : Finset String) :
      names.foldl currentXorToggle initial ⊆ initial∪names.toFinset := by
    induction names generalizing initial with
    | nil => simp
    | cons head tail ih =>
      intro name member
      have h := ih (currentXorToggle initial head) member
      rcases Finset.mem_union.mp h with old | later
      · by_cases present : head∈initial
        · have inside : name∈initial := Finset.mem_of_mem_erase (by
            simpa only [currentXorToggle,ite_eq_left present] using old)
          exact Finset.mem_union_left _ inside
        · have inside : name=head ∨ name∈initial := by
            simpa only [currentXorToggle,ite_eq_right present,Finset.mem_insert] using old
          rcases inside with rfl | inside
          · exact Finset.mem_union_right _ (by simp)
          · exact Finset.mem_union_left _ inside
      · exact Finset.mem_union_right _ (by simpa only [List.toFinset_cons,Finset.mem_insert] using Or.inr later)
  simpa only [currentXorOptimizerFullSupport,currentXorOddSupport,Finset.empty_union] using
    foldSubset (row.1::row.2.1) ∅

/-- Kernel-checkable input-codec counterexample from the direct native probe.
    It does not claim the full caller reaches this tuple. -/
theorem current_xor_optimizer_union_alias_counterexample :
    ∃ (row : String × (List String × Bool)) (value : String → Bool),
      row.2.1.Nodup ∧ CurrentXorOptimizerTupleTruth row value ∧
      currentXorSetParity (currentXorOptimizerUnionSupport row) value≠row.2.2 := by
  refine ⟨("a",(["a","d"],false)),(fun name => name=="a"),by decide,?_,?_⟩
  · unfold CurrentXorOptimizerTupleTruth currentXorListParity
    decide
  · decide

end CryptoQUBO
