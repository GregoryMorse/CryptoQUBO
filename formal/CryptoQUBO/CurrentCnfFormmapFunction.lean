module
public import CryptoQUBO.CurrentCnfFormmapCoordinates
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFormmapGroupFunction {n : Nat} (index : Nat → Option (Fin n))
    (group : List (List Int)) (u : Assignment n) : Bool :=
  group.all (fun row => row.any (fun lit =>
    match index lit.natAbs with
    | none => false
    | some i => Bool.xor (u i) (decide (lit<0))))

def cnfFormmapSortedFunction (group : List (List Int)) :
    Assignment (cnfFormmapGroupOrder group).length → Bool :=
  cnfFormmapGroupFunction (cnfFormmapGroupIndex group) group

def cnfFormmapGroupInputs (group : List (List Int)) (vm : Nat → Option String) :
    Fin (cnfFormmapGroupOrder group).length → String :=
  fun i => (vm ((cnfFormmapGroupOrder group).get i)).getD ""

theorem current_cnf_formmap_group_function {n : Nat} (index : Nat → Option (Fin n))
    (group : List (List Int)) (u : Assignment n) (x : Nat → Bool)
    (hi : ∀ row∈group,∀ lit∈row,∃ i,index lit.natAbs=some i ∧ u i=x lit.natAbs) :
    cnfFormmapGroupFunction index group u=true ↔
      ∀ row∈group,cnfSignedTruth row x=true := by
  have he (row : List Int) (hr : row∈group) :
      row.any (fun lit => match index lit.natAbs with
        | none => false | some i => Bool.xor (u i) (decide (lit<0)))=cnfSignedTruth row x := by
    unfold cnfSignedTruth
    apply Bool.eq_iff_iff.mpr
    simp only [List.any_eq_true]
    apply exists_congr
    intro lit
    apply and_congr_right
    intro hl
    obtain ⟨i,he,hv⟩ := hi row hr lit hl
    simp only [he,hv]
  simp only [cnfFormmapGroupFunction,List.all_eq_true]
  exact forall_congr' (fun row => forall_congr' (fun hr => by rw [he row hr]))

theorem current_cnf_formmap_sorted_function (group : List (List Int))
    (vm : Nat → Option String) (x : String → Bool) :
    cnfFormmapSortedFunction group (x ∘ cnfFormmapGroupInputs group vm)=true ↔
      ∀ row∈group,cnfSignedTruth row (fun key => x ((vm key).getD ""))=true := by
  apply current_cnf_formmap_group_function
  intro row hr lit hl
  obtain ⟨i,hi,hv⟩ := current_cnf_formmap_group_literal_access group row hr lit hl
  exact ⟨i,hi,by simp only [Function.comp_apply,cnfFormmapGroupInputs,hv]⟩

theorem current_cnf_formmap_group_function_empty {n : Nat}
    (index : Nat → Option (Fin n)) (u : Assignment n) :
    cnfFormmapGroupFunction index [] u=true := rfl

theorem current_cnf_formmap_group_function_empty_clause {n : Nat}
    (index : Nat → Option (Fin n)) (group : List (List Int)) (u : Assignment n)
    (he : []∈group) : cnfFormmapGroupFunction index group u=false := by
  cases hf : cnfFormmapGroupFunction index group u with
  | false => rfl
  | true =>
    have h := (List.all_eq_true.mp hf) [] he
    simp at h

end CryptoQUBO
