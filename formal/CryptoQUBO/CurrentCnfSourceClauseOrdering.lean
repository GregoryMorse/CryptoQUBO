module
public import CryptoQUBO.CurrentCnfPythonNormalizedGroupReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- This is the EXACT source tuple key, with the standard signed integer order.
def cnfSourceClauseSortKey (key : Finset Int) : Nat ×ₗ List Int :=
  toLex (key.card,key.sort (· ≤ ·))

theorem current_cnf_source_clause_compare (a b : Finset Int) :
    cnfSourceClauseLessEq a b =
      (compare (cnfSourceClauseSortKey a) (cnfSourceClauseSortKey b)).isLE := by
  rfl

theorem current_cnf_source_clause_key_injective :
    Function.Injective cnfSourceClauseSortKey := by
  intro a b same
  have lists := congrArg (fun key : Nat ×ₗ List Int => (ofLex key).2) same
  have sets := congrArg List.toFinset lists
  change (a.sort (· ≤ ·)).toFinset = (b.sort (· ≤ ·)).toFinset at sets
  simpa only [Finset.sort_toFinset] using sets

theorem current_cnf_source_clause_compare_antisymm (a b : Finset Int)
    (ab : cnfSourceClauseLessEq a b = true) (ba : cnfSourceClauseLessEq b a = true) : a = b := by
  rw [current_cnf_source_clause_compare] at ab ba
  apply current_cnf_source_clause_key_injective
  have compared := Std.OrientedCmp.isLE_antisymm (cmp := compare) ab ba
  change ((compare a.card b.card).then (compare (a.sort (· ≤ ·)) (b.sort (· ≤ ·)))) = .eq at compared
  obtain ⟨cards,lists⟩ := Ordering.then_eq_eq.mp compared
  have sameCards := Std.LawfulEqOrd.compare_eq_iff_eq.mp cards
  have sameLists := Std.LawfulEqOrd.compare_eq_iff_eq.mp lists
  exact congrArg (fun pair : Nat × List Int => toLex pair) (Prod.ext sameCards sameLists)

theorem current_cnf_source_clause_compare_trans (a b c : Finset Int)
    (ab : cnfSourceClauseLessEq a b = true) (bc : cnfSourceClauseLessEq b c = true) :
    cnfSourceClauseLessEq a c = true := by
  rw [current_cnf_source_clause_compare] at ab bc ⊢
  exact Std.TransOrd.isLE_trans ab bc

theorem current_cnf_source_clause_compare_total (a b : Finset Int) :
    cnfSourceClauseLessEq a b = true ∨ cnfSourceClauseLessEq b a = true := by
  rw [current_cnf_source_clause_compare,current_cnf_source_clause_compare]
  rw [Std.OrientedCmp.eq_swap (cmp := compare) (a := cnfSourceClauseSortKey b)
    (b := cnfSourceClauseSortKey a)]
  cases compare (cnfSourceClauseSortKey a) (cnfSourceClauseSortKey b) <;> decide

theorem current_cnf_source_clause_keys_sorted (keys : List (Finset Int)) :
    (keys.mergeSort cnfSourceClauseLessEq).Pairwise
      (fun a b => cnfSourceClauseLessEq a b = true) := by
  exact List.pairwise_mergeSort
    (fun a b c => current_cnf_source_clause_compare_trans a b c)
    (fun a b => by simpa only [Bool.or_eq_true] using current_cnf_source_clause_compare_total a b) keys

theorem current_cnf_source_clause_keys_sort_unique (keys other : List (Finset Int))
    (same : keys.Perm other) :
    keys.mergeSort cnfSourceClauseLessEq = other.mergeSort cnfSourceClauseLessEq := by
  have permutation : (keys.mergeSort cnfSourceClauseLessEq).Perm
      (other.mergeSort cnfSourceClauseLessEq) :=
    (List.mergeSort_perm _ _).trans (same.trans (List.mergeSort_perm _ _).symm)
  exact List.Perm.eq_of_pairwise
    (fun a b _ _ ab ba => current_cnf_source_clause_compare_antisymm a b ab ba)
    (current_cnf_source_clause_keys_sorted keys)
    (current_cnf_source_clause_keys_sorted other) permutation

end CryptoQUBO
