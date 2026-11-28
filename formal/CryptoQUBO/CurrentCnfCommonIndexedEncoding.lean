module
public import CryptoQUBO.CurrentCnfCommonFinderConjunction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonIndexedCodes (groups : List ((Nat × Nat) × List (List Int)))
    (j : Fin groups.length) : List (Fin 8 × Nat) :=
  (cnfCommonEncodeRows (groups.get j).1 (groups.get j).2).getD []

def cnfCommonIndexedColumn (groups : List ((Nat × Nat) × List (List Int)))
    (j : Fin groups.length) : Fin 10 :=
  (cnfCommonAuxChoice ((cnfCommonIndexedCodes groups j).map Prod.fst)).getD 0

def cnfCommonIndexedPhysicalRows {N : Nat} (groups : List ((Nat × Nat) × List (List Int)))
    (varmap : Nat → Fin N) (j : Fin groups.length) : List (Fin 8 × Fin N) :=
  cnfCommonPhysicalRows (cnfCommonIndexedCodes groups j) varmap

theorem current_cnf_common_indexed_codes_spec (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (hn : ∀ row∈original,∀ lit∈row,lit≠0)
    (j : Fin (cnfCommonFilteredFind original excluded).length) :
    cnfCommonEncodeRows ((cnfCommonFilteredFind original excluded).get j).1
      ((cnfCommonFilteredFind original excluded).get j).2=
      some (cnfCommonIndexedCodes (cnfCommonFilteredFind original excluded) j) ∧
      cnfCommonIndexedCodes (cnfCommonFilteredFind original excluded) j≠[] := by
  obtain ⟨codes,he,hne⟩ := current_cnf_common_filtered_group_encodes original excluded hd hl hn
    _ (List.get_mem _ j)
  simpa only [cnfCommonIndexedCodes,he,Option.getD_some] using And.intro he hne

theorem current_cnf_common_indexed_column_spec
    (groups : List ((Nat × Nat) × List (List Int))) (j : Fin groups.length) :
    cnfCommonAuxChoice ((cnfCommonIndexedCodes groups j).map Prod.fst)=
      some (cnfCommonIndexedColumn groups j) := by
  obtain ⟨column,hc,_,_⟩ := current_cnf_common_choice_exists
    ((cnfCommonIndexedCodes groups j).map Prod.fst)
  simpa only [cnfCommonIndexedColumn,hc,Option.getD_some] using hc

theorem current_cnf_common_indexed_physical_choice {N : Nat}
    (groups : List ((Nat × Nat) × List (List Int))) (varmap : Nat → Fin N)
    (j : Fin groups.length) :
    cnfCommonAuxChoice ((cnfCommonIndexedPhysicalRows groups varmap j).map Prod.fst)=
      some (cnfCommonIndexedColumn groups j) := by
  simpa only [cnfCommonIndexedPhysicalRows,current_cnf_common_physical_kinds] using
    current_cnf_common_indexed_column_spec groups j

theorem current_cnf_common_indexed_physical_truth {N : Nat}
    (names : Fin N → String) (varmap : Nat → Fin N)
    (groups : List ((Nat × Nat) × List (List Int)))
    (he : ∀ j,cnfCommonEncodeRows (groups.get j).1 (groups.get j).2=
      some (cnfCommonIndexedCodes groups j)) (x : String → Bool) :
    cnfCommonFamilyTruth names (cnfCommonIndexedPhysicalRows groups varmap)
      (fun j => varmap (groups.get j).1.1) (fun j => varmap (groups.get j).1.2)
      (List.finRange groups.length) x ↔
      ∀ group∈groups,∀ row∈group.2,cnfSignedTruth row (fun v => x (names (varmap v)))=true := by
  constructor
  · intro ht group hg
    obtain ⟨j,rfl⟩ := List.mem_iff_get.mp hg
    exact (current_cnf_common_encoded_physical_truth names varmap _ _ _ (he j) x).mp
      (ht j (by simp))
  · intro ht j _
    exact (current_cnf_common_encoded_physical_truth names varmap _ _ _ (he j) x).mpr
      (ht _ (List.get_mem _ j))

end CryptoQUBO
