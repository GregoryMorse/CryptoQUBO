module
public import CryptoQUBO.CurrentCnfCommonIndexedReservation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonFinderFamilyRun {N : Nat} (names : Fin N → String) (varmap : Nat → Fin N)
    (groups : List ((Nat × Nat) × List (List Int))) (s : Fin groups.length → Fin N)
    (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  cnfCommonFamilyRun names (cnfCommonIndexedPhysicalRows groups varmap)
    (cnfCommonIndexedColumn groups) (fun j => varmap (groups.get j).1.1)
    (fun j => varmap (groups.get j).1.2) s (List.finRange groups.length) initial

theorem current_cnf_common_finder_family_nonnegative {N : Nat} (names : Fin N ↪o String)
    (varmap : Nat → Fin N) (groups : List ((Nat × Nat) × List (List Int)))
    (s : Fin groups.length → Fin N) (initial : PesNamedSparseState String)
    (used : List String) (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (x original : String → Bool) (hx : ∀ name∈used,x name=original name) :
    0≤pesNamedFiniteEnergy names (cnfCommonFinderFamilyRun names varmap groups s initial) x-
      pesNamedFiniteEnergy names initial original := by
  exact current_cnf_common_family_extension_nonnegative names _ _
    (current_cnf_common_indexed_physical_choice groups varmap) _ _ s _ initial used hs x original hx

theorem current_cnf_common_finder_family_zero_set {N : Nat} (names : Fin N ↪o String)
    (varmap : Nat → Fin N) (originalRows : List (List Int)) (priorGroups : List (List (List Int)))
    (hd : originalRows.Nodup) (hl : ∀ row∈originalRows,row.Nodup)
    (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (initial : PesNamedSparseState String) (used : List String)
    (hr : ∀ row∈originalRows,∀ lit∈row,names (varmap lit.natAbs)∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    let groups := cnfCommonFilteredFind originalRows (cnfCommonTaggedExcluded priorGroups)
    ∀ (s : Fin groups.length → Fin N) (candidates : Fin groups.length → String),
      (∀ j,names (s j)=pesFreshAuxLabels used candidates j) →
      ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        pesNamedFiniteEnergy names (cnfCommonFinderFamilyRun names varmap groups s initial) x=
          pesNamedFiniteEnergy names initial original) ↔
        ∀ row∈originalRows,row.length=3 → cnfSignedTruth row (fun v => original (names (varmap v)))=true) := by
  intro groups s candidates halloc
  obtain ⟨ha,hb,hrows⟩ := current_cnf_common_indexed_reservations names varmap originalRows
    (cnfCommonTaggedExcluded priorGroups) hd hl hn used hr
  exact (current_cnf_common_family_fresh_zero_set names _ _
    (current_cnf_common_indexed_physical_choice groups varmap) _ _ s _ initial used candidates
    halloc ha hb hrows hs original).trans
    (current_cnf_common_indexed_ternary_truth names varmap originalRows priorGroups hd hl hn original)

theorem current_cnf_common_finder_family_residual_zero_set {N : Nat} (names : Fin N ↪o String)
    (varmap : Nat → Fin N) (originalRows : List (List Int)) (priorGroups : List (List (List Int)))
    (hd : originalRows.Nodup) (hl : ∀ row∈originalRows,row.Nodup)
    (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (initial : PesNamedSparseState String) (used : List String)
    (hr : ∀ row∈originalRows,∀ lit∈row,names (varmap lit.natAbs)∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    let groups := cnfCommonFilteredFind originalRows (cnfCommonTaggedExcluded priorGroups)
    ∀ (s : Fin groups.length → Fin N) (candidates : Fin groups.length → String),
      (∀ j,names (s j)=pesFreshAuxLabels used candidates j) →
      (((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        pesNamedFiniteEnergy names (cnfCommonFinderFamilyRun names varmap groups s initial) x=
          pesNamedFiniteEnergy names initial original) ∧
        (∀ row∈originalRows,row.length≠3 → cnfSignedTruth row (fun v => original (names (varmap v)))=true)) ↔
        ∀ row∈originalRows,cnfSignedTruth row (fun v => original (names (varmap v)))=true) := by
  intro groups s candidates halloc
  rw [current_cnf_common_finder_family_zero_set names varmap originalRows priorGroups
    hd hl hn initial used hr hs original s candidates halloc]
  constructor
  · rintro ⟨ht,hr⟩ row hm
    by_cases hn : row.length=3
    · exact ht row hm hn
    · exact hr row hm hn
  · intro h
    exact ⟨fun row hm _ => h row hm,fun row hm _ => h row hm⟩

end CryptoQUBO
