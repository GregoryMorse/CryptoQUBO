module
public import CryptoQUBO.CurrentCnfNussleinResidualZero
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinFinderGroups (original : List (List Int))
    (normalizeGroup : List (List Int) → List (List Int)) : List (List (List Int)) :=
  (cnfCommonFilteredFind original (fun _ => false)).map (fun g => normalizeGroup g.2)

theorem current_cnf_nusslein_finder_coverage (original : List (List Int))
    (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (normalizeGroup : List (List Int) → List (List Int))
    (hp : ∀ g∈cnfCommonFilteredFind original (fun _ => false),(normalizeGroup g.2).Perm g.2)
    (row : List Int) :
    row∈original ∧ cnfSignedTautology row=false ∧ row.length=3 ↔
      ∃ group∈cnfNussleinFinderGroups original normalizeGroup,row∈group := by
  have hc := current_cnf_common_filtered_find_coverage original (fun _ => false) hd hl row
  simp only [and_true] at hc
  apply hc.trans
  constructor
  · rintro ⟨g,hg,hr⟩
    exact ⟨normalizeGroup g.2,List.mem_map.mpr ⟨g,hg,rfl⟩,(hp g hg).mem_iff.mpr hr⟩
  · rintro ⟨group,hg,hr⟩
    have hh : group∈(cnfCommonFilteredFind original (fun _ => false)).map (fun g => normalizeGroup g.2) := hg
    obtain ⟨g,hgRaw,rfl⟩ := List.mem_map.mp hh
    exact ⟨g,hgRaw,(hp g hgRaw).mem_iff.mp hr⟩

theorem current_cnf_nusslein_finder_row (original : List (List Int))
    (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (normalizeGroup : List (List Int) → List (List Int))
    (hp : ∀ g∈cnfCommonFilteredFind original (fun _ => false),(normalizeGroup g.2).Perm g.2)
    (group : List (List Int)) (hg : group∈cnfNussleinFinderGroups original normalizeGroup)
    (row : List Int) (hr : row∈group) :
    row∈original ∧ cnfSignedTautology row=false ∧ row.length=3 :=
  (current_cnf_nusslein_finder_coverage original hd hl normalizeGroup hp row).mpr ⟨group,hg,hr⟩

theorem current_cnf_nusslein_finder_short_truth (original : List (List Int))
    (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (hlen : ∀ row∈original,row.length≤3)
    (normalizeGroup : List (List Int) → List (List Int))
    (hp : ∀ g∈cnfCommonFilteredFind original (fun _ => false),(normalizeGroup g.2).Perm g.2)
    (x : Nat → Bool) :
    ((∀ group∈cnfNussleinFinderGroups original normalizeGroup,∀ row∈group,cnfSignedTruth row x=true) ∧
      (∀ row∈cnfRemoveTautologies original,row.length≤2 → cnfSignedTruth row x=true)) ↔
      ∀ row∈original,cnfSignedTruth row x=true := by
  constructor
  · rintro ⟨hg,hs⟩ row hr
    cases ht : cnfSignedTautology row with
    | true => exact current_cnf_signed_tautology_truth row x ht
    | false =>
      by_cases hshort : row.length≤2
      · exact hs row ((current_cnf_remove_tautologies_member original row).mpr ⟨hr,ht⟩) hshort
      · have hthree : row.length=3 := by have hb := hlen row hr;omega
        obtain ⟨group,hm,hrow⟩ := (current_cnf_nusslein_finder_coverage original hd hl normalizeGroup hp row).mp
          ⟨hr,ht,hthree⟩
        exact hg group hm row hrow
  · intro h
    constructor
    · intro group hg row hr
      exact h row (current_cnf_nusslein_finder_row original hd hl normalizeGroup hp group hg row hr).1
    · intro row hr _
      exact h row ((current_cnf_remove_tautologies_member original row).mp hr).1

end CryptoQUBO
