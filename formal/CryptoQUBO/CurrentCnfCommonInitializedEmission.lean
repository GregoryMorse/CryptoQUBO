module
public import CryptoQUBO.CurrentCnfCommonEncodeGroup
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonPhysicalRows {N : Nat} (codes : List (Fin 8 × Nat)) (varmap : Nat → Fin N) :
    List (Fin 8 × Fin N) := codes.map (fun code => (code.1,varmap code.2))

theorem current_cnf_common_physical_kinds {N : Nat} (codes : List (Fin 8 × Nat))
    (varmap : Nat → Fin N) : (cnfCommonPhysicalRows codes varmap).map Prod.fst=codes.map Prod.fst := by
  simp [cnfCommonPhysicalRows,List.map_map,Function.comp_def]

theorem current_cnf_common_encoded_physical_truth {N : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (rows : List (List Int)) (key : Nat × Nat)
    (codes : List (Fin 8 × Nat)) (h : cnfCommonEncodeRows key rows=some codes)
    (original : String → Bool) :
    (∀ row∈cnfCommonPhysicalRows codes varmap,
      cnfCommonAuxTruth row.1 (original (names (varmap key.1))) (original (names (varmap key.2)))
        (original (names row.2))=true) ↔
      ∀ row∈rows,cnfSignedTruth row (fun v => original (names (varmap v)))=true := by
  rw [←current_cnf_common_encode_rows_truth rows key codes h (fun v => original (names (varmap v)))]
  constructor
  · intro ht code hc
    exact ht (code.1,varmap code.2) (List.mem_map.mpr ⟨code,hc,rfl⟩)
  · intro ht row hr
    obtain ⟨code,hc,rfl⟩ := List.mem_map.mp hr
    exact ht code hc

theorem current_cnf_common_encoded_allocated_zero_set {N : Nat} (names : Fin N ↪o String)
    (varmap : Nat → Fin N) (rows : List (List Int)) (key : Nat × Nat)
    (codes : List (Fin 8 × Nat)) (he : cnfCommonEncodeRows key rows=some codes)
    (column : Fin 10) (hc : cnfCommonAuxChoice (codes.map Prod.fst)=some column)
    (s : Fin N) (initial : PesNamedSparseState String) (used : List String)
    (candidate : String) (halloc : names s=pesFreshName used candidate)
    (ha : names (varmap key.1)∈used) (hb : names (varmap key.2)∈used)
    (hr : ∀ row∈rows,∀ lit∈row,names (varmap lit.natAbs)∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names (cnfCommonPhysicalRows codes varmap)
        (fun kind => cnfCommonAuxPacketAt kind column) (varmap key.1) (varmap key.2) s initial) x=
          pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈rows,cnfSignedTruth row (fun v => original (names (varmap v)))=true := by
  have hchoice : cnfCommonAuxChoice ((cnfCommonPhysicalRows codes varmap).map Prod.fst)=some column := by
    simpa only [current_cnf_common_physical_kinds] using hc
  have hreserved := current_cnf_common_encode_rows_third_reserved names varmap used rows key codes he hr
  have hphys : ∀ row∈cnfCommonPhysicalRows codes varmap,names row.2∈used := by
    intro row hm
    obtain ⟨code,hcode,rfl⟩ := List.mem_map.mp hm
    exact hreserved code hcode
  exact (current_cnf_common_allocated_zero_set names (cnfCommonPhysicalRows codes varmap) column hchoice
    (varmap key.1) (varmap key.2) s initial used candidate halloc ha hb hphys hs original).trans
      (current_cnf_common_encoded_physical_truth names varmap rows key codes he original)

theorem current_cnf_common_initialized_emission_zero_set {N : Nat} (names : Fin N ↪o String)
    (varmap : Nat → Fin N) (originalRows : List (List Int)) (excluded : List Int → Bool)
    (hd : originalRows.Nodup) (hl : ∀ row∈originalRows,row.Nodup)
    (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (group : (Nat × Nat) × List (List Int)) (hg : group∈cnfCommonFilteredFind originalRows excluded)
    (s : Fin N) (initial : PesNamedSparseState String) (used : List String)
    (candidate : String) (halloc : names s=pesFreshName used candidate)
    (hr : ∀ row∈originalRows,∀ lit∈row,names (varmap lit.natAbs)∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    ∃ codes column,cnfCommonEncodeRows group.1 group.2=some codes ∧ codes≠[] ∧
      cnfCommonAuxChoice (codes.map Prod.fst)=some column ∧
      ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names (cnfCommonPhysicalRows codes varmap)
          (fun kind => cnfCommonAuxPacketAt kind column) (varmap group.1.1) (varmap group.1.2) s initial) x=
            pesNamedFiniteEnergy names initial original) ↔
        ∀ row∈group.2,cnfSignedTruth row (fun v => original (names (varmap v)))=true) := by
  obtain ⟨codes,he,hne⟩ := current_cnf_common_filtered_group_encodes originalRows excluded hd hl hn group hg
  obtain ⟨column,hchoice,_,_⟩ := current_cnf_common_choice_exists (codes.map Prod.fst)
  have shape := current_cnf_common_filtered_find_group_shape originalRows excluded hd hl group hg
  have hlocal : ∀ row∈group.2,∀ lit∈row,names (varmap lit.natAbs)∈used :=
    fun row hm => hr row (shape.2.2 row hm).1
  obtain ⟨row,hrow⟩ := List.exists_mem_of_ne_nil group.2 shape.1
  have hp := current_cnf_common_row_key_endpoints row group.1 (shape.2.2 row hrow).2.2.2.2
  have ha : names (varmap group.1.1)∈used := by
    obtain ⟨lit,hm,heq⟩ := List.mem_map.mp hp.2.1
    rw [←heq]; exact hlocal row hrow lit hm
  have hb : names (varmap group.1.2)∈used := by
    obtain ⟨lit,hm,heq⟩ := List.mem_map.mp hp.2.2
    rw [←heq]; exact hlocal row hrow lit hm
  exact ⟨codes,column,he,hne,hchoice,
    current_cnf_common_encoded_allocated_zero_set names varmap group.2 group.1 codes he column hchoice
      s initial used candidate halloc ha hb hlocal hs original⟩

end CryptoQUBO
