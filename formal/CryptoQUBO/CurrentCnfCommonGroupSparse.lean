module
public import CryptoQUBO.CurrentCnfCommonAuxSparseEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonGroupSparseRun {N : Nat} (names : Fin N → String)
    (rows : List (Fin 8 × Fin N)) (packets : Fin 8 → Fin 11 → Int)
    (a b s : Fin N) (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  rows.foldl (fun state row => pesNamedEmissionEventRun state
    (cnfCommonAuxEvents (packets row.1) (names a) (names b) (names row.2) (names s))) initial

def cnfCommonGroupBitRows {N : Nat} (names : Fin N → String)
    (rows : List (Fin 8 × Fin N)) (x : String → Bool) : List (Fin 8 × Bool) :=
  rows.map (fun row => (row.1,x (names row.2)))

theorem current_cnf_common_group_sparse_energy {N : Nat} (names : Fin N ↪o String)
    (rows : List (Fin 8 × Fin N)) (packets : Fin 8 → Fin 11 → Int)
    (a b s : Fin N) (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rows packets a b s initial) x=
      pesNamedFiniteEnergy names initial x+
        cnfCommonAuxGroupEnergy (cnfCommonGroupBitRows names rows x) packets
          (x (names a)) (x (names b)) (x (names s)) := by
  induction rows generalizing initial with
  | nil => simp [cnfCommonGroupSparseRun,cnfCommonGroupBitRows,cnfCommonAuxGroupEnergy]
  | cons row rest ih =>
    change pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rest packets a b s
      (pesNamedEmissionEventRun initial
        (cnfCommonAuxEvents (packets row.1) (names a) (names b) (names row.2) (names s)))) x=_
    rw [ih,current_cnf_common_aux_sparse_energy]
    simp only [cnfCommonGroupBitRows,cnfCommonAuxGroupEnergy,List.map_cons,List.sum_cons]
    omega

theorem current_cnf_common_group_bit_kinds {N : Nat} (names : Fin N → String)
    (rows : List (Fin 8 × Fin N)) (x : String → Bool) :
    (cnfCommonGroupBitRows names rows x).map Prod.fst=rows.map Prod.fst := by
  simp [cnfCommonGroupBitRows,List.map_map,Function.comp_def]

theorem current_cnf_common_group_selected_nonnegative {N : Nat} (names : Fin N ↪o String)
    (rows : List (Fin 8 × Fin N)) (column : Fin 10)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column)
    (a b s : Fin N) (initial : PesNamedSparseState String) (x : String → Bool) :
    0≤pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rows
      (fun kind => cnfCommonAuxPacketAt kind column) a b s initial) x-
        pesNamedFiniteEnergy names initial x := by
  have hchoice : cnfCommonAuxChoice ((cnfCommonGroupBitRows names rows x).map Prod.fst)=some column := by
    simpa only [current_cnf_common_group_bit_kinds] using hc
  have hn := (current_cnf_common_choice_group_energy _ column hchoice (x (names a)) (x (names b))).1 (x (names s))
  rw [current_cnf_common_group_sparse_energy]
  omega

theorem current_cnf_common_group_selected_zero_truth {N : Nat} (names : Fin N ↪o String)
    (rows : List (Fin 8 × Fin N)) (column : Fin 10)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column)
    (a b s : Fin N) (initial : PesNamedSparseState String) (x : String → Bool)
    (hz : pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rows
      (fun kind => cnfCommonAuxPacketAt kind column) a b s initial) x=
        pesNamedFiniteEnergy names initial x) :
    ∀ row∈rows,cnfCommonAuxTruth row.1 (x (names a)) (x (names b)) (x (names row.2))=true := by
  have hchoice : cnfCommonAuxChoice ((cnfCommonGroupBitRows names rows x).map Prod.fst)=some column := by
    simpa only [current_cnf_common_group_bit_kinds] using hc
  have he := (current_cnf_common_choice_group_energy _ column hchoice (x (names a)) (x (names b))).2
  have hg : cnfCommonAuxGroupEnergy (cnfCommonGroupBitRows names rows x)
      (fun kind => cnfCommonAuxPacketAt kind column) (x (names a)) (x (names b)) (x (names s))=0 := by
    rw [current_cnf_common_group_sparse_energy] at hz
    omega
  have ht := he.mp ⟨x (names s),hg⟩
  intro row hr
  exact ht (row.1,x (names row.2)) (List.mem_map.mpr ⟨row,hr,rfl⟩)

theorem current_cnf_common_group_selected_prescribed_zero {N : Nat} (names : Fin N ↪o String)
    (rows : List (Fin 8 × Fin N)) (column : Fin 10)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column)
    (a b s : Fin N) (initial : PesNamedSparseState String) (x : String → Bool)
    (hw : x (names s)=cnfCommonAuxSub column (x (names a)) (x (names b)))
    (ht : ∀ row∈rows,cnfCommonAuxTruth row.1 (x (names a)) (x (names b)) (x (names row.2))=true) :
    pesNamedFiniteEnergy names (cnfCommonGroupSparseRun names rows
      (fun kind => cnfCommonAuxPacketAt kind column) a b s initial) x=
        pesNamedFiniteEnergy names initial x := by
  have hchoice : cnfCommonAuxChoice ((cnfCommonGroupBitRows names rows x).map Prod.fst)=some column := by
    simpa only [current_cnf_common_group_bit_kinds] using hc
  have hb : ∀ row∈cnfCommonGroupBitRows names rows x,
      cnfCommonAuxTruth row.1 (x (names a)) (x (names b)) row.2=true := by
    intro row hr
    obtain ⟨original,ho,rfl⟩ := List.mem_map.mp hr
    exact ht original ho
  have he := current_cnf_common_choice_prescribed_zero _ column hchoice (x (names a)) (x (names b)) hb
  rw [current_cnf_common_group_sparse_energy,hw,he,add_zero]

end CryptoQUBO
