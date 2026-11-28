module
public import CryptoQUBO.CurrentCnfNussleinClauseInput
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinPrefixMap (base start : Nat) (used : List String)
    (vm : Nat → Option String) (count taken : Nat) : Nat → Option String :=
  cnfCommonAllocationVarMap base start vm ((cnfCommonAllocationLabels used start count).take taken)

theorem current_cnf_nusslein_prefix_map_below (base start : Nat) (used : List String)
    (vm : Nat → Option String) (count taken key : Nat) (hk : key≤base) :
    cnfNussleinPrefixMap base start used vm count taken key=vm key := by
  apply current_cnf_common_allocation_varmap_below
  unfold cnfCommonAllocationKey
  omega

theorem current_cnf_nusslein_prefix_map_full (base start : Nat) (used : List String)
    (vm : Nat → Option String) (count : Nat) :
    cnfNussleinPrefixMap base start used vm count count=
      cnfCommonAllocationVarMap base start vm (cnfCommonAllocationLabels used start count) := by
  unfold cnfNussleinPrefixMap
  rw [List.take_of_length_le (by rw [current_cnf_common_allocation_labels_length])]

theorem current_cnf_nusslein_final_aux_read (base start : Nat) (used : List String)
    (vm : Nat → Option String) (count : Nat) (j : Fin count) :
    (cnfNussleinPrefixMap base start used vm count count (base+start+1+j.val)).getD ""=
      pesFreshAuxLabels used (fun k : Fin count => "s" ++ toString (start+k.val)) j := by
  rw [current_cnf_nusslein_prefix_map_full]
  have he : base+start+1+j.val=cnfCommonAllocationKey base start j.val := by
    unfold cnfCommonAllocationKey;omega
  rw [he,current_cnf_common_allocation_varmap_fresh_labels]
  rfl

def cnfNussleinPhaseNames (base start : Nat) (used : List String) (vm : Nat → Option String)
    (rows : List (List Int)) (taken : Fin rows.length → Nat) (i : Fin 3) : Fin rows.length → String :=
  fun j => cnfNussleinRowName (cnfNussleinPrefixMap base start used vm rows.length (taken j)) (rows.get j) i

theorem current_cnf_nusslein_phase_names_snapshot (base start : Nat) (used : List String)
    (vm : Nat → Option String) (rows : List (List Int)) (hl : ∀ row∈rows,row.length=3)
    (hb : ∀ row∈rows,∀ lit∈row,lit.natAbs≤base) (taken : Fin rows.length → Nat) (i : Fin 3) :
    cnfNussleinPhaseNames base start used vm rows taken i=
      fun j => cnfNussleinRowName vm (rows.get j) i := by
  funext j
  unfold cnfNussleinPhaseNames cnfNussleinRowName
  rw [current_cnf_nusslein_prefix_map_below]
  exact hb _ (List.get_mem _ j) _
    (current_cnf_nusslein_row_literal_member _ (hl _ (List.get_mem _ j)) i)

-- Metadata reads vm immediately after that allocation; emission reads final vm.
def cnfNussleinDynamicHelper (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (rows : List (List Int)) (initial : PesNamedSparseState String) :
    Nat × (Nat → Option String) × (String → Option (List String × Nat × Nat)) × PesNamedSparseState String :=
  let count := rows.length
  let finalMap := cnfNussleinPrefixMap base start used vm count count
  let kind := fun j : Fin count => cnfNussleinRowKind (rows.get j)
  let labels := pesFreshAuxLabels used (fun j : Fin count => "s" ++ toString (start+j.val))
  let metaNames := cnfNussleinPhaseNames base start used vm rows (fun j => j.val+1)
  let finalNames := cnfNussleinPhaseNames base start used vm rows (fun _ => count)
  (start+count,finalMap,
    cnfNussleinMetadataRun kind (metaNames 0) (metaNames 1) (metaNames 2) labels (List.finRange count) metadata,
    cnfNussleinNamedRun kind (finalNames 0) (finalNames 1) (finalNames 2)
      (fun j => (finalMap (base+start+1+j.val)).getD "") (List.finRange count) initial)

theorem current_cnf_nusslein_dynamic_helper_snapshot (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (rows : List (List Int)) (hl : ∀ row∈rows,row.length=3)
    (hb : ∀ row∈rows,∀ lit∈row,lit.natAbs≤base) (initial : PesNamedSparseState String) :
    cnfNussleinDynamicHelper base start used vm metadata rows initial=
      cnfNussleinDictionaryHelper base start used vm metadata rows initial := by
  have hmeta := current_cnf_nusslein_phase_names_snapshot base start used vm rows hl hb (fun j => j.val+1)
  have hfinal := current_cnf_nusslein_phase_names_snapshot base start used vm rows hl hb (fun _ => rows.length)
  have haux : (fun j : Fin rows.length =>
      (cnfNussleinPrefixMap base start used vm rows.length rows.length (base+start+1+j.val)).getD "")=
        pesFreshAuxLabels used (fun k : Fin rows.length => "s" ++ toString (start+k.val)) := by
    funext j;exact current_cnf_nusslein_final_aux_read base start used vm rows.length j
  simp only [cnfNussleinDynamicHelper,cnfNussleinDictionaryHelper,cnfNussleinHelperResult,
    hmeta 0,hmeta 1,hmeta 2,hfinal 0,hfinal 1,hfinal 2]
  rw [haux,current_cnf_nusslein_prefix_map_full,current_cnf_common_allocation_labels_ofFn]

theorem current_cnf_nusslein_dynamic_helper_zero_set (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option (List String × Nat × Nat)) (rows : List (List Int))
    (hl : ∀ row∈rows,row.length=3) (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (hb : ∀ row∈rows,∀ lit∈row,lit.natAbs≤base)
    (hinput : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used) (original : String → Bool) :
    let names := cnfCommonTraceNames used start rows.length
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinDynamicHelper base start used vm metadata rows initial).2.2.2 x=
        pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈rows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  rw [current_cnf_nusslein_dynamic_helper_snapshot base start used vm metadata rows hl hb initial]
  exact current_cnf_nusslein_dictionary_helper_zero_set base start used vm hv metadata rows hl hn hinput initial hs original

end CryptoQUBO
