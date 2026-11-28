module
public import CryptoQUBO.CurrentCnfWholeJointWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_filtered_full30_joint_witness {N : Nat} (names : Fin N ↪o String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none ↔ key∈variableKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (old : String → Option PesTaggedMetadata) (ho : cnfPreludeTaggedReserved used old)
    (originalRows : List (List Int)) (hd : originalRows.Nodup)
    (hl : ∀ row∈originalRows,row.Nodup) (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (initial : PesNamedSparseState String) (hs : cnfCommonStoreReserved used initial)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hcover : ∀ name∈(cnfFilteredFull30Caller variableKeys used vm (fun _ => none) originalRows initial).2.1,
      ∃ i,names i=name)
    (original : String → Bool) (hc : cnfPreludeTaggedConsistent old original)
    (ht : ∀ row∈originalRows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true) :
    ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      cnfPreludeTaggedConsistent (cnfShortTaggedMetadata old
        (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) originalRows initial).2.2.2.1) x ∧
      pesNamedFiniteEnergy names
        (cnfFilteredFull30Caller variableKeys used vm (fun _ => none) originalRows initial).2.2.2.2 x=
          pesNamedFiniteEnergy names initial original := by
  let rows := cnfRemoveTautologies originalRows
  let firstGroups := cnfBinaryThreeFinder rows
  let order := List.finRange firstGroups.length
  let groups := cnfCommonFilteredFind rows (cnfCommonTaggedExcluded firstGroups)
  let base := cnfCallerSourceBase rows variableKeys
  let start := cnfFirstFinderSourceCounter rows order
  have hsub : ∀ row∈rows,row∈originalRows := fun row hm =>
    ((current_cnf_remove_tautologies_member originalRows row).mp hm).1
  have hdR : rows.Nodup := hd.filter _
  have hlR : ∀ row∈rows,row.Nodup := fun row hm => hl row (hsub row hm)
  have hnR : ∀ row∈rows,∀ lit∈row,lit≠0 := fun row hm => hn row (hsub row hm)
  have hlookup : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name :=
    fun row hm => hinputs row (hsub row hm)
  have hreserved : ∀ row∈rows,∀ lit∈row,(vm lit.natAbs).getD ""∈used := by
    intro row hm lit hlit
    obtain ⟨name,he⟩ := hlookup row hm lit hlit
    simpa only [he,Option.getD_some] using hv lit.natAbs name he
  have hfirst : ∀ j∈order,∀ i,(vm (cnfFirstFinderIds rows j i)).getD ""∈used := by
    intro j _ i
    obtain ⟨name,he⟩ := current_cnf_first_finder_coordinate_input rows vm hlookup j i
    simpa only [he,Option.getD_some] using hv _ name he
  have hf : ∀ j,cnfGroupPacketFeasible (cnfFirstFinderCoeff rows j)
      (cnfGroupMask ((firstGroups.get j).map (cnfGroupIncidenceRow (cnfFirstFinderIds rows j)))) :=
    fun j => (current_cnf_first_finder_selected_packet originalRows hl j).2
  have hfirstZero := (current_cnf_first_named_penalty_correct vm (cnfFirstFinderIds rows)
    (cnfFirstFinderCoeff rows) (fun j => firstGroups.get j) hf
    (current_cnf_first_finder_incidence rows) order original).2.mpr
    (fun j _ row hr => ht row (hsub row
      (current_cnf_binary_three_finder_subgroup rows _ (List.get_mem _ j) row hr)))
  let physicalNames := cnfCommonTraceNames used start groups.length
  let physicalMap := cnfCommonInventoryVarMap used start groups.length vm
  have hdecode : ∀ key,physicalNames (physicalMap key)=(vm key).getD "" :=
    current_cnf_common_trace_index_varmap used start groups.length vm hv
  have hp : ∀ row∈rows,∀ lit∈row,physicalNames (physicalMap lit.natAbs)∈used := by
    intro row hm lit hlit
    rw [hdecode]
    exact hreserved row hm lit hlit
  obtain ⟨ha,hb,hr⟩ := current_cnf_common_indexed_reservations physicalNames physicalMap
    rows (cnfCommonTaggedExcluded firstGroups) hdR hlR hnR used hp
  have hevent := current_cnf_common_dictionary_event_physical used start vm hv groups
  have hi : ∀ j : Fin groups.length,cnfCommonCoupledInputs used (cnfCommonDictionaryEvent vm groups j) := by
    intro j
    rw [←congrFun hevent j]
    refine ⟨ha j,hb j,?_⟩
    intro row hm
    obtain ⟨r,hrmem,rfl⟩ := List.mem_map.mp hm
    exact hr j r hrmem
  have hphysicalTruth := (current_cnf_common_indexed_ternary_truth physicalNames physicalMap
    rows firstGroups hdR hlR hnR original).mpr (by
      intro row hm _
      simpa only [hdecode] using ht row (hsub row hm))
  have hcommon : ∀ j : Fin groups.length,∀ row∈(cnfCommonDictionaryEvent vm groups j).1.2,
      cnfCommonAuxTruth row.1 (original ((vm (groups.get j).1.1).getD ""))
        (original ((vm (groups.get j).1.2).getD "")) (original row.2)=true := by
    intro j row hm
    have hj := hphysicalTruth j (by simp)
    rw [←congrFun hevent j] at hm
    obtain ⟨r,hrmem,he⟩ := List.mem_map.mp hm
    subst row
    simpa only [cnfCommonPhysicalEvent,hdecode] using hj r hrmem
  have hresZero : cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => (vm v).getD "")
      rows (cnfFirstFinderExcluded rows)) original=0 :=
    (current_cnf_residual_zero _ _ _ original).mpr (fun row hm => Or.inr (Or.inr (ht row (hsub row hm))))
  apply current_cnf_whole_full30_joint_witness names base start used vm (fun _ => none) old
    (cnfFirstFinderIds rows) (cnfFirstFinderCoeff rows) order groups rows (cnfFirstFinderExcluded rows)
    initial ho (by intro name value he;cases he) hs
    (current_cnf_caller_source_base_variable rows variableKeys vm (fun key hk => (hkeys key).mp hk))
    (current_cnf_common_finder_read_bounds base rows (cnfCommonTaggedExcluded firstGroups) hdR hlR hnR
      (current_cnf_caller_source_base_literal rows variableKeys))
    hfirst hi hreserved hlookup hcover original hc hfirstZero hcommon hresZero

end CryptoQUBO
