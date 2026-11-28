module
public import CryptoQUBO.CurrentCnfWholeEnergySound
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_filtered_full30_energy_sound {N : Nat} (names : Fin N ↪o String)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hkeys : ∀ key,vm key≠none ↔ key∈variableKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (binary : String → Option ((String × String) × Nat))
    (originalRows : List (List Int)) (hd : originalRows.Nodup)
    (hl : ∀ row∈originalRows,row.Nodup) (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (initial : PesNamedSparseState String)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hcover : ∀ name∈(cnfFilteredFull30Caller variableKeys used vm binary originalRows initial).2.1,
      ∃ i,names i=name) (x : String → Bool) :
    0≤pesNamedFiniteEnergy names
      (cnfFilteredFull30Caller variableKeys used vm binary originalRows initial).2.2.2.2 x-
        pesNamedFiniteEnergy names initial x ∧
    (pesNamedFiniteEnergy names
      (cnfFilteredFull30Caller variableKeys used vm binary originalRows initial).2.2.2.2 x=
        pesNamedFiniteEnergy names initial x →
      ∀ row∈originalRows,cnfSignedTruth row (fun v => x ((vm v).getD ""))=true) := by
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
  have hfirstCorrect := current_cnf_first_named_penalty_correct vm (cnfFirstFinderIds rows)
    (cnfFirstFinderCoeff rows) (fun j => firstGroups.get j) hf
    (current_cnf_first_finder_incidence rows) order x
  have h := current_cnf_whole_full30_energy_components names base start used vm binary
    (cnfFirstFinderIds rows) (cnfFirstFinderCoeff rows) order groups rows (cnfFirstFinderExcluded rows)
    initial (current_cnf_caller_source_base_variable rows variableKeys vm (fun key hk => (hkeys key).mp hk))
    (current_cnf_common_finder_read_bounds base rows (cnfCommonTaggedExcluded firstGroups) hdR hlR hnR
      (current_cnf_caller_source_base_literal rows variableKeys))
    hfirst hi hreserved hlookup hcover x hfirstCorrect.1
  refine ⟨h.1,?_⟩
  intro hz
  obtain ⟨hzFirst,hzCommon,hzResidual⟩ := h.2 hz
  have hfirstTruth := hfirstCorrect.2.mp hzFirst
  have hphysicalTruth : cnfCommonFamilyTruth physicalNames (cnfCommonIndexedPhysicalRows groups physicalMap)
      (fun j => physicalMap (groups.get j).1.1) (fun j => physicalMap (groups.get j).1.2)
      (List.finRange groups.length) x := by
    intro j _ row hm
    have hj := hzCommon j (row.1,physicalNames row.2)
    have hmem : (row.1,physicalNames row.2)∈(cnfCommonDictionaryEvent vm groups j).1.2 := by
      rw [←congrFun hevent j]
      exact List.mem_map.mpr ⟨row,hm,rfl⟩
    simpa only [hdecode] using hj hmem
  have hternary := (current_cnf_common_indexed_ternary_truth physicalNames physicalMap
    rows firstGroups hdR hlR hnR x).mp hphysicalTruth
  have hternaryNamed : ∀ row∈rows,row.length=3 →
      cnfSignedTruth row (fun v => x ((vm v).getD ""))=true := by
    intro row hm he
    simpa only [hdecode] using hternary row hm he
  have hrows := (current_cnf_normalized_guard_accounting (fun v => (vm v).getD "") rows
    (fun j => firstGroups.get j) order (cnfFirstFinderExcluded rows)
    (fun row hm => hlen row (hsub row hm))
    (fun j _ row hr => current_cnf_binary_three_finder_subgroup rows _ (List.get_mem _ j) row hr)
    (fun row _ he => (current_cnf_first_finder_excluded rows row).mp he) x).mp
      ⟨hfirstTruth,hternaryNamed,hzResidual⟩
  exact (current_cnf_remove_tautologies_truth originalRows (fun v => x ((vm v).getD ""))).mp hrows

end CryptoQUBO
