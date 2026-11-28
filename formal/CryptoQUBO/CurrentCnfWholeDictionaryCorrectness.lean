module
public import CryptoQUBO.CurrentCnfFirstFinderSelection
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_whole_dictionary_fresh_zero_set {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (firstRows : Fin p → List (List Int))
    (hf : ∀ j,cnfGroupPacketFeasible (coeff j) (cnfGroupMask ((firstRows j).map (cnfGroupIncidenceRow (ids j)))))
    (hs : ∀ j,∀ row∈firstRows j,∀ lit∈row,∃ i,lit.natAbs=ids j i)
    (firstOrder : List (Fin p)) (originalRows : List (List Int)) (excluded : List Int → Bool)
    (hd : originalRows.Nodup) (hl : ∀ row∈originalRows,row.Nodup)
    (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (hsub : ∀ j∈firstOrder,∀ row∈firstRows j,row∈originalRows)
    (hex : ∀ row∈originalRows,excluded row=true → ∃ j∈firstOrder,row∈firstRows j)
    (initial : PesNamedSparseState String) (hi : cnfCommonStoreReserved used initial)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hfirstinputs : ∀ j∈firstOrder,∀ i,∃ name,vm (ids j i)=some name)
    (original : String → Bool) :
    let priorGroups := firstOrder.map firstRows
    let groups := cnfCommonFilteredFind originalRows (cnfCommonTaggedExcluded priorGroups)
    let names := cnfCommonTraceNames used start groups.length
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names
        (cnfWholeDictionaryRun base start used vm metadata ids coeff firstOrder groups
          originalRows excluded initial).2.2.2.2 x=pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈originalRows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  intro priorGroups groups names
  rw [current_cnf_whole_dictionary_store_physical base start used vm hv]
  exact current_cnf_whole_inventory_fresh_zero_set used start vm hv ids coeff firstRows hf hs firstOrder
    originalRows excluded hd hl hn hlen hsub hex initial hi hinputs hfirstinputs original

theorem current_cnf_first_finder_indexed_groups (rows : List (List Int)) :
    (List.finRange (cnfBinaryThreeFinder rows).length).map (fun j => (cnfBinaryThreeFinder rows).get j)=
      cnfBinaryThreeFinder rows := by
  rw [←List.ofFn_eq_map]
  exact List.ofFn_get _

-- Actual first-finder groups, source seven-packet lookup and exclusion are selected here.
-- Filtering tautologies preserves SAT, including all original clauses in the conclusion.
theorem current_cnf_filtered_dictionary_fresh_zero_set (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option ((String × String) × Nat))
    (originalRows : List (List Int)) (hd : originalRows.Nodup)
    (hl : ∀ row∈originalRows,row.Nodup) (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (initial : PesNamedSparseState String) (hi : cnfCommonStoreReserved used initial)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (original : String → Bool) :
    let rows := cnfRemoveTautologies originalRows
    let firstGroups := cnfBinaryThreeFinder rows
    let groups := cnfCommonFilteredFind rows (cnfCommonTaggedExcluded firstGroups)
    let names := cnfCommonTraceNames used start groups.length
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names
        (cnfWholeDictionaryRun base start used vm metadata (cnfFirstFinderIds rows) (cnfFirstFinderCoeff rows)
          (List.finRange firstGroups.length) groups rows (cnfFirstFinderExcluded rows) initial).2.2.2.2 x=
        pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈originalRows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  intro rows firstGroups groups names
  have hfiltered : ∀ row∈rows,row∈originalRows := by
    intro row hm
    exact ((current_cnf_remove_tautologies_member originalRows row).mp hm).1
  have hrowinputs : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name :=
    fun row hm lit hlit => hinputs row (hfiltered row hm) lit hlit
  have hf : ∀ j,cnfGroupPacketFeasible (cnfFirstFinderCoeff rows j)
      (cnfGroupMask (((cnfBinaryThreeFinder rows).get j).map (cnfGroupIncidenceRow (cnfFirstFinderIds rows j)))) :=
    fun j => (current_cnf_first_finder_selected_packet originalRows hl j).2
  have he := current_cnf_whole_dictionary_fresh_zero_set base start used vm hv metadata
    (cnfFirstFinderIds rows) (cnfFirstFinderCoeff rows) (fun j => firstGroups.get j) hf
    (current_cnf_first_finder_incidence rows) (List.finRange firstGroups.length)
    rows (cnfFirstFinderExcluded rows) (hd.filter _) (fun row hm => hl row (hfiltered row hm))
    (fun row hm => hn row (hfiltered row hm)) (fun row hm => hlen row (hfiltered row hm))
    (fun j _ row hm => current_cnf_binary_three_finder_subgroup rows _ (List.get_mem _ j) row hm)
    (fun row _ he => (current_cnf_first_finder_excluded rows row).mp he)
    initial hi hrowinputs (fun j _ i => current_cnf_first_finder_coordinate_input rows vm hrowinputs j i) original
  rw [current_cnf_first_finder_indexed_groups] at he
  exact he.trans (current_cnf_remove_tautologies_truth originalRows (fun v => original ((vm v).getD "")))

theorem current_cnf_whole_dictionary_original_frame {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hb : ∀ key,vm key≠none → key≤base)
    (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (rows : List (List Int)) (excluded : List Int → Bool) (initial : PesNamedSparseState String) :
    ∀ key,vm key≠none →
      (cnfWholeDictionaryRun base start used vm metadata ids coeff order groups rows excluded initial).2.2.1 key=
        vm key := by
  rw [current_cnf_whole_dictionary_varmap]
  exact current_cnf_common_allocation_varmap_original_frame base start vm _ hb

theorem current_cnf_whole_dictionary_residual_original_reads {p : Nat}
    (base start : Nat) (used : List String) (vm : Nat → Option String)
    (hb : ∀ key,vm key≠none → key≤base)
    (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (rows : List (List Int)) (excluded : List Int → Bool) (initial : PesNamedSparseState String)
    (hinputs : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    cnfSignedPhysicalRows
      (fun v => ((cnfWholeDictionaryRun base start used vm metadata ids coeff order groups rows excluded initial).2.2.1 v).getD "")
      rows excluded=cnfSignedPhysicalRows (fun v => (vm v).getD "") rows excluded := by
  unfold cnfSignedPhysicalRows
  apply List.map_congr_left
  intro row hm
  congr 1
  apply List.map_congr_left
  intro lit hlit
  obtain ⟨name,he⟩ := hinputs row hm lit hlit
  exact congrArg (fun value : Option String => (decide (lit<0),value.getD ""))
    (current_cnf_whole_dictionary_original_frame base start used vm hb metadata ids coeff order groups rows excluded
      initial lit.natAbs (by simp only [he,ne_eq,Option.some_ne_none,not_false_eq_true]))

end CryptoQUBO
