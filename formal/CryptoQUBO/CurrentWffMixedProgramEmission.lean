module
public import CryptoQUBO.CurrentWffMixedSourceTotalProduction
public import CryptoQUBO.CurrentWffProgramEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Full ordered-group and actual mixed-log emission scope, frozen before first build.
-- Minimized formulas retain an explicit exact finite-function return contract.
theorem current_wff_mixed_source_group_total {N : Nat} 
    (original : Fin N → CurrentWffHeapShape N)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original) (supported : CurrentWffMixedSourceSupportedHeap original)
    (nodes : List (Fin N)) (rest : List (CurrentWffTokenTask N))
    (before : CurrentWffMixedSourceState N)
    (held : before.2.1 = none) (tasks : before.1 = nodes.map CurrentWffTokenTask.expression ++ rest)
    (plain : currentWffStackTopNot before.2.2.1 = false)
    (available : CurrentWffMixedSourceAvailable original before)
    (hi : CurrentWffRegisteredCacheInvariant (currentWffMixedRecipe)
      currentWffMixedDeps before.2.2.2.2.1) :
    ∃ after trees wires log n,
      CurrentWffMixedSourceRun original n before after ∧
      CurrentWffObjectRun original (.children nodes) before.2.2.2.1 trees after.2.2.2.1 log ∧
      after.1 = rest ∧ after.2.1 = none ∧
      after.2.2.1 = wires.reverse.map CurrentWffToken.variable ++ before.2.2.1 ∧
      trees.length = nodes.length ∧ wires.length = nodes.length ∧
      List.Forall₂ (fun node pair => CurrentWffMixedSourceResult after node pair.1 pair.2)
        nodes (trees.zip wires) ∧
      CurrentWffMixedSourceCacheRun original after (.children nodes) before.2.2.2.1 wires after.2.2.2.1 := by
  exact current_wff_mixed_source_produce_children original nodes
    (fun node _ rest before held tasks available hi =>
      current_wff_mixed_source_node_production_total original rank acyclic safe supported
        node rest before held tasks available hi)
    rest before held tasks plain available hi


def currentWffMixedSourceGroupInitial {N : Nat} (nodes : List (Fin N))
    (reserved : Finset String) : CurrentWffMixedSourceState N :=
  (nodes.map CurrentWffTokenTask.expression,none,[],fun _ => none,currentWffRegisteredCacheInitial reserved,[])

theorem current_wff_mixed_recipe_source_values (assignment : String → Bool) (key : CurrentWffMixedKey) :
    currentWffMixedRecipe.2.2 assignment key = currentWffMixedSourceValues assignment key := by
  cases key with
  | inl old => rfl
  | inr table =>
    change table.2.1.map (fun mask => mask.testBit (cnfNaryMetadataIndex table.2.2 assignment)) =
      table.2.1.map (fun mask : Int => decide
        (Int.land mask (1 <<< (currentWffTruthTableSourceIndex table.2.2 assignment : Int)) ≠ 0))
    apply List.map_congr_left
    intro mask _
    rw [current_wff_truth_table_source_shift_index]
    exact current_wff_truth_table_source_mask_branch mask _

-- ONE compilation of an ordered group BEFORE all assignments. Both directions
-- concern the SAME complete cache and original heap, including zero roots,
-- shared/repeated roots/descendants, all selected output positions and aliases.
theorem current_wff_mixed_source_group_original_joint {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original) (supported : CurrentWffMixedSourceSupportedHeap original)
    (nodes : List (Fin N)) (reserved : Finset String)
    (covered : ∀ id name, original id = .variable name → name ∈ reserved) :
    ∃ after trees wires log n,
      CurrentWffMixedSourceRun original n (currentWffMixedSourceGroupInitial nodes reserved) after ∧
      CurrentWffObjectRun original (.children nodes) (fun _ => none) trees after.2.2.2.1 log ∧
      after.1 = [] ∧ after.2.1 = none ∧ after.2.2.1 = wires.reverse.map CurrentWffToken.variable ∧
      trees.length = nodes.length ∧ wires.length = nodes.length ∧
      List.Forall₂ (fun node pair => CurrentWffMixedSourceResult after node pair.1 pair.2) nodes (trees.zip wires) ∧
      CurrentWffMixedSourceCacheRun original after (.children nodes) (fun _ => none) wires after.2.2.2.1 ∧
      CurrentWffMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps after.2.2.2.2.1 ∧
      CurrentWffMixedSourceProgramHistory reserved after ∧
      (∀ assignment : String → Bool, ∃ extended : String → Bool,
        (∀ name ∈ reserved, extended name = assignment name) ∧
        CurrentWffMixedSourceCacheModel after extended ∧
        wires.map extended = nodes.map (currentWffMixedSourceOriginalEval original assignment rank) ∧
        CurrentWffMixedSourceHeapMeaning extended (currentWffMixedSourceOriginalEval original assignment rank) after.2.2.2.1 ∧
        (∀ outputs key, (outputs,key) ∈ after.2.2.2.2.1.1.1 →
          outputs.map extended = currentWffMixedSourceValues extended key) ∧
        List.Forall₂ (fun outputs request => outputs.map extended = currentWffMixedSourceValues extended request.2)
          (currentWffRegisteredCacheRun currentWffMixedRecipe (currentWffRegisteredCacheInitial reserved)
            (after.2.2.2.2.2.map currentWffMixedEvent)).1
          (currentWffRegisteredCacheRequests currentWffMixedRecipe (currentWffRegisteredCacheInitial reserved)
            (after.2.2.2.2.2.map currentWffMixedEvent)) ∧
        ∀ key outputs, after.2.2.2.2.1.1.2.1 key = some outputs → ∀ selected : Nat,
          (outputs[selected]?).map extended = (currentWffMixedSourceValues extended key)[selected]?) ∧
      (∀ assignment : String → Bool, CurrentWffMixedSourceCacheModel after assignment →
        wires.map assignment = nodes.map (currentWffMixedSourceOriginalEval original assignment rank) ∧
        CurrentWffMixedSourceHeapMeaning assignment (currentWffMixedSourceOriginalEval original assignment rank) after.2.2.2.1) := by
  let initial := currentWffMixedSourceGroupInitial nodes reserved
  have available : CurrentWffMixedSourceAvailable original initial := by
    refine ⟨covered,?_,?_,?_,?_⟩
    · simp [initial,currentWffMixedSourceGroupInitial]
    · simp [initial,currentWffMixedSourceGroupInitial]
    · simp [initial,currentWffMixedSourceGroupInitial]
    · simp [initial,currentWffMixedSourceGroupInitial]
  have hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps initial.2.2.2.2.1 :=
    current_wff_registered_cache_initial _ _ reserved
  obtain ⟨after,trees,wires,log,n,run,objects,tasks,held,stack,tl,wl,results,certificate⟩ :=
    current_wff_mixed_source_group_total original rank acyclic safe supported nodes [] initial rfl
      (by simp [initial,currentWffMixedSourceGroupInitial]) rfl available hi
  have history := current_wff_mixed_source_run_program_history original reserved n initial after run available hi
    (show CurrentWffMixedSourceProgramHistory reserved initial from ⟨rfl,trivial⟩)
  obtain ⟨finalAvailable,finalInvariant,_⟩ :=
    current_wff_mixed_source_run_available original n initial after run available hi
  have meaning : ∀ assignment, CurrentWffMixedSourceCacheModel after assignment →
      CurrentWffMixedSourceHeapMeaning assignment (currentWffMixedSourceOriginalEval original assignment rank) after.2.2.2.1 ∧
      wires.map assignment = nodes.map (currentWffMixedSourceOriginalEval original assignment rank) := by
    intro assignment model
    exact current_wff_mixed_source_cache_run_original_meaning original after assignment
      (currentWffMixedSourceOriginalEval original assignment rank) model
      (current_wff_mixed_source_original_eval_values original assignment rank acyclic supported)
      (.children nodes) (fun _ => none) after.2.2.2.1 wires certificate (by intro id name hit; exact nomatch hit)
  refine ⟨after,trees,wires,log,n,run,objects,tasks,held,?_,tl,wl,results,certificate,
    finalAvailable,finalInvariant,history,?_,?_⟩
  · simpa [initial,currentWffMixedSourceGroupInitial] using stack
  · intro assignment
    obtain ⟨extended,frame,satisfied,requests,cached⟩ := current_wff_registered_cache_empty_joint_witness
      currentWffMixedRecipe current_wff_mixed_recipe_local reserved
      (after.2.2.2.2.2.map currentWffMixedEvent) history.2 assignment
    rw [← history.1] at satisfied cached
    have model : CurrentWffMixedSourceCacheModel after extended := by
      intro key outputs hit
      exact (cached key outputs hit).trans (current_wff_mixed_recipe_source_values extended key)
    obtain ⟨heapMeaning,values⟩ := meaning extended model
    have originalFrame (id : Fin N) :
        currentWffMixedSourceOriginalEval original extended rank id =
          currentWffMixedSourceOriginalEval original assignment rank id :=
      current_wff_mixed_source_original_eval_assignment_frame original assignment extended rank
        (fun id name hit => frame name (covered id name hit)) id
    have framedValues : wires.map extended = nodes.map (currentWffMixedSourceOriginalEval original assignment rank) := by
      exact values.trans (List.map_congr_left (fun id _ => originalFrame id))
    have framedHeap : CurrentWffMixedSourceHeapMeaning extended
        (currentWffMixedSourceOriginalEval original assignment rank) after.2.2.2.1 := by
      intro id name hit
      exact (heapMeaning id name hit).trans (originalFrame id)
    refine ⟨extended,frame,model,framedValues,framedHeap,?_,?_,?_⟩
    · intro outputs key member
      exact (satisfied outputs key member).trans (current_wff_mixed_recipe_source_values extended key)
    · simpa only [current_wff_mixed_recipe_source_values] using requests
    · intro key outputs hit selected
      simpa only [List.getElem?_map] using congrArg (fun xs : List Bool => xs[selected]?) (model key outputs hit)
  · intro assignment model
    exact ⟨(meaning assignment model).2,(meaning assignment model).1⟩

-- Exact whole-block function passed to the fallback minimizer. The output
-- suffix contains EVERY output equation, rather than only the selected wire.
def currentWffTruthTableBlockValue (inputCount : Nat) (masks : List Int) (bits : List Bool) : Bool :=
  decide (bits.drop inputCount = masks.map (fun mask =>
    mask.testBit ((bits.take inputCount).foldl (fun (acc : Nat) (bit : Bool) => 2*acc+bit.toNat) 0)))

def currentWffTruthTableBlockMask (inputCount : Nat) (masks : List Int) : Nat :=
  cnfNaryTruthMask (inputCount+masks.length)
    (fun bits => currentWffTruthTableBlockValue inputCount masks (List.ofFn bits))

theorem current_wff_truth_table_block_mask_bit (inputCount : Nat) (masks : List Int)
    (bits : Assignment (inputCount+masks.length)) :
    (currentWffTruthTableBlockMask inputCount masks).testBit
      (cnfNaryTruthIndex (inputCount+masks.length) bits) =
      currentWffTruthTableBlockValue inputCount masks (List.ofFn bits) := by
  exact current_cnf_nary_truth_mask_bit _ _ bits

theorem current_wff_truth_table_block_named_value (key : CurrentWffTruthTableKey)
    (outputs : List String) (assignment : String → Bool) :
    currentWffTruthTableBlockValue key.2.2.length key.2.1 ((key.2.2++outputs).map assignment) =
      decide (outputs.map assignment = currentWffTruthTableSourceValues key assignment) := by
  have values : key.2.1.map (fun mask => mask.testBit (cnfNaryMetadataIndex key.2.2 assignment)) =
      currentWffTruthTableSourceValues key assignment := by
    apply List.map_congr_left
    intro mask _
    rw [current_wff_truth_table_source_shift_index]
    exact current_wff_truth_table_source_mask_branch mask _
  simp only [currentWffTruthTableBlockValue,← List.map_drop,← List.map_take,
    List.drop_left,List.take_left,List.foldl_map]
  change decide (outputs.map assignment = key.2.1.map (fun mask =>
    mask.testBit (cnfNaryMetadataIndex key.2.2 assignment))) = _
  rw [values]

theorem current_wff_truth_table_block_named_mask (key : CurrentWffTruthTableKey)
    (outputs : List String) (width : outputs.length = key.2.1.length) (assignment : String → Bool) :
    (currentWffTruthTableBlockMask key.2.2.length key.2.1).testBit
      (cnfNaryMetadataIndex (key.2.2++outputs) assignment) =
      decide (outputs.map assignment = currentWffTruthTableSourceValues key assignment) := by
  let names := key.2.2++outputs
  have length : names.length = key.2.2.length+key.2.1.length := by simp [names,width]
  let bits : Assignment (key.2.2.length+key.2.1.length) :=
    fun i => assignment (names[i.val]'(by rw [length]; exact i.isLt))
  have allBits : List.ofFn bits = names.map assignment := by
    apply List.ext_getElem
    · simp [length]
    · intro i hi hj
      simp only [List.getElem_ofFn,List.getElem_map,bits]
  have index : cnfNaryTruthIndex (key.2.2.length+key.2.1.length) bits =
      cnfNaryMetadataIndex names assignment := by
    change (List.ofFn bits).foldl (fun acc bit => 2*acc+bit.toNat) 0 = _
    rw [allBits]
    simp only [List.foldl_map,cnfNaryMetadataIndex]
  rw [← index,current_wff_truth_table_block_mask_bit,allBits]
  exact current_wff_truth_table_block_named_value key outputs assignment

-- Boundary of the ACTUAL num_funcs_to_formula invocation: exact mask arguments,
-- finite positional variables, every returned formula/clause, and literal bounds.
-- This does not assert that Espresso or arbitrary Python execution succeeds.
def CurrentWffMinimizerResult (width : Nat) (masks : List Nat)
    (formulas : List (List (List Int))) : Prop :=
  (∀ row ∈ formulas.flatten, ∀ literal ∈ row, 0 < literal.natAbs ∧ literal.natAbs ≤ width) ∧
  ∀ numeric : Nat → Bool,
    formulas.flatten.all (fun row => cnfSignedTruth row numeric) =
      masks.all (fun mask => mask.testBit (cnfNaryTruthIndex width (fun i => numeric (i.val+1))))

def currentWffTruthTableMinimizerRows
    (minimize : Nat → List Nat → List (List (List Int))) (key : CurrentWffTruthTableKey) : List (List Int) :=
  (minimize (key.2.2.length+key.2.1.length)
    [currentWffTruthTableBlockMask key.2.2.length key.2.1]).flatten

def currentWffTruthTableSlotLiteral (names : List String) (literal : Int) : Bool × String :=
  (decide (literal < 0),(names[literal.natAbs-1]?).getD "")

def currentWffTruthTableNamedRows (minimize : Nat → List Nat → List (List (List Int)))
    (key : CurrentWffTruthTableKey) (outputs : List String) : List (List (Bool × String)) :=
  (currentWffTruthTableMinimizerRows minimize key).map
    (List.map (currentWffTruthTableSlotLiteral (key.2.2++outputs)))

theorem current_wff_truth_table_named_rows_coverage
    (minimize : Nat → List Nat → List (List (List Int)))
    (key : CurrentWffTruthTableKey) (outputs : List String)
    (width : outputs.length = key.2.1.length)
    (result : CurrentWffMinimizerResult (key.2.2.length+key.2.1.length)
      [currentWffTruthTableBlockMask key.2.2.length key.2.1]
      (minimize (key.2.2.length+key.2.1.length) [currentWffTruthTableBlockMask key.2.2.length key.2.1]))
    (row : List (Bool × String)) (hr : row ∈ currentWffTruthTableNamedRows minimize key outputs)
    (literal : Bool × String) (hl : literal ∈ row) : literal.2 ∈ key.2.2++outputs := by
  obtain ⟨raw,rawMember,rfl⟩ := List.mem_map.mp hr
  obtain ⟨entry,entryMember,rfl⟩ := List.mem_map.mp hl
  have bounds := result.1 raw rawMember entry entryMember
  have valid : entry.natAbs-1 < (key.2.2++outputs).length := by simp only [List.length_append,width]; omega
  simp only [currentWffTruthTableSlotLiteral,List.getElem?_eq_getElem valid,Option.getD_some]
  exact List.getElem_mem valid

theorem current_wff_truth_table_named_rows_exact
    (minimize : Nat → List Nat → List (List (List Int)))
    (key : CurrentWffTruthTableKey) (outputs : List String)
    (width : outputs.length = key.2.1.length)
    (result : CurrentWffMinimizerResult (key.2.2.length+key.2.1.length)
      [currentWffTruthTableBlockMask key.2.2.length key.2.1]
      (minimize (key.2.2.length+key.2.1.length) [currentWffTruthTableBlockMask key.2.2.length key.2.1]))
    (assignment : String → Bool) :
    (currentWffTruthTableNamedRows minimize key outputs).all (fun row => currentWffNamedClauseTruth row assignment) =
      decide (outputs.map assignment = currentWffTruthTableSourceValues key assignment) := by
  let names := key.2.2++outputs
  let numeric : Nat → Bool := fun index => assignment ((names[index-1]?).getD "")
  have rows : (currentWffTruthTableNamedRows minimize key outputs).all
      (fun row => currentWffNamedClauseTruth row assignment) =
      (currentWffTruthTableMinimizerRows minimize key).all (fun row => cnfSignedTruth row numeric) := by
    simp only [currentWffTruthTableNamedRows,List.all_map,currentWffNamedClauseTruth,cnfSignedTruth,
      List.any_map,currentWffTruthTableSlotLiteral,numeric,names,Function.comp_def]
  let bits : Assignment (key.2.2.length+key.2.1.length) := fun i => numeric (i.val+1)
  have allBits : List.ofFn bits = names.map assignment := by
    apply List.ext_getElem
    · simp [names,width]
    · intro i hi hj
      have valid : i < names.length := by simpa only [List.length_map] using hj
      simp only [List.getElem_ofFn,List.getElem_map,bits,numeric,Nat.add_sub_cancel,
        List.getElem?_eq_getElem valid,Option.getD_some]
  have index : cnfNaryTruthIndex (key.2.2.length+key.2.1.length) bits =
      cnfNaryMetadataIndex names assignment := by
    change (List.ofFn bits).foldl (fun acc bit => 2*acc+bit.toNat) 0 = _
    rw [allBits]
    simp only [List.foldl_map,cnfNaryMetadataIndex]
  rw [rows]
  change (minimize _ _).flatten.all _ = _
  rw [result.2 numeric]
  simp only [List.all_cons,List.all_nil,Bool.and_true]
  change (currentWffTruthTableBlockMask key.2.2.length key.2.1).testBit
    (cnfNaryTruthIndex (key.2.2.length+key.2.1.length) bits) = _
  rw [index]
  exact current_wff_truth_table_block_named_mask key outputs width assignment

-- SAME scalar/AND/OR emission; parity remains explicit deferred metadata.
-- Fallback uses the actual full-block minimizer arguments and returned formulas.
def currentWffMixedEntryNamedRows (minimize : Nat → List Nat → List (List (List Int)))
    (entry : List String × CurrentWffMixedKey) : List (List (Bool × String)) :=
  match entry.2 with
  | .inl old => currentWffEntryNamedRows (entry.1,old)
  | .inr table => currentWffTruthTableNamedRows minimize table entry.1

def currentWffMixedEntryDeferred (entry : List String × CurrentWffMixedKey) (assignment : String → Bool) : Bool :=
  match entry.2 with
  | .inl old => currentWffEntryDeferred (entry.1,old) assignment
  | .inr _ => true

def CurrentWffMixedEntryMinimizerResult (minimize : Nat → List Nat → List (List (List Int)))
    (entry : List String × CurrentWffMixedKey) : Prop :=
  ∀ table, entry.2 = .inr table →
    CurrentWffMinimizerResult (table.2.2.length+table.2.1.length)
      [currentWffTruthTableBlockMask table.2.2.length table.2.1]
      (minimize (table.2.2.length+table.2.1.length) [currentWffTruthTableBlockMask table.2.2.length table.2.1])

def currentWffMixedProgramNamedRows (minimize : Nat → List Nat → List (List (List Int)))
    (log : List (List String × CurrentWffMixedKey)) : List (List (Bool × String)) :=
  log.flatMap (currentWffMixedEntryNamedRows minimize)

def currentWffMixedProgramNumericRows (minimize : Nat → List Nat → List (List (List Int)))
    (vm : String → Option Nat) (log : List (List String × CurrentWffMixedKey)) : List (List Int) :=
  (currentWffMixedProgramNamedRows minimize log).map (List.map (currentWffNumericLiteral vm))

def currentWffMixedProgramFormmaps (vm : String → Option Nat)
    (log : List (List String × CurrentWffMixedKey)) : List (Finset Nat) :=
  log.flatMap (fun entry => match entry.2 with
    | .inl _ => []
    | .inr table => [((table.2.2++entry.1).map (fun name => (vm name).getD 0)).toFinset])

theorem current_wff_mixed_entry_named_deferred_relation
    (minimize : Nat → List Nat → List (List (List Int))) (entry : List String × CurrentWffMixedKey)
    (width : entry.1.length = currentWffMixedRecipe.2.1 entry.2)
    (result : CurrentWffMixedEntryMinimizerResult minimize entry) (assignment : String → Bool) :
    ((currentWffMixedEntryNamedRows minimize entry).all (fun row => currentWffNamedClauseTruth row assignment) = true ∧
      currentWffMixedEntryDeferred entry assignment = true) ↔
      entry.1.map assignment = currentWffMixedRecipe.2.2 assignment entry.2 := by
  rcases entry with ⟨outputs,key⟩
  cases key with
  | inl old => exact current_wff_entry_named_deferred_relation (outputs,old) width assignment
  | inr table =>
    simp only [currentWffMixedEntryNamedRows,currentWffMixedEntryDeferred,and_true]
    rw [current_wff_truth_table_named_rows_exact minimize table outputs width (result table rfl) assignment]
    simp only [decide_eq_true_eq]
    rw [current_wff_mixed_recipe_source_values]
    rfl

theorem current_wff_mixed_program_named_deferred_relation
    (minimize : Nat → List Nat → List (List (List Int))) (log : List (List String × CurrentWffMixedKey))
    (width : ∀ entry ∈ log, entry.1.length = currentWffMixedRecipe.2.1 entry.2)
    (results : ∀ entry ∈ log, CurrentWffMixedEntryMinimizerResult minimize entry) (assignment : String → Bool) :
    ((∀ row ∈ currentWffMixedProgramNamedRows minimize log, currentWffNamedClauseTruth row assignment = true) ∧
      ∀ entry ∈ log, currentWffMixedEntryDeferred entry assignment = true) ↔
      ∀ entry ∈ log, entry.1.map assignment = currentWffMixedRecipe.2.2 assignment entry.2 := by
  constructor
  · intro h entry he
    apply (current_wff_mixed_entry_named_deferred_relation minimize entry (width entry he) (results entry he) assignment).mp
    refine ⟨List.all_eq_true.mpr ?_,h.2 entry he⟩
    intro row hr
    exact h.1 row (List.mem_flatMap.mpr ⟨entry,he,hr⟩)
  · intro h
    constructor
    · intro row hr
      obtain ⟨entry,he,hr⟩ := List.mem_flatMap.mp hr
      exact List.all_eq_true.mp ((current_wff_mixed_entry_named_deferred_relation minimize entry
        (width entry he) (results entry he) assignment).mpr (h entry he)).1 row hr
    · intro entry he
      exact ((current_wff_mixed_entry_named_deferred_relation minimize entry (width entry he)
        (results entry he) assignment).mpr (h entry he)).2

theorem current_wff_mixed_registered_program_rows_covered
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffRegisteredCacheState CurrentWffMixedKey)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps state)
    (results : ∀ entry ∈ state.1.1, CurrentWffMixedEntryMinimizerResult minimize entry)
    (row : List (Bool × String)) (hr : row ∈ currentWffMixedProgramNamedRows minimize state.1.1)
    (literal : Bool × String) (hl : literal ∈ row) : literal.2 ∈ state.2.1 := by
  obtain ⟨⟨outputs,key⟩,member,rowMember⟩ := List.mem_flatMap.mp hr
  have registration := hi.2.2.2 outputs key member
  have width := (hi.1.1 outputs key member).1
  cases key with
  | inl old =>
    have one : outputs.length = 1 := width
    obtain ⟨out,rfl⟩ := List.length_eq_one_iff.mp one
    rcases current_wff_key_named_rows_coverage out old row rowMember literal hl with same | dep
    · exact same ▸ registration.1 out (by simp)
    · exact registration.2 literal.2 dep
  | inr table =>
    have names := current_wff_truth_table_named_rows_coverage minimize table outputs width
      (results (outputs,.inr table) member table rfl) row rowMember literal hl
    rcases List.mem_append.mp names with input | output
    · exact registration.2 literal.2 (List.mem_toFinset.mpr input)
    · exact registration.1 literal.2 output

def CurrentWffMixedProgramNumericModel (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffRegisteredCacheState CurrentWffMixedKey) (numeric : Nat → Bool) : Prop :=
  (∀ row ∈ currentWffMixedProgramNumericRows minimize state.2.2 state.1.1, cnfSignedTruth row numeric = true) ∧
  ∀ entry ∈ state.1.1,
    currentWffMixedEntryDeferred entry (fun wire => numeric ((state.2.2 wire).getD 0)) = true

theorem current_wff_mixed_program_numeric_model
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffRegisteredCacheState CurrentWffMixedKey)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps state)
    (results : ∀ entry ∈ state.1.1, CurrentWffMixedEntryMinimizerResult minimize entry)
    (numeric : Nat → Bool) :
    CurrentWffMixedProgramNumericModel minimize state numeric ↔
      CurrentWffBlockCacheSatisfied currentWffMixedRecipe
        (fun wire => numeric ((state.2.2 wire).getD 0)) state.1 := by
  have lift : (∀ row ∈ currentWffMixedProgramNumericRows minimize state.2.2 state.1.1, cnfSignedTruth row numeric = true) ↔
      ∀ row ∈ currentWffMixedProgramNamedRows minimize state.1.1,
        currentWffNamedClauseTruth row (fun wire => numeric ((state.2.2 wire).getD 0)) = true := by
    constructor
    · intro h row hr
      have eq := current_wff_numeric_clause_lift state.2 hi.2.1 row
        (current_wff_mixed_registered_program_rows_covered minimize state hi results row hr) numeric
      exact eq.symm.trans (h _ (List.mem_map.mpr ⟨row,hr,rfl⟩))
    · intro h row hr
      obtain ⟨named,hm,rfl⟩ := List.mem_map.mp hr
      exact (current_wff_numeric_clause_lift state.2 hi.2.1 named
        (current_wff_mixed_registered_program_rows_covered minimize state hi results named hm) numeric).trans (h named hm)
  rw [CurrentWffMixedProgramNumericModel,lift]
  have exactRows := current_wff_mixed_program_named_deferred_relation minimize state.1.1
    (fun entry he => (hi.1.1 entry.1 entry.2 he).1) results (fun wire => numeric ((state.2.2 wire).getD 0))
  constructor
  · intro h outputs key member
    exact exactRows.mp h (outputs,key) member
  · intro h
    exact exactRows.mpr (fun entry member => h entry.1 entry.2 member)

theorem current_wff_mixed_program_numeric_literals_nonzero
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffRegisteredCacheState CurrentWffMixedKey)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps state)
    (results : ∀ entry ∈ state.1.1, CurrentWffMixedEntryMinimizerResult minimize entry) :
    ∀ row ∈ currentWffMixedProgramNumericRows minimize state.2.2 state.1.1, ∀ literal ∈ row, literal ≠ 0 := by
  intro row hr literal hl
  obtain ⟨named,hn,rfl⟩ := List.mem_map.mp hr
  exact (current_wff_numeric_clause_bridge state.2 hi.2.1 named
    (current_wff_mixed_registered_program_rows_covered minimize state hi results named hn) (fun _ => false)).1 literal hl

theorem current_wff_mixed_program_formmaps_positive
    (state : CurrentWffRegisteredCacheState CurrentWffMixedKey)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps state) :
    ∀ support ∈ currentWffMixedProgramFormmaps state.2.2 state.1.1, ∀ index ∈ support, 0 < index := by
  intro support hs index hin
  obtain ⟨⟨outputs,key⟩,he,hm⟩ := List.mem_flatMap.mp hs
  cases key with
  | inl old => simp at hm
  | inr table =>
    have same : support = ((table.2.2++outputs).map (fun name => (state.2.2 name).getD 0)).toFinset := List.mem_singleton.mp hm
    rw [same] at hin
    obtain ⟨name,member,rfl⟩ := List.mem_map.mp (List.mem_toFinset.mp hin)
    have registration := hi.2.2.2 outputs (.inr table) he
    have named : name ∈ state.2.1 := by
      rcases List.mem_append.mp member with input | output
      · exact registration.2 name (List.mem_toFinset.mpr input)
      · exact registration.1 name output
    rw [hi.2.1.2 name]
    simp [currentWffVarmapLookup,named]

theorem current_wff_mixed_program_canonical_deferred
    (state : CurrentWffRegisteredCacheState CurrentWffMixedKey)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps state)
    (assignment : String → Bool) (entry : List String × CurrentWffMixedKey) (he : entry ∈ state.1.1) :
    currentWffMixedEntryDeferred entry
      (fun wire => currentWffNumericAssignment state.2.1 assignment ((state.2.2 wire).getD 0)) =
      currentWffMixedEntryDeferred entry assignment := by
  rcases entry with ⟨outputs,key⟩
  cases key with
  | inr table => rfl
  | inl old =>
    have one : outputs.length = 1 := (hi.1.1 outputs (.inl old) he).1
    obtain ⟨out,rfl⟩ := List.length_eq_one_iff.mp one
    have frame : ∀ name ∈ state.2.1,
        currentWffNumericAssignment state.2.1 assignment ((state.2.2 name).getD 0) = assignment name := by
      intro name member
      have hit : state.2.2 name = some (state.2.1.idxOf name+1) := by
        rw [hi.2.1.2 name]; simp [currentWffVarmapLookup,member]
      simpa only [hit,Option.getD_some] using current_wff_varmap_numeric_assignment state.2 hi.2.1 name _ hit assignment
    change currentWffKeyDeferred out old
      (fun wire => currentWffNumericAssignment state.2.1 assignment ((state.2.2 wire).getD 0)) =
      currentWffKeyDeferred out old assignment
    apply current_wff_key_deferred_frame
    · exact frame out ((hi.2.2.2 [out] (.inl old) he).1 out (by simp))
    · intro name member
      exact frame name ((hi.2.2.2 [out] (.inl old) he).2 name member)

theorem current_wff_mixed_program_canonical_model
    (minimize : Nat → List Nat → List (List (List Int)))
    (state : CurrentWffRegisteredCacheState CurrentWffMixedKey)
    (hi : CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps state)
    (results : ∀ entry ∈ state.1.1, CurrentWffMixedEntryMinimizerResult minimize entry) (assignment : String → Bool) :
    CurrentWffMixedProgramNumericModel minimize state (currentWffNumericAssignment state.2.1 assignment) ↔
      CurrentWffBlockCacheSatisfied currentWffMixedRecipe assignment state.1 := by
  have rows : (∀ row ∈ currentWffMixedProgramNumericRows minimize state.2.2 state.1.1,
      cnfSignedTruth row (currentWffNumericAssignment state.2.1 assignment) = true) ↔
      ∀ row ∈ currentWffMixedProgramNamedRows minimize state.1.1, currentWffNamedClauseTruth row assignment = true := by
    constructor
    · intro h row hr
      exact (current_wff_numeric_clause_bridge state.2 hi.2.1 row
        (current_wff_mixed_registered_program_rows_covered minimize state hi results row hr) assignment).2.symm.trans
        (h _ (List.mem_map.mpr ⟨row,hr,rfl⟩))
    · intro h row hr
      obtain ⟨named,hm,rfl⟩ := List.mem_map.mp hr
      exact (current_wff_numeric_clause_bridge state.2 hi.2.1 named
        (current_wff_mixed_registered_program_rows_covered minimize state hi results named hm) assignment).2.trans (h named hm)
  have exactRows := current_wff_mixed_program_named_deferred_relation minimize state.1.1
    (fun entry he => (hi.1.1 entry.1 entry.2 he).1) results assignment
  constructor
  · intro h outputs key member
    apply exactRows.mp ?_ (outputs,key) member
    refine ⟨rows.mp h.1,?_⟩
    intro entry he
    rw [← current_wff_mixed_program_canonical_deferred state hi assignment entry he]
    exact h.2 entry he
  · intro h
    have named := exactRows.mpr (fun entry member => h entry.1 entry.2 member)
    refine ⟨rows.mpr named.1,?_⟩
    intro entry he
    rw [current_wff_mixed_program_canonical_deferred state hi assignment entry he]
    exact named.2 entry he

-- Numeric forward witnesses and EVERY-numeric reverse interpretation feed the
-- same original group/certificate. Actual minimizer returns remain an explicit
-- boundary, not a successful parser/cache/semantic event provider hypothesis.
theorem current_wff_mixed_source_group_emitted_original_numeric {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original) (supported : CurrentWffMixedSourceSupportedHeap original)
    (nodes : List (Fin N)) (reserved : Finset String)
    (covered : ∀ id name, original id = .variable name → name ∈ reserved) :
    ∃ after trees wires log n,
      CurrentWffMixedSourceRun original n (currentWffMixedSourceGroupInitial nodes reserved) after ∧
      CurrentWffObjectRun original (.children nodes) (fun _ => none) trees after.2.2.2.1 log ∧
      after.1 = [] ∧ after.2.1 = none ∧ after.2.2.1 = wires.reverse.map CurrentWffToken.variable ∧
      trees.length = nodes.length ∧ wires.length = nodes.length ∧
      List.Forall₂ (fun node pair => CurrentWffMixedSourceResult after node pair.1 pair.2) nodes (trees.zip wires) ∧
      CurrentWffMixedSourceCacheRun original after (.children nodes) (fun _ => none) wires after.2.2.2.1 ∧
      CurrentWffMixedSourceAvailable original after ∧
      CurrentWffRegisteredCacheInvariant currentWffMixedRecipe currentWffMixedDeps after.2.2.2.2.1 ∧
      CurrentWffMixedSourceProgramHistory reserved after ∧
      (∀ support ∈ currentWffMixedProgramFormmaps after.2.2.2.2.1.2.2 after.2.2.2.2.1.1.1, ∀ index ∈ support, 0 < index) ∧
      ∀ minimize : Nat → List Nat → List (List (List Int)),
        (∀ entry ∈ after.2.2.2.2.1.1.1, CurrentWffMixedEntryMinimizerResult minimize entry) →
        (∀ row ∈ currentWffMixedProgramNumericRows minimize after.2.2.2.2.1.2.2 after.2.2.2.2.1.1.1,
          ∀ literal ∈ row, literal ≠ 0) ∧
        (∀ assignment : String → Bool, ∃ extended : String → Bool, ∃ numeric : Nat → Bool,
          (∀ name ∈ reserved, extended name = assignment name) ∧
          numeric = currentWffNumericAssignment after.2.2.2.2.1.2.1 extended ∧
          CurrentWffMixedProgramNumericModel minimize after.2.2.2.2.1 numeric ∧
          CurrentWffMixedSourceCacheModel after extended ∧
          wires.map extended = nodes.map (currentWffMixedSourceOriginalEval original assignment rank) ∧
          CurrentWffMixedSourceHeapMeaning extended (currentWffMixedSourceOriginalEval original assignment rank) after.2.2.2.1 ∧
          ∀ outputs key, (outputs,key) ∈ after.2.2.2.2.1.1.1 →
            outputs.map extended = currentWffMixedSourceValues extended key) ∧
        (∀ numeric : Nat → Bool, CurrentWffMixedProgramNumericModel minimize after.2.2.2.2.1 numeric →
          let decoded := fun name => numeric ((after.2.2.2.2.1.2.2 name).getD 0)
          CurrentWffMixedSourceCacheModel after decoded ∧
          wires.map decoded = nodes.map (currentWffMixedSourceOriginalEval original decoded rank) ∧
          CurrentWffMixedSourceHeapMeaning decoded (currentWffMixedSourceOriginalEval original decoded rank) after.2.2.2.1) := by
  obtain ⟨after,trees,wires,log,n,run,objects,tasks,held,stack,tl,wl,results,certificate,
    available,hi,history,forward,reverse⟩ :=
    current_wff_mixed_source_group_original_joint original rank acyclic safe supported nodes reserved covered
  refine ⟨after,trees,wires,log,n,run,objects,tasks,held,stack,tl,wl,results,certificate,
    available,hi,history,current_wff_mixed_program_formmaps_positive _ hi,?_⟩
  intro minimize returns
  refine ⟨current_wff_mixed_program_numeric_literals_nonzero minimize _ hi returns,?_,?_⟩
  · intro assignment
    obtain ⟨extended,frame,cache,values,heap,logValues,_,_⟩ := forward assignment
    have model : CurrentWffMixedProgramNumericModel minimize after.2.2.2.2.1
        (currentWffNumericAssignment after.2.2.2.2.1.2.1 extended) := by
      apply (current_wff_mixed_program_canonical_model minimize _ hi returns extended).mpr
      intro outputs key member
      exact (logValues outputs key member).trans (current_wff_mixed_recipe_source_values extended key).symm
    exact ⟨extended,_,frame,rfl,model,cache,values,heap,logValues⟩
  · intro numeric model
    let decoded := fun name => numeric ((after.2.2.2.2.1.2.2 name).getD 0)
    have logModel := (current_wff_mixed_program_numeric_model minimize _ hi returns numeric).mp model
    have cache : CurrentWffMixedSourceCacheModel after decoded := by
      intro key outputs hit
      exact (logModel outputs key (hi.1.2 key outputs hit)).trans (current_wff_mixed_recipe_source_values decoded key)
    exact ⟨cache,(reverse decoded cache).1,(reverse decoded cache).2⟩

end CryptoQUBO
