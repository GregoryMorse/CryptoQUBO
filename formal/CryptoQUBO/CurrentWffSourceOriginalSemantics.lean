module
public import CryptoQUBO.CurrentWffSourceGateSemantics
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_wff_source_cache_output_value {N : Nat} {Payload : Type}
    (final : CurrentWffSourceState N Payload) (input : CurrentWffScalarLogicalEventInput Payload)
    (wire : String) (selected : CurrentWffSourceCacheOutput final input wire)
    (assignment : String → Bool) (model : CurrentWffSourceCacheModel final assignment) :
    assignment wire = currentWffSourceEventValue assignment input := by
  obtain ⟨outputs,cached,indexed⟩ := selected
  have values := model _ outputs cached
  rw [current_wff_source_event_recipe_value] at values
  have first := congrArg (fun xs : List Bool => xs[0]?) values
  simpa only [List.getElem?_map,indexed,Option.map_some,List.getElem?_cons_zero,Option.some.injEq] using first

def currentWffSourceLogicalValues (kind : CurrentWffLogicalKind) (inputs : List Bool) : Bool :=
  match kind with
  | .conjunction => inputs.all id
  | .disjunction => inputs.any id
  | .parity => inputs.foldr Bool.xor false
  | .negatedParity => !(inputs.foldr Bool.xor false)

theorem current_wff_source_logical_values (kind : CurrentWffLogicalKind)
    (inputs : List String) (assignment : String → Bool) :
    currentWffLogicalMetadataValue kind inputs assignment =
      currentWffSourceLogicalValues kind (inputs.map assignment) := by
  cases kind <;> simp [currentWffLogicalMetadataValue,currentWffSourceLogicalValues,
    currentXorListParity,List.foldr_map]

-- A valuation of the ORIGINAL heap, independent of destructive compilation.
-- Existence from an acyclic rank and the Python graph codec are separate bridges.
def CurrentWffSourceOriginalValues {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (assignment : String → Bool) (values : Fin N → Bool) : Prop :=
  ∀ node, match original node with
    | .variable name => values node = assignment name
    | .constant value => values node = value
    | .negative child => values node = !values child
    | .binary code left right => values node = currentWffOpcodeValue code (values left) (values right)
    | .marker code _ _ children => ∃ kind, currentWffSourceLogicalKind code = some kind ∧
        values node = currentWffSourceLogicalValues kind (children.map values)

def CurrentWffSourceHeapMeaning {N : Nat} (assignment : String → Bool) (values : Fin N → Bool)
    (heap : Fin N → Option String) : Prop :=
  ∀ node wire, heap node = some wire → assignment wire = values node

theorem current_wff_source_heap_meaning_write {N : Nat} (assignment : String → Bool)
    (values : Fin N → Bool) (heap : Fin N → Option String)
    (meaning : CurrentWffSourceHeapMeaning assignment values heap)
    (node : Fin N) (wire : String) (value : assignment wire = values node) :
    CurrentWffSourceHeapMeaning assignment values (Function.update heap node (some wire)) := by
  intro probe found hit
  by_cases same : probe = node
  · subst probe
    have eq : wire = found := by simpa using hit
    subst found
    exact value
  · rw [Function.update_of_ne same] at hit
    exact meaning probe found hit

-- Repeated/shared object cuts inherit the already proved original meaning of
-- the heap slot. Fresh gates establish that meaning before installing the slot.
theorem current_wff_source_cache_run_original_meaning {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (final : CurrentWffSourceState N Payload) (assignment : String → Bool) (values : Fin N → Bool)
    (model : CurrentWffSourceCacheModel final assignment)
    (originalValues : CurrentWffSourceOriginalValues original assignment values)
    (job : CurrentWffObjectJob N) (before after : Fin N → Option String) (outputs : List String)
    (run : CurrentWffSourceCacheRun original payloads final job before outputs after)
    (meaning : CurrentWffSourceHeapMeaning assignment values before) :
    CurrentWffSourceHeapMeaning assignment values after ∧
      outputs.map assignment = (currentWffObjectJobRoots job).map values := by
  induction run with
  | cached node heap wire hit =>
    exact ⟨meaning,by simpa [currentWffObjectJobRoots] using meaning node wire hit⟩
  | «variable» node heap wire shape =>
    have value := originalValues node
    rw [shape] at value
    exact ⟨meaning,by simpa [currentWffObjectJobRoots] using value.symm⟩
  | constant node heap value wire shape selected =>
    have output := current_wff_source_cache_output_value final _ wire selected assignment model
    have valueEq := originalValues node
    rw [shape] at valueEq
    exact ⟨meaning,by simpa [currentWffObjectJobRoots,currentWffSourceEventValue,currentWffScalarValue] using output.trans valueEq.symm⟩
  | negative node child before middle input wire shape childRun selected ih =>
    obtain ⟨mh,childValue⟩ := ih meaning
    have cv : assignment input = values child := by simpa [currentWffObjectJobRoots] using childValue
    have gate := current_wff_source_cache_output_value final _ wire selected assignment model
    have originalValue := originalValues node
    rw [shape] at originalValue
    have output : assignment wire = values node := by
      simp only [currentWffSourceEventValue,currentWffScalarValue,cv] at gate
      exact gate.trans originalValue.symm
    exact ⟨current_wff_source_heap_meaning_write assignment values middle mh node wire output,
      by simpa [currentWffObjectJobRoots] using output⟩
  | binary node left right code before middle after a b wire shape leftRun rightRun selected ihl ihr =>
    obtain ⟨mh,leftValue⟩ := ihl meaning
    obtain ⟨ah,rightValue⟩ := ihr mh
    have av : assignment a = values left := by simpa [currentWffObjectJobRoots] using leftValue
    have bv : assignment b = values right := by simpa [currentWffObjectJobRoots] using rightValue
    have gate := current_wff_source_cache_output_value final _ wire selected assignment model
    have originalValue := originalValues node
    rw [shape] at originalValue
    have output : assignment wire = values node := by
      simp only [currentWffSourceEventValue,currentWffScalarValue,av,bv] at gate
      exact gate.trans originalValue.symm
    exact ⟨current_wff_source_heap_meaning_write assignment values after ah node wire output,
      by simpa [currentWffObjectJobRoots] using output⟩
  | marker node code payload kind children before after inputs wire shape tag childRun selected ih =>
    obtain ⟨ah,childValues⟩ := ih meaning
    have ordered : inputs.map assignment = children.map values := childValues
    have gate := current_wff_source_cache_output_value final _ wire selected assignment model
    have originalValue := originalValues node
    rw [shape] at originalValue
    obtain ⟨oldKind,oldTag,originalValue⟩ := originalValue
    have kinds : oldKind = kind := Option.some.inj (oldTag.symm.trans tag)
    subst oldKind
    have output : assignment wire = values node := by
      change assignment wire = currentWffLogicalMetadataValue kind inputs assignment at gate
      rw [current_wff_source_logical_values,ordered] at gate
      exact gate.trans originalValue.symm
    exact ⟨current_wff_source_heap_meaning_write assignment values after ah node wire output,
      by simpa [currentWffObjectJobRoots] using output⟩
  | nil heap => exact ⟨meaning,rfl⟩
  | cons node nodes before middle after wire wires headRun tailRun ihh iht =>
    obtain ⟨mh,headValue⟩ := ihh meaning
    obtain ⟨ah,tailValues⟩ := iht mh
    have hv : assignment wire = values node := by simpa [currentWffObjectJobRoots] using headValue
    exact ⟨ah,by simpa [currentWffObjectJobRoots,hv] using congrArg (List.cons (values node)) tailValues⟩

-- Fuel is only a mathematical presentation of finite DAG evaluation. The
-- stability theorem removes any dependence on a chosen fuel above the rank.
def currentWffSourceOriginalFuel {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (assignment : String → Bool) : Nat → Fin N → Bool
  | 0,_ => false
  | fuel+1,node => match original node with
    | .variable name => assignment name
    | .constant value => value
    | .negative child => !currentWffSourceOriginalFuel original assignment fuel child
    | .binary code left right => currentWffOpcodeValue code
        (currentWffSourceOriginalFuel original assignment fuel left)
        (currentWffSourceOriginalFuel original assignment fuel right)
    | .marker code _ _ children => match currentWffSourceLogicalKind code with
      | none => false
      | some kind => currentWffSourceLogicalValues kind
          (children.map (currentWffSourceOriginalFuel original assignment fuel))

theorem current_wff_source_original_fuel_stable {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (assignment : String → Bool) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (node : Fin N) (a b : Nat) (ha : rank node < a) (hb : rank node < b) :
    currentWffSourceOriginalFuel original assignment a node = currentWffSourceOriginalFuel original assignment b node := by
  suffices stable : ∀ k, ∀ node, rank node = k → ∀ a b, rank node < a → rank node < b →
      currentWffSourceOriginalFuel original assignment a node = currentWffSourceOriginalFuel original assignment b node
    from stable _ node rfl a b ha hb
  intro k
  refine Nat.strongRecOn k ?_
  intro k ih node hn a b ha hb
  cases a with
  | zero => omega
  | succ a =>
    cases b with
    | zero => omega
    | succ b =>
      have children : ∀ child ∈ currentWffHeapChildren (original node),
          currentWffSourceOriginalFuel original assignment a child = currentWffSourceOriginalFuel original assignment b child := by
        intro child hc
        have edge := acyclic node child hc
        exact ih (rank child) (by omega) child rfl a b (by omega) (by omega)
      cases shape : original node with
      | «variable» name => simp only [currentWffSourceOriginalFuel,shape]
      | constant value => simp only [currentWffSourceOriginalFuel,shape]
      | negative child =>
        simp only [currentWffSourceOriginalFuel,shape]
        rw [children child (by simp [shape,currentWffHeapChildren])]
      | binary code left right =>
        simp only [currentWffSourceOriginalFuel,shape]
        rw [children left (by simp [shape,currentWffHeapChildren]),children right (by simp [shape,currentWffHeapChildren])]
      | marker code index payload nodes =>
        simp only [currentWffSourceOriginalFuel,shape]
        cases tag : currentWffSourceLogicalKind code with
        | none => rfl
        | some kind =>
          apply congrArg (currentWffSourceLogicalValues kind)
          apply List.map_congr_left
          intro child hc
          exact children child (by simpa [shape,currentWffHeapChildren] using hc)

def currentWffSourceOriginalEval {N : Nat} (original : Fin N → CurrentWffHeapShape N)
    (assignment : String → Bool) (rank : Fin N → Nat) (node : Fin N) : Bool :=
  currentWffSourceOriginalFuel original assignment (rank node+1) node

theorem current_wff_source_original_eval_values {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (assignment : String → Bool) (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (supported : CurrentWffSourceLogicalHeap original) :
    CurrentWffSourceOriginalValues original assignment (currentWffSourceOriginalEval original assignment rank) := by
  intro node
  have childValue : ∀ child ∈ currentWffHeapChildren (original node),
      currentWffSourceOriginalFuel original assignment (rank node) child = currentWffSourceOriginalEval original assignment rank child := by
    intro child hc
    exact current_wff_source_original_fuel_stable original assignment rank acyclic child _ _
      (acyclic node child hc) (Nat.lt_succ_self _)
  cases shape : original node with
  | «variable» name => simp only [currentWffSourceOriginalEval,currentWffSourceOriginalFuel,shape]
  | constant value => simp only [currentWffSourceOriginalEval,currentWffSourceOriginalFuel,shape]
  | negative child =>
    simp only [currentWffSourceOriginalEval,currentWffSourceOriginalFuel,shape]
    rw [childValue child (by simp [shape,currentWffHeapChildren])]
    rfl
  | binary code left right =>
    simp only [currentWffSourceOriginalEval,currentWffSourceOriginalFuel,shape]
    rw [childValue left (by simp [shape,currentWffHeapChildren]),childValue right (by simp [shape,currentWffHeapChildren])]
    rfl
  | marker code index payload nodes =>
    obtain ⟨_,kind,tag⟩ := supported node code index payload nodes shape
    refine ⟨kind,tag,?_⟩
    simp only [currentWffSourceOriginalEval,currentWffSourceOriginalFuel,shape,tag]
    apply congrArg (currentWffSourceLogicalValues kind)
    apply List.map_congr_left
    intro child hc
    exact childValue child (by simpa [shape,currentWffHeapChildren] using hc)

theorem current_wff_source_original_eval_assignment_frame {N : Nat}
    (original : Fin N → CurrentWffHeapShape N) (assignment extended : String → Bool)
    (rank : Fin N → Nat)
    (frame : ∀ node name, original node = .variable name → extended name = assignment name)
    (node : Fin N) :
    currentWffSourceOriginalEval original extended rank node = currentWffSourceOriginalEval original assignment rank node := by
  have fuelFrame : ∀ fuel node, currentWffSourceOriginalFuel original extended fuel node =
      currentWffSourceOriginalFuel original assignment fuel node := by
    intro fuel
    induction fuel with
    | zero => intro node; rfl
    | succ fuel ih =>
      intro node
      cases shape : original node with
      | «variable» name => simpa only [currentWffSourceOriginalFuel,shape] using frame node name shape
      | constant value => simp only [currentWffSourceOriginalFuel,shape]
      | negative child => simp only [currentWffSourceOriginalFuel,shape,ih]
      | binary code left right => simp only [currentWffSourceOriginalFuel,shape,ih]
      | marker code index payload children =>
        simp only [currentWffSourceOriginalFuel,shape]
        cases tag : currentWffSourceLogicalKind code with
        | none => rfl
        | some kind =>
          apply congrArg (currentWffSourceLogicalValues kind)
          apply List.map_congr_left
          intro child _hc
          exact ih child
  exact fuelFrame _ node

-- Conditional only on extracting the exact source-cache run. Original values
-- and their agreement with the user's reserved-variable assignment are derived.
theorem current_wff_source_cache_root_original_value {N : Nat} {Payload : Type}
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (supported : CurrentWffSourceLogicalHeap original)
    (final : CurrentWffSourceState N Payload) (assignment extended : String → Bool)
    (reserved : Finset String)
    (covered : ∀ id name, original id = .variable name → name ∈ reserved)
    (frame : ∀ name ∈ reserved, extended name = assignment name)
    (model : CurrentWffSourceCacheModel final extended)
    (node : Fin N) (wire : String) (after : Fin N → Option String)
    (run : CurrentWffSourceCacheRun original payloads final (.node node) (fun _ => none) [wire] after) :
    extended wire = currentWffSourceOriginalEval original assignment rank node ∧
      CurrentWffSourceHeapMeaning extended (currentWffSourceOriginalEval original extended rank) after := by
  obtain ⟨heap,root⟩ := current_wff_source_cache_run_original_meaning original payloads final extended
    (currentWffSourceOriginalEval original extended rank) model
    (current_wff_source_original_eval_values original extended rank acyclic supported)
    (.node node) (fun _ => none) after [wire] run (by intro id name hit; cases hit)
  have rootValue : extended wire = currentWffSourceOriginalEval original extended rank node := by
    simpa [currentWffObjectJobRoots] using root
  exact ⟨rootValue.trans (current_wff_source_original_eval_assignment_frame original assignment extended rank
    (fun id name shape => frame name (covered id name shape)) node),heap⟩

-- The source-cache certificate is now EXTRACTED by the actual constructors and
-- rank induction. Neither a successful run nor a semantic certificate is assumed.
theorem current_wff_source_initial_original_numeric {N : Nat} {Payload : Type} [DecidableEq Payload]
    (original : Fin N → CurrentWffHeapShape N) (payloads : Nat → Payload)
    (rank : Fin N → Nat)
    (acyclic : ∀ node child, child ∈ currentWffHeapChildren (original node) → rank child < rank node)
    (safe : CurrentWffHeapNoDoubleNot original) (supported : CurrentWffSourceLogicalHeap original)
    (node : Fin N) (reserved : Finset String)
    (covered : ∀ id name, original id = .variable name → name ∈ reserved) :
    ∃ after tree wire log n,
      CurrentWffSourceRun original payloads n (currentWffSourceInitial Payload node reserved) after ∧
      CurrentWffSourceTerminal after ∧ after.2.2.1 = [.variable wire] ∧
      CurrentWffObjectRun original (.node node) (fun _ => none) [tree] after.2.2.2.1 log ∧
      CurrentWffSourceResult after node tree wire ∧
      CurrentWffSourceCacheRun original payloads after (.node node) (fun _ => none) [wire] after.2.2.2.1 ∧
      ∀ assignment : String → Bool, ∃ extended : String → Bool, ∃ numeric : Nat → Bool,
        (∀ name ∈ reserved, extended name = assignment name) ∧
        numeric = currentWffNumericAssignment after.2.2.2.2.1.2.1 extended ∧
        CurrentWffProgramNumericModel after.2.2.2.2.1 numeric ∧
        CurrentWffBlockCacheSatisfied (currentWffScalarLogicalRecipe Payload) extended after.2.2.2.2.1.1 ∧
        CurrentWffSourceCacheModel after extended ∧
        CurrentWffSourceSemanticRun original payloads extended n (currentWffSourceInitial Payload node reserved) after ∧
        extended wire = currentWffSourceOriginalEval original assignment rank node ∧
        CurrentWffSourceHeapMeaning extended (currentWffSourceOriginalEval original extended rank) after.2.2.2.1 := by
  obtain ⟨after,tree,wire,log,n,run,objects,_tasks,_held,stack,result,certificate,terminal,_witness⟩ :=
    current_wff_source_initial_terminal_numeric original payloads rank acyclic safe supported node reserved covered
  refine ⟨after,tree,wire,log,n,run,terminal,stack,objects,result,certificate,?_⟩
  intro assignment
  obtain ⟨extended,numeric,frame,codec,model,satisfied,table,semantics⟩ :=
    current_wff_source_initial_run_semantic_numeric original payloads node reserved covered n after run assignment
  have meaning := current_wff_source_cache_root_original_value original payloads rank acyclic supported after
    assignment extended reserved covered frame table node wire after.2.2.2.1 certificate
  exact ⟨extended,numeric,frame,codec,model,satisfied,table,semantics,meaning⟩

end CryptoQUBO
