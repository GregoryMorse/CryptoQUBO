module
public import CryptoQUBO.CurrentWffCompilerStack
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Disjoint source caches: Bool constant_symbols; Lrev's one-tuple NOT keys and
-- ordered (opcode,left,right) triples. Multi-output marker keys are separate work.
inductive CurrentWffScalarKey where
  | constant : Bool → CurrentWffScalarKey
  | negative : String → CurrentWffScalarKey
  | binary : Fin 16 → String → String → CurrentWffScalarKey
  deriving DecidableEq

def currentWffScalarInputs : CurrentWffScalarKey → Finset String
  | .constant _ => ∅
  | .negative wire => {wire}
  | .binary _ a b => {a,b}

def currentWffScalarValue (assignment : String → Bool) : CurrentWffScalarKey → Bool
  | .constant b => b
  | .negative wire => !(assignment wire)
  | .binary code a b => currentWffOpcodeValue code (assignment a) (assignment b)

def CurrentWffScalarState := List (String × CurrentWffScalarKey) ×
  (CurrentWffScalarKey → Option String) × (Nat × Finset String)

def currentWffScalarInitial (reserved : Finset String) : CurrentWffScalarState :=
  ([],fun _ => none,(0,reserved))

def CurrentWffScalarInvariant (state : CurrentWffScalarState) : Prop :=
  (∀ wire key, (wire,key) ∈ state.1 → wire ∈ state.2.2.2 ∧ currentWffScalarInputs key ⊆ state.2.2.2) ∧
  (∀ key wire, state.2.1 key = some wire → (wire,key) ∈ state.1)

def CurrentWffScalarSatisfied (assignment : String → Bool) (state : CurrentWffScalarState) : Prop :=
  ∀ wire key, (wire,key) ∈ state.1 → assignment wire = currentWffScalarValue assignment key

def currentWffScalarStep (keys : Finset String) (key : CurrentWffScalarKey)
    (state : CurrentWffScalarState) : String × CurrentWffScalarState :=
  match state.2.1 key with
  | some wire => (wire,state)
  | none =>
    let fresh := currentWffNameAllocate keys state.2.2
    (fresh.1,(state.1++[(fresh.1,key)],Function.update state.2.1 key (some fresh.1),fresh.2))

theorem current_wff_scalar_initial_invariant (reserved : Finset String) :
    CurrentWffScalarInvariant (currentWffScalarInitial reserved) := by
  constructor
  · intro wire key hm; simp [currentWffScalarInitial] at hm
  · intro key wire hh; simp [currentWffScalarInitial] at hh

theorem current_wff_scalar_initial_satisfied (assignment : String → Bool) (reserved : Finset String) :
    CurrentWffScalarSatisfied assignment (currentWffScalarInitial reserved) := by
  intro wire key hm
  simp [currentWffScalarInitial] at hm

theorem current_wff_scalar_update_value (assignment : String → Bool) (key : CurrentWffScalarKey)
    (wire : String) (value : Bool) (hf : wire ∉ currentWffScalarInputs key) :
    currentWffScalarValue (Function.update assignment wire value) key = currentWffScalarValue assignment key := by
  cases key with
  | constant b => rfl
  | negative input =>
    have h : input ≠ wire := by simpa [currentWffScalarInputs,eq_comm] using hf
    simp [currentWffScalarValue,Function.update,h]
  | binary code a b =>
    have h : a ≠ wire ∧ b ≠ wire := by simpa [currentWffScalarInputs,eq_comm] using hf
    simp [currentWffScalarValue,Function.update,h.1,h.2]

theorem current_wff_scalar_step_invariant (keys : Finset String) (key : CurrentWffScalarKey)
    (state : CurrentWffScalarState) (hi : CurrentWffScalarInvariant state)
    (inputs : currentWffScalarInputs key ⊆ state.2.2.2) :
    let result := currentWffScalarStep keys key state
    CurrentWffScalarInvariant result.2 ∧ result.2.2.1 key = some result.1 ∧
      (result.1,key) ∈ result.2.1 ∧ state.2.2.2 ⊆ result.2.2.2.2 := by
  cases hh : state.2.1 key with
  | some wire =>
    simp only [currentWffScalarStep,hh]
    exact ⟨hi,True.intro,hi.2 key wire hh,Finset.Subset.refl _⟩
  | none =>
    have hf := current_wff_name_allocate_contract keys state.2.2
    have hu : (currentWffNameAllocate keys state.2.2).2.2 =
        insert (currentWffNameAllocate keys state.2.2).1 state.2.2.2 := hf.2.2.2.1
    simp only [currentWffScalarStep,hh]
    refine ⟨⟨?_,?_⟩,?_,?_,?_⟩
    · intro wire old hm
      rcases List.mem_append.mp hm with hm | hm
      · have h := hi.1 wire old hm
        rw [hu]
        exact ⟨Finset.mem_insert_of_mem h.1,h.2.trans (Finset.subset_insert _ _)⟩
      · rcases Prod.mk.inj (List.mem_singleton.mp hm) with ⟨rfl,rfl⟩
        rw [hu]
        exact ⟨Finset.mem_insert_self _ _,inputs.trans (Finset.subset_insert _ _)⟩
    · intro old wire he
      by_cases hk : old = key
      · subst old
        simp [Function.update] at he
        subst wire
        exact List.mem_append_right _ (by simp)
      · have hc : state.2.1 old = some wire := by simpa [Function.update,hk] using he
        exact List.mem_append_left _ (hi.2 old wire hc)
    · simp [Function.update]
    · exact List.mem_append_right _ (by simp)
    · rw [hu]; exact Finset.subset_insert _ _

-- A miss builds an explicit valuation, rather than accepting a cache provider.
-- Freshness preserves all old equations and the new key's input values.
theorem current_wff_scalar_step_extension (keys : Finset String) (key : CurrentWffScalarKey)
    (state : CurrentWffScalarState) (hi : CurrentWffScalarInvariant state)
    (inputs : currentWffScalarInputs key ⊆ state.2.2.2)
    (assignment : String → Bool) (hs : CurrentWffScalarSatisfied assignment state) :
    let result := currentWffScalarStep keys key state
    ∃ extended : String → Bool, CurrentWffScalarSatisfied extended result.2 ∧
      (∀ wire ∈ state.2.2.2, extended wire = assignment wire) ∧
      extended result.1 = currentWffScalarValue extended key := by
  cases hh : state.2.1 key with
  | some wire =>
    simp only [currentWffScalarStep,hh]
    exact ⟨assignment,hs,by intro wire _; rfl,hs wire key (hi.2 key wire hh)⟩
  | none =>
    let fresh := currentWffNameAllocate keys state.2.2
    have hf : fresh.1 ∉ state.2.2.2 := (current_wff_name_allocate_contract keys state.2.2).1
    let extended := Function.update assignment fresh.1 (currentWffScalarValue assignment key)
    have frame : ∀ wire ∈ state.2.2.2, extended wire = assignment wire := by
      intro wire hw
      have hn : wire ≠ fresh.1 := by intro he; subst wire; exact hf hw
      simp [extended,hn]
    have keyframe : currentWffScalarValue extended key = currentWffScalarValue assignment key := by
      apply current_wff_scalar_update_value
      intro hm; exact hf (inputs hm)
    have own : extended fresh.1 = currentWffScalarValue extended key := by
      rw [keyframe]
      simp [extended]
    simp only [currentWffScalarStep,hh]
    refine ⟨extended,?_,frame,own⟩
    intro wire old hm
    rcases List.mem_append.mp hm with hm | hm
    · have hscope := hi.1 wire old hm
      rw [frame wire hscope.1,hs wire old hm]
      symm
      apply current_wff_scalar_update_value
      intro hi'; exact hf (hscope.2 hi')
    · rcases Prod.mk.inj (List.mem_singleton.mp hm) with ⟨rfl,rfl⟩
      exact own

def currentWffScalarRun : CurrentWffScalarState → List (Finset String × CurrentWffScalarKey) →
    List String × CurrentWffScalarState
  | state,[] => ([],state)
  | state,(keys,key)::requests =>
    let one := currentWffScalarStep keys key state
    let rest := currentWffScalarRun one.2 requests
    (one.1::rest.1,rest.2)

-- This is an operational input-name domain, not a correctness/cached-truth premise.
-- The actual syntax/heap caller must derive it from originals and prior outputs.
def CurrentWffScalarRequestsReady : CurrentWffScalarState → List (Finset String × CurrentWffScalarKey) → Prop
  | _,[] => True
  | state,(keys,key)::requests => currentWffScalarInputs key ⊆ state.2.2.2 ∧
      CurrentWffScalarRequestsReady (currentWffScalarStep keys key state).2 requests

theorem current_wff_scalar_run_extension (state : CurrentWffScalarState)
    (requests : List (Finset String × CurrentWffScalarKey))
    (hi : CurrentWffScalarInvariant state) (ready : CurrentWffScalarRequestsReady state requests)
    (assignment : String → Bool) (hs : CurrentWffScalarSatisfied assignment state) :
    let result := currentWffScalarRun state requests
    CurrentWffScalarInvariant result.2 ∧ state.2.2.2 ⊆ result.2.2.2.2 ∧
      ∃ extended : String → Bool, CurrentWffScalarSatisfied extended result.2 ∧
        ∀ wire ∈ state.2.2.2, extended wire = assignment wire := by
  induction requests generalizing state assignment with
  | nil => exact ⟨hi,Finset.Subset.refl _,assignment,hs,by intro _ _; rfl⟩
  | cons request requests ih =>
    obtain ⟨keys,key⟩ := request
    obtain ⟨hin,_,_,hsub⟩ := current_wff_scalar_step_invariant keys key state hi ready.1
    obtain ⟨mid,hmid,hframe,_⟩ := current_wff_scalar_step_extension keys key state hi ready.1 assignment hs
    obtain ⟨hfinal,hsub',last,hlast,hframe'⟩ := ih (currentWffScalarStep keys key state).2 hin ready.2 mid hmid
    exact ⟨hfinal,hsub.trans hsub',last,hlast,by
      intro wire hw
      exact (hframe' wire (hsub hw)).trans (hframe wire hw)⟩

-- The entire request sequence starts from EMPTY own caches; cached result truth
-- at the FINAL valuation is derived from that run's logged definitions.
theorem current_wff_scalar_empty_run_witness (reserved : Finset String)
    (requests : List (Finset String × CurrentWffScalarKey))
    (ready : CurrentWffScalarRequestsReady (currentWffScalarInitial reserved) requests)
    (assignment : String → Bool) :
    let result := currentWffScalarRun (currentWffScalarInitial reserved) requests
    ∃ extended : String → Bool, CurrentWffScalarSatisfied extended result.2 ∧
      (∀ wire ∈ reserved, extended wire = assignment wire) ∧
      ∀ key wire, result.2.2.1 key = some wire → extended wire = currentWffScalarValue extended key := by
  obtain ⟨hi,_,extended,hs,frame⟩ := current_wff_scalar_run_extension _ requests
    (current_wff_scalar_initial_invariant reserved) ready assignment
    (current_wff_scalar_initial_satisfied assignment reserved)
  exact ⟨extended,hs,frame,by intro key wire hh; exact hs wire key (hi.2 key wire hh)⟩

-- Every returned request remains represented even if later requests use a cache.
theorem current_wff_scalar_step_log_preserved (keys : Finset String)
    (key : CurrentWffScalarKey) (state : CurrentWffScalarState) :
    ∀ wire old, (wire,old) ∈ state.1 →
      (wire,old) ∈ (currentWffScalarStep keys key state).2.1 := by
  intro wire old hm
  cases hh : state.2.1 key with
  | some out => simpa only [currentWffScalarStep,hh] using hm
  | none =>
    simp only [currentWffScalarStep,hh]
    exact List.mem_append_left _ hm

theorem current_wff_scalar_run_log_preserved (state : CurrentWffScalarState)
    (requests : List (Finset String × CurrentWffScalarKey)) :
    ∀ wire old, (wire,old) ∈ state.1 →
      (wire,old) ∈ (currentWffScalarRun state requests).2.1 := by
  induction requests generalizing state with
  | nil => exact fun _ _ hm => hm
  | cons request requests ih =>
    intro wire old hm
    exact ih _ wire old (current_wff_scalar_step_log_preserved request.1 request.2 state wire old hm)

theorem current_wff_scalar_run_outputs_logged (state : CurrentWffScalarState)
    (requests : List (Finset String × CurrentWffScalarKey))
    (hi : CurrentWffScalarInvariant state) (ready : CurrentWffScalarRequestsReady state requests) :
    let result := currentWffScalarRun state requests
    List.Forall₂ (fun wire request => (wire,request.2) ∈ result.2.1) result.1 requests := by
  induction requests generalizing state with
  | nil => exact .nil
  | cons request requests ih =>
    obtain ⟨keys,key⟩ := request
    obtain ⟨hin,_,hm,_⟩ := current_wff_scalar_step_invariant keys key state hi ready.1
    exact .cons (current_wff_scalar_run_log_preserved _ requests _ _ hm)
      (ih _ hin ready.2)

-- This is the Boolean relation of the actual scalar emitter: source unit clauses,
-- the two NOT clauses, and all sixteen accepted binary rows. Numeric varmap
-- serialization and multi-output/deferred marker clauses are separate contracts.
def currentWffScalarCnf (assignment : String → Bool) (wire : String) :
    CurrentWffScalarKey → Bool
  | .constant b => if b then assignment wire else !(assignment wire)
  | .negative input => (assignment wire || assignment input) &&
      (!(assignment wire) || !(assignment input))
  | .binary code a b => currentWffOpcodeCnf code (assignment wire) (assignment a) (assignment b)

theorem current_wff_scalar_cnf_relation (assignment : String → Bool)
    (wire : String) (key : CurrentWffScalarKey) :
    currentWffScalarCnf assignment wire key = true ↔
      assignment wire = currentWffScalarValue assignment key := by
  cases key with
  | constant b => cases b <;> cases h : assignment wire <;>
      simp [currentWffScalarCnf,currentWffScalarValue,h]
  | negative input => cases h : assignment wire <;> cases hi : assignment input <;>
      simp [currentWffScalarCnf,currentWffScalarValue,h,hi]
  | binary code a b => exact current_wff_opcode_cnf_relation code _ _ _

theorem current_wff_scalar_log_cnf_relation (assignment : String → Bool)
    (state : CurrentWffScalarState) :
    (∀ wire key, (wire,key) ∈ state.1 → currentWffScalarCnf assignment wire key = true) ↔
      CurrentWffScalarSatisfied assignment state := by
  constructor
  · intro h wire key hm
    exact (current_wff_scalar_cnf_relation assignment wire key).mp (h wire key hm)
  · intro h wire key hm
    exact (current_wff_scalar_cnf_relation assignment wire key).mpr (h wire key hm)

-- ONE final assignment satisfies all emitted definitions and every returned
-- request, in original order including repeated keys and aliased inputs.
theorem current_wff_scalar_empty_run_joint_witness (reserved : Finset String)
    (requests : List (Finset String × CurrentWffScalarKey))
    (ready : CurrentWffScalarRequestsReady (currentWffScalarInitial reserved) requests)
    (assignment : String → Bool) :
    let result := currentWffScalarRun (currentWffScalarInitial reserved) requests
    ∃ extended : String → Bool,
      (∀ wire ∈ reserved, extended wire = assignment wire) ∧
      (∀ wire key, (wire,key) ∈ result.2.1 → currentWffScalarCnf extended wire key = true) ∧
      List.Forall₂ (fun wire request => extended wire = currentWffScalarValue extended request.2)
        result.1 requests := by
  obtain ⟨extended,hs,frame,_⟩ := current_wff_scalar_empty_run_witness reserved requests ready assignment
  refine ⟨extended,frame,(current_wff_scalar_log_cnf_relation extended _).mpr hs,?_⟩
  have logged := current_wff_scalar_run_outputs_logged _ requests
    (current_wff_scalar_initial_invariant reserved) ready
  exact logged.imp (fun wire request hm => hs wire request.2 hm)

end CryptoQUBO
