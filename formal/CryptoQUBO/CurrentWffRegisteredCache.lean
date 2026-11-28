module
public import CryptoQUBO.CurrentWffRootRemoval
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- An event carries the actual ordered dependency registration list separately
-- from its cache key. Parity keys forget order; numeric insertion does not.
def CurrentWffRegisteredCacheEvent (Key : Type) := Key × List String

def CurrentWffRegisteredCacheState (Key : Type) :=
  CurrentWffBlockCacheState Key × CurrentWffVarmapState

def currentWffRegisteredCacheInitial {Key : Type} (reserved : Finset String) :
    CurrentWffRegisteredCacheState Key := (currentWffBlockCacheInitial reserved,currentWffVarmapInitial)

def CurrentWffRegisteredCacheInvariant {Key : Type} (recipe : CurrentWffCacheRecipe Key)
    (deps : Key → Finset String) (state : CurrentWffRegisteredCacheState Key) : Prop :=
  CurrentWffBlockCacheInvariant recipe state.1 ∧ CurrentWffVarmapInvariant state.2 ∧
  (∀ wire ∈ state.2.1, wire ∈ state.1.2.2.2) ∧
  ∀ outputs key, (outputs,key) ∈ state.1.1 →
    (∀ wire ∈ outputs, wire ∈ state.2.1) ∧ (∀ wire ∈ deps key, wire ∈ state.2.1)

def currentWffRegisteredCacheGuard {Key : Type}
    (state : CurrentWffRegisteredCacheState Key) (event : CurrentWffRegisteredCacheEvent Key) : Finset String :=
  (currentWffVarmapRegister state.2 event.2).1.toFinset

def currentWffRegisteredCacheStep {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (event : CurrentWffRegisteredCacheEvent Key)
    (state : CurrentWffRegisteredCacheState Key) : List String × CurrentWffRegisteredCacheState Key :=
  match state.1.2.1 event.1 with
  | some outputs => (outputs,state)
  | none =>
    let before := currentWffVarmapRegister state.2 event.2
    let one := currentWffBlockCacheStep recipe before.1.toFinset event.1 state.1
    (one.1,(one.2,currentWffVarmapRegister before one.1))

theorem current_wff_varmap_register_membership (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (wires : List String) (wire : String) :
    wire ∈ (currentWffVarmapRegister state wires).1 ↔ wire ∈ state.1 ∨ wire ∈ wires := by
  have hr := (current_wff_varmap_register_invariant state hi wires).2.1
  simpa only [List.mem_toFinset,Finset.mem_union] using Finset.ext_iff.mp hr wire

theorem current_wff_registered_cache_initial {Key : Type}
    (recipe : CurrentWffCacheRecipe Key) (deps : Key → Finset String) (reserved : Finset String) :
    CurrentWffRegisteredCacheInvariant recipe deps (currentWffRegisteredCacheInitial reserved) := by
  refine ⟨(current_wff_block_cache_initial recipe reserved (fun _ => false)).1,
    current_wff_varmap_initial,?_,?_⟩
  · intro wire hm; simp [currentWffRegisteredCacheInitial,currentWffVarmapInitial] at hm
  · intro outputs key hm; simp [currentWffRegisteredCacheInitial,currentWffBlockCacheInitial] at hm

theorem current_wff_registered_cache_step_projection {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (event : CurrentWffRegisteredCacheEvent Key)
    (state : CurrentWffRegisteredCacheState Key) :
    (currentWffRegisteredCacheStep recipe event state).1 =
      (currentWffBlockCacheStep recipe (currentWffRegisteredCacheGuard state event) event.1 state.1).1 ∧
    (currentWffRegisteredCacheStep recipe event state).2.1 =
      (currentWffBlockCacheStep recipe (currentWffRegisteredCacheGuard state event) event.1 state.1).2 := by
  cases hh : state.1.2.1 event.1 <;>
    simp [currentWffRegisteredCacheStep,currentWffRegisteredCacheGuard,currentWffBlockCacheStep,hh]
  rfl

theorem current_wff_registered_cache_step_invariant {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (deps : Key → Finset String)
    (depScope : ∀ key, deps key ⊆ recipe.1 key)
    (event : CurrentWffRegisteredCacheEvent Key) (state : CurrentWffRegisteredCacheState Key)
    (hi : CurrentWffRegisteredCacheInvariant recipe deps state)
    (faithful : event.2.toFinset = deps event.1)
    (ready : recipe.1 event.1 ⊆ state.1.2.2.2) :
    let result := currentWffRegisteredCacheStep recipe event state
    CurrentWffRegisteredCacheInvariant recipe deps result.2 ∧
      (∀ wire ∈ result.1, wire ∈ result.2.2.1) ∧
      (∀ wire ∈ state.2.1, wire ∈ result.2.2.1) := by
  cases hh : state.1.2.1 event.1 with
  | some outputs =>
    have hm := hi.1.2 event.1 outputs hh
    simpa only [currentWffRegisteredCacheStep,hh] using
      And.intro hi (And.intro ((hi.2.2.2 outputs event.1 hm).1) (fun _ hw => hw))
  | none =>
    let before := currentWffVarmapRegister state.2 event.2
    let one := currentWffBlockCacheStep recipe before.1.toFinset event.1 state.1
    let after := currentWffVarmapRegister before one.1
    have hb := current_wff_varmap_register_invariant state.2 hi.2.1 event.2
    have ha := current_wff_varmap_register_invariant before hb.1 one.1
    have hc := current_wff_block_cache_step_invariant recipe before.1.toFinset event.1 state.1 hi.1 ready
    have oldBefore : ∀ wire ∈ state.2.1, wire ∈ before.1 := by
      intro wire hw
      exact (current_wff_varmap_register_membership state.2 hi.2.1 event.2 wire).mpr (Or.inl hw)
    have depsBefore : ∀ wire ∈ deps event.1, wire ∈ before.1 := by
      intro wire hw
      have hw' : wire ∈ event.2 := List.mem_toFinset.mp (faithful.symm ▸ hw)
      exact (current_wff_varmap_register_membership state.2 hi.2.1 event.2 wire).mpr (Or.inr hw')
    have beforeAfter : ∀ wire ∈ before.1, wire ∈ after.1 := by
      intro wire hw
      exact (current_wff_varmap_register_membership before hb.1 one.1 wire).mpr (Or.inl hw)
    have outputsAfter : ∀ wire ∈ one.1, wire ∈ after.1 := by
      intro wire hw
      exact (current_wff_varmap_register_membership before hb.1 one.1 wire).mpr (Or.inr hw)
    have oldAfter : ∀ wire ∈ state.2.1, wire ∈ after.1 := fun wire hw => beforeAfter wire (oldBefore wire hw)
    rw [show currentWffRegisteredCacheStep recipe event state = (one.1,(one.2,after)) by
      simp only [currentWffRegisteredCacheStep,hh]; rfl]
    change CurrentWffRegisteredCacheInvariant recipe deps (one.2,after) ∧
      (∀ wire ∈ one.1, wire ∈ after.1) ∧ (∀ wire ∈ state.2.1, wire ∈ after.1)
    refine ⟨⟨hc.1,ha.1,?_,?_⟩,outputsAfter,oldAfter⟩
    · intro wire hw
      rcases (current_wff_varmap_register_membership before hb.1 one.1 wire).mp hw with hw | hw
      · rcases (current_wff_varmap_register_membership state.2 hi.2.1 event.2 wire).mp hw with hw | hw
        · exact hc.2.2.2 (hi.2.2.1 wire hw)
        · have hd : wire ∈ deps event.1 := faithful ▸ List.mem_toFinset.mpr hw
          exact hc.2.2.2 (ready (depScope event.1 hd))
      · exact (hc.1.1 one.1 event.1 hc.2.1).2.1 wire hw
    · intro outputs old hm
      have hm' : (outputs,old) ∈ state.1.1 ++ [(one.1,event.1)] := by
        simpa only [one,currentWffBlockCacheStep,hh] using hm
      rcases List.mem_append.mp hm' with hm' | hm'
      · exact ⟨fun wire hw => oldAfter wire ((hi.2.2.2 outputs old hm').1 wire hw),
          fun wire hw => oldAfter wire ((hi.2.2.2 outputs old hm').2 wire hw)⟩
      · rcases Prod.mk.inj (List.mem_singleton.mp hm') with ⟨rfl,rfl⟩
        exact ⟨outputsAfter,fun wire hw => beforeAfter wire (depsBefore wire hw)⟩

def currentWffRegisteredCacheRun {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) : CurrentWffRegisteredCacheState Key →
      List (CurrentWffRegisteredCacheEvent Key) → List (List String) × CurrentWffRegisteredCacheState Key
  | state,[] => ([],state)
  | state,event::events =>
    let one := currentWffRegisteredCacheStep recipe event state
    let rest := currentWffRegisteredCacheRun recipe one.2 events
    (one.1::rest.1,rest.2)

-- Allocation guards come from evolving registration, not supplied witnesses.
def currentWffRegisteredCacheRequests {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) : CurrentWffRegisteredCacheState Key →
      List (CurrentWffRegisteredCacheEvent Key) → List (Finset String × Key)
  | _,[] => []
  | state,event::events => (currentWffRegisteredCacheGuard state event,event.1) ::
      currentWffRegisteredCacheRequests recipe (currentWffRegisteredCacheStep recipe event state).2 events

def CurrentWffRegisteredCacheReady {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) : CurrentWffRegisteredCacheState Key →
      List (CurrentWffRegisteredCacheEvent Key) → Prop
  | _,[] => True
  | state,event::events => recipe.1 event.1 ⊆ state.1.2.2.2 ∧
      CurrentWffRegisteredCacheReady recipe (currentWffRegisteredCacheStep recipe event state).2 events

theorem current_wff_registered_cache_run_projection {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (state : CurrentWffRegisteredCacheState Key)
    (events : List (CurrentWffRegisteredCacheEvent Key)) :
    let result := currentWffRegisteredCacheRun recipe state events
    (result.1,result.2.1) = currentWffBlockCacheRun recipe state.1
      (currentWffRegisteredCacheRequests recipe state events) := by
  induction events generalizing state with
  | nil => rfl
  | cons event events ih =>
    have hp := current_wff_registered_cache_step_projection recipe event state
    simp only [currentWffRegisteredCacheRun,currentWffRegisteredCacheRequests,currentWffBlockCacheRun]
    rw [← hp.2,← hp.1]
    exact congrArg (fun result => ((currentWffRegisteredCacheStep recipe event state).1 :: result.1,result.2))
      (ih (currentWffRegisteredCacheStep recipe event state).2)

theorem current_wff_registered_cache_ready_projection {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (state : CurrentWffRegisteredCacheState Key)
    (events : List (CurrentWffRegisteredCacheEvent Key))
    (ready : CurrentWffRegisteredCacheReady recipe state events) :
    CurrentWffBlockCacheReady recipe state.1 (currentWffRegisteredCacheRequests recipe state events) := by
  induction events generalizing state with
  | nil => trivial
  | cons event events ih =>
    change recipe.1 event.1 ⊆ state.1.2.2.2 ∧ _
    refine ⟨ready.1,?_⟩
    rw [← (current_wff_registered_cache_step_projection recipe event state).2]
    exact ih _ ready.2

theorem current_wff_registered_cache_run_invariant {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (deps : Key → Finset String)
    (depScope : ∀ key, deps key ⊆ recipe.1 key)
    (state : CurrentWffRegisteredCacheState Key) (events : List (CurrentWffRegisteredCacheEvent Key))
    (hi : CurrentWffRegisteredCacheInvariant recipe deps state)
    (faithful : ∀ event ∈ events, event.2.toFinset = deps event.1)
    (ready : CurrentWffRegisteredCacheReady recipe state events) :
    let result := currentWffRegisteredCacheRun recipe state events
    CurrentWffRegisteredCacheInvariant recipe deps result.2 ∧
      (∀ wire ∈ state.2.1, wire ∈ result.2.2.1) ∧
      ∀ outputs ∈ result.1, ∀ wire ∈ outputs, wire ∈ result.2.2.1 := by
  induction events generalizing state with
  | nil => exact ⟨hi,fun _ hw => hw,by simp [currentWffRegisteredCacheRun]⟩
  | cons event events ih =>
    obtain ⟨hin,hout,hframe⟩ := current_wff_registered_cache_step_invariant recipe deps depScope event state hi
      (faithful event (by simp)) ready.1
    obtain ⟨last,frame,registered⟩ := ih _ hin (fun other hm => faithful other (by simp [hm])) ready.2
    refine ⟨last,fun wire hw => frame wire (hframe wire hw),?_⟩
    intro outputs hm wire hw
    rcases List.mem_cons.mp hm with rfl | hm
    · exact frame wire (hout wire hw)
    · exact registered outputs hm wire hw

-- Reuse ONE final valuation for the whole run/log/cache, with the actual dynamic
-- allocation guards above. Ready is operational name availability, not truth.
theorem current_wff_registered_cache_empty_joint_witness {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (locality : CurrentWffCacheRecipeLocal recipe)
    (reserved : Finset String) (events : List (CurrentWffRegisteredCacheEvent Key))
    (ready : CurrentWffRegisteredCacheReady recipe (currentWffRegisteredCacheInitial reserved) events)
    (assignment : String → Bool) :
    let result := currentWffRegisteredCacheRun recipe (currentWffRegisteredCacheInitial reserved) events
    ∃ extended : String → Bool,
      (∀ wire ∈ reserved, extended wire = assignment wire) ∧
      CurrentWffBlockCacheSatisfied recipe extended result.2.1 ∧
      List.Forall₂ (fun outputs request => outputs.map extended = recipe.2.2 extended request.2)
        result.1 (currentWffRegisteredCacheRequests recipe (currentWffRegisteredCacheInitial reserved) events) ∧
      ∀ key outputs, result.2.1.2.1 key = some outputs → outputs.map extended = recipe.2.2 extended key := by
  have ready' := current_wff_registered_cache_ready_projection recipe _ events ready
  have witness := current_wff_block_cache_empty_joint_witness recipe locality reserved
    (currentWffRegisteredCacheRequests recipe (currentWffRegisteredCacheInitial reserved) events) ready' assignment
  have projection := current_wff_registered_cache_run_projection recipe
    (currentWffRegisteredCacheInitial reserved) events
  have hout := congrArg Prod.fst projection
  have hstate := congrArg Prod.snd projection
  dsimp only at hout hstate
  simp only [currentWffRegisteredCacheInitial] at hout hstate
  simpa only [currentWffRegisteredCacheInitial,← hout,← hstate] using witness

-- Concrete minimal source registration; parity's stored ordered representative
-- stays on each event while its lookup key uses the unordered odd support.
def currentWffScalarLogicalRegisteredDeps {Payload : Type} :
    Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload) → Finset String
  | .inl key => (currentWffScalarRegisteredInputs key).toFinset
  | .inr key => currentWffLogicalKeyInputs key

def currentWffScalarRegisteredEvent (Payload : Type) (key : CurrentWffScalarKey) :
    CurrentWffRegisteredCacheEvent (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)) :=
  (.inl key,currentWffScalarRegisteredInputs key)

def currentWffLogicalRegisteredEvent {Payload : Type} (kind : CurrentWffLogicalKind)
    (payload : Payload) (inputs : List String) :
    CurrentWffRegisteredCacheEvent (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)) :=
  (.inr (currentWffLogicalLookup kind payload inputs),
    currentWffMarkerOrderedInputs inputs (match kind with
      | .conjunction | .disjunction => false
      | .parity | .negatedParity => true))

theorem current_wff_scalar_logical_registered_deps_scope (Payload : Type) :
    ∀ key, currentWffScalarLogicalRegisteredDeps key ⊆ (currentWffScalarLogicalRecipe Payload).1 key := by
  intro key
  cases key with
  | inr logical => exact Finset.Subset.refl _
  | inl scalar =>
    cases scalar with
    | constant b => simp [currentWffScalarLogicalRegisteredDeps,currentWffScalarLogicalRecipe,currentWffScalarRegisteredInputs]
    | negative wire => exact Finset.Subset.refl _
    | binary code a b =>
      simp only [currentWffScalarLogicalRegisteredDeps,currentWffScalarLogicalRecipe,
        currentWffScalarRegisteredInputs,currentWffScalarInputs]
      split_ifs <;> simp

theorem current_wff_scalar_registered_event_faithful (Payload : Type) (key : CurrentWffScalarKey) :
    (currentWffScalarRegisteredEvent Payload key).2.toFinset =
      currentWffScalarLogicalRegisteredDeps (currentWffScalarRegisteredEvent Payload key).1 := rfl

theorem current_wff_logical_registered_event_faithful {Payload : Type} (kind : CurrentWffLogicalKind)
    (payload : Payload) (inputs : List String) :
    (currentWffLogicalRegisteredEvent kind payload inputs).2.toFinset =
      currentWffScalarLogicalRegisteredDeps (currentWffLogicalRegisteredEvent kind payload inputs).1 := by
  cases kind <;> rfl

def CurrentWffScalarLogicalEventInput (Payload : Type) :=
  Sum CurrentWffScalarKey (CurrentWffLogicalKind × Payload × List String)

def currentWffScalarLogicalRegisteredEvent {Payload : Type} :
    CurrentWffScalarLogicalEventInput Payload →
      CurrentWffRegisteredCacheEvent (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload))
  | .inl key => currentWffScalarRegisteredEvent Payload key
  | .inr logical => currentWffLogicalRegisteredEvent logical.1 logical.2.1 logical.2.2

theorem current_wff_scalar_logical_registered_event_faithful {Payload : Type}
    (input : CurrentWffScalarLogicalEventInput Payload) :
    (currentWffScalarLogicalRegisteredEvent input).2.toFinset =
      currentWffScalarLogicalRegisteredDeps (currentWffScalarLogicalRegisteredEvent input).1 := by
  cases input with
  | inl scalar => exact current_wff_scalar_registered_event_faithful Payload scalar
  | inr logical => exact current_wff_logical_registered_event_faithful logical.1 logical.2.1 logical.2.2

theorem current_wff_scalar_logical_registered_program {Payload : Type} [DecidableEq Payload]
    (reserved : Finset String) (inputs : List (CurrentWffScalarLogicalEventInput Payload))
    (ready : CurrentWffRegisteredCacheReady (currentWffScalarLogicalRecipe Payload)
      (currentWffRegisteredCacheInitial reserved) (inputs.map currentWffScalarLogicalRegisteredEvent))
    (assignment : String → Bool) :
    let recipe := currentWffScalarLogicalRecipe Payload
    let events := inputs.map currentWffScalarLogicalRegisteredEvent
    let result := currentWffRegisteredCacheRun recipe (currentWffRegisteredCacheInitial reserved) events
    CurrentWffRegisteredCacheInvariant recipe currentWffScalarLogicalRegisteredDeps result.2 ∧
      (∀ outputs ∈ result.1, ∀ wire ∈ outputs, wire ∈ result.2.2.1) ∧
      ∃ extended : String → Bool,
        (∀ wire ∈ reserved, extended wire = assignment wire) ∧
        CurrentWffBlockCacheSatisfied recipe extended result.2.1 ∧
        List.Forall₂ (fun outputs request => outputs.map extended = recipe.2.2 extended request.2)
          result.1 (currentWffRegisteredCacheRequests recipe (currentWffRegisteredCacheInitial reserved) events) ∧
        ∀ key outputs, result.2.1.2.1 key = some outputs → outputs.map extended = recipe.2.2 extended key := by
  have faithful : ∀ event ∈ inputs.map currentWffScalarLogicalRegisteredEvent,
      event.2.toFinset = currentWffScalarLogicalRegisteredDeps event.1 := by
    intro event hm
    obtain ⟨input,_,rfl⟩ := List.mem_map.mp hm
    exact current_wff_scalar_logical_registered_event_faithful input
  have invariant := current_wff_registered_cache_run_invariant (currentWffScalarLogicalRecipe Payload)
    currentWffScalarLogicalRegisteredDeps (current_wff_scalar_logical_registered_deps_scope Payload)
    (currentWffRegisteredCacheInitial reserved) _
    (current_wff_registered_cache_initial _ _ reserved) faithful ready
  exact ⟨invariant.1,invariant.2.2,current_wff_registered_cache_empty_joint_witness
    (currentWffScalarLogicalRecipe Payload) (current_wff_scalar_logical_recipe_local Payload)
    reserved _ ready assignment⟩

end CryptoQUBO
