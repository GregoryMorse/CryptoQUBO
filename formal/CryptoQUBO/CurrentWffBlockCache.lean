module
public import CryptoQUBO.CurrentWffLogicalMarker
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Generic finite gate recipe, not a successful solver/cache provider. A concrete
-- source bridge must supply syntactic width, inputs and fixed gate semantics and
-- prove locality. Cache truth itself is derived below from EMPTY own insertions.
def CurrentWffCacheRecipe (Key : Type) := (Key → Finset String) × (Key → Nat) ×
  ((String → Bool) → Key → List Bool)

def CurrentWffCacheRecipeLocal {Key : Type} (recipe : CurrentWffCacheRecipe Key) : Prop :=
  (∀ assignment key, (recipe.2.2 assignment key).length = recipe.2.1 key) ∧
  (∀ key assignment extended, (∀ wire ∈ recipe.1 key, assignment wire = extended wire) →
    recipe.2.2 assignment key = recipe.2.2 extended key)

def currentWffBlockAssignment (assignment : String → Bool) : List String → List Bool → String → Bool
  | wire::wires,value::values => Function.update (currentWffBlockAssignment assignment wires values) wire value
  | _,_ => assignment

theorem current_wff_block_assignment_frame (assignment : String → Bool)
    (wires : List String) (values : List Bool) (wire : String) (hn : wire ∉ wires) :
    currentWffBlockAssignment assignment wires values wire = assignment wire := by
  induction wires generalizing values with
  | nil => rfl
  | cons head wires ih =>
    cases values with
    | nil => rfl
    | cons value values =>
      have hh : wire ≠ head := fun he => hn (by simp [he])
      have ht : wire ∉ wires := fun hm => hn (List.mem_cons_of_mem head hm)
      simpa [currentWffBlockAssignment,Function.update,hh] using ih values ht

theorem current_wff_block_assignment_values (assignment : String → Bool)
    (wires : List String) (values : List Bool) (hn : wires.Nodup)
    (hl : wires.length = values.length) :
    wires.map (currentWffBlockAssignment assignment wires values) = values := by
  induction wires generalizing values with
  | nil => cases values <;> simp_all
  | cons wire wires ih =>
    cases values with
    | nil => simp at hl
    | cons value values =>
      have hd := List.nodup_cons.mp hn
      have hm : wires.map (Function.update (currentWffBlockAssignment assignment wires values) wire value) =
          wires.map (currentWffBlockAssignment assignment wires values) := by
        apply List.map_congr_left
        intro other ho
        have he : other ≠ wire := by intro h; subst other; exact hd.1 ho
        simp [Function.update,he]
      simpa [currentWffBlockAssignment,hm] using congrArg (List.cons value) (ih values hd.2 (by simpa only [List.length_cons,Nat.succ.injEq] using hl))

def CurrentWffBlockCacheState (Key : Type) := List (List String × Key) ×
  (Key → Option (List String)) × (Nat × Finset String)

def currentWffBlockCacheInitial {Key : Type} (reserved : Finset String) : CurrentWffBlockCacheState Key :=
  ([],fun _ => none,(0,reserved))

def CurrentWffBlockCacheInvariant {Key : Type} (recipe : CurrentWffCacheRecipe Key)
    (state : CurrentWffBlockCacheState Key) : Prop :=
  (∀ outputs key, (outputs,key) ∈ state.1 → outputs.length = recipe.2.1 key ∧
    (∀ wire ∈ outputs, wire ∈ state.2.2.2) ∧ recipe.1 key ⊆ state.2.2.2) ∧
  (∀ key outputs, state.2.1 key = some outputs → (outputs,key) ∈ state.1)

def CurrentWffBlockCacheSatisfied {Key : Type} (recipe : CurrentWffCacheRecipe Key)
    (assignment : String → Bool) (state : CurrentWffBlockCacheState Key) : Prop :=
  ∀ outputs key, (outputs,key) ∈ state.1 → outputs.map assignment = recipe.2.2 assignment key

def currentWffBlockCacheStep {Key : Type} [DecidableEq Key] (recipe : CurrentWffCacheRecipe Key)
    (keys : Finset String) (key : Key) (state : CurrentWffBlockCacheState Key) :
    List String × CurrentWffBlockCacheState Key :=
  match state.2.1 key with
  | some outputs => (outputs,state)
  | none =>
    let fresh := currentWffNameBlock keys state.2.2 (recipe.2.1 key)
    (fresh.1,(state.1++[(fresh.1,key)],Function.update state.2.1 key (some fresh.1),fresh.2))

theorem current_wff_block_cache_initial {Key : Type} (recipe : CurrentWffCacheRecipe Key)
    (reserved : Finset String) (assignment : String → Bool) :
    CurrentWffBlockCacheInvariant recipe (currentWffBlockCacheInitial reserved) ∧
      CurrentWffBlockCacheSatisfied recipe assignment (currentWffBlockCacheInitial reserved) := by
  refine ⟨⟨?_,?_⟩,?_⟩
  · intro outputs key hm; simp [currentWffBlockCacheInitial] at hm
  · intro key outputs hh; simp [currentWffBlockCacheInitial] at hh
  · intro outputs key hm; simp [currentWffBlockCacheInitial] at hm

theorem current_wff_block_cache_step_invariant {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (keys : Finset String) (key : Key)
    (state : CurrentWffBlockCacheState Key) (hi : CurrentWffBlockCacheInvariant recipe state)
    (ready : recipe.1 key ⊆ state.2.2.2) :
    let result := currentWffBlockCacheStep recipe keys key state
    CurrentWffBlockCacheInvariant recipe result.2 ∧ (result.1,key) ∈ result.2.1 ∧
      result.1.length = recipe.2.1 key ∧ state.2.2.2 ⊆ result.2.2.2.2 := by
  cases hh : state.2.1 key with
  | some outputs =>
    have hm := hi.2 key outputs hh
    simpa only [currentWffBlockCacheStep,hh] using
      And.intro hi (And.intro hm (And.intro (hi.1 outputs key hm).1 (Finset.Subset.refl _)))
  | none =>
    have hf := current_wff_name_block_contract keys state.2.2 (recipe.2.1 key)
    simp only [currentWffBlockCacheStep,hh]
    refine ⟨⟨?_,?_⟩,List.mem_append_right _ (by simp),hf.1,hf.2.2.2.1⟩
    · intro outputs old hm
      rcases List.mem_append.mp hm with hm | hm
      · have h := hi.1 outputs old hm
        exact ⟨h.1,fun wire hw => hf.2.2.2.1 (h.2.1 wire hw),h.2.2.trans hf.2.2.2.1⟩
      · rcases Prod.mk.inj (List.mem_singleton.mp hm) with ⟨rfl,rfl⟩
        exact ⟨hf.1,hf.2.2.2.2.1,ready.trans hf.2.2.2.1⟩
    · intro old outputs he
      by_cases hk : old = key
      · subst old
        simp [Function.update] at he
        subst outputs
        exact List.mem_append_right _ (by simp)
      · have hc : state.2.1 old = some outputs := by simpa [Function.update,hk] using he
        exact List.mem_append_left _ (hi.2 old outputs hc)

theorem current_wff_block_cache_step_extension {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (locality : CurrentWffCacheRecipeLocal recipe)
    (keys : Finset String) (key : Key) (state : CurrentWffBlockCacheState Key)
    (hi : CurrentWffBlockCacheInvariant recipe state) (ready : recipe.1 key ⊆ state.2.2.2)
    (assignment : String → Bool) (hs : CurrentWffBlockCacheSatisfied recipe assignment state) :
    let result := currentWffBlockCacheStep recipe keys key state
    ∃ extended : String → Bool, CurrentWffBlockCacheSatisfied recipe extended result.2 ∧
      (∀ wire ∈ state.2.2.2, extended wire = assignment wire) ∧
      result.1.map extended = recipe.2.2 extended key := by
  cases hh : state.2.1 key with
  | some outputs =>
    simp only [currentWffBlockCacheStep,hh]
    exact ⟨assignment,hs,by intro _ _; rfl,hs outputs key (hi.2 key outputs hh)⟩
  | none =>
    let fresh := currentWffNameBlock keys state.2.2 (recipe.2.1 key)
    have hf := current_wff_name_block_contract keys state.2.2 (recipe.2.1 key)
    let extended := currentWffBlockAssignment assignment fresh.1 (recipe.2.2 assignment key)
    have frame : ∀ wire ∈ state.2.2.2, extended wire = assignment wire := by
      intro wire hw
      apply current_wff_block_assignment_frame
      intro hm
      exact (hf.2.2.1 wire hm).1 hw
    have keyframe : recipe.2.2 extended key = recipe.2.2 assignment key :=
      locality.2 key extended assignment (fun wire hw => frame wire (ready hw))
    have own : fresh.1.map extended = recipe.2.2 extended key := by
      rw [keyframe]
      exact current_wff_block_assignment_values assignment fresh.1 _ hf.2.1
        (hf.1.trans (locality.1 assignment key).symm)
    simp only [currentWffBlockCacheStep,hh]
    refine ⟨extended,?_,frame,own⟩
    intro outputs old hm
    rcases List.mem_append.mp hm with hm | hm
    · have hscope := hi.1 outputs old hm
      have hmap : outputs.map extended = outputs.map assignment :=
        List.map_congr_left (fun wire hw => frame wire (hscope.2.1 wire hw))
      rw [hmap,hs outputs old hm]
      exact (locality.2 old extended assignment (fun wire hw => frame wire (hscope.2.2 hw))).symm
    · rcases Prod.mk.inj (List.mem_singleton.mp hm) with ⟨rfl,rfl⟩
      exact own

def currentWffBlockCacheRun {Key : Type} [DecidableEq Key] (recipe : CurrentWffCacheRecipe Key) :
    CurrentWffBlockCacheState Key → List (Finset String × Key) →
      List (List String) × CurrentWffBlockCacheState Key
  | state,[] => ([],state)
  | state,(keys,key)::requests =>
    let one := currentWffBlockCacheStep recipe keys key state
    let rest := currentWffBlockCacheRun recipe one.2 requests
    (one.1::rest.1,rest.2)

def CurrentWffBlockCacheReady {Key : Type} [DecidableEq Key] (recipe : CurrentWffCacheRecipe Key) :
    CurrentWffBlockCacheState Key → List (Finset String × Key) → Prop
  | _,[] => True
  | state,(keys,key)::requests => recipe.1 key ⊆ state.2.2.2 ∧
      CurrentWffBlockCacheReady recipe (currentWffBlockCacheStep recipe keys key state).2 requests

theorem current_wff_block_cache_run_extension {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (locality : CurrentWffCacheRecipeLocal recipe)
    (state : CurrentWffBlockCacheState Key) (requests : List (Finset String × Key))
    (hi : CurrentWffBlockCacheInvariant recipe state) (ready : CurrentWffBlockCacheReady recipe state requests)
    (assignment : String → Bool) (hs : CurrentWffBlockCacheSatisfied recipe assignment state) :
    let result := currentWffBlockCacheRun recipe state requests
    CurrentWffBlockCacheInvariant recipe result.2 ∧ state.2.2.2 ⊆ result.2.2.2.2 ∧
      ∃ extended : String → Bool, CurrentWffBlockCacheSatisfied recipe extended result.2 ∧
        ∀ wire ∈ state.2.2.2, extended wire = assignment wire := by
  induction requests generalizing state assignment with
  | nil => exact ⟨hi,Finset.Subset.refl _,assignment,hs,by intro _ _; rfl⟩
  | cons request requests ih =>
    obtain ⟨keys,key⟩ := request
    obtain ⟨hin,_,_,hsub⟩ := current_wff_block_cache_step_invariant recipe keys key state hi ready.1
    obtain ⟨mid,hmid,hframe,_⟩ := current_wff_block_cache_step_extension recipe locality keys key state hi ready.1 assignment hs
    obtain ⟨hfinal,hsub',last,hlast,hframe'⟩ := ih _ hin ready.2 mid hmid
    exact ⟨hfinal,hsub.trans hsub',last,hlast,by intro wire hw; exact (hframe' wire (hsub hw)).trans (hframe wire hw)⟩

theorem current_wff_block_cache_run_log_preserved {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (state : CurrentWffBlockCacheState Key)
    (requests : List (Finset String × Key)) :
    ∀ outputs key, (outputs,key) ∈ state.1 →
      (outputs,key) ∈ (currentWffBlockCacheRun recipe state requests).2.1 := by
  induction requests generalizing state with
  | nil => exact fun _ _ hm => hm
  | cons request requests ih =>
    intro outputs key hm
    apply ih
    cases hh : state.2.1 request.2 with
    | some old => simpa only [currentWffBlockCacheStep,hh] using hm
    | none =>
      simp only [currentWffBlockCacheStep,hh]
      exact List.mem_append_left _ hm

theorem current_wff_block_cache_outputs_logged {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (state : CurrentWffBlockCacheState Key)
    (requests : List (Finset String × Key))
    (hi : CurrentWffBlockCacheInvariant recipe state) (ready : CurrentWffBlockCacheReady recipe state requests) :
    let result := currentWffBlockCacheRun recipe state requests
    List.Forall₂ (fun outputs request => (outputs,request.2) ∈ result.2.1) result.1 requests := by
  induction requests generalizing state with
  | nil => exact .nil
  | cons request requests ih =>
    obtain ⟨keys,key⟩ := request
    obtain ⟨hin,hm,_,_⟩ := current_wff_block_cache_step_invariant recipe keys key state hi ready.1
    exact .cons (current_wff_block_cache_run_log_preserved recipe _ requests _ _ hm) (ih _ hin ready.2)

theorem current_wff_block_cache_empty_joint_witness {Key : Type} [DecidableEq Key]
    (recipe : CurrentWffCacheRecipe Key) (locality : CurrentWffCacheRecipeLocal recipe)
    (reserved : Finset String) (requests : List (Finset String × Key))
    (ready : CurrentWffBlockCacheReady recipe (currentWffBlockCacheInitial reserved) requests)
    (assignment : String → Bool) :
    let result := currentWffBlockCacheRun recipe (currentWffBlockCacheInitial reserved) requests
    ∃ extended : String → Bool,
      (∀ wire ∈ reserved, extended wire = assignment wire) ∧
      CurrentWffBlockCacheSatisfied recipe extended result.2 ∧
      List.Forall₂ (fun outputs request => outputs.map extended = recipe.2.2 extended request.2)
        result.1 requests ∧
      ∀ key outputs, result.2.2.1 key = some outputs → outputs.map extended = recipe.2.2 extended key := by
  have hi := (current_wff_block_cache_initial recipe reserved assignment).1
  obtain ⟨hin,_,extended,hs,frame⟩ := current_wff_block_cache_run_extension recipe locality _ requests hi ready assignment
    (current_wff_block_cache_initial recipe reserved assignment).2
  refine ⟨extended,frame,hs,?_,?_⟩
  · exact (current_wff_block_cache_outputs_logged recipe _ requests hi ready).imp
      (fun outputs request hm => hs outputs request.2 hm)
  · intro key outputs hh
    exact hs outputs key (hin.2 key outputs hh)

-- Concrete instantiation for arbitrary interleaving of source scalar gates and
-- all four logical marker keys. Arbitrary formula payload remains part of key.
def currentWffScalarLogicalRecipe (Payload : Type) :
    CurrentWffCacheRecipe (Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)) :=
  ((fun key => match key with
    | .inl scalar => currentWffScalarInputs scalar
    | .inr logical => currentWffLogicalKeyInputs logical),
   (fun _ => 1),
   (fun assignment key => [match key with
    | .inl scalar => currentWffScalarValue assignment scalar
    | .inr logical => currentWffLogicalKeyValue assignment logical]))

theorem current_wff_scalar_logical_recipe_local (Payload : Type) :
    CurrentWffCacheRecipeLocal (currentWffScalarLogicalRecipe Payload) := by
  constructor
  · intro assignment key; rfl
  · intro key assignment extended frame
    apply congrArg (fun b : Bool => [b])
    cases key with
    | inr logical => exact current_wff_logical_key_value_local logical assignment extended frame
    | inl scalar =>
      cases scalar with
      | constant b => rfl
      | negative wire =>
        change (!assignment wire) = !extended wire
        rw [frame wire (by simp [currentWffScalarLogicalRecipe,currentWffScalarInputs])]
      | binary code a b =>
        change currentWffOpcodeValue code (assignment a) (assignment b) =
          currentWffOpcodeValue code (extended a) (extended b)
        rw [frame a (by simp [currentWffScalarLogicalRecipe,currentWffScalarInputs]),
          frame b (by simp [currentWffScalarLogicalRecipe,currentWffScalarInputs])]

theorem current_wff_scalar_logical_empty_joint_witness (Payload : Type) [DecidableEq Payload]
    (reserved : Finset String)
    (requests : List (Finset String × Sum CurrentWffScalarKey (CurrentWffLogicalKey Payload)))
    (ready : CurrentWffBlockCacheReady (currentWffScalarLogicalRecipe Payload)
      (currentWffBlockCacheInitial reserved) requests) (assignment : String → Bool) :
    let recipe := currentWffScalarLogicalRecipe Payload
    let result := currentWffBlockCacheRun recipe (currentWffBlockCacheInitial reserved) requests
    ∃ extended : String → Bool,
      (∀ wire ∈ reserved, extended wire = assignment wire) ∧
      CurrentWffBlockCacheSatisfied recipe extended result.2 ∧
      List.Forall₂ (fun outputs request => outputs.map extended = recipe.2.2 extended request.2)
        result.1 requests ∧
      ∀ key outputs, result.2.2.1 key = some outputs → outputs.map extended = recipe.2.2 extended key :=
  current_wff_block_cache_empty_joint_witness _ (current_wff_scalar_logical_recipe_local Payload)
    reserved requests ready assignment

end CryptoQUBO
