module
public import CryptoQUBO.CurrentPesOrderedReconstruction
public import Mathlib.Data.Int.Bitwise
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

structure PesTaggedMetadata where
  tag : Int
  functionInputs : List String
  functionCode : Int
  literals : List (Bool × String)
  counts : Finset Nat

def pesFunctionSourceIndex (args : List Bool) : Nat :=
  (List.ofFn (fun i : Fin args.length =>
    natBit (args[args.length-1-i.val]'(by omega)) <<< i.val)).sum

def pesFunctionSourceValue (code : Int) (args : List Bool) : Bool :=
  decide ((Int.land code ((1 : Int) <<< pesFunctionSourceIndex args)) ≠ 0)

def pesAvailableFunctionInputs : List String → (String → Option Bool) → Option (List Bool)
  | [],_ => some []
  | name::rest,sol => do
    let b ← sol name
    let args ← pesAvailableFunctionInputs rest sol
    pure (b::args)

theorem current_pes_function_inputs_literal (names : List String)
    (sol : String → Option Bool) (original : String → Bool)
    (h : ∀ name ∈ names, sol name=some (original name)) :
    pesAvailableFunctionInputs names sol=some (names.map original) := by
  induction names with
  | nil => rfl
  | cons name rest ih =>
    simp only [pesAvailableFunctionInputs,h name (by simp)]
    rw [ih (fun v hv => h v (by simp [hv]))]
    rfl

theorem current_pes_function_inputs_domain (names : List String) (sol : String → Option Bool) :
    (pesAvailableFunctionInputs names sol).isSome=true ↔ ∀ name ∈ names, (sol name).isSome=true := by
  induction names with
  | nil => simp [pesAvailableFunctionInputs]
  | cons name rest ih =>
    cases hv : sol name <;> cases hr : pesAvailableFunctionInputs rest sol <;>
      simp_all [pesAvailableFunctionInputs]

def pesTaggedRecognized (value : PesTaggedMetadata) : Prop := value.tag=0 ∨ value.tag=1

instance (value : PesTaggedMetadata) : Decidable (pesTaggedRecognized value) :=
  inferInstanceAs (Decidable (value.tag=0 ∨ value.tag=1))

def pesTaggedDependencies (value : PesTaggedMetadata) : List String :=
  if value.tag=0 then value.functionInputs else if value.tag=1 then value.literals.map Prod.snd else []

noncomputable def pesTaggedValue (value : PesTaggedMetadata) (original : String → Bool) : Option Bool :=
  if value.tag=0 then some (pesFunctionSourceValue value.functionCode (value.functionInputs.map original))
  else if value.tag=1 then some (pesCallerCountReconstruct ⟨value.literals,1,value.counts⟩ original)
  else none

noncomputable def pesTaggedAvailableValue (value : PesTaggedMetadata)
    (sol : String → Option Bool) : Option (Option Bool) :=
  if value.tag=0 then (pesAvailableFunctionInputs value.functionInputs sol).map
    (fun args => some (pesFunctionSourceValue value.functionCode args))
  else if value.tag=1 then (pesAvailableCountValue ⟨value.literals,1,value.counts⟩ sol).map some
  else some none

theorem current_pes_tagged_value_recognized (value : PesTaggedMetadata) (original : String → Bool) :
    (pesTaggedValue value original).isSome=true ↔ pesTaggedRecognized value := by
  unfold pesTaggedValue pesTaggedRecognized
  split_ifs <;> simp_all

theorem current_pes_tagged_available_literal (value : PesTaggedMetadata)
    (sol : String → Option Bool) (original : String → Bool)
    (h : ∀ name ∈ pesTaggedDependencies value, sol name=some (original name)) :
    pesTaggedAvailableValue value sol=some (pesTaggedValue value original) := by
  by_cases hf : value.tag=0
  · have hn : ∀ name ∈ value.functionInputs, sol name=some (original name) := by
      simpa [pesTaggedDependencies,hf] using h
    simp [pesTaggedAvailableValue,pesTaggedValue,hf,current_pes_function_inputs_literal _ sol original hn]
  · by_cases hc : value.tag=1
    · have hn : ∀ literal ∈ value.literals, sol literal.2=some (original literal.2) := by
        intro literal hl
        exact h literal.2 (by simp only [pesTaggedDependencies,if_neg hf,if_pos hc];exact List.mem_map.mpr ⟨literal,hl,rfl⟩)
      simp [pesTaggedAvailableValue,pesTaggedValue,hf,hc,current_pes_available_count_reconstruct ⟨value.literals,1,value.counts⟩ sol original hn]
    · simp [pesTaggedAvailableValue,pesTaggedValue,hf,hc]

noncomputable def pesTaggedStep (metadata : String → Option PesTaggedMetadata)
    (sol : String → Option Bool) (key : String) : Option (String → Option Bool) :=
  match metadata key with
  | none => none
  | some value => (pesTaggedAvailableValue value sol).map
      (fun output => match output with | none => sol | some b => Function.update sol key (some b))

theorem current_pes_tagged_step_missing (metadata : String → Option PesTaggedMetadata)
    (sol : String → Option Bool) (key : String) (h : metadata key=none) :
    pesTaggedStep metadata sol key=none := by simp [pesTaggedStep,h]

theorem current_pes_tagged_step_ignored (metadata : String → Option PesTaggedMetadata)
    (sol : String → Option Bool) (key : String) (value : PesTaggedMetadata)
    (h : metadata key=some value) (hf : value.tag≠0) (hc : value.tag≠1) :
    pesTaggedStep metadata sol key=some sol := by
  simp [pesTaggedStep,h,pesTaggedAvailableValue,hf,hc]

noncomputable def pesTaggedReferenceStep (metadata : String → Option PesTaggedMetadata)
    (sol : String → Option Bool) (key : String) : String → Option Bool :=
  match metadata key with
  | none => sol
  | some value => match pesTaggedValue value (fun name => (sol name).getD false) with
    | none => sol
    | some b => Function.update sol key (some b)

def PesSolutionAvailable (names : List String) (sol : String → Option Bool) : Prop :=
  ∀ name ∈ names, (sol name).isSome=true

theorem current_pes_partial_completion_available (names : List String) (sol : String → Option Bool)
    (h : PesSolutionAvailable names sol) (name : String) (hn : name ∈ names) :
    sol name=some ((sol name).getD false) := by
  have hp:=h name hn
  cases he : sol name <;> simp_all

theorem current_pes_tagged_step_reference (metadata : String → Option PesTaggedMetadata)
    (sol : String → Option Bool) (key : String) (value : PesTaggedMetadata)
    (hm : metadata key=some value) (h : PesSolutionAvailable (pesTaggedDependencies value) sol) :
    pesTaggedStep metadata sol key=some (pesTaggedReferenceStep metadata sol key) := by
  have hv := current_pes_tagged_available_literal value sol (fun name => (sol name).getD false)
    (fun name hn => current_pes_partial_completion_available _ sol h name hn)
  simp only [pesTaggedStep,hm,hv,Option.map_some]
  cases ho : pesTaggedValue value (fun name => (sol name).getD false) <;>
    simp [pesTaggedReferenceStep,hm,ho]

theorem current_pes_tagged_reference_frame (metadata : String → Option PesTaggedMetadata)
    (sol : String → Option Bool) (key other : String) (h : other≠key) :
    pesTaggedReferenceStep metadata sol key other=sol other := by
  unfold pesTaggedReferenceStep
  cases hm : metadata key with
  | none => rfl
  | some value =>
    cases hv : pesTaggedValue value (fun name => (sol name).getD false) <;> simp [hv,h]

theorem current_pes_tagged_reference_domain (metadata : String → Option PesTaggedMetadata)
    (sol : String → Option Bool) (key : String) (value : PesTaggedMetadata)
    (hm : metadata key=some value) (available : List String) (h : PesSolutionAvailable available sol) :
    PesSolutionAvailable (if pesTaggedRecognized value then key::available else available)
      (pesTaggedReferenceStep metadata sol key) := by
  cases hv : pesTaggedValue value (fun name => (sol name).getD false) with
  | none =>
    have hr : ¬pesTaggedRecognized value := by
      rw [← current_pes_tagged_value_recognized value (fun name => (sol name).getD false)]
      simp [hv]
    simpa [hr,pesTaggedReferenceStep,hm,hv] using h
  | some b =>
    have hr : pesTaggedRecognized value :=
      (current_pes_tagged_value_recognized value (fun name => (sol name).getD false)).mp (by simp [hv])
    unfold PesSolutionAvailable
    rw [if_pos hr]
    intro name hn
    by_cases he : name=key
    · subst name; simp [pesTaggedReferenceStep,hm,hv]
    · have ha : name ∈ available := (List.mem_cons.mp hn).resolve_left he
      simp [pesTaggedReferenceStep,hm,hv,he,h name ha]

noncomputable def pesTaggedRun (metadata : String → Option PesTaggedMetadata) :
    List String → (String → Option Bool) → Option (String → Option Bool)
  | [],sol => some sol
  | key::rest,sol => (pesTaggedStep metadata sol key).bind (pesTaggedRun metadata rest)

def PesTaggedOrder (metadata : String → Option PesTaggedMetadata) : List String → List String → Prop
  | [],_ => True
  | key::rest,available => ∃ value, metadata key=some value ∧
      (∀ name ∈ pesTaggedDependencies value, name ∈ available) ∧
      PesTaggedOrder metadata rest (if pesTaggedRecognized value then key::available else available)

noncomputable def pesTaggedReferenceRun (metadata : String → Option PesTaggedMetadata)
    (keys : List String) (sol : String → Option Bool) : String → Option Bool :=
  keys.foldl (pesTaggedReferenceStep metadata) sol

theorem current_pes_tagged_ordered_run_exact (metadata : String → Option PesTaggedMetadata)
    (keys available : List String) (sol : String → Option Bool)
    (ho : PesTaggedOrder metadata keys available) (hs : PesSolutionAvailable available sol) :
    pesTaggedRun metadata keys sol=some (pesTaggedReferenceRun metadata keys sol) := by
  induction keys generalizing sol available with
  | nil => rfl
  | cons key rest ih =>
    obtain ⟨value,hm,hdeps,hrest⟩ := ho
    have hd : PesSolutionAvailable (pesTaggedDependencies value) sol := fun name hn => hs name (hdeps name hn)
    simp only [pesTaggedRun,current_pes_tagged_step_reference metadata sol key value hm hd,Option.bind_some]
    rw [ih _ _ hrest (current_pes_tagged_reference_domain metadata sol key value hm available hs)]
    rfl

theorem current_pes_tagged_reference_run_frame (metadata : String → Option PesTaggedMetadata)
    (keys : List String) (sol : String → Option Bool) (other : String) (h : other ∉ keys) :
    pesTaggedReferenceRun metadata keys sol other=sol other := by
  induction keys generalizing sol with
  | nil => rfl
  | cons key rest ih =>
    have hn : other≠key := by intro he; exact h (by simp [he])
    have hr : other ∉ rest := fun hp => h (by simp [hp])
    unfold pesTaggedReferenceRun
    rw [List.foldl_cons]
    change pesTaggedReferenceRun metadata rest (pesTaggedReferenceStep metadata sol key) other=_
    rw [ih _ hr,current_pes_tagged_reference_frame metadata sol key other hn]

theorem current_pes_tagged_run_append (metadata : String → Option PesTaggedMetadata)
    (first rest : List String) (sol : String → Option Bool) :
    pesTaggedRun metadata (first++rest) sol =
      (pesTaggedRun metadata first sol).bind (pesTaggedRun metadata rest) := by
  induction first generalizing sol with
  | nil => rfl
  | cons key first ih => simp only [List.cons_append,pesTaggedRun,ih,Option.bind_assoc]

theorem current_pes_fresh_available_run_inputs {α : Type} {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i ∈ used)
    (metadata : String → Option (Sum α PesCallerCountMetadata)) (sol : String → Option Bool)
    (hs : ∀ i, sol (wires i)=some (original (wires i))) :
    pesAvailableCountRun
      (pesFreshMetadata (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
        (pesFreshAuxLabels used candidates) metadata)
      (List.ofFn (pesFreshAuxLabels used candidates)) sol =
    some (pesFreshOrderedSolution used candidates flags wires original sol) := by
  apply current_pes_available_run_exact _ _ (List.ofFn wires) _ original sol
  · intro name hn
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hn;exact hs i
  · intro key hk hn
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hk
    obtain ⟨i,he⟩ := List.mem_ofFn.mp hn
    exact current_pes_fresh_aux_disjoint used candidates j (he ▸ hw i)
  · intro key hk
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hk
    refine ⟨⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩,
      current_pes_fresh_metadata_allocated_lookup _ _ used candidates metadata j,rfl,?_,?_⟩
    · intro p hp
      obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hp
      exact List.mem_ofFn.mpr ⟨i,rfl⟩
    · exact (current_pes_fresh_reconstruction_aux used candidates flags wires original j).symm

theorem current_pes_function_source_index_literal (args : List Bool) :
    pesFunctionSourceIndex args =
      ((List.range args.length).map (fun i => natBit (args[args.length-1-i]?.getD false) <<< i)).sum := by
  rw [current_pes_packet_range_ofFn]
  unfold pesFunctionSourceIndex
  congr 2
  funext i
  have hi : args.length-1-i.val<args.length := by have h:=i.isLt;omega
  simp [List.getElem?_eq_getElem hi]

theorem current_pes_function_source_empty (code : Int) :
    pesFunctionSourceIndex []=0 ∧ pesFunctionSourceValue code []=decide (Int.land code 1≠0) := by
  simp [pesFunctionSourceIndex,pesFunctionSourceValue]

theorem current_pes_tagged_reference_domain_mono (metadata : String → Option PesTaggedMetadata)
    (sol : String → Option Bool) (key : String) (available : List String)
    (h : PesSolutionAvailable available sol) :
    PesSolutionAvailable available (pesTaggedReferenceStep metadata sol key) := by
  cases hm : metadata key with
  | none => simpa [pesTaggedReferenceStep,hm] using h
  | some value =>
    have hd := current_pes_tagged_reference_domain metadata sol key value hm available h
    intro name hn
    apply hd name
    split_ifs <;> simp [hn]

theorem current_pes_tagged_reference_run_domain (metadata : String → Option PesTaggedMetadata)
    (keys available : List String) (sol : String → Option Bool) (h : PesSolutionAvailable available sol) :
    PesSolutionAvailable available (pesTaggedReferenceRun metadata keys sol) := by
  induction keys generalizing sol with
  | nil => exact h
  | cons key rest ih =>
    unfold pesTaggedReferenceRun
    rw [List.foldl_cons]
    exact ih _ (current_pes_tagged_reference_domain_mono metadata sol key available h)

theorem current_pes_tagged_step_metadata_congr (metadata other : String → Option PesTaggedMetadata)
    (sol : String → Option Bool) (key : String) (h : metadata key=other key) :
    pesTaggedStep metadata sol key=pesTaggedStep other sol key := by simp only [pesTaggedStep,h]

theorem current_pes_tagged_run_metadata_congr (metadata other : String → Option PesTaggedMetadata)
    (keys : List String) (sol : String → Option Bool) (h : ∀ key ∈ keys, metadata key=other key) :
    pesTaggedRun metadata keys sol=pesTaggedRun other keys sol := by
  induction keys generalizing sol with
  | nil => rfl
  | cons key rest ih =>
    simp only [pesTaggedRun,current_pes_tagged_step_metadata_congr metadata other sol key (h key (by simp))]
    congr 1
    funext next
    exact ih next (fun v hv => h v (by simp [hv]))

end CryptoQUBO
