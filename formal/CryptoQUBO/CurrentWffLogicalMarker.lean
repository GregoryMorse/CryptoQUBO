module
public import CryptoQUBO.CurrentWffParityDictionary
public import CryptoQUBO.CurrentWffScalarCache
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- h preserves first insertion order; increments never erase/reinsert a key.
def currentWffMarkerCountStep (state : List String × (String → Nat)) (wire : String) :
    List String × (String → Nat) :=
  (if wire ∈ state.1 then state.1 else state.1++[wire],
    Function.update state.2 wire (state.2 wire+1))

def currentWffMarkerDictionary (inputs : List String) : List String × (String → Nat) :=
  inputs.foldl currentWffMarkerCountStep ([],fun _ => 0)

theorem current_wff_marker_count_keys (inputs keys : List String) (count : String → Nat) :
    (inputs.foldl currentWffMarkerCountStep (keys,count)).1.toFinset = keys.toFinset ∪ inputs.toFinset := by
  induction inputs generalizing keys count with
  | nil => simp
  | cons wire inputs ih =>
    simp only [List.foldl_cons]
    rw [ih]
    by_cases hm : wire ∈ keys
    · have hs : wire ∈ keys.toFinset ∪ inputs.toFinset := Finset.mem_union_left _ (by simpa using hm)
      simp [currentWffMarkerCountStep,hm,Finset.insert_eq_of_mem hs]
    · simp [currentWffMarkerCountStep,hm,List.toFinset_append]

theorem current_wff_marker_count_nodup (inputs keys : List String) (count : String → Nat)
    (hk : keys.Nodup) : (inputs.foldl currentWffMarkerCountStep (keys,count)).1.Nodup := by
  induction inputs generalizing keys count with
  | nil => exact hk
  | cons wire inputs ih =>
    apply ih
    by_cases hm : wire ∈ keys
    · simpa [currentWffMarkerCountStep,hm] using hk
    · simp [hm,List.nodup_append,hk]
      intro x hx he
      exact hm (he ▸ hx)

theorem current_wff_marker_count_values (inputs keys : List String) (count : String → Nat)
    (wire : String) :
    (inputs.foldl currentWffMarkerCountStep (keys,count)).2 wire = count wire + inputs.count wire := by
  induction inputs generalizing keys count with
  | nil => simp
  | cons head inputs ih =>
    simp only [List.foldl_cons,ih,currentWffMarkerCountStep]
    by_cases he : wire = head
    · subst wire; simp [Function.update,Nat.add_comm,Nat.add_left_comm]
    · simp [Function.update,he,Ne.symm he]

def currentWffMarkerOrderedInputs (inputs : List String) (parity : Bool) : List String :=
  let dictionary := currentWffMarkerDictionary inputs
  if parity then dictionary.1.filter (fun wire => dictionary.2 wire % 2 == 1) else dictionary.1

theorem current_wff_marker_dictionary_complete (inputs : List String) :
    (currentWffMarkerDictionary inputs).1.Nodup ∧
      (currentWffMarkerDictionary inputs).1.toFinset = inputs.toFinset ∧
      ∀ wire, (currentWffMarkerDictionary inputs).2 wire = inputs.count wire := by
  refine ⟨current_wff_marker_count_nodup inputs [] _ (by simp),?_,?_⟩
  · simpa [currentWffMarkerDictionary] using current_wff_marker_count_keys inputs [] (fun _ => 0)
  · intro wire
    simpa [currentWffMarkerDictionary] using current_wff_marker_count_values inputs [] (fun _ => 0) wire

theorem current_wff_xor_support_count (inputs : List String) (wire : String)
    (initial : Finset String) :
    wire ∈ inputs.foldl currentXorToggle initial ↔
      (inputs.count wire + if wire ∈ initial then 1 else 0) % 2 = 1 := by
  induction inputs generalizing initial with
  | nil => by_cases hm : wire ∈ initial <;> simp [hm]
  | cons head inputs ih =>
    simp only [List.foldl_cons,ih]
    by_cases he : wire = head
    · subst head
      by_cases hm : wire ∈ initial <;>
        simp [currentXorToggle,hm,Nat.add_mod]; omega
    · by_cases hm : head ∈ initial <;>
        simp [currentXorToggle,hm,he,Ne.symm he]

theorem current_wff_marker_ordered_inputs (inputs : List String) :
    (currentWffMarkerOrderedInputs inputs false).Nodup ∧
      (currentWffMarkerOrderedInputs inputs false).toFinset = inputs.toFinset ∧
      (currentWffMarkerOrderedInputs inputs true).Nodup ∧
      (currentWffMarkerOrderedInputs inputs true).toFinset = currentXorOddSupport inputs := by
  have hd := current_wff_marker_dictionary_complete inputs
  refine ⟨hd.1,hd.2.1,hd.1.filter _,?_⟩
  ext wire
  simp only [currentWffMarkerOrderedInputs,↓reduceIte,List.mem_toFinset,List.mem_filter,
    beq_iff_eq,hd.2.2,currentXorOddSupport,current_wff_xor_support_count]
  have hm : wire ∈ (currentWffMarkerDictionary inputs).1 ↔ wire ∈ inputs := by
    simpa using Finset.ext_iff.mp hd.2.1 wire
  rw [hm]
  simp only [Finset.notMem_empty,↓reduceIte,Nat.add_zero]
  constructor
  · exact And.right
  · intro h
    refine ⟨?_,h⟩
    by_contra hn
    simp [List.count_eq_zero.mpr hn] at h

inductive CurrentWffLogicalKind where
  | conjunction : CurrentWffLogicalKind
  | disjunction : CurrentWffLogicalKind
  | parity : CurrentWffLogicalKind
  | negatedParity : CurrentWffLogicalKind
  deriving DecidableEq

-- Formula payload participates in the real lookup even for logical markers.
-- Payload is arbitrary: no finite bound or payload truth/correctness oracle.
inductive CurrentWffLogicalKey (Payload : Type) where
  | conjunction : Payload → List String → CurrentWffLogicalKey Payload
  | disjunction : Payload → List String → CurrentWffLogicalKey Payload
  | parity : Payload → Finset String → CurrentWffLogicalKey Payload
  | negatedParity : Payload → Finset String → CurrentWffLogicalKey Payload
  deriving DecidableEq

def currentWffLogicalMetadataValue (kind : CurrentWffLogicalKind)
    (inputs : List String) (assignment : String → Bool) : Bool :=
  match kind with
  | .conjunction => inputs.all assignment
  | .disjunction => inputs.any assignment
  | .parity => currentXorListParity inputs assignment
  | .negatedParity => !(currentXorListParity inputs assignment)

def currentWffLogicalLookup {Payload : Type} (kind : CurrentWffLogicalKind)
    (payload : Payload) (inputs : List String) : CurrentWffLogicalKey Payload :=
  match kind with
  | .conjunction => .conjunction payload (currentWffMarkerOrderedInputs inputs false)
  | .disjunction => .disjunction payload (currentWffMarkerOrderedInputs inputs false)
  | .parity => .parity payload (currentWffMarkerOrderedInputs inputs true).toFinset
  | .negatedParity => .negatedParity payload (currentWffMarkerOrderedInputs inputs true).toFinset

def currentWffLogicalKeyValue {Payload : Type} (assignment : String → Bool) :
    CurrentWffLogicalKey Payload → Bool
  | .conjunction _ inputs => inputs.all assignment
  | .disjunction _ inputs => inputs.any assignment
  | .parity _ inputs => currentXorSetParity inputs assignment
  | .negatedParity _ inputs => !(currentXorSetParity inputs assignment)

theorem current_wff_marker_ordered_all_any (inputs : List String) (assignment : String → Bool) :
    (currentWffMarkerOrderedInputs inputs false).all assignment = inputs.all assignment ∧
      (currentWffMarkerOrderedInputs inputs false).any assignment = inputs.any assignment := by
  have hm : ∀ wire, wire ∈ currentWffMarkerOrderedInputs inputs false ↔ wire ∈ inputs := by
    intro wire
    simpa using Finset.ext_iff.mp (current_wff_marker_ordered_inputs inputs).2.1 wire
  constructor
  · apply Bool.eq_iff_iff.mpr
    simp only [List.all_eq_true]
    exact ⟨fun h w hw => h w ((hm w).mpr hw),fun h w hw => h w ((hm w).mp hw)⟩
  · apply Bool.eq_iff_iff.mpr
    simp only [List.any_eq_true]
    exact ⟨fun ⟨w,hw,hv⟩ => ⟨w,(hm w).mp hw,hv⟩,fun ⟨w,hw,hv⟩ => ⟨w,(hm w).mpr hw,hv⟩⟩

theorem current_wff_logical_lookup_value {Payload : Type} (kind : CurrentWffLogicalKind)
    (payload : Payload) (inputs : List String) (assignment : String → Bool) :
    currentWffLogicalKeyValue assignment (currentWffLogicalLookup kind payload inputs) =
      currentWffLogicalMetadataValue kind inputs assignment := by
  have ho := current_wff_marker_ordered_inputs inputs
  cases kind with
  | conjunction => exact (current_wff_marker_ordered_all_any inputs assignment).1
  | disjunction => exact (current_wff_marker_ordered_all_any inputs assignment).2
  | parity =>
    change currentXorSetParity _ assignment = currentXorListParity inputs assignment
    rw [ho.2.2.2,current_xor_odd_support_parity]
  | negatedParity =>
    change (!currentXorSetParity _ assignment) = !currentXorListParity inputs assignment
    rw [ho.2.2.2,current_xor_odd_support_parity]

theorem current_wff_logical_cache_key_sound {Payload : Type}
    (kind oldKind : CurrentWffLogicalKind) (payload oldPayload : Payload)
    (inputs oldInputs : List String)
    (he : currentWffLogicalLookup kind payload inputs = currentWffLogicalLookup oldKind oldPayload oldInputs)
    (assignment : String → Bool) :
    currentWffLogicalMetadataValue kind inputs assignment =
      currentWffLogicalMetadataValue oldKind oldInputs assignment := by
  rw [← current_wff_logical_lookup_value kind payload inputs assignment,
    ← current_wff_logical_lookup_value oldKind oldPayload oldInputs assignment,he]

-- AND/OR are actual emitted clauses. Parity branches here are the deferred
-- metadata relation, explicitly not a claim that parity clauses were emitted.
def currentWffLogicalEmittedRelation (kind : CurrentWffLogicalKind)
    (inputs : List String) (assignment : String → Bool) (out : Bool) : Bool :=
  match kind with
  | .conjunction => (inputs.all (fun wire => assignment wire || !out)) &&
      ((inputs.any (fun wire => !assignment wire)) || out)
  | .disjunction => (inputs.all (fun wire => !assignment wire || out)) &&
      ((inputs.any assignment) || !out)
  | .parity => out == currentXorListParity inputs assignment
  | .negatedParity => out == !currentXorListParity inputs assignment

theorem current_wff_logical_emitted_relation (kind : CurrentWffLogicalKind)
    (inputs : List String) (assignment : String → Bool) (out : Bool) :
    currentWffLogicalEmittedRelation kind inputs assignment out = true ↔
      out = currentWffLogicalMetadataValue kind inputs assignment := by
  have hn : inputs.any (fun wire => !assignment wire) = !(inputs.all assignment) := by
    induction inputs with
    | nil => rfl
    | cons wire inputs ih => simp [ih,Bool.not_and]
  have hn' : inputs.all (fun wire => !assignment wire) = !(inputs.any assignment) := by
    clear hn
    induction inputs with
    | nil => rfl
    | cons wire inputs ih => simp [ih,Bool.not_or]
  cases kind <;> cases out <;>
    simp [currentWffLogicalEmittedRelation,currentWffLogicalMetadataValue,hn,hn']

def currentWffLogicalStoredInputs (kind : CurrentWffLogicalKind) (inputs : List String) : List String :=
  currentWffMarkerOrderedInputs inputs (match kind with
    | .parity | .negatedParity => true
    | _ => false)

theorem current_wff_logical_stored_value {Payload : Type} (kind : CurrentWffLogicalKind)
    (payload : Payload) (inputs : List String) (assignment : String → Bool) :
    currentWffLogicalKeyValue assignment (currentWffLogicalLookup kind payload inputs) =
      currentWffLogicalMetadataValue kind (currentWffLogicalStoredInputs kind inputs) assignment := by
  have hn := (current_wff_marker_ordered_inputs inputs).2.2.1
  cases kind with
  | conjunction => rfl
  | disjunction => rfl
  | parity => exact current_xor_nodup_enumeration_parity _ hn assignment
  | negatedParity => exact congrArg Bool.not (current_xor_nodup_enumeration_parity _ hn assignment)

def currentWffLogicalKeyInputs {Payload : Type} : CurrentWffLogicalKey Payload → Finset String
  | .conjunction _ inputs => inputs.toFinset
  | .disjunction _ inputs => inputs.toFinset
  | .parity _ inputs => inputs
  | .negatedParity _ inputs => inputs

theorem current_wff_logical_key_value_local {Payload : Type}
    (key : CurrentWffLogicalKey Payload) (assignment extended : String → Bool)
    (frame : ∀ wire ∈ currentWffLogicalKeyInputs key, assignment wire = extended wire) :
    currentWffLogicalKeyValue assignment key = currentWffLogicalKeyValue extended key := by
  have := currentXorCommutative
  have := currentXorAssociative
  cases key with
  | conjunction payload inputs =>
    change inputs.all assignment = inputs.all extended
    apply Bool.eq_iff_iff.mpr
    simp only [List.all_eq_true]
    constructor <;> intro h wire hw
    · rw [← frame wire (by simpa [currentWffLogicalKeyInputs] using hw)]
      exact h wire hw
    · rw [frame wire (by simpa [currentWffLogicalKeyInputs] using hw)]
      exact h wire hw
  | disjunction payload inputs =>
    change inputs.any assignment = inputs.any extended
    apply Bool.eq_iff_iff.mpr
    simp only [List.any_eq_true]
    constructor <;> intro ⟨wire,hw,hv⟩ <;> refine ⟨wire,hw,?_⟩
    · rw [← frame wire (by simpa [currentWffLogicalKeyInputs] using hw)]; exact hv
    · rw [frame wire (by simpa [currentWffLogicalKeyInputs] using hw)]; exact hv
  | parity payload inputs => exact Finset.fold_congr frame
  | negatedParity payload inputs => exact congrArg Bool.not (Finset.fold_congr frame)

end CryptoQUBO
