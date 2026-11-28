module
public import CryptoQUBO.CurrentCnfTaggedIndexCodec
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfTaggedFunctionValue (inputs : List String) (code : Nat) : PesTaggedMetadata :=
  ⟨0,inputs,(code : Int),[],∅⟩

def cnfMixedMetadata (old : String → Option PesTaggedMetadata)
    (fresh : String → Option (List String × Nat × Nat)) : String → Option PesTaggedMetadata :=
  fun name => match fresh name with
    | none => old name
    | some value => some (cnfTaggedFunctionValue value.1 value.2.2)

def cnfOnlyFunctionMetadata (metadata : String → Option (List String × Nat × Nat)) : Prop :=
  ∀ name value,metadata name=some value → value.2.1=0

def cnfMixedMetadataRun (writes : List (String × (List String × Nat × Nat)))
    (old : String → Option PesTaggedMetadata) : String → Option PesTaggedMetadata :=
  writes.foldl (fun m p => Function.update m p.1 (some (cnfTaggedFunctionValue p.2.1 p.2.2.2))) old

theorem current_cnf_tagged_function_fields (inputs : List String) (code : Nat) :
    (cnfTaggedFunctionValue inputs code).tag=0 ∧
    (cnfTaggedFunctionValue inputs code).functionInputs=inputs ∧
    (cnfTaggedFunctionValue inputs code).functionCode=(code : Int) := ⟨rfl,rfl,rfl⟩

theorem current_cnf_tagged_function_value (value : List String × Nat × Nat)
    (h : value.2.1=0) (x : String → Bool) :
    pesTaggedValue (cnfTaggedFunctionValue value.1 value.2.2) x=some (cnfNaryMetadataEval value x) := by
  rcases value with ⟨inputs,tag,code⟩
  change tag=0 at h
  subst tag
  simpa only [pesTaggedValue,cnfTaggedFunctionValue,↓reduceIte] using
    congrArg some (current_cnf_tagged_function_eval inputs code x)

theorem current_cnf_mixed_metadata_empty (old : String → Option PesTaggedMetadata) :
    cnfMixedMetadata old (fun _ => none)=old := rfl

theorem current_cnf_mixed_metadata_fresh (old : String → Option PesTaggedMetadata)
    (fresh : String → Option (List String × Nat × Nat)) (name : String)
    (value : List String × Nat × Nat) (h : fresh name=some value) :
    cnfMixedMetadata old fresh name=some (cnfTaggedFunctionValue value.1 value.2.2) := by
  simp [cnfMixedMetadata,h]

theorem current_cnf_mixed_metadata_frame (old : String → Option PesTaggedMetadata)
    (fresh : String → Option (List String × Nat × Nat)) (name : String) (h : fresh name=none) :
    cnfMixedMetadata old fresh name=old name := by simp [cnfMixedMetadata,h]

theorem current_cnf_mixed_metadata_classify (old : String → Option PesTaggedMetadata)
    (fresh : String → Option (List String × Nat × Nat)) (name : String) (value : PesTaggedMetadata) :
    cnfMixedMetadata old fresh name=some value ↔
      (∃ v,fresh name=some v ∧ cnfTaggedFunctionValue v.1 v.2.2=value) ∨
      (fresh name=none ∧ old name=some value) := by
  cases h : fresh name <;> simp [cnfMixedMetadata,h]

theorem current_cnf_mixed_metadata_consistent (old : String → Option PesTaggedMetadata)
    (fresh : String → Option (List String × Nat × Nat)) (h : cnfOnlyFunctionMetadata fresh)
    (x : String → Bool) (ho : cnfPreludeTaggedConsistent old x)
    (hf : cnfNussleinLongMetadataConsistent fresh x) :
    cnfPreludeTaggedConsistent (cnfMixedMetadata old fresh) x := by
  intro name value hv
  rcases (current_cnf_mixed_metadata_classify old fresh name value).mp hv with ⟨v,hfresh,rfl⟩ | ⟨_,hold⟩
  · rw [current_cnf_tagged_function_value v (h name v hfresh),hf name v hfresh]
  · exact ho name value hold

theorem current_cnf_mixed_metadata_update (old : String → Option PesTaggedMetadata)
    (fresh : String → Option (List String × Nat × Nat)) (name : String) (value : List String × Nat × Nat) :
    cnfMixedMetadata old (Function.update fresh name (some value))=
      Function.update (cnfMixedMetadata old fresh) name (some (cnfTaggedFunctionValue value.1 value.2.2)) := by
  funext key
  by_cases h : key=name <;> simp [cnfMixedMetadata,Function.update_apply,h]

theorem current_cnf_mixed_metadata_run (old : String → Option PesTaggedMetadata)
    (fresh : String → Option (List String × Nat × Nat)) (writes : List (String × (List String × Nat × Nat))) :
    cnfMixedMetadata old (cnfNussleinLongMetadataRun writes fresh)=
      cnfMixedMetadataRun writes (cnfMixedMetadata old fresh) := by
  induction writes generalizing fresh with
  | nil => rfl
  | cons p rest ih =>
    change cnfMixedMetadata old (cnfNussleinLongMetadataRun rest (Function.update fresh p.1 (some p.2)))=_
    rw [ih,current_cnf_mixed_metadata_update]
    rfl

end CryptoQUBO
