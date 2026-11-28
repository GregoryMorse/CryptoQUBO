module
public import CryptoQUBO.CurrentMixedSourceCnfNumericRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfShortTaggedMetadata (old : String → Option PesTaggedMetadata)
    (fresh : String → Option ((String × String) × Nat)) : String → Option PesTaggedMetadata :=
  fun name => match fresh name with
    | none => old name
    | some value => some (cnfTaggedFunctionValue [value.1.1,value.1.2] value.2)

def cnfShortBinaryReserved (used : List String) (metadata : String → Option ((String × String) × Nat)) : Prop :=
  ∀ name value,metadata name=some value → name∈used ∧ value.1.1∈used ∧ value.1.2∈used

theorem current_cnf_short_tagged_empty (old : String → Option PesTaggedMetadata) :
    cnfShortTaggedMetadata old (fun _ => none)=old := rfl

theorem current_cnf_short_tagged_update (old : String → Option PesTaggedMetadata)
    (fresh : String → Option ((String × String) × Nat)) (name a b : String) (code : Nat) :
    cnfShortTaggedMetadata old (Function.update fresh name (some ((a,b),code)))=
      Function.update (cnfShortTaggedMetadata old fresh) name (some (cnfTaggedFunctionValue [a,b] code)) := by
  funext key
  by_cases hk : key=name <;> simp [cnfShortTaggedMetadata,Function.update_apply,hk]

theorem current_cnf_short_tagged_value (a b : String) (code : Nat) (x : String → Bool) :
    pesTaggedValue (cnfTaggedFunctionValue [a,b] code) x=
      some (decide ((code/2^(2*(x a).toNat+(x b).toNat))%2=1)) := by
  rw [current_cnf_tagged_function_value ([a,b],0,code) rfl]
  simp [cnfNaryMetadataEval,cnfNaryMetadataIndex]

theorem current_cnf_short_tagged_reserved (used : List String)
    (old : String → Option PesTaggedMetadata) (fresh : String → Option ((String × String) × Nat))
    (ho : cnfPreludeTaggedReserved used old) (hf : cnfShortBinaryReserved used fresh) :
    cnfPreludeTaggedReserved used (cnfShortTaggedMetadata old fresh) := by
  intro name value he
  cases hm : fresh name with
  | none => exact ho name value (by simpa [cnfShortTaggedMetadata,hm] using he)
  | some v =>
    have hv : cnfTaggedFunctionValue [v.1.1,v.1.2] v.2=value := by simpa [cnfShortTaggedMetadata,hm] using he
    subst value
    obtain ⟨hn,ha,hb⟩ := hf name v hm
    refine ⟨hn,?_⟩
    intro dep hd
    have hh : dep=v.1.1 ∨ dep=v.1.2 := by simpa [pesTaggedDependencies,cnfTaggedFunctionValue] using hd
    rcases hh with rfl | rfl
    · exact ha
    · exact hb

theorem current_cnf_short_binary_reserved_update (used : List String)
    (metadata : String → Option ((String × String) × Nat)) (h : cnfShortBinaryReserved used metadata)
    (name a b : String) (code : Nat) (ha : a∈used) (hb : b∈used) :
    cnfShortBinaryReserved (name::used) (Function.update metadata name (some ((a,b),code))) := by
  intro key value he
  by_cases hk : key=name
  · subst key
    have hv : ((a,b),code)=value := by simpa using he
    subst value
    exact ⟨List.mem_cons_self,List.mem_cons_of_mem _ ha,List.mem_cons_of_mem _ hb⟩
  · have hm : metadata key=some value := by simpa [Function.update_apply,hk] using he
    obtain ⟨hn,ha,hb⟩ := h key value hm
    exact ⟨List.mem_cons_of_mem _ hn,List.mem_cons_of_mem _ ha,List.mem_cons_of_mem _ hb⟩

theorem current_cnf_short_tagged_old_frame (used : List String)
    (old : String → Option PesTaggedMetadata) (fresh : String → Option ((String × String) × Nat))
    (hf : ∀ name∈used,fresh name=none) :
    ∀ name∈used,cnfShortTaggedMetadata old fresh name=old name := by
  intro name hn
  simp [cnfShortTaggedMetadata,hf name hn]

end CryptoQUBO
