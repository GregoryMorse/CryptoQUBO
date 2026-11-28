module
public import CryptoQUBO.CurrentCnfNussleinReturnedState
public import CryptoQUBO.CurrentPesPrefixConsistency
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPreludeTaggedReserved (used : List String) (metadata : String → Option PesTaggedMetadata) : Prop :=
  ∀ name value,metadata name=some value → name∈used ∧ ∀ dep∈pesTaggedDependencies value,dep∈used

def cnfPreludeTaggedConsistent (metadata : String → Option PesTaggedMetadata) (x : String → Bool) : Prop :=
  ∀ name value,metadata name=some value → pesTaggedValue value x=some (x name)

theorem current_cnf_prelude_tagged_value_frame (used : List String) (value : PesTaggedMetadata)
    (hv : ∀ dep∈pesTaggedDependencies value,dep∈used) (x original : String → Bool)
    (hx : ∀ name∈used,x name=original name) : pesTaggedValue value x=pesTaggedValue value original :=
  current_pes_tagged_value_local value x original (fun name hn => hx name (hv name hn))

theorem current_cnf_prelude_tagged_consistency_frame (used : List String)
    (metadata : String → Option PesTaggedMetadata) (hr : cnfPreludeTaggedReserved used metadata)
    (x original : String → Bool) (hx : ∀ name∈used,x name=original name)
    (hm : cnfPreludeTaggedConsistent metadata original) : cnfPreludeTaggedConsistent metadata x := by
  intro name value he
  obtain ⟨hn,hd⟩ := hr name value he
  rw [current_cnf_prelude_tagged_value_frame used value hd x original hx,hx name hn]
  exact hm name value he

theorem current_cnf_prelude_tagged_total_consistency (metadata : String → Option PesTaggedMetadata)
    (keys : List String) (x : String → Bool)
    (hk : ∀ name value,metadata name=some value → name∈keys)
    (hr : ∀ name value,metadata name=some value → pesTaggedRecognized value)
    (hm : PesTaggedConsistent metadata keys (fun name => some (x name))) :
    cnfPreludeTaggedConsistent metadata x := by
  intro name value he
  simpa only [Option.getD_some] using (hm name (hk name value he) value he (hr name value he)).symm

end CryptoQUBO
