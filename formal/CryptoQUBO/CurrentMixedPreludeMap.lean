module
public import CryptoQUBO.CurrentMixedPreludeReady
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def mixedPreludeNumericMapRun (base : Nat) : PesTaggedCallerState → (Nat → Option String) →
    List MixedPreludeOperation → Nat → Option String
  | _,vm,[] => vm
  | state,vm,op::rest => mixedPreludeNumericMapRun base (mixedPreludeCallerStep state op)
      (mixedPreludeNumericMapStep base state vm op) rest

theorem current_mixed_prelude_map_step_bound (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (op : MixedPreludeOperation) (hc : 0≤state.counter)
    (hb : ∀ key name,vm key=some name → key≤base+state.counter.toNat) :
    ∀ key name,mixedPreludeNumericMapStep base state vm op key=some name →
      key≤base+(mixedPreludeCallerStep state op).counter.toNat := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · exact current_cnf_prelude_map_step_bound base state vm op hc hb
  · intro key name he
    have hk := hb key name he
    have hm := Int.toNat_le_toNat (current_mixed_prelude_step_counter_mono state
      (.inr ⟨n,m,inputs,codes,candidates,q⟩))
    exact le_trans hk (Nat.add_le_add_left hm base)

theorem current_mixed_prelude_map_run_bound (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List MixedPreludeOperation) (hc : 0≤state.counter)
    (hb : ∀ key name,vm key=some name → key≤base+state.counter.toNat) :
    ∀ key name,mixedPreludeNumericMapRun base state vm operations key=some name →
      key≤base+(mixedPreludeCallerRun state operations).counter.toNat := by
  induction operations generalizing state vm with
  | nil => exact hb
  | cons op rest ih =>
    exact ih _ _ (le_trans hc (current_mixed_prelude_step_counter_mono state op))
      (current_mixed_prelude_map_step_bound base state vm op hc hb)

theorem current_mixed_prelude_map_step_below (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (op : MixedPreludeOperation) (key : Nat) (hk : key≤base) :
    mixedPreludeNumericMapStep base state vm op key=vm key := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · exact current_cnf_prelude_map_step_below base state vm op key hk
  · rfl

theorem current_mixed_prelude_map_run_below (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List MixedPreludeOperation) (key : Nat) (hk : key≤base) :
    mixedPreludeNumericMapRun base state vm operations key=vm key := by
  induction operations generalizing state vm with
  | nil => rfl
  | cons op rest ih =>
    exact (ih _ _).trans (current_mixed_prelude_map_step_below base state vm op key hk)

theorem current_mixed_prelude_map_step_reserved (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (op : MixedPreludeOperation)
    (hr : ∀ key name,vm key=some name → name∈state.used) :
    ∀ key name,mixedPreludeNumericMapStep base state vm op key=some name →
      name∈(mixedPreludeCallerStep state op).used := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · exact current_cnf_prelude_map_step_reserved base state vm op hr
  · intro key name he
    exact current_mixed_prelude_step_used_mono state (.inr ⟨n,m,inputs,codes,candidates,q⟩) name (hr key name he)

theorem current_mixed_prelude_map_run_reserved (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List MixedPreludeOperation)
    (hr : ∀ key name,vm key=some name → name∈state.used) :
    ∀ key name,mixedPreludeNumericMapRun base state vm operations key=some name →
      name∈(mixedPreludeCallerRun state operations).used := by
  induction operations generalizing state vm with
  | nil => exact hr
  | cons op rest ih => exact ih _ _ (current_mixed_prelude_map_step_reserved base state vm op hr)

theorem current_mixed_prelude_literal_map_run (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List PesLiteralCallerOperation) :
    mixedPreludeNumericMapRun base state vm (operations.map Sum.inl)=
      cnfPreludeNumericMapRun base state vm operations := by
  induction operations generalizing state vm with
  | nil => rfl
  | cons op rest ih => exact ih _ _

end CryptoQUBO
