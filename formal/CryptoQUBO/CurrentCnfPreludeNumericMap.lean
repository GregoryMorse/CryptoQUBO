module
public import CryptoQUBO.CurrentCnfNussleinReturnedState
public import CryptoQUBO.CurrentPesLiteralFamilyEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPreludeNumericMapStep (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) : PesLiteralCallerOperation → Nat → Option String
  | .equality _ _ candidate => Function.update vm (base+state.counter.toNat+1)
      (some (pesFreshName state.used candidate))
  | .nf _ => vm

def cnfPreludeNumericMapRun (base : Nat) : PesTaggedCallerState → (Nat → Option String) →
    List PesLiteralCallerOperation → Nat → Option String
  | _,vm,[] => vm
  | state,vm,op::rest => cnfPreludeNumericMapRun base (pesLiteralCallerStep state op)
      (cnfPreludeNumericMapStep base state vm op) rest

theorem current_cnf_prelude_counter_mono (state : PesTaggedCallerState) (op : PesLiteralCallerOperation) :
    state.counter≤(pesLiteralCallerStep state op).counter := by
  cases op with
  | equality C limit candidate => change state.counter≤state.counter+1;omega
  | nf call => change state.counter≤state.counter+(pesProducerWidth call.arity : Int);omega

theorem current_cnf_prelude_map_step_bound (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (op : PesLiteralCallerOperation) (hc : 0≤state.counter)
    (hb : ∀ key name,vm key=some name → key≤base+state.counter.toNat) :
    ∀ key name,cnfPreludeNumericMapStep base state vm op key=some name →
      key≤base+(pesLiteralCallerStep state op).counter.toNat := by
  intro key name he
  have hm := Int.toNat_le_toNat (current_cnf_prelude_counter_mono state op)
  cases op with
  | equality C limit candidate =>
    by_cases hk : key=base+state.counter.toNat+1
    · subst key
      change base+state.counter.toNat+1≤base+(state.counter+1).toNat
      omega
    · have ho : vm key=some name := by simpa [cnfPreludeNumericMapStep,Function.update_apply,hk] using he
      have h := hb key name ho
      omega
  | nf call =>
    have h := hb key name he
    omega

theorem current_cnf_prelude_map_run_bound (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List PesLiteralCallerOperation)
    (hc : 0≤state.counter) (hb : ∀ key name,vm key=some name → key≤base+state.counter.toNat) :
    ∀ key name,cnfPreludeNumericMapRun base state vm operations key=some name →
      key≤base+(pesLiteralCallerRun state operations).counter.toNat := by
  induction operations generalizing state vm with
  | nil => exact hb
  | cons op rest ih =>
    exact ih (pesLiteralCallerStep state op) (cnfPreludeNumericMapStep base state vm op)
      (le_trans hc (current_cnf_prelude_counter_mono state op))
      (current_cnf_prelude_map_step_bound base state vm op hc hb)

theorem current_cnf_prelude_map_step_below (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (op : PesLiteralCallerOperation) (key : Nat) (hk : key≤base) :
    cnfPreludeNumericMapStep base state vm op key=vm key := by
  cases op with
  | equality C limit candidate =>
    have hn : key≠base+state.counter.toNat+1 := by omega
    simp [cnfPreludeNumericMapStep,Function.update_apply,hn]
  | nf call => rfl

theorem current_cnf_prelude_map_run_below (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List PesLiteralCallerOperation) (key : Nat) (hk : key≤base) :
    cnfPreludeNumericMapRun base state vm operations key=vm key := by
  induction operations generalizing state vm with
  | nil => rfl
  | cons op rest ih =>
    exact (ih _ _).trans (current_cnf_prelude_map_step_below base state vm op key hk)

theorem current_cnf_prelude_map_step_reserved (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (op : PesLiteralCallerOperation)
    (hv : ∀ key name,vm key=some name → name∈state.used) :
    ∀ key name,cnfPreludeNumericMapStep base state vm op key=some name →
      name∈(pesLiteralCallerStep state op).used := by
  intro key name he
  cases op with
  | equality C limit candidate =>
    by_cases hk : key=base+state.counter.toNat+1
    · have hn : pesFreshName state.used candidate=name := by
        simpa [cnfPreludeNumericMapStep,Function.update_apply,hk] using he
      subst name
      exact List.mem_cons_self
    · have ho : vm key=some name := by simpa [cnfPreludeNumericMapStep,Function.update_apply,hk] using he
      exact current_pes_literal_step_used_mono state (.equality C limit candidate) name (hv key name ho)
  | nf call => exact current_pes_literal_step_used_mono state (.nf call) name (hv key name he)

theorem current_cnf_prelude_map_run_reserved (base : Nat) (state : PesTaggedCallerState)
    (vm : Nat → Option String) (operations : List PesLiteralCallerOperation)
    (hv : ∀ key name,vm key=some name → name∈state.used) :
    ∀ key name,cnfPreludeNumericMapRun base state vm operations key=some name →
      name∈(pesLiteralCallerRun state operations).used := by
  induction operations generalizing state vm with
  | nil => exact hv
  | cons op rest ih =>
    exact ih _ _ (current_cnf_prelude_map_step_reserved base state vm op hv)

end CryptoQUBO
