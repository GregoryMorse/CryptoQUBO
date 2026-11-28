module
public import CryptoQUBO.CurrentMixedPreludeStep
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def mixedPreludeCallerRun (state : PesTaggedCallerState) (operations : List MixedPreludeOperation) :
    PesTaggedCallerState := operations.foldl mixedPreludeCallerStep state

def MixedPreludeOperationsAvailable (seeds : List String) :
    PesTaggedCallerState → List MixedPreludeOperation → Prop
  | _,[] => True
  | state,op::rest => MixedPreludeAvailable seeds state op ∧
      MixedPreludeOperationsAvailable seeds (mixedPreludeCallerStep state op) rest

theorem current_mixed_prelude_run_ready (state : PesTaggedCallerState) (seeds : List String)
    (operations : List MixedPreludeOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : MixedPreludeOperationsAvailable seeds state operations) :
    PesTaggedReady (mixedPreludeCallerRun state operations).dictionary seeds
      (mixedPreludeCallerRun state operations).used := by
  induction operations generalizing state with
  | nil => exact h
  | cons op rest ih =>
    exact ih _ (current_mixed_prelude_step_ready state seeds op h ha.1) ha.2

theorem current_mixed_prelude_run_used_mono (state : PesTaggedCallerState)
    (operations : List MixedPreludeOperation) :
    ∀ name∈state.used,name∈(mixedPreludeCallerRun state operations).used := by
  induction operations generalizing state with
  | nil => exact fun _ hn => hn
  | cons op rest ih =>
    intro name hn
    exact ih _ name (current_mixed_prelude_step_used_mono state op name hn)

theorem current_mixed_prelude_run_counter (state : PesTaggedCallerState)
    (operations : List MixedPreludeOperation) :
    (mixedPreludeCallerRun state operations).counter=
      state.counter+(operations.map mixedPreludeCounterDelta).sum := by
  induction operations generalizing state with
  | nil => simp [mixedPreludeCallerRun]
  | cons op rest ih =>
    change (mixedPreludeCallerRun (mixedPreludeCallerStep state op) rest).counter=_
    rw [ih,current_mixed_prelude_step_counter]
    simp [Int.add_assoc]

theorem current_mixed_prelude_run_counter_nonnegative (state : PesTaggedCallerState)
    (operations : List MixedPreludeOperation) (h : 0≤state.counter) :
    0≤(mixedPreludeCallerRun state operations).counter := by
  induction operations generalizing state with
  | nil => exact h
  | cons op rest ih =>
    exact ih _ (le_trans h (current_mixed_prelude_step_counter_mono state op))

theorem current_mixed_prelude_run_valid (state : PesTaggedCallerState)
    (operations : List MixedPreludeOperation) (h : cnfPreludeDictionaryValid state.dictionary) :
    cnfPreludeDictionaryValid (mixedPreludeCallerRun state operations).dictionary := by
  induction operations generalizing state with
  | nil => exact h
  | cons op rest ih => exact ih _ (current_mixed_prelude_step_valid state op h)

theorem current_mixed_prelude_run_reserved (state : PesTaggedCallerState) (seeds : List String)
    (operations : List MixedPreludeOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (hv : cnfPreludeDictionaryValid state.dictionary)
    (ha : MixedPreludeOperationsAvailable seeds state operations) :
    cnfPreludeTaggedReserved (mixedPreludeCallerRun state operations).used
      (mixedPreludeCallerRun state operations).dictionary.values :=
  current_cnf_prelude_ready_reserved _ seeds (current_mixed_prelude_run_ready state seeds operations h ha)
    (current_mixed_prelude_run_valid state operations hv)

theorem current_mixed_prelude_run_frame (state : PesTaggedCallerState)
    (operations : List MixedPreludeOperation) (name : String) (hn : name∈state.used) :
    (mixedPreludeCallerRun state operations).dictionary.values name=state.dictionary.values name := by
  induction operations generalizing state with
  | nil => rfl
  | cons op rest ih =>
    exact (ih _ (current_mixed_prelude_step_used_mono state op name hn)).trans
      (current_mixed_prelude_step_frame state op name hn)

theorem current_mixed_prelude_literal_run (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    mixedPreludeCallerRun state (operations.map Sum.inl)=pesLiteralCallerRun state operations := by
  induction operations generalizing state with
  | nil => rfl
  | cons op rest ih => exact ih _

end CryptoQUBO
