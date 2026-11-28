module
public import CryptoQUBO.CurrentMixedPreludeAppend
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def MixedPreludeNonnegative : MixedPreludeOperation → Prop
  | .inl (.equality _ _ _) => True
  | .inl (.nf call) => 1≤call.arity
  | .inr ⟨_,_,_,_,_,q⟩ => ∀ u z,0≤q.eval (olderSynthesisJoin u z)

def MixedPreludeZeroTrace {N : Nat} (names : Fin N → String) (x : String → Bool) :
    PesTaggedCallerState → PesNamedSparseState String → List MixedPreludeOperation → Prop
  | _,_,[] => True
  | state,initial,op::rest =>
      pesNamedFiniteEnergy names (mixedPreludeSparseStep state initial op) x=pesNamedFiniteEnergy names initial x ∧
      MixedPreludeZeroTrace names x (mixedPreludeCallerStep state op) (mixedPreludeSparseStep state initial op) rest

theorem current_mixed_prelude_step_lower {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (op : MixedPreludeOperation)
    (h : PesTaggedReady state.dictionary seeds state.used) (ha : MixedPreludeAvailable seeds state op)
    (hp : MixedPreludeNonnegative op)
    (hn : ∀ name∈(mixedPreludeCallerStep state op).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names initial x≤pesNamedFiniteEnergy names (mixedPreludeSparseStep state initial op) x := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · cases op with
    | equality C limit candidate => exact le_rfl
    | nf call =>
      exact current_cnf_prelude_covered_energy_lower names state seeds [.nf call] h ⟨ha,True.intro⟩
        (by intro op hm;have he := List.mem_singleton.mp hm;subst op;exact hp) hn initial x
  · have hi : ∀ i,∃ v,names v=inputs i := by
      intro i
      exact hn _ (List.mem_append_left _
        (current_ilp_function_inputs_reserved state.dictionary seeds state.used inputs h ha i))
    have hb : ∀ j,∃ v,names v=pesFreshAuxLabels state.used candidates j := by
      intro j
      exact hn _ (List.mem_append_right _ (List.mem_ofFn.mpr ⟨j,rfl⟩))
    change pesNamedFiniteEnergy names initial x≤
      pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial (ilpSourceNamedEvents q inputs _)) x
    rw [current_ilp_source_named_events_energy names initial q inputs _ hi hb x]
    exact le_add_of_nonneg_right (hp _ _)

theorem current_mixed_prelude_run_lower {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (operations : List MixedPreludeOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : MixedPreludeOperationsAvailable seeds state operations)
    (hp : ∀ op∈operations,MixedPreludeNonnegative op)
    (hn : ∀ name∈(mixedPreludeCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names initial x≤pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations initial) x := by
  induction operations generalizing state initial with
  | nil => exact le_rfl
  | cons op rest ih =>
    have hh := current_mixed_prelude_step_lower names state seeds op h ha.1 (hp op (List.mem_cons_self))
      (fun name hm => hn name (current_mixed_prelude_run_used_mono (mixedPreludeCallerStep state op) rest name hm)) initial x
    exact hh.trans (ih _ (current_mixed_prelude_step_ready state seeds op h ha.1) ha.2
      (fun item hi => hp item (List.mem_cons_of_mem _ hi)) hn _)

theorem current_mixed_prelude_zero_trace_energy {N : Nat} (names : Fin N → String)
    (state : PesTaggedCallerState) (initial : PesNamedSparseState String)
    (operations : List MixedPreludeOperation) (x : String → Bool)
    (hz : MixedPreludeZeroTrace names x state initial operations) :
    pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations initial) x=pesNamedFiniteEnergy names initial x := by
  induction operations generalizing state initial with
  | nil => rfl
  | cons op rest ih => exact (ih _ _ hz.2).trans hz.1

theorem current_mixed_prelude_zero_iff_trace {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (operations : List MixedPreludeOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : MixedPreludeOperationsAvailable seeds state operations)
    (hp : ∀ op∈operations,MixedPreludeNonnegative op)
    (hn : ∀ name∈(mixedPreludeCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations initial) x=pesNamedFiniteEnergy names initial x ↔
      MixedPreludeZeroTrace names x state initial operations := by
  constructor
  · intro hz
    induction operations generalizing state initial with
    | nil => trivial
    | cons op rest ih =>
      have hhead := current_mixed_prelude_step_lower names state seeds op h ha.1 (hp op (List.mem_cons_self))
        (fun name hm => hn name (current_mixed_prelude_run_used_mono (mixedPreludeCallerStep state op) rest name hm)) initial x
      have htail := current_mixed_prelude_run_lower names (mixedPreludeCallerStep state op) seeds rest
        (current_mixed_prelude_step_ready state seeds op h ha.1) ha.2
        (fun item hi => hp item (List.mem_cons_of_mem _ hi)) hn (mixedPreludeSparseStep state initial op) x
      have he : pesNamedFiniteEnergy names (mixedPreludeSparseStep state initial op) x=pesNamedFiniteEnergy names initial x := by
        apply le_antisymm
        · exact htail.trans_eq hz
        · exact hhead
      exact ⟨he,ih _ (current_mixed_prelude_step_ready state seeds op h ha.1) ha.2
        (fun item hi => hp item (List.mem_cons_of_mem _ hi)) hn _ (hz.trans he.symm)⟩
  · exact current_mixed_prelude_zero_trace_energy names state initial operations x


def MixedPreludeEmittedRelation (state : PesTaggedCallerState) (x : String → Bool) : MixedPreludeOperation → Prop
  | .inl (.equality _ _ _) => True
  | .inl (.nf call) => pesCallerSignedCount (List.ofFn (fun i => (call.flags i,call.wires i))) x%2=1
  | .inr ⟨_,_,inputs,_,candidates,q⟩ =>
      q.eval (olderSynthesisJoin (x ∘ inputs) (fun j => x (pesFreshAuxLabels state.used candidates j)))=0

def MixedPreludeRelationTrace (x : String → Bool) : PesTaggedCallerState → List MixedPreludeOperation → Prop
  | _,[] => True
  | state,op::rest => MixedPreludeEmittedRelation state x op ∧
      MixedPreludeRelationTrace x (mixedPreludeCallerStep state op) rest

theorem current_mixed_prelude_step_zero_relation {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (op : MixedPreludeOperation)
    (h : PesTaggedReady state.dictionary seeds state.used) (ha : MixedPreludeAvailable seeds state op)
    (hp : MixedPreludeNonnegative op)
    (hn : ∀ name∈(mixedPreludeCallerStep state op).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool)
    (hz : pesNamedFiniteEnergy names (mixedPreludeSparseStep state initial op) x=pesNamedFiniteEnergy names initial x) :
    MixedPreludeEmittedRelation state x op := by
  rcases op with op | ⟨n,m,inputs,codes,candidates,q⟩
  · cases op with
    | equality C limit candidate => trivial
    | nf call =>
      have hs := current_cnf_prelude_covered_zero_sound names state seeds [.nf call] h ⟨ha,True.intro⟩
        (by intro op hm;have he := List.mem_singleton.mp hm;subst op;exact hp) hn initial x hz
      exact hs _ (by simp [pesLiteralNfRows])
  · have hi : ∀ i,∃ v,names v=inputs i := by
      intro i
      exact hn _ (List.mem_append_left _
        (current_ilp_function_inputs_reserved state.dictionary seeds state.used inputs h ha i))
    have hb : ∀ j,∃ v,names v=pesFreshAuxLabels state.used candidates j := by
      intro j
      exact hn _ (List.mem_append_right _ (List.mem_ofFn.mpr ⟨j,rfl⟩))
    change pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial (ilpSourceNamedEvents q inputs _)) x=
      pesNamedFiniteEnergy names initial x at hz
    rw [current_ilp_source_named_events_energy names initial q inputs _ hi hb x] at hz
    exact add_left_cancel (a:=pesNamedFiniteEnergy names initial x) (hz.trans (add_zero _).symm)

theorem current_mixed_prelude_trace_relations {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (operations : List MixedPreludeOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : MixedPreludeOperationsAvailable seeds state operations)
    (hp : ∀ op∈operations,MixedPreludeNonnegative op)
    (hn : ∀ name∈(mixedPreludeCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool)
    (hz : MixedPreludeZeroTrace names x state initial operations) :
    MixedPreludeRelationTrace x state operations := by
  induction operations generalizing state initial with
  | nil => trivial
  | cons op rest ih =>
    refine ⟨current_mixed_prelude_step_zero_relation names state seeds op h ha.1 (hp op (List.mem_cons_self))
      (fun name hm => hn name (current_mixed_prelude_run_used_mono (mixedPreludeCallerStep state op) rest name hm)) initial x hz.1,?_⟩
    exact ih _ (current_mixed_prelude_step_ready state seeds op h ha.1) ha.2
      (fun item hi => hp item (List.mem_cons_of_mem _ hi)) hn _ hz.2

theorem current_mixed_prelude_run_zero_sound {N : Nat} (names : Fin N ↪o String)
    (state : PesTaggedCallerState) (seeds : List String) (operations : List MixedPreludeOperation)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : MixedPreludeOperationsAvailable seeds state operations)
    (hp : ∀ op∈operations,MixedPreludeNonnegative op)
    (hn : ∀ name∈(mixedPreludeCallerRun state operations).used,∃ i,names i=name)
    (initial : PesNamedSparseState String) (x : String → Bool)
    (hz : pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations initial) x=pesNamedFiniteEnergy names initial x) :
    MixedPreludeRelationTrace x state operations :=
  current_mixed_prelude_trace_relations names state seeds operations h ha hp hn initial x
    ((current_mixed_prelude_zero_iff_trace names state seeds operations h ha hp hn initial x).mp hz)

end CryptoQUBO
