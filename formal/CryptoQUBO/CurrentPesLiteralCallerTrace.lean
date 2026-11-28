module
public import CryptoQUBO.CurrentPesSplitEquality
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

inductive PesLiteralCallerOperation where
  | equality (literals : List (Bool × String)) (limit : Nat) (candidate : String)
  | nf (call : PesTaggedCall)

def pesLiteralCallerStep (state : PesTaggedCallerState) : PesLiteralCallerOperation → PesTaggedCallerState
  | .equality C limit candidate =>
    ⟨pesSplitEqualityDictionary state.dictionary C limit state.used candidate,
      pesFreshName state.used candidate::state.used,state.counter+1⟩
  | .nf call => pesTaggedCallerStep state call

def PesLiteralCallerAvailable (seeds : List String) (state : PesTaggedCallerState) :
    PesLiteralCallerOperation → Prop
  | .equality C limit _ => ∀ p∈C.take (limit-1),
      p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds
  | .nf call => PesTaggedCallAvailable state seeds call

def pesLiteralCallerRun (state : PesTaggedCallerState) (operations : List PesLiteralCallerOperation) :
    PesTaggedCallerState := operations.foldl pesLiteralCallerStep state

def PesLiteralCallerOperationsAvailable (seeds : List String) :
    PesTaggedCallerState → List PesLiteralCallerOperation → Prop
  | _,[] => True
  | state,op::rest => PesLiteralCallerAvailable seeds state op ∧
      PesLiteralCallerOperationsAvailable seeds (pesLiteralCallerStep state op) rest

def pesLiteralCallerCounterDelta : PesLiteralCallerOperation → Int
  | .equality _ _ _ => 1
  | .nf call => (pesProducerWidth call.arity : Int)

theorem current_pes_literal_step_ready (state : PesTaggedCallerState) (seeds : List String)
    (op : PesLiteralCallerOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerAvailable seeds state op) :
    PesTaggedReady (pesLiteralCallerStep state op).dictionary seeds (pesLiteralCallerStep state op).used := by
  cases op with
  | equality C limit candidate => exact current_pes_split_dictionary_ready _ _ _ _ _ _ h ha
  | nf call => exact current_pes_tagged_fresh_dictionary_ready _ _ _ _ _ _ h ha

theorem current_pes_literal_run_ready (state : PesTaggedCallerState) (seeds : List String)
    (operations : List PesLiteralCallerOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) :
    PesTaggedReady (pesLiteralCallerRun state operations).dictionary seeds (pesLiteralCallerRun state operations).used := by
  induction operations generalizing state with
  | nil => exact h
  | cons op rest ih =>
    obtain ⟨hop,hrest⟩ := ha
    exact ih (pesLiteralCallerStep state op) (current_pes_literal_step_ready state seeds op h hop) hrest

theorem current_pes_literal_step_counter (state : PesTaggedCallerState) (op : PesLiteralCallerOperation) :
    (pesLiteralCallerStep state op).counter=state.counter+pesLiteralCallerCounterDelta op := by
  cases op <;> rfl

theorem current_pes_literal_run_counter (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    (pesLiteralCallerRun state operations).counter=state.counter+
      (operations.map pesLiteralCallerCounterDelta).sum := by
  induction operations generalizing state with
  | nil => simp [pesLiteralCallerRun]
  | cons op rest ih =>
    unfold pesLiteralCallerRun
    rw [List.foldl_cons]
    change (pesLiteralCallerRun (pesLiteralCallerStep state op) rest).counter=_
    rw [ih,current_pes_literal_step_counter]
    simp [Int.add_assoc]

theorem current_pes_literal_step_used_mono (state : PesTaggedCallerState) (op : PesLiteralCallerOperation) :
    ∀ name∈state.used, name∈(pesLiteralCallerStep state op).used := by
  cases op with
  | equality C limit candidate => intro name hn;exact List.mem_cons.mpr (Or.inr hn)
  | nf call => intro name hn;exact List.mem_append.mpr (Or.inl hn)

theorem current_pes_literal_run_used_mono (state : PesTaggedCallerState)
    (operations : List PesLiteralCallerOperation) :
    ∀ name∈state.used, name∈(pesLiteralCallerRun state operations).used := by
  induction operations generalizing state with
  | nil => intro name hn;exact hn
  | cons op rest ih =>
    intro name hn
    exact ih (pesLiteralCallerStep state op) name (current_pes_literal_step_used_mono state op name hn)

theorem current_pes_literal_run_reconstruction (state : PesTaggedCallerState) (seeds : List String)
    (operations : List PesLiteralCallerOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) (sol : String → Option Bool)
    (hs : PesSolutionAvailable seeds sol) :
    let final := pesLiteralCallerRun state operations
    ∃ completed, pesTaggedRun final.dictionary.values final.dictionary.keys sol=some completed ∧
      PesTaggedConsistent final.dictionary.values final.dictionary.keys completed ∧
      (∀ name∈seeds, completed name=sol name) ∧
      PesSolutionAvailable
        (pesTaggedAvailableNames final.dictionary.values final.dictionary.keys seeds) completed := by
  dsimp only
  have hr := current_pes_literal_run_ready state seeds operations h ha
  let final := pesLiteralCallerRun state operations
  obtain ⟨completed,hp,hc,hframe⟩ := current_pes_tagged_ordered_run_consistent final.dictionary.values final.dictionary.keys seeds sol hr.distinct hr.seedDisjoint hr.ordered hs
  refine ⟨completed,hp,hc,hframe,?_⟩
  have he : completed=pesTaggedReferenceRun final.dictionary.values final.dictionary.keys sol :=
    Option.some.inj (hp.symm.trans (current_pes_tagged_ordered_run_exact _ _ seeds sol hr.ordered hs))
  rw [he]
  exact current_pes_tagged_available_names_domain _ _ seeds sol hs

theorem current_pes_literal_equality_cursor (state : PesTaggedCallerState) (seeds : List String)
    (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (hk : ∀ key∈state.dictionary.keys, key∈state.used) :
    let next := pesLiteralCallerStep state (.equality C limit candidate)
    pesTaggedAvailableNames next.dictionary.values next.dictionary.keys seeds=
      pesFreshName state.used candidate::
        pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds := by
  dsimp only
  let eqname := pesFreshName state.used candidate
  let next := pesSplitEqualityDictionary state.dictionary C limit state.used candidate
  have hf := current_pes_fresh_unused state.used candidate
  have hn : eqname∉state.dictionary.keys := fun hm => hf (hk _ hm)
  have hkeys : next.keys=state.dictionary.keys++[eqname] :=
    current_pes_tagged_insert_fresh_keys _ _ _ hn
  have hm : ∀ key∈state.dictionary.keys, next.values key=state.dictionary.values key := by
    intro key hkey
    apply current_pes_tagged_insert_frame
    intro he
    have hu : pesFreshName state.used candidate∈state.used := he ▸ hk key hkey
    exact hf hu
  have hc : pesTaggedAvailableNames next.values (state.dictionary.keys++[eqname]) seeds=
      eqname::pesTaggedAvailableNames next.values state.dictionary.keys seeds := by
    unfold pesTaggedAvailableNames
    rw [List.foldl_append]
    have hl : next.values eqname=some (pesSplitEqualityPayload C limit) :=
      current_pes_tagged_insert_lookup state.dictionary eqname _
    simp only [List.foldl_cons,List.foldl_nil,hl]
    simp [pesSplitEqualityPayload,pesTaggedRecognized]
  change pesTaggedAvailableNames next.values next.keys seeds=_
  rw [hkeys,hc,current_pes_tagged_available_names_congr _ _ _ _ hm]

def pesLiteralNfCall (C : List (Bool × String))
    (candidates : Fin (pesProducerWidth C.length) → String) : PesTaggedCall :=
  ⟨C.length,(fun i => (C[i]).1),(fun i => (C[i]).2),candidates⟩

theorem current_pes_literal_nf_available (state : PesTaggedCallerState) (seeds : List String)
    (C : List (Bool × String)) (candidates : Fin (pesProducerWidth C.length) → String)
    (hi : ∀ p∈C, p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds) :
    PesTaggedCallAvailable state seeds (pesLiteralNfCall C candidates) := by
  intro i
  exact hi C[i] (List.getElem_mem i.isLt)

theorem current_pes_literal_split_nf_available (state : PesTaggedCallerState) (seeds : List String)
    (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (candidates : Fin (pesProducerWidth ((C.take (limit-1)).length+1)) → String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ p∈C, p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds) :
    let eqname := pesFreshName state.used candidate
    let row := (true,eqname)::C.take (limit-1)
    let next := pesLiteralCallerStep state (.equality C limit candidate)
    PesTaggedCallAvailable next seeds (pesLiteralNfCall row candidates) := by
  dsimp only
  apply current_pes_literal_nf_available
  intro p hp
  rw [current_pes_literal_equality_cursor state seeds C limit candidate h.keysReserved]
  rcases List.mem_cons.mp hp with he | old
  · subst p;exact List.mem_cons_self
  · exact List.mem_cons.mpr (Or.inr (hi p (List.mem_of_mem_take old)))

def pesLiteralSplitPair (state : PesTaggedCallerState) (C : List (Bool × String)) (limit : Nat)
    (candidate : String) (candidates : Fin (pesProducerWidth ((C.take (limit-1)).length+1)) → String) :
    List PesLiteralCallerOperation :=
  [.equality C limit candidate,
    .nf (pesLiteralNfCall ((true,pesFreshName state.used candidate)::C.take (limit-1)) candidates)]

theorem current_pes_literal_split_pair_available (state : PesTaggedCallerState) (seeds : List String)
    (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (candidates : Fin (pesProducerWidth ((C.take (limit-1)).length+1)) → String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ p∈C, p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds) :
    PesLiteralCallerOperationsAvailable seeds state (pesLiteralSplitPair state C limit candidate candidates) := by
  refine ⟨?_,current_pes_literal_split_nf_available state seeds C limit candidate candidates h hi,by trivial⟩
  intro p hp
  exact hi p (List.mem_of_mem_take hp)

theorem current_pes_literal_split_pair_counter (state : PesTaggedCallerState)
    (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (candidates : Fin (pesProducerWidth ((C.take (limit-1)).length+1)) → String) :
    (pesLiteralCallerRun state (pesLiteralSplitPair state C limit candidate candidates)).counter=
      state.counter+1+(pesProducerWidth ((C.take (limit-1)).length+1) : Int) := by
  rw [current_pes_literal_run_counter]
  simp [pesLiteralSplitPair,pesLiteralCallerCounterDelta,pesLiteralNfCall,Int.add_assoc]

theorem current_pes_literal_step_cursor_mono (state : PesTaggedCallerState) (seeds : List String)
    (op : PesLiteralCallerOperation) (h : PesTaggedReady state.dictionary seeds state.used) :
    ∀ name∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds,
      name∈pesTaggedAvailableNames (pesLiteralCallerStep state op).dictionary.values
        (pesLiteralCallerStep state op).dictionary.keys seeds := by
  cases op with
  | equality C limit candidate =>
    intro name hn
    rw [current_pes_literal_equality_cursor state seeds C limit candidate h.keysReserved]
    exact List.mem_cons.mpr (Or.inr hn)
  | nf call =>
    let next := pesTaggedFreshDictionary state.dictionary state.used call.candidates call.flags call.wires
    have hk : next.keys=state.dictionary.keys++List.ofFn (pesFreshAuxLabels state.used call.candidates) :=
      current_pes_tagged_allocated_insert_keys (List.ofFn (fun i => (call.flags i,call.wires i)))
        (pesProducerReturnedSet call.arity) state.used call.candidates state.dictionary h.keysReserved
    have hv : next.values=pesTaggedFresh (List.ofFn (fun i => (call.flags i,call.wires i)))
        (pesProducerReturnedSet call.arity) (pesFreshAuxLabels state.used call.candidates) state.dictionary.values :=
      current_pes_tagged_allocated_insert_values _ _ _ _
    have hm : ∀ key∈state.dictionary.keys, next.values key=state.dictionary.values key := by
      intro key hkey
      rw [hv]
      exact current_pes_tagged_fresh_reserved_frame _ _ state.used call.candidates _ key (h.keysReserved key hkey)
    intro name hn
    change name∈pesTaggedAvailableNames next.values next.keys seeds
    rw [hk]
    have hold : name∈pesTaggedAvailableNames next.values state.dictionary.keys seeds := by
      rw [current_pes_tagged_available_names_congr _ _ _ _ hm]
      exact hn
    change name∈(state.dictionary.keys++List.ofFn (pesFreshAuxLabels state.used call.candidates)).foldl _ seeds
    rw [List.foldl_append]
    exact current_pes_tagged_available_names_mono next.values _ _ name hold

theorem current_pes_literal_split_residual_available (state : PesTaggedCallerState) (seeds : List String)
    (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (candidates : Fin (pesProducerWidth ((C.take (limit-1)).length+1)) → String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ p∈C, p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds) :
    let final := pesLiteralCallerRun state (pesLiteralSplitPair state C limit candidate candidates)
    ∀ p∈C.drop (limit-1)++[(false,pesFreshName state.used candidate)],
      p.2∈pesTaggedAvailableNames final.dictionary.values final.dictionary.keys seeds := by
  let eqOp := PesLiteralCallerOperation.equality C limit candidate
  let middle := pesLiteralCallerStep state eqOp
  have ha : PesLiteralCallerAvailable seeds state eqOp := fun p hp => hi p (List.mem_of_mem_take hp)
  have hr := current_pes_literal_step_ready state seeds eqOp h ha
  dsimp only
  intro p hp
  change p.2∈pesTaggedAvailableNames
    (pesLiteralCallerStep middle (.nf (pesLiteralNfCall ((true,pesFreshName state.used candidate)::C.take (limit-1)) candidates))).dictionary.values
    (pesLiteralCallerStep middle (.nf (pesLiteralNfCall ((true,pesFreshName state.used candidate)::C.take (limit-1)) candidates))).dictionary.keys seeds
  apply current_pes_literal_step_cursor_mono middle seeds _ hr
  rw [current_pes_literal_equality_cursor state seeds C limit candidate h.keysReserved]
  rcases List.mem_append.mp hp with old | equality
  · exact List.mem_cons.mpr (Or.inr (hi p (List.mem_of_mem_drop old)))
  · have he : p=(false,pesFreshName state.used candidate) := by simpa using equality
    subst p
    exact List.mem_cons_self

end CryptoQUBO
