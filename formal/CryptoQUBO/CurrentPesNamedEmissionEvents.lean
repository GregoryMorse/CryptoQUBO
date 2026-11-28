module
public import CryptoQUBO.CurrentPesNamedSparseTransport
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Raw source updates: a constant or a coefficient and two actual labels.
-- Diagonal updates retain both labels, exactly as add_bqm receives them.
def PesNamedEmissionEvent (α : Type) : Type := Sum Int (Int × α × α)

def pesNamedEmissionEvent {α : Type} {N : Nat} (names : Fin N → α) :
    QTerm N → PesNamedEmissionEvent α
  | .constant v => .inl v
  | .linear v i => .inr (v,names i,names i)
  | .product v i j => .inr (v,names i,names j)

def pesNamedEmissionEventStep {α : Type} [LinearOrder α]
    (state : PesNamedSparseState α) : PesNamedEmissionEvent α → PesNamedSparseState α
  | .inl v => ⟨state.offset+v,state.entries⟩
  | .inr (v,a,b) => ⟨state.offset,pesNamedSparseAdd state.entries a b v⟩

def pesNamedEmissionEventRun {α : Type} [LinearOrder α] (state : PesNamedSparseState α)
    (events : List (PesNamedEmissionEvent α)) : PesNamedSparseState α :=
  events.foldl pesNamedEmissionEventStep state

theorem current_pes_named_event_step {α : Type} [LinearOrder α] {N : Nat}
    (names : Fin N → α) (state : PesNamedSparseState α) (term : QTerm N) :
    pesNamedEmissionEventStep state (pesNamedEmissionEvent names term)=
      pesNamedEmitTerm names state term := by
  cases term <;> rfl

theorem current_pes_named_events_emit {α : Type} [LinearOrder α] {N : Nat}
    (names : Fin N → α) (state : PesNamedSparseState α) (terms : List (QTerm N)) :
    pesNamedEmissionEventRun state (terms.map (pesNamedEmissionEvent names))=
      pesNamedEmit names state terms := by
  induction terms generalizing state with
  | nil => rfl
  | cons term rest ih =>
    simp only [List.map_cons,pesNamedEmissionEventRun,pesNamedEmit,List.foldl_cons,
      current_pes_named_event_step]
    exact ih _

-- The three source phases are stated directly in label space; no inverse
-- inventory map occurs in these definitions.
def pesNamedPositiveInputEvents {α : Type} {n m : Nat} (c : PesEmissionCoefficients n m)
    (inputs : Fin n → α) (aux : Fin m → α) (i : Fin n) : List (PesNamedEmissionEvent α) :=
  [.inr (c.inputLinear,inputs i,inputs i)] ++
  (List.ofFn fun j : Fin n => if i<j then [.inr (c.inputPair,inputs i,inputs j)] else []).flatten ++
  List.ofFn (fun j : Fin m => .inr (c.inputAuxiliary j,inputs i,aux j))

def pesNamedAuxiliaryEvents {α : Type} {n m : Nat} (c : PesEmissionCoefficients n m)
    (aux : Fin m → α) (i : Fin m) : List (PesNamedEmissionEvent α) :=
  [.inr (c.auxiliaryLinear i,aux i,aux i)] ++
  (List.ofFn fun j : Fin m => if i<j then [.inr (c.auxiliaryPair i j,aux i,aux j)] else []).flatten

def pesNamedNegativePairEvents {α : Type} {n m : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → α) (i j : Fin n) : List (PesNamedEmissionEvent α) :=
  if i=j then [] else
    if flags j then
      if i<j then [.inr (-c.inputPair,inputs i,inputs i),.inr (-c.inputPair,inputs j,inputs j),.inl c.inputPair]
      else []
    else [.inr (-2*c.inputPair,inputs i,inputs j),.inr (c.inputPair,inputs j,inputs j)]

def pesNamedNegativeInputEvents {α : Type} {n m : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → α) (aux : Fin m → α)
    (i : Fin n) : List (PesNamedEmissionEvent α) :=
  if flags i then
    [.inr (-2*c.inputLinear,inputs i,inputs i),.inl c.inputLinear] ++
    (List.ofFn (pesNamedNegativePairEvents c flags inputs i)).flatten ++
    (List.ofFn fun j : Fin m =>
      [.inr (-2*c.inputAuxiliary j,inputs i,aux j),.inr (c.inputAuxiliary j,aux j,aux j)]).flatten
  else []

def pesNamedEmissionEvents {α : Type} {n m : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → α) (aux : Fin m → α) : List (PesNamedEmissionEvent α) :=
  [.inl c.constant] ++
  (List.ofFn (pesNamedPositiveInputEvents c inputs aux)).flatten ++
  (List.ofFn (pesNamedAuxiliaryEvents c aux)).flatten ++
  (List.ofFn (pesNamedNegativeInputEvents c flags inputs aux)).flatten

theorem current_pes_named_positive_events {α : Type} {n m N : Nat}
    (names : Fin N → α) (c : PesEmissionCoefficients n m)
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (i : Fin n) :
    (pesEmissionPositiveInputRow c inputs aux i).map (pesNamedEmissionEvent names)=
      pesNamedPositiveInputEvents c (names ∘ inputs) (names ∘ aux) i := by
  simp [pesEmissionPositiveInputRow,pesNamedPositiveInputEvents,List.map_flatten,
    List.map_ofFn,Function.comp_def,pesNamedEmissionEvent,apply_ite,List.append_assoc] <;> rfl

theorem current_pes_named_auxiliary_events {α : Type} {n m N : Nat}
    (names : Fin N → α) (c : PesEmissionCoefficients n m)
    (aux : Fin m → Fin N) (i : Fin m) :
    (pesEmissionAuxiliaryRow c aux i).map (pesNamedEmissionEvent names)=
      pesNamedAuxiliaryEvents c (names ∘ aux) i := by
  simp [pesEmissionAuxiliaryRow,pesNamedAuxiliaryEvents,List.map_flatten,
    List.map_ofFn,Function.comp_def,pesNamedEmissionEvent,apply_ite] <;> rfl

theorem current_pes_named_negative_pair_events {α : Type} {n m N : Nat}
    (names : Fin N → α) (c : PesEmissionCoefficients n m) (flags : Assignment n)
    (inputs : Fin n → Fin N) (i j : Fin n) :
    (pesEmissionNegativePair c flags inputs i j).map (pesNamedEmissionEvent names)=
      pesNamedNegativePairEvents c flags (names ∘ inputs) i j := by
  unfold pesEmissionNegativePair pesNamedNegativePairEvents
  split_ifs <;> rfl

theorem current_pes_named_negative_input_events {α : Type} {n m N : Nat}
    (names : Fin N → α) (c : PesEmissionCoefficients n m) (flags : Assignment n)
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (i : Fin n) :
    (pesEmissionNegativeInputRow c flags inputs aux i).map (pesNamedEmissionEvent names)=
      pesNamedNegativeInputEvents c flags (names ∘ inputs) (names ∘ aux) i := by
  cases hf : flags i <;>
    simp [pesEmissionNegativeInputRow,pesNamedNegativeInputEvents,hf,List.map_flatten,
      List.map_ofFn,Function.comp_def,pesNamedEmissionEvent,
      current_pes_named_negative_pair_events,List.append_assoc] <;> rfl

theorem current_pes_named_emission_events {α : Type} {n m N : Nat}
    (names : Fin N → α) (c : PesEmissionCoefficients n m) (flags : Assignment n)
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) :
    (pesEmissionTerms c flags inputs aux).map (pesNamedEmissionEvent names)=
      pesNamedEmissionEvents c flags (names ∘ inputs) (names ∘ aux) := by
  simp [pesEmissionTerms,pesNamedEmissionEvents,List.map_flatten,List.map_ofFn,
    Function.comp_def,pesNamedEmissionEvent,current_pes_named_positive_events,
    current_pes_named_auxiliary_events,current_pes_named_negative_input_events,
    List.append_assoc] <;> rfl

theorem current_pes_named_emission_store_exact {α : Type} [LinearOrder α] {n m N : Nat}
    (names : Fin N → α) (state : PesNamedSparseState α)
    (c : PesEmissionCoefficients n m) (flags : Assignment n)
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) :
    pesNamedEmissionEventRun state
      (pesNamedEmissionEvents c flags (names ∘ inputs) (names ∘ aux))=
      pesNamedEmit names state (pesEmissionTerms c flags inputs aux) := by
  rw [←current_pes_named_emission_events,current_pes_named_events_emit]

end CryptoQUBO
