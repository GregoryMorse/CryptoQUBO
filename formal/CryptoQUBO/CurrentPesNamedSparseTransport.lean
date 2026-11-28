module
public import CryptoQUBO.CurrentPesSparseTrace
public import CryptoQUBO.CurrentPesFreshNamesDraft
public import Mathlib.Data.Finset.Sort
public import Mathlib.Data.String.Basic
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesNamedSparseKey {α : Type} [LinearOrder α] (a b : α) : α × α :=
  if a ≤ b then (a,b) else (b,a)

def pesNamedSparseAdd {α : Type} [LinearOrder α] (store : (α × α) → Option Int)
    (a b : α) (value : Int) : (α × α) → Option Int :=
  let key := pesNamedSparseKey a b
  let total := (store key).getD 0 + value
  Function.update store key (if total = 0 then none else some total)

def pesNamedSparsePullback {α : Type} {N : Nat} (names : Fin N → α)
    (store : (α × α) → Option Int) : PesSparseStore N :=
  fun key => store (names key.1, names key.2)

theorem current_pes_named_key_transport {α : Type} [LinearOrder α] {N : Nat}
    (names : Fin N ↪o α) (i j : Fin N) :
    pesNamedSparseKey (names i) (names j) =
      (names (pesSparseKey i j).1, names (pesSparseKey i j).2) := by
  by_cases h : i ≤ j <;> simp [pesNamedSparseKey, pesSparseKey, h, names.le_iff_le]

theorem current_pes_named_pair_injective {α : Type} {N : Nat}
    (names : Fin N → α) (hn : Function.Injective names) :
    Function.Injective (fun key : Fin N × Fin N => (names key.1, names key.2)) := by
  intro key other h
  exact Prod.ext (hn (Prod.mk.inj h).1) (hn (Prod.mk.inj h).2)

theorem current_pes_named_add_transport {α : Type} [LinearOrder α] {N : Nat}
    (names : Fin N ↪o α) (store : (α × α) → Option Int) (i j : Fin N) (v : Int) :
    pesNamedSparsePullback names (pesNamedSparseAdd store (names i) (names j) v) =
      pesSparseAdd (pesNamedSparsePullback names store) i j v := by
  funext key
  have hinj := current_pes_named_pair_injective (fun i => names i) names.injective
  have he : (names key.1, names key.2) =
      (names (pesSparseKey i j).1, names (pesSparseKey i j).2) ↔ key = pesSparseKey i j := hinj.eq_iff
  simp only [pesNamedSparsePullback, pesNamedSparseAdd, current_pes_named_key_transport,
    pesSparseAdd]
  by_cases hk : key = pesSparseKey i j
  · subst key
    simp only [Function.update_apply, pesNamedSparsePullback, ↓reduceIte]
    split_ifs <;> simp_all
  · simp [Function.update_apply, he, hk, pesNamedSparsePullback]

theorem current_pes_named_add_frame {α : Type} [LinearOrder α] {N : Nat}
    (names : Fin N ↪o α) (store : (α × α) → Option Int) (i j : Fin N) (v : Int)
    (key : α × α) (h : key ≠ pesNamedSparseKey (names i) (names j)) :
    pesNamedSparseAdd store (names i) (names j) v key = store key := by
  simp [pesNamedSparseAdd, h]

structure PesNamedSparseState (α : Type) where
  offset : Int
  entries : (α × α) → Option Int

def pesNamedStatePullback {α : Type} {N : Nat} (names : Fin N → α)
    (state : PesNamedSparseState α) : PesSparseState N :=
  ⟨state.offset, pesNamedSparsePullback names state.entries⟩

def pesNamedEmitTerm {α : Type} [LinearOrder α] {N : Nat} (names : Fin N → α)
    (state : PesNamedSparseState α) : QTerm N → PesNamedSparseState α
  | .constant v => ⟨state.offset+v, state.entries⟩
  | .linear v i => ⟨state.offset, pesNamedSparseAdd state.entries (names i) (names i) v⟩
  | .product v i j => ⟨state.offset, pesNamedSparseAdd state.entries (names i) (names j) v⟩

def pesNamedEmit {α : Type} [LinearOrder α] {N : Nat} (names : Fin N → α)
    (state : PesNamedSparseState α) (events : List (QTerm N)) : PesNamedSparseState α :=
  events.foldl (pesNamedEmitTerm names) state

theorem current_pes_named_term_transport {α : Type} [LinearOrder α] {N : Nat}
    (names : Fin N ↪o α) (state : PesNamedSparseState α) (event : QTerm N) :
    pesNamedStatePullback names (pesNamedEmitTerm names state event) =
      pesSparseEmitTerm (pesNamedStatePullback names state) event := by
  cases event <;> simp [pesNamedStatePullback, pesNamedEmitTerm, pesSparseEmitTerm,
    current_pes_named_add_transport]

theorem current_pes_named_emit_transport {α : Type} [LinearOrder α] {N : Nat}
    (names : Fin N ↪o α) (state : PesNamedSparseState α) (events : List (QTerm N)) :
    pesNamedStatePullback names (pesNamedEmit names state events) =
      pesSparseEmit (pesNamedStatePullback names state) events := by
  induction events generalizing state with
  | nil => rfl
  | cons event rest ih =>
    simp only [pesNamedEmit, List.foldl_cons]
    rw [show rest.foldl (pesNamedEmitTerm names) (pesNamedEmitTerm names state event) =
      pesNamedEmit names (pesNamedEmitTerm names state event) rest from rfl, ih,
      current_pes_named_term_transport]
    rfl

def pesNamedFiniteEnergy {α : Type} {N : Nat} (names : Fin N → α)
    (state : PesNamedSparseState α) (x : α → Bool) : Int :=
  state.offset + ∑ key : Fin N × Fin N,
    (state.entries (names key.1, names key.2)).getD 0 * bit (x (names key.1)) * bit (x (names key.2))

theorem current_pes_named_energy_pullback {α : Type} {N : Nat} (names : Fin N → α)
    (state : PesNamedSparseState α) (x : α → Bool) :
    pesNamedFiniteEnergy names state x =
      pesSparseStateEnergy (pesNamedStatePullback names state) (fun i => x (names i)) := by
  rfl

theorem current_pes_named_emission_energy {α : Type} [LinearOrder α] {n m N : Nat}
    (names : Fin N ↪o α) (state : PesNamedSparseState α) (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (x : α → Bool) :
    pesNamedFiniteEnergy names (pesNamedEmit names state (pesEmissionTerms c flags inputs aux)) x =
      pesNamedFiniteEnergy names state x +
        pesEmissionPolynomial c (fun i => Bool.xor (x (names (inputs i))) (flags i))
          (fun j => x (names (aux j))) := by
  rw [current_pes_named_energy_pullback, current_pes_named_emit_transport]
  exact current_pes_sparse_nf_source_energy c flags inputs aux (pesNamedStatePullback names state) _

noncomputable def pesSortedPhysicalNames {α : Type} [LinearOrder α] (labels : Finset α) :
    Fin labels.card ↪o α := labels.orderEmbOfFin rfl

theorem current_pes_sorted_physical_names_injective {α : Type} [LinearOrder α]
    (labels : Finset α) : Function.Injective (pesSortedPhysicalNames labels) := by
  exact (pesSortedPhysicalNames labels).injective

noncomputable def pesPhysicalNameIndex {α : Type} [LinearOrder α] (labels : Finset α)
    (name : α) (h : name ∈ labels) : Fin labels.card :=
  (labels.orderIsoOfFin rfl).symm ⟨name,h⟩

theorem current_pes_physical_name_index {α : Type} [LinearOrder α] (labels : Finset α)
    (name : α) (h : name ∈ labels) :
    pesSortedPhysicalNames labels (pesPhysicalNameIndex labels name h) = name := by
  change ((labels.orderIsoOfFin rfl) ((labels.orderIsoOfFin rfl).symm ⟨name,h⟩)).val = name
  simp

theorem current_pes_named_term_frame {α : Type} [LinearOrder α] {N : Nat}
    (names : Fin N → α) (state : PesNamedSparseState α) (event : QTerm N)
    (key : α × α) (h : ∀ i j, key ≠ pesNamedSparseKey (names i) (names j)) :
    (pesNamedEmitTerm names state event).entries key = state.entries key := by
  cases event <;> simp [pesNamedEmitTerm, pesNamedSparseAdd, h]

theorem current_pes_named_emit_frame {α : Type} [LinearOrder α] {N : Nat}
    (names : Fin N → α) (state : PesNamedSparseState α) (events : List (QTerm N))
    (key : α × α) (h : ∀ i j, key ≠ pesNamedSparseKey (names i) (names j)) :
    (pesNamedEmit names state events).entries key = state.entries key := by
  induction events generalizing state with
  | nil => rfl
  | cons event rest ih =>
    simp only [pesNamedEmit, List.foldl_cons]
    rw [show rest.foldl (pesNamedEmitTerm names) (pesNamedEmitTerm names state event) =
      pesNamedEmit names (pesNamedEmitTerm names state event) rest from rfl, ih,
      current_pes_named_term_frame names state event key h]

def pesFreshOutputNameSet {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) : Finset String :=
  (used ++ pesFreshNameBlock used (List.ofFn candidates)).toFinset

theorem current_pes_fresh_output_names_cover_used {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (name : String) (hn : name ∈ used) :
    name ∈ pesFreshOutputNameSet used candidates := by
  simp [pesFreshOutputNameSet, hn]

theorem current_pes_fresh_output_names_cover_aux {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (j : Fin (pesProducerWidth (k+1))) :
    pesFreshAuxLabels used candidates j ∈ pesFreshOutputNameSet used candidates := by
  simp only [pesFreshOutputNameSet, List.mem_toFinset, List.mem_append]
  right
  exact List.get_mem _ _

noncomputable def pesFreshOutputInputIndices {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (inputs : Fin k → String)
    (hi : ∀ i, inputs i ∈ used) : Fin k → Fin (pesFreshOutputNameSet used candidates).card :=
  fun i => pesPhysicalNameIndex _ (inputs i) (current_pes_fresh_output_names_cover_used used candidates _ (hi i))

noncomputable def pesFreshOutputAuxIndices {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) :
    Fin (pesProducerWidth (k+1)) → Fin (pesFreshOutputNameSet used candidates).card :=
  fun j => pesPhysicalNameIndex _ (pesFreshAuxLabels used candidates j)
    (current_pes_fresh_output_names_cover_aux used candidates j)

theorem current_pes_named_fresh_output_increment {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (inputs : Fin k → String)
    (output : String) (isXor : Bool) (hi : ∀ i, inputs i ∈ used) (ho : output ∈ used)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    let labels := pesFreshOutputNameSet used candidates
    let names := pesSortedPhysicalNames labels
    let inputIndices := pesFreshOutputInputIndices used candidates inputs hi
    let outputIndex := pesPhysicalNameIndex labels output
      (current_pes_fresh_output_names_cover_used used candidates output ho)
    let auxIndices := pesFreshOutputAuxIndices used candidates
    pesNamedFiniteEnergy names (pesNamedEmit names initial
      (pesEmissionTerms (pesProducerActualCoefficients (k+1)) (pesCallerOutputFlags k isXor)
        (pesCallerOutputWires inputIndices outputIndex) auxIndices)) x =
      pesNamedFiniteEnergy names initial x +
        pesFreshNamedOutputEnergy used candidates inputs output isXor x := by
  dsimp only
  rw [current_pes_named_emission_energy]
  rw [current_pes_actual_polynomial_population (k+1) (by omega)]
  rw [current_pes_caller_output_signed_row isXor
    (pesFreshOutputInputIndices used candidates inputs hi)
    (pesPhysicalNameIndex (pesFreshOutputNameSet used candidates) output
      (current_pes_fresh_output_names_cover_used used candidates output ho))
    (fun i => x (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates) i))]
  simp only [pesFreshOutputInputIndices, pesFreshOutputAuxIndices,
    current_pes_physical_name_index, pesFreshNamedOutputEnergy]


theorem current_pes_named_initial_energy_frame {N : Nat} (names : Fin N → String)
    (initial : PesNamedSparseState String) (used : List String) (x original : String → Bool)
    (hs : ∀ a b, (initial.entries (a,b)).getD 0 ≠ 0 → a ∈ used ∧ b ∈ used)
    (hx : ∀ name ∈ used, x name = original name) :
    pesNamedFiniteEnergy names initial x = pesNamedFiniteEnergy names initial original := by
  unfold pesNamedFiniteEnergy
  congr 1
  apply Finset.sum_congr rfl
  intro key _
  by_cases hz : (initial.entries (names key.1, names key.2)).getD 0 = 0
  · simp [hz]
  · obtain ⟨ha,hb⟩ := hs _ _ hz
    rw [hx _ ha, hx _ hb]

noncomputable def pesNamedFreshOutputState {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (inputs : Fin k → String)
    (output : String) (isXor : Bool) (hi : ∀ i, inputs i ∈ used) (ho : output ∈ used)
    (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  pesNamedEmit (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) initial
    (pesEmissionTerms (pesProducerActualCoefficients (k+1)) (pesCallerOutputFlags k isXor)
      (pesCallerOutputWires (pesFreshOutputInputIndices used candidates inputs hi)
        (pesPhysicalNameIndex _ output (current_pes_fresh_output_names_cover_used used candidates output ho)))
      (pesFreshOutputAuxIndices used candidates))

theorem current_pes_named_fresh_output_projected_zero_set {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (inputs : Fin k → String)
    (output : String) (isXor : Bool) (hi : ∀ i, inputs i ∈ used) (ho : output ∈ used)
    (initial : PesNamedSparseState String) (original : String → Bool)
    (hs : ∀ a b, (initial.entries (a,b)).getD 0 ≠ 0 → a ∈ used ∧ b ∈ used) :
    (∃ x : String → Bool, (∀ name ∈ used, x name = original name) ∧
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates))
        (pesNamedFreshOutputState used candidates inputs output isXor hi ho initial) x =
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) initial original) ↔
      pesCallerOutputRelation isXor (fun i => original (inputs i)) (original output) := by
  rw [← current_pes_fresh_named_output_zero_set used candidates inputs output isXor original hi ho]
  apply exists_congr
  intro x
  constructor
  · rintro ⟨hx,he⟩
    refine ⟨hx,?_⟩
    change pesNamedFiniteEnergy _ (pesNamedEmit _ initial _) x = _ at he
    rw [current_pes_named_fresh_output_increment used candidates inputs output isXor hi ho initial x,
      current_pes_named_initial_energy_frame _ initial used x original hs hx] at he
    omega
  · rintro ⟨hx,hz⟩
    refine ⟨hx,?_⟩
    change pesNamedFiniteEnergy _ (pesNamedEmit _ initial _) x = _
    rw [current_pes_named_fresh_output_increment used candidates inputs output isXor hi ho initial x,
      current_pes_named_initial_energy_frame _ initial used x original hs hx, hz, add_zero]

end CryptoQUBO
