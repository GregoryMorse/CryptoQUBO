module
public import CryptoQUBO.CurrentPesSignedEmitter
public import CryptoQUBO.CurrentPesCallerReservation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesAvailableSignedCount : List (Bool × String) → (String → Option Bool) → Option Nat
  | [],_ => some 0
  | literal::rest,sol => do
    let b ← sol literal.2
    let count ← pesAvailableSignedCount rest sol
    pure ((if literal.1 then 1-natBit b else natBit b)+count)

theorem current_pes_available_count_literal (C : List (Bool × String))
    (sol : String → Option Bool) (original : String → Bool)
    (h : ∀ literal ∈ C, sol literal.2=some (original literal.2)) :
    pesAvailableSignedCount C sol=some (pesCallerSignedCount C original) := by
  induction C with
  | nil => rfl
  | cons v rest ih =>
    simp only [pesAvailableSignedCount,h v (by simp),Option.bind_some]
    rw [ih (fun p hp => h p (by simp [hp]))]
    rfl

noncomputable def pesAvailableCountValue (value : PesCallerCountMetadata)
    (sol : String → Option Bool) : Option Bool :=
  (pesAvailableSignedCount value.literals sol).map (fun count => decide (count ∈ value.counts))

theorem current_pes_available_count_reconstruct (value : PesCallerCountMetadata)
    (sol : String → Option Bool) (original : String → Bool)
    (h : ∀ literal ∈ value.literals, sol literal.2=some (original literal.2)) :
    pesAvailableCountValue value sol=some (pesCallerCountReconstruct value original) := by
  rw [pesAvailableCountValue,current_pes_available_count_literal value.literals sol original h]
  rfl

noncomputable def pesAvailableCountStep {α : Type}
    (metadata : String → Option (Sum α PesCallerCountMetadata))
    (sol : String → Option Bool) (key : String) : Option (String → Option Bool) :=
  match metadata key with
  | some (.inr value) => if value.tag=1 then
      (pesAvailableCountValue value sol).map (fun b => Function.update sol key (some b)) else none
  | _ => none

theorem current_pes_available_step_literal {α : Type}
    (metadata : String → Option (Sum α PesCallerCountMetadata))
    (sol : String → Option Bool) (key : String) (value : PesCallerCountMetadata)
    (hm : metadata key=some (.inr value)) (ht : value.tag=1)
    (original : String → Bool)
    (h : ∀ literal ∈ value.literals, sol literal.2=some (original literal.2)) :
    pesAvailableCountStep metadata sol key =
      some (Function.update sol key (some (pesCallerCountReconstruct value original))) := by
  simp only [pesAvailableCountStep,hm,ht,↓reduceIte,
    current_pes_available_count_reconstruct value sol original h,Option.map_some]

noncomputable def pesAvailableCountRun {α : Type}
    (metadata : String → Option (Sum α PesCallerCountMetadata)) :
    List String → (String → Option Bool) → Option (String → Option Bool)
  | [],sol => some sol
  | key::rest,sol => (pesAvailableCountStep metadata sol key).bind (pesAvailableCountRun metadata rest)

def pesReconstructedWrites (keys : List String) (values : String → Bool)
    (sol : String → Option Bool) : String → Option Bool :=
  keys.foldl (fun state key => Function.update state key (some (values key))) sol

theorem current_pes_reconstructed_writes_lookup (keys : List String) (values : String → Bool)
    (sol : String → Option Bool) (key : String) :
    pesReconstructedWrites keys values sol key = if key ∈ keys then some (values key) else sol key := by
  induction keys generalizing sol with
  | nil => simp [pesReconstructedWrites]
  | cons first rest ih =>
    unfold pesReconstructedWrites
    rw [List.foldl_cons]
    change pesReconstructedWrites rest values (Function.update sol first (some (values first))) key = _
    rw [ih]
    by_cases hr : key ∈ rest
    · simp [hr]
    · by_cases he : key=first <;> simp [hr,he,Function.update_apply]

theorem current_pes_available_run_exact {α : Type}
    (metadata : String → Option (Sum α PesCallerCountMetadata))
    (keys used : List String) (values original : String → Bool) (sol : String → Option Bool)
    (hs : ∀ name ∈ used, sol name=some (original name))
    (hf : ∀ key ∈ keys, key ∉ used)
    (hm : ∀ key ∈ keys, ∃ value, metadata key=some (.inr value) ∧ value.tag=1 ∧
      (∀ literal ∈ value.literals, literal.2 ∈ used) ∧ pesCallerCountReconstruct value original=values key) :
    pesAvailableCountRun metadata keys sol=some (pesReconstructedWrites keys values sol) := by
  induction keys generalizing sol with
  | nil => rfl
  | cons key rest ih =>
    obtain ⟨value,hlookup,htag,hliterals,hvalue⟩ := hm key (by simp)
    have he := current_pes_available_step_literal metadata sol key value hlookup htag original
      (fun p hp => hs p.2 (hliterals p hp))
    rw [hvalue] at he
    simp only [pesAvailableCountRun,he,Option.bind_some]
    have hnext : ∀ name ∈ used, (Function.update sol key (some (values key))) name=some (original name) := by
      intro name hn
      have hne : name≠key := by intro h; subst name; exact hf key (by simp) hn
      simp [Function.update_apply,hne,hs name hn]
    rw [ih _ hnext (fun a ha => hf a (by simp [ha])) (fun a ha => hm a (by simp [ha]))]
    rfl

theorem current_pes_caller_signed_inputs_reserved {N n : Nat}
    (graph : Fin N → PesReservationObject N) (bqmRoot submapRoot rowRoot : Fin N)
    (initialUsed : Finset String) (flags : Assignment n) (wires : Fin n → String)
    (hrow : PesCallerSignedRowGraph graph rowRoot (List.ofFn (fun i => (flags i,wires i)))) :
    ∀ i, wires i ∈ pesCallerReservedNames graph bqmRoot submapRoot rowRoot initialUsed := by
  intro i
  simp only [pesCallerReservedNames,Finset.mem_toList]
  apply current_pes_caller_signed_row_reserved graph _ initialUsed rowRoot _ (by simp) hrow (flags i)
  exact List.mem_ofFn.mpr ⟨i,rfl⟩

theorem current_pes_fresh_available_run_exact {α : Type} {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (hw : ∀ i, wires i ∈ used)
    (metadata : String → Option (Sum α PesCallerCountMetadata)) (sol : String → Option Bool)
    (hs : ∀ name ∈ used, sol name=some (original name)) :
    pesAvailableCountRun
      (pesFreshMetadata (List.ofFn (fun i => (flags i,wires i))) (pesProducerReturnedSet n)
        (pesFreshAuxLabels used candidates) metadata)
      (List.ofFn (pesFreshAuxLabels used candidates)) sol =
    some (pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
      (pesFreshReconstructionExtension used candidates flags wires original) sol) := by
  apply current_pes_available_run_exact _ _ used _ original sol hs
  · intro key hk
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hk
    exact current_pes_fresh_aux_disjoint used candidates j
  · intro key hk
    obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hk
    refine ⟨⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩,
      current_pes_fresh_metadata_allocated_lookup _ _ used candidates metadata j,rfl,?_,?_⟩
    · intro p hp
      obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hp
      exact hw i
    · exact (current_pes_fresh_reconstruction_aux used candidates flags wires original j).symm

theorem current_pes_fresh_reconstructed_writes_used {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (sol : String → Option Bool)
    (name : String) (hn : name ∈ used) :
    pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
      (pesFreshReconstructionExtension used candidates flags wires original) sol name = sol name := by
  rw [current_pes_reconstructed_writes_lookup]
  have h : name ∉ List.ofFn (pesFreshAuxLabels used candidates) := by
    intro hm
    obtain ⟨j,hj⟩ := List.mem_ofFn.mp hm
    exact current_pes_fresh_aux_disjoint used candidates j (hj ▸ hn)
  simp [h]

theorem current_pes_fresh_reconstructed_writes_aux {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (sol : String → Option Bool)
    (j : Fin (pesProducerWidth n)) :
    pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
      (pesFreshReconstructionExtension used candidates flags wires original) sol
        (pesFreshAuxLabels used candidates j) =
      some (pesCallerCountReconstruct ⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩ original) := by
  rw [current_pes_reconstructed_writes_lookup]
  simp only [List.mem_ofFn.mpr ⟨j,rfl⟩,↓reduceIte,current_pes_fresh_reconstruction_aux]

theorem current_pes_available_count_domain (C : List (Bool × String)) (sol : String → Option Bool) :
    (pesAvailableSignedCount C sol).isSome=true ↔ ∀ literal ∈ C, (sol literal.2).isSome=true := by
  induction C with
  | nil => simp [pesAvailableSignedCount]
  | cons v rest ih =>
    cases hv : sol v.2 <;> cases hr : pesAvailableSignedCount rest sol <;>
      simp_all [pesAvailableSignedCount]

theorem current_pes_reconstructed_writes_permutation (keys other : List String)
    (h : keys.Perm other) (values : String → Bool) (sol : String → Option Bool) :
    pesReconstructedWrites keys values sol=pesReconstructedWrites other values sol := by
  funext key
  rw [current_pes_reconstructed_writes_lookup,current_pes_reconstructed_writes_lookup]
  simp only [h.mem_iff]

noncomputable def pesFreshOrderedSolution {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (sol : String → Option Bool) : String → Option Bool :=
  pesReconstructedWrites (List.ofFn (pesFreshAuxLabels used candidates))
    (pesFreshReconstructionExtension used candidates flags wires original) sol

noncomputable def pesFreshOrderedDecoded {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (sol : String → Option Bool) : String → Bool :=
  fun name => (pesFreshOrderedSolution used candidates flags wires original sol name).getD (original name)

theorem current_pes_ordered_decoded_used {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (sol : String → Option Bool)
    (hs : ∀ name ∈ used, sol name=some (original name)) (name : String) (hn : name ∈ used) :
    pesFreshOrderedDecoded used candidates flags wires original sol name=original name := by
  simp only [pesFreshOrderedDecoded,pesFreshOrderedSolution,
    current_pes_fresh_reconstructed_writes_used used candidates flags wires original sol name hn,hs name hn,Option.getD_some]

theorem current_pes_ordered_decoded_aux {n : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (sol : String → Option Bool)
    (j : Fin (pesProducerWidth n)) :
    pesFreshOrderedDecoded used candidates flags wires original sol (pesFreshAuxLabels used candidates j)=
      pesCallerCountReconstruct ⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet n j⟩ original := by
  simp only [pesFreshOrderedDecoded,pesFreshOrderedSolution,
    current_pes_fresh_reconstructed_writes_aux,Option.getD_some]

theorem current_pes_ordered_reconstruction_zero {n : Nat} (hn : 1≤n) (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (sol : String → Option Bool)
    (hw : ∀ i, wires i ∈ used) (hs : ∀ name ∈ used, sol name=some (original name))
    (ho : population n (fun i => Bool.xor (original (wires i)) (flags i))%2=1) :
    let decoded := pesFreshOrderedDecoded used candidates flags wires original sol
    pesProducerActualEnergy n (population n (fun i => Bool.xor (decoded (wires i)) (flags i)))
      (fun j => decoded (pesFreshAuxLabels used candidates j))=0 := by
  dsimp only
  simp only [current_pes_ordered_decoded_used used candidates flags wires original sol hs _ (hw _),
    current_pes_ordered_decoded_aux]
  exact current_pes_reconstruction_zero_root hn flags wires original ho

theorem current_pes_ordered_reconstruction_named_energy {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (original : String → Bool) (sol : String → Option Bool)
    (hw : ∀ i, wires i ∈ used) (hs : ∀ name ∈ used, sol name=some (original name))
    (initial : PesNamedSparseState String)
    (hb : ∀ a b, (initial.entries (a,b)).getD 0 ≠ 0 → a ∈ used ∧ b ∈ used)
    (ho : population (k+1) (fun i => Bool.xor (original (wires i)) (flags i))%2=1) :
    let decoded := pesFreshOrderedDecoded used candidates flags wires original sol
    pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates))
      (pesFreshSignedSparseState used candidates flags wires hw initial) decoded =
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) initial original := by
  dsimp only
  rw [current_pes_signed_emitter_energy_increment,
    current_pes_named_initial_energy_frame _ initial used _ original hb
      (fun name hm => current_pes_ordered_decoded_used used candidates flags wires original sol hs name hm),
    current_pes_ordered_reconstruction_zero (by omega) used candidates flags wires original sol hw hs ho,add_zero]

theorem current_pes_reserved_signed_joint_zero_set {α : Type} {N k : Nat}
    (graph : Fin N → PesReservationObject N) (bqmRoot submapRoot rowRoot : Fin N)
    (initialUsed : Finset String) (records : List ((String × String) × Int)) (priorOffset counter : Int)
    (flags : Assignment (k+1)) (wires : Fin (k+1) → String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (original : String → Bool)
    (metadata : String → Option (Sum α PesCallerCountMetadata))
    (hbqm : PesCallerBqmGraph graph bqmRoot records)
    (hrow : PesCallerSignedRowGraph graph rowRoot (List.ofFn (fun i => (flags i,wires i)))) :
    let used := pesCallerReservedNames graph bqmRoot submapRoot rowRoot initialUsed
    let hw := current_pes_caller_signed_inputs_reserved graph bqmRoot submapRoot rowRoot initialUsed flags wires hrow
    let initial := pesCallerRecordState priorOffset records
    let result := pesFreshSignedEmitterResult used candidates flags wires hw initial counter metadata
    (∃ x : String → Bool, (∀ name ∈ used, x name=original name) ∧
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) result.1 x =
        pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) initial original ∧
      result.2.2=counter+(pesProducerWidth (k+1) : Int) ∧
      ∀ j, ∃ value, result.2.1 (pesFreshAuxLabels used candidates j)=some (.inr value) ∧
        value.tag=1 ∧ value.literals=List.ofFn (fun i => (flags i,wires i)) ∧
        value.counts=pesProducerReturnedSet (k+1) j ∧
        pesCallerCountReconstruct value x=x (pesFreshAuxLabels used candidates j)) ↔
      population (k+1) (fun i => Bool.xor (original (wires i)) (flags i))%2=1 := by
  dsimp only
  exact current_pes_signed_emitter_joint_zero_set _ candidates flags wires _ _ counter metadata original
    (current_pes_caller_record_support_reserved graph bqmRoot submapRoot rowRoot initialUsed records priorOffset hbqm)

theorem current_pes_ordered_reconstruction_zero_width {n : Nat} (hn : n≤2) (used : List String)
    (candidates : Fin (pesProducerWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) (sol : String → Option Bool) :
    pesFreshOrderedSolution used candidates flags wires original sol=sol := by
  have hw := (current_pes_producer_width_zero n).mpr hn
  simp [pesFreshOrderedSolution,pesReconstructedWrites,hw]

theorem current_pes_reserved_ordered_run_energy {α : Type} {N k : Nat}
    (graph : Fin N → PesReservationObject N) (bqmRoot submapRoot rowRoot : Fin N)
    (initialUsed : Finset String) (records : List ((String × String) × Int)) (priorOffset counter : Int)
    (flags : Assignment (k+1)) (wires : Fin (k+1) → String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (original : String → Bool)
    (metadata : String → Option (Sum α PesCallerCountMetadata)) (sol : String → Option Bool)
    (hbqm : PesCallerBqmGraph graph bqmRoot records)
    (hrow : PesCallerSignedRowGraph graph rowRoot (List.ofFn (fun i => (flags i,wires i))))
    (hs : ∀ name ∈ pesCallerReservedNames graph bqmRoot submapRoot rowRoot initialUsed,
      sol name=some (original name))
    (ho : population (k+1) (fun i => Bool.xor (original (wires i)) (flags i))%2=1) :
    let used := pesCallerReservedNames graph bqmRoot submapRoot rowRoot initialUsed
    let hw := current_pes_caller_signed_inputs_reserved graph bqmRoot submapRoot rowRoot initialUsed flags wires hrow
    let initial := pesCallerRecordState priorOffset records
    let result := pesFreshSignedEmitterResult used candidates flags wires hw initial counter metadata
    let final := pesFreshOrderedSolution used candidates flags wires original sol
    pesAvailableCountRun result.2.1 (List.ofFn (pesFreshAuxLabels used candidates)) sol=some final ∧
      (∀ name ∈ used, final name=sol name) ∧
      result.2.2=counter+(pesProducerWidth (k+1) : Int) ∧
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) result.1
        (fun name => (final name).getD (original name)) =
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) initial original := by
  dsimp only
  refine ⟨current_pes_fresh_available_run_exact _ candidates flags wires original
    (current_pes_caller_signed_inputs_reserved graph bqmRoot submapRoot rowRoot initialUsed flags wires hrow) metadata sol hs,?_,rfl,?_⟩
  · intro name hn
    exact current_pes_fresh_reconstructed_writes_used _ candidates flags wires original sol name hn
  · exact current_pes_ordered_reconstruction_named_energy _ candidates flags wires original sol
      (current_pes_caller_signed_inputs_reserved graph bqmRoot submapRoot rowRoot initialUsed flags wires hrow) hs _
      (current_pes_caller_record_support_reserved graph bqmRoot submapRoot rowRoot initialUsed records priorOffset hbqm) ho

end CryptoQUBO
