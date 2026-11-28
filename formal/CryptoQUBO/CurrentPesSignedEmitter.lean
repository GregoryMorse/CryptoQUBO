module
public import CryptoQUBO.CurrentPesFreshMetadata
public import CryptoQUBO.CurrentPesNamedSparseTransport
public import CryptoQUBO.CurrentPesProducerPacket
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

noncomputable def pesFreshSignedInputIndices {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (wires : Fin (k+1) → String)
    (hw : ∀ i, wires i ∈ used) : Fin (k+1) → Fin (pesFreshOutputNameSet used candidates).card :=
  fun i => pesPhysicalNameIndex _ (wires i) (current_pes_fresh_output_names_cover_used used candidates _ (hw i))

theorem current_pes_signed_emitter_input_names {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (wires : Fin (k+1) → String)
    (hw : ∀ i, wires i ∈ used) (i : Fin (k+1)) :
    pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)
      (pesFreshSignedInputIndices used candidates wires hw i) = wires i := by
  exact current_pes_physical_name_index _ _ _

noncomputable def pesFreshSignedSparseState {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (hw : ∀ i, wires i ∈ used)
    (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  pesNamedEmit (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) initial
    (pesEmissionTerms (pesProducerActualCoefficients (k+1)) flags
      (pesFreshSignedInputIndices used candidates wires hw) (pesFreshOutputAuxIndices used candidates))

theorem current_pes_signed_emitter_energy_increment {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (hw : ∀ i, wires i ∈ used)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates))
      (pesFreshSignedSparseState used candidates flags wires hw initial) x =
    pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) initial x +
      pesProducerActualEnergy (k+1) (population (k+1) (fun i => Bool.xor (x (wires i)) (flags i)))
        (fun j => x (pesFreshAuxLabels used candidates j)) := by
  unfold pesFreshSignedSparseState
  rw [current_pes_named_emission_energy,current_pes_actual_polynomial_population (k+1) (by omega)]
  simp only [current_pes_signed_emitter_input_names,pesFreshOutputAuxIndices,current_pes_physical_name_index]

theorem current_pes_signed_emitter_projected_zero_set {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (hw : ∀ i, wires i ∈ used)
    (initial : PesNamedSparseState String) (original : String → Bool)
    (hs : ∀ a b, (initial.entries (a,b)).getD 0 ≠ 0 → a ∈ used ∧ b ∈ used) :
    (∃ x : String → Bool, (∀ name ∈ used, x name=original name) ∧
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates))
        (pesFreshSignedSparseState used candidates flags wires hw initial) x =
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) initial original) ↔
    population (k+1) (fun i => Bool.xor (original (wires i)) (flags i))%2=1 := by
  rw [← current_pes_fresh_signed_projected_zero_set (by omega) used candidates flags wires original hw]
  apply exists_congr; intro x
  constructor
  · rintro ⟨hx,he⟩
    refine ⟨hx,?_⟩
    rw [current_pes_signed_emitter_energy_increment,
      current_pes_named_initial_energy_frame _ initial used x original hs hx] at he
    omega
  · rintro ⟨hx,hz⟩
    refine ⟨hx,?_⟩
    rw [current_pes_signed_emitter_energy_increment,
      current_pes_named_initial_energy_frame _ initial used x original hs hx,hz,add_zero]

noncomputable def pesFreshSignedEmitterResult {α : Type} {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (hw : ∀ i, wires i ∈ used)
    (initial : PesNamedSparseState String) (offset : Int)
    (metadata : String → Option (Sum α PesCallerCountMetadata)) :
    PesNamedSparseState String × ((String → Option (Sum α PesCallerCountMetadata)) × Int) :=
  (pesFreshSignedSparseState used candidates flags wires hw initial,
    pesFreshEmitterMetadataResult (k+1) used candidates flags wires offset metadata)

theorem current_pes_signed_emitter_result_counter {α : Type} {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (hw : ∀ i, wires i ∈ used)
    (initial : PesNamedSparseState String) (offset : Int)
    (metadata : String → Option (Sum α PesCallerCountMetadata)) :
    (pesFreshSignedEmitterResult used candidates flags wires hw initial offset metadata).2.2 =
      offset+(pesProducerWidth (k+1) : Int) := by rfl

theorem current_pes_signed_emitter_result_metadata {α : Type} {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (hw : ∀ i, wires i ∈ used)
    (initial : PesNamedSparseState String) (offset : Int)
    (metadata : String → Option (Sum α PesCallerCountMetadata)) (j : Fin (pesProducerWidth (k+1))) :
    (pesFreshSignedEmitterResult used candidates flags wires hw initial offset metadata).2.1
      (pesFreshAuxLabels used candidates j) =
      some (.inr ⟨List.ofFn (fun i => (flags i,wires i)),1,pesProducerReturnedSet (k+1) j⟩) := by
  exact current_pes_fresh_metadata_allocated_lookup _ _ used candidates metadata j

theorem current_pes_signed_emitter_result_reserved_metadata {α : Type} {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (hw : ∀ i, wires i ∈ used)
    (initial : PesNamedSparseState String) (offset : Int)
    (metadata : String → Option (Sum α PesCallerCountMetadata)) (name : String) (hn : name ∈ used) :
    (pesFreshSignedEmitterResult used candidates flags wires hw initial offset metadata).2.1 name = metadata name := by
  exact current_pes_fresh_metadata_reserved_frame _ _ used candidates metadata name hn

theorem current_pes_signed_emitter_joint_witness {α : Type} {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (hw : ∀ i, wires i ∈ used)
    (initial : PesNamedSparseState String) (offset : Int)
    (metadata : String → Option (Sum α PesCallerCountMetadata)) (original : String → Bool)
    (hs : ∀ a b, (initial.entries (a,b)).getD 0 ≠ 0 → a ∈ used ∧ b ∈ used)
    (ho : population (k+1) (fun i => Bool.xor (original (wires i)) (flags i))%2=1) :
    let result := pesFreshSignedEmitterResult used candidates flags wires hw initial offset metadata
    ∃ x : String → Bool, (∀ name ∈ used, x name=original name) ∧
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) result.1 x =
        pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) initial original ∧
      result.2.2=offset+(pesProducerWidth (k+1) : Int) ∧
      ∀ j, ∃ value, result.2.1 (pesFreshAuxLabels used candidates j)=some (.inr value) ∧
        value.tag=1 ∧ value.literals=List.ofFn (fun i => (flags i,wires i)) ∧
        value.counts=pesProducerReturnedSet (k+1) j ∧
        pesCallerCountReconstruct value x=x (pesFreshAuxLabels used candidates j) := by
  dsimp only
  obtain ⟨x,hx,hz,hcounter,hmeta⟩ := current_pes_fresh_emitter_metadata_signed_witness
    (by omega) used candidates flags wires original hw offset metadata ho
  refine ⟨x,hx,?_,hcounter,hmeta⟩
  change pesNamedFiniteEnergy _ (pesFreshSignedSparseState used candidates flags wires hw initial) x = _
  rw [current_pes_signed_emitter_energy_increment,
    current_pes_named_initial_energy_frame _ initial used x original hs hx,hz,add_zero]

theorem current_pes_signed_emitter_joint_zero_set {α : Type} {k : Nat} (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (hw : ∀ i, wires i ∈ used)
    (initial : PesNamedSparseState String) (offset : Int)
    (metadata : String → Option (Sum α PesCallerCountMetadata)) (original : String → Bool)
    (hs : ∀ a b, (initial.entries (a,b)).getD 0 ≠ 0 → a ∈ used ∧ b ∈ used) :
    let result := pesFreshSignedEmitterResult used candidates flags wires hw initial offset metadata
    (∃ x : String → Bool, (∀ name ∈ used, x name=original name) ∧
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) result.1 x =
        pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) initial original ∧
      result.2.2=offset+(pesProducerWidth (k+1) : Int) ∧
      ∀ j, ∃ value, result.2.1 (pesFreshAuxLabels used candidates j)=some (.inr value) ∧
        value.tag=1 ∧ value.literals=List.ofFn (fun i => (flags i,wires i)) ∧
        value.counts=pesProducerReturnedSet (k+1) j ∧
        pesCallerCountReconstruct value x=x (pesFreshAuxLabels used candidates j)) ↔
    population (k+1) (fun i => Bool.xor (original (wires i)) (flags i))%2=1 := by
  dsimp only
  constructor
  · rintro ⟨x,hx,he,_⟩
    exact (current_pes_signed_emitter_projected_zero_set used candidates flags wires hw initial original hs).mp ⟨x,hx,he⟩
  · exact current_pes_signed_emitter_joint_witness used candidates flags wires hw initial offset metadata original hs

theorem current_pes_signed_emitter_zero_width {α : Type} {k : Nat} (hk : k≤1) (used : List String)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (flags : Assignment (k+1))
    (wires : Fin (k+1) → String) (hw : ∀ i, wires i ∈ used)
    (initial : PesNamedSparseState String) (offset : Int)
    (metadata : String → Option (Sum α PesCallerCountMetadata)) :
    (pesFreshSignedEmitterResult used candidates flags wires hw initial offset metadata).2 = (metadata,offset) := by
  exact current_pes_fresh_emitter_zero_width (k+1) (by omega) used candidates flags wires offset metadata

end CryptoQUBO
