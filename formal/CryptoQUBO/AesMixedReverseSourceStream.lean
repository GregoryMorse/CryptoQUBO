module
public import CryptoQUBO.AesMixedAffineGroupExtraction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 10000
namespace CryptoQUBO

/-- Corrected v6 expansion of the actual reverse basis: accumulate ordered
output occurrences and computed atom bits, select support[0], remove ONE
occurrence, and emit MULTIXOR/MULTIXNOR with the accumulated offset. -/
def aesAffineReverseSourceOpcodes {m : Nat} (outputs : Fin 32 → String)
    (inputs : Fin m → String) (computedMasks : Fin 32 → Nat)
    (computedConstants : Fin 32 → Bool) : List CurrentAffineProjectedOpcode :=
  List.ofFn (fun i : Fin 32 =>
    let state := (currentAffineMaskSupport 32 (aesSourceMixForwardMasks i)).foldl
      (currentAffineSourceStep outputs computedMasks computedConstants) ([],0,false)
    let names := currentAffineSourceNames inputs state
    let output := names.headD ""
    .xorRow output (names.erase output) state.2.2)

/-- Every selected source support is nonempty, so no default output is used.
The ENTIRE literal opcode stream equals the accepted expanded equation system,
for arbitrary computed masks/offsets, all input widths, and all aliases. -/
theorem aes_affine_reverse_source_opcode_stream {m : Nat}
    (outputs : Fin 32 → String) (inputs : Fin m → String)
    (computedMasks : Fin 32 → Nat) (computedConstants : Fin 32 → Bool) :
    (∀ i : Fin 32,
      let state := (currentAffineMaskSupport 32 (aesSourceMixForwardMasks i)).foldl
        (currentAffineSourceStep outputs computedMasks computedConstants) ([],0,false)
      let names := currentAffineSourceNames inputs state
      names ≠ [] ∧ names.headD "" ∈ names) ∧
    ∀ value : String → Bool,
      currentAffineProjectedTruth
        (aesAffineReverseSourceOpcodes outputs inputs computedMasks computedConstants) value ↔
      currentAffineSystemTruth (currentAffineSourceExpandedRows outputs inputs computedMasks
        computedConstants aesSourceMixForwardMasks) value := by
  have positive : ∀ i : Fin 32, aesSourceMixForwardMasks i ≠ 0 := by decide +kernel
  have present (i : Fin 32) :
      let state := (currentAffineMaskSupport 32 (aesSourceMixForwardMasks i)).foldl
        (currentAffineSourceStep outputs computedMasks computedConstants) ([],0,false)
      let names := currentAffineSourceNames inputs state
      names ≠ [] ∧ names.headD "" ∈ names := by
    obtain ⟨j,member⟩ := current_affine_source_positive_mask_member 32
      (aesSourceMixForwardMasks i) (positive i) (aes_source_mix_masks_bound.1 i)
    have occurs := current_affine_source_selected_output_present outputs inputs
      computedMasks computedConstants _ j member
    dsimp only
    generalize hnames : currentAffineSourceNames inputs
      ((currentAffineMaskSupport 32 (aesSourceMixForwardMasks i)).foldl
        (currentAffineSourceStep outputs computedMasks computedConstants) ([],0,false)) = names at *
    cases names with
    | nil => simp at occurs
    | cons name rest => simp
  refine ⟨present,?_⟩
  intro value
  simp only [currentAffineProjectedTruth,aesAffineReverseSourceOpcodes,
    currentAffineSystemTruth,currentAffineSourceExpandedRows,List.mem_ofFn,
    forall_exists_index,forall_apply_eq_imp_iff]
  apply forall_congr'
  intro i
  exact current_affine_source_erase_one_relation inputs _ _ (present i).2 value

/-- This emitted stream denotes the whole cached computed packet, using the
actual reverse-basis payload. No literal inverse masks replace computed masks. -/
theorem aes_affine_reverse_source_stream_cache {m : Nat}
    (outputs : Fin 32 → String) (inputs : Fin m → String)
    (computedMasks : Fin 32 → Nat) (computedConstants : Fin 32 → Bool)
    (value : String → Bool) :
    currentAffineProjectedTruth
      (aesAffineReverseSourceOpcodes outputs inputs computedMasks computedConstants) value ↔
    (List.ofFn outputs).map value = aesAffineCompilerCacheRecipe.2.2 value
      (List.ofFn computedMasks,List.ofFn (fun i => aesPythonBoolToNat (computedConstants i)),
        aesPythonMixReverseBasisTuple,List.ofFn inputs) := by
  rw [(aes_affine_reverse_source_opcode_stream outputs inputs computedMasks computedConstants).2 value,
    current_affine_source_system_basis]
  exact (current_affine_basis_transform_correct _ _ _ aes_source_mix_reverse_basis_inverse value).trans
    (aes_affine_compiler_block_source_rows outputs inputs computedMasks computedConstants
      aesPythonMixReverseBasisTuple value).symm

/-- Exact finite extracted group DATA identifies the complete emitted stream.
One total projector acts on all groups jointly and reconstructs ONE valuation
for every actual affine log entry, while preserving every retained relation and
every outside/protected name. The shape equality is explicit data; complete
recursive caller production, ordinary-entry emission and QUBO energies are not
assumed or concluded here. The group count may be zero or four or arbitrary. -/
theorem aes_mixed_extracted_reverse_stream_complete {k : Nat} {α β : Type}
    [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (log : List (List String × AesMixedCompilerKey))
    (inputWidth : Fin k → Nat) (outputs : Fin k → Fin 32 → String)
    (inputs : (c : Fin k) → Fin (inputWidth c) → String)
    (computedMasks : Fin k → Fin 32 → Nat)
    (computedConstants : Fin k → Fin 32 → Bool)
    (shape : aesMixedAffineGroups log = List.ofFn (fun c : Fin k =>
      (List.ofFn (outputs c),(List.ofFn (computedMasks c),
        List.ofFn (fun i => aesPythonBoolToNat (computedConstants c i)),
        aesPythonMixReverseBasisTuple,List.ofFn (inputs c)))))
    (referenced protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation) :
    let before := (List.ofFn (fun c : Fin k => currentAffineSourceExpandedRows
      (outputs c) (inputs c) (computedMasks c) (computedConstants c)
      aesSourceMixForwardMasks)).flatten
    let stream := (List.ofFn (fun c : Fin k => aesAffineReverseSourceOpcodes
      (outputs c) (inputs c) (computedMasks c) (computedConstants c))).flatten
    let groups := (aesMixedAffineGroups log).map Prod.fst
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
    (∀ value : String → Bool, currentAffineProjectedTruth stream value ↔
      ∀ wires key, (wires,key) ∈ aesMixedAffineGroups log →
        wires.map value = aesAffineCompilerCacheRecipe.2.2 value key) ∧
    ∀ value : String → Bool,
      (currentAffineRetainedTruth relations value ∧
        currentAffineProjectedTruth (currentAffineProjectedReturn order preferences result.2) value) ↔
      ∃ original, (∀ name, name ∉ hidden → original name = value name) ∧
        (∀ name, name ∈ protectedNames → original name = value name) ∧
        currentAffineRetainedTruth relations original ∧
        ∀ wires key, (wires,key) ∈ aesMixedAffineGroups log →
          wires.map original = aesAffineCompilerCacheRecipe.2.2 original key := by
  have cache (value : String → Bool) :
      (∀ c : Fin k, (List.ofFn (outputs c)).map value = aesAffineCompilerCacheRecipe.2.2 value
        (List.ofFn (computedMasks c),List.ofFn (fun i => aesPythonBoolToNat (computedConstants c i)),
          aesPythonMixReverseBasisTuple,List.ofFn (inputs c))) ↔
      ∀ wires key, (wires,key) ∈ aesMixedAffineGroups log →
        wires.map value = aesAffineCompilerCacheRecipe.2.2 value key := by
    rw [shape]
    constructor
    · intro all wires key member
      obtain ⟨c,equal⟩ := List.mem_ofFn.mp member
      cases equal
      exact all c
    · intro all c
      exact all _ _ (List.mem_ofFn.mpr ⟨c,rfl⟩)
  have graph (value : String → Bool) :
      currentAffineSystemTruth
        ((List.ofFn (fun c : Fin k => currentAffineSourceExpandedRows
          (outputs c) (inputs c) (computedMasks c) (computedConstants c)
          aesSourceMixForwardMasks)).flatten) value ↔
      ∀ wires key, (wires,key) ∈ aesMixedAffineGroups log →
        wires.map value = aesAffineCompilerCacheRecipe.2.2 value key := by
    rw [← cache value]
    have one (c : Fin k) :
        currentAffineSystemTruth (currentAffineSourceExpandedRows (outputs c) (inputs c)
          (computedMasks c) (computedConstants c) aesSourceMixForwardMasks) value ↔
        (List.ofFn (outputs c)).map value = aesAffineCompilerCacheRecipe.2.2 value
          (List.ofFn (computedMasks c),List.ofFn (fun i => aesPythonBoolToNat (computedConstants c i)),
            aesPythonMixReverseBasisTuple,List.ofFn (inputs c)) :=
      ((aes_affine_reverse_source_opcode_stream (outputs c) (inputs c)
        (computedMasks c) (computedConstants c)).2 value).symm.trans
        (aes_affine_reverse_source_stream_cache (outputs c) (inputs c)
          (computedMasks c) (computedConstants c) value)
    constructor
    · intro all c
      apply (one c).mp
      intro row member
      exact all row (List.mem_flatten.mpr ⟨_,List.mem_ofFn.mpr ⟨c,rfl⟩,member⟩)
    · intro all row member
      obtain ⟨rows,inside,member⟩ := List.mem_flatten.mp member
      obtain ⟨c,rfl⟩ := List.mem_ofFn.mp inside
      exact (one c).mpr (all c) row member
  dsimp only
  constructor
  · intro value
    rw [← cache value]
    constructor
    · intro all c
      apply (aes_affine_reverse_source_stream_cache (outputs c) (inputs c)
        (computedMasks c) (computedConstants c) value).mp
      intro opcode member
      exact all opcode (List.mem_flatten.mpr ⟨_,List.mem_ofFn.mpr ⟨c,rfl⟩,member⟩)
    · intro all opcode member
      obtain ⟨opcodes,inside,member⟩ := List.mem_flatten.mp member
      obtain ⟨c,rfl⟩ := List.mem_ofFn.mp inside
      exact (aes_affine_reverse_source_stream_cache (outputs c) (inputs c)
        (computedMasks c) (computedConstants c) value).mpr (all c) opcode member
  · intro value
    have complete := current_affine_protected_projector_complete variableScore pivotScore
      order preferences ((aesMixedAffineGroups log).map Prod.fst) referenced protectedNames relations
      ((List.ofFn (fun c : Fin k => currentAffineSourceExpandedRows
        (outputs c) (inputs c) (computedMasks c) (computedConstants c)
        aesSourceMixForwardMasks)).flatten) value
    dsimp only at complete
    rw [complete]
    simp_rw [graph]

end CryptoQUBO
