module
public import CryptoQUBO.AesMixColumnsActualRunValues
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Data in the affine compiler key, including the entire computed payload.
The selected output index and mutable object identities are absent. -/
def AesAffineCompilerKey :=
  List Nat × List Nat × List (Nat × Option Nat) × List String

def aesAffineCompilerLookupKey (key : AesAffineCompilerKey) :
    Nat × (AesAffinePythonValue × List String) :=
  (23,(.tuple [aesAffinePythonNatTuple key.1, aesAffinePythonNatTuple key.2.1,
    aesAffinePythonBasisTuple key.2.2.1],key.2.2.2))

/-- Observation of the actual tag23 packet after its children have supplied
ordered wires. This does not assert that a source child trace exists. -/
def aesAffineCompilerMarkerView (marker : AesAffinePythonValue)
    (compiledInputs : List String) : Option (Int × (Nat × (AesAffinePythonValue × List String))) := do
  match marker with
  | .list _ [.integer 23,.integer selected,specification,.list _ children] =>
    if compiledInputs.length ≠ children.length then none else do
      let fields ← aesAffineValueSequence specification
      match fields with
      | [masks,constants,basis] => do
        let ms ← aesAffineValueSequence masks
        let cs ← aesAffineValueSequence constants
        let bs ← aesAffineValueSequence basis
        if ms.length ≠ cs.length ∨ ms.length ≠ bs.length then none
        else some (selected,(23,(.tuple fields,compiledInputs)))
      | _ => none
  | _ => none

theorem aes_affine_compiler_nat_tuple_injective :
    Function.Injective aesAffinePythonNatTuple := by
  intro left right same
  have code : Function.Injective (fun n : Nat => AesAffinePythonValue.integer (Int.ofNat n)) := by
    intro a b equal
    exact Int.ofNat_inj.mp (AesAffinePythonValue.integer.inj equal)
  exact (List.map_injective_iff.mpr code) (AesAffinePythonValue.tuple.inj same)

theorem aes_affine_compiler_basis_tuple_injective :
    Function.Injective aesAffinePythonBasisTuple := by
  intro left right same
  have code : Function.Injective (fun row : Nat × Option Nat => AesAffinePythonValue.tuple
      [.integer (Int.ofNat row.1),
        match row.2 with | none => .none | some pivot => .integer (Int.ofNat pivot)]) := by
    rintro ⟨a,p⟩ ⟨b,q⟩ equal
    cases p <;> cases q <;> simp_all
  exact (List.map_injective_iff.mpr code) (AesAffinePythonValue.tuple.inj same)

/-- Equality of source lookup keys preserves coefficients, their order, every
basis/pivot entry and every ordered wire, including repeated/aliased names. -/
theorem aes_affine_compiler_lookup_key_injective :
    Function.Injective aesAffineCompilerLookupKey := by
  rintro ⟨m,c,b,w⟩ ⟨m',c',b',w'⟩ same
  have pair := Prod.mk.inj (Prod.mk.inj same).2
  have fields := AesAffinePythonValue.tuple.inj pair.1
  have masks := aes_affine_compiler_nat_tuple_injective (List.cons.inj fields).1
  have constants := aes_affine_compiler_nat_tuple_injective (List.cons.inj (List.cons.inj fields).2).1
  have basis := aes_affine_compiler_basis_tuple_injective
    (List.cons.inj (List.cons.inj (List.cons.inj fields).2).2).1
  exact Prod.ext masks (Prod.ext constants (Prod.ext basis pair.2))

/-- Every actual packed output supplies the same complete cache key. Width and
arity checks are retained; the input masks/constants can be flattened values,
and are not replaced by the literal AES masks or zero constants. -/
theorem aes_affine_packed_compiler_marker_view
    (masks constants : List Nat) (basis : List (Nat × Option Nat))
    (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (inputsIdentity : Nat) (outputIdentity : Nat → Nat) (compiledInputs : List String)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (arity : compiledInputs.length = atoms.length) (index : Nat) (bound : index < masks.length) :
    ((aesAffinePythonPackedOutputs masks constants basis atoms inputsIdentity outputIdentity)[index]?).bind
      (fun marker => aesAffineCompilerMarkerView marker compiledInputs) =
      some (Int.ofNat index,aesAffineCompilerLookupKey (masks,constants,basis,compiledInputs)) := by
  rw [aes_affine_packed_output_exact masks constants basis atoms inputsIdentity outputIdentity index bound]
  simp [aesAffineCompilerMarkerView,aesAffineCompilerLookupKey,aesAffineValueSequence,
    aesAffinePythonNatTuple,aesAffinePythonBasisTuple,arity,same,width]

/-- After the source miss branch stores its output tuple under this key, every
valid selected index retrieves that SAME tuple's selected wire. No fresh-wire
truth, availability, or successful source trace is assumed or concluded. -/
theorem aes_affine_compiler_cache_all_selections
    [DecidableEq AesAffineCompilerKey]
    (cache : AesAffineCompilerKey → Option (List String)) (key : AesAffineCompilerKey)
    (outputs : List String) (width : outputs.length = key.1.length) :
    ∀ index (bound : index < key.1.length),
      ((Function.update cache key (some outputs)) key).bind (fun block => block[index]?) =
        some (outputs[index]'(by omega)) := by
  intro index bound
  simp only [Function.update_self,Option.bind_some]
  exact List.getElem?_eq_getElem (by omega)

theorem aes_affine_compiler_cache_other_key_frame
    [DecidableEq AesAffineCompilerKey]
    (cache : AesAffineCompilerKey → Option (List String))
    (key other : AesAffineCompilerKey) (outputs : List String)
    (different : aesAffineCompilerLookupKey other ≠ aesAffineCompilerLookupKey key) :
    (Function.update cache key (some outputs)) other = cache other := by
  have distinct : other ≠ key := fun equal => different (congrArg aesAffineCompilerLookupKey equal)
  exact Function.update_of_ne distinct _ _

end CryptoQUBO
