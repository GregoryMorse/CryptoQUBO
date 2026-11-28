module
public import CryptoQUBO.AesMixColumnsTypedValues
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Non-atomic data containers have exactly the source key-normalized fields.
Identity-atomic tag18 lists are deliberately excluded by the explicit guard. -/
theorem aes_affine_data_sequence_normal (root : AesAffinePythonValue)
    (fields : List AesAffinePythonValue) (sequence : aesAffineValueSequence root = some fields)
    (ordinary : aesAffinePythonQuboShape fields = false) :
    aesAffineKeyNormal root = .tuple (fields.map aesAffineKeyNormal) := by
  cases root <;> simp [aesAffineValueSequence] at sequence
  · subst fields
    exact aes_affine_key_normal_tuple _
  · subst fields
    simp [aesAffineKeyNormal,ordinary]

/-- Full data observation for arbitrary list/tuple containers. An identity atom
retains its entire raw payload; every other container normalizes each field. -/
theorem aes_affine_data_sequence_normal_cases (root : AesAffinePythonValue)
    (fields : List AesAffinePythonValue) (sequence : aesAffineValueSequence root = some fields) :
    aesAffineValueSequence (aesAffineKeyNormal root) = some fields ∨
      aesAffineValueSequence (aesAffineKeyNormal root) = some (fields.map aesAffineKeyNormal) := by
  cases root <;> simp [aesAffineValueSequence] at sequence
  · subst fields
    right
    rw [aes_affine_key_normal_tuple]
    rfl
  · subst fields
    rename_i identity values
    by_cases atomic : aesAffinePythonQuboShape values = true
    · left; simp [aesAffineKeyNormal,atomic,aesAffineValueSequence]
    · right
      have ordinary : aesAffinePythonQuboShape values = false := by
        cases h : aesAffinePythonQuboShape values <;> simp_all
      simp [aesAffineKeyNormal,ordinary,aesAffineValueSequence]

theorem aes_affine_data_sequence_normal_length (root : AesAffinePythonValue)
    (fields : List AesAffinePythonValue) (sequence : aesAffineValueSequence root = some fields) :
    ∃ normalized, aesAffineValueSequence (aesAffineKeyNormal root) = some normalized ∧
      normalized.length = fields.length := by
  rcases aes_affine_data_sequence_normal_cases root fields sequence with unchanged | changed
  · exact ⟨fields,unchanged,rfl⟩
  · exact ⟨fields.map aesAffineKeyNormal,changed,List.length_map _⟩

theorem aes_affine_data_nat_normal (value : AesAffinePythonValue) :
    aesAffineValueNat (aesAffineKeyNormal value) = aesAffineValueNat value := by
  simp only [aesAffineValueNat,aes_affine_numeric_scalar_normal]

theorem aes_affine_data_integer_normal (value : Int) :
    aesAffineKeyNormal (.integer value) = .integer value := by
  simp [aesAffineKeyNormal]

theorem aes_affine_data_tuple_sequence (fields : List AesAffinePythonValue) :
    aesAffineValueSequence (.tuple fields) = some fields := rfl

/-- All seven numerical output descriptors preserve their COMPLETE Option
value under data normalization, including wrong input arity. No bit, index,
normalization invariance of formula children, or successful evaluation is given.
The actual bits are retained unchanged; they may be any ordered Boolean list. -/
theorem aes_affine_descriptor_typed_normal_value (arity : Nat)
    (descriptor : AesAffinePythonValue) (typed : AesAffineOutputDescriptorDomain arity descriptor)
    (bits : List Bool) :
    aesAffineNumericalOutput (aesAffineKeyNormal descriptor) bits = aesAffineNumericalOutput descriptor bits := by
  cases typed with
  | sum arity descriptor position coefficients constant j cs c shape pos coeff scalar =>
    rw [aes_affine_data_sequence_normal descriptor _ shape (by rfl)]
    simp only [List.map_cons,List.map_nil,aes_affine_data_integer_normal]
    simp only [aesAffineNumericalOutput,aes_affine_data_tuple_sequence,shape,bind,Option.bind,
      show aesAffineValueNat (.integer 2) = some 2 from rfl,
      aes_affine_data_nat_normal,aes_affine_numeric_sequence_normal,aes_affine_numeric_scalar_normal]
  | selection descriptor shape =>
    rw [aes_affine_data_sequence_normal descriptor _ shape (by rfl)]
    simp only [List.map_cons,List.map_nil,aes_affine_data_integer_normal]
    simp only [aesAffineNumericalOutput,aes_affine_data_tuple_sequence,shape,bind,Option.bind]
  | majority descriptor shape =>
    rw [aes_affine_data_sequence_normal descriptor _ shape (by rfl)]
    simp only [List.map_cons,List.map_nil,aes_affine_data_integer_normal]
    simp only [aesAffineNumericalOutput,aes_affine_data_tuple_sequence,shape,bind,Option.bind]
  | xorcimply descriptor shape =>
    rw [aes_affine_data_sequence_normal descriptor _ shape (by rfl)]
    simp only [List.map_cons,List.map_nil,aes_affine_data_integer_normal]
    simp only [aesAffineNumericalOutput,aes_affine_data_tuple_sequence,shape,bind,Option.bind]
  | inverse descriptor position j shape pos bound =>
    rw [aes_affine_data_sequence_normal descriptor _ shape (by rfl)]
    simp only [List.map_cons,List.map_nil,aes_affine_data_integer_normal]
    simp only [aesAffineNumericalOutput,aes_affine_data_tuple_sequence,shape,bind,Option.bind,
      show aesAffineValueNat (.integer 6) = some 6 from rfl,aes_affine_data_nat_normal]
  | product descriptor position j shape pos bound =>
    rw [aes_affine_data_sequence_normal descriptor _ shape (by rfl)]
    simp only [List.map_cons,List.map_nil,aes_affine_data_integer_normal]
    simp only [aesAffineNumericalOutput,aes_affine_data_tuple_sequence,shape,bind,Option.bind,
      show aesAffineValueNat (.integer 7) = some 7 from rfl,aes_affine_data_nat_normal]
  | truthTable arity descriptor table mask shape scalar =>
    rw [aes_affine_data_sequence_normal descriptor _ shape (by rfl)]
    simp only [List.map_cons,List.map_nil,aes_affine_data_integer_normal]
    simp only [aesAffineNumericalOutput,aes_affine_data_tuple_sequence,shape,bind,Option.bind,
      show aesAffineValueNat (.integer 8) = some 8 from rfl,aes_affine_numeric_scalar_normal]

theorem aes_affine_logic_marker_data_normal (selected : Nat)
    (specification : AesAffinePythonValue) (bits : List Bool) :
    aesAffineMarkerValue 17 selected (aesAffineKeyNormal specification) bits =
      aesAffineMarkerValue 17 selected specification bits := by
  simp only [aesAffineMarkerValue,aesAffineSelectedTruthTable,aes_affine_numeric_sequence_normal]

/-- All typed marker specifications preserve their full Option values.
Identity-atomic containers appearing INSIDE numerical data are handled as raw
observations, never silently recursively normalized. All payloads are retained. -/
theorem aes_affine_marker_typed_data_normal (arity tag selected : Nat)
    (specification : AesAffinePythonValue)
    (typed : AesAffineMarkerDomain arity tag selected specification) (bits : List Bool) :
    aesAffineMarkerValue tag selected (aesAffineKeyNormal specification) bits =
      aesAffineMarkerValue tag selected specification bits := by
  cases typed with
  | logic arity selected tables numeric bound =>
    exact aes_affine_logic_marker_data_normal selected specification bits
  | qubo arity selected coefficients substitutions outfuncs outputs shape seq bound proper =>
    rw [aes_affine_data_sequence_normal specification _ shape (by cases coefficients <;> rfl)]
    simp only [List.map_cons,List.map_nil]
    have valueTyped := proper outputs[selected] (List.getElem_mem bound)
    rcases aes_affine_data_sequence_normal_cases outfuncs outputs seq with unchanged | changed
    · simp only [aesAffineMarkerValue,aes_affine_data_tuple_sequence,shape,seq,unchanged,bind,Option.bind]
    · simp only [aesAffineMarkerValue,aes_affine_data_tuple_sequence,shape,seq,changed,bind,Option.bind,
        List.getElem?_eq_getElem bound,List.getElem?_map]
      exact aes_affine_descriptor_typed_normal_value arity outputs[selected] valueTyped bits
  | logical arity tag lower upper nonempty =>
    have options : tag = 19 ∨ tag = 20 ∨ tag = 21 ∨ tag = 22 := by omega
    rcases options with rfl | rfl | rfl | rfl <;> rfl
  | affine arity selected sourceMasks sourceConstants equationBasis masks constants basis
      shape numeric scalar seq same size bound =>
    rw [aes_affine_data_sequence_normal specification _ shape (by cases sourceMasks <;> rfl)]
    obtain ⟨normalized,basisSequence,basisLength⟩ :=
      aes_affine_data_sequence_normal_length equationBasis basis seq
    simp only [List.map_cons,List.map_nil,aesAffineMarkerValue,aes_affine_data_tuple_sequence,shape,
      aes_affine_numeric_sequence_normal,numeric,scalar,seq,basisSequence,bind,Option.bind,basisLength]

/-- Equal data observations yield equal actual marker results. Both data
typings are checked; no per-output Boolean certificate is a hypothesis. -/
theorem aes_affine_marker_typed_data_congruent (arity otherArity tag selected : Nat)
    (first second : AesAffinePythonValue)
    (left : AesAffineMarkerDomain arity tag selected first)
    (right : AesAffineMarkerDomain otherArity tag selected second)
    (same : aesAffineKeyNormal first = aesAffineKeyNormal second) (bits : List Bool) :
    aesAffineMarkerValue tag selected first bits = aesAffineMarkerValue tag selected second bits := by
  rw [← aes_affine_marker_typed_data_normal arity tag selected first left bits,
    ← aes_affine_marker_typed_data_normal otherArity tag selected second right bits,same]

theorem aes_affine_marker_typed_equal_data_keys (heap : Nat → List AesAffinePythonValue)
    (arity otherArity tag selected : Nat) (first second : AesAffinePythonValue)
    (left : AesAffineMarkerDomain arity tag selected first)
    (right : AesAffineMarkerDomain otherArity tag selected second)
    (leftHeap : AesAffineStableHeap heap first) (rightHeap : AesAffineStableHeap heap second)
    (same : aesAffineSeparatedFreeze first = aesAffineSeparatedFreeze second) (bits : List Bool) :
    aesAffineMarkerValue tag selected first bits = aesAffineMarkerValue tag selected second bits := by
  exact aes_affine_marker_typed_data_congruent arity otherArity tag selected first second left right
    (aes_affine_equal_keys_equal_normal_observations heap first second leftHeap rightHeap same) bits

end CryptoQUBO
