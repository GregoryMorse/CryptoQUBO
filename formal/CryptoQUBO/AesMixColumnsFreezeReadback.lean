module
public import CryptoQUBO.AesMixColumnsFreezeSeparation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Data-only live heap observation. Every observed list identity has exactly
its actual contents throughout the call; no Boolean atom-value provider occurs.
All finite scalar/container cases and all nested numerical payloads are retained. -/
inductive AesAffineStableHeap (heap : Nat → List AesAffinePythonValue) :
    AesAffinePythonValue → Prop where
  | boolean : (bit : Bool) → AesAffineStableHeap heap (.boolean bit)
  | integer : (value : Int) → AesAffineStableHeap heap (.integer value)
  | text : (name : String) → AesAffineStableHeap heap (.text name)
  | none : AesAffineStableHeap heap .none
  | tuple : (children : List AesAffinePythonValue) →
      (all : ∀ child ∈ children, AesAffineStableHeap heap child) →
      AesAffineStableHeap heap (.tuple children)
  | list : (identity : Nat) → (children : List AesAffinePythonValue) →
      (contents : heap identity = children) →
      (all : ∀ child ∈ children, AesAffineStableHeap heap child) →
      AesAffineStableHeap heap (.list identity children)

/-- Exactly the equalities used by Python frozen keys: Bool becomes integer0/1,
ordinary list/tuple becomes tuple, and identity-atomic lists retain ALL payload. -/
def aesAffineKeyNormal (value : AesAffinePythonValue) : AesAffinePythonValue :=
  match value with
  | .boolean bit => .integer (if bit then 1 else 0)
  | .integer n => .integer n
  | .text name => .text name
  | .none => .none
  | .tuple children => .tuple (children.attach.map (fun child => aesAffineKeyNormal child.val))
  | .list identity children =>
    if aesAffinePythonQuboShape children then .list identity children
    else .tuple (children.attach.map (fun child => aesAffineKeyNormal child.val))
termination_by sizeOf value
decreasing_by all_goals simp_wf; have h := List.sizeOf_lt_of_mem child.property; omega

/-- Partial structural inverse of the corrected key, using actual heap contents
only for identity atoms. Malformed tags and negative object identities fail. -/
def aesAffineSeparatedReadback (heap : Nat → List AesAffinePythonValue)
    (key : AesAffineFrozenKey) : Option AesAffinePythonValue :=
  match key with
  | .integer n => some (.integer n)
  | .text name => some (.text name)
  | .none => some .none
  | .tuple [.integer 0, .tuple children] =>
    Option.map AesAffinePythonValue.tuple
      (children.attach.mapM (fun child => aesAffineSeparatedReadback heap child.val))
  | .tuple [.integer 1, .integer identity] =>
    if 0 ≤ identity then some (.list identity.toNat (heap identity.toNat)) else none
  | .tuple _ => none
termination_by sizeOf key
decreasing_by all_goals simp_wf; have h := List.sizeOf_lt_of_mem child.property; omega

theorem aes_affine_key_normal_tuple (children : List AesAffinePythonValue) :
    aesAffineKeyNormal (.tuple children) = .tuple (children.map aesAffineKeyNormal) := by
  simp [aesAffineKeyNormal]

theorem aes_affine_key_readback_sequence (heap : Nat → List AesAffinePythonValue)
    (children : List AesAffineFrozenKey) :
    aesAffineSeparatedReadback heap (.tuple [.integer 0, .tuple children]) =
      Option.map AesAffinePythonValue.tuple (children.mapM (aesAffineSeparatedReadback heap)) := by
  simp [aesAffineSeparatedReadback]

theorem aes_affine_key_readback_identity (heap : Nat → List AesAffinePythonValue)
    (identity : Nat) :
    aesAffineSeparatedReadback heap (.tuple [.integer 1, .integer (Int.ofNat identity)]) =
      some (.list identity (heap identity)) := by
  simp [aesAffineSeparatedReadback]

theorem aes_affine_key_readback_children (heap : Nat → List AesAffinePythonValue)
    (children : List AesAffinePythonValue)
    (each : ∀ child ∈ children, aesAffineSeparatedReadback heap (aesAffineSeparatedFreeze child) =
      some (aesAffineKeyNormal child)) :
    (children.map aesAffineSeparatedFreeze).mapM (aesAffineSeparatedReadback heap) =
      some (children.map aesAffineKeyNormal) := by
  induction children with
  | nil => rfl
  | cons first rest ih =>
    simp only [List.map_cons, List.mapM_cons]
    rw [each first (by simp), ih (fun child member => each child (by simp [member]))]
    rfl

/-- No unqualified raw injectivity or arbitrary atom-value oracle: actual
stable heap contents reconstruct the complete key-normalized observation. -/
theorem aes_affine_key_readback_complete (heap : Nat → List AesAffinePythonValue)
    (value : AesAffinePythonValue) (stable : AesAffineStableHeap heap value) :
    aesAffineSeparatedReadback heap (aesAffineSeparatedFreeze value) =
      some (aesAffineKeyNormal value) := by
  induction stable with
  | boolean bit => cases bit <;> simp [aesAffineSeparatedReadback, aesAffineSeparatedFreeze, aesAffineKeyNormal]
  | integer value => simp [aesAffineSeparatedReadback, aesAffineSeparatedFreeze, aesAffineKeyNormal]
  | text name => simp [aesAffineSeparatedReadback, aesAffineSeparatedFreeze, aesAffineKeyNormal]
  | none => simp [aesAffineSeparatedReadback, aesAffineSeparatedFreeze, aesAffineKeyNormal]
  | tuple children all ih =>
    rw [aes_affine_separated_freeze_tuple, aes_affine_key_readback_sequence,
      aes_affine_key_readback_children heap children ih, aes_affine_key_normal_tuple]
    rfl
  | list identity children contents all ih =>
    by_cases atomic : aesAffinePythonQuboShape children = true
    · simp only [aesAffineSeparatedFreeze, atomic, ite_true, aesAffineKeyNormal]
      rw [aes_affine_key_readback_identity, contents]
    · have ordinary : aesAffinePythonQuboShape children = false := by cases h : aesAffinePythonQuboShape children <;> simp_all
      rw [aes_affine_separated_freeze_ordinary identity children ordinary,
        aes_affine_separated_freeze_tuple, aes_affine_key_readback_sequence,
        aes_affine_key_readback_children heap children ih]
      simp [aesAffineKeyNormal, ordinary]

theorem aes_affine_equal_keys_equal_normal_observations
    (heap : Nat → List AesAffinePythonValue) (first second : AesAffinePythonValue)
    (firstStable : AesAffineStableHeap heap first) (secondStable : AesAffineStableHeap heap second)
    (same : aesAffineSeparatedFreeze first = aesAffineSeparatedFreeze second) :
    aesAffineKeyNormal first = aesAffineKeyNormal second := by
  have left := aes_affine_key_readback_complete heap first firstStable
  have right := aes_affine_key_readback_complete heap second secondStable
  rw [same, right] at left
  exact (Option.some.inj left).symm

/-- In particular identity-atomic source objects with a common key have the
same full payload, not merely an assumed shared truth value. -/
theorem aes_affine_atomic_equal_keys_full_payload
    (heap : Nat → List AesAffinePythonValue) (first second : Nat)
    (a b c d e f : AesAffinePythonValue)
    (left : AesAffineStableHeap heap (.list first [.integer 18, a, b, c]))
    (right : AesAffineStableHeap heap (.list second [.integer 18, d, e, f]))
    (same : aesAffineSeparatedFreeze (.list first [.integer 18, a, b, c]) =
      aesAffineSeparatedFreeze (.list second [.integer 18, d, e, f])) :
    first = second ∧ a = d ∧ b = e ∧ c = f := by
  have full := aes_affine_equal_keys_equal_normal_observations heap _ _ left right same
  simpa [aesAffineKeyNormal, aesAffinePythonQuboShape] using full

/-- Python numeric truth-table payloads admit Bool as the integer0/1, exactly
as bitwise operations do. Strings, None and containers are not integer masks. -/
def aesAffineNumericScalar : AesAffinePythonValue → Option Int
  | .boolean bit => some (if bit then 1 else 0)
  | .integer value => some value
  | _ => none

def aesAffineNumericSequence : AesAffinePythonValue → Option (List Int)
  | .list _ children => children.mapM aesAffineNumericScalar
  | .tuple children => children.mapM aesAffineNumericScalar
  | _ => none

def aesAffineSelectedTruthTable (tables : AesAffinePythonValue) (index : Nat) : Option Int :=
  (aesAffineNumericSequence tables).bind (fun values => values[index]?)

theorem aes_affine_numeric_scalar_normal (value : AesAffinePythonValue) :
    aesAffineNumericScalar (aesAffineKeyNormal value) = aesAffineNumericScalar value := by
  cases value <;> simp [aesAffineKeyNormal, aesAffineNumericScalar]
  split_ifs <;> rfl

theorem aes_affine_numeric_children_normal (children : List AesAffinePythonValue) :
    (children.map aesAffineKeyNormal).mapM aesAffineNumericScalar =
      children.mapM aesAffineNumericScalar := by
  induction children with
  | nil => rfl
  | cons first rest ih => simp [aes_affine_numeric_scalar_normal, ih]

theorem aes_affine_numeric_sequence_normal (value : AesAffinePythonValue) :
    aesAffineNumericSequence (aesAffineKeyNormal value) = aesAffineNumericSequence value := by
  cases value with
  | boolean bit => cases bit <;> simp [aesAffineKeyNormal, aesAffineNumericSequence]
  | integer n => simp [aesAffineKeyNormal, aesAffineNumericSequence]
  | text name => simp [aesAffineKeyNormal, aesAffineNumericSequence]
  | none => simp [aesAffineKeyNormal, aesAffineNumericSequence]
  | tuple children =>
    rw [aes_affine_key_normal_tuple]
    exact aes_affine_numeric_children_normal children
  | list identity children =>
    by_cases atomic : aesAffinePythonQuboShape children = true
    · simp [aesAffineKeyNormal, aesAffineNumericSequence, atomic]
    · have ordinary : aesAffinePythonQuboShape children = false := by cases h : aesAffinePythonQuboShape children <;> simp_all
      have normal : aesAffineKeyNormal (.list identity children) =
          .tuple (children.map aesAffineKeyNormal) := by simp [aesAffineKeyNormal, ordinary]
      rw [normal]
      exact aes_affine_numeric_children_normal children

theorem aes_affine_equal_keys_numeric_payload
    (heap : Nat → List AesAffinePythonValue) (first second : AesAffinePythonValue)
    (left : AesAffineStableHeap heap first) (right : AesAffineStableHeap heap second)
    (same : aesAffineSeparatedFreeze first = aesAffineSeparatedFreeze second) :
    aesAffineNumericSequence first = aesAffineNumericSequence second := by
  rw [← aes_affine_numeric_sequence_normal first, ← aes_affine_numeric_sequence_normal second,
    aes_affine_equal_keys_equal_normal_observations heap first second left right same]

/-- Proper source tag17 selected output, with arbitrary numerical table arrays
and input observations. The source constructor indexes its outputs by Nat. -/
theorem aes_affine_logic_marker_key_fields
    (heap : Nat → List AesAffinePythonValue) (leftIdentity rightIdentity index otherIndex : Nat)
    (tables otherTables inputs otherInputs : AesAffinePythonValue)
    (left : AesAffineStableHeap heap (.list leftIdentity
      [.integer 17, .integer (Int.ofNat index), tables, inputs]))
    (right : AesAffineStableHeap heap (.list rightIdentity
      [.integer 17, .integer (Int.ofNat otherIndex), otherTables, otherInputs]))
    (same : aesAffineSeparatedFreeze (.list leftIdentity
      [.integer 17, .integer (Int.ofNat index), tables, inputs]) =
      aesAffineSeparatedFreeze (.list rightIdentity
        [.integer 17, .integer (Int.ofNat otherIndex), otherTables, otherInputs])) :
    index = otherIndex ∧ aesAffineKeyNormal tables = aesAffineKeyNormal otherTables ∧
      aesAffineKeyNormal inputs = aesAffineKeyNormal otherInputs := by
  have full := aes_affine_equal_keys_equal_normal_observations heap _ _ left right same
  simpa [aesAffineKeyNormal, aesAffinePythonQuboShape] using full

theorem aes_affine_logic_marker_selected_payload
    (heap : Nat → List AesAffinePythonValue) (leftIdentity rightIdentity index otherIndex : Nat)
    (tables otherTables inputs otherInputs : AesAffinePythonValue)
    (left : AesAffineStableHeap heap (.list leftIdentity
      [.integer 17, .integer (Int.ofNat index), tables, inputs]))
    (right : AesAffineStableHeap heap (.list rightIdentity
      [.integer 17, .integer (Int.ofNat otherIndex), otherTables, otherInputs]))
    (same : aesAffineSeparatedFreeze (.list leftIdentity
      [.integer 17, .integer (Int.ofNat index), tables, inputs]) =
      aesAffineSeparatedFreeze (.list rightIdentity
        [.integer 17, .integer (Int.ofNat otherIndex), otherTables, otherInputs])) :
    index = otherIndex ∧ aesAffineSelectedTruthTable tables index =
      aesAffineSelectedTruthTable otherTables otherIndex ∧
      aesAffineKeyNormal inputs = aesAffineKeyNormal otherInputs := by
  obtain ⟨indexEqual,tablesEqual,inputsEqual⟩ := aes_affine_logic_marker_key_fields
    heap leftIdentity rightIdentity index otherIndex tables otherTables inputs otherInputs left right same
  have numerical : aesAffineNumericSequence tables = aesAffineNumericSequence otherTables := by
    rw [← aes_affine_numeric_sequence_normal tables, ← aes_affine_numeric_sequence_normal otherTables, tablesEqual]
  exact ⟨indexEqual,by simp [aesAffineSelectedTruthTable, numerical, indexEqual],inputsEqual⟩

/-- Every possible nonnegative truth-table index is retained. This is the
actual get_nary_func bit test;no atom truth value or pointer-alignment law is assumed.
The still-pending actual input evaluation bridge must supply its derived index. -/
theorem aes_affine_logic_marker_selected_truth_bits
    (heap : Nat → List AesAffinePythonValue) (leftIdentity rightIdentity index otherIndex : Nat)
    (tables otherTables inputs otherInputs : AesAffinePythonValue)
    (left : AesAffineStableHeap heap (.list leftIdentity
      [.integer 17, .integer (Int.ofNat index), tables, inputs]))
    (right : AesAffineStableHeap heap (.list rightIdentity
      [.integer 17, .integer (Int.ofNat otherIndex), otherTables, otherInputs]))
    (same : aesAffineSeparatedFreeze (.list leftIdentity
      [.integer 17, .integer (Int.ofNat index), tables, inputs]) =
      aesAffineSeparatedFreeze (.list rightIdentity
        [.integer 17, .integer (Int.ofNat otherIndex), otherTables, otherInputs]))
    (truthIndex : Nat) :
    (aesAffineSelectedTruthTable tables index).map
      (fun mask => decide (Int.land mask (1 <<< (truthIndex : Int)) ≠ 0)) =
    (aesAffineSelectedTruthTable otherTables otherIndex).map
      (fun mask => decide (Int.land mask (1 <<< (truthIndex : Int)) ≠ 0)) := by
  rw [(aes_affine_logic_marker_selected_payload heap leftIdentity rightIdentity index otherIndex
    tables otherTables inputs otherInputs left right same).2.1]

end CryptoQUBO
