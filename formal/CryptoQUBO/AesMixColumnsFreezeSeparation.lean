module
public import CryptoQUBO.AesMixColumnsAffineFreeze
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Candidate correction: ordinary recursive sequences and identity atoms use
disjoint outer tags. Scalar Python Bool/Int key equality is retained. -/
def aesAffineSeparatedFreeze (value : AesAffinePythonValue) : AesAffineFrozenKey :=
  match value with
  | .boolean b => .integer (if b then 1 else 0)
  | .integer n => .integer n
  | .text name => .text name
  | .none => .none
  | .tuple children => .tuple [.integer 0,
      .tuple (children.attach.map (fun child => aesAffineSeparatedFreeze child.val))]
  | .list identity children =>
    if aesAffinePythonQuboShape children then
      .tuple [.integer 1, .integer (Int.ofNat identity)]
    else .tuple [.integer 0,
      .tuple (children.attach.map (fun child => aesAffineSeparatedFreeze child.val))]
termination_by sizeOf value
decreasing_by all_goals simp_wf; have h := List.sizeOf_lt_of_mem child.property; omega

def aesAffineCollisionLongTables (identity : Nat) (selected : Int) : AesAffinePythonValue :=
  .list identity [.integer 18, .integer selected, .integer 0, .integer 0]

def aesAffineCollisionShortTables (identity observedIdentity : Nat) : AesAffinePythonValue :=
  .list identity [.integer 18, .integer (Int.ofNat observedIdentity)]

def aesAffineCollisionLogicMarker (identity : Nat) (tables inputs : AesAffinePythonValue) :
    AesAffinePythonValue :=
  .list identity [.integer 17, .integer 1, tables, inputs]

/-- Literal get_nary_func at the all-false input: the truth-table index is0.
No concrete variable valuation or arbitrary atom-value provider is supplied. -/
def aesAffineCollisionZeroTruth (table : Int) : Bool :=
  decide (Int.land table 1 ≠ 0)

theorem aes_affine_original_numeric_payload_collision
    (observedIdentity otherIdentity : Nat) (selected : Int) :
    aesAffinePythonFreeze (aesAffineCollisionLongTables observedIdentity selected) =
      aesAffinePythonFreeze (aesAffineCollisionShortTables otherIdentity observedIdentity) := by
  simp [aesAffineCollisionLongTables, aesAffineCollisionShortTables,
    aesAffinePythonFreeze, aesAffinePythonQuboShape]

theorem aes_affine_original_logic_marker_collision
    (observedIdentity otherIdentity leftIdentity rightIdentity : Nat)
    (selected : Int) (inputs : AesAffinePythonValue) :
    aesAffinePythonFreeze (aesAffineCollisionLogicMarker leftIdentity
      (aesAffineCollisionLongTables observedIdentity selected) inputs) =
      aesAffinePythonFreeze (aesAffineCollisionLogicMarker rightIdentity
        (aesAffineCollisionShortTables otherIdentity observedIdentity) inputs) := by
  simp [aesAffineCollisionLogicMarker, aesAffineCollisionLongTables,
    aesAffineCollisionShortTables, aesAffinePythonFreeze, aesAffinePythonQuboShape]

/-- A proper selected truth-table output can be chosen to disagree for EVERY
observed nonnegative identity. No pointer-alignment assumption is used. -/
theorem aes_affine_colliding_selected_truths_differ (observedIdentity : Nat) :
    aesAffineCollisionZeroTruth
      (if Int.land (Int.ofNat observedIdentity) 1 = 0 then 1 else 0) ≠
      aesAffineCollisionZeroTruth (Int.ofNat observedIdentity) := by
  unfold aesAffineCollisionZeroTruth
  split <;> simp_all <;> decide

theorem aes_affine_separated_freeze_tuple (children : List AesAffinePythonValue) :
    aesAffineSeparatedFreeze (.tuple children) =
      .tuple [.integer 0, .tuple (children.map aesAffineSeparatedFreeze)] := by
  simp [aesAffineSeparatedFreeze]

theorem aes_affine_separated_freeze_ordinary (identity : Nat)
    (children : List AesAffinePythonValue) (ordinary : aesAffinePythonQuboShape children = false) :
    aesAffineSeparatedFreeze (.list identity children) =
      aesAffineSeparatedFreeze (.tuple children) := by
  simp [aesAffineSeparatedFreeze, ordinary]

theorem aes_affine_separated_freeze_identity_atom (identity : Nat)
    (index specification inputs : AesAffinePythonValue) :
    aesAffineSeparatedFreeze (.list identity [.integer 18, index, specification, inputs]) =
      .tuple [.integer 1, .integer (Int.ofNat identity)] := by
  simp [aesAffineSeparatedFreeze, aesAffinePythonQuboShape]

theorem aes_affine_separated_freeze_identity_iff (first second : Nat)
    (index specification inputs otherIndex otherSpec otherInputs : AesAffinePythonValue) :
    aesAffineSeparatedFreeze (.list first [.integer 18, index, specification, inputs]) =
      aesAffineSeparatedFreeze (.list second [.integer 18, otherIndex, otherSpec, otherInputs]) ↔
      first = second := by
  rw [aes_affine_separated_freeze_identity_atom, aes_affine_separated_freeze_identity_atom]
  simp

/-- Full ordinary tuple contents remain arbitrary; they can never impersonate
an identity-atomic list. This removes the accepted old raw-key collision. -/
theorem aes_affine_separated_atom_ne_sequence (identity : Nat)
    (index specification inputs : AesAffinePythonValue) (children : List AesAffinePythonValue) :
    aesAffineSeparatedFreeze (.list identity [.integer 18, index, specification, inputs]) ≠
      aesAffineSeparatedFreeze (.tuple children) := by
  rw [aes_affine_separated_freeze_identity_atom, aes_affine_separated_freeze_tuple]
  simp

theorem aes_affine_separated_numeric_payloads_differ
    (observedIdentity otherIdentity : Nat) (selected : Int) :
    aesAffineSeparatedFreeze (aesAffineCollisionLongTables observedIdentity selected) ≠
      aesAffineSeparatedFreeze (aesAffineCollisionShortTables otherIdentity observedIdentity) := by
  simp [aesAffineSeparatedFreeze, aesAffineCollisionLongTables,
    aesAffineCollisionShortTables, aesAffinePythonQuboShape]

theorem aes_affine_separated_logic_marker_payloads_differ
    (observedIdentity otherIdentity leftIdentity rightIdentity : Nat)
    (selected : Int) (inputs : AesAffinePythonValue) :
    aesAffineSeparatedFreeze (aesAffineCollisionLogicMarker leftIdentity
      (aesAffineCollisionLongTables observedIdentity selected) inputs) ≠
      aesAffineSeparatedFreeze (aesAffineCollisionLogicMarker rightIdentity
        (aesAffineCollisionShortTables otherIdentity observedIdentity) inputs) := by
  simp [aesAffineSeparatedFreeze, aesAffineCollisionLogicMarker,
    aesAffineCollisionLongTables, aesAffineCollisionShortTables, aesAffinePythonQuboShape]

theorem aes_affine_separated_scalar_key_conventions :
    aesAffineSeparatedFreeze (.boolean false) = aesAffineSeparatedFreeze (.integer 0) ∧
    aesAffineSeparatedFreeze (.boolean true) = aesAffineSeparatedFreeze (.integer 1) := by
  simp [aesAffineSeparatedFreeze]

end CryptoQUBO
