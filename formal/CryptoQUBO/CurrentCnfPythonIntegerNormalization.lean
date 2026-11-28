module
public import CryptoQUBO.CurrentCnfPythonFrozenNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- A runtime order describes a frozen object's own immutable integer iteration.
-- It is an input to primitive execution, not a supplied output/key certificate.
def cnfPythonFreezeIntegerClause (order : LinearOrder Int) (identity : Nat)
    (row : List Int) : CnfPythonFrozenClause :=
  letI : LinearOrder Int := order
  letI : LE Int := order.toLE
  letI : LT Int := order.toLT
  letI : DecidableEq Int := Int.instDecidableEq
  ⟨identity,row.toFinset.sort (· ≤ ·)⟩

def cnfPythonFreezeIntegerInput (orders : Nat → LinearOrder Int) :
    List (List Int) → Nat → List CnfPythonFrozenClause
  | [], _ => []
  | row :: rest, next => cnfPythonFreezeIntegerClause (orders next) next row ::
      cnfPythonFreezeIntegerInput orders rest (next+1)

def cnfPythonNormalizeIntegers (orders : Nat → LinearOrder Int)
    (outerOrder : LinearOrder Nat) (raw : List (List Int)) : List CnfPythonFrozenClause :=
  cnfPythonNormalizeFrozen outerOrder (cnfPythonFreezeIntegerInput orders raw 0)

theorem current_cnf_python_freeze_integer_clause (order : LinearOrder Int)
    (identity : Nat) (row : List Int) :
    cnfPythonFrozenKey (cnfPythonFreezeIntegerClause order identity row) = row.toFinset ∧
      (cnfPythonFreezeIntegerClause order identity row).iteration.Nodup ∧
      (cnfPythonFreezeIntegerClause order identity row).identity = identity := by
  let : LinearOrder Int := order
  let : LE Int := order.toLE
  let : LT Int := order.toLT
  let : DecidableEq Int := Int.instDecidableEq
  unfold cnfPythonFrozenKey cnfPythonFreezeIntegerClause
  constructor
  · change (row.toFinset.sort (fun x y : Int => x ≤ y)).toFinset = row.toFinset
    exact Finset.sort_toFinset _ _
  · constructor
    · change (row.toFinset.sort (fun x y : Int => x ≤ y)).Nodup
      exact Finset.sort_nodup row.toFinset (fun x y : Int => x ≤ y)
    · rfl

theorem current_cnf_python_freeze_integer_input_keys (orders : Nat → LinearOrder Int)
    (raw : List (List Int)) (next : Nat) :
    cnfPythonFrozenKeys (cnfPythonFreezeIntegerInput orders raw next) = raw.map List.toFinset := by
  induction raw generalizing next with
  | nil => rfl
  | cons row rest ih =>
      change cnfPythonFrozenKey (cnfPythonFreezeIntegerClause (orders next) next row) ::
        cnfPythonFrozenKeys (cnfPythonFreezeIntegerInput orders rest (next+1)) = _
      rw [(current_cnf_python_freeze_integer_clause _ _ _).1,ih]
      rfl

theorem current_cnf_python_freeze_integer_input_iterations (orders : Nat → LinearOrder Int)
    (raw : List (List Int)) (next : Nat) :
    ∀ object ∈ cnfPythonFreezeIntegerInput orders raw next, object.iteration.Nodup := by
  induction raw generalizing next with
  | nil => simp [cnfPythonFreezeIntegerInput]
  | cons row rest ih =>
      intro object member
      rcases List.mem_cons.mp member with rfl | member
      · exact (current_cnf_python_freeze_integer_clause _ _ _).2.1
      · exact ih _ object member

theorem current_cnf_python_integer_normalization_inventory (orders : Nat → LinearOrder Int)
    (outerOrder : LinearOrder Nat) (raw : List (List Int)) :
    (cnfPythonFrozenKeys (cnfPythonNormalizeIntegers orders outerOrder raw)).Perm
      (cnfNormalizationKeys raw) ∧
    (∀ object ∈ cnfPythonNormalizeIntegers orders outerOrder raw,
      object.iteration.Nodup ∧ object ∈ cnfPythonFreezeIntegerInput orders raw 0) := by
  have inventory := current_cnf_python_normalize_frozen_inventory outerOrder
    (cnfPythonFreezeIntegerInput orders raw 0)
  have keys : cnfNormalizationKeys
      ((cnfPythonFreezeIntegerInput orders raw 0).map CnfPythonFrozenClause.iteration) =
      cnfNormalizationKeys raw := by
    have same := current_cnf_python_freeze_integer_input_keys orders raw 0
    unfold cnfPythonFrozenKeys cnfPythonFrozenKey at same
    simpa only [cnfNormalizationKeys,List.map_map,Function.comp_def] using
      congrArg List.dedup same
  constructor
  · simpa only [keys,cnfPythonNormalizeIntegers] using inventory.1
  · intro object member
    have original := inventory.2 object member
    exact ⟨current_cnf_python_freeze_integer_input_iterations orders raw 0 object original,original⟩

end CryptoQUBO
