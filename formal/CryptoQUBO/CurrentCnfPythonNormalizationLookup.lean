module
public import CryptoQUBO.CurrentCnfPythonIntegerNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPythonFrozenLookup (objects : List CnfPythonFrozenClause)
    (key : Finset Int) : List Int :=
  ((objects.find? (fun object => decide (cnfPythonFrozenKey object = key))).map
    CnfPythonFrozenClause.iteration).getD []

theorem current_cnf_python_frozen_find_self (objects : List CnfPythonFrozenClause)
    (distinct : (cnfPythonFrozenKeys objects).Nodup) (object : CnfPythonFrozenClause)
    (member : object ∈ objects) :
    objects.find? (fun candidate => decide (cnfPythonFrozenKey candidate = cnfPythonFrozenKey object)) =
      some object := by
  induction objects with
  | nil => cases member
  | cons first rest ih =>
      have unique := List.nodup_cons.mp distinct
      rcases List.mem_cons.mp member with rfl | member
      · simp [List.find?]
      · have different : cnfPythonFrozenKey first ≠ cnfPythonFrozenKey object := by
          intro same
          apply unique.1
          rw [same]
          exact List.mem_map.mpr ⟨object,member,rfl⟩
        simpa only [List.find?_cons,decide_eq_false different,Bool.false_eq_true,ite_false] using
          ih unique.2 member

theorem current_cnf_python_frozen_lookup_self (objects : List CnfPythonFrozenClause)
    (distinct : (cnfPythonFrozenKeys objects).Nodup) (object : CnfPythonFrozenClause)
    (member : object ∈ objects) :
    cnfPythonFrozenLookup objects (cnfPythonFrozenKey object) = object.iteration := by
  unfold cnfPythonFrozenLookup
  rw [current_cnf_python_frozen_find_self objects distinct object member]
  rfl

theorem current_cnf_python_frozen_lookup_representation (objects : List CnfPythonFrozenClause)
    (distinct : (cnfPythonFrozenKeys objects).Nodup) :
    cnfNormalizeWithKeys (cnfPythonFrozenKeys objects) (cnfPythonFrozenLookup objects) =
      objects.map CnfPythonFrozenClause.iteration ∧
    (∀ key ∈ cnfPythonFrozenKeys objects, (cnfPythonFrozenLookup objects key).toFinset = key) := by
  constructor
  · unfold cnfNormalizeWithKeys cnfPythonFrozenKeys
    rw [List.map_map]
    apply List.map_congr_left
    intro object member
    exact current_cnf_python_frozen_lookup_self objects distinct object member
  · intro key member
    obtain ⟨object,objectMember,rfl⟩ := List.mem_map.mp member
    rw [current_cnf_python_frozen_lookup_self objects distinct object objectMember]
    rfl

theorem current_cnf_python_integer_normalization_representation
    (orders : Nat → LinearOrder Int) (outerOrder : LinearOrder Nat) (raw : List (List Int)) :
    let objects := cnfPythonNormalizeIntegers orders outerOrder raw
    let keys := cnfPythonFrozenKeys objects
    let enumerate := cnfPythonFrozenLookup objects
    keys.Perm (cnfNormalizationKeys raw) ∧
      cnfNormalizeWithKeys keys enumerate = objects.map CnfPythonFrozenClause.iteration ∧
      (∀ key ∈ keys, (enumerate key).toFinset = key) ∧
      (∀ key ∈ keys, (enumerate key).Nodup) := by
  intro objects keys enumerate
  have inventory := current_cnf_python_integer_normalization_inventory orders outerOrder raw
  have distinct : keys.Nodup := inventory.1.nodup_iff.mpr
    (current_cnf_normalization_keys_nodup raw)
  have representation := current_cnf_python_frozen_lookup_representation objects distinct
  refine ⟨inventory.1,representation.1,representation.2,?_⟩
  intro key member
  obtain ⟨object,objectMember,rfl⟩ := List.mem_map.mp member
  change (cnfPythonFrozenLookup objects (cnfPythonFrozenKey object)).Nodup
  rw [current_cnf_python_frozen_lookup_self objects distinct object objectMember]
  exact (inventory.2 object objectMember).1

end CryptoQUBO
