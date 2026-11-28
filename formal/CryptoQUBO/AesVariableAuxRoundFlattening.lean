module
public import CryptoQUBO.ConstraintFamily
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem existential_primary_global_nonnegative (n k m : Nat)
    (q : Quadratic ((n+k)+m)) (hn : ∀ z, 0≤q.eval z)
    (z : Assignment (n+(k+m))) :
    0≤(existentialPrimaryQubo n k m q).eval z := by
  let x : Assignment n := fun i => z (inputIndex n (k+m) i)
  let aux : Assignment (k+m) := fun i => z (auxIndex n (k+m) i)
  let r : Assignment k := fun i => aux (inputIndex k m i)
  let s : Assignment m := fun i => aux (auxIndex k m i)
  have hz : joinAssignment x aux=z := join_assignment_split n (k+m) z
  have ha : joinAssignment r s=aux := join_assignment_split k m aux
  rw [←hz,←ha,existential_primary_qubo_eval]
  exact hn _

end CryptoQUBO
