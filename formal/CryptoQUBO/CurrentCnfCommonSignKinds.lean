module
public import CryptoQUBO.CurrentCnfCommonSelectedEnergy
public import CryptoQUBO.CurrentCnfCommonOrientation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact original >0/<0 branch order; zero reaches the assertion/failure path.
def cnfCommonSourceKind (i j k : Int) : Option (Fin 8) :=
  if 0<i ∧ 0<j ∧ 0<k then some 0 else
  if i<0 ∧ j<0 ∧ k<0 then some 7 else
  if 0<i ∧ 0<j ∧ k<0 then some 1 else
  if 0<i ∧ j<0 ∧ k<0 then some 4 else
  if 0<i ∧ j<0 ∧ 0<k then some 2 else
  if i<0 ∧ 0<j ∧ 0<k then some 3 else
  if i<0 ∧ 0<j ∧ k<0 then some 5 else
  if i<0 ∧ j<0 ∧ 0<k then some 6 else none

theorem current_cnf_common_source_kind_exists (i j k : Int) :
    (∃ kind,cnfCommonSourceKind i j k=some kind) ↔ i≠0 ∧ j≠0 ∧ k≠0 := by
  unfold cnfCommonSourceKind
  split_ifs <;> simp_all <;> omega

theorem current_cnf_common_source_kind_zero (j k : Int) :
    cnfCommonSourceKind 0 j k=none := by simp [cnfCommonSourceKind]

theorem current_cnf_common_source_kind_truth (i j k : Int) (kind : Fin 8)
    (h : cnfCommonSourceKind i j k=some kind) (a b c : Bool) :
    cnfCommonAuxTruth kind a b c =
      ((if i<0 then !a else a) || (if j<0 then !b else b) || (if k<0 then !c else c)) := by
  unfold cnfCommonSourceKind at h
  split_ifs at h <;> simp only [Option.some.injEq,reduceCtorEq] at h <;> try contradiction
  all_goals subst kind
  all_goals by_cases hi : i<0 <;> by_cases hj : j<0 <;> by_cases hk : k<0 <;>
    simp_all [cnfCommonAuxTruth]
  all_goals first | omega | (cases a <;> cases b <;> cases c <;> simp_all [cnfCommonAuxTruth])

theorem current_cnf_common_source_kind_signed_truth (i j k : Int) (kind : Fin 8)
    (h : cnfCommonSourceKind i j k=some kind) (x : Nat → Bool) :
    cnfCommonAuxTruth kind (x i.natAbs) (x j.natAbs) (x k.natAbs)=cnfSignedTruth [i,j,k] x := by
  rw [current_cnf_common_source_kind_truth i j k kind h]
  by_cases hi : i<0 <;> by_cases hj : j<0 <;> by_cases hk : k<0 <;>
    simp [cnfSignedTruth,Bool.or_assoc,hi,hj,hk]

theorem current_cnf_common_oriented_kind_truth (i j k : Int) (key : Nat × Nat)
    (a b c : Int) (ho : cnfCommonOrient i j k key=some [a,b,c])
    (kind : Fin 8) (hk : cnfCommonSourceKind a b c=some kind) (x : Nat → Bool) :
    cnfCommonAuxTruth kind (x a.natAbs) (x b.natAbs) (x c.natAbs)=cnfSignedTruth [i,j,k] x := by
  rw [current_cnf_common_source_kind_signed_truth a b c kind hk,
    current_cnf_common_orient_truth i j k key [a,b,c] ho]

end CryptoQUBO
