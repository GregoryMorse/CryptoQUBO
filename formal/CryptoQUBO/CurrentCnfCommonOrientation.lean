module
public import CryptoQUBO.CurrentCnfCommonGroupShape
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact results of the source's destructuring assignments, in branch order.
def cnfCommonOrient (a b c : Int) (key : Nat × Nat) : Option (List Int) :=
  if (a.natAbs,b.natAbs)=key then some [a,b,c] else
  if (b.natAbs,a.natAbs)=key then some [b,a,c] else
  if (a.natAbs,c.natAbs)=key then some [a,c,b] else
  if (c.natAbs,a.natAbs)=key then some [c,a,b] else
  if (b.natAbs,c.natAbs)=key then some [b,c,a] else
  if (c.natAbs,b.natAbs)=key then some [c,b,a] else none

theorem current_cnf_common_orient_cases (a b c : Int) (key : Nat × Nat) (out : List Int)
    (h : cnfCommonOrient a b c key=some out) :
    out=[a,b,c] ∨ out=[b,a,c] ∨ out=[a,c,b] ∨ out=[c,a,b] ∨ out=[b,c,a] ∨ out=[c,b,a] := by
  unfold cnfCommonOrient at h
  split_ifs at h <;> simp_all

theorem current_cnf_common_orient_pair (a b c : Int) (key : Nat × Nat) (out : List Int)
    (h : cnfCommonOrient a b c key=some out) :
    ∃ i j k,out=[i,j,k] ∧ (i.natAbs,j.natAbs)=key := by
  unfold cnfCommonOrient at h
  split_ifs at h <;> simp_all <;> subst out <;> simp_all

theorem current_cnf_common_key_orders (a b : Nat) :
    cnfCommonKey a b=(a,b) ∨ cnfCommonKey a b=(b,a) := by
  by_cases h : a≤b <;> simp [cnfCommonKey,min_def,max_def,h]

theorem current_cnf_common_orient_exists (a b c : Int) (key : Nat × Nat)
    (hk : key∈cnfCommonRowKeys [a,b,c]) : ∃ out,cnfCommonOrient a b c key=some out := by
  have hp : key=(a.natAbs,b.natAbs) ∨ key=(b.natAbs,a.natAbs) ∨
      key=(a.natAbs,c.natAbs) ∨ key=(c.natAbs,a.natAbs) ∨
      key=(b.natAbs,c.natAbs) ∨ key=(c.natAbs,b.natAbs) := by
    simp only [cnfCommonRowKeys,List.mem_cons,List.not_mem_nil,or_false] at hk
    rcases hk with rfl|rfl|rfl
    · rcases current_cnf_common_key_orders a.natAbs b.natAbs with h|h <;> aesop
    · rcases current_cnf_common_key_orders b.natAbs c.natAbs with h|h <;> aesop
    · rcases current_cnf_common_key_orders a.natAbs c.natAbs with h|h <;> aesop
  unfold cnfCommonOrient
  split_ifs <;> simp_all [eq_comm]

theorem current_cnf_common_orient_truth (a b c : Int) (key : Nat × Nat) (out : List Int)
    (h : cnfCommonOrient a b c key=some out) (x : Nat → Bool) :
    cnfSignedTruth out x=cnfSignedTruth [a,b,c] x := by
  rcases current_cnf_common_orient_cases a b c key out h with rfl|rfl|rfl|rfl|rfl|rfl <;>
    simp [cnfSignedTruth,Bool.or_assoc,Bool.or_comm,Bool.or_left_comm]

theorem current_cnf_common_orient_members (a b c : Int) (key : Nat × Nat) (out : List Int)
    (h : cnfCommonOrient a b c key=some out) (lit : Int) : lit∈out ↔ lit∈[a,b,c] := by
  rcases current_cnf_common_orient_cases a b c key out h with rfl|rfl|rfl|rfl|rfl|rfl <;>
    simp [or_assoc,or_comm,or_left_comm]

end CryptoQUBO
