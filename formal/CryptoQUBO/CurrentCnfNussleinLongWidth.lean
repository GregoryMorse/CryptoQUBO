module
public import CryptoQUBO.OlderCoveringSelection
public import CryptoQUBO.ManuscriptRegisters
public import Mathlib.Data.Nat.Size
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Exact source: (len(C)+1).bit_length(), including its extra high bit.
def cnfNussleinLongWidth (n : Nat) : Nat := (n+1).size

theorem current_cnf_nusslein_long_width_capacity (n : Nat) : n<2^cnfNussleinLongWidth n := by
  have h := Nat.lt_size_self (n+1)
  unfold cnfNussleinLongWidth
  omega

theorem current_cnf_nusslein_long_width_positive (n : Nat) : 0<cnfNussleinLongWidth n :=
  Nat.size_pos.mpr (by omega)

theorem current_cnf_nusslein_long_width_decreases (n : Nat) (hn : 3<n) :
    cnfNussleinLongWidth n<n := by
  have hp : ∀ k : Nat,4≤k → k+1<2^(k-1) := by
    intro k
    induction k with
    | zero => omega
    | succ k ih =>
      intro hk
      by_cases h : 4≤k
      · have hi := ih h
        have he : k=(k-1)+1 := by omega
        simp only [Nat.add_sub_cancel] at *
        rw [he,Nat.pow_succ]
        omega
      · have he : k=3 := by omega
        subst k
        norm_num
  have hw : (n+1).size≤n-1 := Nat.size_le.mpr (hp n (by omega))
  unfold cnfNussleinLongWidth
  omega

theorem current_cnf_binary_value_positive (n : Nat) (x : Assignment n) :
    0<binaryValue n x ↔ disjunction n x=true := by
  induction n with
  | zero => simp [binaryValue,disjunction]
  | succ n ih =>
    have ht := ih (fun i => x i.succ)
    cases hx : x 0 <;> simp_all [binaryValue,disjunction,natBit] <;> omega

def cnfNussleinLongCountBits {n : Nat} (x : Assignment n) : Assignment (cnfNussleinLongWidth n) :=
  coveringSourceBits (cnfNussleinLongWidth n) (population n x)

theorem current_cnf_nusslein_long_count_value {n : Nat} (x : Assignment n) :
    binaryValue (cnfNussleinLongWidth n) (cnfNussleinLongCountBits x)=population n x := by
  exact covering_binary_value_source_bits _ _
    (lt_of_le_of_lt (population_bound n x) (current_cnf_nusslein_long_width_capacity n))

theorem current_cnf_nusslein_long_count_truth {n : Nat} (x : Assignment n) :
    disjunction (cnfNussleinLongWidth n) (cnfNussleinLongCountBits x)=disjunction n x := by
  have h := current_cnf_binary_value_positive (cnfNussleinLongWidth n) (cnfNussleinLongCountBits x)
  rw [current_cnf_nusslein_long_count_value,population_positive_iff] at h
  cases ha : disjunction (cnfNussleinLongWidth n) (cnfNussleinLongCountBits x) <;>
    cases hb : disjunction n x <;> simp_all

end CryptoQUBO
