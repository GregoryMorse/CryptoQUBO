module
public import CryptoQUBO.CurrentIlpNumericalRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def ilpAllsubsSourceCode (n m : Nat) (full : List Int) (j : Fin m) : Int :=
  ∑ i : Fin (2^n),((full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0) <<< i.val

def ilpAllsubsReadTable (n m : Nat) (full : List Int) (i : Fin (2^n)) (j : Fin m) : Bool :=
  decide ((full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0=1)

def ilpAllsubsTableCode {n m : Nat} (table : Fin (2^n) → Fin m → Bool) (j : Fin m) : Nat :=
  ∑ i : Fin (2^n),natBit (table i j) <<< i.val

theorem current_ilp_allsubs_table_code_binary {n m : Nat}
    (table : Fin (2^n) → Fin m → Bool) (j : Fin m) :
    ilpAllsubsTableCode table j=binaryValue (2^n) (fun i => table i j) := by
  rw [manuscript_binary_value_weighted_sum]
  simp [ilpAllsubsTableCode,Nat.shiftLeft_eq,Nat.mul_comm]

theorem current_ilp_allsubs_table_code_bit {n m : Nat}
    (table : Fin (2^n) → Fin m → Bool) (i : Fin (2^n)) (j : Fin m) :
    Nat.testBit (ilpAllsubsTableCode table j) i.val=table i j := by
  rw [current_ilp_allsubs_table_code_binary]
  exact congrFun (covering_source_bits_binary_value (2^n) (fun i => table i j)) i

theorem current_ilp_allsubs_table_code_function {n m : Nat}
    (table : Fin (2^n) → Fin m → Bool) (u : Assignment n) (j : Fin m) :
    ilpFunctionBits (ilpAllsubsTableCode table) u j=
      table ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩ j := by
  change Nat.testBit (ilpAllsubsTableCode table j) (cnfNaryTruthIndex n u)=_
  exact current_ilp_allsubs_table_code_bit table
    ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩ j

theorem current_ilp_allsubs_table_index (n m : Nat) (full : List Int)
    (hlen : (n+m)*(n+m+1)/2+1+2^n*m≤full.length)
    (i : Fin (2^n)) (j : Fin m) :
    (n+m)*(n+m+1)/2+1+i.val*m+j.val<full.length := by
  have hi := i.isLt
  have hj := j.isLt
  nlinarith

theorem current_ilp_binary_integer (v : Int) (hv : 0≤v ∧ v≤1) :
    v=bit (decide (v=1)) := by
  by_cases he : v=1
  · simp [he,bit]
  · have hz : v=0 := by omega
    simp [hz,bit]

theorem current_ilp_allsubs_source_code_table (n m : Nat) (full : List Int)
    (hb : ∀ (i : Fin (2^n)) (j : Fin m),
      let v := (full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0
      0≤v ∧ v≤1) (j : Fin m) :
    ilpAllsubsSourceCode n m full j=(ilpAllsubsTableCode (ilpAllsubsReadTable n m full) j:Int) := by
  rw [current_ilp_allsubs_table_code_binary,manuscript_binary_value_weighted_sum]
  unfold ilpAllsubsSourceCode
  push_cast
  apply Finset.sum_congr rfl
  intro i _
  rw [Int.shiftLeft_eq',current_ilp_binary_integer _ (hb i j)]
  unfold ilpAllsubsReadTable
  cases he : decide ((full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0=1) <;>
    simp_all [bit,natBit]

theorem current_ilp_allsubs_source_code_nat (n m : Nat) (full : List Int)
    (hb : ∀ (i : Fin (2^n)) (j : Fin m),
      let v := (full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0
      0≤v ∧ v≤1) (j : Fin m) :
    (ilpAllsubsSourceCode n m full j).toNat=
      ilpAllsubsTableCode (ilpAllsubsReadTable n m full) j := by
  rw [current_ilp_allsubs_source_code_table n m full hb]
  exact Int.toNat_natCast _

theorem current_ilp_allsubs_source_code_function (n m : Nat) (full : List Int)
    (hb : ∀ (i : Fin (2^n)) (j : Fin m),
      let v := (full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0
      0≤v ∧ v≤1) (u : Assignment n) (j : Fin m) :
    ilpFunctionBits (fun k => (ilpAllsubsSourceCode n m full k).toNat) u j=
      ilpAllsubsReadTable n m full
        ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩ j := by
  have he : (fun k => (ilpAllsubsSourceCode n m full k).toNat)=
      ilpAllsubsTableCode (ilpAllsubsReadTable n m full) :=
    funext (current_ilp_allsubs_source_code_nat n m full hb)
  rw [he]
  exact current_ilp_allsubs_table_code_function _ u j

end CryptoQUBO
