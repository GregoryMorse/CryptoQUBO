module
public import CryptoQUBO.CurrentCnfNussleinLongWidth
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongClauseCost {n : Nat} (x : Assignment n) : Int :=
  if disjunction n x then 0 else 1

def cnfNussleinLongSquare {n : Nat} (x : Assignment n)
    (s : Assignment (cnfNussleinLongWidth n)) : Int :=
  ((population n x : Int)-(binaryValue (cnfNussleinLongWidth n) s : Int))^2

theorem current_cnf_nusslein_long_square_nonnegative {n : Nat} (x : Assignment n)
    (s : Assignment (cnfNussleinLongWidth n)) : 0≤cnfNussleinLongSquare x s := Int.sq_nonneg _

theorem current_cnf_nusslein_long_step_lower {n : Nat} (x : Assignment n)
    (s : Assignment (cnfNussleinLongWidth n)) :
    cnfNussleinLongClauseCost x≤cnfNussleinLongSquare x s+cnfNussleinLongClauseCost s := by
  have hsq := current_cnf_nusslein_long_square_nonnegative x s
  cases hx : disjunction n x with
  | true =>
    cases hs : disjunction (cnfNussleinLongWidth n) s <;>
      simp only [cnfNussleinLongClauseCost,hx,hs,Bool.false_eq_true,↓reduceIte] <;> omega
  | false =>
    have hp : population n x=0 := by
      have hn : ¬0<population n x := by
        intro h
        have ht := (population_positive_iff n x).mp h
        simp only [hx,Bool.false_eq_true] at ht
      omega
    cases hs : disjunction (cnfNussleinLongWidth n) s with
    | false => simp only [cnfNussleinLongClauseCost,hx,hs,Bool.false_eq_true,↓reduceIte];omega
    | true =>
      have hb := (current_cnf_binary_value_positive _ s).mpr hs
      have hi : (1 : Int)≤(binaryValue (cnfNussleinLongWidth n) s : Int) := by omega
      simp only [cnfNussleinLongClauseCost,hx,hs,Bool.false_eq_true,↓reduceIte,
        cnfNussleinLongSquare,hp,Nat.cast_zero,zero_sub,neg_sq,add_zero]
      have hmul := Int.mul_pos (by omega : (0 : Int)<(binaryValue (cnfNussleinLongWidth n) s : Int))
        (by omega : (0 : Int)<(binaryValue (cnfNussleinLongWidth n) s : Int))
      simp only [pow_two]
      omega

theorem current_cnf_nusslein_long_canonical_square {n : Nat} (x : Assignment n) :
    cnfNussleinLongSquare x (cnfNussleinLongCountBits x)=0 := by
  simp only [cnfNussleinLongSquare,current_cnf_nusslein_long_count_value,sub_self,zero_pow,ne_eq,OfNat.ofNat_ne_zero,not_false_eq_true]

theorem current_cnf_nusslein_long_step_attains {n : Nat} (x : Assignment n) :
    cnfNussleinLongSquare x (cnfNussleinLongCountBits x)+
      cnfNussleinLongClauseCost (cnfNussleinLongCountBits x)=cnfNussleinLongClauseCost x := by
  rw [current_cnf_nusslein_long_canonical_square]
  simp only [cnfNussleinLongClauseCost,current_cnf_nusslein_long_count_truth,zero_add]

theorem current_cnf_nusslein_long_metadata_bit {n : Nat} (x : Assignment n)
    (j : Fin (cnfNussleinLongWidth n)) :
    cnfNussleinLongCountBits x j=true ↔
      population n x∈(Finset.Icc 1 n).filter (fun z => Nat.testBit z j.val=true) := by
  simp only [Finset.mem_filter,Finset.mem_Icc,cnfNussleinLongCountBits,coveringSourceBits]
  constructor
  · intro h
    refine ⟨⟨?_,population_bound n x⟩,h⟩
    by_contra hn
    have he : population n x=0 := by omega
    simp [he] at h
  · exact fun h => h.2

end CryptoQUBO
