module
public import CryptoQUBO.CurrentCnfProducerRoots
public import CryptoQUBO.CurrentPesProducerAppend
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfProducerRawInputCoefficients (n : Nat) : Int × Int × Int :=
  (-(n : Int)+1,1,(n : Int)*((n : Int)-1)/2)

def cnfProducerRawSubvars (n : Nat) : List Int :=
  (List.range (cnfSourceAuxWidth n-1)).map (fun i=>(2 : Int)*(2^i : Nat)) ++
    if cnfSourceAuxWidth n=0 then [] else [(n : Int)-(2^cnfSourceAuxWidth n : Nat)]

def cnfProducerSubvarAt (n : Nat) (i : Fin (cnfSourceAuxWidth n)) : Int :=
  (cnfProducerRawSubvars n)[i.val]?.getD 0

def cnfProducerBaseAt (n : Nat) (p : Int) : Int :=
  let b:=cnfProducerRawInputCoefficients n
  b.1*p+b.2.1*p*(p-1)/2+b.2.2

def cnfProducerDiagonal (n : Nat) (i : Fin (cnfSourceAuxWidth n)) : Int :=
  let w:=(cnfProducerWeight n (cnfSourceAuxWidth n) i : Int)
  w*(w-(2*(n : Int)-1))/2

def cnfProducerMixedAt (n p : Nat) : Int :=
  ∑ i, ∑ j, if i<j ∧ p∈pesCoverSeedSet n (cnfSourceAuxWidth n) i ∧
    p∈pesCoverSeedSet n (cnfSourceAuxWidth n) j then
      cnfProducerSubvarAt n i*cnfProducerSubvarAt n j else 0

theorem current_cnf_producer_raw_subvars (n : Nat) (hn : 2≤n) :
    cnfProducerRawSubvars n=(cnfProducerWeights n (cnfSourceAuxWidth n)).map
      (fun w : Nat=>(w : Int)) := by
  have hl:=(current_cnf_producer_dimension n hn).1
  unfold cnfProducerRawSubvars cnfProducerWeights
  rw [List.map_append,List.map_map]
  by_cases hw : cnfSourceAuxWidth n=0
  · simp [hw]
  · simp only [hw,↓reduceIte,List.map_cons,List.map_nil,Nat.cast_sub hl]
    congr 1
    apply List.map_congr_left
    intro i _
    simp [Function.comp_def,Nat.pow_succ,Nat.cast_mul,Int.mul_comm]

theorem current_cnf_producer_subvar_lookup (n : Nat) (hn : 2≤n)
    (i : Fin (cnfSourceAuxWidth n)) :
    cnfProducerSubvarAt n i=(cnfProducerWeight n (cnfSourceAuxWidth n) i : Int) := by
  rw [cnfProducerSubvarAt,current_cnf_producer_raw_subvars n hn,
    current_cnf_producer_weights_literal]
  simp

theorem current_cnf_producer_register_cast (n width : Nat) (s : Assignment width) :
    (cnfProducerRegisterValue n width s : Int)=
      ∑ i, (cnfProducerWeight n width i : Int)*bit (s i) := by
  simp [cnfProducerRegisterValue,Nat.cast_sum,Nat.cast_mul,natBit_cast]

theorem current_cnf_producer_double_half_pred (z : Int) :
    2*(z*(z-1)/2)=z*(z-1) := by
  obtain ⟨k,hk⟩:=Int.even_mul_pred_self z
  omega

theorem current_cnf_producer_double_half_diagonal (n w : Int) :
    2*(w*(w-(2*n-1))/2)=w^2-(2*n-1)*w := by
  obtain ⟨k,hk⟩:=Int.even_mul_succ_self w
  have he : w*(w-(2*n-1))=w*(w+1)-2*n*w := by ring
  have hd : w*(w-(2*n-1))=2*(k-n*w) := by rw [he,hk]; ring
  rw [hd]
  have hh : 2*(k-n*w)/2=k-n*w := by omega
  rw [hh]
  nlinarith [hk]

theorem current_cnf_producer_base_double (n : Nat) (p : Int) :
    2*cnfProducerBaseAt n p=(p-(n : Int))*(p-(n : Int)+1) := by
  have hp:=current_cnf_producer_double_half_pred p
  have hn:=current_cnf_producer_double_half_pred (n : Int)
  unfold cnfProducerBaseAt cnfProducerRawInputCoefficients
  dsimp
  simp only [one_mul]
  nlinarith

theorem current_cnf_producer_diagonal_double (n : Nat)
    (i : Fin (cnfSourceAuxWidth n)) :
    2*cnfProducerDiagonal n i=
      (cnfProducerWeight n (cnfSourceAuxWidth n) i : Int)^2-
        (2*(n : Int)-1)*(cnfProducerWeight n (cnfSourceAuxWidth n) i : Int) :=
  current_cnf_producer_double_half_diagonal _ _

theorem current_cnf_producer_polynomial_expansion (n : Nat) (hn : 2≤n)
    (p : Int) (s : Assignment (cnfSourceAuxWidth n)) :
    2*(cnfProducerBaseAt n p+
      p*(∑ i, cnfProducerSubvarAt n i*bit (s i))+
      (∑ i, cnfProducerDiagonal n i*bit (s i))+
      (∑ i, ∑ j, if i<j then cnfProducerSubvarAt n i*cnfProducerSubvarAt n j*
        bit (s i)*bit (s j) else 0))=
      cnfProducerTwiceEnergy n (cnfSourceAuxWidth n) p s := by
  simp_rw [current_cnf_producer_subvar_lookup n hn]
  let w : Fin (cnfSourceAuxWidth n) → Int:=fun i=>(cnfProducerWeight n (cnfSourceAuxWidth n) i : Int)
  have hw:=current_pes_producer_weighted_square (cnfSourceAuxWidth n) w s
  have hd : 2*(∑ i, cnfProducerDiagonal n i*bit (s i))=
      (∑ i, (w i)^2*bit (s i))-(2*(n : Int)-1)*(∑ i, w i*bit (s i)) := by
    have hi : ∀ i, 2*(cnfProducerDiagonal n i*bit (s i))=
        (w i)^2*bit (s i)-(2*(n : Int)-1)*(w i*bit (s i)) := by
      intro i
      rw [← mul_assoc,current_cnf_producer_diagonal_double]
      change ((w i)^2-(2*(n : Int)-1)*w i)*bit (s i)=_
      ring
    rw [Finset.mul_sum]
    simp_rw [hi,Finset.sum_sub_distrib]
    rw [Finset.mul_sum]
  have hb:=current_cnf_producer_base_double n p
  unfold cnfProducerTwiceEnergy
  rw [current_cnf_producer_register_cast]
  change 2*(cnfProducerBaseAt n p+p*(∑ i,w i*bit (s i))+
    (∑ i,cnfProducerDiagonal n i*bit (s i))+
    (∑ i,∑ j,if i<j then w i*w j*bit (s i)*bit (s j) else 0))=
      (p-(n : Int)+(∑ i,w i*bit (s i)))*(p-(n : Int)+(∑ i,w i*bit (s i))+1)
  nlinarith [hw,hd,hb]

end CryptoQUBO
