module
public import CryptoQUBO.CurrentPesProducerAppend
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Actual generated fields, with the proved sequential list still used for lookup. -/
def pesProducerActualCoefficients (n : Nat) : PesEmissionCoefficients n (pesProducerWidth n) :=
  {constant:=(pesProducerRawInputCoefficients n).2.2
   inputLinear:=(pesProducerRawInputCoefficients n).1
   inputPair:=(pesProducerRawInputCoefficients n).2.1
   inputAuxiliary:=pesProducerSubvarAt n
   auxiliaryLinear:=fun i=>(pesProducerRawIsolates n)[i.val]?.getD 0
   auxiliaryPair:=fun i j=>pesProducerSubvarAt n i*pesProducerSubvarAt n j/2}

def pesProducerActualEnergy (n p : Nat) (s : Assignment (pesProducerWidth n)) : Int :=
  pesProducerBaseAt n p+(p : Int)*(∑ i, pesProducerSubvarAt n i*bit (s i))+
    (∑ i, (pesProducerRawIsolates n)[i.val]?.getD 0*bit (s i))+
    (∑ i, ∑ j, if i<j then pesProducerSubvarAt n i*pesProducerSubvarAt n j/2*bit (s i)*bit (s j) else 0)

theorem current_pes_actual_generated_square (n p : Nat) (hn : 1≤n)
    (s : Assignment (pesProducerWidth n)) :
    pesProducerActualEnergy n p s=
      ((p : Int)-pesProducerHighOdd n+2*(pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n) s : Nat))^2 := by
  unfold pesProducerActualEnergy
  simp_rw [current_pes_append_final_lookup]
  exact current_pes_producer_square_expansion n p hn s

theorem current_pes_actual_nonnegative (n p : Nat) (hn : 1≤n)
    (s : Assignment (pesProducerWidth n)) : 0≤pesProducerActualEnergy n p s := by
  rw [current_pes_actual_generated_square n p hn]; exact Int.sq_nonneg _

theorem current_pes_actual_even_separation (n p : Nat) (hn : 1≤n) (hp : p%2=0)
    (s : Assignment (pesProducerWidth n)) : 1≤pesProducerActualEnergy n p s := by
  rw [current_pes_actual_generated_square n p hn,current_pes_producer_highest_odd n hn]
  have hne : (p : Int)-(2*(pesProducerCap n : Int)+1)+
      2*(pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n) s : Nat)≠0 := by omega
  rcases lt_or_gt_of_ne hne with h|h <;> nlinarith

theorem current_pes_actual_odd_witness (n p : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (hodd : p%2=1) :
    pesProducerActualEnergy n p (pesOddSeedBits n (pesProducerWidth n) p)=0 := by
  rw [current_pes_actual_generated_square n p hn,current_pes_seed_source_odd_root n p hn hp hpn hodd]
  rfl

theorem current_pes_actual_even_unit_witness (n p : Nat) (hn : 1≤n)
    (hpn : p≤n) (heven : p%2=0) :
    ∃ s, pesProducerActualEnergy n p s=1 := by
  by_cases hz : p=0
  · subst p
    refine ⟨pesOddSeedBits n (pesProducerWidth n) 1,?_⟩
    have hr:=current_pes_seed_source_odd_root n 1 hn (by omega) hn (by decide)
    rw [current_pes_actual_generated_square n 0 hn]
    have he : (0 : Int)-pesProducerHighOdd n+2*(pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n)
        (pesOddSeedBits n (pesProducerWidth n) 1) : Nat) = -1 := by omega
    simp only [Nat.cast_zero]
    rw [he]; rfl
  · have hq : 1≤p-1 := by omega
    have hqn : p-1≤n := by omega
    have hodd : (p-1)%2=1 := by omega
    refine ⟨pesOddSeedBits n (pesProducerWidth n) (p-1),?_⟩
    have hr:=current_pes_seed_source_odd_root n (p-1) hn hq hqn hodd
    rw [current_pes_actual_generated_square n p hn]
    have he : (p : Int)-pesProducerHighOdd n+2*(pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n)
        (pesOddSeedBits n (pesProducerWidth n) (p-1)) : Nat) = 1 := by omega
    rw [he]; rfl

theorem current_pes_actual_scalar_unit_cost (n : Nat) (hn : 1≤n) :
    RealizesCost (fun (p : Fin (n+1)) (s : Assignment (pesProducerWidth n))=>pesProducerActualEnergy n p.val s)
      (fun p=>if p.val%2=1 then 0 else 1) := by
  refine ⟨?_,?_⟩
  · intro p s
    by_cases ho : p.val%2=1
    · simp only [ho,↓reduceIte]; exact current_pes_actual_nonnegative n p.val hn s
    · simp only [ho,↓reduceIte]
      exact current_pes_actual_even_separation n p.val hn (by omega) s
  · intro p
    have hb:=p.isLt
    by_cases ho : p.val%2=1
    · simp only [ho,↓reduceIte]
      exact ⟨pesOddSeedBits n (pesProducerWidth n) p.val,current_pes_actual_odd_witness n p.val hn (by omega) (by omega) ho⟩
    · simp only [ho,↓reduceIte]
      exact current_pes_actual_even_unit_witness n p.val hn (by omega) (by omega)

theorem current_pes_actual_input_pair_population (n : Nat) (x : Assignment n) :
    (∑ i, ∑ j, if i<j then 2*bit (x i)*bit (x j) else 0)=
      (population n x : Int)*((population n x : Int)-1) := by
  have he:=current_pes_producer_weighted_square n (fun _=>(1 : Int)) x
  have hs : (∑ i, bit (x i))=(population n x : Int) := by
    rw [manuscript_population_finset_sum]; simp [Nat.cast_sum,natBit_cast]
  simp only [one_mul,one_pow] at he
  rw [hs] at he
  have hp : (∑ i, ∑ j, if i<j then 2*bit (x i)*bit (x j) else 0)=
      2*(∑ i, ∑ j, if i<j then bit (x i)*bit (x j) else 0) := by
    rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro i _
    rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro j _
    by_cases h : i<j <;> simp [h,mul_assoc]
  rw [hp]; nlinarith [he]

theorem current_pes_actual_polynomial_population (n : Nat) (hn : 1≤n)
    (x : Assignment n) (s : Assignment (pesProducerWidth n)) :
    pesEmissionPolynomial (pesProducerActualCoefficients n) x s=
      pesProducerActualEnergy n (population n x) s := by
  have hs : (∑ i, bit (x i))=(population n x : Int) := by
    rw [manuscript_population_finset_sum]; simp [Nat.cast_sum,natBit_cast]
  unfold pesEmissionPolynomial pesProducerActualCoefficients pesProducerActualEnergy pesProducerBaseAt
  rw [current_pes_producer_input_coefficients n hn]
  dsimp only
  have hl : (∑ i, (1-2*pesProducerHighOdd n)*bit (x i))=
      (1-2*pesProducerHighOdd n)*(population n x : Int) := by rw [← Finset.mul_sum,hs]
  have hc : (∑ i, ∑ j, pesProducerSubvarAt n j*bit (x i)*bit (s j))=
      (population n x : Int)*(∑ j, pesProducerSubvarAt n j*bit (s j)) := by
    have hp : ∀ i j, pesProducerSubvarAt n j*bit (x i)*bit (s j)=
        bit (x i)*(pesProducerSubvarAt n j*bit (s j)) := by intro i j; ring
    simp_rw [hp,← Finset.mul_sum]
    rw [← Finset.sum_mul,hs]
  rw [hl,current_pes_actual_input_pair_population,hc,current_pes_producer_input_pair_division]
  ring

theorem current_pes_actual_signed_emission_square {n N : Nat} (hn : 1≤n)
    (flags : Assignment n) (inputs : Fin n → Fin N)
    (aux : Fin (pesProducerWidth n) → Fin N) (x : Assignment N) :
    termsEval (pesEmissionTerms (pesProducerActualCoefficients n) flags inputs aux) x=
      ((population n (fun i=>Bool.xor (x (inputs i)) (flags i)) : Int)-pesProducerHighOdd n+
        2*(pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n) (fun j=>x (aux j)) : Nat))^2 := by
  rw [current_pes_emission_signed_polynomial,current_pes_actual_polynomial_population n hn,
    current_pes_actual_generated_square n _ hn]

end CryptoQUBO
