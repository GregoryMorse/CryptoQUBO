module
public import CryptoQUBO.CurrentCnfProducerAppend
public import CryptoQUBO.CurrentPesProducerPacket
public import CryptoQUBO.CurrentPesProducerEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfProducerRawMixedList (n : Nat) : List Int :=
  (pesProducerRawPairStream (cnfSourceAuxWidth n)).map (fun p=>
    (cnfProducerRawSubvars n)[p.1]?.getD 0*(cnfProducerRawSubvars n)[p.2]?.getD 0)

def cnfProducerReturnedPacket (n : Nat) :
    List (Finset Nat) × (Int × Int × Int) × List Int × List Int × List Int :=
  (List.ofFn (pesCoverSeedSet n (cnfSourceAuxWidth n)),cnfProducerRawInputCoefficients n,
    cnfProducerRawSubvars n,cnfProducerRawIsolates n,cnfProducerRawMixedList n)

theorem current_cnf_return_mixed_order (n : Nat) :
    cnfProducerRawMixedList n=(pesEmissionUpperPairs (cnfSourceAuxWidth n)).map
      (fun p=>cnfProducerSubvarAt n p.1*cnfProducerSubvarAt n p.2) := by
  rw [cnfProducerRawMixedList,current_pes_packet_pair_order,List.map_map]
  rfl

theorem current_cnf_return_mixed_length (n : Nat) :
    (cnfProducerRawMixedList n).length=cnfSourceAuxWidth n*(cnfSourceAuxWidth n-1)/2 := by
  rw [cnfProducerRawMixedList,List.length_map,current_pes_packet_pair_length]

theorem current_cnf_return_mixidx_lookup (n idx : Nat) :
    (cnfProducerRawMixedList n)[idx]?=
      ((pesProducerRawPairStream (cnfSourceAuxWidth n))[idx]?).map (fun p=>
        (cnfProducerRawSubvars n)[p.1]?.getD 0*(cnfProducerRawSubvars n)[p.2]?.getD 0) := by
  simp [cnfProducerRawMixedList]

theorem current_cnf_return_subvar_length (n : Nat) (hn : 2≤n) :
    (cnfProducerRawSubvars n).length=cnfSourceAuxWidth n := by
  rw [current_cnf_producer_raw_subvars n hn,current_cnf_producer_weights_literal]
  simp

theorem current_cnf_return_packet_normalized (n : Nat) (hn : 2≤n) :
    cnfProducerReturnedPacket n=
      (List.ofFn (pesCoverSeedSet n (cnfSourceAuxWidth n)),cnfProducerRawInputCoefficients n,
       List.ofFn (fun j : Fin (cnfSourceAuxWidth n)=>(cnfProducerWeight n (cnfSourceAuxWidth n) j : Int)),
       List.ofFn (cnfProducerDiagonal n),
       (pesEmissionUpperPairs (cnfSourceAuxWidth n)).map
         (fun p=>cnfProducerSubvarAt n p.1*cnfProducerSubvarAt n p.2)) := by
  rw [cnfProducerReturnedPacket,current_cnf_return_mixed_order,
    current_cnf_producer_raw_subvars n hn,current_cnf_producer_weights_literal,
    List.map_ofFn,current_cnf_append_final_literal]
  rfl

theorem current_cnf_return_width_zero :
    cnfProducerReturnedPacket 2=([],(-1,1,1),[],[],[]) := by
  norm_num [cnfProducerReturnedPacket,cnfSourceAuxWidth,cnfProducerRawInputCoefficients,
    cnfProducerRawSubvars,cnfProducerRawMixedList,pesProducerRawPairStream,
    current_cnf_append_zero_width 2 (by omega)]

def cnfProducerActualCoefficients (n : Nat) : PesEmissionCoefficients n (cnfSourceAuxWidth n) :=
  {constant:=(cnfProducerRawInputCoefficients n).2.2
   inputLinear:=(cnfProducerRawInputCoefficients n).1
   inputPair:=(cnfProducerRawInputCoefficients n).2.1
   inputAuxiliary:=cnfProducerSubvarAt n
   auxiliaryLinear:=fun i=>(cnfProducerRawIsolates n)[i.val]?.getD 0
   auxiliaryPair:=fun i j=>cnfProducerSubvarAt n i*cnfProducerSubvarAt n j}

def cnfProducerActualEnergy (n : Nat) (p : Int) (s : Assignment (cnfSourceAuxWidth n)) : Int :=
  cnfProducerBaseAt n p+p*(∑ i,cnfProducerSubvarAt n i*bit (s i))+
    (∑ i,(cnfProducerRawIsolates n)[i.val]?.getD 0*bit (s i))+
    (∑ i,∑ j,if i<j then cnfProducerSubvarAt n i*cnfProducerSubvarAt n j*bit (s i)*bit (s j) else 0)

theorem current_cnf_return_actual_double (n : Nat) (hn : 2≤n)
    (p : Int) (s : Assignment (cnfSourceAuxWidth n)) :
    2*cnfProducerActualEnergy n p s=cnfProducerTwiceEnergy n (cnfSourceAuxWidth n) p s := by
  unfold cnfProducerActualEnergy
  simp_rw [current_cnf_append_final_lookup]
  exact current_cnf_producer_polynomial_expansion n hn p s

theorem current_cnf_return_actual_nonnegative (n : Nat) (hn : 2≤n)
    (p : Int) (s : Assignment (cnfSourceAuxWidth n)) : 0≤cnfProducerActualEnergy n p s := by
  have he:=current_cnf_return_actual_double n hn p s
  have hb:=current_cnf_producer_twice_energy_nonnegative n _ p s
  omega

theorem current_cnf_return_actual_zero_iff (n : Nat) (hn : 2≤n)
    (p : Int) (s : Assignment (cnfSourceAuxWidth n)) :
    cnfProducerActualEnergy n p s=0 ↔ cnfProducerTwiceEnergy n (cnfSourceAuxWidth n) p s=0 := by
  have he:=current_cnf_return_actual_double n hn p s
  omega

theorem current_cnf_return_actual_encodes (n : Nat) (hn : 2≤n) :
    Encodes (cnfProducerActualEnergy n) (fun p=>1≤p ∧ p≤(n : Int)) := by
  refine ⟨fun p s=>current_cnf_return_actual_nonnegative n hn p s,?_⟩
  intro p
  have h:=(current_cnf_producer_twice_energy_encodes n hn).zero_iff p
  simpa only [current_cnf_return_actual_zero_iff n hn] using h

theorem current_cnf_return_selection_zero (n p : Nat) (hn : 2≤n)
    (hp : 1≤p) (hpn : p≤n) :
    cnfProducerActualEnergy n p (cnfProducerSelection n p)=0 := by
  rw [current_cnf_return_actual_zero_iff n hn]
  exact current_cnf_producer_selection_zero n p hn hp hpn

theorem current_cnf_return_outside_positive (n : Nat) (hn : 2≤n)
    (p : Int) (s : Assignment (cnfSourceAuxWidth n)) (hout : p<1 ∨ (n : Int)<p) :
    0<cnfProducerActualEnergy n p s := by
  have he:=current_cnf_return_actual_double n hn p s
  have hp:=current_cnf_producer_outside_positive n hn p s hout
  omega

theorem current_cnf_return_false_unit_witness (n : Nat) (hn : 2≤n) :
    cnfProducerActualEnergy n 0 (cnfProducerSelection n 1)=1 := by
  have hr:=current_cnf_producer_seed_roots n 1 hn (by omega) (by omega)
  have hb:=current_cnf_producer_register_bound n hn (cnfProducerSelection n 1)
  rw [← current_cnf_producer_selection_exact n 1 hn (by omega) (by omega)] at hr
  dsimp at hr
  have hw : (cnfProducerRegisterValue n (cnfSourceAuxWidth n) (cnfProducerSelection n 1) : Int)=
      (n : Int)-2 := by omega
  have he:=current_cnf_return_actual_double n hn 0 (cnfProducerSelection n 1)
  unfold cnfProducerTwiceEnergy at he
  rw [hw] at he
  nlinarith

theorem current_cnf_return_scalar_unit_cost (n : Nat) (hn : 2≤n) :
    RealizesCost (fun (p : Fin (n+1)) s=>cnfProducerActualEnergy n p.val s)
      (fun p=>if p.val=0 then 1 else 0) := by
  refine ⟨?_,?_⟩
  · intro p s
    by_cases hp : p.val=0
    · simp only [hp,↓reduceIte,Nat.cast_zero]
      have h:=current_cnf_return_outside_positive n hn 0 s (by omega)
      omega
    · simp only [hp,↓reduceIte]
      exact current_cnf_return_actual_nonnegative n hn _ s
  · intro p
    by_cases hp : p.val=0
    · simp only [hp,↓reduceIte,Nat.cast_zero]
      exact ⟨cnfProducerSelection n 1,current_cnf_return_false_unit_witness n hn⟩
    · simp only [hp,↓reduceIte]
      exact ⟨cnfProducerSelection n p.val,
        current_cnf_return_selection_zero n p.val hn (by omega) (by have h:=p.isLt; omega)⟩

theorem current_cnf_return_input_pair_population (n : Nat) (x : Assignment n) :
    (∑ i,∑ j,if i<j then bit (x i)*bit (x j) else 0)=
      (population n x : Int)*((population n x : Int)-1)/2 := by
  have he:=current_pes_actual_input_pair_population n x
  have hd : (∑ i,∑ j,if i<j then 2*bit (x i)*bit (x j) else 0)=
      2*(∑ i,∑ j,if i<j then bit (x i)*bit (x j) else 0) := by
    rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro i _
    rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro j _
    by_cases h : i<j <;> simp [h,mul_assoc]
  rw [hd] at he
  omega

theorem current_cnf_return_polynomial_population (n : Nat) (x : Assignment n)
    (s : Assignment (cnfSourceAuxWidth n)) :
    pesEmissionPolynomial (cnfProducerActualCoefficients n) x s=
      cnfProducerActualEnergy n (population n x) s := by
  have hs : (∑ i,bit (x i))=(population n x : Int) := by
    rw [manuscript_population_finset_sum]; simp [Nat.cast_sum,natBit_cast]
  unfold pesEmissionPolynomial cnfProducerActualCoefficients cnfProducerActualEnergy cnfProducerBaseAt
    cnfProducerRawInputCoefficients
  dsimp only
  simp only [one_mul]
  have hl : (∑ i,(-(n : Int)+1)*bit (x i))=(-(n : Int)+1)*(population n x : Int) := by
    rw [← Finset.mul_sum,hs]
  have hc : (∑ i,∑ j,cnfProducerSubvarAt n j*bit (x i)*bit (s j))=
      (population n x : Int)*(∑ j,cnfProducerSubvarAt n j*bit (s j)) := by
    have hp : ∀ i j,cnfProducerSubvarAt n j*bit (x i)*bit (s j)=
        bit (x i)*(cnfProducerSubvarAt n j*bit (s j)) := by intro i j; ring
    simp_rw [hp,← Finset.mul_sum]
    rw [← Finset.sum_mul,hs]
  rw [hl,current_cnf_return_input_pair_population,hc]
  ring

theorem current_cnf_return_signed_emission_double {n N : Nat} (hn : 2≤n)
    (flags : Assignment n) (inputs : Fin n → Fin N)
    (aux : Fin (cnfSourceAuxWidth n) → Fin N) (x : Assignment N) :
    2*termsEval (pesEmissionTerms (cnfProducerActualCoefficients n) flags inputs aux) x=
      cnfProducerTwiceEnergy n (cnfSourceAuxWidth n)
        (population n (fun i=>Bool.xor (x (inputs i)) (flags i))) (fun j=>x (aux j)) := by
  rw [current_pes_emission_signed_polynomial,current_cnf_return_polynomial_population,
    current_cnf_return_actual_double n hn]

end CryptoQUBO
