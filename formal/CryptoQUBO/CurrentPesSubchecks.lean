module
public import CryptoQUBO.CurrentPesProducerEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Literal negative check expression, retaining actual fields and mask selection. -/
def pesProducerSubcheckValue (n p mask : Nat) : Int :=
  -(pesProducerBaseAt n p+
    (p : Int)*(∑ i, if (mask &&& 2^i.val)≠0 then pesProducerSubvarAt n i else 0)+
    (∑ i : Fin (pesProducerWidth n), if (mask &&& 2^i.val)≠0 then (pesProducerRawIsolates n)[i.val]?.getD 0 else 0)+
    (∑ i, ∑ j, if i<j ∧ (mask &&& 2^i.val)≠0 ∧ (mask &&& 2^j.val)≠0 then pesProducerSubvarAt n i*pesProducerSubvarAt n j/2 else 0))

def pesProducerSubcheckRow (n p : Nat) : List Int :=
  (List.range (2^pesProducerWidth n)).map (pesProducerSubcheckValue n p)

def pesProducerSubchecks (n : Nat) : List (List Int) :=
  (List.range (n+1)).map (pesProducerSubcheckRow n)

theorem current_pes_subcheck_mask_value (mask k : Nat) (v : Int) :
    (if (mask &&& 2^k)≠0 then v else 0)=v*bit (Nat.testBit mask k) := by
  simp only [covering_source_bitmask_iff]
  cases hb : Nat.testBit mask k <;> simp [bit]

theorem current_pes_subcheck_mixed_mask (n mask : Nat)
    (i j : Fin (pesProducerWidth n)) :
    (if i<j ∧ (mask &&& 2^i.val)≠0 ∧ (mask &&& 2^j.val)≠0 then pesProducerSubvarAt n i*pesProducerSubvarAt n j/2 else 0)=
      if i<j then pesProducerSubvarAt n i*pesProducerSubvarAt n j/2*
        bit (coveringSourceBits (pesProducerWidth n) mask i)*bit (coveringSourceBits (pesProducerWidth n) mask j) else 0 := by
  simp only [covering_source_bitmask_iff,coveringSourceBits]
  by_cases h : i<j <;> cases hi : Nat.testBit mask i.val <;> cases hj : Nat.testBit mask j.val <;> simp [h,bit]

theorem current_pes_subcheck_actual_energy (n p mask : Nat) :
    pesProducerSubcheckValue n p mask=
      -pesProducerActualEnergy n p (coveringSourceBits (pesProducerWidth n) mask) := by
  unfold pesProducerSubcheckValue pesProducerActualEnergy
  simp_rw [current_pes_subcheck_mask_value,current_pes_subcheck_mixed_mask]
  rfl

theorem current_pes_subcheck_square (n p mask : Nat) (hn : 1≤n) :
    pesProducerSubcheckValue n p mask=
      -((p : Int)-pesProducerHighOdd n+2*(pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n)
        (coveringSourceBits (pesProducerWidth n) mask) : Nat))^2 := by
  rw [current_pes_subcheck_actual_energy,current_pes_actual_generated_square n p hn]

theorem current_pes_subcheck_row_length (n p : Nat) :
    (pesProducerSubcheckRow n p).length=2^pesProducerWidth n := by simp [pesProducerSubcheckRow]

theorem current_pes_subcheck_row_lookup (n p mask : Nat) (hm : mask<2^pesProducerWidth n) :
    (pesProducerSubcheckRow n p)[mask]?=some (pesProducerSubcheckValue n p mask) := by
  simp [pesProducerSubcheckRow,List.getElem?_range hm]

theorem current_pes_subcheck_population_length (n : Nat) :
    (pesProducerSubchecks n).length=n+1 := by simp [pesProducerSubchecks]

theorem current_pes_subcheck_population_lookup (n p : Nat) (hp : p≤n) :
    (pesProducerSubchecks n)[p]?=some (pesProducerSubcheckRow n p) := by
  simp [pesProducerSubchecks,List.getElem?_range (by omega : p<n+1)]

theorem current_pes_subcheck_even_negative (n p mask : Nat) (hn : 1≤n) (he : p%2=0) :
    pesProducerSubcheckValue n p mask<0 := by
  rw [current_pes_subcheck_actual_energy]
  have h:=current_pes_actual_even_separation n p hn he (coveringSourceBits (pesProducerWidth n) mask)
  omega

theorem current_pes_subcheck_nonpositive (n p mask : Nat) (hn : 1≤n) :
    pesProducerSubcheckValue n p mask≤0 := by
  rw [current_pes_subcheck_actual_energy]
  have h:=current_pes_actual_nonnegative n p hn (coveringSourceBits (pesProducerWidth n) mask)
  omega

theorem current_pes_subcheck_odd_zero_exists (n p : Nat) (hn : 1≤n)
    (hp : p≤n) (ho : p%2=1) :
    ∃ mask, mask<2^pesProducerWidth n ∧ pesProducerSubcheckValue n p mask=0 := by
  let s:=pesOddSeedBits n (pesProducerWidth n) p
  have hz:=current_pes_actual_odd_witness n p hn (by omega) hp ho
  refine ⟨binaryValue (pesProducerWidth n) s,binaryValue_bound _ s,?_⟩
  rw [current_pes_subcheck_actual_energy,covering_source_bits_binary_value]
  simpa [s] using congrArg Neg.neg hz

theorem current_pes_subcheck_source_assertion (n : Nat) (hn : 1≤n) (p : Fin (n+1)) :
    if p.val%2=0 then
      ∀ y∈pesProducerSubcheckRow n p.val, y<0
    else 0∈pesProducerSubcheckRow n p.val ∧ ∀ y∈pesProducerSubcheckRow n p.val, y≤0 := by
  have hpn : p.val≤n := by have h:=p.isLt; omega
  by_cases he : p.val%2=0
  · simp only [he,↓reduceIte]
    intro y hy
    obtain ⟨mask,_,rfl⟩:=List.mem_map.mp hy
    exact current_pes_subcheck_even_negative n p.val mask hn he
  · simp only [he,↓reduceIte]
    obtain ⟨mask,hm,hz⟩:=current_pes_subcheck_odd_zero_exists n p.val hn hpn (by omega)
    refine ⟨List.mem_map.mpr ⟨mask,by simpa using hm,hz⟩,?_⟩
    intro y hy
    obtain ⟨j,_,rfl⟩:=List.mem_map.mp hy
    exact current_pes_subcheck_nonpositive n p.val j hn

theorem current_pes_subcheck_even_mask (p : Nat) : (p &&& 1)=0 ↔ p%2=0 := by
  have ho:=covering_source_bitmask_iff p 0
  simp only [Nat.pow_zero,Nat.testBit_zero,decide_eq_true_eq] at ho
  constructor
  · intro h
    have hn : ¬p%2=1 := by intro hx; exact (ho.mpr hx) h
    omega
  · intro h
    by_contra he
    have hx:=ho.mp he; omega

theorem current_pes_subcheck_source_mask_assertion (n : Nat) (hn : 1≤n) (p : Fin (n+1)) :
    if (p.val &&& 1)=0 then ∀ y∈pesProducerSubcheckRow n p.val, y<0
    else 0∈pesProducerSubcheckRow n p.val ∧ ∀ y∈pesProducerSubcheckRow n p.val, y≤0 := by
  simp only [current_pes_subcheck_even_mask]
  exact current_pes_subcheck_source_assertion n hn p

end CryptoQUBO
