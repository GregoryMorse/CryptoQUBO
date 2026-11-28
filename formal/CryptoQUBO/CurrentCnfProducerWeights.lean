module
public import CryptoQUBO.CurrentPesSeedMaxima
public import CryptoQUBO.CurrentCnfLiteralSplitTrace
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Default cnf_linalg_solve subvars, retaining the empty-width branch. -/
def cnfProducerWeights (n width : Nat) : List Nat :=
  (List.range (width-1)).map (fun i=>2^(i+1)) ++
    if width=0 then [] else [n-2^width]

def cnfProducerWeight (n width : Nat) (i : Fin width) : Nat :=
  if i.val+1<width then 2^(i.val+1) else n-2^width

def cnfProducerRegisterValue (n width : Nat) (s : Assignment width) : Nat :=
  ∑ i, cnfProducerWeight n width i*natBit (s i)

theorem current_cnf_producer_width (n : Nat) :
    cnfSourceAuxWidth n=pesProducerWidth n := by
  rw [current_pes_producer_width_floor_log]; rfl

theorem current_cnf_producer_dimension (n : Nat) (hn : 2≤n) :
    2^(cnfSourceAuxWidth n)≤n ∧ n≤2*2^(cnfSourceAuxWidth n) := by
  rw [current_cnf_producer_width]
  exact current_pes_cover_source_dimension_brackets n hn

theorem current_cnf_producer_width_zero (n : Nat) (hn : 2≤n) :
    cnfSourceAuxWidth n=0 ↔ n=2 := by
  rw [current_cnf_producer_width,current_pes_producer_width_zero]; omega

theorem current_cnf_producer_weights_literal (n width : Nat) :
    cnfProducerWeights n width=List.ofFn (cnfProducerWeight n width) := by
  cases width with
  | zero => simp [cnfProducerWeights]
  | succ k =>
    simp only [cnfProducerWeights,Nat.add_sub_cancel,Nat.succ_ne_zero,↓reduceIte]
    rw [current_pes_producer_range_ofFn,List.ofFn_succ']
    simp only [List.concat_eq_append]
    congr 1
    · congr 1; funext i
      have hi : i.val+1<k+1 := by have h:=i.isLt; omega
      simp [cnfProducerWeight,hi]
    · simp [cnfProducerWeight]

theorem current_cnf_producer_weights_length (n width : Nat) :
    (cnfProducerWeights n width).length=width := by
  rw [current_cnf_producer_weights_literal]; simp

theorem current_cnf_producer_register_highest_last (n k : Nat)
    (s : Assignment (k+1)) :
    cnfProducerRegisterValue n (k+1) s=
      2*binaryValue k (manuscriptSplitHighest k s).2 +
        (n-2^(k+1))*natBit (s (Fin.last k)) := by
  rw [cnfProducerRegisterValue,Fin.sum_univ_castSucc,
    manuscript_binary_value_weighted_sum,Finset.mul_sum]
  congr 1
  · apply Finset.sum_congr rfl
    intro i _
    have hi : i.val+1<k+1 := by have h:=i.isLt; omega
    change cnfProducerWeight n (k+1) i.castSucc*natBit (s i.castSucc)=
      2*(2^i.val*natBit (s i.castSucc))
    simp only [cnfProducerWeight,Fin.val_castSucc,hi,↓reduceIte,Nat.pow_succ]
    ring
  · simp [cnfProducerWeight]

theorem current_cnf_producer_decode_weighted (n k z : Nat) (hz : z<2^(k+1)) :
    cnfProducerRegisterValue n (k+1) (coveringSourceBits (k+1) z)=
      2*(z%2^k)+(n-2^(k+1))*(if 2^k≤z then 1 else 0) := by
  obtain ⟨hlo,hbit⟩:=current_pes_seed_decode_split k z hz
  rw [current_cnf_producer_register_highest_last,hlo]
  by_cases h : 2^k≤z
  · rw [hbit.mpr h]; simp [natBit,h]
  · have hf : coveringSourceBits (k+1) z (Fin.last k)=false := by
      cases hb : coveringSourceBits (k+1) z (Fin.last k)
      · rfl
      · exact False.elim (h (hbit.mp hb))
    simp [hf,natBit,h]

/-- Every source cover seed lies in the actual auxiliary register. -/
theorem current_cnf_producer_seed_bound (n width p : Nat)
    (hl : 2^width≤n) (hu : n≤2*2^width) (hp : 1≤p) (hpn : p≤n) :
    pesCoverClosedSeed n width p<2^width := by
  have hpow:=power_two_positive width
  unfold pesCoverClosedSeed
  split_ifs <;> omega

/-- Source seeds select one of the two adjacent roots at every allowed population. -/
theorem current_cnf_producer_seed_roots_positive_width (n k p : Nat)
    (hl : 2^(k+1)≤n) (hu : n≤2*2^(k+1)) (hp : 1≤p) (hpn : p≤n) :
    let W:=cnfProducerRegisterValue n (k+1)
      (coveringSourceBits (k+1) (pesCoverClosedSeed n (k+1) p))
    W+p=n ∨ W+p+1=n := by
  dsimp
  rw [current_cnf_producer_decode_weighted n k _
    (current_cnf_producer_seed_bound n (k+1) p hl hu hp hpn)]
  have ha:=power_two_positive k
  simp only [Nat.pow_succ] at hl hu ⊢
  unfold pesCoverClosedSeed
  simp only [Nat.pow_succ]
  by_cases hb : p≤n-2^k*2
  · simp only [hb,↓reduceIte]
    have hh : 2^k≤(2*(2^k*2)-p)/2 := by omega
    have hm : (2*(2^k*2)-p)/2%2^k=(2*(2^k*2)-p)/2-2^k := by
      have he : (2*(2^k*2)-p)/2=((2*(2^k*2)-p)/2-2^k)+2^k := by omega
      rw [he,Nat.add_mod_right,Nat.mod_eq_of_lt (by omega)]
      omega
    simp only [hh,↓reduceIte,Nat.mul_one,hm]
    omega
  · simp only [hb,↓reduceIte]
    have hh : (n-p)/2<2^k := by omega
    simp only [show ¬2^k≤(n-p)/2 from by omega,↓reduceIte,Nat.mul_zero,
      Nat.add_zero,Nat.mod_eq_of_lt hh]
    omega

theorem current_cnf_producer_seed_roots (n p : Nat) (hn : 2≤n)
    (hp : 1≤p) (hpn : p≤n) :
    let W:=cnfProducerRegisterValue n (cnfSourceAuxWidth n)
      (coveringSourceBits (cnfSourceAuxWidth n)
        (pesCoverClosedSeed n (cnfSourceAuxWidth n) p))
    W+p=n ∨ W+p+1=n := by
  dsimp
  obtain ⟨hl,hu⟩:=current_cnf_producer_dimension n hn
  cases hw : cnfSourceAuxWidth n with
  | zero =>
    have hn2:= (current_cnf_producer_width_zero n hn).mp hw
    simp only [cnfProducerRegisterValue,Fin.sum_univ_zero,Nat.zero_add]
    subst n
    omega
  | succ k =>
    rw [hw] at hl hu
    exact current_cnf_producer_seed_roots_positive_width n k p hl hu hp hpn

theorem current_cnf_producer_register_bound_positive_width (n k : Nat)
    (hl : 2^(k+1)≤n) (s : Assignment (k+1)) :
    cnfProducerRegisterValue n (k+1) s≤n-2 := by
  have he:=current_cnf_producer_register_highest_last n k s
  have hb:=binaryValue_bound k (manuscriptSplitHighest k s).2
  have hp:=power_two_positive k
  simp only [Nat.pow_succ] at hl he
  cases hbit : s (Fin.last k) <;> simp [hbit,natBit] at he <;> omega

theorem current_cnf_producer_register_bound (n : Nat) (hn : 2≤n)
    (s : Assignment (cnfSourceAuxWidth n)) :
    cnfProducerRegisterValue n (cnfSourceAuxWidth n) s≤n-2 := by
  obtain ⟨hl,_⟩:=current_cnf_producer_dimension n hn
  generalize hw : cnfSourceAuxWidth n=w at s ⊢
  cases w with
  | zero => simp [cnfProducerRegisterValue]
  | succ k =>
    rw [hw] at hl
    exact current_cnf_producer_register_bound_positive_width n k hl s

theorem current_cnf_producer_strict_dimension (n : Nat) (hn : 2≤n) :
    2^(cnfSourceAuxWidth n)<n := by
  have h:= (log2_power_bracket (n-1) (by omega)).1
  change 2^((n-1).log2)<n
  omega

end CryptoQUBO

