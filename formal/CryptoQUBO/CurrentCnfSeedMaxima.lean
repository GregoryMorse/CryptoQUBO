module
public import CryptoQUBO.CurrentCnfProducerWeights
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfSeedMaximumCandidate (n width : Nat) (j : Fin width) : Nat :=
  if j.val+1<width then n-2^(j.val+1) else n-2^width

theorem current_cnf_seed_bit_lower (width z : Nat) (hz : z<2^width)
    (j : Fin width) (hj : coveringSourceBits width z j=true) : 2^j.val≤z := by
  have h:=Finset.single_le_sum
    (fun i (_ : i∈Finset.univ)=>Nat.zero_le (2^i.val*natBit (coveringSourceBits width z i)))
    (Finset.mem_univ j)
  have he:=covering_binary_value_source_bits width z hz
  rw [manuscript_binary_value_weighted_sum] at he
  rw [he] at h
  simpa [hj,natBit] using h

theorem current_cnf_seed_low_candidate (n k : Nat) (j : Fin k)
    (hl : 2^(k+1)<n) :
    let x:=n-2^(j.val+1)
    1≤x ∧ x≤n ∧ pesCoverClosedSeed n (k+1) x=2^j.val := by
  dsimp
  have hm:=power_two_monotone (j.val+1) k (by have h:=j.isLt; omega)
  have hp:=power_two_positive j.val
  simp only [Nat.pow_succ] at hl hm ⊢
  refine ⟨by omega,by omega,?_⟩
  unfold pesCoverClosedSeed
  simp only [Nat.pow_succ]
  have hb : ¬n-2^j.val*2≤n-2^k*2 := by omega
  simp only [hb,↓reduceIte]
  omega

theorem current_cnf_seed_low_singleton (n k : Nat) (j : Fin k)
    (hl : 2^(k+1)<n) (i : Fin (k+1)) :
    coveringSourceBits (k+1) (pesCoverClosedSeed n (k+1) (n-2^(j.val+1))) i=
      if i=j.castSucc then true else false := by
  rw [(current_cnf_seed_low_candidate n k j hl).2.2]
  simp [coveringSourceBits,Nat.testBit_two_pow,Fin.ext_iff,eq_comm]

theorem current_cnf_seed_low_member (n k : Nat) (j : Fin k)
    (hl : 2^(k+1)<n) (hu : n≤2*2^(k+1)) :
    n-2^(j.val+1)∈pesCoverSeedSet n (k+1) j.castSucc := by
  rw [current_pes_cover_seed_membership n (k+1) _ _ (by omega) hu]
  obtain ⟨hx,hxn,_⟩:=current_cnf_seed_low_candidate n k j hl
  exact ⟨hx,hxn,by simpa [coveringSourceBits] using
    current_cnf_seed_low_singleton n k j hl j.castSucc⟩

theorem current_cnf_seed_low_upper (n k : Nat) (j : Fin k) (p : Nat)
    (hl : 2^(k+1)<n) (hu : n≤2*2^(k+1))
    (hp : p∈pesCoverSeedSet n (k+1) j.castSucc) : p≤n-2^(j.val+1) := by
  obtain ⟨hpos,hpn,hbit⟩:=(current_pes_cover_seed_membership n (k+1) _ p (by omega) hu).mp hp
  have hc:=current_cnf_seed_bit_lower (k+1) (pesCoverClosedSeed n (k+1) p)
    (current_cnf_producer_seed_bound n (k+1) p (by omega) hu hpos hpn) j.castSucc hbit
  have hm:=power_two_monotone (j.val+1) k (by have h:=j.isLt; omega)
  simp only [Fin.val_castSucc] at hc
  unfold pesCoverClosedSeed at hc
  simp only [Nat.pow_succ] at hl hu hm hc ⊢
  by_cases hb : p≤n-2^k*2
  · omega
  · simp only [hb,↓reduceIte] at hc
    omega

theorem current_cnf_seed_last_member (n k : Nat)
    (hl : 2^(k+1)<n) (hu : n≤2*2^(k+1)) :
    n-2^(k+1)∈pesCoverSeedSet n (k+1) (Fin.last k) := by
  have hx : 1≤n-2^(k+1) := by omega
  have hxn : n-2^(k+1)≤n := by omega
  rw [current_pes_cover_seed_membership n (k+1) _ _ (by omega) hu]
  refine ⟨hx,hxn,?_⟩
  change coveringSourceBits (k+1) (pesCoverClosedSeed n (k+1) (n-2^(k+1))) (Fin.last k)=true
  rw [(current_pes_seed_decode_split k _
    (current_cnf_producer_seed_bound n (k+1) _ (by omega) hu hx hxn)).2]
  unfold pesCoverClosedSeed
  simp only [le_refl,↓reduceIte,Nat.pow_succ]
  omega

theorem current_cnf_seed_last_upper (n k p : Nat)
    (hl : 2^(k+1)<n) (hu : n≤2*2^(k+1))
    (hp : p∈pesCoverSeedSet n (k+1) (Fin.last k)) : p≤n-2^(k+1) := by
  obtain ⟨hpos,hpn,hbit⟩:=(current_pes_cover_seed_membership n (k+1) _ p (by omega) hu).mp hp
  have hc:=current_cnf_seed_bit_lower (k+1) (pesCoverClosedSeed n (k+1) p)
    (current_cnf_producer_seed_bound n (k+1) p (by omega) hu hpos hpn) (Fin.last k) hbit
  simp only [Fin.val_last] at hc
  unfold pesCoverClosedSeed at hc
  simp only [Nat.pow_succ] at hl hu hc ⊢
  by_cases hb : p≤n-2^k*2
  · exact hb
  · simp only [hb,↓reduceIte] at hc
    omega

theorem current_cnf_seed_candidate_member (n : Nat) (hn : 2≤n)
    (j : Fin (cnfSourceAuxWidth n)) :
    cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j∈
      pesCoverSeedSet n (cnfSourceAuxWidth n) j := by
  obtain ⟨_,hu⟩:=current_cnf_producer_dimension n hn
  have hl:=current_cnf_producer_strict_dimension n hn
  generalize hw : cnfSourceAuxWidth n=w at j ⊢
  rw [hw] at hl hu
  cases w with
  | zero => exact Fin.elim0 j
  | succ k =>
    refine Fin.lastCases ?_ (fun i=>?_) j
    · simpa [cnfSeedMaximumCandidate] using current_cnf_seed_last_member n k hl hu
    · have hi : i.val+1<k+1 := by have h:=i.isLt; omega
      simpa [cnfSeedMaximumCandidate,hi] using current_cnf_seed_low_member n k i hl hu

theorem current_cnf_seed_candidate_upper (n : Nat) (hn : 2≤n)
    (j : Fin (cnfSourceAuxWidth n)) (p : Nat)
    (hp : p∈pesCoverSeedSet n (cnfSourceAuxWidth n) j) :
    p≤cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j := by
  obtain ⟨_,hu⟩:=current_cnf_producer_dimension n hn
  have hl:=current_cnf_producer_strict_dimension n hn
  generalize hw : cnfSourceAuxWidth n=w at j hp ⊢
  rw [hw] at hl hu
  cases w with
  | zero => exact Fin.elim0 j
  | succ k =>
    revert hp
    refine Fin.lastCases ?_ (fun i=>?_) j
    · intro hp
      simpa [cnfSeedMaximumCandidate] using current_cnf_seed_last_upper n k p hl hu hp
    · intro hp
      have hi : i.val+1<k+1 := by have h:=i.isLt; omega
      simpa [cnfSeedMaximumCandidate,hi] using current_cnf_seed_low_upper n k i p hl hu hp

theorem current_cnf_seed_nonempty (n : Nat) (hn : 2≤n)
    (j : Fin (cnfSourceAuxWidth n)) :
    (pesCoverSeedSet n (cnfSourceAuxWidth n) j).Nonempty :=
  ⟨_,current_cnf_seed_candidate_member n hn j⟩

theorem current_cnf_seed_source_maximum (n : Nat) (hn : 2≤n)
    (j : Fin (cnfSourceAuxWidth n)) :
    (pesCoverSeedSet n (cnfSourceAuxWidth n) j).max' (current_cnf_seed_nonempty n hn j)=
      cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j := by
  apply Nat.le_antisymm
  · exact current_cnf_seed_candidate_upper n hn j _ (Finset.max'_mem _ _)
  · exact Finset.le_max' _ _ (current_cnf_seed_candidate_member n hn j)

theorem current_cnf_seed_triangular_support (n : Nat) (hn : 2≤n)
    (j i : Fin (cnfSourceAuxWidth n)) (hji : j.val<i.val) :
    coveringSourceBits (cnfSourceAuxWidth n)
      (pesCoverClosedSeed n (cnfSourceAuxWidth n)
        (cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j)) i=false := by
  have hl:=current_cnf_producer_strict_dimension n hn
  generalize hw : cnfSourceAuxWidth n=w at j i ⊢
  rw [hw] at hl
  cases w with
  | zero => exact Fin.elim0 j
  | succ k =>
    have hj : j.val<k := by have hi:=i.isLt; omega
    let low : Fin k:=⟨j.val,hj⟩
    have hne : i≠low.castSucc := by
      intro h
      have hh:=congrArg Fin.val h
      dsimp [low] at hh
      omega
    simp only [cnfSeedMaximumCandidate,show j.val+1<k+1 from by omega,↓reduceIte]
    simpa only [Fin.val_castSucc,show low.val=j.val from rfl,if_neg hne] using
      current_cnf_seed_low_singleton n k low hl i

def cnfProducerSelection (n p : Nat) : Assignment (cnfSourceAuxWidth n) :=
  fun i=>decide (p∈pesCoverSeedSet n (cnfSourceAuxWidth n) i)

theorem current_cnf_producer_selection_exact (n p : Nat) (hn : 2≤n)
    (hp : 1≤p) (hpn : p≤n) :
    cnfProducerSelection n p=coveringSourceBits (cnfSourceAuxWidth n)
      (pesCoverClosedSeed n (cnfSourceAuxWidth n) p) := by
  obtain ⟨hl,hu⟩:=current_cnf_producer_dimension n hn
  funext j
  have hm : p∈pesCoverSeedSet n (cnfSourceAuxWidth n) j ↔
      coveringSourceBits (cnfSourceAuxWidth n)
        (pesCoverClosedSeed n (cnfSourceAuxWidth n) p) j=true := by
    rw [current_pes_cover_seed_membership n _ j p hl hu]
    simp [hp,hpn,coveringSourceBits]
  unfold cnfProducerSelection
  simp only [hm]
  cases coveringSourceBits (cnfSourceAuxWidth n)
    (pesCoverClosedSeed n (cnfSourceAuxWidth n) p) j <;> simp

theorem current_cnf_producer_maximum_population (n : Nat) (hn : 2≤n)
    (j : Fin (cnfSourceAuxWidth n)) :
    1≤cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j ∧
      cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j≤n := by
  obtain ⟨hl,hu⟩:=current_cnf_producer_dimension n hn
  exact ((current_pes_cover_seed_membership n _ j _ hl hu).mp
    (current_cnf_seed_candidate_member n hn j)).imp_right (fun h=>h.1)

theorem current_cnf_producer_maximum_current_bit (n : Nat) (hn : 2≤n)
    (j : Fin (cnfSourceAuxWidth n)) :
    cnfProducerSelection n (cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j) j=true := by
  simp [cnfProducerSelection,current_cnf_seed_candidate_member n hn j]

theorem current_cnf_producer_maximum_later_bits (n : Nat) (hn : 2≤n)
    (j i : Fin (cnfSourceAuxWidth n)) (hji : j.val<i.val) :
    cnfProducerSelection n (cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j) i=false := by
  obtain ⟨hp,hpn⟩:=current_cnf_producer_maximum_population n hn j
  rw [current_cnf_producer_selection_exact n _ hn hp hpn]
  exact current_cnf_seed_triangular_support n hn j i hji

end CryptoQUBO
