module
public import CryptoQUBO.CurrentPesSeedCover
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- The literal odd-population filter before Python's max/append loop. -/
def pesOddSeedSet (n width : Nat) (j : Fin width) : Finset Nat :=
  (pesCoverSeedSet n width j).filter (fun p=>p%2=1)

def pesOddSeedBits (n width p : Nat) : Assignment width :=
  coveringSourceBits width (pesCoverClosedSeed n width p)

def pesSeedMaximumCandidate (n width : Nat) (j : Fin width) : Nat :=
  if j.val+1<width then 2*pesProducerCap n+1-2*2^j.val
  else 2*pesProducerCap n+1-2^width

theorem current_pes_seed_binary_highest_last (k : Nat) (s : Assignment (k+1)) :
    binaryValue (k+1) s =
      binaryValue k (manuscriptSplitHighest k s).2 + 2^k*natBit (s (Fin.last k)) := by
  rw [manuscript_binary_value_weighted_sum,Fin.sum_univ_castSucc]
  rw [manuscript_binary_value_weighted_sum]
  rfl

theorem current_pes_seed_decode_split (k z : Nat) (hz : z<2^(k+1)) :
    binaryValue k (manuscriptSplitHighest k (coveringSourceBits (k+1) z)).2=z%2^k ∧
      (coveringSourceBits (k+1) z (Fin.last k)=true ↔ 2^k≤z) := by
  have he:=current_pes_seed_binary_highest_last k (coveringSourceBits (k+1) z)
  rw [covering_binary_value_source_bits _ _ hz] at he
  have hl:=binaryValue_bound k (manuscriptSplitHighest k (coveringSourceBits (k+1) z)).2
  have hp:=power_two_positive k
  cases hbit : coveringSourceBits (k+1) z (Fin.last k)
  · simp [hbit,natBit] at he
    refine ⟨?_,?_⟩
    · conv_rhs => rw [he,Nat.mod_eq_of_lt hl]
    · simp only [Bool.false_eq_true,false_iff]; omega
  · simp [hbit,natBit] at he
    refine ⟨?_,?_⟩
    · conv_rhs => rw [he,Nat.add_mod_right,Nat.mod_eq_of_lt hl]
    · simp only [true_iff]; omega

theorem current_pes_seed_decode_weighted (k cap z : Nat) (hz : z<2^(k+1)) :
    pesProducerRegisterValue (k+1) cap (coveringSourceBits (k+1) z)=
      z%2^k+(cap+1-2^k)*(if 2^k≤z then 1 else 0) := by
  obtain ⟨hlo,hbit⟩:=current_pes_seed_decode_split k z hz
  rw [current_pes_producer_register_highest_last]
  change binaryValue k (manuscriptSplitHighest k (coveringSourceBits (k+1) z)).2 +
    (cap+1-2^k)*natBit (coveringSourceBits (k+1) z (Fin.last k)) = _
  rw [hlo]
  by_cases h : 2^k≤z
  · rw [hbit.mpr h]; simp [natBit,h]
  · have hf : coveringSourceBits (k+1) z (Fin.last k)=false := by
      cases hb : coveringSourceBits (k+1) z (Fin.last k)
      · rfl
      · exact False.elim (h (hbit.mp hb))
    simp [hf,natBit,h]

theorem current_pes_seed_odd_coordinates (n p : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (hodd : p%2=1) :
    p≤2*pesProducerCap n+1 ∧
      (2*pesProducerCap n+1-p)/2≤pesProducerCap n ∧
      p+2*((2*pesProducerCap n+1-p)/2)=2*pesProducerCap n+1 := by
  unfold pesProducerCap; omega

theorem current_pes_seed_odd_closed (n k p : Nat)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n)
    (hp : 1≤p) (hpn : p≤n) (hodd : p%2=1) :
    pesCoverClosedSeed n (k+1) p =
      if (2*pesProducerCap n+1-p)/2<2^k then (2*pesProducerCap n+1-p)/2
      else (2*pesProducerCap n+1-p)/2+2^k-(pesProducerCap n+1-2^k) := by
  obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn
  simp only [hwidth,Nat.add_sub_cancel,Nat.pow_succ] at hl hu
  have hc : 2*pesProducerCap n+1≤n ∧ n≤2*pesProducerCap n+2 := by
    unfold pesProducerCap; omega
  obtain ⟨hpt,hR,hcoord⟩:=current_pes_seed_odd_coordinates n p (by omega) hp hpn hodd
  unfold pesCoverClosedSeed
  simp only [Nat.pow_succ]
  by_cases hbranch : p≤n-2^k*2
  · have hr : ¬(2*pesProducerCap n+1-p)/2<2^k := by omega
    simp only [hbranch,hr,↓reduceIte]; omega
  · have hr : (2*pesProducerCap n+1-p)/2<2^k := by omega
    simp only [hbranch,hr,↓reduceIte]; omega

theorem current_pes_seed_odd_index_bound (n k p : Nat)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n)
    (hp : 1≤p) (hpn : p≤n) (hodd : p%2=1) :
    pesCoverClosedSeed n (k+1) p<2^(k+1) := by
  rw [current_pes_seed_odd_closed n k p hwidth hn hp hpn hodd]
  obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn
  simp only [hwidth,Nat.add_sub_cancel,Nat.pow_succ] at hl hu ⊢
  have hpw:=power_two_positive k
  obtain ⟨_,hR,_⟩:=current_pes_seed_odd_coordinates n p (by omega) hp hpn hodd
  split_ifs <;> omega

theorem current_pes_seed_odd_register (n k p : Nat)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n)
    (hp : 1≤p) (hpn : p≤n) (hodd : p%2=1) :
    pesProducerRegisterValue (k+1) (pesProducerCap n) (pesOddSeedBits n (k+1) p)=
      (2*pesProducerCap n+1-p)/2 := by
  unfold pesOddSeedBits
  rw [current_pes_seed_decode_weighted k _ _ (current_pes_seed_odd_index_bound n k p hwidth hn hp hpn hodd),
    current_pes_seed_odd_closed n k p hwidth hn hp hpn hodd]
  obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn
  simp only [hwidth,Nat.add_sub_cancel,Nat.pow_succ] at hl hu
  obtain ⟨_,hR,_⟩:=current_pes_seed_odd_coordinates n p (by omega) hp hpn hodd
  have hpw:=power_two_positive k
  by_cases hr : (2*pesProducerCap n+1-p)/2<2^k
  · simp only [hr,↓reduceIte]
    have hnot : ¬2^k≤(2*pesProducerCap n+1-p)/2 := by omega
    simp [hnot,Nat.mod_eq_of_lt hr]
  · have hle : 2^k≤(2*pesProducerCap n+1-p)/2+2^k-(pesProducerCap n+1-2^k) := by omega
    have hlow : (2*pesProducerCap n+1-p)/2-(pesProducerCap n+1-2^k)<2^k := by omega
    have he : (2*pesProducerCap n+1-p)/2+2^k-(pesProducerCap n+1-2^k)=
        ((2*pesProducerCap n+1-p)/2-(pesProducerCap n+1-2^k))+2^k := by omega
    simp only [hr,↓reduceIte,hle,Nat.mul_one]
    rw [he,Nat.add_mod_right,Nat.mod_eq_of_lt hlow]; omega

theorem current_pes_seed_odd_high_bit (n k p : Nat)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n)
    (hp : 1≤p) (hpn : p≤n) (hodd : p%2=1) :
    pesOddSeedBits n (k+1) p (Fin.last k)=true ↔
      2^k≤(2*pesProducerCap n+1-p)/2 := by
  unfold pesOddSeedBits
  rw [(current_pes_seed_decode_split k _ (current_pes_seed_odd_index_bound n k p hwidth hn hp hpn hodd)).2,
    current_pes_seed_odd_closed n k p hwidth hn hp hpn hodd]
  obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn
  simp only [hwidth,Nat.add_sub_cancel,Nat.pow_succ] at hl hu
  have hpw:=power_two_positive k
  obtain ⟨_,hR,_⟩:=current_pes_seed_odd_coordinates n p (by omega) hp hpn hodd
  split_ifs <;> omega

theorem current_pes_seed_odd_membership (n width : Nat) (j : Fin width) (p : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    p∈pesOddSeedSet n width j ↔
      1≤p ∧ p≤n ∧ p%2=1 ∧ pesOddSeedBits n width p j=true := by
  simp only [pesOddSeedSet,Finset.mem_filter,current_pes_cover_seed_membership n width j p hlo hhi,
    pesOddSeedBits,coveringSourceBits]
  tauto

theorem current_pes_seed_register_component (width cap : Nat) (s : Assignment width)
    (j : Fin width) (hj : s j=true) :
    pesProducerWeight width cap j≤pesProducerRegisterValue width cap s := by
  have h:=Finset.single_le_sum (fun i (_ : i∈Finset.univ)=>Nat.zero_le (pesProducerWeight width cap i*natBit (s i))) (Finset.mem_univ j)
  simpa [pesProducerRegisterValue,hj,natBit] using h

theorem current_pes_seed_low_candidate (n k : Nat) (j : Fin k)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n) :
    let x:=2*pesProducerCap n+1-2*2^j.val
    1≤x ∧ x≤n ∧ x%2=1 ∧ pesCoverClosedSeed n (k+1) x=2^j.val := by
  dsimp
  obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn
  simp only [hwidth,Nat.add_sub_cancel] at hl
  have hp:=power_two_positive j.val
  have hm:=power_two_monotone (j.val+1) k (by have h:=j.isLt; omega)
  simp only [Nat.pow_succ] at hm
  have hc : 2*pesProducerCap n+1≤n := by unfold pesProducerCap; omega
  have hx : 1≤2*pesProducerCap n+1-2*2^j.val := by omega
  have hxn : 2*pesProducerCap n+1-2*2^j.val≤n := by omega
  have hodd : (2*pesProducerCap n+1-2*2^j.val)%2=1 := by omega
  refine ⟨hx,hxn,hodd,?_⟩
  rw [current_pes_seed_odd_closed n k _ hwidth hn hx hxn hodd]
  have hR : (2*pesProducerCap n+1-(2*pesProducerCap n+1-2*2^j.val))/2=2^j.val := by omega
  rw [hR]; simp [show 2^j.val<2^k from by omega]

theorem current_pes_seed_low_singleton (n k : Nat) (j : Fin k)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n) (i : Fin (k+1)) :
    pesOddSeedBits n (k+1) (2*pesProducerCap n+1-2*2^j.val) i=
      if i=j.castSucc then true else false := by
  rw [pesOddSeedBits,(current_pes_seed_low_candidate n k j hwidth hn).2.2.2]
  simp [coveringSourceBits,Nat.testBit_two_pow,Fin.ext_iff,eq_comm]

theorem current_pes_seed_low_member (n k : Nat) (j : Fin k)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n) :
    2*pesProducerCap n+1-2*2^j.val∈pesOddSeedSet n (k+1) j.castSucc := by
  obtain ⟨hl,hu⟩:=current_pes_cover_source_dimension_brackets n (by omega)
  rw [hwidth] at hl hu
  rw [current_pes_seed_odd_membership n (k+1) _ _ hl hu]
  obtain ⟨hx,hxn,hodd,_⟩:=current_pes_seed_low_candidate n k j hwidth hn
  exact ⟨hx,hxn,hodd,by simp [current_pes_seed_low_singleton n k j hwidth hn]⟩

theorem current_pes_seed_low_upper (n k : Nat) (j : Fin k) (p : Nat)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n)
    (hp : p∈pesOddSeedSet n (k+1) j.castSucc) :
    p≤2*pesProducerCap n+1-2*2^j.val := by
  obtain ⟨hl,hu⟩:=current_pes_cover_source_dimension_brackets n (by omega)
  rw [hwidth] at hl hu
  obtain ⟨hpos,hpn,hodd,hbit⟩:=(current_pes_seed_odd_membership n (k+1) _ p hl hu).mp hp
  have hc:=current_pes_seed_register_component (k+1) (pesProducerCap n) (pesOddSeedBits n (k+1) p) j.castSucc hbit
  have hj:=j.isLt
  simp only [pesProducerWeight,Fin.val_castSucc,show j.val+1<k+1 from by omega,↓reduceIte] at hc
  rw [current_pes_seed_odd_register n k p hwidth hn hpos hpn hodd] at hc
  have hcoord:=current_pes_seed_odd_coordinates n p (by omega) hpos hpn hodd
  omega

theorem current_pes_seed_last_candidate (n k : Nat)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n) :
    let x:=2*pesProducerCap n+1-2^(k+1)
    1≤x ∧ x≤n ∧ x%2=1 ∧
      x=2*(pesProducerCap n+1-2^k)-1 ∧
      pesCoverClosedSeed n (k+1) x=2^(k+1)-(pesProducerCap n+1-2^k) := by
  dsimp
  obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn
  simp only [hwidth,Nat.add_sub_cancel,Nat.pow_succ] at hl hu ⊢
  have hpw:=power_two_positive k
  have hc : 2*pesProducerCap n+1≤n := by unfold pesProducerCap; omega
  have hx : 1≤2*pesProducerCap n+1-2^k*2 := by omega
  have hxn : 2*pesProducerCap n+1-2^k*2≤n := by omega
  have hodd : (2*pesProducerCap n+1-2^k*2)%2=1 := by omega
  refine ⟨hx,hxn,hodd,by omega,?_⟩
  rw [current_pes_seed_odd_closed n k _ hwidth hn hx hxn hodd]
  have hR : (2*pesProducerCap n+1-(2*pesProducerCap n+1-2^k*2))/2=2^k := by omega
  rw [hR]; simp only [lt_self_iff_false,↓reduceIte]; omega

theorem current_pes_seed_last_support (n k : Nat)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n) :
    let x:=2*pesProducerCap n+1-2^(k+1)
    pesOddSeedBits n (k+1) x (Fin.last k)=true ∧
      binaryValue k (manuscriptSplitHighest k (pesOddSeedBits n (k+1) x)).2=
        2^k-(pesProducerCap n+1-2^k) := by
  dsimp
  obtain ⟨hpos,hpn,hodd,_,hseed⟩:=current_pes_seed_last_candidate n k hwidth hn
  have hb:=current_pes_seed_odd_index_bound n k _ hwidth hn hpos hpn hodd
  obtain ⟨hlo,hbit⟩:=current_pes_seed_decode_split k _ hb
  obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn
  simp only [hwidth,Nat.add_sub_cancel,Nat.pow_succ] at hl hu
  rw [hseed] at hlo hbit
  have hpw:=power_two_positive k
  have hhigh : 2^k≤2^(k+1)-(pesProducerCap n+1-2^k) := by simp only [Nat.pow_succ]; omega
  unfold pesOddSeedBits
  rw [hseed]
  refine ⟨hbit.mpr hhigh,?_⟩
  rw [hlo]
  have he : 2^(k+1)-(pesProducerCap n+1-2^k)=(2^k-(pesProducerCap n+1-2^k))+2^k := by
    simp only [Nat.pow_succ]; omega
  rw [he,Nat.add_mod_right,Nat.mod_eq_of_lt (by omega)]

theorem current_pes_seed_last_member (n k : Nat)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n) :
    2*pesProducerCap n+1-2^(k+1)∈pesOddSeedSet n (k+1) (Fin.last k) := by
  obtain ⟨hl,hu⟩:=current_pes_cover_source_dimension_brackets n (by omega)
  rw [hwidth] at hl hu
  rw [current_pes_seed_odd_membership n (k+1) _ _ hl hu]
  obtain ⟨hx,hxn,hodd,_,_⟩:=current_pes_seed_last_candidate n k hwidth hn
  exact ⟨hx,hxn,hodd,(current_pes_seed_last_support n k hwidth hn).1⟩

theorem current_pes_seed_last_upper (n k p : Nat)
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n)
    (hp : p∈pesOddSeedSet n (k+1) (Fin.last k)) :
    p≤2*pesProducerCap n+1-2^(k+1) := by
  obtain ⟨hl,hu⟩:=current_pes_cover_source_dimension_brackets n (by omega)
  rw [hwidth] at hl hu
  obtain ⟨hpos,hpn,hodd,hbit⟩:=(current_pes_seed_odd_membership n (k+1) _ p hl hu).mp hp
  have hb:=(current_pes_seed_odd_high_bit n k p hwidth hn hpos hpn hodd).mp hbit
  have hcoord:=current_pes_seed_odd_coordinates n p (by omega) hpos hpn hodd
  simp only [Nat.pow_succ]; omega

theorem current_pes_seed_candidate_member (n k : Nat) (j : Fin (k+1))
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n) :
    pesSeedMaximumCandidate n (k+1) j∈pesOddSeedSet n (k+1) j := by
  by_cases hj : j.val<k
  · let low : Fin k:=⟨j.val,hj⟩
    have he : low.castSucc=j := by apply Fin.ext; rfl
    simpa [pesSeedMaximumCandidate,show j.val+1<k+1 from by omega,← he] using
      current_pes_seed_low_member n k low hwidth hn
  · have he : j=Fin.last k := by apply Fin.ext; have h:=j.isLt; simp; omega
    subst j
    simpa [pesSeedMaximumCandidate] using current_pes_seed_last_member n k hwidth hn

theorem current_pes_seed_candidate_upper (n k p : Nat) (j : Fin (k+1))
    (hwidth : pesProducerWidth n=k+1) (hn : 3≤n)
    (hp : p∈pesOddSeedSet n (k+1) j) :
    p≤pesSeedMaximumCandidate n (k+1) j := by
  by_cases hj : j.val<k
  · let low : Fin k:=⟨j.val,hj⟩
    have he : low.castSucc=j := by apply Fin.ext; rfl
    have hu:=current_pes_seed_low_upper n k low p hwidth hn (by rwa [he])
    simpa [pesSeedMaximumCandidate,show j.val+1<k+1 from by omega] using hu
  · have he : j=Fin.last k := by apply Fin.ext; have h:=j.isLt; simp; omega
    subst j
    simpa [pesSeedMaximumCandidate] using current_pes_seed_last_upper n k p hwidth hn hp

theorem current_pes_seed_source_nonempty (n : Nat) (j : Fin (pesProducerWidth n)) :
    (pesOddSeedSet n (pesProducerWidth n) j).Nonempty := by
  generalize hwidth : pesProducerWidth n=width at j ⊢
  cases width with
  | zero => exact Fin.elim0 j
  | succ k =>
    have hn : 3≤n := by have hz:=current_pes_producer_width_zero n; omega
    exact ⟨pesSeedMaximumCandidate n (k+1) j,current_pes_seed_candidate_member n k j hwidth hn⟩

theorem current_pes_seed_source_maximum (n : Nat) (j : Fin (pesProducerWidth n)) :
    (pesOddSeedSet n (pesProducerWidth n) j).max' (current_pes_seed_source_nonempty n j)=
      pesSeedMaximumCandidate n (pesProducerWidth n) j := by
  apply Nat.le_antisymm
  · apply Finset.max'_le; intro p hp
    generalize hwidth : pesProducerWidth n=width at j ⊢ hp
    cases width with
    | zero => exact Fin.elim0 j
    | succ k =>
      have hn : 3≤n := by have hz:=current_pes_producer_width_zero n; omega
      exact current_pes_seed_candidate_upper n k p j hwidth hn hp
  · apply Finset.le_max'
    generalize hwidth : pesProducerWidth n=width at j ⊢
    cases width with
    | zero => exact Fin.elim0 j
    | succ k =>
      have hn : 3≤n := by have hz:=current_pes_producer_width_zero n; omega
      exact current_pes_seed_candidate_member n k j hwidth hn

theorem current_pes_seed_zero_width_skip (n : Nat) (hn : n≤2) :
    pesProducerWidth n=0 ∧
      (∀ j : Fin (pesProducerWidth n), False) := by
  have hw:=(current_pes_producer_width_zero n).mpr hn
  exact ⟨hw,fun j=>by have h:=j.isLt; omega⟩

theorem current_pes_seed_source_odd_register (n p : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (hodd : p%2=1) :
    pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n)
      (pesOddSeedBits n (pesProducerWidth n) p)=(2*pesProducerCap n+1-p)/2 := by
  generalize hwidth : pesProducerWidth n=width
  cases width with
  | zero =>
    have hsmall : n≤2 := (current_pes_producer_width_zero n).mp hwidth
    have hc : pesProducerCap n=0 := by unfold pesProducerCap; omega
    simp only [pesProducerRegisterValue,Finset.univ_eq_empty,Finset.sum_empty,hc]
    omega
  | succ k =>
    have hthree : 3≤n := by have hz:=current_pes_producer_width_zero n; omega
    exact current_pes_seed_odd_register n k p hwidth hthree hp hpn hodd

theorem current_pes_seed_source_odd_root (n p : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (hodd : p%2=1) :
    (p : Int)-pesProducerHighOdd n+
      2*(pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n)
        (pesOddSeedBits n (pesProducerWidth n) p) : Nat)=0 := by
  rw [current_pes_producer_highest_odd n hn,current_pes_seed_source_odd_register n p hn hp hpn hodd]
  have hc:=current_pes_seed_odd_coordinates n p hn hp hpn hodd
  omega

theorem current_pes_seed_source_triangular_support (n : Nat)
    (j i : Fin (pesProducerWidth n)) (hji : j.val<i.val) :
    pesOddSeedBits n (pesProducerWidth n)
      (pesSeedMaximumCandidate n (pesProducerWidth n) j) i=false := by
  generalize hwidth : pesProducerWidth n=width at j i ⊢
  cases width with
  | zero => exact Fin.elim0 j
  | succ k =>
    have hn : 3≤n := by have hz:=current_pes_producer_width_zero n; omega
    have hj : j.val<k := by have hi:=i.isLt; omega
    let low : Fin k:=⟨j.val,hj⟩
    have he : low.castSucc=j := by apply Fin.ext; rfl
    have hne : i≠low.castSucc := by intro h; have hh:=congrArg Fin.val h; dsimp [low] at hh; omega
    simp only [pesSeedMaximumCandidate,show j.val+1<k+1 from by omega,↓reduceIte]
    simpa only [Fin.val_castSucc,show low.val=j.val from rfl,if_neg hne] using
      current_pes_seed_low_singleton n k low hwidth hn i

theorem current_pes_seed_literal_odd_filter (n width : Nat) (j : Fin width) :
    pesOddSeedSet n width j =
      (pesCoverSeedSet n width j).filter (fun p=>(p &&& 1)≠0) := by
  unfold pesOddSeedSet
  apply Finset.filter_congr
  intro p _
  simpa [Nat.testBit_zero] using (covering_source_bitmask_iff p 0).symm

end CryptoQUBO
