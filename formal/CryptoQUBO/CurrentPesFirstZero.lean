module
public import CryptoQUBO.CurrentPesSubchecks
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Total list operation; its exact Python index call is accepted only on proved odd rows. -/
def pesProducerFirstZero (n p : Nat) : Nat := (pesProducerSubcheckRow n p).idxOf 0

theorem current_pes_first_decode_literal (k cap mask : Nat) (hm : mask<2^(k+1)) :
    pesProducerRegisterValue (k+1) cap (coveringSourceBits (k+1) mask)=
      if mask<2^k then mask else mask-2^k+(cap+1-2^k) := by
  rw [current_pes_seed_decode_weighted k cap mask hm]
  by_cases h : mask<2^k
  · have hn : ¬2^k≤mask := by omega
    simp [h,hn,Nat.mod_eq_of_lt h]
  · have hl : mask-2^k<2^k := by simp only [Nat.pow_succ] at hm; omega
    have he : mask=(mask-2^k)+2^k := by omega
    have hmod : mask%2^k=mask-2^k := by
      conv_lhs => rw [he,Nat.add_mod_right,Nat.mod_eq_of_lt hl]
    simp [h,show 2^k≤mask from by omega,hmod]

theorem current_pes_first_seed_index_bound (n p : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (ho : p%2=1) :
    pesCoverClosedSeed n (pesProducerWidth n) p<2^pesProducerWidth n := by
  generalize hw : pesProducerWidth n=width
  cases width with
  | zero =>
    have hs : n≤2 := (current_pes_producer_width_zero n).mp hw
    have hpe : p=1 := by omega
    unfold pesCoverClosedSeed; simp only [Nat.pow_zero,hpe]
    split_ifs <;> omega
  | succ k =>
    have hn3 : 3≤n := by have h:=current_pes_producer_width_zero n; omega
    exact current_pes_seed_odd_index_bound n k p hw hn3 hp hpn ho

theorem current_pes_first_seed_zero (n p : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (ho : p%2=1) :
    pesProducerSubcheckValue n p (pesCoverClosedSeed n (pesProducerWidth n) p)=0 := by
  rw [current_pes_subcheck_actual_energy]
  change -pesProducerActualEnergy n p (pesOddSeedBits n (pesProducerWidth n) p)=0
  rw [current_pes_actual_odd_witness n p hn hp hpn ho]; rfl

theorem current_pes_first_zero_register (n p mask : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (ho : p%2=1)
    (hz : pesProducerSubcheckValue n p mask=0) :
    pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n)
      (coveringSourceBits (pesProducerWidth n) mask)=(2*pesProducerCap n+1-p)/2 := by
  rw [current_pes_subcheck_square n p mask hn] at hz
  have he : (p : Int)-pesProducerHighOdd n+
      2*(pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n)
        (coveringSourceBits (pesProducerWidth n) mask) : Nat)=0 := by
    have hsq:=neg_eq_zero.mp hz
    simpa using hsq
  rw [current_pes_producer_highest_odd n hn] at he
  have hc:=current_pes_seed_odd_coordinates n p hn hp hpn ho
  omega

theorem current_pes_first_seed_le_every_zero (n p mask : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (ho : p%2=1)
    (hm : mask<2^pesProducerWidth n) (hz : pesProducerSubcheckValue n p mask=0) :
    pesCoverClosedSeed n (pesProducerWidth n) p≤mask := by
  have hr:=current_pes_first_zero_register n p mask hn hp hpn ho hz
  generalize hw : pesProducerWidth n=width at hm hr ⊢
  cases width with
  | zero =>
    have hb:=current_pes_first_seed_index_bound n p hn hp hpn ho
    rw [hw] at hb; simp only [Nat.pow_zero] at hb; omega
  | succ k =>
    have hn3 : 3≤n := by have h:=current_pes_producer_width_zero n; omega
    rw [current_pes_first_decode_literal k _ mask hm] at hr
    rw [current_pes_seed_odd_closed n k p hw hn3 hp hpn ho]
    obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn3
    simp only [hw,Nat.add_sub_cancel,Nat.pow_succ] at hl hu
    split_ifs at hr ⊢ <;> omega

theorem current_pes_first_row_get (n p mask : Nat) (hm : mask<(pesProducerSubcheckRow n p).length) :
    (pesProducerSubcheckRow n p)[mask]=pesProducerSubcheckValue n p mask := by
  simp [pesProducerSubcheckRow]

theorem current_pes_first_idxOf_literal (n p : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (ho : p%2=1) :
    pesProducerFirstZero n p=pesCoverClosedSeed n (pesProducerWidth n) p := by
  have hb:=current_pes_first_seed_index_bound n p hn hp hpn ho
  have hlen : pesCoverClosedSeed n (pesProducerWidth n) p<(pesProducerSubcheckRow n p).length := by
    rwa [current_pes_subcheck_row_length]
  unfold pesProducerFirstZero List.idxOf
  apply (List.findIdx_eq hlen).mpr
  constructor
  · rw [current_pes_first_row_get,current_pes_first_seed_zero n p hn hp hpn ho]; simp
  · intro mask hmask
    rw [current_pes_first_row_get]
    have hm : mask<2^pesProducerWidth n := by omega
    have hne : pesProducerSubcheckValue n p mask≠0 := by
      intro hz
      have h:=current_pes_first_seed_le_every_zero n p mask hn hp hpn ho hm hz
      omega
    simp [hne]

theorem current_pes_first_source_index_safe (n p : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (ho : p%2=1) :
    pesProducerFirstZero n p<(pesProducerSubcheckRow n p).length ∧
      (pesProducerSubcheckRow n p)[pesProducerFirstZero n p]?=some 0 := by
  rw [current_pes_first_idxOf_literal n p hn hp hpn ho,current_pes_subcheck_row_length]
  have hb:=current_pes_first_seed_index_bound n p hn hp hpn ho
  exact ⟨hb,by rw [current_pes_subcheck_row_lookup n p _ hb,current_pes_first_seed_zero n p hn hp hpn ho]⟩

theorem current_pes_first_zero_width_index (n p : Nat) (hn : 1≤n) (hsmall : n≤2)
    (hp : 1≤p) (hpn : p≤n) (ho : p%2=1) : pesProducerFirstZero n p=0 := by
  have hi:=(current_pes_first_source_index_safe n p hn hp hpn ho).1
  rw [current_pes_subcheck_row_length,(current_pes_producer_width_zero n).mpr hsmall] at hi
  simp only [Nat.pow_zero] at hi; omega

end CryptoQUBO
