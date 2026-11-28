module
public import CryptoQUBO.CurrentPesEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesProducerWidth (n : Nat) : Nat := if n=1 then 0 else (n-1).log2
def pesProducerCap (n : Nat) : Nat := (n-1)/2
def pesProducerHighOdd (n : Nat) : Int := (n : Int)-(1-(n : Int)%2)

def pesProducerRawInputCoefficients (n : Nat) : Int × Int × Int :=
  (-4*(((n : Int)-1)/2)-1,2,pesProducerHighOdd n*pesProducerHighOdd n)

def pesProducerWeights (width cap : Nat) : List Nat :=
  (List.range (width-1)).map (fun i=>2^i) ++
    if width=0 then [] else [cap+1-2^(width-1)]

def pesProducerWeight (width cap : Nat) (i : Fin width) : Nat :=
  if i.val+1<width then 2^i.val else cap+1-2^(width-1)

/-- Literal ascending subvars list, with the source's empty range when width=0. -/
def pesProducerRawSubvars (n : Nat) : List Int :=
  (List.range (pesProducerWidth n-1)).map (fun i=>(4 : Int)*(2^i : Nat)) ++
    if pesProducerWidth n=0 then []
    else [(((n : Int)+1-(2^pesProducerWidth n : Nat))/2)*4]

def pesProducerRegisterValue (width cap : Nat) (s : Assignment width) : Nat :=
  ∑ i, pesProducerWeight width cap i*natBit (s i)

theorem current_pes_producer_width_floor_log (n : Nat) :
    pesProducerWidth n=(n-1).log2 := by
  by_cases h : n=1 <;> simp [pesProducerWidth,h]

theorem current_pes_producer_width_register (n : Nat) :
    pesProducerWidth n=registerWidth (pesProducerCap n) := by
  rw [current_pes_producer_width_floor_log,pesProducerCap]
  exact (current_pattern_printed_XOR_width n).symm

theorem current_pes_producer_width_zero (n : Nat) :
    pesProducerWidth n=0 ↔ n≤2 := by
  rw [current_pes_producer_width_register,pesProducerCap]
  by_cases h : (n-1)/2=0
  · simp [registerWidth,h]; omega
  · simp [registerWidth,h]; omega

theorem current_pes_producer_cap_integer (n : Nat) (hn : 1≤n) :
    (pesProducerCap n : Int)=((n : Int)-1)/2 := by
  unfold pesProducerCap; omega

theorem current_pes_producer_highest_odd (n : Nat) (hn : 1≤n) :
    pesProducerHighOdd n=2*(pesProducerCap n : Int)+1 := by
  rw [current_pes_producer_cap_integer n hn]
  unfold pesProducerHighOdd; omega

theorem current_pes_producer_input_coefficients (n : Nat) (hn : 1≤n) :
    pesProducerRawInputCoefficients n=
      (1-2*pesProducerHighOdd n,2,(pesProducerHighOdd n)^2) := by
  rw [pesProducerRawInputCoefficients,current_pes_producer_highest_odd n hn]
  have hc:=current_pes_producer_cap_integer n hn
  apply Prod.ext
  · dsimp; omega
  · apply Prod.ext
    · rfl
    · dsimp; ring

theorem current_pes_producer_range_ofFn (k : Nat) (f : Nat → Nat) :
    (List.range k).map f=List.ofFn (fun i : Fin k=>f i.val) := by
  apply List.ext_getElem
  · simp
  · intro i h₁ h₂; simp

theorem current_pes_producer_weights_literal (width cap : Nat) :
    pesProducerWeights width cap=List.ofFn (pesProducerWeight width cap) := by
  cases width with
  | zero => simp [pesProducerWeights]
  | succ width =>
    simp only [pesProducerWeights,Nat.add_sub_cancel,Nat.succ_ne_zero,↓reduceIte]
    rw [current_pes_producer_range_ofFn,List.ofFn_succ']
    simp only [List.concat_eq_append]
    congr 1
    · congr 1; funext i
      have hi : i.val+1<width+1 := by have h:=i.isLt; omega
      simp [pesProducerWeight,hi]
    · simp [pesProducerWeight]

theorem current_pes_producer_weights_length (width cap : Nat) :
    (pesProducerWeights width cap).length=width := by
  rw [current_pes_producer_weights_literal]; simp

theorem current_pes_producer_range_power_sum (k : Nat) :
    ((List.range k).map (fun i=>2^i)).sum=2^k-1 := by
  induction k with
  | zero => simp
  | succ k ih =>
    simp only [List.range_succ,List.map_append,List.sum_append,List.map_cons,List.map_nil,
      List.sum_cons,List.sum_nil,add_zero,ih,Nat.pow_succ]
    have hp:=power_two_positive k; omega

theorem current_pes_producer_weights_sum (width cap : Nat)
    (hlo : 2^width≤cap+1) : (pesProducerWeights (width+1) cap).sum=cap := by
  simp only [pesProducerWeights,Nat.add_sub_cancel,Nat.succ_ne_zero,↓reduceIte,
    List.sum_append,List.sum_cons,List.sum_nil,add_zero,current_pes_producer_range_power_sum]
  have hp:=power_two_positive width; omega

theorem current_pes_producer_cap_brackets (n : Nat) (hn : 3≤n) :
    2^(pesProducerWidth n-1)≤pesProducerCap n ∧
      pesProducerCap n<2^pesProducerWidth n := by
  have hc : 0<pesProducerCap n := by unfold pesProducerCap; omega
  rw [current_pes_producer_width_register]
  simp only [registerWidth,show pesProducerCap n≠0 from by omega,↓reduceIte,Nat.add_sub_cancel]
  exact log2_power_bracket _ hc

theorem current_pes_producer_last_weight_bounds (n : Nat) (hn : 3≤n) :
    1≤pesProducerCap n+1-2^(pesProducerWidth n-1) ∧
      pesProducerCap n+1-2^(pesProducerWidth n-1)≤2^(pesProducerWidth n-1) := by
  obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn
  have hw : 0<pesProducerWidth n := by have h:=current_pes_producer_width_zero n; omega
  have hp : 2^pesProducerWidth n=2*2^(pesProducerWidth n-1) := by
    conv_lhs => rw [show pesProducerWidth n=(pesProducerWidth n-1)+1 from by omega]
    simp [Nat.pow_succ,Nat.mul_comm]
  rw [hp] at hu; omega

theorem current_pes_producer_raw_last_weight (n : Nat) (hn : 3≤n) :
    ((n : Int)+1-(2^pesProducerWidth n : Nat))/2=
      (pesProducerCap n+1-2^(pesProducerWidth n-1) : Nat) := by
  obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn
  have hw : 0<pesProducerWidth n := by have h:=current_pes_producer_width_zero n; omega
  have hp : 2^pesProducerWidth n=2*2^(pesProducerWidth n-1) := by
    conv_lhs => rw [show pesProducerWidth n=(pesProducerWidth n-1)+1 from by omega]
    simp [Nat.pow_succ,Nat.mul_comm]
  have hc:=current_pes_producer_cap_integer n (by omega)
  omega

theorem current_pes_producer_raw_subvars (n : Nat) (hn : 1≤n) :
    pesProducerRawSubvars n=
      (pesProducerWeights (pesProducerWidth n) (pesProducerCap n)).map (fun (w : Nat)=>(4 : Int)*(w : Int)) := by
  unfold pesProducerRawSubvars pesProducerWeights
  rw [List.map_append,List.map_map]
  by_cases hw : pesProducerWidth n=0
  · simp [hw]
  · have hthree : 3≤n := by have h:=current_pes_producer_width_zero n; omega
    simp only [hw,↓reduceIte,List.map_cons,List.map_nil,current_pes_producer_raw_last_weight n hthree]
    simp [Function.comp_def,Int.mul_comm]

theorem current_pes_producer_source_weight_sum (n : Nat) :
    (pesProducerWeights (pesProducerWidth n) (pesProducerCap n)).sum=pesProducerCap n := by
  by_cases hw : pesProducerWidth n=0
  · have hn : n≤2 := (current_pes_producer_width_zero n).mp hw
    have hc : pesProducerCap n=0 := by unfold pesProducerCap; omega
    simp [hw,hc,pesProducerWeights]
  · have hn : 3≤n := by have h:=current_pes_producer_width_zero n; omega
    obtain ⟨hl,_⟩:=current_pes_producer_cap_brackets n hn
    have he : pesProducerWidth n=(pesProducerWidth n-1)+1 := by omega
    simpa only [← he] using current_pes_producer_weights_sum (pesProducerWidth n-1) (pesProducerCap n) (by omega)

theorem current_pes_producer_register_highest_last (width cap : Nat)
    (s : Assignment (width+1)) :
    pesProducerRegisterValue (width+1) cap s=relaxedValue width cap (manuscriptSplitHighest width s) := by
  unfold pesProducerRegisterValue
  rw [Fin.sum_univ_castSucc]
  have hlow : ∀ i : Fin width,
      pesProducerWeight (width+1) cap i.castSucc=2^i.val := by
    intro i; have hi:=i.isLt; simp [pesProducerWeight,show i.val+1<width+1 from by omega]
  simp_rw [hlow]
  have hlast : pesProducerWeight (width+1) cap (Fin.last width)=cap+1-2^width := by
    simp [pesProducerWeight]
  rw [hlast]
  rw [← manuscript_binary_value_weighted_sum]
  rfl

theorem current_pes_producer_register_bound (width cap : Nat)
    (hlo : 2^width≤cap+1) (s : Assignment (width+1)) :
    pesProducerRegisterValue (width+1) cap s≤cap := by
  rw [current_pes_producer_register_highest_last]
  exact relaxedValue_bound _ _ hlo _

theorem current_pes_producer_register_covers (width cap value : Nat)
    (hlo : 2^width≤cap+1) (hhi : cap+1≤2^(width+1)) (hv : value≤cap) :
    ∃ s : Assignment (width+1), pesProducerRegisterValue (width+1) cap s=value := by
  obtain ⟨s,hs⟩:=relaxedValue_covers width cap value hlo hhi hv
  exact ⟨manuscriptJoinHighest width s,by rw [current_pes_producer_register_highest_last,manuscript_split_join_highest,hs]⟩

theorem current_pes_producer_source_register_range (n value : Nat) :
    (∃ s : Assignment (pesProducerWidth n), pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n) s=value) ↔
      value≤pesProducerCap n := by
  generalize hew : pesProducerWidth n=width
  cases width with
  | zero =>
    have hn : n≤2 := (current_pes_producer_width_zero n).mp hew
    have hc : pesProducerCap n=0 := by unfold pesProducerCap; omega
    simp only [hc,pesProducerRegisterValue,Finset.univ_eq_empty,Finset.sum_empty,Nat.le_zero]
    constructor
    · rintro ⟨_,h⟩; exact h.symm
    · intro h; exact ⟨Fin.elim0,h.symm⟩
  | succ width =>
    have hn : 3≤n := by have h:=current_pes_producer_width_zero n; omega
    obtain ⟨hl,hu⟩:=current_pes_producer_cap_brackets n hn
    simp only [hew,Nat.add_sub_cancel] at hl hu
    constructor
    · rintro ⟨s,hs⟩
      have h:=current_pes_producer_register_bound width (pesProducerCap n) (by omega) s; omega
    · intro hv
      exact current_pes_producer_register_covers width (pesProducerCap n) value (by omega) (by omega) hv

theorem current_pes_producer_mixed_coefficients (a b : Int) :
    ((4*a)*(4*b))/2=8*a*b := by
  have h : (4*a)*(4*b)=2*(8*a*b) := by ring
  rw [h]; omega

end CryptoQUBO
