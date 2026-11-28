module
public import CryptoQUBO.CurrentPesFirstZero
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Python slice stride2, applied after its one-row drop. -/
def pesEveryOther {α : Type} : List α → List α
  | [] => []
  | [a] => [a]
  | a::_::tail => a::pesEveryOther tail

def pesProducerOddRows (n : Nat) : List (List Int) :=
  pesEveryOther ((pesProducerSubchecks n).drop 1)

def pesProducerZIndices (n : Nat) : List Nat :=
  (pesProducerOddRows n).map (fun row=>row.idxOf 0)

def pesProducerReturnedSet (n : Nat) (j : Fin (pesProducerWidth n)) : Finset Nat :=
  ((Finset.range (pesProducerZIndices n).length).filter
    (fun i=>((pesProducerZIndices n)[i]?.getD 0 &&& 2^j.val)≠0)).image (fun i=>2*i+1)

def pesProducerReturnedSets (n : Nat) : List (Finset Nat) :=
  List.ofFn (pesProducerReturnedSet n)

theorem current_pes_returned_every_other_range {α : Type} (f : Nat → α) (start len : Nat) :
    pesEveryOther ((List.range' start len).map f)=
      (List.range' start ((len+1)/2) 2).map f := by
  induction len using Nat.strong_induction_on generalizing start with
  | h len ih =>
    cases len with
    | zero => simp [pesEveryOther]
    | succ len =>
      cases len with
      | zero => simp [List.range'_succ,pesEveryOther]
      | succ len =>
        have he : (len+1+1+1)/2=(len+1)/2+1 := by omega
        simp only [List.range'_succ,List.map_cons,pesEveryOther]
        rw [ih len (by omega)]
        rw [he,List.range'_succ]
        simp [Nat.add_assoc]

theorem current_pes_returned_drop_population_range (n : Nat) :
    (List.range (n+1)).drop 1=List.range' 1 n := by
  rw [List.range_eq_range']
  simp [List.range'_succ]

theorem current_pes_returned_stride_range_literal (start len : Nat) :
    List.range' start len 2=(List.range len).map (fun i=>start+2*i) := by
  apply List.ext_getElem
  · simp
  · intro i hi hj; simp

theorem current_pes_returned_odd_rows_literal (n : Nat) (hn : 1≤n) :
    pesProducerOddRows n=(List.range (pesProducerCap n+1)).map (fun i=>pesProducerSubcheckRow n (2*i+1)) := by
  unfold pesProducerOddRows pesProducerSubchecks
  rw [← List.map_drop,current_pes_returned_drop_population_range,current_pes_returned_every_other_range]
  have he : (n+1)/2=pesProducerCap n+1 := by unfold pesProducerCap; omega
  rw [he,current_pes_returned_stride_range_literal,List.map_map]
  simp [Function.comp_def,Nat.add_comm,Nat.mul_comm]

theorem current_pes_returned_odd_rows_length (n : Nat) (hn : 1≤n) :
    (pesProducerOddRows n).length=pesProducerCap n+1 := by
  rw [current_pes_returned_odd_rows_literal n hn]; simp

theorem current_pes_returned_zindices_literal (n : Nat) (hn : 1≤n) :
    pesProducerZIndices n=(List.range (pesProducerCap n+1)).map (fun i=>pesProducerFirstZero n (2*i+1)) := by
  rw [pesProducerZIndices,current_pes_returned_odd_rows_literal n hn,List.map_map]
  rfl

theorem current_pes_returned_zindices_length (n : Nat) (hn : 1≤n) :
    (pesProducerZIndices n).length=pesProducerCap n+1 := by
  rw [current_pes_returned_zindices_literal n hn]; simp

theorem current_pes_returned_population_bounds (n i : Nat) (hn : 1≤n) (hi : i<pesProducerCap n+1) :
    1≤2*i+1 ∧ 2*i+1≤n ∧ (2*i+1)%2=1 := by
  unfold pesProducerCap at hi; omega

theorem current_pes_returned_zindex_lookup (n i : Nat) (hn : 1≤n) (hi : i<pesProducerCap n+1) :
    (pesProducerZIndices n)[i]?=some (pesCoverClosedSeed n (pesProducerWidth n) (2*i+1)) := by
  rw [current_pes_returned_zindices_literal n hn]
  rw [List.getElem?_map,List.getElem?_range hi]
  simp only [Option.map_some]
  obtain ⟨hp,hpn,ho⟩:=current_pes_returned_population_bounds n i hn hi
  rw [current_pes_first_idxOf_literal n (2*i+1) hn hp hpn ho]

theorem current_pes_returned_set_membership (n p : Nat) (hn : 1≤n)
    (j : Fin (pesProducerWidth n)) :
    p∈pesProducerReturnedSet n j ↔
      1≤p ∧ p≤n ∧ p%2=1 ∧ (pesCoverClosedSeed n (pesProducerWidth n) p &&& 2^j.val)≠0 := by
  unfold pesProducerReturnedSet
  rw [current_pes_returned_zindices_length n hn]
  simp only [Finset.mem_image,Finset.mem_filter,Finset.mem_range]
  constructor
  · rintro ⟨i,⟨hi,hbit⟩,he⟩
    obtain ⟨hp,hpn,ho⟩:=current_pes_returned_population_bounds n i hn hi
    rw [current_pes_returned_zindex_lookup n i hn hi] at hbit
    simp only [Option.getD_some] at hbit
    subst p; exact ⟨hp,hpn,ho,hbit⟩
  · rintro ⟨hp,hpn,ho,hbit⟩
    let i:=(p-1)/2
    have hi : i<pesProducerCap n+1 := by unfold i pesProducerCap; omega
    have he : 2*i+1=p := by unfold i; omega
    refine ⟨i,⟨hi,?_⟩,he⟩
    rw [current_pes_returned_zindex_lookup n i hn hi]
    simp only [Option.getD_some,he]
    exact hbit

theorem current_pes_returned_seed_set_equality (n : Nat) (hn : 1≤n)
    (j : Fin (pesProducerWidth n)) :
    pesProducerReturnedSet n j=pesOddSeedSet n (pesProducerWidth n) j := by
  have hn3:=current_pes_append_positive_width n j
  obtain ⟨hl,hu⟩:=current_pes_cover_source_dimension_brackets n (by omega)
  apply Finset.ext; intro p
  rw [current_pes_returned_set_membership n p hn j,current_pes_seed_odd_membership n _ j p hl hu]
  simp [pesOddSeedBits,coveringSourceBits,covering_source_bitmask_iff]

theorem current_pes_returned_sets_length (n : Nat) :
    (pesProducerReturnedSets n).length=pesProducerWidth n := by simp [pesProducerReturnedSets]

theorem current_pes_returned_sets_zero_width (n : Nat) (hn : n≤2) :
    pesProducerReturnedSets n=[] := by
  have hw:=(current_pes_producer_width_zero n).mpr hn
  simp [pesProducerReturnedSets,hw]

theorem current_pes_returned_reconstructs_odd_root (n p : Nat) (hn : 1≤n)
    (hp : 1≤p) (hpn : p≤n) (ho : p%2=1) :
    pesProducerActualEnergy n p (fun j=>decide (p∈pesProducerReturnedSet n j))=0 := by
  have hs : (fun j=>decide (p∈pesProducerReturnedSet n j))=pesOddSeedBits n (pesProducerWidth n) p := by
    by_cases hsmall : n≤2
    · have hw:=(current_pes_producer_width_zero n).mpr hsmall
      funext j; have h:=j.isLt; omega
    · simp_rw [current_pes_returned_seed_set_equality n hn]
      exact current_pes_append_selection_exact n p (by omega) hp hpn ho
  rw [hs]; exact current_pes_actual_odd_witness n p hn hp hpn ho

theorem current_pes_returned_shift_population (i : Nat) : (i <<< 1)+1=2*i+1 := by
  simp [Nat.shiftLeft_eq,Nat.mul_comm]

theorem current_pes_returned_sets_range_literal (n : Nat) :
    pesProducerReturnedSets n=(List.range (pesProducerWidth n)).map (fun j=>
      if hj : j<pesProducerWidth n then pesProducerReturnedSet n ⟨j,hj⟩ else ∅) := by
  unfold pesProducerReturnedSets
  apply List.ext_getElem
  · simp
  · intro i hi hj
    have hb : i<pesProducerWidth n := by simpa using hi
    simp [hb]

end CryptoQUBO
