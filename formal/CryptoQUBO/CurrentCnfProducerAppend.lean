module
public import CryptoQUBO.CurrentCnfProducerAlgebra
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_append_positive_width (n : Nat) (i : Fin (cnfSourceAuxWidth n)) :
    3≤n := by
  have hi:=i.isLt
  have hz : cnfSourceAuxWidth n=0 ↔ n≤2 := by
    rw [current_cnf_producer_width,current_pes_producer_width_zero]
  omega

def cnfProducerMaximum (n : Nat) (i : Fin (cnfSourceAuxWidth n)) : Nat :=
  (pesCoverSeedSet n (cnfSourceAuxWidth n) i).max'
    (current_cnf_seed_nonempty n (by have h:=current_cnf_append_positive_width n i; omega) i)

def cnfProducerAppendValue (n : Nat) (state : List Int) (i : Fin (cnfSourceAuxWidth n)) : Int :=
  let x:=cnfProducerMaximum n i;
  -(cnfProducerBaseAt n x+
    (x : Int)*(∑ j, if x∈pesCoverSeedSet n (cnfSourceAuxWidth n) j then cnfProducerSubvarAt n j else 0)+
    (∑ j, if j.val<i.val ∧ x∈pesCoverSeedSet n (cnfSourceAuxWidth n) j then state[j.val]?.getD 0 else 0)+
    cnfProducerMixedAt n x)

def cnfProducerAppendStep (n : Nat) (state : List Int) (i : Nat) : List Int :=
  if hi : i<cnfSourceAuxWidth n then state++[cnfProducerAppendValue n state ⟨i,hi⟩] else state

def cnfProducerIsolatePrefix (n : Nat) : Nat → List Int
  | 0 => []
  | k+1 => cnfProducerAppendStep n (cnfProducerIsolatePrefix n k) k

def cnfProducerRawIsolates (n : Nat) : List Int :=
  (List.range (cnfSourceAuxWidth n)).foldl (cnfProducerAppendStep n) []

def cnfProducerDiagonalNat (n i : Nat) : Int :=
  if hi : i<cnfSourceAuxWidth n then cnfProducerDiagonal n ⟨i,hi⟩ else 0

theorem current_cnf_append_maximum_exact (n : Nat) (i : Fin (cnfSourceAuxWidth n)) :
    cnfProducerMaximum n i=cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) i := by
  exact current_cnf_seed_source_maximum n
    (by have h:=current_cnf_append_positive_width n i; omega) i

theorem current_cnf_append_current_bit (n : Nat) (i : Fin (cnfSourceAuxWidth n)) :
    cnfProducerSelection n (cnfProducerMaximum n i) i=true := by
  have hn:=current_cnf_append_positive_width n i
  rw [current_cnf_append_maximum_exact]
  exact current_cnf_producer_maximum_current_bit n (by omega) i

theorem current_cnf_append_later_bits (n : Nat) (i j : Fin (cnfSourceAuxWidth n))
    (hij : i<j) : cnfProducerSelection n (cnfProducerMaximum n i) j=false := by
  have hn:=current_cnf_append_positive_width n i
  rw [current_cnf_append_maximum_exact]
  exact current_cnf_producer_maximum_later_bits n (by omega) i j hij

theorem current_cnf_append_root (n : Nat) (i : Fin (cnfSourceAuxWidth n)) :
    cnfProducerTwiceEnergy n (cnfSourceAuxWidth n) (cnfProducerMaximum n i)
      (cnfProducerSelection n (cnfProducerMaximum n i))=0 := by
  have hn:=current_cnf_append_positive_width n i
  rw [current_cnf_append_maximum_exact]
  exact current_cnf_producer_maximum_zero n (by omega) i

theorem current_cnf_append_subvar_selection (n p : Nat) :
    (∑ j, if p∈pesCoverSeedSet n (cnfSourceAuxWidth n) j then cnfProducerSubvarAt n j else 0)=
      ∑ j, cnfProducerSubvarAt n j*bit (cnfProducerSelection n p j) := by
  apply Finset.sum_congr rfl; intro j _
  by_cases h : p∈pesCoverSeedSet n (cnfSourceAuxWidth n) j <;> simp [cnfProducerSelection,h,bit]

theorem current_cnf_append_mixed_selection (n p : Nat) :
    cnfProducerMixedAt n p=
      ∑ i, ∑ j, if i<j then cnfProducerSubvarAt n i*cnfProducerSubvarAt n j*
        bit (cnfProducerSelection n p i)*bit (cnfProducerSelection n p j) else 0 := by
  unfold cnfProducerMixedAt
  apply Finset.sum_congr rfl; intro i _
  apply Finset.sum_congr rfl; intro j _
  by_cases h : i<j <;> by_cases hi : p∈pesCoverSeedSet n (cnfSourceAuxWidth n) i <;>
    by_cases hj : p∈pesCoverSeedSet n (cnfSourceAuxWidth n) j <;> simp [h,hi,hj,cnfProducerSelection,bit]

theorem current_cnf_append_previous_state (n : Nat) (state : List Int)
    (i : Fin (cnfSourceAuxWidth n))
    (hstate : ∀ j : Fin (cnfSourceAuxWidth n), j<i → state[j.val]?.getD 0=cnfProducerDiagonal n j) :
    (∑ j, if j.val<i.val ∧ cnfProducerMaximum n i∈pesCoverSeedSet n (cnfSourceAuxWidth n) j
      then state[j.val]?.getD 0 else 0)=
      ∑ j, if j<i then cnfProducerDiagonal n j*bit (cnfProducerSelection n (cnfProducerMaximum n i) j) else 0 := by
  apply Finset.sum_congr rfl; intro j _
  by_cases h : j<i
  · have hv : j.val<i.val:=h
    rw [hstate j h]
    by_cases hm : cnfProducerMaximum n i∈pesCoverSeedSet n (cnfSourceAuxWidth n) j <;>
      simp [h,hv,hm,cnfProducerSelection,bit]
  · have hv : ¬j.val<i.val:=h
    simp [h,hv]

theorem current_cnf_append_value_exact (n : Nat) (state : List Int)
    (i : Fin (cnfSourceAuxWidth n))
    (hstate : ∀ j : Fin (cnfSourceAuxWidth n), j<i → state[j.val]?.getD 0=cnfProducerDiagonal n j) :
    cnfProducerAppendValue n state i=cnfProducerDiagonal n i := by
  have hn:=current_cnf_append_positive_width n i
  have he:=current_cnf_producer_polynomial_expansion n (by omega) (cnfProducerMaximum n i)
    (cnfProducerSelection n (cnfProducerMaximum n i))
  rw [current_cnf_append_root] at he
  have hd:=current_pes_append_prefix_diagonal _ (cnfProducerDiagonal n)
    (cnfProducerSelection n (cnfProducerMaximum n i)) i (current_cnf_append_current_bit n i)
    (fun j h=>current_cnf_append_later_bits n i j h)
  rw [hd] at he
  unfold cnfProducerAppendValue
  dsimp only
  rw [current_cnf_append_subvar_selection,current_cnf_append_previous_state n state i hstate,
    current_cnf_append_mixed_selection]
  omega

theorem current_cnf_append_prefix_fold (n k : Nat) :
    cnfProducerIsolatePrefix n k=(List.range k).foldl (cnfProducerAppendStep n) [] := by
  induction k with
  | zero => rfl
  | succ k ih => simp [cnfProducerIsolatePrefix,List.range_succ,List.foldl_append,ih]

theorem current_cnf_append_prefix_closed (n k : Nat) (hk : k≤cnfSourceAuxWidth n) :
    cnfProducerIsolatePrefix n k=(List.range k).map (cnfProducerDiagonalNat n) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have hlt : k<cnfSourceAuxWidth n := by omega
    have hprior:=ih (by omega)
    have hs : ∀ j : Fin (cnfSourceAuxWidth n), j<⟨k,hlt⟩ →
        (cnfProducerIsolatePrefix n k)[j.val]?.getD 0=cnfProducerDiagonal n j := by
      intro j hj
      rw [hprior,List.getElem?_map,List.getElem?_range hj]
      simp [cnfProducerDiagonalNat,j.isLt]
    simp only [cnfProducerIsolatePrefix,cnfProducerAppendStep,hlt,↓reduceDIte]
    rw [current_cnf_append_value_exact n _ ⟨k,hlt⟩ hs,hprior]
    simp [List.range_succ,cnfProducerDiagonalNat,hlt]

theorem current_cnf_append_final_literal (n : Nat) :
    cnfProducerRawIsolates n=List.ofFn (cnfProducerDiagonal n) := by
  rw [cnfProducerRawIsolates,← current_cnf_append_prefix_fold,current_cnf_append_prefix_closed n _ (by omega)]
  apply List.ext_getElem
  · simp
  · intro i hi hj
    have hi' : i<cnfSourceAuxWidth n := by simpa using hi
    simp [cnfProducerDiagonalNat,hi']

theorem current_cnf_append_final_length (n : Nat) :
    (cnfProducerRawIsolates n).length=cnfSourceAuxWidth n := by
  rw [current_cnf_append_final_literal]; simp

theorem current_cnf_append_final_lookup (n : Nat) (i : Fin (cnfSourceAuxWidth n)) :
    (cnfProducerRawIsolates n)[i.val]?.getD 0=cnfProducerDiagonal n i := by
  rw [current_cnf_append_final_literal]; simp

theorem current_cnf_append_zero_width (n : Nat) (hn : n≤2) :
    cnfProducerRawIsolates n=[] := by
  rw [cnfProducerRawIsolates,current_cnf_producer_width,(current_pes_producer_width_zero n).mpr hn]; rfl

theorem current_cnf_append_previous_range_literal (n : Nat) (state : List Int)
    (i : Fin (cnfSourceAuxWidth n)) :
    (∑ j, if j.val<i.val ∧ cnfProducerMaximum n i∈pesCoverSeedSet n (cnfSourceAuxWidth n) j
      then state[j.val]?.getD 0 else 0)=
      ((List.range i.val).map (fun j=>if hj : j<cnfSourceAuxWidth n then
        if cnfProducerMaximum n i∈pesCoverSeedSet n (cnfSourceAuxWidth n) ⟨j,hj⟩ then state[j]?.getD 0 else 0
        else 0)).sum := by
  rw [current_pes_append_range_sum]
  let f : Nat → Int:=fun j=>if hj : j<cnfSourceAuxWidth n then
    if cnfProducerMaximum n i∈pesCoverSeedSet n (cnfSourceAuxWidth n) ⟨j,hj⟩ then state[j]?.getD 0 else 0 else 0
  have he:=current_pes_append_filtered_prefix_sum (cnfSourceAuxWidth n) i.val f (by have h:=i.isLt; omega)
  rw [← he]
  apply Finset.sum_congr rfl; intro j _
  by_cases h : j.val<i.val <;> simp [f,h,j.isLt]

theorem current_cnf_append_prefix_length (n k : Nat) (hk : k≤cnfSourceAuxWidth n) :
    (cnfProducerIsolatePrefix n k).length=k := by
  rw [current_cnf_append_prefix_closed n k hk]; simp

theorem current_cnf_append_full_subvar_range_literal (n p : Nat) :
    (∑ j, if p∈pesCoverSeedSet n (cnfSourceAuxWidth n) j then cnfProducerSubvarAt n j else 0)=
      ((List.range (cnfSourceAuxWidth n)).map (fun j=>if hj : j<cnfSourceAuxWidth n then
        if p∈pesCoverSeedSet n (cnfSourceAuxWidth n) ⟨j,hj⟩ then (cnfProducerRawSubvars n)[j]?.getD 0 else 0
        else 0)).sum := by
  rw [current_pes_append_range_sum]
  apply Finset.sum_congr rfl; intro j _
  simp [j.isLt,cnfProducerSubvarAt]

theorem current_cnf_append_mixed_range_literal (n p : Nat) :
    cnfProducerMixedAt n p=
      ((List.range (cnfSourceAuxWidth n)).map (fun a=>if ha : a<cnfSourceAuxWidth n then
        ((List.range' (a+1) (cnfSourceAuxWidth n-(a+1))).map (fun b=>if hb : b<cnfSourceAuxWidth n then
          if p∈pesCoverSeedSet n (cnfSourceAuxWidth n) ⟨a,ha⟩ ∧ p∈pesCoverSeedSet n (cnfSourceAuxWidth n) ⟨b,hb⟩
            then (cnfProducerRawSubvars n)[a]?.getD 0*(cnfProducerRawSubvars n)[b]?.getD 0 else 0
          else 0)).sum else 0)).sum := by
  rw [current_pes_append_range_sum]
  unfold cnfProducerMixedAt
  apply Finset.sum_congr rfl; intro i _
  simp only [i.isLt,↓reduceDIte]
  let f : Nat → Int:=fun b=>if hb : b<cnfSourceAuxWidth n then
    if p∈pesCoverSeedSet n (cnfSourceAuxWidth n) i ∧ p∈pesCoverSeedSet n (cnfSourceAuxWidth n) ⟨b,hb⟩
      then (cnfProducerRawSubvars n)[i.val]?.getD 0*(cnfProducerRawSubvars n)[b]?.getD 0 else 0 else 0
  have he:=current_pes_append_tail_range_sum (cnfSourceAuxWidth n) (i.val+1) f (by have h:=i.isLt; omega)
  change (∑ j, if i<j ∧ p∈pesCoverSeedSet n (cnfSourceAuxWidth n) i ∧ p∈pesCoverSeedSet n (cnfSourceAuxWidth n) j
    then cnfProducerSubvarAt n i*cnfProducerSubvarAt n j else 0)=((List.range' (i.val+1) (cnfSourceAuxWidth n-(i.val+1))).map f).sum
  rw [← he]
  apply Finset.sum_congr rfl; intro j _
  have ho : i<j ↔ i.val+1≤j.val := by omega
  by_cases hij : i<j <;> by_cases hi : p∈pesCoverSeedSet n (cnfSourceAuxWidth n) i <;>
    by_cases hj : p∈pesCoverSeedSet n (cnfSourceAuxWidth n) j <;> simp [f,cnfProducerSubvarAt,← ho,hij,hi,hj,j.isLt]

theorem current_cnf_append_prefix_safe_lookup (n k i : Nat)
    (hk : k≤cnfSourceAuxWidth n) (hi : i<k) :
    (cnfProducerIsolatePrefix n k)[i]?=some (cnfProducerDiagonalNat n i) := by
  rw [current_cnf_append_prefix_closed n k hk,List.getElem?_map,List.getElem?_range hi]; rfl
end CryptoQUBO
