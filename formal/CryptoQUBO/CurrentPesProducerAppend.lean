module
public import CryptoQUBO.CurrentPesProducerAlgebra
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesProducerMaximum (n : Nat) (i : Fin (pesProducerWidth n)) : Nat :=
  (pesOddSeedSet n (pesProducerWidth n) i).max' (current_pes_seed_source_nonempty n i)

def pesProducerSelection (n p : Nat) : Assignment (pesProducerWidth n) :=
  fun i=>decide (p∈pesOddSeedSet n (pesProducerWidth n) i)

/-- The entire source append expression. The state contains previously appended entries. -/
def pesProducerAppendValue (n : Nat) (state : List Int) (i : Fin (pesProducerWidth n)) : Int :=
  let x:=pesProducerMaximum n i;
  -(pesProducerBaseAt n x+
    (x : Int)*(∑ j, if x∈pesOddSeedSet n (pesProducerWidth n) j then pesProducerSubvarAt n j else 0)+
    (∑ j, if j.val<i.val ∧ x∈pesOddSeedSet n (pesProducerWidth n) j then state[j.val]?.getD 0 else 0)+
    pesProducerMixedAt n x)

def pesProducerAppendStep (n : Nat) (state : List Int) (i : Nat) : List Int :=
  if hi : i<pesProducerWidth n then state++[pesProducerAppendValue n state ⟨i,hi⟩] else state

def pesProducerIsolatePrefix (n : Nat) : Nat → List Int
  | 0 => []
  | k+1 => pesProducerAppendStep n (pesProducerIsolatePrefix n k) k

def pesProducerRawIsolates (n : Nat) : List Int :=
  (List.range (pesProducerWidth n)).foldl (pesProducerAppendStep n) []

def pesProducerDiagonalNat (n i : Nat) : Int :=
  if hi : i<pesProducerWidth n then pesProducerDiagonal n ⟨i,hi⟩ else 0

theorem current_pes_append_positive_width (n : Nat) (i : Fin (pesProducerWidth n)) : 3≤n := by
  have hi:=i.isLt; have hz:=current_pes_producer_width_zero n; omega

theorem current_pes_append_maximum_member (n : Nat) (i : Fin (pesProducerWidth n)) :
    pesProducerMaximum n i∈pesOddSeedSet n (pesProducerWidth n) i :=
  Finset.max'_mem _ _

theorem current_pes_append_maximum_population (n : Nat) (i : Fin (pesProducerWidth n)) :
    1≤pesProducerMaximum n i ∧ pesProducerMaximum n i≤n ∧ pesProducerMaximum n i%2=1 := by
  have hn:=current_pes_append_positive_width n i
  obtain ⟨hl,hu⟩:=current_pes_cover_source_dimension_brackets n (by omega)
  have h:=(current_pes_seed_odd_membership n _ i _ hl hu).mp (current_pes_append_maximum_member n i)
  exact ⟨h.1,h.2.1,h.2.2.1⟩

theorem current_pes_append_selection_exact (n p : Nat) (hn : 2≤n)
    (hp : 1≤p) (hpn : p≤n) (hodd : p%2=1) :
    pesProducerSelection n p=pesOddSeedBits n (pesProducerWidth n) p := by
  obtain ⟨hl,hu⟩:=current_pes_cover_source_dimension_brackets n hn
  funext j
  have hm : p∈pesOddSeedSet n (pesProducerWidth n) j ↔ pesOddSeedBits n (pesProducerWidth n) p j=true := by
    rw [current_pes_seed_odd_membership n _ j p hl hu]; simp [hp,hpn,hodd]
  unfold pesProducerSelection
  simp only [hm]; cases hb : pesOddSeedBits n (pesProducerWidth n) p j <;> simp

theorem current_pes_append_current_bit (n : Nat) (i : Fin (pesProducerWidth n)) :
    pesProducerSelection n (pesProducerMaximum n i) i=true := by
  simp [pesProducerSelection,current_pes_append_maximum_member]

theorem current_pes_append_later_bits (n : Nat) (i j : Fin (pesProducerWidth n))
    (hij : i<j) : pesProducerSelection n (pesProducerMaximum n i) j=false := by
  have hn:=current_pes_append_positive_width n i
  obtain ⟨hp,hpn,hodd⟩:=current_pes_append_maximum_population n i
  rw [current_pes_append_selection_exact n _ (by omega) hp hpn hodd]
  rw [pesProducerMaximum,current_pes_seed_source_maximum]
  exact current_pes_seed_source_triangular_support n i j hij

theorem current_pes_append_root (n : Nat) (i : Fin (pesProducerWidth n)) :
    (pesProducerMaximum n i : Int)-pesProducerHighOdd n+
      2*(pesProducerRegisterValue (pesProducerWidth n) (pesProducerCap n)
        (pesProducerSelection n (pesProducerMaximum n i)) : Nat)=0 := by
  have hn:=current_pes_append_positive_width n i
  obtain ⟨hp,hpn,hodd⟩:=current_pes_append_maximum_population n i
  rw [current_pes_append_selection_exact n _ (by omega) hp hpn hodd]
  exact current_pes_seed_source_odd_root n _ (by omega) hp hpn hodd

theorem current_pes_append_subvar_selection (n p : Nat) :
    (∑ j, if p∈pesOddSeedSet n (pesProducerWidth n) j then pesProducerSubvarAt n j else 0)=
      ∑ j, pesProducerSubvarAt n j*bit (pesProducerSelection n p j) := by
  apply Finset.sum_congr rfl; intro j _
  by_cases h : p∈pesOddSeedSet n (pesProducerWidth n) j <;> simp [pesProducerSelection,h,bit]

theorem current_pes_append_mixed_selection (n p : Nat) :
    pesProducerMixedAt n p=
      ∑ i, ∑ j, if i<j then (pesProducerSubvarAt n i*pesProducerSubvarAt n j/2)*
        bit (pesProducerSelection n p i)*bit (pesProducerSelection n p j) else 0 := by
  unfold pesProducerMixedAt
  apply Finset.sum_congr rfl; intro i _
  apply Finset.sum_congr rfl; intro j _
  by_cases h : i<j <;> by_cases hi : p∈pesOddSeedSet n (pesProducerWidth n) i <;>
    by_cases hj : p∈pesOddSeedSet n (pesProducerWidth n) j <;> simp [h,hi,hj,pesProducerSelection,bit]

theorem current_pes_append_prefix_diagonal (m : Nat) (d : Fin m → Int)
    (s : Assignment m) (i : Fin m) (hi : s i=true)
    (hlater : ∀ j, i<j → s j=false) :
    (∑ j, d j*bit (s j))=(∑ j, if j<i then d j*bit (s j) else 0)+d i := by
  have hp : ∀ j, d j*bit (s j)=
      (if j<i then d j*bit (s j) else 0)+(if j=i then d i else 0) := by
    intro j
    rcases lt_trichotomy j i with h|h|h
    · have he : j≠i := by intro he; subst j; exact lt_irrefl _ h
      simp [h,he]
    · subst j; simp [hi,bit]
    · have he : j≠i := by intro he; subst j; exact lt_irrefl _ h
      have hn : ¬j<i := by omega
      simp [hn,he,hlater j h,bit]
  calc
    (∑ j, d j*bit (s j))=∑ j, ((if j<i then d j*bit (s j) else 0)+(if j=i then d i else 0)) :=
      Finset.sum_congr rfl (fun j _=>hp j)
    _ = _ := by simp [Finset.sum_add_distrib]

theorem current_pes_append_previous_state (n : Nat) (state : List Int)
    (i : Fin (pesProducerWidth n))
    (hstate : ∀ j : Fin (pesProducerWidth n), j<i → state[j.val]?.getD 0=pesProducerDiagonal n j) :
    (∑ j, if j.val<i.val ∧ pesProducerMaximum n i∈pesOddSeedSet n (pesProducerWidth n) j
      then state[j.val]?.getD 0 else 0)=
      ∑ j, if j<i then pesProducerDiagonal n j*bit (pesProducerSelection n (pesProducerMaximum n i) j) else 0 := by
  apply Finset.sum_congr rfl; intro j _
  by_cases h : j<i
  · have hv : j.val<i.val:=h
    rw [hstate j h]
    by_cases hm : pesProducerMaximum n i∈pesOddSeedSet n (pesProducerWidth n) j <;>
      simp [h,hv,hm,pesProducerSelection,bit]
  · have hv : ¬j.val<i.val:=h
    simp [h,hv]

theorem current_pes_append_value_exact (n : Nat) (state : List Int)
    (i : Fin (pesProducerWidth n))
    (hstate : ∀ j : Fin (pesProducerWidth n), j<i → state[j.val]?.getD 0=pesProducerDiagonal n j) :
    pesProducerAppendValue n state i=pesProducerDiagonal n i := by
  have hn:=current_pes_append_positive_width n i
  have he:=current_pes_producer_square_expansion n (pesProducerMaximum n i) (by omega)
    (pesProducerSelection n (pesProducerMaximum n i))
  rw [current_pes_append_root,zero_pow (by decide : 2≠0)] at he
  have hd:=current_pes_append_prefix_diagonal _ (pesProducerDiagonal n)
    (pesProducerSelection n (pesProducerMaximum n i)) i (current_pes_append_current_bit n i)
    (fun j h=>current_pes_append_later_bits n i j h)
  rw [hd] at he
  unfold pesProducerAppendValue
  dsimp only
  rw [current_pes_append_subvar_selection,current_pes_append_previous_state n state i hstate,
    current_pes_append_mixed_selection]
  omega

theorem current_pes_append_prefix_fold (n k : Nat) :
    pesProducerIsolatePrefix n k=(List.range k).foldl (pesProducerAppendStep n) [] := by
  induction k with
  | zero => rfl
  | succ k ih => simp [pesProducerIsolatePrefix,List.range_succ,List.foldl_append,ih]

theorem current_pes_append_prefix_closed (n k : Nat) (hk : k≤pesProducerWidth n) :
    pesProducerIsolatePrefix n k=(List.range k).map (pesProducerDiagonalNat n) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have hlt : k<pesProducerWidth n := by omega
    have hprior:=ih (by omega)
    have hs : ∀ j : Fin (pesProducerWidth n), j<⟨k,hlt⟩ →
        (pesProducerIsolatePrefix n k)[j.val]?.getD 0=pesProducerDiagonal n j := by
      intro j hj
      rw [hprior,List.getElem?_map,List.getElem?_range hj]
      simp [pesProducerDiagonalNat,j.isLt]
    simp only [pesProducerIsolatePrefix,pesProducerAppendStep,hlt,↓reduceDIte]
    rw [current_pes_append_value_exact n _ ⟨k,hlt⟩ hs,hprior]
    simp [List.range_succ,pesProducerDiagonalNat,hlt]

theorem current_pes_append_final_literal (n : Nat) :
    pesProducerRawIsolates n=List.ofFn (pesProducerDiagonal n) := by
  rw [pesProducerRawIsolates,← current_pes_append_prefix_fold,current_pes_append_prefix_closed n _ (by omega)]
  apply List.ext_getElem
  · simp
  · intro i hi hj
    have hi' : i<pesProducerWidth n := by simpa using hi
    simp [pesProducerDiagonalNat,hi']

theorem current_pes_append_final_length (n : Nat) :
    (pesProducerRawIsolates n).length=pesProducerWidth n := by
  rw [current_pes_append_final_literal]; simp

theorem current_pes_append_final_lookup (n : Nat) (i : Fin (pesProducerWidth n)) :
    (pesProducerRawIsolates n)[i.val]?.getD 0=pesProducerDiagonal n i := by
  rw [current_pes_append_final_literal]; simp

theorem current_pes_append_zero_width (n : Nat) (hn : n≤2) :
    pesProducerRawIsolates n=[] := by
  rw [pesProducerRawIsolates,(current_pes_producer_width_zero n).mpr hn]; rfl

theorem current_pes_append_range_sum (k : Nat) (f : Nat → Int) :
    ((List.range k).map f).sum=∑ i : Fin k, f i.val := by
  have he : (List.range k).map f=List.ofFn (fun i : Fin k=>f i.val) := by
    apply List.ext_getElem
    · simp
    · intro i hi hj; simp
  rw [he,List.sum_ofFn]

theorem current_pes_append_filtered_prefix_sum (m k : Nat) (f : Nat → Int)
    (hk : k≤m) :
    (∑ i : Fin m, if i.val<k then f i.val else 0)=∑ i : Fin k, f i.val := by
  induction m generalizing k with
  | zero =>
    have he : k=0 := by omega
    subst k; simp
  | succ m ih =>
    by_cases h : k≤m
    · rw [Fin.sum_univ_castSucc]
      simp only [Fin.val_castSucc,Fin.val_last,show ¬m<k from by omega,↓reduceIte,add_zero]
      exact ih k h
    · have he : k=m+1 := by omega
      subst k
      apply Finset.sum_congr rfl
      intro i _; simp [i.isLt]

theorem current_pes_append_previous_range_literal (n : Nat) (state : List Int)
    (i : Fin (pesProducerWidth n)) :
    (∑ j, if j.val<i.val ∧ pesProducerMaximum n i∈pesOddSeedSet n (pesProducerWidth n) j
      then state[j.val]?.getD 0 else 0)=
      ((List.range i.val).map (fun j=>if hj : j<pesProducerWidth n then
        if pesProducerMaximum n i∈pesOddSeedSet n (pesProducerWidth n) ⟨j,hj⟩ then state[j]?.getD 0 else 0
        else 0)).sum := by
  rw [current_pes_append_range_sum]
  let f : Nat → Int:=fun j=>if hj : j<pesProducerWidth n then
    if pesProducerMaximum n i∈pesOddSeedSet n (pesProducerWidth n) ⟨j,hj⟩ then state[j]?.getD 0 else 0 else 0
  have he:=current_pes_append_filtered_prefix_sum (pesProducerWidth n) i.val f (by have h:=i.isLt; omega)
  rw [← he]
  apply Finset.sum_congr rfl; intro j _
  by_cases h : j.val<i.val <;> simp [f,h,j.isLt]

theorem current_pes_append_prefix_length (n k : Nat) (hk : k≤pesProducerWidth n) :
    (pesProducerIsolatePrefix n k).length=k := by
  rw [current_pes_append_prefix_closed n k hk]; simp

theorem current_pes_append_tail_range_sum (m k : Nat) (f : Nat → Int) (hk : k≤m) :
    (∑ i : Fin m, if k≤i.val then f i.val else 0)=((List.range' k (m-k)).map f).sum := by
  have hlist : List.range m=List.range k++List.range' k (m-k) := by
    simp only [List.range_eq_range']
    simpa [show k+(m-k)=m from by omega] using (List.range'_append_1 (s:=0) (m:=k) (n:=m-k)).symm
  have htotal:=current_pes_append_range_sum m f
  rw [hlist,List.map_append,List.sum_append,current_pes_append_range_sum k f] at htotal
  have hprefix:=current_pes_append_filtered_prefix_sum m k f hk
  have hsplit : (∑ i : Fin m, f i.val)=
      (∑ i : Fin m, if i.val<k then f i.val else 0)+
      (∑ i : Fin m, if k≤i.val then f i.val else 0) := by
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl; intro i _
    by_cases h : i.val<k <;> simp [h,show k≤i.val ↔ ¬i.val<k from by omega]
  omega

theorem current_pes_append_full_subvar_range_literal (n p : Nat) :
    (∑ j, if p∈pesOddSeedSet n (pesProducerWidth n) j then pesProducerSubvarAt n j else 0)=
      ((List.range (pesProducerWidth n)).map (fun j=>if hj : j<pesProducerWidth n then
        if p∈pesOddSeedSet n (pesProducerWidth n) ⟨j,hj⟩ then (pesProducerRawSubvars n)[j]?.getD 0 else 0
        else 0)).sum := by
  rw [current_pes_append_range_sum]
  apply Finset.sum_congr rfl; intro j _
  simp [j.isLt,pesProducerSubvarAt]

theorem current_pes_append_mixed_range_literal (n p : Nat) :
    pesProducerMixedAt n p=
      ((List.range (pesProducerWidth n)).map (fun a=>if ha : a<pesProducerWidth n then
        ((List.range' (a+1) (pesProducerWidth n-(a+1))).map (fun b=>if hb : b<pesProducerWidth n then
          if p∈pesOddSeedSet n (pesProducerWidth n) ⟨a,ha⟩ ∧ p∈pesOddSeedSet n (pesProducerWidth n) ⟨b,hb⟩
            then (pesProducerRawSubvars n)[a]?.getD 0*(pesProducerRawSubvars n)[b]?.getD 0/2 else 0
          else 0)).sum else 0)).sum := by
  rw [current_pes_append_range_sum]
  unfold pesProducerMixedAt
  apply Finset.sum_congr rfl; intro i _
  simp only [i.isLt,↓reduceDIte]
  let f : Nat → Int:=fun b=>if hb : b<pesProducerWidth n then
    if p∈pesOddSeedSet n (pesProducerWidth n) i ∧ p∈pesOddSeedSet n (pesProducerWidth n) ⟨b,hb⟩
      then (pesProducerRawSubvars n)[i.val]?.getD 0*(pesProducerRawSubvars n)[b]?.getD 0/2 else 0 else 0
  have he:=current_pes_append_tail_range_sum (pesProducerWidth n) (i.val+1) f (by have h:=i.isLt; omega)
  change (∑ j, if i<j ∧ p∈pesOddSeedSet n (pesProducerWidth n) i ∧ p∈pesOddSeedSet n (pesProducerWidth n) j
    then pesProducerSubvarAt n i*pesProducerSubvarAt n j/2 else 0)=((List.range' (i.val+1) (pesProducerWidth n-(i.val+1))).map f).sum
  rw [← he]
  apply Finset.sum_congr rfl; intro j _
  have ho : i<j ↔ i.val+1≤j.val := by omega
  by_cases hij : i<j <;> by_cases hi : p∈pesOddSeedSet n (pesProducerWidth n) i <;>
    by_cases hj : p∈pesOddSeedSet n (pesProducerWidth n) j <;> simp [f,pesProducerSubvarAt,← ho,hij,hi,hj,j.isLt]

theorem current_pes_append_prefix_safe_lookup (n k i : Nat)
    (hk : k≤pesProducerWidth n) (hi : i<k) :
    (pesProducerIsolatePrefix n k)[i]?=some (pesProducerDiagonalNat n i) := by
  rw [current_pes_append_prefix_closed n k hk,List.getElem?_map,List.getElem?_range hi]; rfl

end CryptoQUBO
