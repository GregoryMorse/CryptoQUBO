module
public import CryptoQUBO.BatchCurrentPesFirstZero
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- The actual ascending nested Python range stream, before coefficient lookup. -/
def pesProducerRawPairStream (m : Nat) : List (Nat × Nat) :=
  ((List.range m).map (fun a=>
    (List.range' (a+1) (m-(a+1))).map (fun b=>(a,b)))).flatten

def pesProducerRawMixedList (n : Nat) : List Int :=
  (pesProducerRawPairStream (pesProducerWidth n)).map (fun p=>
    (pesProducerRawSubvars n)[p.1]?.getD 0*(pesProducerRawSubvars n)[p.2]?.getD 0/2)

def pesProducerReturnedPacket (n : Nat) :
    List (Finset Nat) × (Int × Int × Int) × List Int × List Int × List Int :=
  (pesProducerReturnedSets n,pesProducerRawInputCoefficients n,
    pesProducerRawSubvars n,pesProducerRawIsolates n,pesProducerRawMixedList n)

theorem current_pes_packet_tail_filter (m k : Nat) (hk : k≤m) :
    List.range' k (m-k)=(List.range m).filter (fun a=>decide (k≤a)) := by
  have hlist : List.range m=List.range k++List.range' k (m-k) := by
    simp only [List.range_eq_range']
    simpa [show k+(m-k)=m from by omega] using
      (List.range'_append_1 (s:=0) (m:=k) (n:=m-k)).symm
  have hp : (List.range k).filter (fun a=>decide (k≤a))=[] := by
    apply List.filter_eq_nil_iff.mpr
    intro a ha
    have h:=List.mem_range.mp ha
    simp only [Bool.not_eq_true,decide_eq_false_iff_not]
    omega
  have ht : (List.range' k (m-k)).filter (fun a=>decide (k≤a))=List.range' k (m-k) := by
    apply List.filter_eq_self.mpr
    intro a ha
    obtain ⟨i,hi,he⟩:=List.mem_range'.mp ha
    simp only [decide_eq_true_eq]
    omega
  rw [hlist,List.filter_append,hp,ht,List.nil_append]

theorem current_pes_packet_range_ofFn {α : Type} (m : Nat) (f : Nat → α) :
    (List.range m).map f=List.ofFn (fun i : Fin m=>f i.val) := by
  apply List.ext_getElem
  · simp
  · intro i hi hj; simp

theorem current_pes_packet_filter_singletons {α β : Type} (xs : List α)
    (p : α → Bool) (f : α → β) :
    ((xs.map (fun a=>if p a then [f a] else [])).flatten)=(xs.filter p).map f := by
  induction xs with
  | nil => simp
  | cons a xs ih => cases h : p a <;> simp [h,ih]

theorem current_pes_packet_pair_order (m : Nat) :
    pesProducerRawPairStream m=(pesEmissionUpperPairs m).map (fun p=>(p.1.val,p.2.val)) := by
  unfold pesProducerRawPairStream pesEmissionUpperPairs
  simp only [List.map_flatten,List.map_ofFn]
  rw [current_pes_packet_range_ofFn]
  apply congrArg List.flatten
  apply congrArg List.ofFn
  funext i
  simp only [Function.comp_def,List.map_flatten,List.map_ofFn]
  simp only [Function.comp_def,apply_ite,List.map_cons,List.map_nil]
  have hk : i.val+1≤m := by have h:=i.isLt; omega
  rw [current_pes_packet_tail_filter m (i.val+1) hk]
  rw [← current_pes_packet_filter_singletons]
  rw [current_pes_packet_range_ofFn]
  apply congrArg List.flatten
  apply congrArg List.ofFn
  funext j
  have he : i<j ↔ i.val+1≤j.val := by omega
  simp [he]

theorem current_pes_packet_mixed_order (n : Nat) :
    pesProducerRawMixedList n=(pesEmissionUpperPairs (pesProducerWidth n)).map
      (fun p=>pesProducerSubvarAt n p.1*pesProducerSubvarAt n p.2/2) := by
  rw [pesProducerRawMixedList,current_pes_packet_pair_order,List.map_map]
  rfl

theorem current_pes_packet_subvar_length (n : Nat) (hn : 1≤n) :
    (pesProducerRawSubvars n).length=pesProducerWidth n := by
  rw [current_pes_producer_raw_subvars n hn,current_pes_producer_weights_literal]
  simp

theorem current_pes_packet_pair_bounds (m a b : Nat) (h : (a,b)∈pesProducerRawPairStream m) :
    a<b ∧ b<m := by
  unfold pesProducerRawPairStream at h
  obtain ⟨row,hrow,hmem⟩:=List.mem_flatten.mp h
  obtain ⟨i,hi,he⟩:=List.mem_map.mp hrow
  subst row
  obtain ⟨j,hj,hij⟩:=List.mem_map.mp hmem
  obtain ⟨h1,h2⟩:=Prod.mk.inj hij
  subst a; subst b
  have hi':=List.mem_range.mp hi
  obtain ⟨offset,hoff,ho⟩:=List.mem_range'.mp hj
  simp only [Nat.one_mul] at ho
  omega

theorem current_pes_packet_literal (n : Nat) :
    pesProducerReturnedPacket n=(pesProducerReturnedSets n,pesProducerRawInputCoefficients n,
      pesProducerRawSubvars n,pesProducerRawIsolates n,
      (pesEmissionUpperPairs (pesProducerWidth n)).map
        (fun p=>pesProducerSubvarAt n p.1*pesProducerSubvarAt n p.2/2)) := by
  rw [pesProducerReturnedPacket,current_pes_packet_mixed_order]

theorem current_pes_packet_pair_length (m : Nat) :
    (pesProducerRawPairStream m).length=m*(m-1)/2 := by
  have he : (List.range m).map (fun a=>m-(a+1))=(List.range m).reverse := by
    apply List.ext_getElem
    · simp
    · intro i hi hj
      simp only [List.length_map,List.length_range] at hi
      simp [List.getElem_reverse,hi]
      omega
  simp only [pesProducerRawPairStream,List.length_flatten,List.map_map,Function.comp_def,
    List.length_map,List.length_range']
  rw [he,List.sum_reverse,List.range_eq_range',List.sum_range']
  simp

theorem current_pes_packet_mixed_length (n : Nat) :
    (pesProducerRawMixedList n).length=pesProducerWidth n*(pesProducerWidth n-1)/2 := by
  rw [pesProducerRawMixedList,List.length_map,current_pes_packet_pair_length]

theorem current_pes_packet_mixidx_lookup (n idx : Nat) :
    (pesProducerRawMixedList n)[idx]?=
      ((pesProducerRawPairStream (pesProducerWidth n))[idx]?).map (fun p=>
        (pesProducerRawSubvars n)[p.1]?.getD 0*(pesProducerRawSubvars n)[p.2]?.getD 0/2) := by
  simp [pesProducerRawMixedList]

theorem current_pes_packet_subvar_lookup_safe (n : Nat) (hn : 1≤n) (a b : Nat)
    (h : (a,b)∈pesProducerRawPairStream (pesProducerWidth n)) :
    a<(pesProducerRawSubvars n).length ∧ b<(pesProducerRawSubvars n).length := by
  rw [current_pes_packet_subvar_length n hn]
  obtain ⟨hab,hb⟩:=current_pes_packet_pair_bounds _ _ _ h
  omega

theorem current_pes_packet_normalized (n : Nat) (hn : 1≤n) :
    pesProducerReturnedPacket n=
      (List.ofFn (pesOddSeedSet n (pesProducerWidth n)),
       (1-2*pesProducerHighOdd n,2,(pesProducerHighOdd n)^2),
       List.ofFn (fun j : Fin (pesProducerWidth n)=>
         (4 : Int)*(pesProducerWeight (pesProducerWidth n) (pesProducerCap n) j : Int)),
       List.ofFn (pesProducerDiagonal n),
       (pesEmissionUpperPairs (pesProducerWidth n)).map
         (fun p=>pesProducerSubvarAt n p.1*pesProducerSubvarAt n p.2/2)) := by
  rw [current_pes_packet_literal,current_pes_producer_input_coefficients n hn,
      current_pes_producer_raw_subvars n hn,current_pes_producer_weights_literal,
      List.map_ofFn,current_pes_append_final_literal]
  have hc : pesProducerReturnedSets n=List.ofFn (pesOddSeedSet n (pesProducerWidth n)) := by
    unfold pesProducerReturnedSets
    apply congrArg List.ofFn; funext j
    exact current_pes_returned_seed_set_equality n hn j
  rw [hc]
  rfl

theorem current_pes_packet_width_zero (n : Nat) (hn : n≤2) :
    pesProducerReturnedPacket n=([],pesProducerRawInputCoefficients n,[],[],[]) := by
  have hw:=(current_pes_producer_width_zero n).mpr hn
  simp [pesProducerReturnedPacket,pesProducerReturnedSets,pesProducerRawSubvars,
    current_pes_append_zero_width n hn,pesProducerRawMixedList,pesProducerRawPairStream,hw]

end CryptoQUBO
