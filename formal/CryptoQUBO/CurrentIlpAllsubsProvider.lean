module
public import CryptoQUBO.CurrentIlpAllsubsCodes
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_ilp_allsubs_flattened_lookup (n m : Nat) (pre post : List Int)
    (table : Fin (2^n) → Fin m → Int)
    (hlen : pre.length=(n+m)*(n+m+1)/2+1)
    (i : Fin (2^n)) (j : Fin m) :
    (pre++(List.ofFn fun k => List.ofFn (table k)).flatten++post)[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?=some (table i j) := by
  have h := current_ilp_append_lookup pre
    (List.ofFn fun k => List.ofFn (table k)).flatten post (i.val*m+j.val) (table i j)
    (current_ilp_flat_uniform_position m (2^n) table i j)
  simpa only [hlen,Nat.add_assoc] using h

def IlpAllsubsTableRows {n m : Nat} (coeffs : List Int)
    (table : Fin (2^n) → Fin m → Bool) (f : Assignment n → Bool) : Prop :=
  let row := fun u z => (ilpPackedSlots n m).map (ilpPackedFeature u z)
  let z := fun u => table ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩
  ∀ u,(if f u then ilpPackedDot coeffs (row u (z u))=0
    else ilpPackedDot coeffs ((row u (z u)).map Neg.neg)≤ -olderSynthesisViolation f u) ∧
    ∀ bad : Assignment m,(∃ j,bad j=true) →
      ilpPackedDot coeffs
        ((row u (fun j => Bool.xor (z u j) (bad j))).map Neg.neg)≤ -olderSynthesisViolation f u

theorem current_ilp_allsubs_get_nary_func (n m : Nat) (full : List Int)
    (hb : ∀ (i : Fin (2^n)) (j : Fin m),
      let v := (full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0
      0≤v ∧ v≤1) (u : Assignment n) (j : Fin m) :
    pesFunctionSourceValue (ilpAllsubsSourceCode n m full j) (List.ofFn u)=
      ilpAllsubsReadTable n m full
        ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩ j := by
  rw [current_ilp_allsubs_source_code_table n m full hb]
  rw [pesFunctionSourceValue,current_cnf_tagged_source_index_fold,
    current_cnf_tagged_nat_mask_bit,←Nat.testBit_eq_decide_div_mod_eq]
  change Nat.testBit (ilpAllsubsTableCode (ilpAllsubsReadTable n m full) j)
    (cnfNaryTruthIndex n u)=_
  exact current_ilp_allsubs_table_code_bit _
    ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩ j

theorem current_ilp_allsubs_source_rows (n m : Nat) (full coeffs : List Int)
    (f : Assignment n → Bool)
    (hb : ∀ (i : Fin (2^n)) (j : Fin m),
      let v := (full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0
      0≤v ∧ v≤1)
    (hr : IlpAllsubsTableRows coeffs (ilpAllsubsReadTable n m full) f) :
    IlpPackedVectorRows coeffs (fun j => (ilpAllsubsSourceCode n m full j).toNat) f := by
  have he (u : Assignment n) :
      ilpFunctionBits (fun j => (ilpAllsubsSourceCode n m full j).toNat) u=
        ilpAllsubsReadTable n m full
          ⟨cnfNaryTruthIndex n u,current_cnf_nary_truth_index_bound n u⟩ :=
    funext (current_ilp_allsubs_source_code_function n m full hb u)
  simpa only [IlpPackedVectorRows,IlpAllsubsTableRows,he] using hr

theorem current_cnf_formmap_allsubs_cache_provider (group : List (List Int))
    (m : Nat) (full coeffs : List Int)
    (cached : Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : (cnfNaryTruthMask _ cached,(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hb : let n := (cnfFormmapGroupOrder group).length
      ∀ (i : Fin (2^n)) (j : Fin m),
        let v := (full[(n+m)*(n+m+1)/2+1+i.val*m+j.val]?).getD 0
        0≤v ∧ v≤1)
    (hc : let n := (cnfFormmapGroupOrder group).length
      coeffs.length=(n+m)*(n+m+1)/2+1 ∧
        IlpAllsubsTableRows coeffs (ilpAllsubsReadTable n m full) cached) :
    IlpFunctionProvider
      (ilpPackedExtract (cnfFormmapGroupOrder group).length m
        (ilpPackedOffsetNormalize (cnfFormmapGroupOrder group).length m coeffs))
      (fun j => (ilpAllsubsSourceCode (cnfFormmapGroupOrder group).length m full j).toNat)
      (fun u => cnfFormmapSortedFunction group u=true) := by
  exact current_cnf_formmap_postprocess_cache_provider group m _ coeffs cached hk
    ⟨hc.1,current_ilp_allsubs_source_rows _ m full coeffs cached hb hc.2⟩

end CryptoQUBO
