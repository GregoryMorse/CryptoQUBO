module
public import CryptoQUBO.CurrentIlpFullMcCormickRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def IlpOneAuxFullCertificate {n : Nat} (input : List Int) (cross : Fin n → Int)
    (aux offset C : Int) (table : Fin (2^n) → Bool)
    (products : Fin (2^n) → Fin n → Int) (auxProducts : Fin (2^n) → Int)
    (f : Assignment n → Bool) : Prop :=
  let q := ilpOneAuxVector input cross aux offset
  let b := List.ofFn fun r => bit (table r)
  let p := (ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten++
    List.ofFn auxProducts
  let full := ilpOneAuxFullVector input cross aux offset table products auxProducts
  (∀ (row : Fin (2^n)) (i : Fin n),cnfNaryTruthDecode n row.val i=true →
    IlpSourceMcCertificate q b p (n*(n+1)/2+i.val) row.val
      (ilpAllsubsProductCursor n (fun r => cnfNaryTruthDecode n r.val) row.val+
        ilpActiveCursor (cnfNaryTruthDecode n row.val) i.val) C) ∧
  (∀ row : Fin (2^n),IlpSourceMcCertificate q b p (n*(n+1)/2+n) row.val
    ((2^n)/2*n+row.val) C) ∧
  (∀ row : Fin (2^n),if f (cnfNaryTruthDecode n row.val) then
    ilpPackedDot full (ilpOneAuxFullRow n row false)=0
    else -ilpPackedDot full (ilpOneAuxFullRow n row false)≤
      -olderSynthesisViolation f (cnfNaryTruthDecode n row.val)) ∧
  (∀ row : Fin (2^n),-ilpPackedDot full (ilpOneAuxFullRow n row true)≤
    -olderSynthesisViolation f (cnfNaryTruthDecode n row.val))

theorem current_ilp_one_aux_full_source_rows {n : Nat} (input : List Int)
    (cross : Fin n → Int) (aux offset C : Int) (table : Fin (2^n) → Bool)
    (products : Fin (2^n) → Fin n → Int) (auxProducts : Fin (2^n) → Int)
    (f : Assignment n → Bool) (hi : input.length=n*(n+1)/2)
    (hr : IlpOneAuxFullCertificate input cross aux offset C table products auxProducts f) :
    IlpOneAuxSourceRows input cross aux offset C (fun row _ => table row) f := by
  obtain ⟨hc,ha,hd,hf⟩ := hr
  let q := ilpOneAuxVector input cross aux offset
  let b := List.ofFn fun r => bit (table r)
  let p := (ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten++
    List.ofFn auxProducts
  have hq (i : Fin n) : q[n*(n+1)/2+i.val]?=some (cross i) := by
    have h := current_ilp_append_lookup input (List.ofFn cross) [aux,offset]
      i.val (cross i) (by simp)
    simpa only [q,ilpOneAuxVector,hi] using h
  have hqa : q[n*(n+1)/2+n]?=some aux := by
    have h := current_ilp_append_lookup (input++List.ofFn cross) [aux,offset] [] 0 aux (by simp)
    simpa only [q,ilpOneAuxVector,List.length_append,List.length_ofFn,hi,
      Nat.add_zero,List.append_nil] using h
  have hb (row : Fin (2^n)) : b[row.val]?=some (bit (table row)) := by simp [b]
  have hp (row : Fin (2^n)) (i : Fin n) (hi : cnfNaryTruthDecode n row.val i=true) :
      p[ilpAllsubsProductCursor n (fun r => cnfNaryTruthDecode n r.val) row.val+
        ilpActiveCursor (cnfNaryTruthDecode n row.val) i.val]?=some (products row i) := by
    have h := current_ilp_append_lookup []
      (ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten
      (List.ofFn auxProducts) _ _
      (current_ilp_allsubs_product_position n (fun r => cnfNaryTruthDecode n r.val) products row i hi)
    simpa only [p,List.length_nil,Nat.zero_add,List.nil_append] using h
  have hpa (row : Fin (2^n)) : p[(2^n)/2*n+row.val]?=some (auxProducts row) := by
    have h := current_ilp_append_lookup
      (ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten
      (List.ofFn auxProducts) [] row.val (auxProducts row) (by simp)
    simpa only [p,current_ilp_decoded_product_capacity,List.append_nil] using h
  intro u
  let row := ilpTruthEncode n u
  have hu : cnfNaryTruthDecode n row.val=u := current_cnf_nary_truth_decode_index n u
  refine ⟨products row,auxProducts row,?_,?_,?_,?_⟩
  · intro i hui
    have hc' := hc row i (by simpa only [hu] using hui)
    have h := (current_ilp_source_mc_certificate_values q b p _ _ _ C
      (cross i) (bit (table row)) (products row i) (hq i) (hb row)
      (hp row i (by simpa only [hu] using hui))).mp hc'
    exact h
  · exact (current_ilp_source_mc_certificate_values q b p _ _ _ C
      aux (bit (table row)) (auxProducts row) hqa (hb row) (hpa row)).mp (ha row)
  · have he := (current_ilp_one_aux_full_row_energy input cross aux offset table products auxProducts hi row).1
    simpa only [hu,he] using hd row
  · have he := (current_ilp_one_aux_full_row_energy input cross aux offset table products auxProducts hi row).2
    simpa only [hu,he] using hf row

theorem current_ilp_one_aux_full_table_getter {n : Nat} (input : List Int)
    (cross : Fin n → Int) (aux offset : Int) (table : Fin (2^n) → Bool)
    (products : Fin (2^n) → Fin n → Int) (auxProducts : Fin (2^n) → Int)
    (hi : input.length=n*(n+1)/2) (row : Fin (2^n)) :
    (ilpOneAuxFullVector input cross aux offset table products auxProducts)[
      (n+1)*(n+2)/2+1+row.val]?=some (bit (table row)) := by
  have h := current_ilp_append_lookup (ilpOneAuxVector input cross aux offset)
    (List.ofFn fun r => bit (table r))
    ((ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten++List.ofFn auxProducts)
    row.val (bit (table row)) (by simp)
  simpa only [ilpOneAuxFullVector,current_ilp_one_aux_vector_length input cross aux offset hi,
    List.append_assoc] using h

theorem current_cnf_formmap_full_source_provider (group : List (List Int))
    (input : List Int) (cross : Fin (cnfFormmapGroupOrder group).length → Int)
    (aux offset C : Int) (table : Fin (2^(cnfFormmapGroupOrder group).length) → Bool)
    (products : Fin (2^(cnfFormmapGroupOrder group).length) → Fin (cnfFormmapGroupOrder group).length → Int)
    (auxProducts : Fin (2^(cnfFormmapGroupOrder group).length) → Int)
    (cached : Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : (cnfNaryTruthMask _ cached,(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hi : let n := (cnfFormmapGroupOrder group).length; input.length=n*(n+1)/2)
    (hc : ∀ i,-C≤cross i ∧ cross i≤C) (ha : -C≤aux ∧ aux≤C)
    (hr : IlpOneAuxFullCertificate input cross aux offset C table products auxProducts cached) :
    let n := (cnfFormmapGroupOrder group).length
    let full := ilpOneAuxFullVector input cross aux offset table products auxProducts
    IlpFunctionProvider (ilpPackedExtract n 1
      (ilpPackedOffsetNormalize n 1 (ilpOneAuxVector input cross aux offset)))
      (fun j => (ilpAllsubsSourceCode n 1 full j).toNat)
      (fun u => cnfFormmapSortedFunction group u=true) := by
  dsimp only
  let n := (cnfFormmapGroupOrder group).length
  let full := ilpOneAuxFullVector input cross aux offset table products auxProducts
  have hg (row : Fin (2^n)) := current_ilp_one_aux_full_table_getter input cross aux offset
    table products auxProducts hi row
  have ht : ilpAllsubsReadTable n 1 full=(fun row _ => table row) := by
    funext row j
    have hj : j=0 := Fin.eq_zero j
    subst j
    simp only [ilpAllsubsReadTable,Nat.mul_one,Fin.val_zero,Nat.add_zero]
    rw [show n+1+1=n+2 by omega,hg]
    cases table row <;> decide
  apply current_cnf_formmap_one_aux_source_provider group input full cross aux offset C cached hk hi hc ha
  · dsimp only
    intro row j
    have hj : j=0 := Fin.eq_zero j
    subst j
    change 0≤(full[(n+1)*(n+2)/2+1+row.val]?).getD 0 ∧
      (full[(n+1)*(n+2)/2+1+row.val]?).getD 0≤1
    rw [hg]
    cases table row <;> decide
  · rw [ht]
    exact current_ilp_one_aux_full_source_rows input cross aux offset C table products auxProducts cached hi hr

end CryptoQUBO
