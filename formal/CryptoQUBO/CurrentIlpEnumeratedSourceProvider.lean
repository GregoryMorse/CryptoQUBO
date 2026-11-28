module
public import CryptoQUBO.CurrentIlpProductEnumeration
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def IlpOneAuxFullRowCertificate {n : Nat} (input : List Int) (cross : Fin n → Int)
    (aux offset C : Int) (table : Fin (2^n) → Bool)
    (products : Fin (2^n) → Fin n → Int) (auxProducts : Fin (2^n) → Int)
    (f : Assignment n → Bool) (row : Fin (2^n)) (u : Assignment n) : Prop :=
  let q := ilpOneAuxVector input cross aux offset
  let b := List.ofFn fun r => bit (table r)
  let p := (ilpAllsubsProductRows n (fun r => cnfNaryTruthDecode n r.val) products).flatten++
    List.ofFn auxProducts
  let full := ilpOneAuxFullVector input cross aux offset table products auxProducts
  (∀ i : Fin n,u i=true → IlpSourceMcCertificate q b p (n*(n+1)/2+i.val) row.val
    (ilpAllsubsProductCursor n (fun r => cnfNaryTruthDecode n r.val) row.val+
      ilpActiveCursor u i.val) C) ∧
  IlpSourceMcCertificate q b p (n*(n+1)/2+n) row.val ((2^n)/2*n+row.val) C ∧
  (if f u then ilpPackedDot full (ilpOneAuxFullRow n row false)=0
   else -ilpPackedDot full (ilpOneAuxFullRow n row false)≤ -olderSynthesisViolation f u) ∧
  -ilpPackedDot full (ilpOneAuxFullRow n row true)≤ -olderSynthesisViolation f u

def IlpOneAuxEnumeratedCertificate {n : Nat} (input : List Int) (cross : Fin n → Int)
    (aux offset C : Int) (table : Fin (2^n) → Bool)
    (products : Fin (2^n) → Fin n → Int) (auxProducts : Fin (2^n) → Int)
    (f : Assignment n → Bool) : Prop :=
  ∀ p ∈ (ilpProductInputs n).zipIdx,∃ h : p.2<2^n,
    IlpOneAuxFullRowCertificate input cross aux offset C table products auxProducts f ⟨p.2,h⟩ p.1

theorem current_ilp_full_certificate_rows {n : Nat} (input : List Int)
    (cross : Fin n → Int) (aux offset C : Int) (table : Fin (2^n) → Bool)
    (products : Fin (2^n) → Fin n → Int) (auxProducts : Fin (2^n) → Int)
    (f : Assignment n → Bool) :
    IlpOneAuxFullCertificate input cross aux offset C table products auxProducts f ↔
      ∀ row : Fin (2^n),IlpOneAuxFullRowCertificate input cross aux offset C table products
        auxProducts f row (cnfNaryTruthDecode n row.val) := by
  constructor
  · rintro ⟨hc,ha,hd,hf⟩ row
    exact ⟨hc row,ha row,hd row,hf row⟩
  · intro h
    exact ⟨fun row => (h row).1,fun row => (h row).2.1,
      fun row => (h row).2.2.1,fun row => (h row).2.2.2⟩

theorem current_ilp_enumerated_source_certificate {n : Nat} (input : List Int)
    (cross : Fin n → Int) (aux offset C : Int) (table : Fin (2^n) → Bool)
    (products : Fin (2^n) → Fin n → Int) (auxProducts : Fin (2^n) → Int)
    (f : Assignment n → Bool) :
    IlpOneAuxEnumeratedCertificate input cross aux offset C table products auxProducts f ↔
      IlpOneAuxFullCertificate input cross aux offset C table products auxProducts f := by
  rw [current_ilp_full_certificate_rows]
  unfold IlpOneAuxEnumeratedCertificate
  rw [current_ilp_product_loop_all n (fun k u => ∃ h : k<2^n,
    IlpOneAuxFullRowCertificate input cross aux offset C table products auxProducts f ⟨k,h⟩ u)]
  constructor
  · intro h row
    obtain ⟨hb,hr⟩ := h row
    exact hr
  · intro h row
    exact ⟨row.isLt,h row⟩

theorem current_cnf_formmap_enumerated_source_provider (group : List (List Int))
    (input : List Int) (cross : Fin (cnfFormmapGroupOrder group).length → Int)
    (aux offset C : Int) (table : Fin (2^(cnfFormmapGroupOrder group).length) → Bool)
    (products : Fin (2^(cnfFormmapGroupOrder group).length) → Fin (cnfFormmapGroupOrder group).length → Int)
    (auxProducts : Fin (2^(cnfFormmapGroupOrder group).length) → Int)
    (cached : Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : (cnfNaryTruthMask _ cached,(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hi : let n := (cnfFormmapGroupOrder group).length; input.length=n*(n+1)/2)
    (hc : ∀ i,-C≤cross i ∧ cross i≤C) (ha : -C≤aux ∧ aux≤C)
    (hr : IlpOneAuxEnumeratedCertificate input cross aux offset C table products auxProducts cached) :
    let n := (cnfFormmapGroupOrder group).length
    let full := ilpOneAuxFullVector input cross aux offset table products auxProducts
    IlpFunctionProvider (ilpPackedExtract n 1
      (ilpPackedOffsetNormalize n 1 (ilpOneAuxVector input cross aux offset)))
      (fun j => (ilpAllsubsSourceCode n 1 full j).toNat)
      (fun u => cnfFormmapSortedFunction group u=true) := by
  exact current_cnf_formmap_full_source_provider group input cross aux offset C table products
    auxProducts cached hk hi hc ha
    ((current_ilp_enumerated_source_certificate input cross aux offset C table products auxProducts cached).mp hr)

end CryptoQUBO
