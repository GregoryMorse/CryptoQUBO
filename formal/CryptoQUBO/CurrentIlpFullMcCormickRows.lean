module
public import CryptoQUBO.CurrentIlpFullVectorRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpSourceSelector (length index : Nat) : List Int :=
  ilpCompressedIntervalMask index 1 (length-(index+1))

def ilpSourceMcRow (a b c mi si zi : Nat) (C : Int) (kind : Fin 4) : List Int :=
  (if kind.val=0 ∨ kind.val=2 then List.replicate a 0
    else if kind.val=1 then ilpSourceSelector a mi else (ilpSourceSelector a mi).map Neg.neg)++
  (if kind.val=0 ∨ kind.val=2 then
    ((ilpSourceSelector b si).map (fun v => C*v)).map Neg.neg
    else (ilpSourceSelector b si).map (fun v => C*v))++
  (if kind.val=0 ∨ kind.val=1 then (ilpSourceSelector c zi).map Neg.neg
    else ilpSourceSelector c zi)

def IlpSourceMcCertificate (q table products : List Int) (mi si zi : Nat) (C : Int) : Prop :=
  ∀ kind : Fin 4,ilpPackedDot (q++table++products)
    (ilpSourceMcRow q.length table.length products.length mi si zi C kind)≤
      if kind.val=0 ∨ kind.val=2 then 0 else C

theorem current_ilp_source_selector_length (a i : Nat) (hi : i<a) :
    (ilpSourceSelector a i).length=a := by
  simp only [ilpSourceSelector,ilpCompressedIntervalMask,List.length_ofFn]
  omega

theorem current_ilp_source_selector_dot (xs : List Int) (i : Fin xs.length) :
    ilpPackedDot xs (ilpSourceSelector xs.length i.val)=xs[i.val] :=
  current_ilp_source_singleton_mask_dot xs i

theorem current_ilp_dot_scale_row (xs ys : List Int) (C : Int) :
    ilpPackedDot xs (ys.map (fun v => C*v))=C*ilpPackedDot xs ys := by
  induction xs generalizing ys with
  | nil => simp [ilpPackedDot]
  | cons a xs ih =>
    cases ys with
    | nil => simp [ilpPackedDot]
    | cons b ys =>
      change a*(C*b)+ilpPackedDot xs (ys.map (fun v => C*v))=C*(a*b+ilpPackedDot xs ys)
      rw [ih]
      ring

theorem current_ilp_source_mc_row_dot (q table products : List Int)
    (mi : Fin q.length) (si : Fin table.length) (zi : Fin products.length)
    (C : Int) (kind : Fin 4) :
    ilpPackedDot (q++table++products)
      (ilpSourceMcRow q.length table.length products.length mi.val si.val zi.val C kind)=
      if kind.val=0 then -products[zi.val]-C*table[si.val]
      else if kind.val=1 then q[mi.val]+C*table[si.val]-products[zi.val]
      else if kind.val=2 then products[zi.val]-C*table[si.val]
      else -q[mi.val]+C*table[si.val]+products[zi.val] := by
  have hm := current_ilp_source_selector_length q.length mi.val mi.isLt
  have hs := current_ilp_source_selector_length table.length si.val si.isLt
  fin_cases kind <;>
    simp [ilpSourceMcRow,List.append_assoc] <;>
    rw [current_ilp_dot_append_equal _ _ _ _ (by simp [hm]),
      current_ilp_dot_append_equal _ _ _ _ (by simp [hs])] <;>
    simp only [←List.map_map,current_ilp_packed_zero_row,current_ilp_packed_neg,
      current_ilp_dot_scale_row,current_ilp_source_selector_dot] <;> ring

theorem current_ilp_source_mc_certificate (q table products : List Int)
    (mi : Fin q.length) (si : Fin table.length) (zi : Fin products.length) (C : Int) :
    IlpSourceMcCertificate q table products mi.val si.val zi.val C ↔
      (-products[zi.val]-C*table[si.val]≤0 ∧
       -products[zi.val]+C*table[si.val]+q[mi.val]≤C ∧
       products[zi.val]-C*table[si.val]≤0 ∧
       products[zi.val]+C*table[si.val]-q[mi.val]≤C) := by
  unfold IlpSourceMcCertificate
  simp only [current_ilp_source_mc_row_dot]
  constructor
  · intro h
    have h0 := h 0
    have h1 := h 1
    have h2 := h 2
    have h3 := h 3
    norm_num at h0 h1 h2 h3
    exact ⟨by linarith,by linarith,by linarith,by linarith⟩
  · rintro ⟨h0,h1,h2,h3⟩ k
    fin_cases k <;> norm_num <;> linarith

theorem current_ilp_source_mc_certificate_values (q table products : List Int)
    (mi si zi : Nat) (C M s z : Int)
    (hm : q[mi]?=some M) (hs : table[si]?=some s) (hz : products[zi]?=some z) :
    IlpSourceMcCertificate q table products mi si zi C ↔
      (-z-C*s≤0 ∧ -z+C*s+M≤C ∧ z-C*s≤0 ∧ z+C*s-M≤C) := by
  obtain ⟨hm,heM⟩ := List.getElem?_eq_some_iff.mp hm
  obtain ⟨hs,heS⟩ := List.getElem?_eq_some_iff.mp hs
  obtain ⟨hz,heZ⟩ := List.getElem?_eq_some_iff.mp hz
  simpa only [heM,heS,heZ] using
    current_ilp_source_mc_certificate q table products ⟨mi,hm⟩ ⟨si,hs⟩ ⟨zi,hz⟩ C

end CryptoQUBO
