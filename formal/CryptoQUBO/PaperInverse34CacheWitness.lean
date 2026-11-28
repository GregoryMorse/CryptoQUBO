module
public import CryptoQUBO.PaperXagCacheWitness
public import CryptoQUBO.OptimizedInverse34Layout
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 8000000
namespace CryptoQUBO

def paperInverse34CacheFactor (i : Fin 35) : XagMaterializedFactor 141 :=
  optimizedInverse34LayoutCache.get ⟨i.val,by change i.val<35; exact i.isLt⟩

/-- Only binary register addresses are compared, independently of input values. -/
theorem paper_inverse34_cache_register_addresses_unique :
    ∀ (i j : Fin 35)
      (a : Fin (registerWidth ((paperInverse34CacheFactor i).support.length/2)))
      (b : Fin (registerWidth ((paperInverse34CacheFactor j).support.length/2))),
    (paperInverse34CacheFactor i).quotient a=(paperInverse34CacheFactor j).quotient b →
      i=j ∧ a.val=b.val := by decide +kernel

theorem paper_inverse34_cache_register_addresses_high :
    ∀ (i : Fin 35) (b : Fin (registerWidth ((paperInverse34CacheFactor i).support.length/2))),
      66 ≤ ((paperInverse34CacheFactor i).quotient b).val := by decide +kernel

theorem paper_inverse34_cache_support_addresses_low :
    ∀ (i : Fin 35) (j : Fin (paperInverse34CacheFactor i).support.length),
      ((paperInverse34CacheFactor i).support.get j).val<50 := by decide +kernel

/-- Every base assignment extends to all cache parities, retaining the complete
    66-wire core (byte ports, AND outputs, and output parity registers). -/
theorem paper_inverse34_cache_witness (base : Assignment 141) :
    ∃ z : Assignment 141,
      (∀ j : Fin 141, j.val<66 → z j=base j) ∧
      XagFactorCacheValid optimizedInverse34LayoutCache z := by
  have hinj : ∀ s t : (i : Fin 35) ×
      Fin (registerWidth ((paperInverse34CacheFactor i).support.length/2)),
      (paperInverse34CacheFactor s.1).quotient s.2=
        (paperInverse34CacheFactor t.1).quotient t.2 → s=t := by
    rintro ⟨i,a⟩ ⟨j,b⟩ h
    obtain ⟨hij,hab⟩ := paper_inverse34_cache_register_addresses_unique i j a b h
    subst j
    have hab' : a=b := Fin.ext hab
    subst b
    rfl
  have hfresh : ∀ (i : Fin 35) j, j ∈ (paperInverse34CacheFactor i).support →
      ∀ (a : Fin 35) b, (paperInverse34CacheFactor a).quotient b≠j := by
    intro i j hj a b heq
    obtain ⟨t,ht⟩ := List.mem_iff_get.mp hj
    have hlo := paper_inverse34_cache_support_addresses_low i t
    have hhi := paper_inverse34_cache_register_addresses_high a b
    rw [ht] at hlo
    rw [heq] at hhi
    omega
  obtain ⟨z,hkeep,hvalid⟩ :=
    paper_xag_cache_register_extension paperInverse34CacheFactor hinj hfresh base
  refine ⟨z,?_,?_⟩
  · intro j hj
    apply hkeep j
    intro a b heq
    have hhi := paper_inverse34_cache_register_addresses_high a b
    rw [heq] at hhi
    omega
  · intro f hf
    obtain ⟨i,hi⟩ := List.mem_iff_get.mp hf
    let j : Fin 35 := ⟨i.val,by have h:=i.isLt; change i.val<35 at h; exact h⟩
    have hj : paperInverse34CacheFactor j=f := hi
    rw [← hj]
    exact hvalid j

end CryptoQUBO
