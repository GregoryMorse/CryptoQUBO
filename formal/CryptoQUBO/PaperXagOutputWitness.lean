module
public import CryptoQUBO.PaperXagCacheWitness
public import CryptoQUBO.XagPhysicalOutputRows
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem paper_xag_support_population_congr {n : Nat} (support : List (Fin n))
    (z t : Assignment n) (h : ∀ j ∈ support, z j=t j) :
    xagSupportPopulation support z=xagSupportPopulation support t := by
  unfold xagSupportPopulation
  congr 1
  apply List.map_congr_left
  intro j hj
  exact congrArg natBit (h j hj)

theorem paper_xag_support_parity_congr {n : Nat} (support : List (Fin n))
    (z t : Assignment n) (h : ∀ j ∈ support, z j=t j) :
    xagSupportParity support z=xagSupportParity support t := by
  induction support with
  | nil => rfl
  | cons i rest ih =>
    rw [xagSupportParity,xagSupportParity,h i (by simp)]
    rw [ih (fun j hj => h j (by simp [hj]))]

theorem paper_xag_support_population_indexed {n : Nat} (support : List (Fin n))
    (z : Assignment n) : xagSupportPopulation support z=
      population support.length (fun i => z (support.get i)) := by
  rw [population_sum]
  unfold xagSupportPopulation
  congr 1
  have hh : List.ofFn (fun i : Fin support.length => support.get i)=support := List.ofFn_getElem
  calc
    support.map (fun i => natBit (z i)) =
        (List.ofFn (fun i : Fin support.length => support.get i)).map (fun i => natBit (z i)) :=
      congrArg (List.map (fun i => natBit (z i))) hh.symm
    _ = _ := List.map_ofFn

/-- The existing even-output quotient witness transported to a physical row. -/
theorem paper_xag_even_physical_output_witness {n : Nat}
    (row : XagPhysicalOutputRow n) (z : Assignment n)
    (hp : row.pivot ∈ row.support) (heven : xagSupportParity row.support z=false) :
    ∃ s : Assignment (xagOutputWidth row.support.length),
      (xagSupportPopulation row.support z : Int)-2*bit (z row.pivot)-
        2*(binaryValue (xagOutputWidth row.support.length) s : Int)=0 := by
  obtain ⟨pivot,hpivot⟩ := List.mem_iff_get.mp hp
  have hpop := xag_support_population_parity row.support z
  rw [heven] at hpop
  have he : population row.support.length (fun i => z (row.support.get i))%2=0 := by
    rw [← paper_xag_support_population_indexed]
    exact hpop
  obtain ⟨s,hs⟩ := xag_even_output_quotient_witness row.support.length pivot
    (fun i => z (row.support.get i)) he
  refine ⟨s,?_⟩
  simpa only [xagEvenOutputResidual,← paper_xag_support_population_indexed,hpivot] using hs

end CryptoQUBO
