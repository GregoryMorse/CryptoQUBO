module
public import CryptoQUBO.PaperInverse34CoreWitness
public import CryptoQUBO.PaperXagOutputWitness
public import CryptoQUBO.PaperInverse34CacheWitness
public import CryptoQUBO.PaperInverse34ProgramBound
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 8000000
namespace CryptoQUBO

theorem paper_inverse34_output_layout : ∀ i : Fin 8,
    (optimizedInverse34PhysicalOutputRowAt i).constant=false ∧
    (optimizedInverse34PhysicalOutputRowAt i).pivot ∈ (optimizedInverse34PhysicalOutputRowAt i).support ∧
    (optimizedInverse34PhysicalOutputRowAt i).pivot.val<50 ∧
    (∀ j : Fin (optimizedInverse34PhysicalOutputRowAt i).support.length,
      ((optimizedInverse34PhysicalOutputRowAt i).support.get j).val<50) ∧
    (∀ b : Fin (xagOutputWidth (optimizedInverse34PhysicalOutputRowAt i).support.length),
      50 ≤ ((optimizedInverse34PhysicalOutputRowAt i).quotient b).val ∧
        ((optimizedInverse34PhysicalOutputRowAt i).quotient b).val<66) := by decide +kernel

theorem paper_inverse34_output_register_unique : ∀ (i j : Fin 8)
    (a : Fin (xagOutputWidth (optimizedInverse34PhysicalOutputRowAt i).support.length))
    (b : Fin (xagOutputWidth (optimizedInverse34PhysicalOutputRowAt j).support.length)),
    (optimizedInverse34PhysicalOutputRowAt i).quotient a=
      (optimizedInverse34PhysicalOutputRowAt j).quotient b → i=j ∧ a.val=b.val := by decide +kernel

theorem paper_inverse34_gate_layout : ∀ i : Fin 34,
    (optimizedInverse34NativeGateAt i).output.val<50 ∧
    (∀ j : Fin (optimizedInverse34NativeGateAt i).left.support.length,
      ((optimizedInverse34NativeGateAt i).left.support.get j).val<50) ∧
    (∀ j : Fin (optimizedInverse34NativeGateAt i).right.support.length,
      ((optimizedInverse34NativeGateAt i).right.support.get j).val<50) := by decide +kernel

theorem paper_inverse34_gate_equations_preserved (z t : Assignment 141)
    (hkeep : ∀ j : Fin 141, j.val<50 → z j=t j)
    (hg : ∀ g ∈ optimizedInverse34LayoutGates,
      t g.output=(xagFactorParity g.left t && xagFactorParity g.right t)) :
    ∀ g ∈ optimizedInverse34LayoutGates,
      z g.output=(xagFactorParity g.left z && xagFactorParity g.right z) := by
  intro g hmem
  obtain ⟨i,hi⟩ := List.mem_iff_get.mp hmem
  let j : Fin 34 := ⟨i.val,by have h:=i.isLt; change i.val<34 at h; exact h⟩
  have hj : optimizedInverse34NativeGateAt j=g := hi
  have hgeo := paper_inverse34_gate_layout j
  rw [hj] at hgeo
  have hl : xagFactorParity g.left z=xagFactorParity g.left t := by
    unfold xagFactorParity
    rw [paper_xag_support_parity_congr g.left.support z t (by
      intro a ha
      obtain ⟨b,hb⟩ := List.mem_iff_get.mp ha
      apply hkeep a
      have h:=hgeo.2.1 b
      rw [hb] at h
      exact h)]
  have hr : xagFactorParity g.right z=xagFactorParity g.right t := by
    unfold xagFactorParity
    rw [paper_xag_support_parity_congr g.right.support z t (by
      intro a ha
      obtain ⟨b,hb⟩ := List.mem_iff_get.mp ha
      apply hkeep a
      have h:=hgeo.2.2 b
      rw [hb] at h
      exact h)]
  rw [hl,hr,hkeep _ hgeo.1]
  exact hg g hmem

theorem paper_inverse34_output_equations_preserved (z t : Assignment 141)
    (hkeep : ∀ j : Fin 141, j.val<66 → z j=t j)
    (ho : ∀ i : Fin 8, affineEval (optimizedInverse34PhysicalSourceOutputAffineAt i) t=0) :
    ∀ i : Fin 8, affineEval (optimizedInverse34PhysicalSourceOutputAffineAt i) z=0 := by
  intro i
  rw [optimized_inverse34_physical_source_output_affine_eval]
  have ht := ho i
  rw [optimized_inverse34_physical_source_output_affine_eval] at ht
  have hgeo := paper_inverse34_output_layout i
  have hp : xagSupportPopulation (optimizedInverse34PhysicalOutputRowAt i).support z=
      xagSupportPopulation (optimizedInverse34PhysicalOutputRowAt i).support t := by
    apply paper_xag_support_population_congr
    intro a ha
    obtain ⟨b,hb⟩ := List.mem_iff_get.mp ha
    apply hkeep a
    have h:=hgeo.2.2.2.1 b
    rw [hb] at h
    omega
  have hq : xagPhysicalOutputQuotient (optimizedInverse34PhysicalOutputRowAt i) z=
      xagPhysicalOutputQuotient (optimizedInverse34PhysicalOutputRowAt i) t := by
    unfold xagPhysicalOutputQuotient
    congr 1
    funext b
    exact hkeep _ (hgeo.2.2.2.2 b).2
  simpa only [xagPhysicalOutputResidual,hgeo.1,↓reduceIte,hp,hq,
    hkeep _ (by omega : (optimizedInverse34PhysicalOutputRowAt i).pivot.val<66)] using ht

/-- Graph output ports enforce the parity of the eight physical output rows. -/
theorem paper_inverse34_core_output_even (z : Assignment 141)
    (ho : ∀ i : Fin 8,
      z ⟨8+i.val,by omega⟩=xagSupportParity (aesNist34InverseOutputSupports i)
        (xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z)) :
    ∀ i : Fin 8, xagSupportParity (optimizedInverse34PhysicalOutputRowAt i).support z=false := by
  have hres : ∀ i : Fin 8, xagAffineParity (optimizedInverse34GraphOutputResidualAffine i) z=false := by
    intro i
    rw [optimized_inverse34_graph_output_residual_parity,ho i]
    cases xagSupportParity (aesNist34InverseOutputSupports i)
      (xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z) <;> rfl
  have hfalse : ∀ s : List (Fin 8), xagSupportParity s (fun _ => false)=false := by
    intro s
    induction s with
    | nil => rfl
    | cons j s ih => simpa only [xagSupportParity,ih] using (show Bool.xor false false=false from rfl)
  have hfun : (fun i => xagAffineParity (optimizedInverse34GraphOutputResidualAffine i) z)=
      (fun _ : Fin 8 => false) := funext hres
  intro i
  have hp : xagAffineParity (optimizedInverse34PhysicalSourceOutputAffineAt i) z=false := by
    rw [optimized_inverse34_source_output_graph_parity,hfun]
    exact hfalse _
  have hc := (paper_inverse34_output_layout i).1
  unfold xagAffineParity xagIntegerParity at hp
  rw [optimized_inverse34_physical_source_output_affine_eval] at hp
  simp only [xagPhysicalOutputResidual,hc,Bool.false_eq_true,↓reduceIte,decide_eq_false_iff_not] at hp
  have hpop := xag_support_population_parity (optimizedInverse34PhysicalOutputRowAt i).support z
  cases hh : xagSupportParity (optimizedInverse34PhysicalOutputRowAt i).support z with
  | false => rfl
  | true =>
    have hb : bit (z (optimizedInverse34PhysicalOutputRowAt i).pivot)=0 ∨
        bit (z (optimizedInverse34PhysicalOutputRowAt i).pivot)=1 := by
      cases z (optimizedInverse34PhysicalOutputRowAt i).pivot <;> simp [bit]
    have hpopn : xagSupportPopulation (optimizedInverse34PhysicalOutputRowAt i).support z%2=1 := by
      simpa only [hh,natBit,↓reduceIte] using hpop
    have hpopi : (xagSupportPopulation (optimizedInverse34PhysicalOutputRowAt i).support z : Int)%2=1 := by omega
    exfalso
    apply hp
    rcases hb with hb | hb <;> rw [hb] <;> omega

/-- Simultaneous output-register extension; the complete circuit core is retained. -/
theorem paper_inverse34_output_register_witness (base : Assignment 141)
    (heven : ∀ i : Fin 8,
      xagSupportParity (optimizedInverse34PhysicalOutputRowAt i).support base=false) :
    ∃ z : Assignment 141,
      (∀ j : Fin 141, j.val<50 → z j=base j) ∧
      (∀ i : Fin 8, affineEval (optimizedInverse34PhysicalSourceOutputAffineAt i) z=0) := by
  classical
  let row := optimizedInverse34PhysicalOutputRowAt
  have hw := fun i => paper_xag_even_physical_output_witness (row i) base
    (paper_inverse34_output_layout i).2.1 (heven i)
  let loc := fun s : (i : Fin 8) × Fin (xagOutputWidth (row i).support.length) =>
    (row s.1).quotient s.2
  let val := fun s : (i : Fin 8) × Fin (xagOutputWidth (row i).support.length) =>
    (Classical.choose (hw s.1)) s.2
  have hinj : ∀ s t, loc s=loc t → s=t := by
    rintro ⟨i,a⟩ ⟨j,b⟩ h
    obtain ⟨hij,hab⟩ := paper_inverse34_output_register_unique i j a b h
    subst j
    have hab' : a=b := Fin.ext hab
    subst b
    rfl
  obtain ⟨z,hz,hkeep⟩ := paper_assignment_injective_extension loc hinj val base
  have hlow : ∀ j : Fin 141, j.val<50 → z j=base j := by
    intro j hj
    apply hkeep j
    intro s hs
    have hh := (paper_inverse34_output_layout s.1).2.2.2.2 s.2
    change 50 ≤ ((row s.1).quotient s.2).val ∧ ((row s.1).quotient s.2).val<66 at hh
    have hv := congrArg Fin.val hs
    change ((row s.1).quotient s.2).val=j.val at hv
    omega
  refine ⟨z,hlow,?_⟩
  intro i
  have hgeo := paper_inverse34_output_layout i
  have hpop : xagSupportPopulation (row i).support z=xagSupportPopulation (row i).support base := by
    apply paper_xag_support_population_congr
    intro a ha
    obtain ⟨b,hb⟩ := List.mem_iff_get.mp ha
    apply hlow a
    have hh := hgeo.2.2.2.1 b
    rw [hb] at hh
    exact hh
  have hbits : (fun b => z ((row i).quotient b))=Classical.choose (hw i) := by
    funext b
    exact hz ⟨i,b⟩
  rw [optimized_inverse34_physical_source_output_affine_eval]
  change xagPhysicalOutputResidual (row i) z=0
  rw [xagPhysicalOutputResidual,hgeo.1]
  have hpivot : z (row i).pivot=base (row i).pivot := hlow _ hgeo.2.2.1
  simp only [Bool.false_eq_true,↓reduceIte,xagPhysicalOutputQuotient,hpop,hbits,hpivot]
  exact Classical.choose_spec (hw i)

/-- Construct a zero-energy 141-wire assignment for every input byte, retaining
    all 125 auxiliary wires and the selected penalty 6520. -/
theorem paper_inverse34_direct_program_witness (a : AesByte) :
    ∃ z : Assignment 141,
      (∀ i : Fin 8, z ⟨i.val,by omega⟩=aesMsbAssignment a i) ∧
      (∀ i : Fin 8, z ⟨8+i.val,by omega⟩=aesMsbAssignment (aesReferenceInverseSbox a) i) ∧
      (xagDirectFactoredProgramQubo optimizedInverse34LayoutGates
        optimizedInverse34LayoutCache (List.ofFn optimizedInverse34PhysicalSourceOutputAffineAt) 6520).eval z=0 := by
  obtain ⟨core,hdecode,hgate,hout⟩ := paper_inverse34_evaluation_core a
  have hin : ∀ i : Fin 8, core ⟨i.val,by omega⟩=aesMsbAssignment a i := by
    intro i
    have hi : optimizedInverse34GraphPhysicalIndex ⟨i.val,by omega⟩=some ⟨i.val,by omega⟩ := by
      have h : ∀ j : Fin 8, optimizedInverse34GraphPhysicalIndex ⟨j.val,by omega⟩=some ⟨j.val,by omega⟩ := by decide
      exact h i
    have he := congrFun hdecode ⟨i.val,by omega⟩
    unfold xagDecodePhysicalAssignment at he
    rw [hi] at he
    have hx := congrFun (xag_evaluation_initial aesNist34InverseSupportCircuit
      (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))) ⟨i.val,by omega⟩
    have hi8 : i.val<8 := i.isLt
    simp only [circuitInitialAssignment,joinAssignment,hi8,↓reduceDIte] at hx
    exact he.trans hx
  have hpar := paper_inverse34_core_output_even core (by
    intro i
    rw [hdecode,aes_nist34_inverse_support_graph_correct]
    exact hout i)
  obtain ⟨out,houtkeep,hrows⟩ := paper_inverse34_output_register_witness core hpar
  obtain ⟨z,hcachekeep,hcache⟩ := paper_inverse34_cache_witness out
  have hkeep : ∀ j : Fin 141, j.val<50 → z j=core j := by
    intro j hj
    exact (hcachekeep j (by omega)).trans (houtkeep j hj)
  refine ⟨z,?_,?_,?_⟩
  · intro i
    exact (hkeep _ (by change i.val<50; omega)).trans (hin i)
  · intro i
    exact (hkeep _ (by change 8+i.val<50; omega)).trans (hout i)
  · apply (paper_inverse34_direct_program_zero_iff _ z).mpr
    refine ⟨hcache,paper_inverse34_gate_equations_preserved z core hkeep hgate,?_⟩
    have hzrows := paper_inverse34_output_equations_preserved z out hcachekeep hrows
    intro r hr
    obtain ⟨i,hi⟩ := List.mem_ofFn.mp hr
    rw [← hi]
    exact hzrows i

end CryptoQUBO
