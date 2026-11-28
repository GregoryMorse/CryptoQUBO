module
public import CryptoQUBO.PaperXagCacheWitness
public import CryptoQUBO.OptimizedInverse34OutputBridge
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 8000000
namespace CryptoQUBO

def paperInverse34CoreNode (i : Fin 42) : Fin 43 :=
  if h : i.val<8 then ⟨i.val,by omega⟩ else ⟨i.val+1,by omega⟩

def paperInverse34CoreLocation (i : Fin 42) : Fin 141 :=
  (optimizedInverse34GraphPhysicalIndex (paperInverse34CoreNode i)).getD ⟨0,by decide⟩

theorem paper_inverse34_core_location_map : ∀ i : Fin 42,
    optimizedInverse34GraphPhysicalIndex (paperInverse34CoreNode i)=
      some (paperInverse34CoreLocation i) := by decide +kernel

theorem paper_inverse34_core_location_unique : ∀ i j : Fin 42,
    paperInverse34CoreLocation i=paperInverse34CoreLocation j → i=j := by decide +kernel

theorem paper_inverse34_core_location_range : ∀ i : Fin 42,
    (paperInverse34CoreLocation i).val<8 ∨
      (16 ≤ (paperInverse34CoreLocation i).val ∧
        (paperInverse34CoreLocation i).val<50) := by decide +kernel

/-- Embed an arbitrary graph assignment with its constant-true wire; the byte
    output ports are set from graph output parities, not a saved witness. -/
theorem paper_inverse34_core_assignment (trace : Assignment 43)
    (htrue : trace ⟨8,by decide⟩=true) :
    ∃ z : Assignment 141,
      xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z=trace ∧
      (∀ i : Fin 8, z ⟨8+i.val,by omega⟩=
        xagSupportParity (aesNist34InverseOutputSupports i) trace) := by
  let base : Assignment 141 := fun j =>
    if h : 8 ≤ j.val ∧ j.val<16 then
      xagSupportParity (aesNist34InverseOutputSupports ⟨j.val-8,by omega⟩) trace
    else false
  obtain ⟨z,hz,hkeep⟩ := paper_assignment_injective_extension
    paperInverse34CoreLocation paper_inverse34_core_location_unique
    (fun i => trace (paperInverse34CoreNode i)) base
  refine ⟨z,?_,?_⟩
  · funext i
    by_cases hi : i.val=8
    · have he : i=⟨8,by decide⟩ := Fin.ext hi
      subst i
      simpa only [xagDecodePhysicalAssignment,optimizedInverse34GraphPhysicalIndex] using htrue.symm
    · let j : Fin 42 := ⟨if i.val<8 then i.val else i.val-1,by split <;> omega⟩
      have hj : paperInverse34CoreNode j=i := by
        apply Fin.ext
        by_cases h : i.val<8
        · simp [paperInverse34CoreNode,j,h]
        · have h' : ¬ i.val-1<8 := by omega
          simp [paperInverse34CoreNode,j,h,h']
          omega
      have hm := paper_inverse34_core_location_map j
      rw [hj] at hm
      unfold xagDecodePhysicalAssignment
      rw [hm]
      simpa only [hj] using hz j
  · intro i
    have hloc : ∀ s, paperInverse34CoreLocation s≠⟨8+i.val,by omega⟩ := by
      intro s he
      have hr := paper_inverse34_core_location_range s
      have hv := congrArg Fin.val he
      change (paperInverse34CoreLocation s).val=8+i.val at hv
      omega
    rw [hkeep _ hloc]
    change (if h : 8 ≤ 8+i.val ∧ 8+i.val<16 then
      xagSupportParity (aesNist34InverseOutputSupports ⟨8+i.val-8,by omega⟩) trace
      else false)=_
    rw [dite_eq_left (by omega)]
    have he : (⟨8+i.val-8,by omega⟩ : Fin 8)=i := Fin.ext (by change 8+i.val-8=i.val; omega)
    rw [he]

/-- Reverse the accepted graph/layout correspondence on actual gates. -/
theorem paper_inverse34_graph_relation_native (z : Assignment 141)
    (hr : XagCircuitRelation aesNist34InverseSupportCircuit
      (xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z)) :
    ∀ g ∈ optimizedInverse34LayoutGates,
      z g.output=(xagFactorParity g.left z && xagFactorParity g.right z) := by
  intro g hg
  obtain ⟨i,hi⟩ := List.mem_iff_get.mp hg
  let j : Fin 34 := ⟨i.val,by have h:=i.isLt; change i.val<34 at h; exact h⟩
  have hj : optimizedInverse34NativeGateAt j=g := hi
  have hm := optimized_inverse34_graph_factor_coefficients j
  have hh := (xag_flattened_gates_relation _ _).mp hr
    (optimizedInverse34GraphGateAt j) (List.get_mem _ _)
  have hl := xag_decoded_factor_parity optimizedInverse34GraphPhysicalIndex
    (optimizedInverse34GraphGateAt j).left (optimizedInverse34NativeGateAt j).left
    hm.2.1.1 hm.2.1.2 z
  have hrr := xag_decoded_factor_parity optimizedInverse34GraphPhysicalIndex
    (optimizedInverse34GraphGateAt j).right (optimizedInverse34NativeGateAt j).right
    hm.2.2.1 hm.2.2.2 z
  unfold XagFlattenedGateHolds at hh
  rw [hl,hrr] at hh
  have ho : xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z
      (optimizedInverse34GraphGateAt j).output=z (optimizedInverse34NativeGateAt j).output := by
    simp only [xagDecodePhysicalAssignment,hm.1]
  rw [ho,hj] at hh
  exact hh

/-- A graph evaluation always has a physical core with the actual AND equations
    and its eight graph output ports. -/
theorem paper_inverse34_evaluation_core (a : AesByte) :
    ∃ z : Assignment 141,
      xagDecodePhysicalAssignment optimizedInverse34GraphPhysicalIndex z=
        xagEvaluation aesNist34InverseSupportCircuit
          (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true)) ∧
      (∀ g ∈ optimizedInverse34LayoutGates,
        z g.output=(xagFactorParity g.left z && xagFactorParity g.right z)) ∧
      (∀ i : Fin 8, z ⟨8+i.val,by omega⟩=
        aesMsbAssignment (aesReferenceInverseSbox a) i) := by
  let trace := xagEvaluation aesNist34InverseSupportCircuit
    (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))
  have ht : trace ⟨8,by decide⟩=true := by
    have h := congrFun (xag_evaluation_initial aesNist34InverseSupportCircuit
      (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))) ⟨8,by decide⟩
    exact h
  obtain ⟨z,hz,ho⟩ := paper_inverse34_core_assignment trace ht
  refine ⟨z,hz,?_,?_⟩
  · apply paper_inverse34_graph_relation_native
    rw [hz]
    exact xag_evaluation_relation _ _
  · intro i
    exact (ho i).trans (aes_nist34_inverse_support_graph_correct a i)

end CryptoQUBO
