module
public import CryptoQUBO.PaperForward29ByteProjection
public import CryptoQUBO.PaperXagCacheWitness
public import CryptoQUBO.PaperXagOutputWitness
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 8000000
namespace CryptoQUBO

private theorem injectiveOfAddressList {k : Nat} (address : Fin k → Fin 217)
    (hn : (List.ofFn address).Nodup) : Function.Injective address := by
  have hbefore (i j : Fin k) (hlt : i.val < j.val) : address i ≠ address j := by
    have h := List.pairwise_iff_getElem.mp hn i.val j.val
      (by simpa only [List.length_ofFn] using i.isLt)
      (by simpa only [List.length_ofFn] using j.isLt) hlt
    simpa only [List.getElem_ofFn] using h
  intro i j heq
  rcases Nat.lt_trichotomy i.val j.val with hlt | he | hgt
  · exact (hbefore i j hlt heq).elim
  · exact Fin.ext he
  · exact (hbefore j i hgt heq.symm).elim

private theorem disjointRegisterLocations {k : Nat} (width : Fin k → Nat)
    (address : (i : Fin k) → Fin (width i) → Fin 217)
    (hn : ((List.finRange k).flatMap fun i => List.ofFn (address i)).Nodup) :
    ∀ s t : (i : Fin k) × Fin (width i), address s.1 s.2 = address t.1 t.2 → s = t := by
  have h := List.pairwise_flatMap.mp hn
  have hbefore (i j : Fin k) (hij : i.val < j.val) (a : Fin (width i)) (b : Fin (width j)) :
      address i a ≠ address j b := by
    have hi : i.val < (List.finRange k).length := by simpa only [List.length_finRange] using i.isLt
    have hj : j.val < (List.finRange k).length := by simpa only [List.length_finRange] using j.isLt
    have hi' : (List.finRange k)[i.val]'hi = i :=
      (List.getElem_finRange hi).trans (Fin.ext rfl)
    have hj' : (List.finRange k)[j.val]'hj = j :=
      (List.getElem_finRange hj).trans (Fin.ext rfl)
    have hd := List.pairwise_iff_getElem.mp h.2 i.val j.val hi hj hij
    rw [hi', hj'] at hd
    intro heq
    exact hd _ (List.mem_ofFn.mpr ⟨a, rfl⟩) _ (List.mem_ofFn.mpr ⟨b, rfl⟩) heq
  rintro ⟨i, a⟩ ⟨j, b⟩ heq
  have hij : i = j := by
    rcases Nat.lt_trichotomy i.val j.val with hlt | he | hgt
    · exact (hbefore i j hlt a b heq).elim
    · exact Fin.ext he
    · exact (hbefore j i hgt b a heq.symm).elim
  subst j
  have hab : a = b := injectiveOfAddressList (address i) (h.1 i (List.mem_finRange i)) heq
  subst b
  rfl

private def coreNode (i : Fin 37) : Fin 38 :=
  if i.val < 8 then ⟨i.val, by omega⟩ else ⟨i.val + 1, by omega⟩

private def coreLocation (i : Fin 37) : Fin 217 :=
  (optimizedForward29GraphPhysicalIndex (coreNode i)).getD 0

private theorem coreLocationMap : ∀ i : Fin 37,
    optimizedForward29GraphPhysicalIndex (coreNode i) = some (coreLocation i) := by decide +kernel

private theorem coreLocationUnique : Function.Injective coreLocation :=
  injectiveOfAddressList coreLocation (by decide +kernel)

private theorem coreLocationRange : ∀ i : Fin 37,
    (coreLocation i).val < 8 ∨ (16 ≤ (coreLocation i).val ∧ (coreLocation i).val < 45) := by
  decide +kernel

private theorem coreInputMap : ∀ i : Fin 8,
    optimizedForward29GraphPhysicalIndex ⟨i.val, by omega⟩ = some ⟨i.val, by omega⟩ := by
  decide +kernel

private theorem coreAssignment (a : AesByte) :
    ∃ z : Assignment 217,
      xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex z =
        xagEvaluation aes29SupportCircuit
          (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true)) ∧
      aesPhysicalInput (aux := 201) z = aesMsbAssignment a ∧
      aesPhysicalOutput (aux := 201) z = aesMsbAssignment (aesReferenceSbox a) := by
  let initial := joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true)
  let evaluated := xagEvaluation aes29SupportCircuit initial
  let base : Assignment 217 := fun j =>
    if h : 8 ≤ j.val ∧ j.val < 16 then aesMsbAssignment (aesReferenceSbox a) ⟨j.val - 8, by omega⟩
    else false
  obtain ⟨z, hz, hkeep⟩ := paper_assignment_injective_extension coreLocation
    (fun _ _ h => coreLocationUnique h) (fun i => evaluated (coreNode i)) base
  have hdecode : xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex z = evaluated := by
    funext i
    by_cases hi : i.val = 8
    · have he : i = ⟨8, by decide⟩ := Fin.ext hi
      subst i
      have h := congrFun (xag_evaluation_initial aes29SupportCircuit initial) ⟨8, by decide⟩
      exact h.symm
    · let j : Fin 37 := ⟨if i.val < 8 then i.val else i.val - 1, by split <;> omega⟩
      have hj : coreNode j = i := by
        apply Fin.ext
        by_cases h : i.val < 8
        · simp [coreNode, j, h]
        · have h' : ¬ i.val - 1 < 8 := by omega
          simp [coreNode, j, h, h']
          omega
      have hm := coreLocationMap j
      rw [hj] at hm
      unfold xagDecodePhysicalAssignment
      rw [hm]
      simpa only [hj] using hz j
  refine ⟨z, hdecode, ?_, ?_⟩
  · funext i
    have he := congrFun hdecode ⟨i.val, by omega⟩
    unfold xagDecodePhysicalAssignment at he
    rw [coreInputMap i] at he
    have hg := congrFun (xag_evaluation_initial aes29SupportCircuit initial) ⟨i.val, by omega⟩
    have hi : i.val < 8 := i.isLt
    simp only [initial, circuitInitialAssignment, joinAssignment, hi, ↓reduceDIte] at hg
    exact he.trans hg
  · funext i
    change z ⟨8 + i.val, by omega⟩ = _
    rw [hkeep _ (fun j he => by
      have hr := coreLocationRange j
      have hv := congrArg Fin.val he
      change (coreLocation j).val = 8 + i.val at hv
      omega)]
    change (if h : 8 ≤ 8 + i.val ∧ 8 + i.val < 16 then
      aesMsbAssignment (aesReferenceSbox a) ⟨8 + i.val - 8, by omega⟩ else false) = _
    rw [dite_eq_left (by omega)]
    have he : (⟨8 + i.val - 8, by omega⟩ : Fin 8) = i :=
      Fin.ext (by change 8 + i.val - 8 = i.val; omega)
    rw [he]

private theorem nativeGateRelation (z : Assignment 217)
    (hr : XagCircuitRelation aes29SupportCircuit
      (xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex z)) :
    ∀ g ∈ optimizedForward29LayoutGates,
      z g.output = (xagFactorParity g.left z && xagFactorParity g.right z) := by
  intro g hg
  obtain ⟨i, hi⟩ := List.mem_iff_get.mp hg
  let j : Fin 29 := ⟨i.val, by exact i.isLt⟩
  have hj : optimizedForward29NativeGateAt j = g := hi
  have hm := optimized_forward29_graph_factor_coefficients j
  have hh := (xag_flattened_gates_relation _ _).mp hr
    (optimizedForward29GraphGateAt j) (List.get_mem _ _)
  have hl := xag_decoded_factor_parity optimizedForward29GraphPhysicalIndex
    (optimizedForward29GraphGateAt j).left (optimizedForward29NativeGateAt j).left hm.2.1.1 hm.2.1.2 z
  have hright := xag_decoded_factor_parity optimizedForward29GraphPhysicalIndex
    (optimizedForward29GraphGateAt j).right (optimizedForward29NativeGateAt j).right hm.2.2.1 hm.2.2.2 z
  unfold XagFlattenedGateHolds at hh
  have ho : xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex z
      (optimizedForward29GraphGateAt j).output = z (optimizedForward29NativeGateAt j).output := by
    simp only [xagDecodePhysicalAssignment, hm.1]
  rw [hl, hright, ho, hj] at hh
  exact hh

private theorem decodePreserved (z base : Assignment 217)
    (hkeep : ∀ j : Fin 217, j.val < 45 → z j = base j) :
    xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex z =
      xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex base := by
  have hlo : ∀ (i : Fin 38) (j : Fin 217), optimizedForward29GraphPhysicalIndex i = some j →
      j.val < 45 := by decide +kernel
  funext i
  unfold xagDecodePhysicalAssignment
  cases h : optimizedForward29GraphPhysicalIndex i with
  | none => rfl
  | some j => exact hkeep j (hlo i j h)

private abbrev outputRow := optimizedForward29PhysicalOutputRowAt

private theorem outputRowLayout : ∀ i : Fin 8,
    (outputRow i).pivot.val < 45 ∧
    ((outputRow i).constant = false → (outputRow i).pivot ∈ (outputRow i).support) ∧
    (∀ j : Fin (outputRow i).support.length, ((outputRow i).support.get j).val < 45) ∧
    (∀ j, 45 ≤ ((outputRow i).quotient j).val ∧ ((outputRow i).quotient j).val < 69) := by
  decide +kernel

private theorem outputParity (base : Assignment 217)
    (hports : ∀ i : Fin 8, base ⟨8 + i.val, by omega⟩ =
      xagSupportParity (aes29OutputSupports i)
        (xagDecodePhysicalAssignment optimizedForward29GraphPhysicalIndex base)) (i : Fin 8) :
    xagSupportParity (outputRow i).support base = (outputRow i).constant := by
  have hres : (fun j => xagAffineParity (optimizedForward29GraphOutputResidualAffine j) base) =
      (fun _ : Fin 8 => false) := by
    funext j
    rw [optimized_forward29_graph_output_residual_parity, ← hports j]
    cases base ⟨8 + j.val, by omega⟩ <;> rfl
  have hfalse (support : List (Fin 8)) : xagSupportParity support (fun _ => false) = false := by
    induction support with
    | nil => rfl
    | cons a s ih => simp only [xagSupportParity, ih]; rfl
  have hp : xagAffineParity (optimizedForward29PhysicalSourceOutputAffineAt i) base = false := by
    rw [optimized_forward29_source_output_graph_parity, hres, hfalse]
  unfold xagAffineParity xagIntegerParity at hp
  rw [optimized_forward29_physical_source_output_affine_eval] at hp
  change decide (xagPhysicalOutputResidual (outputRow i) base % 2 = 1) = false at hp
  have hs := xag_support_population_parity (outputRow i).support base
  cases hc : (outputRow i).constant <;> cases ht : xagSupportParity (outputRow i).support base <;>
    cases hb : base (outputRow i).pivot <;>
    simp [xagPhysicalOutputResidual, hc, ht, hb, natBit, bit] at hp hs ⊢
  all_goals omega

private theorem outputQuotient (row : XagPhysicalOutputRow 217) (base : Assignment 217)
    (hpivot : row.constant = false → row.pivot ∈ row.support)
    (hpar : xagSupportParity row.support base = row.constant) :
    ∃ s : Assignment (xagOutputWidth row.support.length),
      (if row.constant then
        1 - (xagSupportPopulation row.support base : Int) + 2 * (binaryValue _ s : Int)
       else (xagSupportPopulation row.support base : Int) - 2 * bit (base row.pivot) -
        2 * (binaryValue _ s : Int)) = 0 := by
  cases hc : row.constant
  · simpa only [Bool.false_eq_true, ↓reduceIte] using
      paper_xag_even_physical_output_witness row base (hpivot hc) (hpar.trans hc)
  · have hp := xag_support_population_parity row.support base
    rw [hpar, hc, natBit, paper_xag_support_population_indexed] at hp
    simp only [↓reduceIte] at hp
    obtain ⟨s, hs⟩ := xag_odd_output_quotient_witness _ _ hp
    exact ⟨s, by simpa only [↓reduceIte, xagOddOutputResidual,
      ← paper_xag_support_population_indexed] using hs⟩

private theorem outputResidualPreserved (row : XagPhysicalOutputRow 217) (z base : Assignment 217)
    (hkeep : ∀ j ∈ row.support, z j = base j) (hpivot : z row.pivot = base row.pivot)
    (hquotient : xagPhysicalOutputQuotient row z = xagPhysicalOutputQuotient row base) :
    xagPhysicalOutputResidual row z = xagPhysicalOutputResidual row base := by
  simp only [xagPhysicalOutputResidual, paper_xag_support_population_congr _ _ _ hkeep,
    hpivot, hquotient]

private theorem outputRegisterWitness (base : Assignment 217)
    (hpar : ∀ i : Fin 8, xagSupportParity (outputRow i).support base = (outputRow i).constant) :
    ∃ z : Assignment 217, (∀ j : Fin 217, j.val < 45 → z j = base j) ∧
      (∀ i : Fin 8, affineEval (optimizedForward29PhysicalSourceOutputAffineAt i) z = 0) := by
  classical
  let width := fun i : Fin 8 => xagOutputWidth (outputRow i).support.length
  let address := fun (i : Fin 8) (j : Fin (width i)) => (outputRow i).quotient j
  have hinj := disjointRegisterLocations width address (by decide +kernel)
  have hw := fun i => outputQuotient (outputRow i) base (outputRowLayout i).2.1 (hpar i)
  obtain ⟨z, hz, hkeep⟩ := paper_assignment_injective_extension
    (α := (i : Fin 8) × Fin (width i)) (fun s => address s.1 s.2) hinj
    (fun s => Classical.choose (hw s.1) s.2) base
  have hlow (j : Fin 217) (hj : j.val < 45) : z j = base j := by
    apply hkeep j
    intro s hs
    have hh := ((outputRowLayout s.1).2.2.2 s.2).1
    change (outputRow s.1).quotient s.2 = j at hs
    rw [hs] at hh
    omega
  refine ⟨z, hlow, ?_⟩
  intro i
  have hpop : xagSupportPopulation (outputRow i).support z =
      xagSupportPopulation (outputRow i).support base := by
    apply paper_xag_support_population_congr
    intro j hj
    obtain ⟨k, rfl⟩ := List.mem_iff_get.mp hj
    exact hlow _ ((outputRowLayout i).2.2.1 k)
  have hbits : (fun j => z ((outputRow i).quotient j)) = Classical.choose (hw i) := by
    funext j
    exact hz ⟨i, j⟩
  rw [optimized_forward29_physical_source_output_affine_eval]
  simpa only [xagPhysicalOutputResidual, xagPhysicalOutputQuotient, hpop, hbits,
    hlow _ (outputRowLayout i).1] using Classical.choose_spec (hw i)

private def cacheFactor (i : Fin 57) : XagMaterializedFactor 217 :=
  optimizedForward29LayoutCache.get ⟨i.val, by exact i.isLt⟩

private theorem cacheRegisterWitness (base : Assignment 217) :
    ∃ z : Assignment 217, (∀ j : Fin 217, j.val < 69 → z j = base j) ∧
      XagFactorCacheValid optimizedForward29LayoutCache z := by
  let width := fun i : Fin 57 => registerWidth ((cacheFactor i).support.length / 2)
  let address := fun (i : Fin 57) (j : Fin (width i)) => (cacheFactor i).quotient j
  have hinj := disjointRegisterLocations width address (by decide +kernel)
  have hhigh : ∀ (i : Fin 57) j, 69 ≤ (address i j).val := by decide +kernel
  have hlo : ∀ (i : Fin 57) (j : Fin (cacheFactor i).support.length),
      ((cacheFactor i).support.get j).val < 45 := by decide +kernel
  have hfresh (i : Fin 57) (j : Fin 217) (hj : j ∈ (cacheFactor i).support)
      (a : Fin 57) (b : Fin (width a)) : address a b ≠ j := by
    obtain ⟨k, rfl⟩ := List.mem_iff_get.mp hj
    intro heq
    have hh := hhigh a b
    rw [heq] at hh
    have hh' := hlo i k
    omega
  obtain ⟨z, hkeep, hvalid⟩ := paper_xag_cache_register_extension cacheFactor hinj hfresh base
  refine ⟨z, ?_, ?_⟩
  · intro j hj
    apply hkeep j
    intro a b heq
    have hh := hhigh a b
    change address a b = j at heq
    rw [heq] at hh
    omega
  · intro f hf
    obtain ⟨i, hi⟩ := List.mem_iff_get.mp hf
    let j : Fin 57 := ⟨i.val, by exact i.isLt⟩
    have hj : cacheFactor j = f := hi
    rw [← hj]
    exact hvalid j

theorem paper_forward29_direct_program_witness (a : AesByte) :
    ∃ z : Assignment 217, paperForward29ProgramQubo.eval z = 0 ∧
      aesPhysicalInput (aux := 201) z = aesMsbAssignment a ∧
      aesPhysicalOutput (aux := 201) z = aesMsbAssignment (aesReferenceSbox a) := by
  obtain ⟨core, hdecode, hinput, houtput⟩ := coreAssignment a
  have hpar := outputParity core (fun i => by
    rw [hdecode, aes29_support_graph_correct]
    exact congrFun houtput i)
  obtain ⟨out, houtkeep, hrows⟩ := outputRegisterWitness core hpar
  obtain ⟨z, hcachekeep, hcache⟩ := cacheRegisterWitness out
  have hkeep (j : Fin 217) (hj : j.val < 45) : z j = core j :=
    (hcachekeep j (by omega)).trans (houtkeep j hj)
  refine ⟨z, (paper_forward29_program_zero_iff z).mpr ⟨hcache, ?_, ?_⟩, ?_, ?_⟩
  · apply nativeGateRelation
    rw [decodePreserved z core hkeep, hdecode]
    exact xag_evaluation_relation _ _
  · intro i
    have hrow := hrows i
    rw [optimized_forward29_physical_source_output_affine_eval] at hrow ⊢
    rw [outputResidualPreserved (outputRow i) z out]
    · exact hrow
    · intro j hj
      obtain ⟨k, rfl⟩ := List.mem_iff_get.mp hj
      have hlo := (outputRowLayout i).2.2.1 k
      exact hcachekeep _ (by omega)
    · have hlo := (outputRowLayout i).1
      exact hcachekeep _ (by omega)
    · unfold xagPhysicalOutputQuotient
      congr 1
      funext j
      exact hcachekeep _ ((outputRowLayout i).2.2.2 j).2
  · funext i
    exact (hkeep ⟨i.val, by omega⟩ (by change i.val < 45; omega)).trans (congrFun hinput i)
  · funext i
    exact (hkeep ⟨8 + i.val, by omega⟩ (by change 8 + i.val < 45; omega)).trans (congrFun houtput i)

theorem paper_forward29_program_encodes_bytes :
    Encodes (fun (ab : AesByte × AesByte) (s : Assignment 201) =>
      paperForward29ProgramQubo.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2 = aesReferenceSbox ab.1) := by
  classical
  exact aes_physical_qubo_encodes_bytes (aux := 201) paperForward29ProgramQubo aesReferenceSbox
    paper_forward29_program_global_nonnegative paper_forward29_program_zero_fips
    (fun a => Classical.choose (paper_forward29_direct_program_witness a))
    (fun a => Classical.choose_spec (paper_forward29_direct_program_witness a))

end CryptoQUBO
