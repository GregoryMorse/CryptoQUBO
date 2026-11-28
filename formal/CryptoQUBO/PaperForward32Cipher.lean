module
public import CryptoQUBO.OptimizedForward32OutputBridge
public import CryptoQUBO.PaperInverse34ProgramBound
public import CryptoQUBO.AesPhysicalEncoding
public import CryptoQUBO.PaperXagOutputWitness
public import CryptoQUBO.AesVariableAuxCipherQubo
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 8000000
namespace CryptoQUBO

/-- Forward32 with the physical gate, cache and output row layout. -/
def paperForward32ProgramQubo : Quadratic 141 :=
  xagDirectFactoredProgramQubo optimizedForward32LayoutGates optimizedForward32LayoutCache
    (List.ofFn optimizedForward32PhysicalSourceOutputAffineAt) 6973

private theorem paper_forward32_radius_budget :
    paperXagAtomRadiusBudget optimizedForward32LayoutGates = 2805 := by decide +kernel

private theorem paper_forward32_factored_atom_lower (z : Assignment 141) :
    -(6973 : Int) ≤ (termsCompile (xagFactoredAtomTerms optimizedForward32LayoutGates)).eval z := by
  rw [termsCompile_correct]
  have h := paper_xag_factored_atom_radius_lower optimizedForward32LayoutGates z
  rw [paper_forward32_radius_budget] at h
  omega

theorem paper_forward32_program_global_nonnegative (z : Assignment 141) :
    0 ≤ paperForward32ProgramQubo.eval z :=
  xag_explicit_bound_factored_nonnegative _ _ _ _ z
    (paper_forward32_factored_atom_lower z) optimized_forward32_layout_source_cache_coverage

theorem paper_forward32_program_zero_iff (z : Assignment 141) :
    paperForward32ProgramQubo.eval z = 0 ↔
    XagFactorCacheValid optimizedForward32LayoutCache z ∧
    (∀ g ∈ optimizedForward32LayoutGates,
      z g.output = (xagFactorParity g.left z && xagFactorParity g.right z)) ∧
    (∀ i, affineEval (optimizedForward32PhysicalSourceOutputAffineAt i) z = 0) := by
  have h := xag_explicit_bound_factored_zero_iff optimizedForward32LayoutGates
    optimizedForward32LayoutCache (List.ofFn optimizedForward32PhysicalSourceOutputAffineAt)
    6973 z (paper_forward32_factored_atom_lower z)
    optimized_forward32_layout_source_cache_coverage
  constructor
  · intro hz
    obtain ⟨hc, hg, ho⟩ := h.mp hz
    exact ⟨hc, hg, fun i => ho _ (List.mem_ofFn.mpr ⟨i, rfl⟩)⟩
  · rintro ⟨hc, hg, ho⟩
    apply h.mpr ⟨hc, hg, ?_⟩
    intro row hrow
    obtain ⟨i, rfl⟩ := List.mem_ofFn.mp hrow
    exact ho i

private theorem paper_forward32_graph_input_indices : ∀ i : Fin 9,
    optimizedForward32GraphPhysicalIndex (inputIndex 9 32 i) =
      if h : i.val < 8 then some ⟨i.val, by omega⟩ else none := by decide +kernel

private theorem paper_forward32_graph_initial_assignment (z : Assignment 141) :
    circuitInitialAssignment 9 32
      (xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex z) =
      joinAssignment (aesPhysicalInput (aux := 125) z) (fun _ : Fin 1 => true) := by
  funext i
  simp only [circuitInitialAssignment, xagDecodePhysicalAssignment,
    paper_forward32_graph_input_indices, joinAssignment]
  by_cases h : i.val < 8 <;> simp only [h, ↓reduceDIte, aesPhysicalInput]

theorem paper_forward32_program_zero_fips (z : Assignment 141)
    (hz : paperForward32ProgramQubo.eval z = 0) :
    aesPhysicalOutput (aux := 125) z =
      aesMsbAssignment (aesReferenceSbox (aesMsbByte (aesPhysicalInput (aux := 125) z))) := by
  have hc := (paper_forward32_program_zero_iff z).mp hz
  have hr := optimized_forward32_native_gates_graph_relation z hc.2.1
  have he := (xag_relation_iff_evaluation aesNist32SupportCircuit _).mp hr
  rw [paper_forward32_graph_initial_assignment] at he
  have hp := optimized_forward32_source_output_equations_graph z hc.2.2
  funext i
  have hf := aes_nist32_support_graph_correct (aesMsbByte (aesPhysicalInput (aux := 125) z)) i
  rw [aes_msb_assignment_byte, ← he] at hf
  exact (hp i).symm.trans hf

private theorem injectiveOfAddressList {k : Nat} (address : Fin k → Fin 141)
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
    (address : (i : Fin k) → Fin (width i) → Fin 141)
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

private def coreNode (i : Fin 40) : Fin 41 :=
  if i.val < 8 then ⟨i.val, by omega⟩ else ⟨i.val + 1, by omega⟩

private def coreLocation (i : Fin 40) : Fin 141 :=
  (optimizedForward32GraphPhysicalIndex (coreNode i)).getD 0

private theorem coreLocationMap : ∀ i : Fin 40,
    optimizedForward32GraphPhysicalIndex (coreNode i) = some (coreLocation i) := by decide +kernel

private theorem coreLocationUnique : Function.Injective coreLocation :=
  injectiveOfAddressList coreLocation (by decide +kernel)

private theorem coreLocationRange : ∀ i : Fin 40,
    (coreLocation i).val < 8 ∨ (16 ≤ (coreLocation i).val ∧ (coreLocation i).val < 48) := by
  decide +kernel

private theorem coreInputMap : ∀ i : Fin 8,
    optimizedForward32GraphPhysicalIndex ⟨i.val, by omega⟩ = some ⟨i.val, by omega⟩ := by
  decide +kernel

private theorem coreAssignment (a : AesByte) :
    ∃ z : Assignment 141,
      xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex z =
        xagEvaluation aesNist32SupportCircuit
          (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true)) ∧
      aesPhysicalInput (aux := 125) z = aesMsbAssignment a ∧
      aesPhysicalOutput (aux := 125) z = aesMsbAssignment (aesReferenceSbox a) := by
  let initial := joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true)
  let evaluated := xagEvaluation aesNist32SupportCircuit initial
  let base : Assignment 141 := fun j =>
    if h : 8 ≤ j.val ∧ j.val < 16 then aesMsbAssignment (aesReferenceSbox a) ⟨j.val - 8, by omega⟩
    else false
  obtain ⟨z, hz, hkeep⟩ := paper_assignment_injective_extension coreLocation
    (fun _ _ h => coreLocationUnique h) (fun i => evaluated (coreNode i)) base
  have hdecode : xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex z = evaluated := by
    funext i
    by_cases hi : i.val = 8
    · have he : i = ⟨8, by decide⟩ := Fin.ext hi
      subst i
      have h := congrFun (xag_evaluation_initial aesNist32SupportCircuit initial) ⟨8, by decide⟩
      exact h.symm
    · let j : Fin 40 := ⟨if i.val < 8 then i.val else i.val - 1, by split <;> omega⟩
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
    have hg := congrFun (xag_evaluation_initial aesNist32SupportCircuit initial) ⟨i.val, by omega⟩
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

private theorem nativeGateRelation (z : Assignment 141)
    (hr : XagCircuitRelation aesNist32SupportCircuit
      (xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex z)) :
    ∀ g ∈ optimizedForward32LayoutGates,
      z g.output = (xagFactorParity g.left z && xagFactorParity g.right z) := by
  intro g hg
  obtain ⟨i, hi⟩ := List.mem_iff_get.mp hg
  let j : Fin 32 := ⟨i.val, by exact i.isLt⟩
  have hj : optimizedForward32NativeGateAt j = g := hi
  have hm := optimized_forward32_graph_factor_coefficients j
  have hh := (xag_flattened_gates_relation _ _).mp hr
    (optimizedForward32GraphGateAt j) (List.get_mem _ _)
  have hl := xag_decoded_factor_parity optimizedForward32GraphPhysicalIndex
    (optimizedForward32GraphGateAt j).left (optimizedForward32NativeGateAt j).left hm.2.1.1 hm.2.1.2 z
  have hright := xag_decoded_factor_parity optimizedForward32GraphPhysicalIndex
    (optimizedForward32GraphGateAt j).right (optimizedForward32NativeGateAt j).right hm.2.2.1 hm.2.2.2 z
  unfold XagFlattenedGateHolds at hh
  have ho : xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex z
      (optimizedForward32GraphGateAt j).output = z (optimizedForward32NativeGateAt j).output := by
    simp only [xagDecodePhysicalAssignment, hm.1]
  rw [hl, hright, ho, hj] at hh
  exact hh

private theorem decodePreserved (z base : Assignment 141)
    (hkeep : ∀ j : Fin 141, j.val < 48 → z j = base j) :
    xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex z =
      xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex base := by
  have hlo : ∀ (i : Fin 41) (j : Fin 141), optimizedForward32GraphPhysicalIndex i = some j →
      j.val < 48 := by decide +kernel
  funext i
  unfold xagDecodePhysicalAssignment
  cases h : optimizedForward32GraphPhysicalIndex i with
  | none => rfl
  | some j => exact hkeep j (hlo i j h)

private abbrev outputRow := optimizedForward32PhysicalOutputRowAt

private theorem outputRowLayout : ∀ i : Fin 8,
    (outputRow i).pivot.val < 48 ∧
    ((outputRow i).constant = false → (outputRow i).pivot ∈ (outputRow i).support) ∧
    (∀ j : Fin (outputRow i).support.length, ((outputRow i).support.get j).val < 48) ∧
    (∀ j, 48 ≤ ((outputRow i).quotient j).val ∧ ((outputRow i).quotient j).val < 64) := by
  decide +kernel

private theorem outputParity (base : Assignment 141)
    (hports : ∀ i : Fin 8, base ⟨8 + i.val, by omega⟩ =
      xagSupportParity (aesNist32OutputSupports i)
        (xagDecodePhysicalAssignment optimizedForward32GraphPhysicalIndex base)) (i : Fin 8) :
    xagSupportParity (outputRow i).support base = (outputRow i).constant := by
  have hres : (fun j => xagAffineParity (optimizedForward32GraphOutputResidualAffine j) base) =
      (fun _ : Fin 8 => false) := by
    funext j
    rw [optimized_forward32_graph_output_residual_parity, ← hports j]
    cases base ⟨8 + j.val, by omega⟩ <;> rfl
  have hfalse (support : List (Fin 8)) : xagSupportParity support (fun _ => false) = false := by
    induction support with
    | nil => rfl
    | cons a s ih => simp only [xagSupportParity, ih]; rfl
  have hp : xagAffineParity (optimizedForward32PhysicalSourceOutputAffineAt i) base = false := by
    rw [optimized_forward32_source_output_graph_parity, hres, hfalse]
  unfold xagAffineParity xagIntegerParity at hp
  rw [optimized_forward32_physical_source_output_affine_eval] at hp
  change decide (xagPhysicalOutputResidual (outputRow i) base % 2 = 1) = false at hp
  have hs := xag_support_population_parity (outputRow i).support base
  cases hc : (outputRow i).constant <;> cases ht : xagSupportParity (outputRow i).support base <;>
    cases hb : base (outputRow i).pivot <;>
    simp [xagPhysicalOutputResidual, hc, ht, hb, natBit, bit] at hp hs ⊢
  all_goals omega

private theorem outputQuotient (row : XagPhysicalOutputRow 141) (base : Assignment 141)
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

private theorem outputResidualPreserved (row : XagPhysicalOutputRow 141) (z base : Assignment 141)
    (hkeep : ∀ j ∈ row.support, z j = base j) (hpivot : z row.pivot = base row.pivot)
    (hquotient : xagPhysicalOutputQuotient row z = xagPhysicalOutputQuotient row base) :
    xagPhysicalOutputResidual row z = xagPhysicalOutputResidual row base := by
  simp only [xagPhysicalOutputResidual, paper_xag_support_population_congr _ _ _ hkeep,
    hpivot, hquotient]

private theorem outputRegisterWitness (base : Assignment 141)
    (hpar : ∀ i : Fin 8, xagSupportParity (outputRow i).support base = (outputRow i).constant) :
    ∃ z : Assignment 141, (∀ j : Fin 141, j.val < 48 → z j = base j) ∧
      (∀ i : Fin 8, affineEval (optimizedForward32PhysicalSourceOutputAffineAt i) z = 0) := by
  classical
  let width := fun i : Fin 8 => xagOutputWidth (outputRow i).support.length
  let address := fun (i : Fin 8) (j : Fin (width i)) => (outputRow i).quotient j
  have hinj := disjointRegisterLocations width address (by decide +kernel)
  have hw := fun i => outputQuotient (outputRow i) base (outputRowLayout i).2.1 (hpar i)
  obtain ⟨z, hz, hkeep⟩ := paper_assignment_injective_extension
    (α := (i : Fin 8) × Fin (width i)) (fun s => address s.1 s.2) hinj
    (fun s => Classical.choose (hw s.1) s.2) base
  have hlow (j : Fin 141) (hj : j.val < 48) : z j = base j := by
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
  rw [optimized_forward32_physical_source_output_affine_eval]
  simpa only [xagPhysicalOutputResidual, xagPhysicalOutputQuotient, hpop, hbits,
    hlow _ (outputRowLayout i).1] using Classical.choose_spec (hw i)

private def cacheFactor (i : Fin 35) : XagMaterializedFactor 141 :=
  optimizedForward32LayoutCache.get ⟨i.val, by exact i.isLt⟩

private theorem cacheRegisterWitness (base : Assignment 141) :
    ∃ z : Assignment 141, (∀ j : Fin 141, j.val < 64 → z j = base j) ∧
      XagFactorCacheValid optimizedForward32LayoutCache z := by
  let width := fun i : Fin 35 => registerWidth ((cacheFactor i).support.length / 2)
  let address := fun (i : Fin 35) (j : Fin (width i)) => (cacheFactor i).quotient j
  have hinj := disjointRegisterLocations width address (by decide +kernel)
  have hhigh : ∀ (i : Fin 35) j, 64 ≤ (address i j).val := by decide +kernel
  have hlo : ∀ (i : Fin 35) (j : Fin (cacheFactor i).support.length),
      ((cacheFactor i).support.get j).val < 48 := by decide +kernel
  have hfresh (i : Fin 35) (j : Fin 141) (hj : j ∈ (cacheFactor i).support)
      (a : Fin 35) (b : Fin (width a)) : address a b ≠ j := by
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
    let j : Fin 35 := ⟨i.val, by exact i.isLt⟩
    have hj : cacheFactor j = f := hi
    rw [← hj]
    exact hvalid j

theorem paper_forward32_direct_program_witness (a : AesByte) :
    ∃ z : Assignment 141, paperForward32ProgramQubo.eval z = 0 ∧
      aesPhysicalInput (aux := 125) z = aesMsbAssignment a ∧
      aesPhysicalOutput (aux := 125) z = aesMsbAssignment (aesReferenceSbox a) := by
  obtain ⟨core, hdecode, hinput, houtput⟩ := coreAssignment a
  have hpar := outputParity core (fun i => by
    rw [hdecode, aes_nist32_support_graph_correct]
    exact congrFun houtput i)
  obtain ⟨out, houtkeep, hrows⟩ := outputRegisterWitness core hpar
  obtain ⟨z, hcachekeep, hcache⟩ := cacheRegisterWitness out
  have hkeep (j : Fin 141) (hj : j.val < 48) : z j = core j :=
    (hcachekeep j (by omega)).trans (houtkeep j hj)
  refine ⟨z, (paper_forward32_program_zero_iff z).mpr ⟨hcache, ?_, ?_⟩, ?_, ?_⟩
  · apply nativeGateRelation
    rw [decodePreserved z core hkeep, hdecode]
    exact xag_evaluation_relation _ _
  · intro i
    have hrow := hrows i
    rw [optimized_forward32_physical_source_output_affine_eval] at hrow ⊢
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
    exact (hkeep ⟨i.val, by omega⟩ (by change i.val < 48; omega)).trans (congrFun hinput i)
  · funext i
    exact (hkeep ⟨8 + i.val, by omega⟩ (by change 8 + i.val < 48; omega)).trans (congrFun houtput i)

theorem paper_forward32_program_encodes_bytes :
    Encodes (fun (ab : AesByte × AesByte) (s : Assignment 125) =>
      paperForward32ProgramQubo.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2 = aesReferenceSbox ab.1) := by
  classical
  exact aes_physical_qubo_encodes_bytes (aux := 125) paperForward32ProgramQubo aesReferenceSbox
    paper_forward32_program_global_nonnegative paper_forward32_program_zero_fips
    (fun a => Classical.choose (paper_forward32_direct_program_witness a))
    (fun a => Classical.choose_spec (paper_forward32_direct_program_witness a))


/-- The paper's Forward32 byte encoder, built from its gate and cache layout. -/
def paperForward32ByteCertificate : AesVariableAuxByteCertificate 125 :=
  ⟨paperForward32ProgramQubo,
    ⟨paper_forward32_program_encodes_bytes, paper_forward32_program_global_nonnegative⟩⟩

/-- The key schedule and round constraints instantiated with the Forward32 byte encoder. -/
def paperForward32CipherConstraints (size : AesKeySize) :
    List (CompiledConstraint (aesCipherLogicalCount size)) :=
  aesVariableAuxCipherConstraints paperForward32ByteCertificate size

def paperForward32CipherFlatQubo (size : AesKeySize) :
    Quadratic (aesCipherExternalCount size +
      (aesCipherIntermediateCount size +
        constraintFamilyAuxiliaryCount
          (paperForward32CipherConstraints size))) :=
  aesVariableAuxCipherFlatQubo paperForward32ByteCertificate size

theorem paper_forward32_cipher_flat_qubo_encodes_encrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size +
          constraintFamilyAuxiliaryCount
            (paperForward32CipherConstraints size))) =>
        (paperForward32CipherFlatQubo size).eval (joinAssignment x s))
      (AesCipherExternalEncryptGraph size) :=
  aes_variable_aux_cipher_flat_qubo_encodes_encrypt paperForward32ByteCertificate size

theorem paper_forward32_cipher_flat_qubo_encodes_decrypt (size : AesKeySize) :
    Encodes
      (fun (x : Assignment (aesCipherExternalCount size))
        (s : Assignment (aesCipherIntermediateCount size +
          constraintFamilyAuxiliaryCount
            (paperForward32CipherConstraints size))) =>
        (paperForward32CipherFlatQubo size).eval (joinAssignment x s))
      (AesCipherExternalDecryptGraph size) :=
  aes_variable_aux_cipher_flat_qubo_encodes_decrypt paperForward32ByteCertificate size

theorem paper_forward32_cipher_flat_qubo_global_nonnegative (size : AesKeySize)
    (z : Assignment (aesCipherExternalCount size +
      (aesCipherIntermediateCount size +
        constraintFamilyAuxiliaryCount
          (paperForward32CipherConstraints size)))) :
    0 ≤ (paperForward32CipherFlatQubo size).eval z :=
  aes_variable_aux_cipher_flat_qubo_global_nonnegative paperForward32ByteCertificate size z

/-- Total physical wires after the byte, round and key-schedule constraints are placed. -/
theorem paper_forward32_cipher_flat_qubo_physical_counts (size : AesKeySize) :
    aesCipherExternalCount size +
      (aesCipherIntermediateCount size +
        constraintFamilyAuxiliaryCount (paperForward32CipherConstraints size)) =
      match size with | .aes128 => 35688 | .aes192 => 40608 | .aes256 => 49252 := by
  unfold paperForward32CipherConstraints aesVariableAuxCipherConstraints
  rw [aes_cipher_constraint_append_auxiliary_count, aes_cipher_key_constraints_auxiliary_count,
    aes_key_schedule_auxiliary_count_formula]
  cases size <;> decide +kernel

end CryptoQUBO
