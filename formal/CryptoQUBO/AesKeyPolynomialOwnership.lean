module
public import CryptoQUBO.AesStructuralCipherPairBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile towerForward0Qubo flipInputQubo
  aesKeyWordFlatQubo aesRotSubConstantQubo aesKeyWordCoreQubo

/- Direct polynomial-data key ownership. No semantic certificate or Encodes
premise is used; the original source word indices and all branches are retained. -/

theorem aes_key_generated_base_output_diagonal_polynomial {a : Nat} (q : Quadratic (16+a))
    (size : AesKeySize) (k : Nat) (i : Fin 96) (hi : 32≤i.val) :
    (aesKeyGeneratedWordPolynomialData q size k).qubo.linear
      (inputIndex 96 (aesKeyGeneratedWordPolynomialData q size k).auxiliaryCount i)=1 := by
  let P : PolynomialConstraint 96 → Prop := fun c =>
    c.qubo.linear (inputIndex 96 c.auxiliaryCount i)=1
  change P (aesKeyGeneratedWordPolynomialData q size k)
  by_cases h0 : k%aesKeyWords size=0
  · have hc : aesKeyGeneratedWordPolynomialData q size k=
        ⟨32+(a*4+32),aesRotRconWordWriteQubo q (aesSourceRoundConstantAt (k/aesKeyWords size))⟩ := by
      unfold aesKeyGeneratedWordPolynomialData
      exact ite_eq_left h0
    apply (congrArg P hc).mpr
    change (aesKeyWordFlatQubo (aesRotSubConstantQubo q
      (aesSourceRoundConstantAt (k/aesKeyWords size)))).linear _=1
    exact aes_key_word_flat_base_output_diagonal _ i hi
  · by_cases hsub : 6<aesKeyWords size ∧ k%aesKeyWords size=4
    · have hc : aesKeyGeneratedWordPolynomialData q size k=⟨32+(a*4+32),aesSubWordWriteQubo q⟩ := by
        unfold aesKeyGeneratedWordPolynomialData PolynomialConstraint
        rw [ite_eq_right h0,ite_eq_left hsub]
      apply (congrArg P hc).mpr
      change (aesKeyWordFlatQubo (aesWordSboxQubo q)).linear _=1
      exact aes_key_word_flat_base_output_diagonal _ i hi
    · have hc : aesKeyGeneratedWordPolynomialData q size k=⟨32,aesWordXorQubo⟩ := by
        unfold aesKeyGeneratedWordPolynomialData PolynomialConstraint
        rw [ite_eq_right h0,ite_eq_right hsub]
      apply (congrArg P hc).mpr
      change aesWordXorQubo.linear (inputIndex 96 32 i)=1
      rw [aes_word_xor_linear_coefficient_layout]
      have h96 : (inputIndex 96 32 i).val<96 := i.isLt
      simp only [h96,↓reduceIte]

theorem aes_key_generated_nonprevious_same_block_pair_zero_polynomial {a : Nat} (q : Quadratic (16+a))
    (size : AesKeySize) (k : Nat) (u v : Fin 96)
    (hu : 32≤u.val) (hblock : u.val/32=v.val/32) (huv : u.val<v.val) :
    (aesKeyGeneratedWordPolynomialData q size k).qubo.pair
      (inputIndex 96 (aesKeyGeneratedWordPolynomialData q size k).auxiliaryCount u)
      (inputIndex 96 (aesKeyGeneratedWordPolynomialData q size k).auxiliaryCount v)=0 := by
  let P : PolynomialConstraint 96 → Prop := fun c =>
    c.qubo.pair (inputIndex 96 c.auxiliaryCount u) (inputIndex 96 c.auxiliaryCount v)=0
  change P (aesKeyGeneratedWordPolynomialData q size k)
  by_cases h0 : k%aesKeyWords size=0
  · have hc : aesKeyGeneratedWordPolynomialData q size k=
        ⟨32+(a*4+32),aesRotRconWordWriteQubo q (aesSourceRoundConstantAt (k/aesKeyWords size))⟩ := by
      unfold aesKeyGeneratedWordPolynomialData
      exact ite_eq_left h0
    apply (congrArg P hc).mpr
    exact aes_key_word_flat_nonprevious_same_block_pair_zero _ u v hu hblock huv
  · by_cases hsub : 6<aesKeyWords size ∧ k%aesKeyWords size=4
    · have hc : aesKeyGeneratedWordPolynomialData q size k=⟨32+(a*4+32),aesSubWordWriteQubo q⟩ := by
        unfold aesKeyGeneratedWordPolynomialData PolynomialConstraint
        rw [ite_eq_right h0,ite_eq_left hsub]
      apply (congrArg P hc).mpr
      exact aes_key_word_flat_nonprevious_same_block_pair_zero _ u v hu hblock huv
    · have hc : aesKeyGeneratedWordPolynomialData q size k=⟨32,aesWordXorQubo⟩ := by
        unfold aesKeyGeneratedWordPolynomialData PolynomialConstraint
        rw [ite_eq_right h0,ite_eq_right hsub]
      apply (congrArg P hc).mpr
      change aesWordXorQubo.pair (inputIndex 96 32 u) (inputIndex 96 32 v)=0
      rw [aes_word_xor_pair_coefficient_layout]
      have hmod : u.val%32≠v.val%32 := by omega
      simp only [inputIndex,hmod,and_false,↓reduceIte]

theorem aes_key_generated_same_word_nonzero_previous_polynomial {a : Nat} (q : Quadratic (16+a))
    (size : AesKeySize) (k : Nat) (u v : Fin 96) (hne : u≠v)
    (hblock : u.val/32=v.val/32)
    (hn : quadraticCrossCoefficient (aesKeyGeneratedWordPolynomialData q size k).qubo
      (inputIndex 96 _ u) (inputIndex 96 _ v)≠0) : u.val<32 := by
  by_contra hu
  have hu' : 32≤u.val := by omega
  have hv' : 32≤v.val := by omega
  have hne' : u.val≠v.val := fun h => hne (Fin.ext h)
  by_cases ho : u.val<v.val
  · have hz := aes_key_generated_nonprevious_same_block_pair_zero_polynomial q size k u v hu' hblock ho
    exact hn (by simpa only [quadraticCrossCoefficient,inputIndex,ho,↓reduceIte] using hz)
  · have hz := aes_key_generated_nonprevious_same_block_pair_zero_polynomial q size k v u hv' hblock.symm (by omega)
    exact hn (by simpa only [quadraticCrossCoefficient,inputIndex,ho,↓reduceIte] using hz)

theorem aes_key_schedule_generated_nonzero_pair_unique_polynomial {a : Nat} (q : Quadratic (16+a))
    (size : AesKeySize) (e f : AesSourceKeyGroupEntry size)
    (i j : Fin (aesExpandedWordCount size*32)) (hij : i.val<j.val)
    (he0 : (aesKeyScheduleWordPolynomialData q size e).qubo.pair (inputIndex _ _ i) (inputIndex _ _ j)≠0)
    (hf0 : (aesKeyScheduleWordPolynomialData q size f).qubo.pair (inputIndex _ _ i) (inputIndex _ _ j)≠0) :
    aesSourceKeyGroupIndex size e=aesSourceKeyGroupIndex size f := by
  obtain ⟨u,v,hu,hv,huv,hn⟩ := pullback_primary_nonzero_pair_endpoints
    (aesKeyScheduleWordWires size e) (aes_key_schedule_word_wires_injective size e)
    (aesKeyGeneratedWordPolynomialData q size (aesSourceKeyGroupIndex size e)).qubo i j hij he0
  obtain ⟨x,y,hx,hy,hxy,hm⟩ := pullback_primary_nonzero_pair_endpoints
    (aesKeyScheduleWordWires size f) (aes_key_schedule_word_wires_injective size f)
    (aesKeyGeneratedWordPolynomialData q size (aesSourceKeyGroupIndex size f)).qubo i j hij hf0
  by_cases hword : i.val/32=j.val/32
  · have huvblock : u.val/32=v.val/32 := by
      by_contra h
      have hsep := aes_key_schedule_word_wire_word_separation size e u v h
      rw [hu,hv] at hsep
      exact hsep hword
    have hxyblock : x.val/32=y.val/32 := by
      by_contra h
      have hsep := aes_key_schedule_word_wire_word_separation size f x y h
      rw [hx,hy] at hsep
      exact hsep hword
    have hup := aes_key_generated_same_word_nonzero_previous_polynomial q size _ u v huv huvblock hn
    have hxp := aes_key_generated_same_word_nonzero_previous_polynomial q size _ x y hxy hxyblock hm
    have heix := aes_key_schedule_word_wire_exact_role size e u i hu
    have hfix := aes_key_schedule_word_wire_exact_role size f x i hx
    simp only [hup,hxp,↓reduceIte] at heix hfix
    omega
  · exact aes_key_schedule_distinct_word_pair_unique size e f (i.val/32) (j.val/32) (by omega)
      (aes_key_schedule_incident_word_cases size e i ⟨u,hu⟩)
      (aes_key_schedule_incident_word_cases size e j ⟨v,hv⟩)
      (aes_key_schedule_incident_word_cases size f i ⟨x,hx⟩)
      (aes_key_schedule_incident_word_cases size f j ⟨y,hy⟩)

theorem aes_generated_key_word_shared_diagonal_budget_polynomial {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize)
    (hb : ∀ k i, ((aesKeyGeneratedWordPolynomialData q size k).qubo.linear i).natAbs≤14001)
    (entry : AesSourceKeyGroupEntry size) (v : Fin (aesExpandedWordCount size*32)) :
    ((aesKeyScheduleWordPolynomialData q size entry).qubo.linear
      (inputIndex _ (aesKeyScheduleWordPolynomialData q size entry).auxiliaryCount v)).natAbs≤
      (if aesSourceKeyGroupIndex size entry=v.val/32+1 then 14001 else 0)+
      (if aesSourceKeyGroupIndex size entry=v.val/32+aesKeyWords size then 1 else 0)+
      (if aesSourceKeyGroupIndex size entry=v.val/32 then 1 else 0) := by
  let c := aesKeyGeneratedWordPolynomialData q size
    (aesSourceKeyGroupIndex size entry)
  by_cases hv : ∃ i, aesKeyScheduleWordWires size entry i=v
  · obtain ⟨i,hi⟩ := hv
    have hl : (aesKeyScheduleWordPolynomialData q size entry).qubo.linear
        (inputIndex _ (aesKeyScheduleWordPolynomialData q size entry).auxiliaryCount v)=
        c.qubo.linear (inputIndex 96 c.auxiliaryCount i) := by
      change (pullbackPrimaryQubo _ 96 c.auxiliaryCount (aesKeyScheduleWordWires size entry) c.qubo).linear
        (inputIndex _ c.auxiliaryCount v)=_
      rw [←hi,pullback_primary_linear_at_injective _ _ _ _ (aes_key_schedule_word_wires_injective size entry)]
    rw [hl]
    have hr := aes_key_schedule_word_wire_exact_role size entry i v hi
    by_cases h32 : i.val<32
    · have hb' := hb (aesSourceKeyGroupIndex size entry) (inputIndex 96 c.auxiliaryCount i)
      change (c.qubo.linear (inputIndex 96 c.auxiliaryCount i)).natAbs≤14001 at hb'
      simp only [h32,↓reduceIte] at hr
      simp only [hr,↓reduceIte]
      omega
    · have hb := aes_key_generated_base_output_diagonal_polynomial q size
        (aesSourceKeyGroupIndex size entry) i (by omega)
      change c.qubo.linear (inputIndex 96 c.auxiliaryCount i)=1 at hb
      rw [hb]
      change 1≤_
      by_cases h64 : i.val<64
      · simp only [h32,h64,↓reduceIte] at hr
        simp only [hr,↓reduceIte]
        omega
      · simp only [h32,h64,↓reduceIte] at hr
        simp only [hr,↓reduceIte]
        omega
  · change ((pullbackPrimaryQubo _ 96 c.auxiliaryCount (aesKeyScheduleWordWires size entry) c.qubo).linear
      (inputIndex _ c.auxiliaryCount v)).natAbs≤_
    rw [pullback_primary_linear_outside_image _ _ _ _ _ _ hv]
    exact Nat.zero_le _

theorem aes_generated_key_schedule_logical_diagonal_bound_polynomial {a : Nat}
    (q : Quadratic (16+a)) (size : AesKeySize)
    (hb : ∀ k i, ((aesKeyGeneratedWordPolynomialData q size k).qubo.linear i).natAbs≤14001)
    (v : Fin (aesExpandedWordCount size*32)) :
    ((polynomialFamilyQubo (aesKeySchedulePolynomialData q size)).linear
      (inputIndex _ _ v)).natAbs≤14003 := by
  rw [polynomial_family_logical_linear_sum]
  simp only [aesKeySchedulePolynomialData,List.map_map,Function.comp_def]
  have hn : ((aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)).Nodup := by
    rw [aes_source_key_grouped_program_indices]
    exact List.nodup_range'
  exact shared_three_role_diagonal_bound (aesSourceKeyGroupedProgram size)
    (aesSourceKeyGroupIndex size) hn _ (v.val/32+1) (v.val/32+aesKeyWords size) (v.val/32) 14001
    (fun entry _ => aes_generated_key_word_shared_diagonal_budget_polynomial q size hb entry v)

theorem aes_generated_key_schedule_logical_pair_bound_polynomial {a : Nat}
    (q : Quadratic (16+a)) (size : AesKeySize)
    (hb : ∀ k i j, i.val<j.val →
      ((aesKeyGeneratedWordPolynomialData q size k).qubo.pair i j).natAbs≤1330)
    (i j : Fin (aesExpandedWordCount size*32)) (hij : i.val<j.val) :
    ((polynomialFamilyQubo (aesKeySchedulePolynomialData q size)).pair
      (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330 := by
  rw [polynomial_family_logical_pair_sum _ _ _ hij]
  simp only [aesKeySchedulePolynomialData,List.map_map,Function.comp_def]
  have hn : ((aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)).Nodup := by
    rw [aes_source_key_grouped_program_indices]
    exact List.nodup_range'
  apply nodup_nonzero_index_sum_bound _ (aesSourceKeyGroupIndex size) hn _ 1330
  · intro e _
    exact pullback_primary_logical_pair_bound (aesKeyScheduleWordWires size e)
      (aes_key_schedule_word_wires_injective size e)
      (aesKeyGeneratedWordPolynomialData q size (aesSourceKeyGroupIndex size e)).qubo
      1330 (hb (aesSourceKeyGroupIndex size e)) i j hij
  · intro e _ f _ he0 hf0
    exact aes_key_schedule_generated_nonzero_pair_unique_polynomial q size e f i j hij he0 hf0

theorem aes_generated_key_schedule_private_diagonal_bound_polynomial {a : Nat}
    (q : Quadratic (16+a)) (size : AesKeySize)
    (hb : ∀ k i, ((aesKeyGeneratedWordPolynomialData q size k).qubo.linear i).natAbs≤14001)
    :
    ∀ i : Fin (polynomialFamilyAuxiliaryCount (aesKeySchedulePolynomialData q size)),
      ((polynomialFamilyQubo (aesKeySchedulePolynomialData q size)).linear
        (auxIndex _ _ i)).natAbs≤14001 := by
  apply polynomial_family_auxiliary_linear_bound_general _ 14001
  intro c hc i
  obtain ⟨entry,_,rfl⟩ := List.mem_map.mp hc
  change Fin (aesKeyGeneratedWordPolynomialData q size (aesSourceKeyGroupIndex size entry)).auxiliaryCount at i
  change ((pullbackPrimaryQubo _ 96 _ (aesKeyScheduleWordWires size entry)
    (aesKeyGeneratedWordPolynomialData q size (aesSourceKeyGroupIndex size entry)).qubo).linear
      (auxIndex _ _ i)).natAbs≤14001
  rw [pullback_primary_auxiliary_linear]
  exact hb (aesSourceKeyGroupIndex size entry) (auxIndex 96 _ i)

theorem aes_generated_key_schedule_member_pair_bound_polynomial {a : Nat}
    (q : Quadratic (16+a)) (size : AesKeySize)
    (hb : ∀ k i j, i.val<j.val →
      ((aesKeyGeneratedWordPolynomialData q size k).qubo.pair i j).natAbs≤1330)
    (c : PolynomialConstraint (aesExpandedWordCount size*32))
    (hc : c∈aesKeySchedulePolynomialData q size) :
    ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330 := by
  obtain ⟨e,_,rfl⟩ := List.mem_map.mp hc
  exact lifted_all_pair_bound (aesKeyScheduleWordWires size e)
    (aes_key_schedule_word_wires_injective size e)
    (aesKeyGeneratedWordPolynomialData q size (aesSourceKeyGroupIndex size e)).qubo
    1330 (hb (aesSourceKeyGroupIndex size e))

end CryptoQUBO
