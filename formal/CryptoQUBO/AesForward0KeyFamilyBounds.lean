module
public import CryptoQUBO.AesForward0GeneratedWordBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile towerForward0Qubo flipInputQubo

/-- Actual source indices bound previous/base/output roles, all key sizes. -/
theorem aes_generated_key_word_shared_diagonal_budget {a : Nat} (byte : AesVariableAuxByteCertificate a)
    (hb : ∀ size k i, ((aesKeyGeneratedWordConstraint byte.qubo byte.encodes size k).qubo.linear i).natAbs≤14001)
    (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) (v : Fin (aesExpandedWordCount size*32)) :
    ((aesKeyScheduleWordConstraint byte.qubo byte.encodes size entry).qubo.linear
      (inputIndex _ (aesKeyScheduleWordConstraint byte.qubo byte.encodes size entry).auxiliaryCount v)).natAbs≤
      (if aesSourceKeyGroupIndex size entry=v.val/32+1 then 14001 else 0)+
      (if aesSourceKeyGroupIndex size entry=v.val/32+aesKeyWords size then 1 else 0)+
      (if aesSourceKeyGroupIndex size entry=v.val/32 then 1 else 0) := by
  let c := aesKeyGeneratedWordConstraint byte.qubo byte.encodes size
    (aesSourceKeyGroupIndex size entry)
  by_cases hv : ∃ i, aesKeyScheduleWordWires size entry i=v
  · obtain ⟨i,hi⟩ := hv
    have hl : (aesKeyScheduleWordConstraint byte.qubo byte.encodes size entry).qubo.linear
        (inputIndex _ (aesKeyScheduleWordConstraint byte.qubo byte.encodes size entry).auxiliaryCount v)=
        c.qubo.linear (inputIndex 96 c.auxiliaryCount i) := by
      change (pullbackPrimaryQubo _ 96 c.auxiliaryCount (aesKeyScheduleWordWires size entry) c.qubo).linear
        (inputIndex _ c.auxiliaryCount v)=_
      rw [←hi,pullback_primary_linear_at_injective _ _ _ _ (aes_key_schedule_word_wires_injective size entry)]
    rw [hl]
    have hr := aes_key_schedule_word_wire_exact_role size entry i v hi
    by_cases h32 : i.val<32
    · have hb' := hb size (aesSourceKeyGroupIndex size entry) (inputIndex 96 c.auxiliaryCount i)
      change (c.qubo.linear (inputIndex 96 c.auxiliaryCount i)).natAbs≤14001 at hb'
      simp only [h32,↓reduceIte] at hr
      simp only [hr,↓reduceIte]
      omega
    · have hb := aes_key_generated_base_output_diagonal byte.qubo byte.encodes size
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


/-- Three unique source-index roles give one previous budget plus two units. -/
theorem aes_generated_key_schedule_logical_diagonal_bound {a : Nat}
    (byte : AesVariableAuxByteCertificate a)
    (hb : ∀ size k i, ((aesKeyGeneratedWordConstraint byte.qubo byte.encodes size k).qubo.linear i).natAbs≤14001)
    (size : AesKeySize) (v : Fin (aesExpandedWordCount size*32)) :
    ((constraintFamilyQubo (aesKeyScheduleConstraints byte.qubo byte.encodes size)).linear
      (inputIndex _ _ v)).natAbs≤14003 := by
  rw [constraint_family_logical_linear_sum]
  simp only [aesKeyScheduleConstraints,List.map_map,Function.comp_def]
  have hn : ((aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)).Nodup := by
    rw [aes_source_key_grouped_program_indices]
    exact List.nodup_range'
  exact shared_three_role_diagonal_bound (aesSourceKeyGroupedProgram size)
    (aesSourceKeyGroupIndex size) hn _ (v.val/32+1) (v.val/32+aesKeyWords size) (v.val/32) 14001
    (fun entry _ => aes_generated_key_word_shared_diagonal_budget byte hb size entry v)

/-- Nonzero-pair ownership includes all generated branches and all key sizes. -/
theorem aes_generated_key_schedule_logical_pair_bound {a : Nat}
    (byte : AesVariableAuxByteCertificate a)
    (hb : ∀ size k i j, i.val<j.val →
      ((aesKeyGeneratedWordConstraint byte.qubo byte.encodes size k).qubo.pair i j).natAbs≤1330)
    (size : AesKeySize) (i j : Fin (aesExpandedWordCount size*32)) (hij : i.val<j.val) :
    ((constraintFamilyQubo (aesKeyScheduleConstraints byte.qubo byte.encodes size)).pair
      (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330 := by
  rw [constraint_family_logical_pair_sum _ _ _ hij]
  simp only [aesKeyScheduleConstraints,List.map_map,Function.comp_def]
  have hn : ((aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)).Nodup := by
    rw [aes_source_key_grouped_program_indices]
    exact List.nodup_range'
  apply nodup_nonzero_index_sum_bound _ (aesSourceKeyGroupIndex size) hn _ 1330
  · intro e _
    exact pullback_primary_logical_pair_bound (aesKeyScheduleWordWires size e)
      (aes_key_schedule_word_wires_injective size e)
      (aesKeyGeneratedWordConstraint byte.qubo byte.encodes size (aesSourceKeyGroupIndex size e)).qubo
      1330 (hb size (aesSourceKeyGroupIndex size e)) i j hij
  · intro e _ f _ he0 hf0
    exact aes_key_schedule_generated_nonzero_pair_unique byte.qubo byte.encodes size e f i j hij he0 hf0

/-- Fully discharged actual basis0 key-layout bound. -/
theorem tower_forward0_key_schedule_logical_diagonal_bound
    (size : AesKeySize) (v : Fin (aesExpandedWordCount size*32)) :
    ((constraintFamilyQubo (aesKeyScheduleConstraints towerForward0VariableByteCertificate.qubo
      towerForward0VariableByteCertificate.encodes size)).linear (inputIndex _ _ v)).natAbs≤14003 :=
  aes_generated_key_schedule_logical_diagonal_bound towerForward0VariableByteCertificate
    (fun size k => (tower_forward0_generated_word_coefficient_bounds size k).1) size v

theorem tower_forward0_key_schedule_logical_pair_bound
    (size : AesKeySize) (i j : Fin (aesExpandedWordCount size*32)) (hij : i.val<j.val) :
    ((constraintFamilyQubo (aesKeyScheduleConstraints towerForward0VariableByteCertificate.qubo
      towerForward0VariableByteCertificate.encodes size)).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330 :=
  aes_generated_key_schedule_logical_pair_bound towerForward0VariableByteCertificate
    (fun size k => (tower_forward0_generated_word_coefficient_bounds size k).2) size i j hij

/-- Private coordinates copy their single generated-word owner. -/
theorem aes_generated_key_schedule_private_diagonal_bound {a : Nat}
    (byte : AesVariableAuxByteCertificate a)
    (hb : ∀ size k i, ((aesKeyGeneratedWordConstraint byte.qubo byte.encodes size k).qubo.linear i).natAbs≤14001)
    (size : AesKeySize) :
    ∀ i : Fin (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints byte.qubo byte.encodes size)),
      ((constraintFamilyQubo (aesKeyScheduleConstraints byte.qubo byte.encodes size)).linear
        (auxIndex _ _ i)).natAbs≤14001 := by
  apply constraint_family_auxiliary_linear_bound_general _ 14001
  intro c hc i
  obtain ⟨entry,_,rfl⟩ := List.mem_map.mp hc
  exact pullback_compiled_constraint_auxiliary_bound_general (aesKeyScheduleWordWires size entry)
    (aesKeyGeneratedWordConstraint byte.qubo byte.encodes size (aesSourceKeyGroupIndex size entry)) 14001
    (fun j => hb size (aesSourceKeyGroupIndex size entry) (auxIndex 96 _ j)) i

/-- Injective source pullback preserves the bound on every member pair. -/
theorem aes_generated_key_schedule_member_pair_bound {a : Nat}
    (byte : AesVariableAuxByteCertificate a)
    (hb : ∀ size k i j, i.val<j.val →
      ((aesKeyGeneratedWordConstraint byte.qubo byte.encodes size k).qubo.pair i j).natAbs≤1330)
    (size : AesKeySize) (c : CompiledConstraint (aesExpandedWordCount size*32))
    (hc : c∈aesKeyScheduleConstraints byte.qubo byte.encodes size) :
    ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330 := by
  obtain ⟨e,_,rfl⟩ := List.mem_map.mp hc
  exact lifted_all_pair_bound (aesKeyScheduleWordWires size e)
    (aes_key_schedule_word_wires_injective size e)
    (aesKeyGeneratedWordConstraint byte.qubo byte.encodes size (aesSourceKeyGroupIndex size e)).qubo
    1330 (hb size (aesSourceKeyGroupIndex size e))

end CryptoQUBO
