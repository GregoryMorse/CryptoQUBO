module
public import CryptoQUBO.AesAddRoundKeyCoefficientBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo aesLsbToMsbQubo
attribute [local irreducible] towerForward4Qubo towerForward4Terms towerForward4Blocks

/-- Exact input rows of the mathematical tower layout; no saved output is used. -/
theorem tower_forward4_input_signed_interval :
    ∀ j : Fin 8,
      -28≤(towerForward4Blocks.map (fun b => towerBlockLinearContribution b
        (inputIndex 16 94 (inputIndex 8 8 j)))).sum ∧
      (towerForward4Blocks.map (fun b => towerBlockLinearContribution b
        (inputIndex 16 94 (inputIndex 8 8 j)))).sum≤-3 := by
  intro j
  fin_cases j <;> decide +kernel

/-- Outputs have no pair incidence on any input of this mathematical byte layout. -/
theorem tower_forward4_input_output_cross_zero :
    ∀ j k : Fin 8,
      towerForward4ProgramCross (inputIndex 16 94 (inputIndex 8 8 j)) ⟨8+k.val,by omega⟩=0 := by
  intro j
  fin_cases j <;> decide +kernel

theorem tower_forward4_output_flip_input_unchanged (c : Assignment 8) (j : Fin 8) :
    (flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks))).linear
        (inputIndex 16 94 (inputIndex 8 8 j))=
      (towerForward4Blocks.map (fun b => towerBlockLinearContribution b
        (inputIndex 16 94 (inputIndex 8 8 j)))).sum := by
  rw [byte_output_flip_diagonal_unchanged]
  · exact tower_program_linear_contributions _ _
  · simp only [aesPhysicalOutputFlags,joinAssignment_input,coefficientZeroAssignment]
  · intro k
    rw [tower_forward4_program_cross_exact]
    exact tower_forward4_input_output_cross_zero j k

theorem tower_forward4_output_flip_input_signed_interval (c : Assignment 8) (j : Fin 8) :
    -28≤(flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks))).linear
        (inputIndex 16 94 (inputIndex 8 8 j)) ∧
    (flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks))).linear
        (inputIndex 16 94 (inputIndex 8 8 j))≤-3 := by
  rw [tower_forward4_output_flip_input_unchanged]
  exact tower_forward4_input_signed_interval j

theorem tower_forward4_input_budget_28 :
    ∀ j : Fin 8, towerForward4OutputBudget (inputIndex 16 94 (inputIndex 8 8 j))≤28 := by
  intro j
  fin_cases j <;> decide +kernel

theorem tower_forward4_output_flip_input_diagonal_28 (c : Assignment 8) (j : Fin 8) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks))).linear
        (inputIndex 16 94 (inputIndex 8 8 j))).natAbs≤28 := by
  exact byte_output_flip_from_contributions 94 c
    (termsCompile (towerSourceProgramTerms towerForward4Blocks)) (inputIndex 16 94 (inputIndex 8 8 j))
    ((towerForward4Blocks.map (fun b => towerBlockLinearContribution b (inputIndex 16 94 (inputIndex 8 8 j)))).sum)
    (fun k => towerForward4ProgramCross (inputIndex 16 94 (inputIndex 8 8 j)) ⟨8+k.val,by omega⟩) 28
    (tower_program_linear_contributions towerForward4Blocks _)
    (fun k => tower_forward4_program_cross_exact _ _) (tower_forward4_input_budget_28 j)

theorem tower_forward4_msb_output_flip_input_diagonal_28 (c : Assignment 8) (j : Fin 8) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks)))).linear
        (inputIndex 16 94 (inputIndex 8 8 j))).natAbs≤28 := by
  rw [aes_lsb_to_msb_output_flip_linear,aes_byte_full_reverse_input,aes_byte_reverse_input]
  exact tower_forward4_output_flip_input_diagonal_28 _ _

theorem tower_forward4_msb_rot_rcon_input_diagonal_28 (c : Assignment 32) (i : Fin 32) :
    ((aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).linear
        (inputIndex 64 (94*4) (inputIndex 32 32 i))).natAbs≤28 := by
  rw [←aes_rot_rcon_input_wire 94 i,aes_rot_rcon_linear_at_byte,
    aes_rot_rcon_local_flags_as_output_mask]
  exact tower_forward4_msb_output_flip_input_diagonal_28 _ _

attribute [local irreducible] aesKeyWordFlatQubo aesRotSubConstantQubo aesKeyWordCoreQubo

theorem tower_forward4_accepted_msb_key_previous_diagonal_28 (c : Assignment 32) (i : Fin 32) :
    ((aesKeyWordFlatQubo (aesRotSubConstantQubo (aesLsbToMsbQubo (a:=94) towerForward4Qubo) c)).linear
      (inputIndex 96 (32+(94*4+32)) (inputIndex 32 64 i))).natAbs≤28 := by
  have h := tower_forward4_msb_rot_rcon_input_diagonal_28 c i
  have hl := aes_key_word_flat_previous_diagonal (a:=94*4)
    (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c) i
  have hflat := (congrArg Int.natAbs hl).trans_le h
  exact quadratic_linear_abs_bound_transport
    (aesKeyWordFlatQubo (aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c))
    (aesKeyWordFlatQubo (aesRotSubConstantQubo (aesLsbToMsbQubo (a:=94) towerForward4Qubo) c))
    (aes_key_word_flat_qubo_congr (a:=94)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks)) towerForward4Qubo
      tower_forward4_algorithm_qubo_eq_accepted_source c)
    (inputIndex 96 (32+(94*4+32)) (inputIndex 32 64 i)) 28 hflat

theorem tower_forward4_generated_previous_diagonal_28
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) (k : Nat) (i : Fin 32) :
    ((aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size k).qubo.linear
      (inputIndex 96 (aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size k).auxiliaryCount
        (inputIndex 32 64 i))).natAbs≤28 := by
  exact aes_key_generated_previous_diagonal_bound (a:=94)
    (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he 28 (by decide)
    tower_forward4_accepted_msb_key_previous_diagonal_28 size hs k i

theorem tower_forward4_key_word_shared_diagonal_budget_28
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192)
    (entry : AesSourceKeyGroupEntry size) (v : Fin (aesExpandedWordCount size*32)) :
    ((aesKeyScheduleWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size entry).qubo.linear
      (inputIndex _ (aesKeyScheduleWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size entry).auxiliaryCount v)).natAbs≤
      (if aesSourceKeyGroupIndex size entry=v.val/32+1 then 28 else 0)+
      (if aesSourceKeyGroupIndex size entry=v.val/32+aesKeyWords size then 1 else 0)+
      (if aesSourceKeyGroupIndex size entry=v.val/32 then 1 else 0) := by
  let c := aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size
    (aesSourceKeyGroupIndex size entry)
  by_cases hv : ∃ i, aesKeyScheduleWordWires size entry i=v
  · obtain ⟨i,hi⟩ := hv
    have hl : (aesKeyScheduleWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size entry).qubo.linear
        (inputIndex _ (aesKeyScheduleWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size entry).auxiliaryCount v)=
        c.qubo.linear (inputIndex 96 c.auxiliaryCount i) := by
      change (pullbackPrimaryQubo _ 96 c.auxiliaryCount (aesKeyScheduleWordWires size entry) c.qubo).linear
        (inputIndex _ c.auxiliaryCount v)=_
      rw [←hi,pullback_primary_linear_at_injective _ _ _ _ (aes_key_schedule_word_wires_injective size entry)]
    rw [hl]
    have hr := aes_key_schedule_word_wire_exact_role size entry i v hi
    by_cases h32 : i.val<32
    · have heq : i=inputIndex 32 64 ⟨i.val,h32⟩ := rfl
      have hb := tower_forward4_generated_previous_diagonal_28 he size hs
        (aesSourceKeyGroupIndex size entry) ⟨i.val,h32⟩
      change (c.qubo.linear (inputIndex 96 c.auxiliaryCount (inputIndex 32 64 ⟨i.val,h32⟩))).natAbs≤28 at hb
      rw [←heq] at hb
      simp only [h32,↓reduceIte] at hr
      simp only [hr,↓reduceIte]
      omega
    · have hb := aes_key_generated_base_output_diagonal (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size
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

theorem tower_forward4_key_schedule_merged_logical_diagonal_bound_30
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192)
    (v : Fin (aesExpandedWordCount size*32)) :
    ((constraintFamilyQubo (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).linear
      (inputIndex _ (constraintFamilyAuxiliaryCount
        (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)) v)).natAbs≤30 := by
  rw [constraint_family_logical_linear_sum]
  simp only [aesKeyScheduleConstraints,List.map_map,Function.comp_def]
  have hn : ((aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)).Nodup := by
    rw [aes_source_key_grouped_program_indices]
    exact List.nodup_range'
  exact shared_three_role_diagonal_bound (aesSourceKeyGroupedProgram size)
    (aesSourceKeyGroupIndex size) hn _ (v.val/32+1) (v.val/32+aesKeyWords size) (v.val/32) 28
    (fun entry _ => tower_forward4_key_word_shared_diagonal_budget_28 he size hs entry v)

/-- Actual family pullback preserves a logical diagonal at an injective wire. -/
theorem constraint_family_mapped_logical_linear {n k : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (cs : List (CompiledConstraint k)) (v : Fin k) :
    (constraintFamilyQubo (cs.map (pullbackCompiledConstraint w))).linear
      (inputIndex n (constraintFamilyAuxiliaryCount (cs.map (pullbackCompiledConstraint w))) (w v))=
    (constraintFamilyQubo cs).linear (inputIndex k (constraintFamilyAuxiliaryCount cs) v) := by
  rw [constraint_family_logical_linear_sum,constraint_family_logical_linear_sum]
  simp only [List.map_map,Function.comp_def]
  congr 1
  apply List.map_congr_left
  intro c _
  exact pullback_primary_linear_at_injective n k c.auxiliaryCount w hw c.qubo v

theorem constraint_family_append_logical_linear {n : Nat}
    (cs ds : List (CompiledConstraint n)) (v : Fin n) :
    (constraintFamilyQubo (cs++ds)).linear (inputIndex n (constraintFamilyAuxiliaryCount (cs++ds)) v)=
      (constraintFamilyQubo cs).linear (inputIndex n (constraintFamilyAuxiliaryCount cs) v)+
      (constraintFamilyQubo ds).linear (inputIndex n (constraintFamilyAuxiliaryCount ds) v) := by
  rw [constraint_family_logical_linear_sum,constraint_family_logical_linear_sum,
    constraint_family_logical_linear_sum,List.map_append,List.sum_append]

theorem aes_inverse_round_key_diagonal_owner_budget {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) (v : Fin (aesExpandedWordCount size*32)) :
    ((aesSourceInverseCipherRoundConstraint byte size r).qubo.linear
      (inputIndex (aesCipherLogicalCount size) (aesSourceInverseCipherRoundConstraint byte size r).auxiliaryCount
        (inputIndex _ (aesCipherStateCount size*128) v))).natAbs≤if r.val=v.val/128 then 1 else 0 := by
  let c := aesSourceInverseCipherRoundLocalConstraint byte size r
  let V : Fin (aesCipherLogicalCount size) := inputIndex _ (aesCipherStateCount size*128) v
  change ((pullbackPrimaryQubo _ 384 c.auxiliaryCount (aesCipherRoundWires size r) c.qubo).linear
    (inputIndex _ c.auxiliaryCount V)).natAbs≤_
  by_cases hv : ∃ i, aesCipherRoundWires size r i=V
  · obtain ⟨i,hi⟩ := hv
    have ho := aes_cipher_round_key_wire_owner size r i v hi
    have hl := pullback_primary_linear_at_injective _ _ c.auxiliaryCount
      (aesCipherRoundWires size r) (aes_cipher_round_wires_injective size r) c.qubo i
    rw [hi] at hl
    rw [hl]
    have hc := (aes_source_inverse_cipher_local_key_output_coefficients byte size r).1 i ho.1
    change c.qubo.linear (inputIndex 384 c.auxiliaryCount i)=1 at hc
    rw [hc]
    simp only [ho.2.2,↓reduceIte,Int.natAbs_one]
    exact Nat.le_refl _
  · rw [pullback_primary_linear_outside_image _ _ _ _ _ _ hv]
    exact Nat.zero_le _

theorem aes_inverse_round_family_key_diagonal_bound_one {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (size : AesKeySize)
    (v : Fin (aesExpandedWordCount size*32)) :
    ((constraintFamilyQubo (aesSourceInverseCipherRoundConstraints byte size)).linear
      (inputIndex (aesCipherLogicalCount size) (constraintFamilyAuxiliaryCount (aesSourceInverseCipherRoundConstraints byte size))
        (inputIndex _ (aesCipherStateCount size*128) v))).natAbs≤1 := by
  let V : Fin (aesCipherLogicalCount size) := inputIndex _ (aesCipherStateCount size*128) v
  have heq := constraint_family_logical_linear_sum (aesSourceInverseCipherRoundConstraints byte size) V
  simp only [aesSourceInverseCipherRoundConstraints,List.map_ofFn,Function.comp_def] at heq
  have h := list_diagonal_budget_sum (List.finRange (aesRoundCount size+1))
    (fun r => (aesSourceInverseCipherRoundConstraint byte size r).qubo.linear
      (inputIndex (aesCipherLogicalCount size) (aesSourceInverseCipherRoundConstraint byte size r).auxiliaryCount
        (inputIndex _ (aesCipherStateCount size*128) v)))
    (fun r => if r.val=v.val/128 then 1 else 0)
    (fun r _ => aes_inverse_round_key_diagonal_owner_budget byte size r v)
  have hn : ((List.finRange (aesRoundCount size+1)).map Fin.val).Nodup := by
    exact (List.nodup_finRange _).map (fun a b h => Fin.ext h)
  have hb := nodup_index_budget_sum (List.finRange (aesRoundCount size+1)) Fin.val hn (v.val/128) 1
  simp only [←List.ofFn_eq_map] at h hb
  exact (congrArg Int.natAbs heq).trans_le (h.trans hb)

/-- Every expanded-key logical diagonal in the complete cipher stays below31.
This includes all source key-generation entries and all round contributions. -/
theorem tower_forward4_cipher_key_diagonal_bound_31 {byteAux : Nat}
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (byte : AesVariableAuxInverseByteCertificate byteAux)
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192)
    (v : Fin (aesExpandedWordCount size*32)) :
    let cs := aesCipherKeyConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size ++
      aesSourceInverseCipherRoundConstraints byte size
    ((constraintFamilyQubo cs).linear (inputIndex (aesCipherLogicalCount size) (constraintFamilyAuxiliaryCount cs)
      (inputIndex _ (aesCipherStateCount size*128) v))).natAbs≤31 := by
  let V : Fin (aesCipherLogicalCount size) := inputIndex _ (aesCipherStateCount size*128) v
  let cs := aesCipherKeyConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size
  let ds := aesSourceInverseCipherRoundConstraints byte size
  have heq := constraint_family_append_logical_linear cs ds V
  have hw : Function.Injective (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)) := by
    intro i j h
    have hv := congrArg Fin.val h
    change i.val=j.val at hv
    exact Fin.ext hv
  have hk := constraint_family_mapped_logical_linear _ hw
    (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size) v
  have hb : ((constraintFamilyQubo cs).linear (inputIndex (aesCipherLogicalCount size)
      (constraintFamilyAuxiliaryCount cs) V)).natAbs≤30 :=
    (congrArg Int.natAbs hk).trans_le (tower_forward4_key_schedule_merged_logical_diagonal_bound_30 he size hs v)
  exact (congrArg Int.natAbs heq).trans_le ((Int.natAbs_add_le _ _).trans
    (Nat.add_le_add hb (aes_inverse_round_family_key_diagonal_bound_one byte size v)))

/-- Whole-property equality transport keeps closed key polynomials folded. -/
theorem aes_cipher_key_diagonal_bound_transport {a byteAux : Nat}
    (p q : Quadratic (16+a))
    (hp : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => p.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (hq : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (he : p=q) (byte : AesVariableAuxInverseByteCertificate byteAux)
    (size : AesKeySize) (b : Nat)
    (hb : ∀ v : Fin (aesExpandedWordCount size*32),
      let cs := aesCipherKeyConstraints p hp size ++ aesSourceInverseCipherRoundConstraints byte size
      ((constraintFamilyQubo cs).linear (inputIndex (aesCipherLogicalCount size) (constraintFamilyAuxiliaryCount cs)
        (inputIndex _ (aesCipherStateCount size*128) v))).natAbs≤b) :
    ∀ v : Fin (aesExpandedWordCount size*32),
      let cs := aesCipherKeyConstraints q hq size ++ aesSourceInverseCipherRoundConstraints byte size
      ((constraintFamilyQubo cs).linear (inputIndex (aesCipherLogicalCount size) (constraintFamilyAuxiliaryCount cs)
        (inputIndex _ (aesCipherStateCount size*128) v))).natAbs≤b := by
  subst q
  exact hb

/-- The named complete AES128/192 cipher includes at most31 on every key diagonal.
The inverse-byte selection is arbitrary because it avoids these registers. -/
theorem aes_selected_cipher_key_diagonal_bound_31 {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux)
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192)
    (v : Fin (aesExpandedWordCount size*32)) :
    ((aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size) byte size).linear
      (inputIndex (aesCipherLogicalCount size) (constraintFamilyAuxiliaryCount
        (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size) byte size))
        (inputIndex _ (aesCipherStateCount size*128) v))).natAbs≤31 := by
  have hq : aesLsbToMsbQubo (a:=94) towerForward4Qubo=
      (aesTowerDefaultInverseKeyByteCertificate size).qubo := by
    rcases hs with rfl | rfl <;> rfl
  exact aes_cipher_key_diagonal_bound_transport (a:=94)
    (aesLsbToMsbQubo (a:=94) towerForward4Qubo) (aesTowerDefaultInverseKeyByteCertificate size).qubo
    tower_forward4_msb_qubo_encodes_bytes (aesTowerDefaultInverseKeyByteCertificate size).encodes
    hq byte size 31
    (fun u => tower_forward4_cipher_key_diagonal_bound_31 tower_forward4_msb_qubo_encodes_bytes byte size hs u) v

/-- Exact logical coefficient transport through the cipher's bijective packing
and existential flattening, including initial-key and expanded-key coordinates. -/
theorem aes_source_inverse_cipher_flat_logical_linear {keyAux byteAux : Nat}
    (key : AesVariableAuxByteCertificate keyAux) (byte : AesVariableAuxInverseByteCertificate byteAux)
    (size : AesKeySize) (v : Fin (aesCipherLogicalCount size)) :
    let a := constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints key byte size)
    (aesSourceInverseCipherFlatQubo key byte size).linear
      (reassociatePrimaryWires (aesCipherExternalCount size) (aesCipherIntermediateCount size) a
        (inputIndex (aesCipherExternalCount size+aesCipherIntermediateCount size) a (aesCipherFlatLogicalWires size v)))=
      (aesSourceInverseCipherQubo key byte size).linear (inputIndex (aesCipherLogicalCount size) a v) := by
  have h := (existential_primary_coefficient_transport (aesCipherExternalCount size)
    (aesCipherIntermediateCount size) (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints key byte size))
    (aesSourceInverseCipherReindexedQubo key byte size)).2.1
      (inputIndex (aesCipherExternalCount size+aesCipherIntermediateCount size) _ (aesCipherFlatLogicalWires size v))
  have hp := pullback_primary_linear_at_injective _ _ _ (aesCipherFlatLogicalWires size)
    (aes_cipher_flat_logical_wires_bijective size).1 (aesSourceInverseCipherQubo key byte size) v
  exact h.trans hp

/-- Named selected Inverse34 full flat cipher: every expanded-key logical
coordinate, after actual packing, has diagonal magnitude at most31. -/
theorem aes_selected_inverse34_flat_key_diagonal_bound_31 (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) (v : Fin (aesExpandedWordCount size*32)) :
    let a := constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints
      (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size)
    (optimizedInverse34SelectedCipherQubo size).linear
      (reassociatePrimaryWires (aesCipherExternalCount size) (aesCipherIntermediateCount size) a
        (inputIndex (aesCipherExternalCount size+aesCipherIntermediateCount size) a
          (aesCipherFlatLogicalWires size (inputIndex _ (aesCipherStateCount size*128) v)))) |>.natAbs≤31 := by
  exact (congrArg Int.natAbs (aes_source_inverse_cipher_flat_logical_linear
    (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size
    (inputIndex _ (aesCipherStateCount size*128) v))).trans_le
      (aes_selected_cipher_key_diagonal_bound_31 optimizedInverse34SelectedByteCertificate size hs v)

end CryptoQUBO
