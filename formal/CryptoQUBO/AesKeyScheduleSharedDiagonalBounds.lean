module
public import CryptoQUBO.AesKeyWordMergedPairBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
set_option maxErrors 1
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo aesLsbToMsbQubo
attribute [local irreducible] towerForward4Qubo towerForward4Terms towerForward4Blocks

/-- The eight actual input rows leave room for both later unit contributions. -/
theorem tower_forward4_input_budget_47 :
    ∀ j : Fin 8, towerForward4OutputBudget (inputIndex 16 94 (inputIndex 8 8 j))≤47 := by
  intro j
  fin_cases j <;> decide +kernel

theorem tower_forward4_output_flip_input_diagonal_47 (c : Assignment 8) (j : Fin 8) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (termsCompile (towerSourceProgramTerms towerForward4Blocks))).linear
        (inputIndex 16 94 (inputIndex 8 8 j))).natAbs≤47 := by
  exact byte_output_flip_from_contributions 94 c
    (termsCompile (towerSourceProgramTerms towerForward4Blocks)) (inputIndex 16 94 (inputIndex 8 8 j))
    ((towerForward4Blocks.map (fun b => towerBlockLinearContribution b (inputIndex 16 94 (inputIndex 8 8 j)))).sum)
    (fun k => towerForward4ProgramCross (inputIndex 16 94 (inputIndex 8 8 j)) ⟨8+k.val,by omega⟩) 47
    (tower_program_linear_contributions towerForward4Blocks _)
    (fun k => tower_forward4_program_cross_exact _ _) (tower_forward4_input_budget_47 j)

theorem aes_byte_reverse_input (j : Fin 8) :
    aesBytePairReverseWires (inputIndex 8 8 j)=inputIndex 8 8 ⟨7-j.val,by omega⟩ := by
  simp [aesBytePairReverseWires,inputIndex,j.isLt]

theorem tower_forward4_msb_output_flip_input_diagonal_47 (c : Assignment 8) (j : Fin 8) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks)))).linear
        (inputIndex 16 94 (inputIndex 8 8 j))).natAbs≤47 := by
  rw [aes_lsb_to_msb_output_flip_linear,aes_byte_full_reverse_input,aes_byte_reverse_input]
  exact tower_forward4_output_flip_input_diagonal_47 _ _

theorem aes_rot_rcon_input_wire (a : Nat) (i : Fin 32) :
    aesRotRconByteWires a ⟨(i.val/8+1)%4,by omega⟩
      (inputIndex 16 a (inputIndex 8 8 ⟨7-i.val%8,by omega⟩))=
      inputIndex 64 (a*4) (inputIndex 32 32 i) := by
  fin_cases i <;> apply Fin.ext <;>
    simp [aesRotRconByteWires,quboLiftWires,quboBlockWires,aesWordSboxWires,
      aesRotWordSboxWires,aesSourceRotWordBitIndex,aesSourceStoredIndex,
      aesSourceStoredSlot,aesSourceStoredBit,aesSourceRotSubSlot,inputIndex]

theorem tower_forward4_msb_rot_rcon_input_diagonal_47 (c : Assignment 32) (i : Fin 32) :
    ((aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).linear
        (inputIndex 64 (94*4) (inputIndex 32 32 i))).natAbs≤47 := by
  rw [←aes_rot_rcon_input_wire 94 i,aes_rot_rcon_linear_at_byte,
    aes_rot_rcon_local_flags_as_output_mask]
  exact tower_forward4_msb_output_flip_input_diagonal_47 _ _

/-- Previous inputs retain the byte-word diagonal through existential reclassification. -/
theorem aes_key_word_flat_previous_diagonal {a : Nat} (q : Quadratic (64+a)) (i : Fin 32) :
    (aesKeyWordFlatQubo q).linear (inputIndex 96 (32+(a+32)) (inputIndex 32 64 i))=
      q.linear (inputIndex 64 a (inputIndex 32 32 i)) := by
  rw [aes_key_word_flat_logical_diagonal_transport]
  have he : inputIndex 96 32 (inputIndex 32 64 i)=aesKeyWordBlockWire 0 i := by
    apply Fin.ext
    change i.val=0*32+i.val
    omega
  rw [he]
  exact aes_key_word_core_previous_diagonal q i

theorem aes_key_word_flat_base_output_diagonal {a : Nat} (q : Quadratic (64+a)) (i : Fin 96)
    (hi : 32≤i.val) :
    (aesKeyWordFlatQubo q).linear (inputIndex 96 (32+(a+32)) i)=1 := by
  rw [aes_key_word_flat_logical_diagonal_transport]
  by_cases h64 : i.val<64
  · have he : inputIndex 96 32 i=aesKeyWordBlockWire 1 ⟨i.val-32,by omega⟩ := by
      apply Fin.ext; simp only [inputIndex,aesKeyWordBlockWire]; omega
    rw [he]
    exact (aes_key_word_core_base_output_diagonal q _).1
  · have he : inputIndex 96 32 i=aesKeyWordBlockWire 2 ⟨i.val-64,by have h := i.isLt; omega⟩ := by
      apply Fin.ext; simp only [inputIndex,aesKeyWordBlockWire]; omega
    rw [he]
    exact (aes_key_word_core_base_output_diagonal q _).2

/-- Opaque transport avoids inferring closed compiled polynomials from projections. -/
theorem quadratic_linear_abs_bound_transport {n : Nat} (p q : Quadratic n) (he : p=q)
    (i : Fin n) (b : Nat) (h : (p.linear i).natAbs≤b) : (q.linear i).natAbs≤b := by
  rw [←he]
  exact h

attribute [local irreducible] aesKeyWordFlatQubo aesRotSubConstantQubo aesKeyWordCoreQubo

theorem tower_forward4_accepted_msb_key_previous_diagonal_47 (c : Assignment 32) (i : Fin 32) :
    ((aesKeyWordFlatQubo (aesRotSubConstantQubo (aesLsbToMsbQubo (a:=94) towerForward4Qubo) c)).linear
      (inputIndex 96 (32+(94*4+32)) (inputIndex 32 64 i))).natAbs≤47 := by
  have h := tower_forward4_msb_rot_rcon_input_diagonal_47 c i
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
    (inputIndex 96 (32+(94*4+32)) (inputIndex 32 64 i)) 47 hflat

/-- One source index contributes its budget at most once. -/
theorem nodup_index_budget_sum {α : Type} (ls : List α) (ix : α → Nat)
    (hn : (ls.map ix).Nodup) (t b : Nat) :
    (ls.map (fun e => if ix e=t then b else 0)).sum≤b := by
  induction ls with
  | nil => simp
  | cons e es ih =>
    have hh := List.nodup_cons.mp hn
    simp only [List.map_cons,List.sum_cons]
    by_cases he : ix e=t
    · have hz : (es.map (fun d => if ix d=t then b else 0)).sum=0 := by
        apply List.sum_eq_zero
        intro v hv
        obtain ⟨d,hd,rfl⟩ := List.mem_map.mp hv
        have hne : ix d≠t := by
          intro h
          exact hh.1 (List.mem_map.mpr ⟨d,hd,h.trans he.symm⟩)
        simp only [hne,↓reduceIte]
      simp only [he,↓reduceIte,hz,Nat.add_zero]
      exact Nat.le_refl _
    · simp only [he,↓reduceIte,Nat.zero_add]
      exact ih hh.2

/-- Signed merged diagonals obey the sum of their actual occurrence budgets. -/
theorem list_diagonal_budget_sum {α : Type} (ls : List α) (f : α → Int) (g : α → Nat)
    (h : ∀ e∈ls, (f e).natAbs≤g e) : (ls.map f).sum.natAbs≤(ls.map g).sum := by
  induction ls with
  | nil => simp
  | cons e es ih =>
    simp only [List.map_cons,List.sum_cons]
    have hb := h e (by simp)
    have ht := ih (fun d hd => h d (by simp [hd]))
    exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add hb ht)

/-- Three distinct source-row roles give one previous budget and two unit budgets. -/
theorem shared_three_role_diagonal_bound {α : Type} (ls : List α) (ix : α → Nat)
    (hn : (ls.map ix).Nodup) (f : α → Int) (p base out b : Nat)
    (h : ∀ e∈ls, (f e).natAbs≤
      (if ix e=p then b else 0)+(if ix e=base then 1 else 0)+(if ix e=out then 1 else 0)) :
    (ls.map f).sum.natAbs≤b+2 := by
  have heq : (ls.map (fun e =>
      (if ix e=p then b else 0)+(if ix e=base then 1 else 0)+(if ix e=out then 1 else 0))).sum=
      (ls.map (fun e => if ix e=p then b else 0)).sum+
      (ls.map (fun e => if ix e=base then 1 else 0)).sum+
      (ls.map (fun e => if ix e=out then 1 else 0)).sum := by
    clear hn h
    induction ls with
    | nil => simp
    | cons e es ih => simp only [List.map_cons,List.sum_cons,ih]; omega
  have hb := list_diagonal_budget_sum ls f _ h
  rw [heq] at hb
  have h1 := nodup_index_budget_sum ls ix hn p b
  have h2 := nodup_index_budget_sum ls ix hn base 1
  have h3 := nodup_index_budget_sum ls ix hn out 1
  omega

theorem aes_key_generated_base_output_diagonal {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (k : Nat) (i : Fin 96) (hi : 32≤i.val) :
    (aesKeyGeneratedWordConstraint q he size k).qubo.linear
      (inputIndex 96 (aesKeyGeneratedWordConstraint q he size k).auxiliaryCount i)=1 := by
  let P : CompiledConstraint 96 → Prop := fun c =>
    c.qubo.linear (inputIndex 96 c.auxiliaryCount i)=1
  change P (aesKeyGeneratedWordConstraint q he size k)
  by_cases h0 : k%aesKeyWords size=0
  · have hc : aesKeyGeneratedWordConstraint q he size k=
        aesKeyRotRconWordConstraint q (aesSourceRoundConstantAt (k/aesKeyWords size)) he := by
      unfold aesKeyGeneratedWordConstraint
      exact ite_eq_left h0
    apply (congrArg P hc).mpr
    change (aesKeyWordFlatQubo (aesRotSubConstantQubo q
      (aesSourceRoundConstantAt (k/aesKeyWords size)))).linear _=1
    exact aes_key_word_flat_base_output_diagonal _ i hi
  · by_cases hsub : 6<aesKeyWords size ∧ k%aesKeyWords size=4
    · have hc : aesKeyGeneratedWordConstraint q he size k=aesKeySubWordConstraint q he := by
        unfold aesKeyGeneratedWordConstraint
        rw [ite_eq_right h0,ite_eq_left hsub]
      apply (congrArg P hc).mpr
      change (aesKeyWordFlatQubo (aesWordSboxQubo q)).linear _=1
      exact aes_key_word_flat_base_output_diagonal _ i hi
    · have hc : aesKeyGeneratedWordConstraint q he size k=aesKeyPlainWordConstraint := by
        unfold aesKeyGeneratedWordConstraint
        rw [ite_eq_right h0,ite_eq_right hsub]
      apply (congrArg P hc).mpr
      change aesWordXorQubo.linear (inputIndex 96 32 i)=1
      rw [aes_word_xor_linear_coefficient_layout]
      have h96 : (inputIndex 96 32 i).val<96 := i.isLt
      simp only [h96,↓reduceIte]

/-- Previous-input budgets compose through the actual128/192 generator branches. -/
theorem aes_key_generated_previous_diagonal_bound {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (b : Nat) (hb : 1≤b)
    (hrot : ∀ c i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear
      (inputIndex 96 (32+(a*4+32)) (inputIndex 32 64 i))).natAbs≤b)
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) (k : Nat) (i : Fin 32) :
    ((aesKeyGeneratedWordConstraint q he size k).qubo.linear
      (inputIndex 96 (aesKeyGeneratedWordConstraint q he size k).auxiliaryCount
        (inputIndex 32 64 i))).natAbs≤b := by
  have hn : ¬6<aesKeyWords size := by rcases hs with rfl | rfl <;> decide
  let P : CompiledConstraint 96 → Prop := fun c =>
    (c.qubo.linear (inputIndex 96 c.auxiliaryCount (inputIndex 32 64 i))).natAbs≤b
  change P (aesKeyGeneratedWordConstraint q he size k)
  by_cases h0 : k%aesKeyWords size=0
  · have hc : aesKeyGeneratedWordConstraint q he size k=
        aesKeyRotRconWordConstraint q (aesSourceRoundConstantAt (k/aesKeyWords size)) he := by
      unfold aesKeyGeneratedWordConstraint
      exact ite_eq_left h0
    apply (congrArg P hc).mpr
    exact hrot _ i
  · have hsub : ¬(6<aesKeyWords size ∧ k%aesKeyWords size=4) := by intro h; exact hn h.1
    have hc : aesKeyGeneratedWordConstraint q he size k=aesKeyPlainWordConstraint := by
      unfold aesKeyGeneratedWordConstraint
      rw [ite_eq_right h0,ite_eq_right hsub]
    apply (congrArg P hc).mpr
    change (aesWordXorQubo.linear (inputIndex 96 32 (inputIndex 32 64 i))).natAbs≤b
    rw [aes_word_xor_linear_coefficient_layout]
    have h96 : (inputIndex 96 32 (inputIndex 32 64 i)).val<96 := by
      have h := i.isLt; simp only [inputIndex]; omega
    simpa only [h96,↓reduceIte,Int.natAbs_one] using hb

/-- The selected128/192 schedule has no AES256-only SubWord branch. -/
theorem tower_forward4_generated_previous_diagonal_47
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) (k : Nat) (i : Fin 32) :
    ((aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size k).qubo.linear
      (inputIndex 96 (aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size k).auxiliaryCount
        (inputIndex 32 64 i))).natAbs≤47 := by
  exact aes_key_generated_previous_diagonal_bound (a:=94)
    (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he 47 (by decide)
    tower_forward4_accepted_msb_key_previous_diagonal_47 size hs k i

/-- A wire's local role identifies the unique possible owning source index. -/
theorem aes_key_schedule_word_wire_exact_role (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) (i : Fin 96)
    (v : Fin (aesExpandedWordCount size*32)) (h : aesKeyScheduleWordWires size entry i=v) :
    if i.val<32 then aesSourceKeyGroupIndex size entry=v.val/32+1
    else if i.val<64 then aesSourceKeyGroupIndex size entry=v.val/32+aesKeyWords size
    else aesSourceKeyGroupIndex size entry=v.val/32 := by
  have hv := congrArg Fin.val h
  have he := aes_source_key_group_index_bounds size entry
  have hk : 2≤aesKeyWords size := by cases size <;> decide
  have hi := i.isLt
  by_cases h32 : i.val<32
  · simp only [aesKeyScheduleWordWires,dite_eq_left h32,aesKeyTraceIndex] at hv
    simp only [h32,↓reduceIte]
    omega
  · by_cases h64 : i.val<64
    · simp only [aesKeyScheduleWordWires,dite_eq_right h32,dite_eq_left h64,aesKeyTraceIndex] at hv
      simp only [h32,h64,↓reduceIte]
      omega
    · simp only [aesKeyScheduleWordWires,dite_eq_right h32,dite_eq_right h64,aesKeyTraceIndex] at hv
      simp only [h32,h64,↓reduceIte]
      omega

/-- Actual local coefficients satisfy the three source-index budgets. -/
theorem tower_forward4_key_word_shared_diagonal_budget
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192)
    (entry : AesSourceKeyGroupEntry size) (v : Fin (aesExpandedWordCount size*32)) :
    ((aesKeyScheduleWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size entry).qubo.linear
      (inputIndex _ (aesKeyScheduleWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size entry).auxiliaryCount v)).natAbs≤
      (if aesSourceKeyGroupIndex size entry=v.val/32+1 then 47 else 0)+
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
      have hb := tower_forward4_generated_previous_diagonal_47 he size hs
        (aesSourceKeyGroupIndex size entry) ⟨i.val,h32⟩
      change (c.qubo.linear (inputIndex 96 c.auxiliaryCount (inputIndex 32 64 ⟨i.val,h32⟩))).natAbs≤47 at hb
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

/-- Full selected128/192 key-schedule shared logical diagonals include every source entry. -/
theorem tower_forward4_key_schedule_merged_logical_diagonal_bound
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192)
    (v : Fin (aesExpandedWordCount size*32)) :
    ((constraintFamilyQubo (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).linear
      (inputIndex _ (constraintFamilyAuxiliaryCount
        (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)) v)).natAbs≤49 := by
  rw [constraint_family_logical_linear_sum]
  simp only [aesKeyScheduleConstraints,List.map_map,Function.comp_def]
  have hn : ((aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size)).Nodup := by
    rw [aes_source_key_grouped_program_indices]
    exact List.nodup_range'
  exact shared_three_role_diagonal_bound (aesSourceKeyGroupedProgram size)
    (aesSourceKeyGroupIndex size) hn _ (v.val/32+1) (v.val/32+aesKeyWords size) (v.val/32) 47
    (fun entry _ => tower_forward4_key_word_shared_diagonal_budget he size hs entry v)

end CryptoQUBO
