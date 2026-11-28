module
public import CryptoQUBO.AesKeyScheduleSharedDiagonalBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
set_option maxErrors 1
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo aesLsbToMsbQubo
attribute [local irreducible] towerForward4Qubo towerForward4Terms towerForward4Blocks
attribute [local irreducible] aesKeyWordFlatQubo aesRotSubConstantQubo aesKeyWordCoreQubo

/-- Exact private ownership preserves arbitrary bounds under the actual family compiler. -/
theorem constraint_family_auxiliary_linear_bound_general {n : Nat}
    (cs : List (CompiledConstraint n)) (b : Nat)
    (hb : ∀ c∈cs, ∀ i : Fin c.auxiliaryCount,
      (c.qubo.linear (auxIndex n c.auxiliaryCount i)).natAbs≤b) :
    ∀ i : Fin (constraintFamilyAuxiliaryCount cs),
      ((constraintFamilyQubo cs).linear (auxIndex n (constraintFamilyAuxiliaryCount cs) i)).natAbs≤b := by
  induction cs with
  | nil => intro i; exact Fin.elim0 i
  | cons c cs ih =>
    intro i
    by_cases hi : i.val<c.auxiliaryCount
    · let u : Fin c.auxiliaryCount := ⟨i.val,hi⟩
      have he : i=inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := rfl
      rw [he,constraint_family_auxiliary_linear_head]
      exact hb c (by simp) u
    · let u : Fin (constraintFamilyAuxiliaryCount cs) := ⟨i.val-c.auxiliaryCount,by
        have h := i.isLt
        change i.val<c.auxiliaryCount+constraintFamilyAuxiliaryCount cs at h
        omega⟩
      have he : i=auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := by
        apply Fin.ext; simp only [auxIndex,u]; omega
      rw [he,constraint_family_auxiliary_linear_tail]
      exact ih (fun d hd => hb d (by simp [hd])) u

/-- One private coefficient from any member survives with its exact signed value. -/
theorem constraint_family_auxiliary_value_of_mem {n : Nat}
    (cs : List (CompiledConstraint n)) (c : CompiledConstraint n) (hc : c∈cs)
    (i : Fin c.auxiliaryCount) :
    ∃ j : Fin (constraintFamilyAuxiliaryCount cs),
      (constraintFamilyQubo cs).linear (auxIndex n _ j)=c.qubo.linear (auxIndex n _ i) := by
  induction cs with
  | nil => simp at hc
  | cons d ds ih =>
    rcases List.mem_cons.mp hc with h | h
    · subst d
      exact ⟨inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount ds) i,
        constraint_family_auxiliary_linear_head c ds i⟩
    · obtain ⟨j,hj⟩ := ih h
      refine ⟨auxIndex d.auxiliaryCount (constraintFamilyAuxiliaryCount ds) j,?_⟩
      rw [constraint_family_auxiliary_linear_tail]
      exact hj

theorem pullback_compiled_constraint_auxiliary_bound_general {n k : Nat}
    (w : Fin k → Fin n) (c : CompiledConstraint k) (b : Nat)
    (hb : ∀ i : Fin c.auxiliaryCount,
      (c.qubo.linear (auxIndex k c.auxiliaryCount i)).natAbs≤b) :
    ∀ i : Fin (pullbackCompiledConstraint w c).auxiliaryCount,
      ((pullbackCompiledConstraint w c).qubo.linear (auxIndex n _ i)).natAbs≤b := by
  intro i
  change Fin c.auxiliaryCount at i
  change ((pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo).linear
    (auxIndex n c.auxiliaryCount i)).natAbs≤b
  rw [pullback_primary_auxiliary_linear]
  exact hb i

theorem quadratic_diagonal_bound_of_twice_symmetric_bound {n : Nat} (q : Quadratic n)
    (b : Nat) (h : ∀ i j : Fin n,
      (if i=j then 2*q.linear i else if i.val<j.val then q.pair i j else q.pair j i).natAbs≤2*b)
    (i : Fin n) : (q.linear i).natAbs≤b := by
  have hi := h i i
  simp only [↓reduceIte,Int.natAbs_mul] at hi
  change 2*(q.linear i).natAbs≤2*b at hi
  omega

/-- Ordinary and nonlinear generated entries retain their proved full diagonal budgets. -/
theorem aes_key_generated_diagonal_bound {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (b : Nat) (hb : 4≤b)
    (hrot : ∀ c i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear i).natAbs≤b)
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) (k : Nat) :
    ∀ i : Fin (96+(aesKeyGeneratedWordConstraint q he size k).auxiliaryCount),
      ((aesKeyGeneratedWordConstraint q he size k).qubo.linear i).natAbs≤b := by
  have hn : ¬6<aesKeyWords size := by rcases hs with rfl | rfl <;> decide
  let P : CompiledConstraint 96 → Prop := fun c => ∀ i : Fin (96+c.auxiliaryCount),
    (c.qubo.linear i).natAbs≤b
  change P (aesKeyGeneratedWordConstraint q he size k)
  by_cases h0 : k%aesKeyWords size=0
  · have hc : aesKeyGeneratedWordConstraint q he size k=
        aesKeyRotRconWordConstraint q (aesSourceRoundConstantAt (k/aesKeyWords size)) he := by
      unfold aesKeyGeneratedWordConstraint
      exact ite_eq_left h0
    apply (congrArg P hc).mpr
    exact hrot _
  · have hsub : ¬(6<aesKeyWords size ∧ k%aesKeyWords size=4) := fun h => hn h.1
    have hc : aesKeyGeneratedWordConstraint q he size k=aesKeyPlainWordConstraint := by
      unfold aesKeyGeneratedWordConstraint
      rw [ite_eq_right h0,ite_eq_right hsub]
    apply (congrArg P hc).mpr
    intro i
    exact (aes_word_xor_coefficient_bounds_attained.1 i).trans hb

theorem tower_forward4_generated_diagonal_bound
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) (k : Nat) :
    ∀ i : Fin (96+(aesKeyGeneratedWordConstraint (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size k).auxiliaryCount),
      ((aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo)
        he size k).qubo.linear i).natAbs≤49 := by
  exact aes_key_generated_diagonal_bound (a:=94)
    (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he 49 (by decide)
    (fun c => quadratic_diagonal_bound_of_twice_symmetric_bound
      (aesKeyWordFlatQubo (aesRotSubConstantQubo (aesLsbToMsbQubo (a:=94) towerForward4Qubo) c))
      49 (tower_forward4_accepted_msb_key_word_flat_twice_symmetric_maximum c).1) size hs k

/-- Full schedule private variables have one owner, so neighboring words add nothing. -/
theorem tower_forward4_key_schedule_merged_private_diagonal_bound
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) :
    ∀ i : Fin (constraintFamilyAuxiliaryCount
      (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)),
      ((constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).linear (auxIndex _ _ i)).natAbs≤49 := by
  apply constraint_family_auxiliary_linear_bound_general _ 49
  intro c hc i
  obtain ⟨entry,_,rfl⟩ := List.mem_map.mp hc
  exact pullback_compiled_constraint_auxiliary_bound_general (aesKeyScheduleWordWires size entry)
    (aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo)
      he size (aesSourceKeyGroupIndex size entry)) 49
    (fun j => tower_forward4_generated_diagonal_bound he size hs
      (aesSourceKeyGroupIndex size entry) (auxIndex 96 _ j)) i

/-- Shared logical and private budgets cover every coefficient on the diagonal. -/
theorem tower_forward4_key_schedule_merged_full_diagonal_bound
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) :
    ∀ i : Fin (aesExpandedWordCount size*32+constraintFamilyAuxiliaryCount
      (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)),
      ((constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).linear i).natAbs≤49 := by
  exact Fin.addCases (tower_forward4_key_schedule_merged_logical_diagonal_bound he size hs)
    (tower_forward4_key_schedule_merged_private_diagonal_bound he size hs)

/-- The first generated index is a real nonlinear word of every key schedule. -/
theorem aes_key_schedule_rot_entry_exists (size : AesKeySize) :
    ∃ entry∈aesSourceKeyGroupedProgram size,
      aesSourceKeyGroupIndex size entry%aesKeyWords size=0 := by
  have hm : aesKeyWords size∈(aesSourceKeyGroupedProgram size).map (aesSourceKeyGroupIndex size) := by
    rw [aes_source_key_grouped_program_indices]
    cases size <;> decide +kernel
  obtain ⟨entry,hm,hi⟩ := List.mem_map.mp hm
  exact ⟨entry,hm,by rw [hi]; exact Nat.mod_self _⟩

/-- Nonlinear entries retain an attained signed private value through branch selection. -/
theorem aes_key_generated_rot_private_attained {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (v : Int)
    (hr : ∀ c, ∃ i : Fin (32+(a*4+32)),
      (aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear (auxIndex 96 _ i)=v)
    (size : AesKeySize) (k : Nat) (h0 : k%aesKeyWords size=0) :
    ∃ i : Fin (aesKeyGeneratedWordConstraint q he size k).auxiliaryCount,
      (aesKeyGeneratedWordConstraint q he size k).qubo.linear (auxIndex 96 _ i)=v := by
  let P : CompiledConstraint 96 → Prop := fun c =>
    ∃ i : Fin c.auxiliaryCount, c.qubo.linear (auxIndex 96 _ i)=v
  change P (aesKeyGeneratedWordConstraint q he size k)
  have hc : aesKeyGeneratedWordConstraint q he size k=
      aesKeyRotRconWordConstraint q (aesSourceRoundConstantAt (k/aesKeyWords size)) he := by
    unfold aesKeyGeneratedWordConstraint
    exact ite_eq_left h0
  apply (congrArg P hc).mpr
  exact hr _

theorem tower_forward4_accepted_msb_key_word_private_attained (c : Assignment 32) :
    ∃ i : Fin (32+(94*4+32)),
      (aesKeyWordFlatQubo (aesRotSubConstantQubo
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo) c)).linear (auxIndex 96 _ i)=49 := by
  have h := (tower_forward4_accepted_msb_key_word_flat_twice_symmetric_maximum c).2
  refine ⟨auxIndex 32 (94*4+32) (inputIndex (94*4) 32 66),?_⟩
  omega

/-- One actual nonlinear owner supplies a private+49 diagonal in the full schedule. -/
theorem tower_forward4_key_schedule_merged_private_diagonal_attained
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) :
    ∃ i : Fin (constraintFamilyAuxiliaryCount
      (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)),
      (constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).linear (auxIndex _ _ i)=49 := by
  obtain ⟨entry,hm,h0⟩ := aes_key_schedule_rot_entry_exists size
  obtain ⟨i,hi⟩ := aes_key_generated_rot_private_attained (a:=94)
    (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he 49
    tower_forward4_accepted_msb_key_word_private_attained size (aesSourceKeyGroupIndex size entry) h0
  have hc : aesKeyScheduleWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size entry∈
      aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size :=
    List.mem_map.mpr ⟨entry,hm,rfl⟩
  obtain ⟨j,hj⟩ := constraint_family_auxiliary_value_of_mem
    (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)
    (aesKeyScheduleWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size entry) hc i
  refine ⟨j,hj.trans ?_⟩
  change (pullbackPrimaryQubo _ 96 _ (aesKeyScheduleWordWires size entry)
    (aesKeyGeneratedWordConstraint (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size
      (aesSourceKeyGroupIndex size entry)).qubo).linear (auxIndex _ _ i)=49
  rw [pullback_primary_auxiliary_linear]
  exact hi

/-- Every diagonal is bounded by49 and an actual private diagonal attains+49. -/
theorem tower_forward4_key_schedule_merged_diagonal_bound_attained
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment 94) =>
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo).eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) :
    (∀ i : Fin (aesExpandedWordCount size*32+constraintFamilyAuxiliaryCount
      (aesKeyScheduleConstraints (a:=94) (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)),
      ((constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
        (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).linear i).natAbs≤49) ∧
    (∃ i, (constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
      (aesLsbToMsbQubo (a:=94) towerForward4Qubo) he size)).linear i=49) := by
  refine ⟨tower_forward4_key_schedule_merged_full_diagonal_bound he size hs,?_⟩
  obtain ⟨i,hi⟩ := tower_forward4_key_schedule_merged_private_diagonal_attained he size
  exact ⟨auxIndex _ _ i,hi⟩

end CryptoQUBO
