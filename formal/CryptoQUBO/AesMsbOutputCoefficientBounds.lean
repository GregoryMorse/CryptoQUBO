module
public import CryptoQUBO.AesSparseOutputCoefficientBounds
public import CryptoQUBO.AesLsbToMsbQubo
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo

/-- Logical byte reversal fixes every private variable. -/
def aesByteFullReverse (a : Nat) : Fin (16+a) → Fin (16+a) :=
  pullbackPrimaryWires 16 16 a aesBytePairReverseWires

theorem aes_byte_full_reverse_input (a : Nat) (i : Fin 16) :
    aesByteFullReverse a (inputIndex 16 a i)=inputIndex 16 a (aesBytePairReverseWires i) := by
  simp [aesByteFullReverse,pullbackPrimaryWires,inputIndex,i.isLt]

theorem aes_byte_full_reverse_aux (a : Nat) (i : Fin a) :
    aesByteFullReverse a (auxIndex 16 a i)=auxIndex 16 a i := by
  have hn : ¬16+i.val<16 := by omega
  simp [aesByteFullReverse,pullbackPrimaryWires,auxIndex,hn]

theorem aes_byte_full_reverse_involution (a : Nat) (i : Fin (16+a)) :
    aesByteFullReverse a (aesByteFullReverse a i)=i := by
  by_cases hi : i.val<16
  · have he : i=inputIndex 16 a ⟨i.val,hi⟩ := rfl
    rw [he,aes_byte_full_reverse_input,aes_byte_full_reverse_input,
      aes_byte_pair_reverse_wires_involution]
  · have he : i=auxIndex 16 a ⟨i.val-16,by have h := i.isLt; omega⟩ := by
      apply Fin.ext
      simp only [auxIndex]
      omega
    rw [he,aes_byte_full_reverse_aux,aes_byte_full_reverse_aux]

theorem aes_byte_full_reverse_injective (a : Nat) :
    Function.Injective (aesByteFullReverse a) := by
  intro i j h
  have he := congrArg (aesByteFullReverse a) h
  simpa only [aes_byte_full_reverse_involution] using he

theorem aes_lsb_to_msb_linear_reversed (a : Nat) (q : Quadratic (16+a))
    (i : Fin (16+a)) :
    (aesLsbToMsbQubo q).linear i=q.linear (aesByteFullReverse a i) := by
  have h := reindexed_quadratic_linear_at (aesByteFullReverse a)
    (aes_byte_full_reverse_injective a) q (aesByteFullReverse a i)
  rw [aes_byte_full_reverse_involution] at h
  exact h

theorem aes_lsb_to_msb_pair_reversed (a : Nat) (q : Quadratic (16+a))
    (i j : Fin (16+a)) (hij : i.val<j.val) :
    (aesLsbToMsbQubo q).pair i j=
      properCrossCoefficient q (aesByteFullReverse a i) (aesByteFullReverse a j) := by
  have h := reindexed_quadratic_pair_at (aesByteFullReverse a)
    (aes_byte_full_reverse_injective a) q (aesByteFullReverse a i) (aesByteFullReverse a j)
    (by simpa only [aes_byte_full_reverse_involution] using hij)
  rw [aes_byte_full_reverse_involution,aes_byte_full_reverse_involution] at h
  have hne : aesByteFullReverse a i≠aesByteFullReverse a j := by
    intro he
    have he' := aes_byte_full_reverse_injective a he
    subst j
    omega
  have hv : (aesByteFullReverse a i).val≠(aesByteFullReverse a j).val :=
    fun he => hne (Fin.ext he)
  change (termsCompile (reindexTerms (aesByteFullReverse a) (quadraticTermList q))).pair i j=
    properCrossCoefficient q (aesByteFullReverse a i) (aesByteFullReverse a j)
  rw [h]
  unfold quadraticCrossCoefficient properCrossCoefficient
  split_ifs <;> first | rfl | omega

theorem aes_reverse_output_complement (c : Assignment 8) (x : Assignment 16) :
    (fun i => clauseLiteralAssignment (joinAssignment (coefficientZeroAssignment 8) c) x
      (aesBytePairReverseWires i))=
    clauseLiteralAssignment (joinAssignment (coefficientZeroAssignment 8) (aesMsbReverse c))
      (fun i => x (aesBytePairReverseWires i)) := by
  have hf := aes_byte_pair_reverse_assignment (coefficientZeroAssignment 8) c
  have hz : aesMsbReverse (coefficientZeroAssignment 8)=coefficientZeroAssignment 8 := rfl
  rw [hz] at hf
  funext i
  change Bool.xor _ ((joinAssignment (coefficientZeroAssignment 8) c)
    (aesBytePairReverseWires i))=Bool.xor _ _
  rw [congrFun hf i]

theorem aes_lsb_to_msb_output_flip_eval (a : Nat) (q : Quadratic (16+a))
    (c : Assignment 8) (z : Assignment (16+a)) :
    (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
      (aesLsbToMsbQubo q)).eval z=
    (aesLsbToMsbQubo (flipInputQubo 16 a
      (joinAssignment (coefficientZeroAssignment 8) (aesMsbReverse c)) q)).eval z := by
  let x : Assignment 16 := fun i => z (inputIndex 16 a i)
  let s : Assignment a := fun i => z (auxIndex 16 a i)
  have hz : joinAssignment x s=z := join_assignment_split 16 a z
  rw [←hz,flip_input_qubo_eval]
  change (pullbackPrimaryQubo 16 16 a aesBytePairReverseWires q).eval _=_
  rw [pullback_primary_qubo_eval,aes_reverse_output_complement]
  change _=(pullbackPrimaryQubo 16 16 a aesBytePairReverseWires _).eval _
  rw [pullback_primary_qubo_eval,flip_input_qubo_eval]

theorem aes_lsb_to_msb_output_flip_linear (a : Nat) (q : Quadratic (16+a))
    (c : Assignment 8) (i : Fin (16+a)) :
    (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
      (aesLsbToMsbQubo q)).linear i=
    (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) (aesMsbReverse c)) q).linear
      (aesByteFullReverse a i) := by
  exact ((quadratic_eval_coefficient_transport _ _
    (aes_lsb_to_msb_output_flip_eval a q c)).2.1 i).trans
      (aes_lsb_to_msb_linear_reversed a _ i)

theorem aes_lsb_to_msb_output_flip_pair (a : Nat) (q : Quadratic (16+a))
    (c : Assignment 8) (i j : Fin (16+a)) (hij : i.val<j.val) :
    (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
      (aesLsbToMsbQubo q)).pair i j=
    properCrossCoefficient (flipInputQubo 16 a
      (joinAssignment (coefficientZeroAssignment 8) (aesMsbReverse c)) q)
      (aesByteFullReverse a i) (aesByteFullReverse a j) := by
  exact ((quadratic_eval_coefficient_transport _ _
    (aes_lsb_to_msb_output_flip_eval a q c)).2.2 i j hij).trans
      (aes_lsb_to_msb_pair_reversed a _ i j hij)

/-- Uniform masks and a private attaining wire give the sharp bound in either bit convention. -/
theorem aes_msb_output_flip_bound_transport (a b : Nat) (q : Quadratic (16+a))
    (hd : ∀ c : Assignment 8, ∀ i,
      ((flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).linear i).natAbs≤b)
    (hp : ∀ i j : Fin (16+a), i.val<j.val → (q.pair i j).natAbs≤2*b)
    (w : Fin a) (ha : ∀ c : Assignment 8,
      (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).linear
        (auxIndex 16 a w)=(b : Int))
    (c : Assignment 8) :
    (∀ i j : Fin (16+a),
      (if i=j then 2*(flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
          (aesLsbToMsbQubo q)).linear i
       else if i.val<j.val then (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
          (aesLsbToMsbQubo q)).pair i j
       else (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
          (aesLsbToMsbQubo q)).pair j i).natAbs≤2*b) ∧
    2*(flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
      (aesLsbToMsbQubo q)).linear (auxIndex 16 a w)=2*(b : Int) := by
  have hdiag (i : Fin (16+a)) :
      ((flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
        (aesLsbToMsbQubo q)).linear i).natAbs≤b := by
    rw [aes_lsb_to_msb_output_flip_linear]
    exact hd _ _
  have hpair (i j : Fin (16+a)) (hij : i.val<j.val) :
      ((flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
        (aesLsbToMsbQubo q)).pair i j).natAbs≤2*b := by
    rw [aes_lsb_to_msb_output_flip_pair _ _ _ _ _ hij]
    unfold properCrossCoefficient
    split_ifs with h h
    · rw [flip_input_pair_magnitude _ _ _ _ _ _ h]
      exact hp _ _ h
    · rw [flip_input_pair_magnitude _ _ _ _ _ _ h]
      exact hp _ _ h
    · simp
  have hatt : (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
      (aesLsbToMsbQubo q)).linear (auxIndex 16 a w)=(b : Int) := by
    rw [aes_lsb_to_msb_output_flip_linear,aes_byte_full_reverse_aux]
    exact ha _
  exact coefficient_twice_symmetric_bound_attained (16+a) b _ hdiag hpair _ hatt

/-- The actual mathematical basis4 generator retains sharp symmetric maxQ49 in MSB convention. -/
theorem tower_forward4_msb_all_output_flip_twice_symmetric_maximum (c : Assignment 8) :
    (∀ i j : Fin 110,
      (if i=j then 2*(flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks)))).linear i
       else if i.val<j.val then (flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks)))).pair i j
       else (flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks)))).pair j i).natAbs≤98) ∧
    2*(flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c)
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks)))).linear 82=98 := by
  exact aes_msb_output_flip_bound_transport 94 49
    (termsCompile (towerSourceProgramTerms towerForward4Blocks))
    tower_forward4_all_output_flip_diagonal_bound
    (fun i j hij => by
      rw [tower_program_pair_contributions _ _ _ hij]
      exact tower_forward4_program_pair_bound i j hij)
    66 tower_forward4_all_output_flip_diagonal_attained c

theorem aes_msb_output_flip_private_attained (a : Nat) (q : Quadratic (16+a))
    (b : Int) (w : Fin a)
    (ha : ∀ c : Assignment 8,
      (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).linear
        (auxIndex 16 a w)=b) (c : Assignment 8) :
    (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c)
      (aesLsbToMsbQubo q)).linear (auxIndex 16 a w)=b := by
  rw [aes_lsb_to_msb_output_flip_linear,aes_byte_full_reverse_aux]
  exact ha _

/-- The local flags of any rotated word/Rcon byte flip outputs only. -/
theorem aes_rot_rcon_local_flags_as_output_mask (c : Assignment 32) (s : Fin 4) :
    aesRotRconLocalByteFlags c s=joinAssignment (coefficientZeroAssignment 8)
      (fun i : Fin 8 => c (aesSourceStoredIndex s ⟨7-i.val,by omega⟩)) := by
  funext i
  by_cases hi : i.val<8
  · have he : i=inputIndex 8 8 ⟨i.val,hi⟩ := rfl
    rw [he,aes_rot_rcon_local_flags_input,joinAssignment_input]
    rfl
  · have he : i=auxIndex 8 8 ⟨i.val-8,by have h := i.isLt; omega⟩ := by
      apply Fin.ext
      simp only [auxIndex]
      omega
    rw [he,aes_rot_rcon_local_flags_output,joinAssignment_aux]

/-- Joint byte ownership and coverage transfer sharp bounds to the entire rotated/Rcon word. -/
theorem aes_rot_rcon_word_bound_transport (a b : Nat) (q : Quadratic (16+a))
    (hb : ∀ c : Assignment 8, ∀ i j : Fin (16+a),
      (if i=j then 2*(flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).linear i
       else if i.val<j.val then (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).pair i j
       else (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).pair j i).natAbs≤2*b)
    (w : Fin a) (ha : ∀ c : Assignment 8,
      (flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).linear
        (auxIndex 16 a w)=(b : Int)) (c : Assignment 32) :
    (∀ i j : Fin (64+a*4),
      (if i=j then 2*(aesRotSubConstantQubo q c).linear i
       else if i.val<j.val then (aesRotSubConstantQubo q c).pair i j
       else (aesRotSubConstantQubo q c).pair j i).natAbs≤2*b) ∧
    2*(aesRotSubConstantQubo q c).linear
      (aesRotRconByteWires a 0 (auxIndex 16 a w))=2*(b : Int) := by
  have hd (i : Fin (64+a*4)) : ((aesRotSubConstantQubo q c).linear i).natAbs≤b := by
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover a i
    rw [aes_rot_rcon_linear_at_byte,aes_rot_rcon_local_flags_as_output_mask]
    have h := hb (fun j : Fin 8 => c (aesSourceStoredIndex s ⟨7-j.val,by omega⟩)) u u
    simp only [↓reduceIte,Int.natAbs_mul] at h
    change 2*Int.natAbs _≤2*b at h
    omega
  have hp (i j : Fin (64+a*4)) (hij : i.val<j.val) :
      ((aesRotSubConstantQubo q c).pair i j).natAbs≤2*b := by
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover a i
    obtain ⟨t,v,rfl⟩ := aes_rot_rcon_byte_wires_cover a j
    by_cases hst : s=t
    · subst t
      have huv : u≠v := by intro he; subst v; omega
      have hv : u.val≠v.val := fun he => huv (Fin.ext he)
      rw [aes_rot_rcon_pair_at_byte _ _ _ _ _ hij,
        aes_rot_rcon_local_flags_as_output_mask]
      have h := hb (fun j : Fin 8 => c (aesSourceStoredIndex s ⟨7-j.val,by omega⟩)) u v
      simpa only [huv,↓reduceIte,quadraticCrossCoefficient] using h
    · rw [aes_rot_rcon_cross_byte_pair_zero _ _ _ _ hst _ _ hij]
      simp
  have hatt : (aesRotSubConstantQubo q c).linear
      (aesRotRconByteWires a 0 (auxIndex 16 a w))=(b : Int) := by
    rw [aes_rot_rcon_linear_at_byte,aes_rot_rcon_local_flags_as_output_mask]
    exact ha _
  exact coefficient_twice_symmetric_bound_attained (64+a*4) b _ hd hp _ hatt

/-- The full mathematical four-byte RotWord/Rcon construction has sharp symmetric maxQ49. -/
theorem tower_forward4_msb_rot_rcon_twice_symmetric_maximum (c : Assignment 32) :
    (∀ i j : Fin (64+94*4),
      (if i=j then 2*(aesRotSubConstantQubo
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).linear i
       else if i.val<j.val then (aesRotSubConstantQubo
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).pair i j
       else (aesRotSubConstantQubo
          (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).pair j i).natAbs≤98) ∧
    2*(aesRotSubConstantQubo
      (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks))) c).linear
      (aesRotRconByteWires 94 0 82)=98 := by
  exact aes_rot_rcon_word_bound_transport 94 49
    (aesLsbToMsbQubo (termsCompile (towerSourceProgramTerms towerForward4Blocks)))
    (fun f => (tower_forward4_msb_all_output_flip_twice_symmetric_maximum f).1) 66
    (aes_msb_output_flip_private_attained 94
      (termsCompile (towerSourceProgramTerms towerForward4Blocks)) 49 66
      tower_forward4_all_output_flip_diagonal_attained) c

end CryptoQUBO
