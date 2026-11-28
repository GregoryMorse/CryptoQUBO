module
public import CryptoQUBO.AesKeySchedulePrivatePairBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

/-- The two existing lifting APIs implement the identical polynomial construction. -/
theorem qubo_lift_eq_primary_pullback {n k a : Nat} (w : Fin k → Fin n)
    (q : Quadratic (k+a)) : quboLiftQubo w q = pullbackPrimaryQubo n k a w q := rfl

theorem shared_pair_constant {n a b : Nat} (p : Quadratic (n+a)) (q : Quadratic (n+b)) :
    (quboSharedPair p q).constant=p.constant+q.constant := by
  have h := qubo_shared_pair_eval p q (coefficientZeroAssignment n)
    (coefficientZeroAssignment a) (coefficientZeroAssignment b)
  rw [coefficient_zero_join,coefficient_zero_join,coefficient_zero_join,coefficient_zero_join,
    quadratic_coefficient_zero_eval,quadratic_coefficient_zero_eval,quadratic_coefficient_zero_eval] at h
  exact h

theorem shared_pair_logical_linear {n a b : Nat} (p : Quadratic (n+a))
    (q : Quadratic (n+b)) (i : Fin n) :
    (quboSharedPair p q).linear (inputIndex n (a+b) i)=
      p.linear (inputIndex n a i)+q.linear (inputIndex n b i) := by
  have h := qubo_shared_pair_eval p q (coefficientOneAssignment i)
    (coefficientZeroAssignment a) (coefficientZeroAssignment b)
  rw [coefficient_zero_join,coefficient_one_join_input,coefficient_one_join_input,
    coefficient_one_join_input,quadratic_coefficient_one_eval,quadratic_coefficient_one_eval,
    quadratic_coefficient_one_eval,shared_pair_constant] at h
  omega

theorem shared_pair_logical_pair {n a b : Nat} (p : Quadratic (n+a))
    (q : Quadratic (n+b)) (i j : Fin n) (hij : i.val<j.val) :
    (quboSharedPair p q).pair (inputIndex n (a+b) i) (inputIndex n (a+b) j)=
      p.pair (inputIndex n a i) (inputIndex n a j)+
      q.pair (inputIndex n b i) (inputIndex n b j) := by
  have h := qubo_shared_pair_eval p q (coefficientTwoAssignment i j)
    (coefficientZeroAssignment a) (coefficientZeroAssignment b)
  rw [coefficient_zero_join,coefficient_two_join_input,coefficient_two_join_input,
    coefficient_two_join_input,quadratic_coefficient_two_eval (quboSharedPair p q) (inputIndex n (a+b) i) (inputIndex n (a+b) j) hij,
    quadratic_coefficient_two_eval p (inputIndex n a i) (inputIndex n a j) hij,
    quadratic_coefficient_two_eval q (inputIndex n b i) (inputIndex n b j) hij,
    shared_pair_constant,shared_pair_logical_linear,shared_pair_logical_linear] at h
  omega

theorem shared_pair_auxiliary_linear_left {n a b : Nat} (p : Quadratic (n+a))
    (q : Quadratic (n+b)) (i : Fin a) :
    (quboSharedPair p q).linear (auxIndex n (a+b) (inputIndex a b i))=
      p.linear (auxIndex n a i) := by
  have h := qubo_shared_pair_eval p q (coefficientZeroAssignment n)
    (coefficientOneAssignment i) (coefficientZeroAssignment b)
  rw [coefficient_one_join_input,coefficient_one_join_aux,coefficient_one_join_aux,
    coefficient_zero_join,quadratic_coefficient_one_eval,quadratic_coefficient_one_eval,
    quadratic_coefficient_zero_eval,shared_pair_constant] at h
  omega

theorem shared_pair_auxiliary_linear_right {n a b : Nat} (p : Quadratic (n+a))
    (q : Quadratic (n+b)) (i : Fin b) :
    (quboSharedPair p q).linear (auxIndex n (a+b) (auxIndex a b i))=
      q.linear (auxIndex n b i) := by
  have h := qubo_shared_pair_eval p q (coefficientZeroAssignment n)
    (coefficientZeroAssignment a) (coefficientOneAssignment i)
  rw [coefficient_one_join_aux,coefficient_one_join_aux,coefficient_one_join_aux,
    coefficient_zero_join,quadratic_coefficient_one_eval,quadratic_coefficient_zero_eval,
    quadratic_coefficient_one_eval,shared_pair_constant] at h
  omega

theorem aes_key_word_temp_wire_value (i : Fin 64) :
    (aesKeyWordTempWires i).val=if i.val<32 then i.val else i.val+64 := by
  simp only [aesKeyWordTempWires]
  split
  · rfl
  · next h =>
    simp only [auxIndex]
    omega

theorem aes_key_word_xor_wire_value (i : Fin 96) :
    (aesKeyWordXorWires i).val=if i.val<32 then 32+i.val
      else if i.val<64 then 64+i.val else i.val := by
  simp only [aesKeyWordXorWires]
  split
  · rfl
  · split <;> simp only [inputIndex,auxIndex]
    · next h h' => omega
    · next h h' => omega

theorem aes_key_word_temp_wires_injective : Function.Injective aesKeyWordTempWires := by
  intro i j h
  have hv := congrArg Fin.val h
  rw [aes_key_word_temp_wire_value,aes_key_word_temp_wire_value] at hv
  have hi := i.isLt
  have hj := j.isLt
  apply Fin.ext
  split_ifs at hv <;> omega

theorem aes_key_word_xor_wires_injective : Function.Injective aesKeyWordXorWires := by
  intro i j h
  have hv := congrArg Fin.val h
  rw [aes_key_word_xor_wire_value,aes_key_word_xor_wire_value] at hv
  have hi := i.isLt
  have hj := j.isLt
  apply Fin.ext
  split_ifs at hv <;> omega

def aesKeyWordBlockWire (block : Fin 4) (i : Fin 32) : Fin 128 :=
  ⟨block.val*32+i.val,by have hb := block.isLt; have hi := i.isLt; omega⟩

theorem aes_key_word_temp_wire_blocks (i : Fin 32) :
    aesKeyWordTempWires (inputIndex 32 32 i)=aesKeyWordBlockWire 0 i ∧
    aesKeyWordTempWires (auxIndex 32 32 i)=aesKeyWordBlockWire 3 i := by
  have hi := i.isLt
  have h32 : ¬32+i.val<32 := by omega
  constructor <;> apply Fin.ext <;>
    simp [aesKeyWordTempWires,inputIndex,auxIndex,aesKeyWordBlockWire,hi,h32]

theorem aes_key_word_xor_wire_blocks (i : Fin 32) :
    aesKeyWordXorWires (inputIndex 64 32 (inputIndex 32 32 i))=aesKeyWordBlockWire 1 i ∧
    aesKeyWordXorWires (inputIndex 64 32 (auxIndex 32 32 i))=aesKeyWordBlockWire 3 i ∧
    aesKeyWordXorWires (auxIndex 64 32 i)=aesKeyWordBlockWire 2 i := by
  have hi := i.isLt
  have h32 : ¬32+i.val<32 := by omega
  have h64 : 32+i.val<64 := by omega
  have h64' : ¬64+i.val<64 := by omega
  have h32' : ¬64+i.val<32 := by omega
  constructor
  · apply Fin.ext
    simp [aesKeyWordXorWires,inputIndex,auxIndex,aesKeyWordBlockWire,hi]
  · constructor <;> apply Fin.ext <;>
      simp [aesKeyWordXorWires,inputIndex,auxIndex,aesKeyWordBlockWire,h32,h64,h64',h32']

theorem aes_key_word_previous_outside_xor (i : Fin 32) :
    ¬∃ u, aesKeyWordXorWires u=aesKeyWordBlockWire 0 i := by
  rintro ⟨u,hu⟩
  have hv := congrArg Fin.val hu
  rw [aes_key_word_xor_wire_value] at hv
  have hi := i.isLt
  simp only [aesKeyWordBlockWire] at hv
  split_ifs at hv <;> omega

theorem aes_key_word_base_output_outside_temp (i : Fin 32) :
    (¬∃ u, aesKeyWordTempWires u=aesKeyWordBlockWire 1 i) ∧
    (¬∃ u, aesKeyWordTempWires u=aesKeyWordBlockWire 2 i) := by
  have hi := i.isLt
  constructor <;> rintro ⟨u,hu⟩ <;>
    have hv := congrArg Fin.val hu
  all_goals
    rw [aes_key_word_temp_wire_value] at hv
    have hu := u.isLt
    simp only [aesKeyWordBlockWire] at hv
    split_ifs at hv <;> omega

/-- The previous-word diagonal comes only from the word-byte polynomial. -/
theorem aes_key_word_core_previous_diagonal {a : Nat} (q : Quadratic (64+a)) (i : Fin 32) :
    (aesKeyWordCoreQubo q).linear (inputIndex 128 (a+32) (aesKeyWordBlockWire 0 i))=
      q.linear (inputIndex 64 a (inputIndex 32 32 i)) := by
  rw [aesKeyWordCoreQubo,shared_pair_logical_linear,qubo_lift_eq_primary_pullback,
    qubo_lift_eq_primary_pullback,pullback_primary_linear_outside_image _ _ _ _ _ _
      (aes_key_word_previous_outside_xor i)]
  rw [←(aes_key_word_temp_wire_blocks i).1,
    pullback_primary_linear_at_injective _ _ _ _ aes_key_word_temp_wires_injective]
  omega

/-- Base and output diagonals are exactly1 from the actual word-XOR gadget. -/
theorem aes_key_word_core_base_output_diagonal {a : Nat} (q : Quadratic (64+a)) (i : Fin 32) :
    (aesKeyWordCoreQubo q).linear (inputIndex 128 (a+32) (aesKeyWordBlockWire 1 i))=1 ∧
    (aesKeyWordCoreQubo q).linear (inputIndex 128 (a+32) (aesKeyWordBlockWire 2 i))=1 := by
  have hi := i.isLt
  constructor
  · rw [aesKeyWordCoreQubo,shared_pair_logical_linear,qubo_lift_eq_primary_pullback,
      qubo_lift_eq_primary_pullback,pullback_primary_linear_outside_image _ _ _ _ _ _
        (aes_key_word_base_output_outside_temp i).1]
    rw [←(aes_key_word_xor_wire_blocks i).1,
      pullback_primary_linear_at_injective _ _ _ _ aes_key_word_xor_wires_injective,
      aes_word_xor_linear_coefficient_layout]
    simp only [inputIndex]
    split_ifs <;> omega
  · rw [aesKeyWordCoreQubo,shared_pair_logical_linear,qubo_lift_eq_primary_pullback,
      qubo_lift_eq_primary_pullback,pullback_primary_linear_outside_image _ _ _ _ _ _
        (aes_key_word_base_output_outside_temp i).2]
    rw [←(aes_key_word_xor_wire_blocks i).2.2,
      pullback_primary_linear_at_injective _ _ _ _ aes_key_word_xor_wires_injective,
      aes_word_xor_linear_coefficient_layout]
    simp only [inputIndex,auxIndex]
    split_ifs <;> omega

/-- Shared temporary diagonals ADD: the byte-output coefficient plus1. -/
theorem aes_key_word_core_temporary_diagonal {a : Nat} (q : Quadratic (64+a)) (i : Fin 32) :
    (aesKeyWordCoreQubo q).linear (inputIndex 128 (a+32) (aesKeyWordBlockWire 3 i))=
      q.linear (inputIndex 64 a (auxIndex 32 32 i))+1 := by
  have hi := i.isLt
  rw [aesKeyWordCoreQubo,shared_pair_logical_linear,qubo_lift_eq_primary_pullback,
    qubo_lift_eq_primary_pullback]
  have hp := pullback_primary_linear_at_injective 128 64 a aesKeyWordTempWires
    aes_key_word_temp_wires_injective q (auxIndex 32 32 i)
  rw [(aes_key_word_temp_wire_blocks i).2] at hp
  rw [hp,←(aes_key_word_xor_wire_blocks i).2.1,
    pullback_primary_linear_at_injective _ _ _ _ aes_key_word_xor_wires_injective,
    aes_word_xor_linear_coefficient_layout]
  simp only [inputIndex,auxIndex]
  split_ifs <;> omega

theorem aes_key_word_core_byte_auxiliary_diagonal {a : Nat} (q : Quadratic (64+a)) (i : Fin a) :
    (aesKeyWordCoreQubo q).linear (auxIndex 128 (a+32) (inputIndex a 32 i))=
      q.linear (auxIndex 64 a i) := by
  rw [aesKeyWordCoreQubo,shared_pair_auxiliary_linear_left,qubo_lift_eq_primary_pullback,
    pullback_primary_auxiliary_linear]

theorem aes_key_word_core_xor_auxiliary_diagonal {a : Nat} (q : Quadratic (64+a)) (i : Fin 32) :
    (aesKeyWordCoreQubo q).linear (auxIndex 128 (a+32) (auxIndex a 32 i))=4 := by
  rw [aesKeyWordCoreQubo,shared_pair_auxiliary_linear_right,qubo_lift_eq_primary_pullback,
    pullback_primary_auxiliary_linear,aes_word_xor_linear_coefficient_layout]
  simp only [auxIndex]
  split_ifs <;> omega


theorem reassociate_primary_aux_index (n k m : Nat) (i : Fin m) :
    reassociatePrimaryWires n k m (auxIndex (n+k) m i)=
      auxIndex n (k+m) (auxIndex k m i) := by
  apply Fin.ext
  simp only [reassociatePrimaryWires,auxIndex]
  omega

/-- Reclassifying logical temporary bits as auxiliaries preserves their numeric positions. -/
theorem existential_primary_coefficient_transport (n k m : Nat) (q : Quadratic ((n+k)+m)) :
    (existentialPrimaryQubo n k m q).constant=q.constant ∧
    (∀ i, (existentialPrimaryQubo n k m q).linear (reassociatePrimaryWires n k m i)=q.linear i) ∧
    (∀ i j, i.val<j.val →
      (existentialPrimaryQubo n k m q).pair
        (reassociatePrimaryWires n k m i) (reassociatePrimaryWires n k m j)=q.pair i j) := by
  have he (z : Assignment (n+(k+m))) :
      (existentialPrimaryQubo n k m q).eval z=
        q.eval (fun i => z (reassociatePrimaryWires n k m i)) := by
    rw [existentialPrimaryQubo,termsCompile_correct,reindex_terms_eval,quadratic_term_list_eval]
  have hinj : Function.Injective (reassociatePrimaryWires n k m) := by
    intro i j h
    apply Fin.ext
    exact congrArg (fun u : Fin (n+(k+m)) => u.val) h
  have hc := he (coefficientZeroAssignment _)
  change (existentialPrimaryQubo n k m q).eval (coefficientZeroAssignment _)=
    q.eval (coefficientZeroAssignment _) at hc
  rw [quadratic_coefficient_zero_eval,quadratic_coefficient_zero_eval] at hc
  have hl (i : Fin ((n+k)+m)) :
      (existentialPrimaryQubo n k m q).linear (reassociatePrimaryWires n k m i)=q.linear i := by
    have ha : (fun u => coefficientOneAssignment (reassociatePrimaryWires n k m i)
        (reassociatePrimaryWires n k m u))=coefficientOneAssignment i := by
      funext u; simp only [coefficientOneAssignment,hinj.eq_iff]
    have h := he (coefficientOneAssignment (reassociatePrimaryWires n k m i))
    rw [ha,quadratic_coefficient_one_eval,quadratic_coefficient_one_eval,hc] at h
    omega
  refine ⟨hc,hl,?_⟩
  intro i j hij
  have ha : (fun u => coefficientTwoAssignment (reassociatePrimaryWires n k m i)
      (reassociatePrimaryWires n k m j) (reassociatePrimaryWires n k m u))=
      coefficientTwoAssignment i j := by
    funext u; simp only [coefficientTwoAssignment,hinj.eq_iff]
  have h := he (coefficientTwoAssignment (reassociatePrimaryWires n k m i)
    (reassociatePrimaryWires n k m j))
  rw [ha,quadratic_coefficient_two_eval _ _ _ hij] at h
  rw [quadratic_coefficient_two_eval _ _ _ (show (reassociatePrimaryWires n k m i).val<
    (reassociatePrimaryWires n k m j).val from hij),hc,hl i,hl j] at h
  omega

theorem aes_key_word_flat_logical_diagonal_transport {a : Nat} (q : Quadratic (64+a))
    (i : Fin 96) :
    (aesKeyWordFlatQubo q).linear (inputIndex 96 (32+(a+32)) i)=
      (aesKeyWordCoreQubo q).linear (inputIndex 128 (a+32) (inputIndex 96 32 i)) := by
  exact (existential_primary_coefficient_transport 96 32 (a+32) (aesKeyWordCoreQubo q)).2.1
    (inputIndex 128 (a+32) (inputIndex 96 32 i))

theorem aes_key_word_flat_temporary_diagonal {a : Nat} (q : Quadratic (64+a)) (i : Fin 32) :
    (aesKeyWordFlatQubo q).linear (auxIndex 96 (32+(a+32)) (inputIndex 32 (a+32) i))=
      q.linear (inputIndex 64 a (auxIndex 32 32 i))+1 := by
  have h := (existential_primary_coefficient_transport 96 32 (a+32) (aesKeyWordCoreQubo q)).2.1
    (inputIndex 128 (a+32) (aesKeyWordBlockWire 3 i))
  rw [aes_key_word_core_temporary_diagonal] at h
  exact h

theorem aes_key_word_flat_byte_auxiliary_diagonal {a : Nat} (q : Quadratic (64+a)) (i : Fin a) :
    (aesKeyWordFlatQubo q).linear
      (auxIndex 96 (32+(a+32)) (auxIndex 32 (a+32) (inputIndex a 32 i)))=
      q.linear (auxIndex 64 a i) := by
  have h := (existential_primary_coefficient_transport 96 32 (a+32) (aesKeyWordCoreQubo q)).2.1
    (auxIndex 128 (a+32) (inputIndex a 32 i))
  rw [aes_key_word_core_byte_auxiliary_diagonal,reassociate_primary_aux_index] at h
  exact h

theorem aes_key_word_flat_xor_auxiliary_diagonal {a : Nat} (q : Quadratic (64+a)) (i : Fin 32) :
    (aesKeyWordFlatQubo q).linear
      (auxIndex 96 (32+(a+32)) (auxIndex 32 (a+32) (auxIndex a 32 i)))=4 := by
  have h := (existential_primary_coefficient_transport 96 32 (a+32) (aesKeyWordCoreQubo q)).2.1
    (auxIndex 128 (a+32) (auxIndex a 32 i))
  rw [aes_key_word_core_xor_auxiliary_diagonal,reassociate_primary_aux_index] at h
  exact h


/-- Two distinct temporary bits have no pair interaction in the word-XOR component. -/
theorem aes_word_xor_temporary_pair_zero (i j : Fin 32) (hij : i.val<j.val) :
    aesWordXorQubo.pair (inputIndex 96 32 (inputIndex 64 32 (auxIndex 32 32 i)))
      (inputIndex 96 32 (inputIndex 64 32 (auxIndex 32 32 j)))=0 := by
  have hi := i.isLt
  have hj := j.isLt
  rw [aes_word_xor_pair_coefficient_layout]
  simp only [inputIndex,auxIndex]
  have hmodi : (32+i.val)%32=i.val := by omega
  have hmodj : (32+j.val)%32=j.val := by omega
  have hne : i.val ≠ j.val := by omega
  simp only [hmodi,hmodj,hne,and_false,↓reduceIte]

/-- Shared temporary pairs are not doubled: only the word-byte polynomial contributes. -/
theorem aes_key_word_core_temporary_pair {a : Nat} (q : Quadratic (64+a))
    (i j : Fin 32) (hij : i.val<j.val) :
    (aesKeyWordCoreQubo q).pair (inputIndex 128 (a+32) (aesKeyWordBlockWire 3 i))
      (inputIndex 128 (a+32) (aesKeyWordBlockWire 3 j))=
      q.pair (inputIndex 64 a (auxIndex 32 32 i))
        (inputIndex 64 a (auxIndex 32 32 j)) := by
  have hglobal : (aesKeyWordBlockWire 3 i).val<(aesKeyWordBlockWire 3 j).val := by
    simp only [aesKeyWordBlockWire]; omega
  rw [aesKeyWordCoreQubo,shared_pair_logical_pair _ _ _ _ hglobal,
    qubo_lift_eq_primary_pullback,qubo_lift_eq_primary_pullback]
  have hp := pullback_primary_pair_at_injective 128 64 a aesKeyWordTempWires
    aes_key_word_temp_wires_injective q (auxIndex 32 32 i) (auxIndex 32 32 j)
    (by rw [(aes_key_word_temp_wire_blocks i).2,(aes_key_word_temp_wire_blocks j).2]; exact hglobal)
  rw [(aes_key_word_temp_wire_blocks i).2,(aes_key_word_temp_wire_blocks j).2] at hp
  have hx := pullback_primary_pair_at_injective 128 96 32 aesKeyWordXorWires
    aes_key_word_xor_wires_injective aesWordXorQubo
    (inputIndex 64 32 (auxIndex 32 32 i)) (inputIndex 64 32 (auxIndex 32 32 j))
    (by rw [(aes_key_word_xor_wire_blocks i).2.1,(aes_key_word_xor_wire_blocks j).2.1]; exact hglobal)
  rw [(aes_key_word_xor_wire_blocks i).2.1,(aes_key_word_xor_wire_blocks j).2.1] at hx
  rw [hp,hx]
  have ho : (inputIndex 64 a (auxIndex 32 32 i)).val<
      (inputIndex 64 a (auxIndex 32 32 j)).val := by simp only [inputIndex,auxIndex]; omega
  have hxorder : (inputIndex 96 32 (inputIndex 64 32 (auxIndex 32 32 i))).val<
      (inputIndex 96 32 (inputIndex 64 32 (auxIndex 32 32 j))).val := by
    simp only [inputIndex,auxIndex]; omega
  simp only [quadraticCrossCoefficient,ho,hxorder,↓reduceIte]
  rw [aes_word_xor_temporary_pair_zero _ _ hij,Int.add_zero]

end CryptoQUBO
