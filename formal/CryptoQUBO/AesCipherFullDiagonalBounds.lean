module
public import CryptoQUBO.AesCipherStateDiagonalBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile optimizedInverse34SourceQubo

/-- All local round coordinates, including each private coordinate, obey the
proved selected-byte budget; initial AddRoundKey is included. -/
theorem aes_inverse_cipher_local_all_diagonal_bound {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hn : ∀ i, ((aesSourceInverseNormalRoundQubo byte).linear i).natAbs≤234808)
    (hl : ∀ i, ((aesSourceInverseLastRoundQubo byte).linear i).natAbs≤234808)
    (size : AesKeySize) (r : Fin (aesRoundCount size+1)) :
    let c := aesSourceInverseCipherRoundLocalConstraint byte size r
    ∀ i, (c.qubo.linear i).natAbs≤234808 := by
  let P (c : CompiledConstraint 384) : Prop := ∀ i, (c.qubo.linear i).natAbs≤234808
  change P (aesSourceInverseCipherRoundLocalConstraint byte size r)
  by_cases h0 : r.val=0
  · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=aesInitialAddRoundKeyConstraint := by
      simp only [aesSourceInverseCipherRoundLocalConstraint,ite_eq_left h0]
    apply (congrArg P hc).mpr
    intro i
    exact (aes_add_round_key_coefficient_bounds.1 i).trans (by decide)
  · by_cases hlast : r.val=aesRoundCount size
    · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=aesSourceInverseLastRoundConstraint byte := by
        simp only [aesSourceInverseCipherRoundLocalConstraint,ite_eq_right h0,ite_eq_left hlast]
      exact (congrArg P hc).mpr hl
    · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=aesSourceInverseNormalRoundConstraint byte := by
        simp only [aesSourceInverseCipherRoundLocalConstraint,ite_eq_right h0,ite_eq_right hlast]
      exact (congrArg P hc).mpr hn

/-- Every private coordinate has exactly one member owner. Mapping key
constraints and sharing logical ports do not add to its coefficient. -/
theorem aes_inverse_cipher_private_diagonal_bound {ka ba : Nat}
    (key : AesVariableAuxByteCertificate ka) (byte : AesVariableAuxInverseByteCertificate ba)
    (size : AesKeySize)
    (hk : ∀ i : Fin (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints key.qubo key.encodes size)),
      ((constraintFamilyQubo (aesKeyScheduleConstraints key.qubo key.encodes size)).linear
        (auxIndex _ _ i)).natAbs≤234808)
    (hr : ∀ r i, let c := aesSourceInverseCipherRoundLocalConstraint byte size r
      ; (c.qubo.linear i).natAbs≤234808) :
    ∀ i : Fin (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints key byte size)),
      ((aesSourceInverseCipherQubo key byte size).linear (auxIndex _ _ i)).natAbs≤234808 := by
  apply constraint_family_auxiliary_linear_bound_general _ 234808
  intro c hc i
  change c∈aesCipherKeyConstraints key.qubo key.encodes size ++ aesSourceInverseCipherRoundConstraints byte size at hc
  rcases List.mem_append.mp hc with hc | hc
  · obtain ⟨d,hd,rfl⟩ := List.mem_map.mp hc
    apply pullback_compiled_constraint_auxiliary_bound_general
      (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)) d 234808 _ i
    intro u
    obtain ⟨j,hj⟩ := constraint_family_auxiliary_value_of_mem
      (aesKeyScheduleConstraints key.qubo key.encodes size) d hd u
    exact (congrArg Int.natAbs hj.symm).trans_le (hk j)
  · obtain ⟨r,rfl⟩ := List.mem_ofFn.mp hc
    exact pullback_compiled_constraint_auxiliary_bound_general (aesCipherRoundWires size r)
      (aesSourceInverseCipherRoundLocalConstraint byte size r) 234808
      (fun j => hr r (auxIndex 384 _ j)) i

theorem inverse34_selected_cipher_private_diagonal_bound (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    ∀ i : Fin (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints
      (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size)),
      ((aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
        optimizedInverse34SelectedByteCertificate size).linear (auxIndex _ _ i)).natAbs≤234808 := by
  apply aes_inverse_cipher_private_diagonal_bound
  · intro i
    have h := quadratic_diagonal_bound_of_twice_symmetric_bound _ 49
      (aes_selected_key_schedule_twice_symmetric_maximum size hs).1 (auxIndex _ _ i)
    exact h.trans (by decide)
  · exact aes_inverse_cipher_local_all_diagonal_bound optimizedInverse34SelectedByteCertificate
      inverse34_selected_round_diagonal_bounds.2.1 inverse34_selected_round_diagonal_bounds.2.2.2 size

/-- Logical key, state and private ownership cover every coordinate. -/
theorem inverse34_selected_cipher_all_diagonal_bound (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    ∀ i, ((aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
      optimizedInverse34SelectedByteCertificate size).linear i).natAbs≤234808 := by
  intro i
  let a := constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints
    (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size)
  by_cases hi : i.val<aesCipherLogicalCount size
  · let v : Fin (aesCipherLogicalCount size) := ⟨i.val,hi⟩
    have he : i=inputIndex (aesCipherLogicalCount size) a v := rfl
    rw [he]
    by_cases hv : v.val<aesExpandedWordCount size*32
    · let k : Fin (aesExpandedWordCount size*32) := ⟨v.val,hv⟩
      have hk : v=inputIndex _ (aesCipherStateCount size*128) k := rfl
      rw [hk]
      exact (aes_selected_cipher_key_diagonal_bound_31 optimizedInverse34SelectedByteCertificate size hs k).trans (by decide)
    · let s : Fin (aesCipherStateCount size*128) := ⟨v.val-aesExpandedWordCount size*32,by
        have h:=v.isLt; unfold aesCipherLogicalCount at h; omega⟩
      have hstate : v=auxIndex (aesExpandedWordCount size*32) _ s := by
        apply Fin.ext; simp only [auxIndex,s]; omega
      rw [hstate]
      exact (inverse34_cipher_state_diagonal_bound (aesTowerDefaultInverseKeyByteCertificate size) size s).trans (by decide)
  · let u : Fin a := ⟨i.val-aesCipherLogicalCount size,by have h:=i.isLt; change i.val<aesCipherLogicalCount size+a at h; omega⟩
    have he : i=auxIndex (aesCipherLogicalCount size) a u := by
      apply Fin.ext; simp only [auxIndex,u]; omega
    rw [he]
    exact inverse34_selected_cipher_private_diagonal_bound size hs u

/-- The final flat permutation is injective; existential packing preserves
coefficients. The bound is therefore on the actual named cipher polynomial. -/
theorem inverse34_selected_flat_cipher_all_diagonal_bound (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    ∀ i, ((optimizedInverse34SelectedCipherQubo size).linear i).natAbs≤234808 := by
  apply existential_primary_all_linear_bound
  exact lifted_all_linear_bound (aesCipherFlatLogicalWires size)
    (aes_cipher_flat_logical_wires_bijective size).1
    (aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
      optimizedInverse34SelectedByteCertificate size) 234808
    (inverse34_selected_cipher_all_diagonal_bound size hs)
/-- Exact diagonal maximum: the global upper bound and an accepted actual
attaining coordinate. This does not assert a bound on off-diagonal pairs. -/
theorem inverse34_selected_flat_cipher_diagonal_maximum (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    (∀ i, ((optimizedInverse34SelectedCipherQubo size).linear i).natAbs≤234808) ∧
    (∃ i, (optimizedInverse34SelectedCipherQubo size).linear i=234808) :=
  ⟨inverse34_selected_flat_cipher_all_diagonal_bound size hs,
    aes_selected_inverse34_flat_cipher_diagonal_234808 size⟩
end CryptoQUBO
