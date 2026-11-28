module
public import CryptoQUBO.AesFactoredPairBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile optimizedInverse34SourceQubo

/-- One global private probe activates exactly one block, even with aliased primary wires. -/
theorem qubo_block_auxiliary_one_slice {m a : Nat} (b t : Fin m) (i : Fin a) :
    quboBlockAuxSlice (coefficientOneAssignment (quboBlockAuxIndex b i)) t=
      if t=b then coefficientOneAssignment i else coefficientZeroAssignment a := by
  funext j
  have he : quboBlockAuxIndex t j=quboBlockAuxIndex b i ↔ t=b ∧ j=i :=
    ⟨qubo_block_aux_index_injective t b j i,fun h => by rw [h.1,h.2]⟩
  by_cases ht : t=b
  · subst t
    simp [quboBlockAuxSlice,coefficientOneAssignment,he]
  · simp [quboBlockAuxSlice,coefficientOneAssignment,coefficientZeroAssignment,he,ht]

theorem list_sum_map_add_int {α : Type} (xs : List α) (f g : α → Int) :
    (xs.map (fun x => f x+g x)).sum=(xs.map f).sum+(xs.map g).sum := by
  induction xs with
  | nil => simp
  | cons x xs ih => simp only [List.map_cons,List.sum_cons,ih]; omega

/-- Exact private coefficient ownership for the mathematical block compiler. -/
theorem qubo_block_auxiliary_linear {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) (b : Fin m) (i : Fin a) :
    (quboBlockQubo wire q).linear (auxIndex n (a*m) (quboBlockAuxIndex b i))=
      (q b).linear (auxIndex k a i) := by
  have h1 := qubo_block_qubo_eval wire q (coefficientZeroAssignment n)
    (coefficientOneAssignment (quboBlockAuxIndex b i))
  have h0 := qubo_block_qubo_eval wire q (coefficientZeroAssignment n) (coefficientZeroAssignment (a*m))
  rw [coefficient_one_join_aux,quadratic_coefficient_one_eval] at h1
  rw [coefficient_zero_join,quadratic_coefficient_zero_eval] at h0
  have hz (t : Fin m) :
      (q t).eval (joinAssignment (fun j => coefficientZeroAssignment n (wire t j))
        (quboBlockAuxSlice (coefficientZeroAssignment (a*m)) t))=(q t).constant := by
    change (q t).eval (joinAssignment (coefficientZeroAssignment k) (coefficientZeroAssignment a))=_
    rw [coefficient_zero_join,quadratic_coefficient_zero_eval]
  have ho (t : Fin m) :
      (q t).eval (joinAssignment (fun j => coefficientZeroAssignment n (wire t j))
        (quboBlockAuxSlice (coefficientOneAssignment (quboBlockAuxIndex b i)) t))=
      (q t).constant+(if t=b then (q b).linear (auxIndex k a i) else 0) := by
    rw [qubo_block_auxiliary_one_slice]
    by_cases ht : t=b
    · subst t
      simp only [↓reduceIte]
      change (q b).eval (joinAssignment (coefficientZeroAssignment k) (coefficientOneAssignment i))=_
      rw [coefficient_one_join_aux,quadratic_coefficient_one_eval]
    · simp only [ht,↓reduceIte,Int.add_zero]
      change (q t).eval (joinAssignment (coefficientZeroAssignment k) (coefficientZeroAssignment a))=_
      rw [coefficient_zero_join,quadratic_coefficient_zero_eval]
  simp only [List.map_congr_left (fun t _ => hz t)] at h0
  simp only [List.map_congr_left (fun t _ => ho t)] at h1
  rw [list_sum_map_add_int] at h1
  have hs : ((List.finRange m).map (fun t => if t=b then (q b).linear (auxIndex k a i) else 0)).sum=
      (q b).linear (auxIndex k a i) := by
    simpa only [sumFn,List.ofFn_eq_map] using sumFn_single m b ((q b).linear (auxIndex k a i))
  rw [hs] at h1
  omega

/-- All sixteen byte copies preserve each signed private diagonal exactly. -/
theorem aes_sbox_layer_auxiliary_linear {a : Nat} (q : Quadratic (16+a))
    (b : Fin 16) (i : Fin a) :
    (aesSboxLayerQubo q).linear (auxIndex 256 (a*16) (quboBlockAuxIndex b i))=
      q.linear (auxIndex 16 a i) :=
  qubo_block_auxiliary_linear aesSboxLayerWires (fun _ => q) b i

/-- The actual last round keeps the byte witness private through lifting,
shared composition and existential packing. -/
theorem aes_source_inverse_last_round_byte_private_linear {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) (b : Fin 16) (i : Fin a) :
    (aesSourceInverseLastRoundQubo byte).linear
      (auxIndex 384 (128+(a*16+128))
        (auxIndex 128 (a*16+128) (inputIndex (a*16) 128 (quboBlockAuxIndex b i))))=
      byte.qubo.linear (auxIndex 16 a i) := by
  have h := (existential_primary_coefficient_transport 384 128 (a*16+128)
    (aesSourceInverseLastRoundLogicalQubo byte)).2.1
      (auxIndex 512 (a*16+128) (inputIndex (a*16) 128 (quboBlockAuxIndex b i)))
  rw [reassociate_primary_aux_index] at h
  change (aesSourceInverseLastRoundQubo byte).linear _=_ at h
  rw [h,aesSourceInverseLastRoundLogicalQubo,shared_pair_auxiliary_linear_left,
    aesSourceInverseLastRoundSubLift,qubo_lift_eq_primary_pullback,pullback_primary_auxiliary_linear]
  exact aes_sbox_layer_auxiliary_linear byte.qubo b i

/-- Every byte-private signed value survives the actual last-round member of
all three cipher families, independently of logical-wire sharing. -/
theorem aes_source_inverse_cipher_preserves_last_private_value {keyAux a : Nat}
    (key : AesVariableAuxByteCertificate keyAux) (byte : AesVariableAuxInverseByteCertificate a)
    (size : AesKeySize) (v : Int)
    (h : ∃ j : Fin (128+(a*16+128)),
      (aesSourceInverseLastRoundQubo byte).linear (auxIndex 384 _ j)=v) :
    ∃ j : Fin (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints key byte size)),
      (aesSourceInverseCipherQubo key byte size).linear (auxIndex _ _ j)=v := by
  let r : Fin (aesRoundCount size+1) := ⟨aesRoundCount size,by omega⟩
  have hr : r.val≠0 := by
    change aesRoundCount size≠0
    cases size <;> decide
  have he : aesSourceInverseCipherRoundLocalConstraint byte size r=
      aesSourceInverseLastRoundConstraint byte := by
    simp [aesSourceInverseCipherRoundLocalConstraint,hr,r]
  let P : CompiledConstraint 384 → Prop := fun c =>
    ∃ j : Fin c.auxiliaryCount, c.qubo.linear (auxIndex 384 _ j)=v
  have hl : P (aesSourceInverseLastRoundConstraint byte) := h
  have hc : P (aesSourceInverseCipherRoundLocalConstraint byte size r) := by
    rw [he]; exact hl
  obtain ⟨i,hi⟩ := hc
  have hm : aesSourceInverseCipherRoundConstraint byte size r∈
      aesSourceInverseCipherConstraints key byte size := by
    apply List.mem_append_right
    exact List.mem_ofFn.mpr ⟨r,rfl⟩
  obtain ⟨j,hj⟩ := constraint_family_auxiliary_value_of_mem
    (aesSourceInverseCipherConstraints key byte size)
    (aesSourceInverseCipherRoundConstraint byte size r) hm i
  refine ⟨j,hj.trans ?_⟩
  exact (pullback_primary_auxiliary_linear _ 384 _ (aesCipherRoundWires size r)
    (aesSourceInverseCipherRoundLocalConstraint byte size r).qubo i).trans hi

theorem aes_source_inverse_cipher_byte_private_value {keyAux a : Nat}
    (key : AesVariableAuxByteCertificate keyAux) (byte : AesVariableAuxInverseByteCertificate a)
    (size : AesKeySize) (b : Fin 16) (i : Fin a) :
    ∃ j : Fin (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints key byte size)),
      (aesSourceInverseCipherQubo key byte size).linear (auxIndex _ _ j)=
        byte.qubo.linear (auxIndex 16 a i) := by
  apply aes_source_inverse_cipher_preserves_last_private_value key byte size
  exact ⟨auxIndex 128 (a*16+128) (inputIndex (a*16) 128 (quboBlockAuxIndex b i)),
    aes_source_inverse_last_round_byte_private_linear byte b i⟩

/-- A real attaining diagonal in the selected full cipher for every AES key size.
The full upper bound is a separate merged-incidence obligation. -/
theorem aes_selected_inverse34_flat_cipher_diagonal_234808 (size : AesKeySize) :
    ∃ i : Fin (aesCipherExternalCount size+(aesCipherIntermediateCount size+constraintFamilyAuxiliaryCount
      (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
        optimizedInverse34SelectedByteCertificate size))),
      (optimizedInverse34SelectedCipherQubo size).linear i=234808 := by
  obtain ⟨j,hj⟩ := aes_source_inverse_cipher_byte_private_value
    (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size 0 75
  have hv : optimizedInverse34SelectedByteCertificate.qubo.linear (auxIndex 16 125 75)=234808 :=
    inverse34_source_private_diagonal_attained
  refine ⟨auxIndex _ _ (auxIndex _ _ j),?_⟩
  exact (aes_source_inverse_cipher_flat_private_linear (aesTowerDefaultInverseKeyByteCertificate size)
    optimizedInverse34SelectedByteCertificate size j).trans (hj.trans hv)

end CryptoQUBO
