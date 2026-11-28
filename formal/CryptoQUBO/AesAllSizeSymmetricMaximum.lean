module
public import CryptoQUBO.AesForward0KeyFamilyBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile towerForward0Qubo optimizedInverse34SourceQubo

/-- Combine logical and private coordinate bounds without unfolding the family. -/
theorem quadratic_all_diagonal_bound_from_parts {n a b : Nat} (q : Quadratic (n+a))
    (hl : ∀ i : Fin n, (q.linear (inputIndex n a i)).natAbs≤b)
    (ha : ∀ i : Fin a, (q.linear (auxIndex n a i)).natAbs≤b) :
    ∀ i, (q.linear i).natAbs≤b := Fin.addCases hl ha

/-- Actual selected key schedule: the accepted basis4 bounds cover128/192;
basis0 covers256, including its extra SubWord branch. -/
theorem selected_key_schedule_all_diagonal_bound_14003 (size : AesKeySize) :
    ∀ i, ((constraintFamilyQubo (aesKeyScheduleConstraints
      (aesTowerDefaultInverseKeyByteCertificate size).qubo
      (aesTowerDefaultInverseKeyByteCertificate size).encodes size)).linear i).natAbs≤14003 := by
  by_cases hs : size=.aes128 ∨ size=.aes192
  · intro i
    exact (quadratic_diagonal_bound_of_twice_symmetric_bound _ 49
      (aes_selected_key_schedule_twice_symmetric_maximum size hs).1 i).trans (by decide)
  · have hz : size=.aes256 := by cases size <;> simp_all
    subst size
    let P (key : AesVariableAuxByteCertificate 94) : Prop :=
      ∀ i, ((constraintFamilyQubo (aesKeyScheduleConstraints key.qubo key.encodes .aes256)).linear i).natAbs≤14003
    have hb : P towerForward0VariableByteCertificate := by
      exact quadratic_all_diagonal_bound_from_parts _ (tower_forward0_key_schedule_logical_diagonal_bound .aes256)
        (fun i => (aes_generated_key_schedule_private_diagonal_bound towerForward0VariableByteCertificate
          (fun size k => (tower_forward0_generated_word_coefficient_bounds size k).1) .aes256 i).trans (by decide))
    have he : towerForward0VariableByteCertificate=aesTowerDefaultInverseKeyByteCertificate .aes256 := rfl
    exact (congrArg P he).mp hb

theorem selected_key_schedule_logical_pair_bound_1330 (size : AesKeySize)
    (i j : Fin (aesExpandedWordCount size*32)) (hij : i.val<j.val) :
    ((constraintFamilyQubo (aesKeyScheduleConstraints
      (aesTowerDefaultInverseKeyByteCertificate size).qubo
      (aesTowerDefaultInverseKeyByteCertificate size).encodes size)).pair
      (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330 := by
  by_cases hs : size=.aes128 ∨ size=.aes192
  · exact (quadratic_upper_pair_bound_of_twice_symmetric_bound _ 98
      (aes_selected_key_schedule_twice_symmetric_maximum size hs).1 _ _ hij).trans (by decide)
  · have hz : size=.aes256 := by cases size <;> simp_all
    subst size
    let P (key : AesVariableAuxByteCertificate 94) : Prop :=
      ∀ i j : Fin (aesExpandedWordCount .aes256*32), i.val<j.val →
      ((constraintFamilyQubo (aesKeyScheduleConstraints key.qubo key.encodes .aes256)).pair
        (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330
    have hb : P towerForward0VariableByteCertificate := tower_forward0_key_schedule_logical_pair_bound .aes256
    have he : towerForward0VariableByteCertificate=aesTowerDefaultInverseKeyByteCertificate .aes256 := rfl
    exact ((congrArg P he).mp hb) i j hij

theorem selected_key_schedule_member_pair_bound_1330 (size : AesKeySize) :
    ∀ c∈aesKeyScheduleConstraints (aesTowerDefaultInverseKeyByteCertificate size).qubo
      (aesTowerDefaultInverseKeyByteCertificate size).encodes size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330 := by
  by_cases hs : size=.aes128 ∨ size=.aes192
  · intro c hc i j hij
    exact (selected_key_schedule_member_pair_bound size hs c hc i j hij).trans (by decide)
  · have hz : size=.aes256 := by cases size <;> simp_all
    subst size
    let P (key : AesVariableAuxByteCertificate 94) : Prop :=
      ∀ c∈aesKeyScheduleConstraints key.qubo key.encodes .aes256,
        ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330
    have hb : P towerForward0VariableByteCertificate :=
      aes_generated_key_schedule_member_pair_bound towerForward0VariableByteCertificate
        (fun size k => (tower_forward0_generated_word_coefficient_bounds size k).2) .aes256
    have he : towerForward0VariableByteCertificate=aesTowerDefaultInverseKeyByteCertificate .aes256 := rfl
    exact (congrArg P he).mp hb

theorem selected_cipher_key_diagonal_bound_14004 {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux)
    (size : AesKeySize)
    (v : Fin (aesExpandedWordCount size*32)) :
    let cs := aesCipherKeyConstraints (aesTowerDefaultInverseKeyByteCertificate size).qubo (aesTowerDefaultInverseKeyByteCertificate size).encodes size ++
      aesSourceInverseCipherRoundConstraints byte size
    ((constraintFamilyQubo cs).linear (inputIndex (aesCipherLogicalCount size) (constraintFamilyAuxiliaryCount cs)
      (inputIndex _ (aesCipherStateCount size*128) v))).natAbs≤14004 := by
  let V : Fin (aesCipherLogicalCount size) := inputIndex _ (aesCipherStateCount size*128) v
  let cs := aesCipherKeyConstraints (aesTowerDefaultInverseKeyByteCertificate size).qubo (aesTowerDefaultInverseKeyByteCertificate size).encodes size
  let ds := aesSourceInverseCipherRoundConstraints byte size
  have heq := constraint_family_append_logical_linear cs ds V
  have hw : Function.Injective (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)) := by
    intro i j h
    have hv := congrArg Fin.val h
    change i.val=j.val at hv
    exact Fin.ext hv
  have hk := constraint_family_mapped_logical_linear _ hw
    (aesKeyScheduleConstraints (aesTowerDefaultInverseKeyByteCertificate size).qubo (aesTowerDefaultInverseKeyByteCertificate size).encodes size) v
  have hb : ((constraintFamilyQubo cs).linear (inputIndex (aesCipherLogicalCount size)
      (constraintFamilyAuxiliaryCount cs) V)).natAbs≤14003 :=
    (congrArg Int.natAbs hk).trans_le (selected_key_schedule_all_diagonal_bound_14003 size (inputIndex _ _ v))
  exact (congrArg Int.natAbs heq).trans_le ((Int.natAbs_add_le _ _).trans
    (Nat.add_le_add hb (aes_inverse_round_family_key_diagonal_bound_one byte size v)))

theorem inverse34_all_size_cipher_private_diagonal_bound (size : AesKeySize)
 :
    ∀ i : Fin (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints
      (aesTowerDefaultInverseKeyByteCertificate size) optimizedInverse34SelectedByteCertificate size)),
      ((aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
        optimizedInverse34SelectedByteCertificate size).linear (auxIndex _ _ i)).natAbs≤234808 := by
  apply aes_inverse_cipher_private_diagonal_bound
  · intro i
    have h := selected_key_schedule_all_diagonal_bound_14003 size (auxIndex _ _ i)
    exact h.trans (by decide)
  · exact aes_inverse_cipher_local_all_diagonal_bound optimizedInverse34SelectedByteCertificate
      inverse34_selected_round_diagonal_bounds.2.1 inverse34_selected_round_diagonal_bounds.2.2.2 size

theorem inverse34_all_size_cipher_all_diagonal_bound (size : AesKeySize)
 :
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
      exact (selected_cipher_key_diagonal_bound_14004 optimizedInverse34SelectedByteCertificate size k).trans (by decide)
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
    exact inverse34_all_size_cipher_private_diagonal_bound size u

theorem inverse34_all_size_flat_cipher_all_diagonal_bound (size : AesKeySize)
 :
    ∀ i, ((optimizedInverse34SelectedCipherQubo size).linear i).natAbs≤234808 := by
  apply existential_primary_all_linear_bound
  exact lifted_all_linear_bound (aesCipherFlatLogicalWires size)
    (aes_cipher_flat_logical_wires_bijective size).1
    (aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
      optimizedInverse34SelectedByteCertificate size) 234808
    (inverse34_all_size_cipher_all_diagonal_bound size)
theorem inverse34_all_size_cipher_logical_pair_bound (size : AesKeySize)
 (i j : Fin (aesCipherLogicalCount size)) (hij : i.val<j.val) :
    ((aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
      optimizedInverse34SelectedByteCertificate size).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤442614 := by
  let key := aesTowerDefaultInverseKeyByteCertificate size
  let cs := aesCipherKeyConstraints key.qubo key.encodes size
  let ds := aesSourceInverseCipherRoundConstraints optimizedInverse34SelectedByteCertificate size
  have hk := constraint_family_prefix_logical_pair_bound
    (aesKeyScheduleConstraints key.qubo key.encodes size) 1330
    (selected_key_schedule_logical_pair_bound_1330 size) i j hij
  have hr := inverse34_selected_round_family_logical_pair_bound size i j hij
  have he := constraint_family_append_logical_pair cs ds i j hij
  exact (congrArg Int.natAbs he).trans_le
    ((Int.natAbs_add_le _ _).trans (Nat.add_le_add hk hr))

theorem inverse34_all_size_cipher_member_private_pair_bounds (size : AesKeySize)

    (c : CompiledConstraint (aesCipherLogicalCount size))
    (hc : c∈aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
      optimizedInverse34SelectedByteCertificate size) :
    (∀ i : Fin (aesCipherLogicalCount size), ∀ j : Fin c.auxiliaryCount,
      (c.qubo.pair (inputIndex _ _ i) (auxIndex _ _ j)).natAbs≤441284) ∧
    (∀ i j : Fin c.auxiliaryCount, i.val<j.val →
      (c.qubo.pair (auxIndex _ _ i) (auxIndex _ _ j)).natAbs≤441284) := by
  change c∈aesCipherKeyConstraints (aesTowerDefaultInverseKeyByteCertificate size).qubo
    (aesTowerDefaultInverseKeyByteCertificate size).encodes size ++
      aesSourceInverseCipherRoundConstraints optimizedInverse34SelectedByteCertificate size at hc
  rcases List.mem_append.mp hc with hc | hc
  · obtain ⟨d,hd,rfl⟩ := List.mem_map.mp hc
    apply pullback_compiled_constraint_private_pair_bounds_general
      (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128))
      (by intro i j h; exact Fin.ext (congrArg (fun u : Fin (aesCipherLogicalCount size) => u.val) h)) d 441284
    intro i j hij
    exact (selected_key_schedule_member_pair_bound_1330 size d hd i j hij).trans (by decide)
  · obtain ⟨r,rfl⟩ := List.mem_ofFn.mp hc
    exact pullback_compiled_constraint_private_pair_bounds_general (aesCipherRoundWires size r)
      (aes_cipher_round_wires_injective size r)
      (aesSourceInverseCipherRoundLocalConstraint optimizedInverse34SelectedByteCertificate size r) 441284
      (aes_inverse_cipher_local_all_pair_bound optimizedInverse34SelectedByteCertificate
        inverse34_selected_round_pair_bounds.1 inverse34_selected_round_pair_bounds.2 size r)

theorem inverse34_all_size_cipher_all_pair_bound (size : AesKeySize)
 :
    ∀ i j, i.val<j.val → ((aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
      optimizedInverse34SelectedByteCertificate size).pair i j).natAbs≤442614 := by
  let cs := aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
    optimizedInverse34SelectedByteCertificate size
  have hm := constraint_family_mixed_pair_bound_general cs 441284
    (fun c hc => (inverse34_all_size_cipher_member_private_pair_bounds size c hc).1)
  have ha := constraint_family_auxiliary_pair_bound_general cs 441284
    (fun c hc => (inverse34_all_size_cipher_member_private_pair_bounds size c hc).2)
  intro i j hij
  by_cases hi : i.val<aesCipherLogicalCount size
  · let u : Fin (aesCipherLogicalCount size) := ⟨i.val,hi⟩
    have he : i=inputIndex _ (constraintFamilyAuxiliaryCount cs) u := rfl
    rw [he]
    by_cases hj : j.val<aesCipherLogicalCount size
    · let v : Fin (aesCipherLogicalCount size) := ⟨j.val,hj⟩
      have he' : j=inputIndex _ (constraintFamilyAuxiliaryCount cs) v := rfl
      rw [he']
      exact inverse34_all_size_cipher_logical_pair_bound size u v hij
    · let v : Fin (constraintFamilyAuxiliaryCount cs) := ⟨j.val-aesCipherLogicalCount size,by
        have h:=j.isLt; change j.val<aesCipherLogicalCount size+constraintFamilyAuxiliaryCount cs at h; omega⟩
      have he' : j=auxIndex _ (constraintFamilyAuxiliaryCount cs) v := by
        apply Fin.ext; simp only [auxIndex,v]; omega
      rw [he']
      exact (hm u v).trans (by decide)
  · have hj : ¬j.val<aesCipherLogicalCount size := by omega
    let u : Fin (constraintFamilyAuxiliaryCount cs) := ⟨i.val-aesCipherLogicalCount size,by
      have h:=i.isLt; change i.val<aesCipherLogicalCount size+constraintFamilyAuxiliaryCount cs at h; omega⟩
    let v : Fin (constraintFamilyAuxiliaryCount cs) := ⟨j.val-aesCipherLogicalCount size,by
      have h:=j.isLt; change j.val<aesCipherLogicalCount size+constraintFamilyAuxiliaryCount cs at h; omega⟩
    have he : i=auxIndex _ (constraintFamilyAuxiliaryCount cs) u := by
      apply Fin.ext; simp only [auxIndex,u]; omega
    have he' : j=auxIndex _ (constraintFamilyAuxiliaryCount cs) v := by
      apply Fin.ext; simp only [auxIndex,v]; omega
    rw [he,he']
    exact (ha u v (by change i.val-aesCipherLogicalCount size<j.val-aesCipherLogicalCount size; omega)).trans (by decide)

theorem inverse34_all_size_flat_cipher_all_pair_bound (size : AesKeySize)
 :
    ∀ i j, i.val<j.val → ((optimizedInverse34SelectedCipherQubo size).pair i j).natAbs≤442614 := by
  apply existential_primary_all_pair_bound
  exact lifted_all_pair_bound (aesCipherFlatLogicalWires size)
    (aes_cipher_flat_logical_wires_bijective size).1
    (aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
      optimizedInverse34SelectedByteCertificate size) 442614
    (inverse34_all_size_cipher_all_pair_bound size)

theorem inverse34_all_size_flat_cipher_twice_symmetric_maximum (size : AesKeySize)
 :
    (∀ i j, (if i=j then 2*(optimizedInverse34SelectedCipherQubo size).linear i
      else if i.val<j.val then (optimizedInverse34SelectedCipherQubo size).pair i j
      else (optimizedInverse34SelectedCipherQubo size).pair j i).natAbs≤469616) ∧
    (∃ i, 2*(optimizedInverse34SelectedCipherQubo size).linear i=469616) := by
  obtain ⟨w,hw⟩ := aes_selected_inverse34_flat_cipher_diagonal_234808 size
  have h := coefficient_twice_symmetric_bound_attained _ 234808 (optimizedInverse34SelectedCipherQubo size)
    (inverse34_all_size_flat_cipher_all_diagonal_bound size)
    (fun i j hij => (inverse34_all_size_flat_cipher_all_pair_bound size i j hij).trans (by decide)) w hw
  exact ⟨h.1,⟨w,h.2⟩⟩
end CryptoQUBO
