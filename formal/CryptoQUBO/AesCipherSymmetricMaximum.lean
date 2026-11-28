module
public import CryptoQUBO.AesCipherRoundPairOwnership
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile optimizedInverse34SourceQubo

/-- Prefix reindexing preserves the complete family's logical pair bound.
Pairs with either endpoint outside the prefix vanish. -/
theorem constraint_family_prefix_logical_pair_bound {k n : Nat}
    (cs : List (CompiledConstraint k)) (B : Nat)
    (hb : ∀ i j : Fin k, i.val<j.val →
      ((constraintFamilyQubo cs).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤B)
    (i j : Fin (k+n)) (hij : i.val<j.val) :
    ((constraintFamilyQubo (cs.map (pullbackCompiledConstraint (inputIndex k n)))).pair
      (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤B := by
  have hw : Function.Injective (inputIndex k n) := by
    intro u v h; exact Fin.ext (congrArg (fun u : Fin (k+n) => u.val) h)
  rw [constraint_family_logical_pair_sum _ _ _ hij]
  simp only [List.map_map,Function.comp_def]
  by_cases hj : j.val<k
  · have hi : i.val<k := by omega
    let u : Fin k := ⟨i.val,hi⟩
    let v : Fin k := ⟨j.val,hj⟩
    have hu : i=inputIndex k n u := rfl
    have hv : j=inputIndex k n v := rfl
    have huv : u.val<v.val := hij
    have he (c : CompiledConstraint k) :
        (pullbackCompiledConstraint (inputIndex k n) c).qubo.pair
          (inputIndex (k+n) c.auxiliaryCount i) (inputIndex (k+n) c.auxiliaryCount j)=
        c.qubo.pair (inputIndex k c.auxiliaryCount u) (inputIndex k c.auxiliaryCount v) := by
      have h := pullback_primary_pair_at_injective (k+n) k c.auxiliaryCount (inputIndex k n) hw c.qubo u v huv
      rw [←hu,←hv] at h
      exact h.trans (ite_eq_left huv)
    have hm := List.map_congr_left (l:=cs) (fun c _ => he c)
    have hsum := congrArg List.sum hm
    have ht := constraint_family_logical_pair_sum cs u v huv
    exact (congrArg Int.natAbs (hsum.trans ht.symm)).trans_le (hb u v huv)
  · have he (c : CompiledConstraint k) :
        (pullbackCompiledConstraint (inputIndex k n) c).qubo.pair
          (inputIndex (k+n) c.auxiliaryCount i) (inputIndex (k+n) c.auxiliaryCount j)=0 := by
      apply pullback_primary_pair_outside_right _ _ _ _ _ _ _ hij
      rintro ⟨u,h⟩
      have hv := congrArg Fin.val h
      have hu := u.isLt
      change u.val=j.val at hv
      omega
    have hz : (cs.map (fun c => (pullbackCompiledConstraint (inputIndex k n) c).qubo.pair
        (inputIndex (k+n) c.auxiliaryCount i) (inputIndex (k+n) c.auxiliaryCount j))).sum=0 := by
      apply List.sum_eq_zero
      intro z hz
      obtain ⟨c,_,rfl⟩ := List.mem_map.mp hz
      exact he c
    exact (congrArg Int.natAbs hz).trans_le (Nat.zero_le _)

theorem constraint_family_append_logical_pair {n : Nat}
    (cs ds : List (CompiledConstraint n)) (i j : Fin n) (hij : i.val<j.val) :
    (constraintFamilyQubo (cs++ds)).pair (inputIndex _ _ i) (inputIndex _ _ j)=
      (constraintFamilyQubo cs).pair (inputIndex _ _ i) (inputIndex _ _ j)+
      (constraintFamilyQubo ds).pair (inputIndex _ _ i) (inputIndex _ _ j) := by
  rw [constraint_family_logical_pair_sum _ _ _ hij,constraint_family_logical_pair_sum _ _ _ hij,
    constraint_family_logical_pair_sum _ _ _ hij,List.map_append,List.sum_append]

/-- Every source key constraint inherits the accepted generated-word pair
bound; the exact selected byte equality transfers the whole dependent property. -/
theorem selected_key_schedule_member_pair_bound (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    ∀ c∈aesKeyScheduleConstraints (aesTowerDefaultInverseKeyByteCertificate size).qubo
      (aesTowerDefaultInverseKeyByteCertificate size).encodes size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤98 := by
  let P (key : AesVariableAuxByteCertificate 94) : Prop :=
    ∀ c∈aesKeyScheduleConstraints key.qubo key.encodes size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤98
  let key : AesVariableAuxByteCertificate 94 := towerForward4VariableByteCertificate
  have hp : P key := by
    intro c hc i j hij
    obtain ⟨e,_,rfl⟩ := List.mem_map.mp hc
    exact lifted_all_pair_bound (aesKeyScheduleWordWires size e)
      (aes_key_schedule_word_wires_injective size e)
      (aesKeyGeneratedWordConstraint key.qubo key.encodes size (aesSourceKeyGroupIndex size e)).qubo 98
      (tower_forward4_generated_pair_bound key.encodes size hs (aesSourceKeyGroupIndex size e)) i j hij
  have he : key=aesTowerDefaultInverseKeyByteCertificate size := by
    rcases hs with rfl | rfl <;> rfl
  exact (congrArg P he).mp hp

theorem inverse34_selected_cipher_logical_pair_bound (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) (i j : Fin (aesCipherLogicalCount size)) (hij : i.val<j.val) :
    ((aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
      optimizedInverse34SelectedByteCertificate size).pair (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤441382 := by
  let key := aesTowerDefaultInverseKeyByteCertificate size
  let cs := aesCipherKeyConstraints key.qubo key.encodes size
  let ds := aesSourceInverseCipherRoundConstraints optimizedInverse34SelectedByteCertificate size
  have hk := constraint_family_prefix_logical_pair_bound
    (aesKeyScheduleConstraints key.qubo key.encodes size) 98
    (fun u v huv => quadratic_upper_pair_bound_of_twice_symmetric_bound _ 98
      (aes_selected_key_schedule_twice_symmetric_maximum size hs).1 _ _ huv) i j hij
  have hr := inverse34_selected_round_family_logical_pair_bound size i j hij
  have he := constraint_family_append_logical_pair cs ds i j hij
  exact (congrArg Int.natAbs he).trans_le
    ((Int.natAbs_add_le _ _).trans (Nat.add_le_add hk hr))

/-- Every member's private pairs obey a component bound. This includes
logical/private pairs outside a mapped component's logical image, which are0. -/
theorem inverse34_selected_cipher_member_private_pair_bounds (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192)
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
    exact (selected_key_schedule_member_pair_bound size hs d hd i j hij).trans (by decide)
  · obtain ⟨r,rfl⟩ := List.mem_ofFn.mp hc
    exact pullback_compiled_constraint_private_pair_bounds_general (aesCipherRoundWires size r)
      (aes_cipher_round_wires_injective size r)
      (aesSourceInverseCipherRoundLocalConstraint optimizedInverse34SelectedByteCertificate size r) 441284
      (aes_inverse_cipher_local_all_pair_bound optimizedInverse34SelectedByteCertificate
        inverse34_selected_round_pair_bounds.1 inverse34_selected_round_pair_bounds.2 size r)

/-- Logical pairs add the small key budget; pairs involving a private wire
copy their owner, while pairs between different private owners vanish. -/
theorem inverse34_selected_cipher_all_pair_bound (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    ∀ i j, i.val<j.val → ((aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
      optimizedInverse34SelectedByteCertificate size).pair i j).natAbs≤441382 := by
  let cs := aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
    optimizedInverse34SelectedByteCertificate size
  have hm := constraint_family_mixed_pair_bound_general cs 441284
    (fun c hc => (inverse34_selected_cipher_member_private_pair_bounds size hs c hc).1)
  have ha := constraint_family_auxiliary_pair_bound_general cs 441284
    (fun c hc => (inverse34_selected_cipher_member_private_pair_bounds size hs c hc).2)
  intro i j hij
  by_cases hi : i.val<aesCipherLogicalCount size
  · let u : Fin (aesCipherLogicalCount size) := ⟨i.val,hi⟩
    have he : i=inputIndex _ (constraintFamilyAuxiliaryCount cs) u := rfl
    rw [he]
    by_cases hj : j.val<aesCipherLogicalCount size
    · let v : Fin (aesCipherLogicalCount size) := ⟨j.val,hj⟩
      have he' : j=inputIndex _ (constraintFamilyAuxiliaryCount cs) v := rfl
      rw [he']
      exact inverse34_selected_cipher_logical_pair_bound size hs u v hij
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

theorem inverse34_selected_flat_cipher_all_pair_bound (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    ∀ i j, i.val<j.val → ((optimizedInverse34SelectedCipherQubo size).pair i j).natAbs≤441382 := by
  apply existential_primary_all_pair_bound
  exact lifted_all_pair_bound (aesCipherFlatLogicalWires size)
    (aes_cipher_flat_logical_wires_bijective size).1
    (aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size)
      optimizedInverse34SelectedByteCertificate size) 441382
    (inverse34_selected_cipher_all_pair_bound size hs)

/-- Sharp full symmetric maximum for the actual named flat AES128/192
construction. Diagonals count twice; pair coefficients use their sorted order. -/
theorem inverse34_selected_flat_cipher_twice_symmetric_maximum (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    (∀ i j, (if i=j then 2*(optimizedInverse34SelectedCipherQubo size).linear i
      else if i.val<j.val then (optimizedInverse34SelectedCipherQubo size).pair i j
      else (optimizedInverse34SelectedCipherQubo size).pair j i).natAbs≤469616) ∧
    (∃ i, 2*(optimizedInverse34SelectedCipherQubo size).linear i=469616) := by
  obtain ⟨w,hw⟩ := aes_selected_inverse34_flat_cipher_diagonal_234808 size
  have h := coefficient_twice_symmetric_bound_attained _ 234808 (optimizedInverse34SelectedCipherQubo size)
    (inverse34_selected_flat_cipher_all_diagonal_bound size hs)
    (fun i j hij => (inverse34_selected_flat_cipher_all_pair_bound size hs i j hij).trans (by decide)) w hw
  exact ⟨h.1,⟨w,h.2⟩⟩
end CryptoQUBO
