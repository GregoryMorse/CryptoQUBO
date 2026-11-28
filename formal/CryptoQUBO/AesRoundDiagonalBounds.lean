module
public import CryptoQUBO.AesDisjointBlockCoefficientBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile optimizedInverse34SourceQubo

/-- Injective primary lifting preserves a primary diagonal budget and zeroes
coordinates outside its image. -/
theorem lifted_primary_linear_bound {n k a : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic (k+a)) (B : Nat)
    (hb : ∀ i, (q.linear (inputIndex k a i)).natAbs≤B) (i : Fin n) :
    ((quboLiftQubo w q).linear (inputIndex n a i)).natAbs≤B := by
  by_cases h : ∃ u, w u=i
  · obtain ⟨u,rfl⟩ := h
    rw [lifted_primary_linear_transport w q u hw]
    exact hb u
  · rw [lifted_primary_linear_outside w q i h]
    simp

theorem lifted_all_linear_bound {n k a : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic (k+a)) (B : Nat)
    (hb : ∀ i, (q.linear i).natAbs≤B) (i : Fin (n+a)) :
    ((quboLiftQubo w q).linear i).natAbs≤B := by
  by_cases hi : i.val<n
  · let u : Fin n := ⟨i.val,hi⟩
    have he : i=inputIndex n a u := rfl
    rw [he]
    exact lifted_primary_linear_bound w hw q B (fun j => hb (inputIndex k a j)) u
  · let u : Fin a := ⟨i.val-n,by have h:=i.isLt; omega⟩
    have he : i=auxIndex n a u := by apply Fin.ext; simp only [auxIndex,u]; omega
    rw [he,qubo_lift_eq_primary_pullback,pullback_primary_auxiliary_linear]
    exact hb _

theorem shared_pair_primary_linear_bound {n a b : Nat} (p : Quadratic (n+a))
    (q : Quadratic (n+b)) (P Q : Nat)
    (hp : ∀ i, (p.linear (inputIndex n a i)).natAbs≤P)
    (hq : ∀ i, (q.linear (inputIndex n b i)).natAbs≤Q) (i : Fin n) :
    ((quboSharedPair p q).linear (inputIndex n (a+b) i)).natAbs≤P+Q := by
  rw [shared_pair_logical_linear]
  exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add (hp i) (hq i))

/-- Only primary diagonals add; each private diagonal keeps one exact owner. -/
theorem shared_pair_all_linear_bound {n a b : Nat} (p : Quadratic (n+a))
    (q : Quadratic (n+b)) (B P Q : Nat)
    (hp : ∀ i, (p.linear i).natAbs≤B) (hq : ∀ i, (q.linear i).natAbs≤B)
    (hpl : ∀ i, (p.linear (inputIndex n a i)).natAbs≤P)
    (hql : ∀ i, (q.linear (inputIndex n b i)).natAbs≤Q)
    (hs : P+Q≤B) (i : Fin (n+(a+b))) :
    ((quboSharedPair p q).linear i).natAbs≤B := by
  by_cases hin : i.val<n
  · let u : Fin n := ⟨i.val,hin⟩
    have he : i=inputIndex n (a+b) u := rfl
    rw [he]
    exact (shared_pair_primary_linear_bound p q P Q hpl hql u).trans hs
  · by_cases hia : i.val-n<a
    · let u : Fin a := ⟨i.val-n,hia⟩
      have he : i=auxIndex n (a+b) (inputIndex a b u) := by
        apply Fin.ext; simp only [auxIndex,inputIndex,u]; omega
      rw [he,shared_pair_auxiliary_linear_left]
      exact hp _
    · let u : Fin b := ⟨i.val-n-a,by have h:=i.isLt; omega⟩
      have he : i=auxIndex n (a+b) (auxIndex a b u) := by
        apply Fin.ext; simp only [auxIndex,u]; omega
      rw [he,shared_pair_auxiliary_linear_right]
      exact hq _

/-- Existential intermediate packing is a reindexing, so all diagonals retain
an already proved bound. -/
theorem existential_primary_all_linear_bound (n k a : Nat) (q : Quadratic ((n+k)+a))
    (B : Nat) (hb : ∀ i, (q.linear i).natAbs≤B) (i : Fin (n+(k+a))) :
    ((existentialPrimaryQubo n k a q).linear i).natAbs≤B := by
  let u : Fin ((n+k)+a) := ⟨i.val,by have h:=i.isLt; omega⟩
  have he : reassociatePrimaryWires n k a u=i := by apply Fin.ext; rfl
  have h := (existential_primary_coefficient_transport n k a q).2.1 u
  rw [he] at h
  exact (congrArg Int.natAbs h).trans_le (hb u)

theorem aes_source_inverse_round_sub_wires_injective : Function.Injective aesSourceInverseRoundSubWires := by
  intro i j h
  have hv := congrArg Fin.val h
  have hi := i.isLt
  have hj := j.isLt
  simp only [aesSourceInverseRoundSubWires,aesRoundStateIndex] at hv
  split_ifs at hv <;> simp only at hv <;> apply Fin.ext <;> omega

theorem aes_source_inverse_round_mix_wires_injective : Function.Injective aesSourceInverseRoundMixWires := by
  intro i j h
  have hi := i.isLt
  have hj := j.isLt
  by_cases hi128 : i.val<128
  · by_cases hj128 : j.val<128
    · have hv := congrArg Fin.val h
      simp only [aesSourceInverseRoundMixWires,dite_eq_left hi128,dite_eq_left hj128,aesRoundStateIndex] at hv
      apply Fin.ext; omega
    · have hv := congrArg Fin.val h
      simp only [aesSourceInverseRoundMixWires,dite_eq_left hi128,dite_eq_right hj128,aesRoundStateIndex] at hv
      have hs := (aesShiftRowsBitIndex ⟨j.val-128,by omega⟩).isLt
      omega
  · by_cases hj128 : j.val<128
    · have hv := congrArg Fin.val h
      simp only [aesSourceInverseRoundMixWires,dite_eq_right hi128,dite_eq_left hj128,aesRoundStateIndex] at hv
      have hs := (aesShiftRowsBitIndex ⟨i.val-128,by omega⟩).isLt
      omega
    · have hv := congrArg Fin.val h
      simp only [aesSourceInverseRoundMixWires,dite_eq_right hi128,dite_eq_right hj128,aesRoundStateIndex] at hv
      have he : aesShiftRowsBitIndex ⟨i.val-128,by omega⟩=aesShiftRowsBitIndex ⟨j.val-128,by omega⟩ := Fin.ext (by omega)
      have hu := congrArg Fin.val (aes_shift_rows_bit_index_injective he)
      apply Fin.ext
      change i.val-128=j.val-128 at hu
      omega

theorem aes_source_inverse_last_round_sub_wires_injective : Function.Injective aesSourceInverseLastRoundSubWires := by
  intro i j h
  have hv := congrArg Fin.val h
  have hi := i.isLt
  have hj := j.isLt
  simp only [aesSourceInverseLastRoundSubWires] at hv
  split_ifs at hv <;> simp only at hv <;> apply Fin.ext <;> omega

/-- Actual normal-round composition, retaining small primary budgets and
private ownership separately. All byte premises are discharged below for the selected byte. -/
theorem aes_source_inverse_normal_round_diagonal_bounds {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hb : ∀ i, ((aesSboxLayerQubo byte.qubo).linear i).natAbs≤234808)
    (hl : ∀ i, ((aesSboxLayerQubo byte.qubo).linear (inputIndex 256 (a*16) i)).natAbs≤6) :
    (∀ i, ((aesSourceInverseNormalRoundLogicalQubo byte).linear
      (inputIndex 640 ((a*16+512)+128) i)).natAbs≤11559) ∧
    (∀ i, ((aesSourceInverseNormalRoundLogicalQubo byte).linear i).natAbs≤234808) := by
  have hs := lifted_all_linear_bound aesSourceInverseRoundSubWires
    aes_source_inverse_round_sub_wires_injective (aesSboxLayerQubo byte.qubo) 234808 hb
  have hsl := lifted_primary_linear_bound aesSourceInverseRoundSubWires
    aes_source_inverse_round_sub_wires_injective (aesSboxLayerQubo byte.qubo) 6 hl
  have hm := lifted_all_linear_bound (a:=512) aesSourceInverseRoundMixWires
    aes_source_inverse_round_mix_wires_injective (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo)
    11552 aes_mix_inverse_layer_linear_bound
  have hml := lifted_primary_linear_bound (a:=512) aesSourceInverseRoundMixWires
    aes_source_inverse_round_mix_wires_injective (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo)
    11552 (fun i => aes_mix_inverse_layer_linear_bound (inputIndex 256 512 i))
  have ha := lifted_all_linear_bound (a:=128) aesSourceInverseRoundAddWires
    aes_source_inverse_round_add_wires_injective aesAddRoundKeyQubo 4 aes_add_round_key_coefficient_bounds.1
  have hal := lifted_primary_linear_bound (a:=128) aesSourceInverseRoundAddWires
    aes_source_inverse_round_add_wires_injective aesAddRoundKeyQubo 1 (fun i => by
      rw [aes_add_round_key_logical_diagonal]; exact Nat.le_refl _)
  have hsm := shared_pair_all_linear_bound (aesSourceInverseRoundSubLift byte)
    aesSourceInverseRoundMixLift 234808 6 11552 hs (fun i => (hm i).trans (by decide)) hsl hml (by decide)
  have hsml := shared_pair_primary_linear_bound (aesSourceInverseRoundSubLift byte)
    aesSourceInverseRoundMixLift 6 11552 hsl hml
  constructor
  · exact shared_pair_primary_linear_bound
      (quboSharedPair (aesSourceInverseRoundSubLift byte) aesSourceInverseRoundMixLift)
      aesSourceInverseRoundAddLift 11558 1 hsml hal
  · exact shared_pair_all_linear_bound
      (quboSharedPair (aesSourceInverseRoundSubLift byte) aesSourceInverseRoundMixLift)
      aesSourceInverseRoundAddLift 234808 11558 1 hsm (fun i => (ha i).trans (by decide)) hsml hal (by decide)

theorem aes_source_inverse_last_round_diagonal_bounds {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hb : ∀ i, ((aesSboxLayerQubo byte.qubo).linear i).natAbs≤234808)
    (hl : ∀ i, ((aesSboxLayerQubo byte.qubo).linear (inputIndex 256 (a*16) i)).natAbs≤6) :
    (∀ i, ((aesSourceInverseLastRoundLogicalQubo byte).linear
      (inputIndex 512 (a*16+128) i)).natAbs≤7) ∧
    (∀ i, ((aesSourceInverseLastRoundLogicalQubo byte).linear i).natAbs≤234808) := by
  have hs := lifted_all_linear_bound aesSourceInverseLastRoundSubWires
    aes_source_inverse_last_round_sub_wires_injective (aesSboxLayerQubo byte.qubo) 234808 hb
  have hsl := lifted_primary_linear_bound aesSourceInverseLastRoundSubWires
    aes_source_inverse_last_round_sub_wires_injective (aesSboxLayerQubo byte.qubo) 6 hl
  have ha := lifted_all_linear_bound (a:=128) aesSourceInverseLastRoundAddWires
    aes_source_inverse_last_round_add_wires_injective aesAddRoundKeyQubo 4 aes_add_round_key_coefficient_bounds.1
  have hal := lifted_primary_linear_bound (a:=128) aesSourceInverseLastRoundAddWires
    aes_source_inverse_last_round_add_wires_injective aesAddRoundKeyQubo 1 (fun i => by
      rw [aes_add_round_key_logical_diagonal]; exact Nat.le_refl _)
  constructor
  · exact shared_pair_primary_linear_bound (aesSourceInverseLastRoundSubLift byte)
      aesSourceInverseLastRoundAddLift 6 1 hsl hal
  · exact shared_pair_all_linear_bound (aesSourceInverseLastRoundSubLift byte)
      aesSourceInverseLastRoundAddLift 234808 6 1 hs (fun i => (ha i).trans (by decide)) hsl hal (by decide)

theorem existential_primary_external_linear_bound (n k a : Nat) (q : Quadratic ((n+k)+a))
    (B : Nat) (hb : ∀ i, (q.linear (inputIndex (n+k) a i)).natAbs≤B) (i : Fin n) :
    ((existentialPrimaryQubo n k a q).linear (inputIndex n (k+a) i)).natAbs≤B := by
  have he : reassociatePrimaryWires n k a (inputIndex (n+k) a (inputIndex n k i))=
      inputIndex n (k+a) i := by apply Fin.ext; rfl
  have h := (existential_primary_coefficient_transport n k a q).2.1
    (inputIndex (n+k) a (inputIndex n k i))
  rw [he] at h
  exact (congrArg Int.natAbs h).trans_le (hb (inputIndex n k i))

theorem aes_source_inverse_normal_round_flat_diagonal_bounds {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hb : ∀ i, ((aesSboxLayerQubo byte.qubo).linear i).natAbs≤234808)
    (hl : ∀ i, ((aesSboxLayerQubo byte.qubo).linear (inputIndex 256 (a*16) i)).natAbs≤6) :
    (∀ i, ((aesSourceInverseNormalRoundQubo byte).linear
      (inputIndex 384 (256+((a*16+512)+128)) i)).natAbs≤11559) ∧
    (∀ i, ((aesSourceInverseNormalRoundQubo byte).linear i).natAbs≤234808) := by
  have h := aes_source_inverse_normal_round_diagonal_bounds byte hb hl
  exact ⟨existential_primary_external_linear_bound 384 256 ((a*16+512)+128)
      (aesSourceInverseNormalRoundLogicalQubo byte) 11559 h.1,
    existential_primary_all_linear_bound 384 256 ((a*16+512)+128)
      (aesSourceInverseNormalRoundLogicalQubo byte) 234808 h.2⟩

theorem aes_source_inverse_last_round_flat_diagonal_bounds {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hb : ∀ i, ((aesSboxLayerQubo byte.qubo).linear i).natAbs≤234808)
    (hl : ∀ i, ((aesSboxLayerQubo byte.qubo).linear (inputIndex 256 (a*16) i)).natAbs≤6) :
    (∀ i, ((aesSourceInverseLastRoundQubo byte).linear
      (inputIndex 384 (128+(a*16+128)) i)).natAbs≤7) ∧
    (∀ i, ((aesSourceInverseLastRoundQubo byte).linear i).natAbs≤234808) := by
  have h := aes_source_inverse_last_round_diagonal_bounds byte hb hl
  exact ⟨existential_primary_external_linear_bound 384 128 (a*16+128)
      (aesSourceInverseLastRoundLogicalQubo byte) 7 h.1,
    existential_primary_all_linear_bound 384 128 (a*16+128)
      (aesSourceInverseLastRoundLogicalQubo byte) 234808 h.2⟩

/-- Named selected rounds: every byte premise is discharged by accepted exact
selected-generator bounds; there is no numerical assumption on the construction. -/
theorem inverse34_selected_round_diagonal_bounds :
    (∀ i : Fin 384, ((aesSourceInverseNormalRoundQubo optimizedInverse34SelectedByteCertificate).linear
      (inputIndex 384 (256+((125*16+512)+128)) i)).natAbs≤11559) ∧
    (∀ i, ((aesSourceInverseNormalRoundQubo optimizedInverse34SelectedByteCertificate).linear i).natAbs≤234808) ∧
    (∀ i : Fin 384, ((aesSourceInverseLastRoundQubo optimizedInverse34SelectedByteCertificate).linear
      (inputIndex 384 (128+(125*16+128)) i)).natAbs≤7) ∧
    (∀ i, ((aesSourceInverseLastRoundQubo optimizedInverse34SelectedByteCertificate).linear i).natAbs≤234808) := by
  let P : Quadratic (16+125) → Prop := fun q =>
    ∀ i : Fin (256+125*16), ((aesSboxLayerQubo q).linear i).natAbs≤234808
  let L : Quadratic (16+125) → Prop := fun q =>
    ∀ i : Fin 256, ((aesSboxLayerQubo q).linear (inputIndex 256 (125*16) i)).natAbs≤6
  have hb0 : P optimizedInverse34SourceQubo := inverse34_sbox_layer_linear_bound
  have hl0 : L optimizedInverse34SourceQubo := inverse34_sbox_layer_primary_linear_bound
  have hb : P optimizedInverse34SelectedByteCertificate.qubo :=
    (congrArg P optimized_inverse34_selected_cipher_byte_formula).mpr hb0
  have hl : L optimizedInverse34SelectedByteCertificate.qubo :=
    (congrArg L optimized_inverse34_selected_cipher_byte_formula).mpr hl0
  have hn := aes_source_inverse_normal_round_flat_diagonal_bounds optimizedInverse34SelectedByteCertificate hb hl
  have he := aes_source_inverse_last_round_flat_diagonal_bounds optimizedInverse34SelectedByteCertificate hb hl
  exact ⟨hn.1,hn.2,he.1,he.2⟩

end CryptoQUBO
