module
public import CryptoQUBO.AesRoundDiagonalBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile optimizedInverse34SourceQubo

theorem qubo_lift_wires_injective {n k a : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) : Function.Injective (quboLiftWires (a:=a) w) := by
  intro i j h
  have hi := i.isLt
  have hj := j.isLt
  have hv := congrArg Fin.val h
  by_cases hik : i.val<k
  · by_cases hjk : j.val<k
    · simp only [quboLiftWires,dite_eq_left hik,dite_eq_left hjk,inputIndex] at hv
      have he : w ⟨i.val,hik⟩=w ⟨j.val,hjk⟩ := Fin.ext hv
      exact Fin.ext (congrArg (fun u : Fin k => u.val) (hw he))
    · simp only [quboLiftWires,dite_eq_left hik,dite_eq_right hjk,inputIndex,auxIndex] at hv
      have hu := (w ⟨i.val,hik⟩).isLt
      omega
  · by_cases hjk : j.val<k
    · simp only [quboLiftWires,dite_eq_right hik,dite_eq_left hjk,inputIndex,auxIndex] at hv
      have hu := (w ⟨j.val,hjk⟩).isLt
      omega
    · simp only [quboLiftWires,dite_eq_right hik,dite_eq_right hjk,auxIndex] at hv
      apply Fin.ext
      omega

theorem lifted_all_pair_bound {n k a : Nat} (w : Fin k → Fin n)
    (hw : Function.Injective w) (q : Quadratic (k+a)) (B : Nat)
    (hb : ∀ u v, u.val<v.val → (q.pair u v).natAbs≤B)
    (i j : Fin (n+a)) (hij : i.val<j.val) :
    ((quboLiftQubo w q).pair i j).natAbs≤B :=
  reindexed_quadratic_pair_bound (quboLiftWires w) (qubo_lift_wires_injective w hw) q B hb i j hij

theorem family_left_wires_injective (n a b : Nat) : Function.Injective (familyLeftWires n a b) := by
  intro i j h
  exact Fin.ext (congrArg (fun u : Fin (n+(a+b)) => u.val) h)

theorem family_tail_wires_injective (n a b : Nat) : Function.Injective (familyTailWires n a b) := by
  intro i j h
  have hv := congrArg Fin.val h
  simp only [familyTailWires] at hv
  split_ifs at hv <;> simp only at hv <;> apply Fin.ext <;> omega

/-- Shared monomial coefficients add. Injective component reindexings and
triangle give the sum of the two proved budgets. -/
theorem shared_pair_all_pair_bound {n a b : Nat} (p : Quadratic (n+a))
    (q : Quadratic (n+b)) (P Q : Nat)
    (hp : ∀ i j, i.val<j.val → (p.pair i j).natAbs≤P)
    (hq : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤Q)
    (i j : Fin (n+(a+b))) (hij : i.val<j.val) :
    ((quboSharedPair p q).pair i j).natAbs≤P+Q := by
  unfold quboSharedPair
  rw [terms_compile_pair_append]
  exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add
    (reindexed_quadratic_pair_bound (familyLeftWires n a b) (family_left_wires_injective n a b) p P hp i j hij)
    (reindexed_quadratic_pair_bound (familyTailWires n a b) (family_tail_wires_injective n a b) q Q hq i j hij))

theorem existential_primary_all_pair_bound (n k a : Nat) (q : Quadratic ((n+k)+a))
    (B : Nat) (hb : ∀ u v, u.val<v.val → (q.pair u v).natAbs≤B)
    (i j : Fin (n+(k+a))) (hij : i.val<j.val) :
    ((existentialPrimaryQubo n k a q).pair i j).natAbs≤B := by
  let u : Fin ((n+k)+a) := ⟨i.val,by have h:=i.isLt; omega⟩
  let v : Fin ((n+k)+a) := ⟨j.val,by have h:=j.isLt; omega⟩
  have hu : reassociatePrimaryWires n k a u=i := by apply Fin.ext; rfl
  have hv : reassociatePrimaryWires n k a v=j := by apply Fin.ext; rfl
  have huv : u.val<v.val := hij
  have h := (existential_primary_coefficient_transport n k a q).2.2 u v huv
  rw [hu,hv] at h
  exact (congrArg Int.natAbs h).trans_le (hb u v huv)

theorem aes_source_inverse_normal_round_pair_bound {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hb : ∀ i j, i.val<j.val → ((aesSboxLayerQubo byte.qubo).pair i j).natAbs≤418176)
    (i j : Fin (640+((a*16+512)+128))) (hij : i.val<j.val) :
    ((aesSourceInverseNormalRoundLogicalQubo byte).pair i j).natAbs≤441284 := by
  have hs := lifted_all_pair_bound aesSourceInverseRoundSubWires
    aes_source_inverse_round_sub_wires_injective (aesSboxLayerQubo byte.qubo) 418176 hb
  have hm := lifted_all_pair_bound (a:=512) aesSourceInverseRoundMixWires
    aes_source_inverse_round_mix_wires_injective (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo)
    23104 aes_mix_inverse_layer_pair_bound
  have ha := lifted_all_pair_bound (a:=128) aesSourceInverseRoundAddWires
    aes_source_inverse_round_add_wires_injective aesAddRoundKeyQubo 4
    (fun i j _ => aes_add_round_key_coefficient_bounds.2 i j)
  have hsm := shared_pair_all_pair_bound (aesSourceInverseRoundSubLift byte)
    aesSourceInverseRoundMixLift 418176 23104 hs hm
  exact shared_pair_all_pair_bound
    (quboSharedPair (aesSourceInverseRoundSubLift byte) aesSourceInverseRoundMixLift)
    aesSourceInverseRoundAddLift 441280 4 hsm ha i j hij

theorem aes_source_inverse_last_round_pair_bound {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hb : ∀ i j, i.val<j.val → ((aesSboxLayerQubo byte.qubo).pair i j).natAbs≤418176)
    (i j : Fin (512+(a*16+128))) (hij : i.val<j.val) :
    ((aesSourceInverseLastRoundLogicalQubo byte).pair i j).natAbs≤418180 := by
  have hs := lifted_all_pair_bound aesSourceInverseLastRoundSubWires
    aes_source_inverse_last_round_sub_wires_injective (aesSboxLayerQubo byte.qubo) 418176 hb
  have ha := lifted_all_pair_bound (a:=128) aesSourceInverseLastRoundAddWires
    aes_source_inverse_last_round_add_wires_injective aesAddRoundKeyQubo 4
    (fun i j _ => aes_add_round_key_coefficient_bounds.2 i j)
  exact shared_pair_all_pair_bound (aesSourceInverseLastRoundSubLift byte)
    aesSourceInverseLastRoundAddLift 418176 4 hs ha i j hij

theorem aes_source_inverse_normal_round_flat_pair_bound {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hb : ∀ i j, i.val<j.val → ((aesSboxLayerQubo byte.qubo).pair i j).natAbs≤418176)
    (i j : Fin (384+(256+((a*16+512)+128)))) (hij : i.val<j.val) :
    ((aesSourceInverseNormalRoundQubo byte).pair i j).natAbs≤441284 :=
  existential_primary_all_pair_bound 384 256 ((a*16+512)+128)
    (aesSourceInverseNormalRoundLogicalQubo byte) 441284
    (aes_source_inverse_normal_round_pair_bound byte hb) i j hij

theorem aes_source_inverse_last_round_flat_pair_bound {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hb : ∀ i j, i.val<j.val → ((aesSboxLayerQubo byte.qubo).pair i j).natAbs≤418176)
    (i j : Fin (384+(128+(a*16+128)))) (hij : i.val<j.val) :
    ((aesSourceInverseLastRoundQubo byte).pair i j).natAbs≤418180 :=
  existential_primary_all_pair_bound 384 128 (a*16+128)
    (aesSourceInverseLastRoundLogicalQubo byte) 418180
    (aes_source_inverse_last_round_pair_bound byte hb) i j hij

/-- Every selected-byte premise is discharged by accepted exact source and
coefficient evidence before concluding the two actual packed round bounds. -/
theorem inverse34_selected_round_pair_bounds :
    (∀ i j, i.val<j.val →
      ((aesSourceInverseNormalRoundQubo optimizedInverse34SelectedByteCertificate).pair i j).natAbs≤441284) ∧
    (∀ i j, i.val<j.val →
      ((aesSourceInverseLastRoundQubo optimizedInverse34SelectedByteCertificate).pair i j).natAbs≤418180) := by
  let P : Quadratic (16+125) → Prop := fun q =>
    ∀ i j : Fin (256+125*16), i.val<j.val → ((aesSboxLayerQubo q).pair i j).natAbs≤418176
  have hb0 : P optimizedInverse34SourceQubo := inverse34_sbox_layer_pair_bound
  have hb : P optimizedInverse34SelectedByteCertificate.qubo :=
    (congrArg P optimized_inverse34_selected_cipher_byte_formula).mpr hb0
  exact ⟨aes_source_inverse_normal_round_flat_pair_bound optimizedInverse34SelectedByteCertificate hb,
    aes_source_inverse_last_round_flat_pair_bound optimizedInverse34SelectedByteCertificate hb⟩

end CryptoQUBO
