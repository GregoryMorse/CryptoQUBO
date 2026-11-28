module
public import CryptoQUBO.AesUniformSelectedKeyBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 200000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo

/-- Four byte owners compose without inspecting the byte polynomial's implementation. -/
theorem aes_sub_word_coefficient_bounds_generic {a : Nat} (q : Quadratic (16+a)) (D P : Nat)
    (hbyte : (∀ i, (q.linear i).natAbs≤D) ∧ (∀ i j, i.val<j.val → (q.pair i j).natAbs≤P)) :
    (∀ i, ((aesWordSboxQubo q).linear i).natAbs≤D) ∧
    (∀ i j, i.val<j.val → ((aesWordSboxQubo q).pair i j).natAbs≤P) := by
  constructor
  · exact qubo_disjoint_block_linear_bound aesWordSboxWires (aes_word_sbox_full_wires_joint_injective a)
      (fun _ => q) D (fun _ => hbyte.1)
  · exact qubo_disjoint_block_pair_bound aesWordSboxWires (aes_word_sbox_full_wires_joint_injective a)
      (fun _ => q) P (fun _ => hbyte.2)


/-- Full rotation/Rcon composition, for all masks and auxiliary counts. -/
theorem aes_rot_rcon_word_coefficient_bounds_generic {a : Nat} (q : Quadratic (16+a)) (D P : Nat)
    (hbyte : ∀ c : Assignment 8,
      (∀ i, ((flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).linear i).natAbs≤D) ∧
      (∀ i j, i.val<j.val → ((flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).pair i j).natAbs≤P))
    (c : Assignment 32) :
    (∀ i, ((aesRotSubConstantQubo q c).linear i).natAbs≤D) ∧
    (∀ i j, i.val<j.val → ((aesRotSubConstantQubo q c).pair i j).natAbs≤P) := by
  constructor
  · intro i
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover a i
    rw [aes_rot_rcon_linear_at_byte,aes_rot_rcon_local_flags_as_output_mask]
    exact (hbyte _).1 u
  · intro i j hij
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover a i
    obtain ⟨t,v,rfl⟩ := aes_rot_rcon_byte_wires_cover a j
    by_cases hst : s=t
    · subst t
      have he := aes_rot_rcon_pair_at_byte q c s u v hij
      rw [aes_rot_rcon_local_flags_as_output_mask] at he
      apply (congrArg Int.natAbs he).trans_le
      unfold quadraticCrossCoefficient
      split_ifs with huv
      · exact (hbyte _).2 u v huv
      · have hne : u≠v := by intro h; subst v; omega
        have hn : u.val≠v.val := fun h => hne (Fin.ext h)
        exact (hbyte _).2 v u (by omega)
    · rw [aes_rot_rcon_cross_byte_pair_zero _ _ _ _ hst _ _ hij]
      simp

theorem aes_structural_forward0_sub_word_coefficient_bounds_generic :
    (∀ i, ((aesWordSboxQubo (a:=94) aesStructuralForward0Polynomial).linear i).natAbs≤2520) ∧
    (∀ i j, i.val<j.val → ((aesWordSboxQubo (a:=94) aesStructuralForward0Polynomial).pair i j).natAbs≤1330) :=
  aes_sub_word_coefficient_bounds_generic (a:=94) aesStructuralForward0Polynomial 2520 1330 aes_structural_forward0_byte_coefficient_bounds

theorem aes_structural_forward0_rot_rcon_coefficient_bounds_generic (c : Assignment 32) :
    (∀ i, ((aesRotSubConstantQubo (a:=94) aesStructuralForward0Polynomial c).linear i).natAbs≤14000) ∧
    (∀ i j, i.val<j.val → ((aesRotSubConstantQubo (a:=94) aesStructuralForward0Polynomial c).pair i j).natAbs≤1330) :=
  aes_rot_rcon_word_coefficient_bounds_generic (a:=94) aesStructuralForward0Polynomial 14000 1330 aes_structural_forward0_output_flip_bounds c

theorem aes_structural_forward4_rot_rcon_coefficient_bounds_generic (c : Assignment 32) :
    (∀ i, ((aesRotSubConstantQubo (a:=94) aesStructuralForward4Polynomial c).linear i).natAbs≤14000) ∧
    (∀ i j, i.val<j.val → ((aesRotSubConstantQubo (a:=94) aesStructuralForward4Polynomial c).pair i j).natAbs≤1330) :=
  aes_rot_rcon_word_coefficient_bounds_generic (a:=94) aesStructuralForward4Polynomial 14000 1330 aes_structural_forward4_output_flip_bounds c

end CryptoQUBO
