module
public import CryptoQUBO.AesForward0CoefficientBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile towerForward0Qubo flipInputQubo

/-- Exact MSB reversal transports the accepted structural byte budgets. -/
theorem tower_forward0_msb_byte_coefficient_bounds :
    (∀ i : Fin 110, (towerForward0MsbQubo.linear i).natAbs≤2520) ∧
    (∀ i j : Fin 110, i.val<j.val → (towerForward0MsbQubo.pair i j).natAbs≤1330) := by
  constructor
  · intro i
    exact (congrArg Int.natAbs (aes_lsb_to_msb_linear_reversed 94 towerForward0Qubo i)).trans_le
      (tower_forward0_source_coefficient_bounds.1 _)
  · exact reindexed_quadratic_pair_bound (aesByteFullReverse 94)
      (aes_byte_full_reverse_injective 94) towerForward0Qubo 1330 tower_forward0_source_coefficient_bounds.2

/-- Four distinct byte owners retain one byte budget, including private wires. -/
theorem tower_forward0_msb_sub_word_coefficient_bounds :
    (∀ i, ((aesWordSboxQubo (a:=94) towerForward0MsbQubo).linear i).natAbs≤2520) ∧
    (∀ i j, i.val<j.val → ((aesWordSboxQubo (a:=94) towerForward0MsbQubo).pair i j).natAbs≤1330) := by
  constructor
  · exact qubo_disjoint_block_linear_bound aesWordSboxWires (aes_word_sbox_full_wires_joint_injective 94)
      (fun _ => towerForward0MsbQubo) 2520 (fun _ => tower_forward0_msb_byte_coefficient_bounds.1)
  · exact qubo_disjoint_block_pair_bound aesWordSboxWires (aes_word_sbox_full_wires_joint_injective 94)
      (fun _ => towerForward0MsbQubo) 1330 (fun _ => tower_forward0_msb_byte_coefficient_bounds.2)

/-- Rotation and Rcon preserve distinct byte ownership and apply exactly the
local output masks already covered by the accepted byte theorem. -/
theorem tower_forward0_msb_rot_rcon_coefficient_bounds (c : Assignment 32) :
    (∀ i, ((aesRotSubConstantQubo (a:=94) towerForward0MsbQubo c).linear i).natAbs≤14000) ∧
    (∀ i j, i.val<j.val → ((aesRotSubConstantQubo (a:=94) towerForward0MsbQubo c).pair i j).natAbs≤1330) := by
  constructor
  · intro i
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover 94 i
    rw [aes_rot_rcon_linear_at_byte,aes_rot_rcon_local_flags_as_output_mask]
    exact tower_forward0_msb_all_output_flip_diagonal_bound _ u
  · intro i j hij
    obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover 94 i
    obtain ⟨t,v,rfl⟩ := aes_rot_rcon_byte_wires_cover 94 j
    by_cases hst : s=t
    · subst t
      have he := aes_rot_rcon_pair_at_byte towerForward0MsbQubo c s u v hij
      rw [aes_rot_rcon_local_flags_as_output_mask] at he
      apply (congrArg Int.natAbs he).trans_le
      unfold quadraticCrossCoefficient
      split_ifs with huv
      · exact tower_forward0_msb_all_output_flip_pair_bound _ u v huv
      · have hne : u≠v := by intro h; subst v; omega
        have hn : u.val≠v.val := fun h => hne (Fin.ext h)
        exact tower_forward0_msb_all_output_flip_pair_bound _ v u (by omega)
    · rw [aes_rot_rcon_cross_byte_pair_zero _ _ _ _ hst _ _ hij]
      simp

/-- The temporary diagonal gets its actual additional unit contribution;
private diagonals copy their owner and pair budgets do not double. -/
theorem aes_key_word_flat_component_coefficient_bounds {a : Nat} (q : Quadratic (64+a))
    (hd : ∀ i, (q.linear i).natAbs≤14000)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤1330) :
    (∀ i, ((aesKeyWordFlatQubo q).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo q).pair i j).natAbs≤1330) := by
  constructor
  · apply aes_key_word_flat_diagonal_bound a 14001 q
    apply aes_key_word_core_diagonal_bound a 14001 q (by decide)
    · intro i; exact (hd i).trans (by decide)
    · intro i
      have h := Int.natAbs_add_le (q.linear (inputIndex 64 a (auxIndex 32 32 i))) 1
      have hb := hd (inputIndex 64 a (auxIndex 32 32 i))
      simp only [Int.natAbs_one] at h
      omega
  · exact aes_key_word_flat_pair_bound a 1330 q
      (aes_key_word_core_pair_bound a 1330 q (by decide) hp)

theorem tower_forward0_msb_rot_rcon_key_word_bounds (c : Assignment 32) :
    (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) towerForward0MsbQubo c)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) towerForward0MsbQubo c)).pair i j).natAbs≤1330) :=
  aes_key_word_flat_component_coefficient_bounds _
    (tower_forward0_msb_rot_rcon_coefficient_bounds c).1 (tower_forward0_msb_rot_rcon_coefficient_bounds c).2

theorem tower_forward0_msb_sub_key_word_bounds :
    (∀ i, ((aesKeyWordFlatQubo (aesWordSboxQubo (a:=94) towerForward0MsbQubo)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesWordSboxQubo (a:=94) towerForward0MsbQubo)).pair i j).natAbs≤1330) :=
  aes_key_word_flat_component_coefficient_bounds _
    (fun i => (tower_forward0_msb_sub_word_coefficient_bounds.1 i).trans (by decide))
    tower_forward0_msb_sub_word_coefficient_bounds.2

/-- All three source branches, for every size/index, including AES256's
extra SubWord branch. The bounds are premises on actual word compositions. -/
theorem aes_key_generated_all_branch_coefficient_bounds {a : Nat}
    (byte : AesVariableAuxByteCertificate a)
    (hrot : ∀ c, (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo byte.qubo c)).linear i).natAbs≤14001) ∧
      (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo byte.qubo c)).pair i j).natAbs≤1330))
    (hsub : (∀ i, ((aesKeyWordFlatQubo (aesWordSboxQubo byte.qubo)).linear i).natAbs≤14001) ∧
      (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesWordSboxQubo byte.qubo)).pair i j).natAbs≤1330))
    (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordConstraint byte.qubo byte.encodes size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  let P (c : CompiledConstraint 96) : Prop :=
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330)
  change P (aesKeyGeneratedWordConstraint byte.qubo byte.encodes size k)
  by_cases h0 : k%aesKeyWords size=0
  · have hc : aesKeyGeneratedWordConstraint byte.qubo byte.encodes size k=
        aesKeyRotRconWordConstraint byte.qubo (aesSourceRoundConstantAt (k/aesKeyWords size)) byte.encodes := by
      unfold aesKeyGeneratedWordConstraint
      exact ite_eq_left h0
    exact (congrArg P hc).mpr (hrot _)
  · by_cases hs : 6<aesKeyWords size ∧ k%aesKeyWords size=4
    · have hc : aesKeyGeneratedWordConstraint byte.qubo byte.encodes size k=
          aesKeySubWordConstraint byte.qubo byte.encodes := by
        simp only [aesKeyGeneratedWordConstraint,ite_eq_right h0,ite_eq_left hs]
      exact (congrArg P hc).mpr hsub
    · have hc : aesKeyGeneratedWordConstraint byte.qubo byte.encodes size k=aesKeyPlainWordConstraint := by
        simp only [aesKeyGeneratedWordConstraint,ite_eq_right h0,ite_eq_right hs]
      apply (congrArg P hc).mpr
      constructor
      · intro i; exact aes_word_xor_coefficient_bounds_attained.1 i |>.trans (by decide)
      · intro i j _; exact aes_word_xor_coefficient_bounds_attained.2.1 i j |>.trans (by decide)

/-- Every premise discharged for the actual selected AES256 basis0 byte,
including Rcon masks and all source branch indices. -/
theorem tower_forward0_generated_word_coefficient_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordConstraint towerForward0VariableByteCertificate.qubo
      towerForward0VariableByteCertificate.encodes size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) :=
by
  let R (q : Quadratic (16+94)) : Prop := ∀ c : Assignment 32,
    (∀ i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) q c)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo (a:=94) q c)).pair i j).natAbs≤1330)
  let S (q : Quadratic (16+94)) : Prop :=
    (∀ i, ((aesKeyWordFlatQubo (aesWordSboxQubo (a:=94) q)).linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesWordSboxQubo (a:=94) q)).pair i j).natAbs≤1330)
  have he : towerForward0VariableByteCertificate.qubo=towerForward0MsbQubo := rfl
  have hr : R towerForward0MsbQubo := tower_forward0_msb_rot_rcon_key_word_bounds
  have hs : S towerForward0MsbQubo := tower_forward0_msb_sub_key_word_bounds
  have hr' : R towerForward0VariableByteCertificate.qubo := (congrArg R he).mpr hr
  have hs' : S towerForward0VariableByteCertificate.qubo := (congrArg S he).mpr hs
  exact aes_key_generated_all_branch_coefficient_bounds towerForward0VariableByteCertificate hr' hs' size k
end CryptoQUBO
