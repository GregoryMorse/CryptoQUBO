module
public import CryptoQUBO.AesCompactKeyWordBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo aesKeyWordCoreQubo aesKeyWordFlatQubo

/-- Branch selection preserves any property of the resulting polynomial data. -/
theorem aes_key_generated_branch_property {a : Nat} (q : Quadratic (16+a))
    (size : AesKeySize) (P : PolynomialConstraint 96 → Prop)
    (hr : ∀ c, P ⟨32+(a*4+32),aesRotRconWordWriteQubo q c⟩)
    (hs : 6<aesKeyWords size → P ⟨32+(a*4+32),aesSubWordWriteQubo q⟩)
    (hx : P ⟨32,aesWordXorQubo⟩) (k : Nat) :
    P (aesKeyGeneratedWordPolynomialData q size k) := by
  by_cases h0 : k%aesKeyWords size=0
  · have hc : aesKeyGeneratedWordPolynomialData q size k=
        ⟨32+(a*4+32),aesRotRconWordWriteQubo q (aesSourceRoundConstantAt (k/aesKeyWords size))⟩ := by
      unfold aesKeyGeneratedWordPolynomialData PolynomialConstraint
      exact ite_eq_left h0
    exact (congrArg P hc).mpr (hr _)
  · by_cases hsub : 6<aesKeyWords size ∧ k%aesKeyWords size=4
    · have hc : aesKeyGeneratedWordPolynomialData q size k=⟨32+(a*4+32),aesSubWordWriteQubo q⟩ := by
        unfold aesKeyGeneratedWordPolynomialData PolynomialConstraint
        rw [ite_eq_right h0,ite_eq_left hsub]
      exact (congrArg P hc).mpr (hs hsub.1)
    · have hc : aesKeyGeneratedWordPolynomialData q size k=⟨32,aesWordXorQubo⟩ := by
        unfold aesKeyGeneratedWordPolynomialData PolynomialConstraint
        rw [ite_eq_right h0,ite_eq_right hsub]
      exact (congrArg P hc).mpr hx

theorem tower_program_diagonal_only {n : Nat} (bs : List (TowerSourceBlock n))
    (hb : ∀ b∈bs, TowerBlockUniformPremises b) (i : Fin n) :
    ((termsCompile (towerSourceProgramTerms bs)).linear i).natAbs≤bs.length*72 := by
  rw [tower_program_linear_contributions]
  have h := list_diagonal_budget_sum bs (fun b => towerBlockLinearContribution b i)
    (fun _ => 72) (fun b hm => (tower_block_uniform_coefficient_bounds b (hb b hm)).1 i)
  have hs : (bs.map (fun _ => (72 : Nat))).sum=bs.length*72 := by
    clear hb h
    induction bs with
    | nil => rfl
    | cons b bs ih => simp only [List.map_cons,List.sum_cons,List.length_cons,ih,Nat.succ_mul]; omega
  simpa only [hs] using h

theorem aes_structural_forward0_diagonal_only (i : Fin 110) :
    (aesStructuralForward0Polynomial.linear i).natAbs≤2520 := by
  have h := tower_program_diagonal_only towerForward0Blocks tower_forward0_blocks_uniform_premises
    (aesByteFullReverse 94 i)
  have hl : towerForward0Blocks.length=35 := by decide +kernel
  rw [hl] at h
  exact (congrArg Int.natAbs (aes_lsb_to_msb_linear_reversed 94 _ i)).trans_le h

theorem aes_structural_forward4_diagonal_only (i : Fin 110) :
    (aesStructuralForward4Polynomial.linear i).natAbs≤2520 := by
  have h := tower_program_diagonal_only towerForward4Blocks tower_forward4_blocks_uniform_premises
    (aesByteFullReverse 94 i)
  have hl : towerForward4Blocks.length=35 := by decide +kernel
  rw [hl] at h
  exact (congrArg Int.natAbs (aes_lsb_to_msb_linear_reversed 94 _ i)).trans_le h

theorem aes_structural_selected_byte_diagonal_only (size : AesKeySize) :
    ∀ i, ((aesStructuralSelectedKeyPolynomial size).linear i).natAbs≤2520 := by
  cases size with
  | aes128 => exact aes_structural_forward4_diagonal_only
  | aes192 => exact aes_structural_forward4_diagonal_only
  | aes256 => exact aes_structural_forward0_diagonal_only

theorem aes_structural_selected_byte_pair_only (size : AesKeySize) :
    ∀ i j, i.val<j.val → ((aesStructuralSelectedKeyPolynomial size).pair i j).natAbs≤1000 := by
  cases size with
  | aes128 => exact aes_structural_forward4_byte_pair_1000
  | aes192 => exact aes_structural_forward4_byte_pair_1000
  | aes256 => exact aes_structural_forward0_byte_pair_1000

theorem aes_byte_output_flip_diagonal_only (q : Quadratic (16+94)) (D P : Nat)
    (hd : ∀ i, (q.linear i).natAbs≤D)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤P) (c : Assignment 8) (i : Fin 110) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c) q).linear i).natAbs≤D+8*P := by
  have hp' (j : Fin 8) : (properCrossCoefficient q i ⟨8+j.val,by omega⟩).natAbs≤P := by
    unfold properCrossCoefficient
    split_ifs with h h
    · exact hp _ _ h
    · exact hp _ _ h
    · simp
  have hs := list_nat_uniform_sum_budget
    (List.ofFn (fun j : Fin 8 => (properCrossCoefficient q i ⟨8+j.val,by omega⟩).natAbs))
    P (by intro x hx; obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hx; exact hp' j)
  simp only [List.length_ofFn] at hs
  have h := byte_output_flip_diagonal_budget 94 c q i
  have hb := hd i
  omega

theorem aes_rot_rcon_diagonal_only {a : Nat} (q : Quadratic (16+a)) (D : Nat)
    (hb : ∀ c : Assignment 8, ∀ i,
      ((flipInputQubo 16 a (joinAssignment (coefficientZeroAssignment 8) c) q).linear i).natAbs≤D)
    (c : Assignment 32) (i : Fin (64+a*4)) :
    ((aesRotSubConstantQubo q c).linear i).natAbs≤D := by
  obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover a i
  rw [aes_rot_rcon_linear_at_byte,aes_rot_rcon_local_flags_as_output_mask]
  exact hb _ u

theorem aes_rot_rcon_pair_only {a : Nat} (q : Quadratic (16+a)) (P : Nat)
    (hb : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤P)
    (c : Assignment 32) (i j : Fin (64+a*4)) (hij : i.val<j.val) :
    ((aesRotSubConstantQubo q c).pair i j).natAbs≤P := by
  have hf (flags : Assignment 16) (u v : Fin (16+a)) (huv : u.val<v.val) :
      ((flipInputQubo 16 a flags q).pair u v).natAbs≤P := by
    rw [flip_input_pair_magnitude _ _ _ _ _ _ huv]
    exact hb u v huv
  obtain ⟨s,u,rfl⟩ := aes_rot_rcon_byte_wires_cover a i
  obtain ⟨t,v,rfl⟩ := aes_rot_rcon_byte_wires_cover a j
  by_cases hst : s=t
  · subst t
    apply (congrArg Int.natAbs (aes_rot_rcon_pair_at_byte q c s u v hij)).trans_le
    unfold quadraticCrossCoefficient
    split_ifs with huv
    · exact hf _ u v huv
    · have hne : u≠v := by intro h; subst v; omega
      have hn : u.val≠v.val := fun h => hne (Fin.ext h)
      exact hf _ v u (by omega)
  · rw [aes_rot_rcon_cross_byte_pair_zero _ _ _ _ hst _ _ hij]
    simp

theorem aes_key_word_flat_additive_diagonal_only {a : Nat} (q : Quadratic (64+a)) (D : Nat)
    (hd : ∀ i, (q.linear i).natAbs≤D) :
    ∀ i, ((aesKeyWordFlatQubo q).linear i).natAbs≤D+4 := by
  apply aes_key_word_flat_diagonal_bound a (D+4) q
  intro i
  have he := (quadratic_eval_coefficient_transport _ _ (aes_key_word_core_full_reindex_eval a q)).2.1 i
  rw [he,terms_compile_linear_append]
  exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add
    (reindexed_quadratic_linear_budget _ (aes_key_word_byte_full_wires_injective a) q D hd i)
    (reindexed_quadratic_linear_budget _ (aes_key_word_xor_full_wires_injective a)
      aesWordXorQubo 4 aes_word_xor_coefficient_bounds_attained.1 i))

theorem aes_key_word_flat_additive_pair_only {a : Nat} (q : Quadratic (64+a)) (P : Nat)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤P) :
    ∀ i j, i.val<j.val → ((aesKeyWordFlatQubo q).pair i j).natAbs≤P+4 := by
  apply aes_key_word_flat_pair_bound a (P+4) q
  intro i j hij
  have he := (quadratic_eval_coefficient_transport _ _ (aes_key_word_core_full_reindex_eval a q)).2.2 i j hij
  rw [he,terms_compile_pair_append]
  exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add
    (reindexed_quadratic_pair_bound _ (aes_key_word_byte_full_wires_injective a) q P hp i j hij)
    (reindexed_quadratic_pair_bound _ (aes_key_word_xor_full_wires_injective a)
      aesWordXorQubo 4 (fun u v _ => aes_word_xor_coefficient_bounds_attained.2.1 u v) i j hij))

theorem aes_sub_word_diagonal_only {a : Nat} (q : Quadratic (16+a)) (D : Nat)
    (hb : ∀ i, (q.linear i).natAbs≤D) :
    ∀ i, ((aesWordSboxQubo q).linear i).natAbs≤D :=
  qubo_disjoint_block_linear_bound aesWordSboxWires (aes_word_sbox_full_wires_joint_injective a)
    (fun _ => q) D (fun _ => hb)

theorem aes_sub_word_pair_only {a : Nat} (q : Quadratic (16+a)) (P : Nat)
    (hb : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤P) :
    ∀ i j, i.val<j.val → ((aesWordSboxQubo q).pair i j).natAbs≤P :=
  qubo_disjoint_block_pair_bound aesWordSboxWires (aes_word_sbox_full_wires_joint_injective a)
    (fun _ => q) P (fun _ => hb)

theorem aes_key_generated_diagonal_only {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize)
    (hr : ∀ c i, ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).linear i).natAbs≤14001)
    (hs : 6<aesKeyWords size → ∀ i, ((aesKeyWordFlatQubo (aesWordSboxQubo q)).linear i).natAbs≤14001)
    (k : Nat) : ∀ i, ((aesKeyGeneratedWordPolynomialData q size k).qubo.linear i).natAbs≤14001 := by
  apply aes_key_generated_branch_property q size (fun c => ∀ i, (c.qubo.linear i).natAbs≤14001) hr hs
  exact fun i => (aes_word_xor_coefficient_bounds_attained.1 i).trans (by decide)

theorem aes_key_generated_pair_only {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize)
    (hr : ∀ c i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).pair i j).natAbs≤1330)
    (hs : 6<aesKeyWords size → ∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesWordSboxQubo q)).pair i j).natAbs≤1330)
    (k : Nat) : ∀ i j, i.val<j.val → ((aesKeyGeneratedWordPolynomialData q size k).qubo.pair i j).natAbs≤1330 := by
  apply aes_key_generated_branch_property q size (fun c => ∀ (i j : Fin (96+c.auxiliaryCount)), i.val<j.val → (c.qubo.pair i j).natAbs≤1330) hr hs
  exact fun i j _ => (aes_word_xor_coefficient_bounds_attained.2.1 i j).trans (by decide)

theorem aes_key_generated_diagonal_from_byte (q : Quadratic (16+94)) (size : AesKeySize)
    (hd : ∀ i, (q.linear i).natAbs≤2520)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤1000) (k : Nat) :
    ∀ i, ((aesKeyGeneratedWordPolynomialData q size k).qubo.linear i).natAbs≤14001 := by
  apply aes_key_generated_diagonal_only q size
  · intro c i
    have hb := aes_rot_rcon_diagonal_only q 10520
      (aes_byte_output_flip_diagonal_only q 2520 1000 hd hp) c
    exact (aes_key_word_flat_additive_diagonal_only _ 10520 hb i).trans (by decide)
  · intro _ i
    have hb := aes_sub_word_diagonal_only q 2520 hd
    exact (aes_key_word_flat_additive_diagonal_only _ 2520 hb i).trans (by decide)

theorem aes_key_generated_pair_from_byte (q : Quadratic (16+94)) (size : AesKeySize)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤1000) (k : Nat) :
    ∀ i j, i.val<j.val → ((aesKeyGeneratedWordPolynomialData q size k).qubo.pair i j).natAbs≤1330 := by
  apply aes_key_generated_pair_only q size
  · intro c i j hij
    exact (aes_key_word_flat_additive_pair_only _ 1000 (aes_rot_rcon_pair_only q 1000 hp c) i j hij).trans (by decide)
  · intro _ i j hij
    exact (aes_key_word_flat_additive_pair_only _ 1000 (aes_sub_word_pair_only q 1000 hp) i j hij).trans (by decide)

theorem aes_structural_selected_generated_word_diagonal_only (size : AesKeySize) (k : Nat) :
    ∀ i, ((aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k).qubo.linear i).natAbs≤14001  :=
  aes_key_generated_diagonal_from_byte (aesStructuralSelectedKeyPolynomial size) size
    (aes_structural_selected_byte_diagonal_only size) (aes_structural_selected_byte_pair_only size) k

theorem aes_structural_selected_generated_word_pair_only (size : AesKeySize) (k : Nat) :
    ∀ i j, i.val<j.val → ((aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k).qubo.pair i j).natAbs≤1330  :=
  aes_key_generated_pair_from_byte (aesStructuralSelectedKeyPolynomial size) size
    (aes_structural_selected_byte_pair_only size) k

theorem aes_structural_selected_generated_word_separated_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) :=
  ⟨aes_structural_selected_generated_word_diagonal_only size k,aes_structural_selected_generated_word_pair_only size k⟩

theorem aes_structural_selected_key_family_diagonal_bound_separated (size : AesKeySize) :
    ∀ i, ((polynomialFamilyQubo
      (aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size)).linear i).natAbs≤14003 := by
  exact quadratic_all_diagonal_bound_from_parts _
    (aes_generated_key_schedule_logical_diagonal_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_diagonal_only size))
    (fun i => (aes_generated_key_schedule_private_diagonal_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_diagonal_only size) i).trans (by decide))

theorem aes_structural_selected_key_family_pair_bounds_separated (size : AesKeySize) :
    (∀ i j : Fin (aesExpandedWordCount size*32), i.val<j.val →
      ((polynomialFamilyQubo (aesKeySchedulePolynomialData
        (aesStructuralSelectedKeyPolynomial size) size)).pair
        (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330) ∧
    (∀ c∈aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  constructor
  · exact aes_generated_key_schedule_logical_pair_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_pair_only size)
  · exact aes_generated_key_schedule_member_pair_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_pair_only size)
end CryptoQUBO
