module
public import CryptoQUBO.AesCipherSymmetricMaximum
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile flipInputQubo towerForward0Qubo

/-- Uniform small-block premises: gadget wires are injective; affine rows
retain their offsets and have coefficient magnitude at most4. -/
def TowerBlockUniformPremises {n : Nat} (b : TowerSourceBlock n) : Prop :=
  match b with
  | .gf4 w => Function.Injective w
  | .gf16 w => Function.Injective w
  | .xor row => (affineScalarConstant row).natAbs≤7 ∧ ∀ i, (affineWireCoefficient row i).natAbs≤4

theorem reindexed_terms_coefficient_bounds {n k : Nat} (ts : List (QTerm k))
    (w : Fin k → Fin n) (hw : Function.Injective w) (D P : Nat)
    (hd : ∀ i, ((termsCompile ts).linear i).natAbs≤D)
    (hp : ∀ i j, i.val<j.val → ((termsCompile ts).pair i j).natAbs≤P) :
    (∀ i, ((termsCompile (reindexTerms w ts)).linear i).natAbs≤D) ∧
    (∀ i j, i.val<j.val → ((termsCompile (reindexTerms w ts)).pair i j).natAbs≤P) := by
  have he (z : Assignment n) :
      (termsCompile (reindexTerms w ts)).eval z=
        (termsCompile (reindexTerms w (quadraticTermList (termsCompile ts)))).eval z := by
    simp only [termsCompile_correct,reindex_terms_eval,quadratic_term_list_eval]
  have hc := quadratic_eval_coefficient_transport _ _ he
  constructor
  · intro i
    apply (congrArg Int.natAbs (hc.2.1 i)).trans_le
    by_cases hi : ∃ u, w u=i
    · obtain ⟨u,rfl⟩ := hi
      rw [reindexed_quadratic_linear_at w hw]
      exact hd u
    · rw [reindexed_quadratic_linear_outside w _ i hi]
      exact Nat.zero_le _
  · intro i j hij
    exact (congrArg Int.natAbs (hc.2.2 i j hij)).trans_le
      (reindexed_quadratic_pair_bound w hw (termsCompile ts) P hp i j hij)

/-- Generic structural bounds for each of the three mathematical block kinds. -/
theorem tower_block_uniform_coefficient_bounds {n : Nat} (b : TowerSourceBlock n)
    (hb : TowerBlockUniformPremises b) :
    (∀ i, (towerBlockLinearContribution b i).natAbs≤72) ∧
    (∀ i j, i.val<j.val → (towerBlockPairContribution b i j).natAbs≤38) := by
  cases b with
  | gf4 w =>
    have h := reindexed_terms_coefficient_bounds currentGF4Terms w hb 17 18
      small_gf4_original_coefficient_bounds_attained.1
      (fun i j _ => small_gf4_original_coefficient_bounds_attained.2.1 i j)
    exact ⟨fun i => (h.1 i).trans (by decide),fun i j hij => (h.2 i j hij).trans (by decide)⟩
  | gf16 w =>
    have h := reindexed_terms_coefficient_bounds currentGF16Terms w hb 36 38
      small_current_gf16_original_coefficient_bounds_attained.1
      (fun i j _ => small_current_gf16_original_coefficient_bounds_attained.2.1 i j)
    exact ⟨fun i => (h.1 i).trans (by decide),h.2⟩
  | xor row =>
    rcases hb with ⟨hc,hw⟩
    constructor
    · intro i
      change (affineWireCoefficient row i*(2*affineScalarConstant row+affineWireCoefficient row i)).natAbs≤72
      have h2 : (2*affineScalarConstant row).natAbs≤14 := by
        rw [Int.natAbs_mul]
        change 2*(affineScalarConstant row).natAbs≤14
        omega
      have hs := (Int.natAbs_add_le (2*affineScalarConstant row) (affineWireCoefficient row i)).trans
        (Nat.add_le_add h2 (hw i))
      rw [Int.natAbs_mul]
      exact Nat.mul_le_mul (hw i) hs
    · intro i j _
      change (2*(affineWireCoefficient row i*affineWireCoefficient row j)).natAbs≤38
      have h := Nat.mul_le_mul_left 2 (Nat.mul_le_mul (hw i) (hw j))
      simp only [Int.natAbs_mul]
      exact h.trans (by decide)

/-- Check only35 small blocks, their tiny gadget maps and scalar affine rows;
there is no pair enumeration or compiled-byte reduction. -/
theorem tower_forward0_blocks_uniform_premises :
    ∀ b∈towerForward0Blocks, TowerBlockUniformPremises b := by
  simp only [towerForward0Blocks,List.forall_mem_cons,TowerBlockUniformPremises,Function.Injective]
  repeat' first
    | apply And.intro
    | exact List.forall_mem_nil _
    | decide +kernel

theorem tower_forward0_compiled_program_eval (z : Assignment 110) :
    towerForward0Qubo.eval z=(termsCompile (towerSourceProgramTerms towerForward0Blocks)).eval z := by
  rw [termsCompile_correct]
  exact tower_forward0_source_program_eval z

/-- Conservative component budgets summed on the actual shared wires. -/
theorem tower_forward0_source_coefficient_bounds :
    (∀ i : Fin 110, (towerForward0Qubo.linear i).natAbs≤2520) ∧
    (∀ i j : Fin 110, i.val<j.val → (towerForward0Qubo.pair i j).natAbs≤1330) := by
  have hc := quadratic_eval_coefficient_transport _ _ tower_forward0_compiled_program_eval
  constructor
  · intro i
    have h := list_diagonal_budget_sum towerForward0Blocks (fun b => towerBlockLinearContribution b i)
      (fun _ => 72) (fun b hb => (tower_block_uniform_coefficient_bounds b
        (tower_forward0_blocks_uniform_premises b hb)).1 i)
    have hs : (towerForward0Blocks.map (fun _ => (72 : Nat))).sum=2520 := by decide +kernel
    rw [hs] at h
    exact (congrArg Int.natAbs ((hc.2.1 i).trans (tower_program_linear_contributions _ i))).trans_le h
  · intro i j hij
    have h := list_diagonal_budget_sum towerForward0Blocks (fun b => towerBlockPairContribution b i j)
      (fun _ => 38) (fun b hb => (tower_block_uniform_coefficient_bounds b
        (tower_forward0_blocks_uniform_premises b hb)).2 i j hij)
    have hs : (towerForward0Blocks.map (fun _ => (38 : Nat))).sum=1330 := by decide +kernel
    rw [hs] at h
    exact (congrArg Int.natAbs ((hc.2.2 i j hij).trans (tower_program_pair_contributions _ i j hij))).trans_le h

theorem list_nat_uniform_sum_budget (xs : List Nat) (B : Nat)
    (h : ∀ x∈xs, x≤B) : xs.sum≤xs.length*B := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx := h x (by simp)
    have ht := ih (fun y hy => h y (by simp [hy]))
    simp only [List.sum_cons,List.length_cons,Nat.add_mul,Nat.one_mul]
    omega

/-- Arbitrary Rcon output masks are bounded by the base diagonal plus eight
incident pair budgets. The bound is deliberately conservative, not attained. -/
theorem tower_forward0_source_all_output_flip_diagonal_bound (c : Assignment 8) (i : Fin 110) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c) towerForward0Qubo).linear i).natAbs≤14000 := by
  have hp (j : Fin 8) : (properCrossCoefficient towerForward0Qubo i ⟨8+j.val,by omega⟩).natAbs≤1330 := by
    unfold properCrossCoefficient
    split_ifs with h h
    · exact tower_forward0_source_coefficient_bounds.2 _ _ h
    · exact tower_forward0_source_coefficient_bounds.2 _ _ h
    · simp
  have hs := list_nat_uniform_sum_budget
    (List.ofFn (fun j : Fin 8 => (properCrossCoefficient towerForward0Qubo i ⟨8+j.val,by omega⟩).natAbs))
    1330 (by intro x hx; obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hx; exact hp j)
  simp only [List.length_ofFn] at hs
  have hd := tower_forward0_source_coefficient_bounds.1 i
  have h := byte_output_flip_diagonal_budget 94 c towerForward0Qubo i
  omega

theorem tower_forward0_msb_all_output_flip_diagonal_bound (c : Assignment 8) (i : Fin 110) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c) towerForward0MsbQubo).linear i).natAbs≤14000 := by
  exact (congrArg Int.natAbs (aes_lsb_to_msb_output_flip_linear 94 towerForward0Qubo c i)).trans_le
    (tower_forward0_source_all_output_flip_diagonal_bound _ _)

theorem tower_forward0_msb_all_output_flip_pair_bound (c : Assignment 8)
    (i j : Fin 110) (hij : i.val<j.val) :
    ((flipInputQubo 16 94 (joinAssignment (coefficientZeroAssignment 8) c) towerForward0MsbQubo).pair i j).natAbs≤1330 := by
  have ht := congrArg Int.natAbs (aes_lsb_to_msb_output_flip_pair 94 towerForward0Qubo c i j hij)
  apply ht.trans_le
  unfold properCrossCoefficient
  split_ifs with h h
  · rw [flip_input_pair_magnitude _ _ _ _ _ _ h]
    exact tower_forward0_source_coefficient_bounds.2 _ _ h
  · rw [flip_input_pair_magnitude _ _ _ _ _ _ h]
    exact tower_forward0_source_coefficient_bounds.2 _ _ h
  · simp
end CryptoQUBO
