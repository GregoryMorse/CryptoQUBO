module
public import CryptoQUBO.AesSeparatedKeyMetricProofs
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
namespace CryptoQUBO

/-- Pair bounds on the two small mathematical gadget polynomials only. -/
theorem small_gf4_pair_bound_only :
    ∀ i j : Fin 8, (currentGF4Qubo.pair i j).natAbs≤18 := by
  decide +kernel

theorem small_current_gf16_pair_bound_only :
    ∀ i j : Fin 9, (currentGF16Qubo.pair i j).natAbs≤38 := by
  decide +kernel

attribute [local irreducible] termsCompile flipInputQubo aesKeyWordCoreQubo aesKeyWordFlatQubo

/-- Injective renaming transports a pair bound without a diagonal premise. -/
theorem reindexed_terms_pair_bound_only {n k : Nat} (ts : List (QTerm k))
    (w : Fin k → Fin n) (hw : Function.Injective w) (P : Nat)
    (hp : ∀ i j, i.val<j.val → ((termsCompile ts).pair i j).natAbs≤P)
    (i j : Fin n) (hij : i.val<j.val) :
    ((termsCompile (reindexTerms w ts)).pair i j).natAbs≤P := by
  have he (z : Assignment n) :
      (termsCompile (reindexTerms w ts)).eval z=
        (termsCompile (reindexTerms w (quadraticTermList (termsCompile ts)))).eval z := by
    simp only [termsCompile_correct,reindex_terms_eval,quadratic_term_list_eval]
  exact (congrArg Int.natAbs ((quadratic_eval_coefficient_transport _ _ he).2.2 i j hij)).trans_le
    (reindexed_quadratic_pair_bound w hw (termsCompile ts) P hp i j hij)

/-- The XOR word's symbolic row formula supplies the pair bound directly. -/
theorem aes_word_xor_pair_bound_only :
    ∀ i j : Fin 128, (aesWordXorQubo.pair i j).natAbs≤4 := by
  intro i j
  rw [aes_word_xor_pair_coefficient_layout]
  split
  · next h =>
    have hi := i.isLt
    have hj := j.isLt
    rcases h with ⟨order,sameRow⟩
    split_ifs <;> first | decide | omega
  · decide

/-- All shared pair contributions retain the original per-kind budget. -/
theorem tower_block_kind_pair_bound_only {n : Nat} (b : TowerSourceBlock n)
    (hb : TowerBlockUniformPremises b) (i j : Fin n) (hij : i.val<j.val) :
    (towerBlockPairContribution b i j).natAbs≤towerBlockKindPairBudget b := by
  cases b with
  | gf4 w =>
    exact reindexed_terms_pair_bound_only currentGF4Terms w hb 18
      (fun i j _ => small_gf4_pair_bound_only i j) i j hij
  | gf16 w =>
    exact reindexed_terms_pair_bound_only currentGF16Terms w hb 38
      (fun i j _ => small_current_gf16_pair_bound_only i j) i j hij
  | xor row =>
    change (2*(affineWireCoefficient row i*affineWireCoefficient row j)).natAbs≤32
    simp only [Int.natAbs_mul]
    exact Nat.mul_le_mul_left 2 (Nat.mul_le_mul (hb.2 i) (hb.2 j))

theorem tower_program_kind_pair_bound_only {n : Nat} (bs : List (TowerSourceBlock n))
    (hb : ∀ b∈bs, TowerBlockUniformPremises b) (i j : Fin n) (hij : i.val<j.val) :
    ((termsCompile (towerSourceProgramTerms bs)).pair i j).natAbs≤
      (bs.map towerBlockKindPairBudget).sum := by
  rw [tower_program_pair_contributions _ i j hij]
  exact list_diagonal_budget_sum bs (fun b => towerBlockPairContribution b i j)
    towerBlockKindPairBudget (fun b hm => tower_block_kind_pair_bound_only b (hb b hm) i j hij)

/-- The two mathematical layouts each contain nine GF4, one GF16 and 25 XOR blocks. -/

theorem aes_structural_forward0_byte_pair_only_1000 :
    ∀ i j : Fin 110, i.val<j.val → (aesStructuralForward0Polynomial.pair i j).natAbs≤1000 := by
  have hp (i j : Fin 110) (hij : i.val<j.val) :=
    tower_program_kind_pair_bound_only towerForward0Blocks tower_forward0_blocks_uniform_premises i j hij
  simp only [tower_selected_kind_pair_budget.1] at hp
  exact reindexed_quadratic_pair_bound (aesByteFullReverse 94)
    (aes_byte_full_reverse_injective 94) _ 1000 hp

theorem aes_structural_forward4_byte_pair_only_1000 :
    ∀ i j : Fin 110, i.val<j.val → (aesStructuralForward4Polynomial.pair i j).natAbs≤1000 := by
  have hp (i j : Fin 110) (hij : i.val<j.val) :=
    tower_program_kind_pair_bound_only towerForward4Blocks tower_forward4_blocks_uniform_premises i j hij
  simp only [tower_selected_kind_pair_budget.2] at hp
  exact reindexed_quadratic_pair_bound (aesByteFullReverse 94)
    (aes_byte_full_reverse_injective 94) _ 1000 hp

/-- All masks: eight incident contributions add to the original diagonal budget. -/

theorem aes_structural_selected_byte_pair_pure (size : AesKeySize) :
    ∀ i j, i.val<j.val → ((aesStructuralSelectedKeyPolynomial size).pair i j).natAbs≤1000 := by
  cases size with
  | aes128 => exact aes_structural_forward4_byte_pair_only_1000
  | aes192 => exact aes_structural_forward4_byte_pair_only_1000
  | aes256 => exact aes_structural_forward0_byte_pair_only_1000

theorem aes_key_word_flat_additive_pair_pure {a : Nat} (q : Quadratic (64+a)) (P : Nat)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤P) :
    ∀ i j, i.val<j.val → ((aesKeyWordFlatQubo q).pair i j).natAbs≤P+4 := by
  apply aes_key_word_flat_pair_bound a (P+4) q
  intro i j hij
  have he := (quadratic_eval_coefficient_transport _ _ (aes_key_word_core_full_reindex_eval a q)).2.2 i j hij
  rw [he,terms_compile_pair_append]
  exact (Int.natAbs_add_le _ _).trans (Nat.add_le_add
    (reindexed_quadratic_pair_bound _ (aes_key_word_byte_full_wires_injective a) q P hp i j hij)
    (reindexed_quadratic_pair_bound _ (aes_key_word_xor_full_wires_injective a)
      aesWordXorQubo 4 (fun u v _ => aes_word_xor_pair_bound_only u v) i j hij))

theorem aes_key_generated_pair_pure {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize)
    (hr : ∀ c i j, i.val<j.val → ((aesKeyWordFlatQubo (aesRotSubConstantQubo q c)).pair i j).natAbs≤1330)
    (hs : 6<aesKeyWords size → ∀ i j, i.val<j.val → ((aesKeyWordFlatQubo (aesWordSboxQubo q)).pair i j).natAbs≤1330)
    (k : Nat) : ∀ i j, i.val<j.val → ((aesKeyGeneratedWordPolynomialData q size k).qubo.pair i j).natAbs≤1330 := by
  apply aes_key_generated_branch_property q size (fun c => ∀ (i j : Fin (96+c.auxiliaryCount)), i.val<j.val → (c.qubo.pair i j).natAbs≤1330) hr hs
  exact fun i j _ => (aes_word_xor_pair_bound_only i j).trans (by decide)

theorem aes_key_generated_pair_from_byte_pure (q : Quadratic (16+94)) (size : AesKeySize)
    (hp : ∀ i j, i.val<j.val → (q.pair i j).natAbs≤1000) (k : Nat) :
    ∀ i j, i.val<j.val → ((aesKeyGeneratedWordPolynomialData q size k).qubo.pair i j).natAbs≤1330 := by
  apply aes_key_generated_pair_pure q size
  · intro c i j hij
    exact (aes_key_word_flat_additive_pair_pure _ 1000 (aes_rot_rcon_pair_only q 1000 hp c) i j hij).trans (by decide)
  · intro _ i j hij
    exact (aes_key_word_flat_additive_pair_pure _ 1000 (aes_sub_word_pair_only q 1000 hp) i j hij).trans (by decide)

theorem aes_structural_selected_generated_word_pair_pure (size : AesKeySize) (k : Nat) :
    ∀ i j, i.val<j.val → ((aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k).qubo.pair i j).natAbs≤1330  :=
  aes_key_generated_pair_from_byte_pure (aesStructuralSelectedKeyPolynomial size) size
    (aes_structural_selected_byte_pair_pure size) k

theorem aes_structural_selected_generated_word_pure_bounds (size : AesKeySize) (k : Nat) :
    let c := aesKeyGeneratedWordPolynomialData (aesStructuralSelectedKeyPolynomial size) size k
    (∀ i, (c.qubo.linear i).natAbs≤14001) ∧
    (∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) :=
  ⟨aes_structural_selected_generated_word_diagonal_only size k,aes_structural_selected_generated_word_pair_pure size k⟩

theorem aes_structural_selected_key_family_pair_bounds_pure (size : AesKeySize) :
    (∀ i j : Fin (aesExpandedWordCount size*32), i.val<j.val →
      ((polynomialFamilyQubo (aesKeySchedulePolynomialData
        (aesStructuralSelectedKeyPolynomial size) size)).pair
        (inputIndex _ _ i) (inputIndex _ _ j)).natAbs≤1330) ∧
    (∀ c∈aesKeySchedulePolynomialData (aesStructuralSelectedKeyPolynomial size) size,
      ∀ i j, i.val<j.val → (c.qubo.pair i j).natAbs≤1330) := by
  constructor
  · exact aes_generated_key_schedule_logical_pair_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_pair_pure size)
  · exact aes_generated_key_schedule_member_pair_bound_polynomial (a:=94) _ size
      (aes_structural_selected_generated_word_pair_pure size)

end CryptoQUBO
