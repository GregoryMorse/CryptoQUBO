module
public import CryptoQUBO.OlderGroupedCompiler
public import CryptoQUBO.RealConstructionOptimum
@[expose] public section
namespace CryptoQUBO

noncomputable def groupedRealGreedyEnergy {n : Nat}
    (cs : List (GroupedTernaryClause n)) :
    Assignment n → Assignment (groupedChunksAuxiliaryCount (groupedGreedyChunks cs)) → ℝ :=
  realJoinedIntegerMatrixEnergy (groupedGreedyQubo cs)

theorem grouped_real_greedy_matrix_eval {n : Nat}
    (cs : List (GroupedTernaryClause n)) (x : Assignment n)
    (s : Assignment (groupedChunksAuxiliaryCount (groupedGreedyChunks cs))) :
    groupedRealGreedyEnergy cs x s=
      ((groupedGreedyQubo cs).eval (joinAssignment x s) : ℝ) :=
  real_joined_integer_matrix_eval _ x s

theorem grouped_real_greedy_weighted_maxsat {n : Nat}
    (cs : List (GroupedTernaryClause n)) (hw : ∀ c∈cs,0≤c.weight) :
    RealRealizesCost (groupedRealGreedyEnergy cs) (fun x=>(groupedOriginalCost cs x : ℝ)) :=
  real_joined_matrix_realizes_cost_of_int _ _ (grouped_greedy_weighted_maxsat cs hw)

theorem grouped_real_greedy_sat {n : Nat}
    (cs : List (GroupedTernaryClause n)) (hw : ∀ c∈cs,0<c.weight) :
    RealEncodes (groupedRealGreedyEnergy cs) (fun x=>∀ c∈cs,groupedClauseHolds c x=true) :=
  real_joined_matrix_encodes_of_int _ _ (grouped_greedy_sat cs hw)

theorem grouped_real_greedy_nimply_witness {n : Nat}
    (cs : List (GroupedTernaryClause n)) (x : Assignment n) :
    groupedRealGreedyEnergy cs x (groupedChunksWitness x (groupedGreedyChunks cs))=
      (groupedOriginalCost cs x : ℝ) := by
  rw [grouped_real_greedy_matrix_eval,grouped_greedy_nimply_witness]

theorem grouped_real_greedy_global_minimum_iff {n : Nat}
    (cs : List (GroupedTernaryClause n)) (hw : ∀ c∈cs,0≤c.weight)
    (x : Assignment n) (s : Assignment (groupedChunksAuxiliaryCount (groupedGreedyChunks cs))) :
    (∀ y t,groupedRealGreedyEnergy cs x s≤groupedRealGreedyEnergy cs y t) ↔
      groupedRealGreedyEnergy cs x s=(groupedOriginalCost cs x : ℝ) ∧
      ∀ y,groupedOriginalCost cs x≤groupedOriginalCost cs y := by
  simp only [grouped_real_greedy_matrix_eval,real_cast_int_le_iff,real_cast_int_equal_iff]
  exact grouped_greedy_global_minimum_iff cs hw x s

theorem grouped_real_greedy_full_assignment_global_minimum_iff {n : Nat}
    (cs : List (GroupedTernaryClause n)) (hw : ∀ c∈cs,0≤c.weight)
    (x : Assignment n) (s : Assignment (groupedChunksAuxiliaryCount (groupedGreedyChunks cs))) :
    (∀ z,groupedRealGreedyEnergy cs x s≤
      ((groupedGreedyQubo cs).constant : ℝ)+
        realBoolMatrixEnergy (realIntegerQuadraticMatrix (groupedGreedyQubo cs)) z) ↔
      groupedRealGreedyEnergy cs x s=(groupedOriginalCost cs x : ℝ) ∧
      ∀ y,groupedOriginalCost cs x≤groupedOriginalCost cs y := by
  simp only [←real_integer_quadratic_matrix_energy,real_integer_quadratic_energy,
    grouped_real_greedy_matrix_eval,real_cast_int_le_iff,real_cast_int_equal_iff]
  exact grouped_greedy_full_assignment_global_minimum_iff cs hw x s

theorem grouped_real_greedy_matrix_variable_budget {n : Nat}
    (cs : List (GroupedTernaryClause n)) (hw : ∀ c∈cs,0≤c.weight) :
    let g:=groupedChunksAuxiliaryCount (groupedGreedyChunks cs)
    n+g≤n+cs.length ∧
    ∃ (c : ℝ) (Q : Fin (n+g) → Fin (n+g) → ℝ),
      RealRealizesCost
        (fun (x : Assignment n) (s : Assignment g) =>
          c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s))
        (fun x=>(groupedOriginalCost cs x : ℝ)) := by
  refine ⟨grouped_greedy_compiler_variable_bound cs,?_⟩
  let q:=groupedGreedyQubo cs
  exact ⟨(q.constant : ℝ),realIntegerQuadraticMatrix q,
    grouped_real_greedy_weighted_maxsat cs hw⟩

end CryptoQUBO
