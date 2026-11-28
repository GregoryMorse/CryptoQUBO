module
public import CryptoQUBO.CappedNormalForms

@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

def cappedParityAssertionSpecialized {P : Nat} (cs : List (IndexedClauseLiteral P)) : CompiledConstraint P :=
  pullbackCompiledConstraint (fun i => (cs.get i).input)
    (flipCompiledConstraint (indexedClauseFlags cs) {
      auxiliaryCount := registerWidth ((cs.length-1)/2)
      qubo := parityBitsQubo cs.length ((cs.length-1)/2) 1
      relation := fun x => parity cs.length x = true
      certificate := oddBitsQubo_correct cs.length })

def cappedParityConstraintSpecialized (limit : Nat) (valid : 3≤limit) {P : Nat}
    (cs : List (IndexedClauseLiteral P)) : CompiledConstraint P :=
  if active : limit<cs.length then
    let first := (⟨auxIndex P 1 0,true⟩ : IndexedClauseLiteral (P+1)) ::
      cappedLiftLiterals (cs.take (limit-1))
    let tail := cappedLiftLiterals (cs.drop (limit-1)) ++ [⟨auxIndex P 1 0,false⟩]
    let family := [cappedParityAssertionSpecialized first,cappedParityConstraintSpecialized limit valid tail]
    { auxiliaryCount := 1+constraintFamilyAuxiliaryCount family
      qubo := existentialPrimaryQubo P 1 _ (constraintFamilyQubo family)
      relation := fun x => ∃ s : Assignment 1,∀ c∈family,c.relation (joinAssignment x s)
      certificate := existential_primary_encodes P 1 _ _ _ (constraint_family_encodes family) }
  else cappedParityAssertionSpecialized cs
termination_by cs.length
decreasing_by
  simp only [List.length_append,List.length_singleton,cappedLiftLiterals,List.length_map,List.length_drop]
  omega

def cappedParityCompileSpecialized {P : Nat} (limit : Option Nat) (cs : List (IndexedClauseLiteral P)) :
    Option (CompiledConstraint P) :=
  match limit with
  | none => some (cappedParityAssertionSpecialized cs)
  | some k => if cs.length≤k then some (cappedParityAssertionSpecialized cs)
      else if valid : 3≤k then some (cappedParityConstraintSpecialized k valid cs) else none

theorem capped_parity_compile_totality_specialized {P : Nat} (limit : Option Nat)
    (cs : List (IndexedClauseLiteral P)) :
    (∃ c,cappedParityCompileSpecialized limit cs=some c) ↔
      limit=none ∨ ∃ k,limit=some k ∧ (cs.length≤k ∨ 3≤k) := by
  cases limit with
  | none => simp [cappedParityCompileSpecialized]
  | some k =>
    by_cases fits : cs.length ≤ k
    · simp [cappedParityCompileSpecialized, fits]
    · by_cases splits : 3 ≤ k <;> simp [cappedParityCompileSpecialized, fits, splits]

private theorem cappedParityConstraint_specialized_eq (limit : Nat) (valid : 3 ≤ limit)
    {P : Nat} (cs : List (IndexedClauseLiteral P)) :
    cappedParityConstraintSpecialized limit valid cs = cappedParityConstraint limit valid cs := by
  rw [cappedParityConstraintSpecialized, cappedParityConstraint]
  by_cases active : limit < cs.length
  · simp only [dite_eq_left active]
    let first : List (IndexedClauseLiteral (P+1)) :=
      ⟨auxIndex P 1 0,true⟩ :: cappedLiftLiterals (cs.take (limit-1))
    let tail : List (IndexedClauseLiteral (P+1)) :=
      cappedLiftLiterals (cs.drop (limit-1)) ++ [⟨auxIndex P 1 0,false⟩]
    let assemble (rest : CompiledConstraint (P+1)) : CompiledConstraint P :=
      let family := [cappedParityAssertion first, rest]
      { auxiliaryCount := 1+constraintFamilyAuxiliaryCount family
        qubo := existentialPrimaryQubo P 1 _ (constraintFamilyQubo family)
        relation := fun x => ∃ s : Assignment 1,∀ c∈family,c.relation (joinAssignment x s)
        certificate := existential_primary_encodes P 1 _ _ _ (constraint_family_encodes family) }
    exact congrArg assemble (cappedParityConstraint_specialized_eq limit valid tail)
  · simp only [dite_eq_right active]
    rfl
termination_by cs.length
decreasing_by
  simp only [List.length_append,List.length_singleton,cappedLiftLiterals,List.length_map,List.length_drop]
  omega

theorem cappedParityCompile_specialized_eq {P : Nat} (limit : Option Nat)
    (cs : List (IndexedClauseLiteral P)) :
    cappedParityCompileSpecialized limit cs = cappedParityCompile limit cs := by
  cases limit with
  | none => rfl
  | some k =>
    by_cases fits : cs.length ≤ k
    · simp only [cappedParityCompileSpecialized, cappedParityCompile, ite_eq_left fits]
      rfl
    · by_cases splits : 3 ≤ k
      · simp only [cappedParityCompileSpecialized, cappedParityCompile, ite_eq_right fits, dite_eq_left splits,
          cappedParityConstraint_specialized_eq]
      · simp only [cappedParityCompileSpecialized, cappedParityCompile, ite_eq_right fits, dite_eq_right splits]

theorem capped_parity_compile_totality_reassembled {P : Nat} (limit : Option Nat)
    (cs : List (IndexedClauseLiteral P)) :
    (∃ c,cappedParityCompile limit cs=some c) ↔
      limit=none ∨ ∃ k,limit=some k ∧ (cs.length≤k ∨ 3≤k) := by
  rw [← cappedParityCompile_specialized_eq]
  exact capped_parity_compile_totality_specialized limit cs

end CryptoQUBO
