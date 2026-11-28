module
public import CryptoQUBO.GroupingTraversalQubo
public import CryptoQUBO.CurrentPesCallerSplit
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def cappedSignedValues {P : Nat} (cs : List (IndexedClauseLiteral P))
    (x : Assignment P) : List Bool := cs.map (fun l => x l.input ^^ l.negated)

def cappedParityAssertion {P : Nat} (cs : List (IndexedClauseLiteral P)) : CompiledConstraint P :=
  pullbackCompiledConstraint (fun i => (cs.get i).input)
    (flipCompiledConstraint (indexedClauseFlags cs) (booleanAssertionConstraint .xorGate cs.length))

theorem capped_signed_population {P : Nat} (cs : List (IndexedClauseLiteral P))
    (x : Assignment P) :
    population cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) =
      pesSplitPopulation (cappedSignedValues cs x) := by
  have hv : List.ofFn (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) =
      cappedSignedValues cs x := by
    calc
      _ = (List.ofFn (fun i : Fin cs.length => cs[i.val])).map
          (fun l => x l.input ^^ l.negated) := List.map_ofFn.symm
      _ = _ := by rw [List.ofFn_getElem]; rfl
  rw [population_sum]
  change (List.ofFn (fun i => natBit ((clauseLiteralAssignment (indexedClauseFlags cs)
    (indexedClauseInput cs x)) i))).sum = _
  calc
    _ = ((List.ofFn (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))).map natBit).sum := congrArg List.sum List.map_ofFn.symm
    _ = _ := by rw [hv]; rfl

theorem capped_parity_assertion_relation {P : Nat} (cs : List (IndexedClauseLiteral P))
    (x : Assignment P) :
    (cappedParityAssertion cs).relation x ↔ pesSplitPopulation (cappedSignedValues cs x)%2=1 := by
  change parity cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))=true ↔ _
  have hp := population_mod_two cs.length
    (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
  rw [capped_signed_population] at hp
  rw [hp]
  cases parity cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) <;> simp [natBit]

def cappedLiftLiterals {P : Nat} (cs : List (IndexedClauseLiteral P)) :
    List (IndexedClauseLiteral (P+1)) := cs.map (fun l => ⟨inputIndex P 1 l.input,l.negated⟩)

theorem capped_signed_lift {P : Nat} (cs : List (IndexedClauseLiteral P))
    (x : Assignment P) (s : Assignment 1) :
    cappedSignedValues (cappedLiftLiterals cs) (joinAssignment x s)=cappedSignedValues cs x := by
  simp [cappedSignedValues,cappedLiftLiterals,List.map_map,joinAssignment_input]

/-- Fixed symbolic capped parity compiler. A fresh marker is shared by the
    first parity row and the recursive residual; no coefficients depend on x. -/
def cappedParityConstraint (limit : Nat) (valid : 3≤limit) {P : Nat}
    (cs : List (IndexedClauseLiteral P)) : CompiledConstraint P :=
  if active : limit<cs.length then
    let first := (⟨auxIndex P 1 0,true⟩ : IndexedClauseLiteral (P+1)) ::
      cappedLiftLiterals (cs.take (limit-1))
    let tail := cappedLiftLiterals (cs.drop (limit-1)) ++ [⟨auxIndex P 1 0,false⟩]
    let family := [cappedParityAssertion first,cappedParityConstraint limit valid tail]
    { auxiliaryCount := 1+constraintFamilyAuxiliaryCount family
      qubo := existentialPrimaryQubo P 1 _ (constraintFamilyQubo family)
      relation := fun x => ∃ s : Assignment 1,∀ c∈family,c.relation (joinAssignment x s)
      certificate := existential_primary_encodes P 1 _ _ _ (constraint_family_encodes family) }
  else cappedParityAssertion cs
termination_by cs.length
decreasing_by
  simp only [List.length_append,List.length_singleton,cappedLiftLiterals,List.length_map,List.length_drop]
  omega

theorem capped_parity_relation (limit : Nat) (valid : 3≤limit) {P : Nat}
    (cs : List (IndexedClauseLiteral P)) (x : Assignment P) :
    (cappedParityConstraint limit valid cs).relation x ↔
      pesSplitPopulation (cappedSignedValues cs x)%2=1 := by
  generalize hn : cs.length = n
  induction n using Nat.strong_induction_on generalizing P cs with
  | h n ih =>
    by_cases active : limit<cs.length
    · let first : List (IndexedClauseLiteral (P+1)) := ⟨auxIndex P 1 0,true⟩ ::
        cappedLiftLiterals (cs.take (limit-1))
      let tail : List (IndexedClauseLiteral (P+1)) :=
        cappedLiftLiterals (cs.drop (limit-1)) ++ [⟨auxIndex P 1 0,false⟩]
      have shorter : tail.length<n := by
        simp only [tail,List.length_append,List.length_singleton,cappedLiftLiterals,List.length_map,List.length_drop]
        omega
      have recurse (s : Assignment 1) := ih tail.length shorter tail (joinAssignment x s) rfl
      rw [cappedParityConstraint]
      simp only [dite_eq_left active]
      change (∃ s : Assignment 1,∀ c∈[cappedParityAssertion first,cappedParityConstraint limit valid tail],
        c.relation (joinAssignment x s)) ↔ _
      simp only [List.forall_mem_cons,List.not_mem_nil,forall_false]
      have first_values (s : Assignment 1) : cappedSignedValues first (joinAssignment x s)=
          pesSplitFirstRow (cappedSignedValues (cs.take (limit-1)) x) (s 0) := by
        change ((joinAssignment x s (auxIndex P 1 0)) ^^ true)::
          cappedSignedValues (cappedLiftLiterals (cs.take (limit-1))) (joinAssignment x s) =
          (!s 0)::cappedSignedValues (cs.take (limit-1)) x
        rw [joinAssignment_aux,Bool.xor_true,capped_signed_lift]
      have tail_values (s : Assignment 1) : cappedSignedValues tail (joinAssignment x s)=
          pesSplitResidualRow (cappedSignedValues (cs.drop (limit-1)) x) (s 0) := by
        simp only [tail,cappedSignedValues,List.map_append,List.map_cons,List.map_nil,pesSplitResidualRow]
        change cappedSignedValues (cappedLiftLiterals (cs.drop (limit-1))) (joinAssignment x s) ++
          [joinAssignment x s (auxIndex P 1 0) ^^ false] = cappedSignedValues (cs.drop (limit-1)) x ++ [s 0]
        rw [joinAssignment_aux,Bool.xor_false,capped_signed_lift]
      have joined : cappedSignedValues (cs.take (limit-1)) x ++ cappedSignedValues (cs.drop (limit-1)) x =
          cappedSignedValues cs x := by
        simp [cappedSignedValues,List.take_append_drop]
      rw [← joined,current_pes_split_odd_equivalence]
      constructor
      · rintro ⟨s,hf,ht,_⟩
        refine ⟨s 0,?_,?_⟩
        · exact (first_values s) ▸ ((capped_parity_assertion_relation first _).mp hf)
        · exact (tail_values s) ▸ ((recurse s).mp ht)
      · rintro ⟨eq,hf,ht⟩
        let s : Assignment 1 := fun _ => eq
        refine ⟨s,(capped_parity_assertion_relation first _).mpr ?_,(recurse s).mpr ?_,fun _ => trivial⟩
        · simpa only [first_values,s] using hf
        · simpa only [tail_values,s] using ht
    · rw [cappedParityConstraint]
      simp only [dite_eq_right active]
      exact capped_parity_assertion_relation cs x

theorem capped_parity_qubo_encodes (limit : Nat) (valid : 3≤limit) {P : Nat}
    (cs : List (IndexedClauseLiteral P)) :
    Encodes (fun (x : Assignment P) (s : Assignment (cappedParityConstraint limit valid cs).auxiliaryCount) =>
      (cappedParityConstraint limit valid cs).qubo.eval (joinAssignment x s))
      (fun x => pesSplitPopulation (cappedSignedValues cs x)%2=1) := by
  have he := (cappedParityConstraint limit valid cs).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans (capped_parity_relation limit valid cs x)⟩

/-- Optional/invalid caps are explicit: no split for none or a stopped clause;
    an entered nonprogress cap has no compiled result, matching the finite-run boundary. -/
def cappedParityCompile {P : Nat} (limit : Option Nat) (cs : List (IndexedClauseLiteral P)) :
    Option (CompiledConstraint P) :=
  match limit with
  | none => some (cappedParityAssertion cs)
  | some k => if cs.length≤k then some (cappedParityAssertion cs)
      else if valid : 3≤k then some (cappedParityConstraint k valid cs) else none

theorem capped_parity_compile_relation {P : Nat} (limit : Option Nat)
    (cs : List (IndexedClauseLiteral P)) (c : CompiledConstraint P)
    (returned : cappedParityCompile limit cs=some c) (x : Assignment P) :
    c.relation x ↔ pesSplitPopulation (cappedSignedValues cs x)%2=1 := by
  cases limit with
  | none => simp only [cappedParityCompile,Option.some.injEq] at returned; subst c; exact capped_parity_assertion_relation cs x
  | some k =>
    by_cases stop : cs.length≤k
    · simp only [cappedParityCompile,ite_eq_left stop,Option.some.injEq] at returned
      subst c; exact capped_parity_assertion_relation cs x
    · by_cases valid : 3≤k
      · simp only [cappedParityCompile,ite_eq_right stop,dite_eq_left valid,Option.some.injEq] at returned
        subst c; exact capped_parity_relation k valid cs x
      · simp [cappedParityCompile,stop,valid] at returned

theorem capped_parity_compile_totality {P : Nat} (limit : Option Nat)
    (cs : List (IndexedClauseLiteral P)) :
    (∃ c,cappedParityCompile limit cs=some c) ↔
      limit=none ∨ ∃ k,limit=some k ∧ (cs.length≤k ∨ 3≤k) := by
  cases limit <;> simp [cappedParityCompile]
  split_ifs <;> simp_all

def cappedXorOutputConstraint (limit : Nat) (valid : 3≤limit) {P : Nat}
    (out : Fin P) (cs : List (IndexedClauseLiteral P)) : CompiledConstraint P :=
  cappedParityConstraint limit valid (⟨out,true⟩::cs)

theorem capped_xor_output_relation (limit : Nat) (valid : 3≤limit) {P : Nat}
    (out : Fin P) (cs : List (IndexedClauseLiteral P)) (x : Assignment P) :
    (cappedXorOutputConstraint limit valid out cs).relation x ↔
      x out=parity cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) := by
  rw [cappedXorOutputConstraint,capped_parity_relation]
  have hp := population_mod_two cs.length
    (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
  rw [capped_signed_population] at hp
  have he := current_pes_split_witness_value (cappedSignedValues cs x) (x out)
  change pesSplitPopulation ((x out ^^ true)::cappedSignedValues cs x)%2=1 ↔ _
  rw [Bool.xor_true]
  rw [show pesSplitPopulation ((!x out)::cappedSignedValues cs x)%2=1 ↔
      x out=decide (pesSplitPopulation (cappedSignedValues cs x)%2=1) from he]
  rw [hp]
  cases parity cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) <;> simp [natBit]

theorem capped_xor_output_qubo_encodes (limit : Nat) (valid : 3≤limit) {P : Nat}
    (out : Fin P) (cs : List (IndexedClauseLiteral P)) :
    Encodes (fun (x : Assignment P) (s : Assignment (cappedXorOutputConstraint limit valid out cs).auxiliaryCount) =>
      (cappedXorOutputConstraint limit valid out cs).qubo.eval (joinAssignment x s))
      (fun x => x out=parity cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))) := by
  have he := (cappedXorOutputConstraint limit valid out cs).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans (capped_xor_output_relation limit valid out cs x)⟩

end CryptoQUBO
