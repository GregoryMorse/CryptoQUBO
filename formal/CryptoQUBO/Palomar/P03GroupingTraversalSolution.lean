module
public import CryptoQUBO.GroupingTraversalQubo

@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

def GroupingTraversalGateCertificate : Prop :=
  ∀ (g : BooleanGateKind) (k : Nat),
    Encodes
      (fun (z : Assignment (k+1)) (s : Assignment (booleanGateAuxiliaryCount g k)) =>
        (booleanGateQubo g k).eval (joinAssignment z s))
      (fun z => z 0 = booleanGateValue g k (fun i => z i.succ))

theorem grouping_indexed_gate_encodes (certificate : GroupingTraversalGateCertificate) {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (booleanGateAuxiliaryCount g cs.length)) =>
        (indexedGateQubo g output cs).eval (joinAssignment x s))
      (fun x => x output = booleanGateValue g cs.length
        (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))) := by
  have he := certificate g cs.length
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (indexedGateQubo g output cs).eval (joinAssignment x s)
    rw [indexed_gate_qubo_eval]
    let z : Assignment (cs.length+1) := Fin.cases (x output)
      (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
    have hn : 0 ≤ (booleanGateQubo g cs.length).eval (joinAssignment z s) :=
      he.nonnegative z s
    exact hn
  · intro x
    simp only [indexed_gate_qubo_eval]
    let z : Assignment (cs.length+1) := Fin.cases (x output)
      (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
    have hz := he.zero_iff z
    simpa only [z,Fin.cases_zero,Fin.cases_succ] using hz

def groupingIndexedGateConstraint (certificate : GroupingTraversalGateCertificate) {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) : CompiledConstraint n where
  auxiliaryCount := booleanGateAuxiliaryCount g cs.length
  qubo := indexedGateQubo g output cs
  relation := fun x => x output = booleanGateValue g cs.length
    (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
  certificate := grouping_indexed_gate_encodes certificate g output cs

theorem grouping_binary_gate_relation_with (certificate : GroupingTraversalGateCertificate) {P : Nat} (g : BooleanGateKind)
    (out a b : Fin P) (x : Assignment P) :
    (groupingIndexedGateConstraint certificate g out [⟨a,false⟩,⟨b,false⟩]).relation x ↔
      x out = currentGenericPair g (x a) (x b) := by
  cases g <;> simp [groupingIndexedGateConstraint,booleanGateValue,currentGenericPair,
    conjunction,disjunction,parity,clauseLiteralAssignment,indexedClauseFlags,
    indexedClauseInput]

def groupingTraversalConstraintWith (certificate : GroupingTraversalGateCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) : CompiledConstraint P :=
  match e with
  | .constant v => groupingIndexedGateConstraint certificate (if v then .andGate else .orGate) out []
  | .literal i negative => groupingIndexedGateConstraint certificate .andGate out [⟨wire i,negative⟩]
  | .branch g l r =>
    let lift := inputIndex P 2
    let cs := [groupingTraversalConstraintWith certificate l (fun i => lift (wire i)) (auxIndex P 2 0),
      groupingTraversalConstraintWith certificate r (fun i => lift (wire i)) (auxIndex P 2 1),
      groupingIndexedGateConstraint certificate g (lift out) [⟨auxIndex P 2 0,false⟩,⟨auxIndex P 2 1,false⟩]]
    { auxiliaryCount := 2+constraintFamilyAuxiliaryCount cs
      qubo := existentialPrimaryQubo P 2 _ (constraintFamilyQubo cs)
      relation := fun x => ∃ s : Assignment 2,∀ c∈cs,c.relation (joinAssignment x s)
      certificate := existential_primary_encodes P 2 _ _ _ (constraint_family_encodes cs) }

theorem grouping_traversal_relation_with (certificate : GroupingTraversalGateCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) (x : Assignment P) :
    (groupingTraversalConstraintWith certificate e wire out).relation x ↔
      x out = currentGroupingEval e (fun i => x (wire i)) := by
  induction e generalizing P with
  | constant v =>
    cases v <;> simp [groupingTraversalConstraintWith,groupingIndexedGateConstraint,currentGroupingEval,
      booleanGateValue,conjunction,disjunction]
  | literal i negative =>
    simp [groupingTraversalConstraintWith,groupingIndexedGateConstraint,currentGroupingEval,
      booleanGateValue,conjunction,clauseLiteralAssignment,indexedClauseFlags,
      indexedClauseInput]
  | branch g l r il ir =>
    change (∃ s : Assignment 2,∀ c∈[
      groupingTraversalConstraintWith certificate l (fun i => inputIndex P 2 (wire i)) (auxIndex P 2 0),
      groupingTraversalConstraintWith certificate r (fun i => inputIndex P 2 (wire i)) (auxIndex P 2 1),
      groupingIndexedGateConstraint certificate g (inputIndex P 2 out)
        [⟨auxIndex P 2 0,false⟩,⟨auxIndex P 2 1,false⟩]],
      c.relation (joinAssignment x s)) ↔ _
    simp only [List.forall_mem_cons,List.not_mem_nil,forall_false,il,ir,
      grouping_binary_gate_relation_with,joinAssignment_input,joinAssignment_aux,currentGroupingEval]
    constructor
    · rintro ⟨s,hl,hr,ho⟩
      rw [hl,hr] at ho
      exact ho.1
    · intro ho
      let s : Assignment 2 := Fin.cases (currentGroupingEval l (fun i => x (wire i)))
        (fun _ => currentGroupingEval r (fun i => x (wire i)))
      exact ⟨s, rfl, rfl, ho, fun _ => trivial⟩

theorem grouping_traversal_qubo_encodes_with (certificate : GroupingTraversalGateCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (groupingTraversalConstraintWith certificate e wire out).auxiliaryCount) =>
      (groupingTraversalConstraintWith certificate e wire out).qubo.eval (joinAssignment x s))
      (fun x => x out = currentGroupingEval e (fun i => x (wire i))) := by
  have he := (groupingTraversalConstraintWith certificate e wire out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans (grouping_traversal_relation_with certificate e wire out x)⟩

theorem groupingTraversalConstraint_reassembled {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    groupingTraversalConstraintWith boolean_gate_encodes e wire out =
      groupingTraversalConstraint e wire out := by
  induction e generalizing P with
  | constant v => rfl
  | literal i negative => rfl
  | branch g left right il ir =>
    simp only [groupingTraversalConstraintWith, groupingTraversalConstraint]
    let lift := inputIndex P 2
    let localGate := indexedGateConstraint g (lift out)
      [⟨auxIndex P 2 0, false⟩, ⟨auxIndex P 2 1, false⟩]
    let assemble (children : CompiledConstraint (P + 2) × CompiledConstraint (P + 2)) :
        CompiledConstraint P :=
      let cs := [children.1, children.2, localGate]
      { auxiliaryCount := 2 + constraintFamilyAuxiliaryCount cs
        qubo := existentialPrimaryQubo P 2 _ (constraintFamilyQubo cs)
        relation := fun x => ∃ s : Assignment 2, ∀ c ∈ cs, c.relation (joinAssignment x s)
        certificate := existential_primary_encodes P 2 _ _ _ (constraint_family_encodes cs) }
    let w := fun i => lift (wire i)
    let before := (groupingTraversalConstraintWith boolean_gate_encodes left w (auxIndex P 2 0),
      groupingTraversalConstraintWith boolean_gate_encodes right w (auxIndex P 2 1))
    let after := (groupingTraversalConstraint left w (auxIndex P 2 0),
      groupingTraversalConstraint right w (auxIndex P 2 1))
    have same : before = after := Prod.ext (il w (auxIndex P 2 0)) (ir w (auxIndex P 2 1))
    exact congrArg assemble same

theorem grouping_traversal_qubo_encodes_reassembled {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (groupingTraversalConstraint e wire out).auxiliaryCount) =>
      (groupingTraversalConstraint e wire out).qubo.eval (joinAssignment x s))
      (fun x => x out = currentGroupingEval e (fun i => x (wire i))) := by
  rw [← groupingTraversalConstraint_reassembled]
  exact grouping_traversal_qubo_encodes_with boolean_gate_encodes e wire out

end CryptoQUBO
