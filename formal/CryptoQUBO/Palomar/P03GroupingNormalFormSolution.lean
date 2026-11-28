module
public import CryptoQUBO.GroupingTraversalQubo

@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

def GroupingIndexedGateCertificate : Prop :=
  ∀ {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)),
    Encodes
      (fun (x : Assignment n) (s : Assignment (booleanGateAuxiliaryCount g cs.length)) =>
        (indexedGateQubo g output cs).eval (joinAssignment x s))
      (fun x => x output = booleanGateValue g cs.length
        (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)))

def groupingIndexedGateConstraint (certificate : GroupingIndexedGateCertificate) {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) : CompiledConstraint n where
  auxiliaryCount := booleanGateAuxiliaryCount g cs.length
  qubo := indexedGateQubo g output cs
  relation := fun x => x output = booleanGateValue g cs.length
    (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
  certificate := certificate g output cs

structure GroupingAssemblyCertificate : Prop where
  family : ∀ {n : Nat} (cs : List (CompiledConstraint n)),
      Encodes
        (fun (x : Assignment n) (s : Assignment (constraintFamilyAuxiliaryCount cs)) =>
          (constraintFamilyQubo cs).eval (joinAssignment x s))
        (fun x => ∀ c ∈ cs, c.relation x)
  hide : ∀ (n k m : Nat)
      (q : Quadratic ((n+k)+m)) (relation : Assignment (n+k) → Prop)
      (_he : Encodes
        (fun (z : Assignment (n+k)) (s : Assignment m) =>
          q.eval (joinAssignment z s)) relation),
      Encodes
        (fun (x : Assignment n) (a : Assignment (k+m)) =>
          (existentialPrimaryQubo n k m q).eval (joinAssignment x a))
        (fun x => ∃ r : Assignment k, relation (joinAssignment x r))

theorem groupingAssemblyCertificate : GroupingAssemblyCertificate :=
  ⟨constraint_family_encodes, existential_primary_encodes⟩

def groupingNormalTraversal (certificate : GroupingIndexedGateCertificate)
    (assembly : GroupingAssemblyCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) : CompiledConstraint P :=
  match e with
  | .constant v => groupingIndexedGateConstraint certificate (if v then .andGate else .orGate) out []
  | .literal i negative => groupingIndexedGateConstraint certificate .andGate out [⟨wire i,negative⟩]
  | .branch g l r =>
    let lift := inputIndex P 2
    let cs := [groupingNormalTraversal certificate assembly l (fun i => lift (wire i)) (auxIndex P 2 0),
      groupingNormalTraversal certificate assembly r (fun i => lift (wire i)) (auxIndex P 2 1),
      groupingIndexedGateConstraint certificate g (lift out) [⟨auxIndex P 2 0,false⟩,⟨auxIndex P 2 1,false⟩]]
    { auxiliaryCount := 2+constraintFamilyAuxiliaryCount cs
      qubo := existentialPrimaryQubo P 2 _ (constraintFamilyQubo cs)
      relation := fun x => ∃ s : Assignment 2,∀ c∈cs,c.relation (joinAssignment x s)
      certificate := assembly.hide P 2 _ _ _ (assembly.family cs) }

theorem groupingNormalTraversal_reassembled {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    groupingNormalTraversal indexed_gate_encodes groupingAssemblyCertificate e wire out =
      groupingTraversalConstraint e wire out := by
  induction e generalizing P with
  | constant v => rfl
  | literal i negative => rfl
  | branch g left right il ir =>
    simp only [groupingNormalTraversal, groupingTraversalConstraint]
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
    let traverse := groupingNormalTraversal indexed_gate_encodes groupingAssemblyCertificate (n := n)
    let before := (traverse left w (auxIndex P 2 0), traverse right w (auxIndex P 2 1))
    let after := (groupingTraversalConstraint left w (auxIndex P 2 0),
      groupingTraversalConstraint right w (auxIndex P 2 1))
    have same : before = after := Prod.ext (il w (auxIndex P 2 0)) (ir w (auxIndex P 2 1))
    exact congrArg assemble same

theorem grouping_normal_traversal_encodes (certificate : GroupingIndexedGateCertificate)
    (assembly : GroupingAssemblyCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (groupingNormalTraversal certificate assembly e wire out).auxiliaryCount) =>
      (groupingNormalTraversal certificate assembly e wire out).qubo.eval (joinAssignment x s))
      (fun x => x out = currentGroupingEval e (fun i => x (wire i))) := by
  have hc : @Eq GroupingIndexedGateCertificate (@certificate) (@indexed_gate_encodes) :=
    Subsingleton.elim _ _
  have ha : assembly = groupingAssemblyCertificate := Subsingleton.elim _ _
  subst certificate assembly
  rw [groupingNormalTraversal_reassembled]
  exact grouping_traversal_qubo_encodes e wire out

def groupingSimplifiedConstraintUsing (certificate : GroupingIndexedGateCertificate)
    (assembly : GroupingAssemblyCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) : CompiledConstraint P where
  auxiliaryCount := (groupingNormalTraversal certificate assembly (currentGroupingSimplify e) wire out).auxiliaryCount
  qubo := (groupingNormalTraversal certificate assembly (currentGroupingSimplify e) wire out).qubo
  relation := fun x => x out = currentGroupingEval e (fun i => x (wire i))
  certificate := by
    have he := grouping_normal_traversal_encodes certificate assembly (currentGroupingSimplify e) wire out
    refine ⟨he.nonnegative,fun x => (he.zero_iff x).trans ?_⟩
    rw [current_grouping_depth_first_eval]


theorem grouping_normal_form_qubo_encodes_with (certificate : GroupingIndexedGateCertificate)
    (assembly : GroupingAssemblyCertificate) {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (groupingSimplifiedConstraintUsing certificate assembly (groupingNormalFormExpression outer inner rows) wire out).auxiliaryCount) =>
      (groupingSimplifiedConstraintUsing certificate assembly (groupingNormalFormExpression outer inner rows) wire out).qubo.eval
        (joinAssignment x s))
      (fun x => x out = normalFormValue outer inner rows (fun i => x (wire i))) := by
  have he := (groupingSimplifiedConstraintUsing certificate assembly (groupingNormalFormExpression outer inner rows) wire out).certificate
  refine ⟨he.nonnegative,fun x => (he.zero_iff x).trans ?_⟩
  change (x out = currentGroupingEval (groupingNormalFormExpression outer inner rows)
    (fun i => x (wire i))) ↔ _
  rw [grouping_normal_form_expression_eval]

theorem groupingSimplifiedConstraintUsing_reassembled {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    groupingSimplifiedConstraintUsing indexed_gate_encodes groupingAssemblyCertificate e wire out =
      groupingSimplifiedConstraint e wire out := by
  let describe (c : CompiledConstraint P)
      (h : Encodes (fun (x : Assignment P) (s : Assignment c.auxiliaryCount) =>
        c.qubo.eval (joinAssignment x s)) (fun x => x out = currentGroupingEval e (fun i => x (wire i)))) :
      CompiledConstraint P :=
    ⟨c.auxiliaryCount, c.qubo, _, h⟩
  have replaceTraversal (c d : CompiledConstraint P) (same : c = d) h₁ h₂ :
      describe c h₁ = describe d h₂ := by
    subst d
    rfl
  exact replaceTraversal _ _ (groupingNormalTraversal_reassembled (currentGroupingSimplify e) wire out) _ _

theorem grouping_normal_form_qubo_encodes_reassembled {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (groupingSimplifiedConstraint (groupingNormalFormExpression outer inner rows) wire out).auxiliaryCount) =>
      (groupingSimplifiedConstraint (groupingNormalFormExpression outer inner rows) wire out).qubo.eval
        (joinAssignment x s))
      (fun x => x out = normalFormValue outer inner rows (fun i => x (wire i))) := by
  rw [← groupingSimplifiedConstraintUsing_reassembled]
  exact grouping_normal_form_qubo_encodes_with indexed_gate_encodes groupingAssemblyCertificate
    outer inner rows wire out

end CryptoQUBO
