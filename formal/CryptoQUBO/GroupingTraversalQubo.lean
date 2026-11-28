module
public import CryptoQUBO.CurrentBooleanGroupingSource
public import CryptoQUBO.NormalForms
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem grouping_binary_gate_relation {P : Nat} (g : BooleanGateKind)
    (out a b : Fin P) (x : Assignment P) :
    (indexedGateConstraint g out [⟨a,false⟩,⟨b,false⟩]).relation x ↔
      x out = currentGenericPair g (x a) (x b) := by
  cases g <;> simp [indexedGateConstraint,booleanGateValue,currentGenericPair,
    conjunction,disjunction,parity,clauseLiteralAssignment,indexedClauseFlags,
    indexedClauseInput]

/-- Concrete depth-first traversal. Both children share the same lifted input
    frame; their output wires are fresh and hidden jointly with all local auxiliaries. -/
def groupingTraversalConstraint {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) : CompiledConstraint P :=
  match e with
  | .constant v => indexedGateConstraint (if v then .andGate else .orGate) out []
  | .literal i negative => indexedGateConstraint .andGate out [⟨wire i,negative⟩]
  | .branch g l r =>
    let lift := inputIndex P 2
    let cs := [groupingTraversalConstraint l (fun i => lift (wire i)) (auxIndex P 2 0),
      groupingTraversalConstraint r (fun i => lift (wire i)) (auxIndex P 2 1),
      indexedGateConstraint g (lift out) [⟨auxIndex P 2 0,false⟩,⟨auxIndex P 2 1,false⟩]]
    { auxiliaryCount := 2+constraintFamilyAuxiliaryCount cs
      qubo := existentialPrimaryQubo P 2 _ (constraintFamilyQubo cs)
      relation := fun x => ∃ s : Assignment 2,∀ c∈cs,c.relation (joinAssignment x s)
      certificate := existential_primary_encodes P 2 _ _ _ (constraint_family_encodes cs) }

theorem grouping_traversal_relation {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) (x : Assignment P) :
    (groupingTraversalConstraint e wire out).relation x ↔
      x out = currentGroupingEval e (fun i => x (wire i)) := by
  induction e generalizing P with
  | constant v =>
    cases v <;> simp [groupingTraversalConstraint,indexedGateConstraint,currentGroupingEval,
      booleanGateValue,conjunction,disjunction]
  | literal i negative =>
    simp [groupingTraversalConstraint,indexedGateConstraint,currentGroupingEval,
      booleanGateValue,conjunction,clauseLiteralAssignment,indexedClauseFlags,
      indexedClauseInput]
  | branch g l r il ir =>
    change (∃ s : Assignment 2,∀ c∈[
      groupingTraversalConstraint l (fun i => inputIndex P 2 (wire i)) (auxIndex P 2 0),
      groupingTraversalConstraint r (fun i => inputIndex P 2 (wire i)) (auxIndex P 2 1),
      indexedGateConstraint g (inputIndex P 2 out)
        [⟨auxIndex P 2 0,false⟩,⟨auxIndex P 2 1,false⟩]],
      c.relation (joinAssignment x s)) ↔ _
    simp only [List.forall_mem_cons,List.not_mem_nil,forall_false,il,ir,
      grouping_binary_gate_relation,joinAssignment_input,joinAssignment_aux,currentGroupingEval]
    constructor
    · rintro ⟨s,hl,hr,ho⟩
      rw [hl,hr] at ho
      exact ho.1
    · intro ho
      let s : Assignment 2 := Fin.cases (currentGroupingEval l (fun i => x (wire i)))
        (fun _ => currentGroupingEval r (fun i => x (wire i)))
      exact ⟨s, rfl, rfl, ho, fun _ => trivial⟩

theorem grouping_traversal_qubo_encodes {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (groupingTraversalConstraint e wire out).auxiliaryCount) =>
      (groupingTraversalConstraint e wire out).qubo.eval (joinAssignment x s))
      (fun x => x out = currentGroupingEval e (fun i => x (wire i))) := by
  have he := (groupingTraversalConstraint e wire out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans (grouping_traversal_relation e wire out x)⟩

def groupingSimplifiedConstraint {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) : CompiledConstraint P where
  auxiliaryCount := (groupingTraversalConstraint (currentGroupingSimplify e) wire out).auxiliaryCount
  qubo := (groupingTraversalConstraint (currentGroupingSimplify e) wire out).qubo
  relation := fun x => x out = currentGroupingEval e (fun i => x (wire i))
  certificate := by
    have he := grouping_traversal_qubo_encodes (currentGroupingSimplify e) wire out
    refine ⟨he.nonnegative,fun x => (he.zero_iff x).trans ?_⟩
    rw [current_grouping_depth_first_eval]

def groupingFoldExpression {n : Nat} (g : BooleanGateKind) :
    List (CurrentGroupingExpr n) → CurrentGroupingExpr n
  | [] => .constant (currentGenericIdentity g)
  | e::es => .branch g e (groupingFoldExpression g es)

theorem grouping_fold_expression_eval {n : Nat} (g : BooleanGateKind)
    (es : List (CurrentGroupingExpr n)) (x : Assignment n) :
    currentGroupingEval (groupingFoldExpression g es) x = currentGroupingListEval g es x := by
  induction es with
  | nil => rfl
  | cons e es ih => simp only [groupingFoldExpression,currentGroupingEval,currentGroupingListEval,ih]

def groupingNormalFormExpression {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) : CurrentGroupingExpr n :=
  groupingFoldExpression outer (List.ofFn (fun i => groupingFoldExpression inner
    ((rows i).map (fun literal => CurrentGroupingExpr.literal literal.input literal.negated))))

theorem grouping_normal_form_expression_eval {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) :
    currentGroupingEval (groupingNormalFormExpression outer inner rows) x =
      normalFormValue outer inner rows x := by
  have hfinite : ∀ (m : Nat) (g : BooleanGateKind) (es : Fin m → CurrentGroupingExpr n),
      currentGroupingListEval g (List.ofFn es) x =
        booleanGateValue g m (fun i => currentGroupingEval (es i) x) := by
    intro m
    induction m with
    | zero => intro g es; cases g <;> rfl
    | succ m ih =>
      intro g es
      rw [List.ofFn_succ]
      cases g <;> simp [currentGroupingListEval,currentGenericPair,ih,
        booleanGateValue,conjunction,disjunction,parity]
  rw [groupingNormalFormExpression,grouping_fold_expression_eval,hfinite]
  unfold normalFormValue
  congr 1
  funext i
  have hrow : (rows i).map (fun literal => CurrentGroupingExpr.literal literal.input literal.negated) =
      List.ofFn (fun j : Fin (rows i).length =>
        CurrentGroupingExpr.literal (rows i)[j.val].input (rows i)[j.val].negated) := by
    calc
      _ = (List.ofFn (fun j : Fin (rows i).length => (rows i)[j.val])).map
          (fun literal => CurrentGroupingExpr.literal literal.input literal.negated) := by
        rw [List.ofFn_getElem]
      _ = _ := List.map_ofFn
  rw [grouping_fold_expression_eval,hrow,hfinite]
  rfl

/-- All four named forms: CNF=(and,or),DNF=(or,and),ANF=(xor,and),PES=(and,xor).
    Empty/duplicate/signed rows are retained by the same finite traversal. -/
theorem grouping_normal_form_qubo_encodes {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (groupingSimplifiedConstraint (groupingNormalFormExpression outer inner rows) wire out).auxiliaryCount) =>
      (groupingSimplifiedConstraint (groupingNormalFormExpression outer inner rows) wire out).qubo.eval
        (joinAssignment x s))
      (fun x => x out = normalFormValue outer inner rows (fun i => x (wire i))) := by
  have he := (groupingSimplifiedConstraint (groupingNormalFormExpression outer inner rows) wire out).certificate
  refine ⟨he.nonnegative,fun x => (he.zero_iff x).trans ?_⟩
  change (x out = currentGroupingEval (groupingNormalFormExpression outer inner rows)
    (fun i => x (wire i))) ↔ _
  rw [grouping_normal_form_expression_eval]

end CryptoQUBO
