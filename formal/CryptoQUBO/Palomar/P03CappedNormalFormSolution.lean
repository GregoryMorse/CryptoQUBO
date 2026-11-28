module
public import CryptoQUBO.CappedNormalForms

@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

structure CappedNormalFormCertificates : Prop where
  assertion : ∀ (g : BooleanGateKind) (k : Nat),
      Encodes
        (fun (x : Assignment k) (s : Assignment (booleanAssertionAuxiliaryCount g k)) =>
          (booleanAssertionQubo g k).eval (joinAssignment x s))
        (fun x => booleanGateValue g k x = true)
  gate : ∀ (g : BooleanGateKind) (k : Nat),
      Encodes
        (fun (z : Assignment (k+1)) (s : Assignment (booleanGateAuxiliaryCount g k)) =>
          (booleanGateQubo g k).eval (joinAssignment z s))
        (fun z => z 0 = booleanGateValue g k (fun i => z i.succ))
  pullback : ∀ (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (relation : Assignment k → Prop)
    (_he : Encodes (fun (z : Assignment k) (s : Assignment m) =>
      q.eval (joinAssignment z s)) relation),
      Encodes (fun (x : Assignment n) (s : Assignment m) =>
        (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s))
        (fun x => relation (fun i => x (w i)))
  flip : ∀ (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) (relation : Assignment n → Prop)
    (_he : Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
      relation),
      Encodes
        (fun (x : Assignment n) (s : Assignment m) => (flipInputQubo n m flags q).eval (joinAssignment x s))
        (fun x => relation (clauseLiteralAssignment flags x))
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

section

variable (proofs : CappedNormalFormCertificates)

def pullbackCompiledConstraintUsing {n k : Nat} (w : Fin k → Fin n)
    (c : CompiledConstraint k) : CompiledConstraint n where
  auxiliaryCount := c.auxiliaryCount
  qubo := pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo
  relation := fun x => c.relation (fun i => x (w i))
  certificate := proofs.pullback n k c.auxiliaryCount w c.qubo
    c.relation c.certificate

def flipCompiledConstraintUsing {n : Nat} (flags : Assignment n)
    (c : CompiledConstraint n) : CompiledConstraint n where
  auxiliaryCount := c.auxiliaryCount
  qubo := flipInputQubo n c.auxiliaryCount flags c.qubo
  relation := fun x => c.relation (clauseLiteralAssignment flags x)
  certificate := proofs.flip n c.auxiliaryCount flags c.qubo
    c.relation c.certificate

def booleanAssertionConstraintUsing (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint k where
  auxiliaryCount := booleanAssertionAuxiliaryCount g k
  qubo := booleanAssertionQubo g k
  relation := fun x => booleanGateValue g k x = true
  certificate := proofs.assertion g k

def booleanGateConstraintUsing (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint (k+1) where
  auxiliaryCount := booleanGateAuxiliaryCount g k
  qubo := booleanGateQubo g k
  relation := fun z => z 0 = booleanGateValue g k (fun i => z i.succ)
  certificate := proofs.gate g k

def cappedParityAssertionUsing {P : Nat} (cs : List (IndexedClauseLiteral P)) : CompiledConstraint P :=
  pullbackCompiledConstraintUsing proofs (fun i => (cs.get i).input)
    (flipCompiledConstraintUsing proofs (indexedClauseFlags cs) (booleanAssertionConstraintUsing proofs .xorGate cs.length))

def cappedParityConstraintUsing (limit : Nat) (valid : 3≤limit) {P : Nat}
    (cs : List (IndexedClauseLiteral P)) : CompiledConstraint P :=
  if active : limit<cs.length then
    let first := (⟨auxIndex P 1 0,true⟩ : IndexedClauseLiteral (P+1)) ::
      cappedLiftLiterals (cs.take (limit-1))
    let tail := cappedLiftLiterals (cs.drop (limit-1)) ++ [⟨auxIndex P 1 0,false⟩]
    let family := [cappedParityAssertionUsing proofs first,cappedParityConstraintUsing limit valid tail]
    { auxiliaryCount := 1+constraintFamilyAuxiliaryCount family
      qubo := existentialPrimaryQubo P 1 _ (constraintFamilyQubo family)
      relation := fun x => ∃ s : Assignment 1,∀ c∈family,c.relation (joinAssignment x s)
      certificate := proofs.hide P 1 _ _ _ (proofs.family family) }
  else cappedParityAssertionUsing proofs cs
termination_by cs.length
decreasing_by
  simp only [List.length_append,List.length_singleton,cappedLiftLiterals,List.length_map,List.length_drop]
  omega

theorem cappedParityConstraintUsing_reassembled (limit : Nat) (valid : 3 ≤ limit)
    {P : Nat} (cs : List (IndexedClauseLiteral P)) :
    cappedParityConstraintUsing proofs limit valid cs = cappedParityConstraint limit valid cs := by
  rw [cappedParityConstraintUsing, cappedParityConstraint]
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
    exact congrArg assemble (cappedParityConstraintUsing_reassembled limit valid tail)
  · simp only [dite_eq_right active]
    rfl
termination_by cs.length
decreasing_by
  simp only [List.length_append,List.length_singleton,cappedLiftLiterals,List.length_map,List.length_drop]
  omega

def cappedUniformAssertionUsing (limit : Nat) (valid : 3≤limit) (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint k :=
  match g with
  | .xorGate => cappedParityConstraintUsing proofs limit valid (List.ofFn (fun i => ⟨i,false⟩))
  | _ => booleanAssertionConstraintUsing proofs g k

def cappedUniformGateUsing (limit : Nat) (valid : 3≤limit) (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint (k+1) :=
  match g with
  | .xorGate => cappedParityConstraintUsing proofs limit valid
      (⟨0,true⟩::List.ofFn (fun i : Fin k => ⟨i.succ,false⟩))
  | _ => booleanGateConstraintUsing proofs g k

def cappedNormalFormRowUsing {n k : Nat} (limit : Nat) (valid : 3≤limit) (inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (i : Fin k) : CompiledConstraint (n+k) :=
  pullbackCompiledConstraintUsing proofs (normalFormRowMap rows i)
    (flipCompiledConstraintUsing proofs (normalFormRowFlags rows i)
      (cappedUniformGateUsing proofs limit valid inner (rows i).length))

def cappedNormalFormOuterUsing (n k limit : Nat) (valid : 3≤limit) (outer : BooleanGateKind) :
    CompiledConstraint (n+k) :=
  pullbackCompiledConstraintUsing proofs (auxIndex n k) (cappedUniformAssertionUsing proofs limit valid outer k)

def cappedNormalFormConstraintsUsing {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) :
    List (CompiledConstraint (n+k)) :=
  cappedNormalFormOuterUsing proofs n k limit valid outer :: List.ofFn (cappedNormalFormRowUsing proofs limit valid inner rows)

private theorem cappedUniformAssertionUsing_reassembled (limit : Nat) (valid : 3 ≤ limit)
    (g : BooleanGateKind) (k : Nat) :
    cappedUniformAssertionUsing proofs limit valid g k = cappedUniformAssertion limit valid g k := by
  cases g
  · rfl
  · rfl
  · exact cappedParityConstraintUsing_reassembled proofs limit valid _

private theorem cappedUniformGateUsing_reassembled (limit : Nat) (valid : 3 ≤ limit)
    (g : BooleanGateKind) (k : Nat) :
    cappedUniformGateUsing proofs limit valid g k = cappedUniformGate limit valid g k := by
  cases g
  · rfl
  · rfl
  · exact cappedParityConstraintUsing_reassembled proofs limit valid _

theorem cappedNormalFormConstraintsUsing_reassembled {n k : Nat} (limit : Nat) (valid : 3 ≤ limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) :
    cappedNormalFormConstraintsUsing proofs limit valid outer inner rows =
      cappedNormalFormConstraints limit valid outer inner rows := by
  have outer_eq : cappedNormalFormOuterUsing proofs n k limit valid outer =
      cappedNormalFormOuter n k limit valid outer :=
    congrArg (pullbackCompiledConstraint (auxIndex n k))
      (cappedUniformAssertionUsing_reassembled proofs limit valid outer k)
  have rows_eq : cappedNormalFormRowUsing proofs limit valid inner rows = cappedNormalFormRow limit valid inner rows := by
    funext i
    exact congrArg (fun c =>
      pullbackCompiledConstraint (normalFormRowMap rows i) (flipCompiledConstraint (normalFormRowFlags rows i) c))
      (cappedUniformGateUsing_reassembled proofs limit valid inner (rows i).length)
  exact congrArg₂ List.cons outer_eq (congrArg List.ofFn rows_eq)

theorem capped_normal_form_existential_relation_using {n k : Nat} (limit : Nat)
    (valid : 3 ≤ limit) (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) :
    (∃ r : Assignment k, ∀ c ∈ cappedNormalFormConstraintsUsing proofs limit valid outer inner rows,
      c.relation (joinAssignment x r)) ↔ normalFormValue outer inner rows x = true := by
  rw [cappedNormalFormConstraintsUsing_reassembled]
  exact capped_normal_form_existential_relation limit valid outer inner rows x

def cappedNormalFormConstraintUsing {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) : CompiledConstraint n where
  auxiliaryCount := k+constraintFamilyAuxiliaryCount (cappedNormalFormConstraintsUsing proofs limit valid outer inner rows)
  qubo := existentialPrimaryQubo n k _ (constraintFamilyQubo (cappedNormalFormConstraintsUsing proofs limit valid outer inner rows))
  relation := fun x => normalFormValue outer inner rows x=true
  certificate := by
    have he := proofs.hide n k _ _ _
      (proofs.family (cappedNormalFormConstraintsUsing proofs limit valid outer inner rows))
    exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
      (capped_normal_form_existential_relation_using proofs limit valid outer inner rows x)⟩

theorem capped_normal_form_qubo_encodes_using {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes (fun (x : Assignment n)
      (s : Assignment (cappedNormalFormConstraintUsing proofs limit valid outer inner rows).auxiliaryCount) =>
      (cappedNormalFormConstraintUsing proofs limit valid outer inner rows).qubo.eval (joinAssignment x s))
      (fun x => normalFormValue outer inner rows x=true) :=
  (cappedNormalFormConstraintUsing proofs limit valid outer inner rows).certificate

theorem cappedNormalFormConstraintUsing_reassembled {n k : Nat} (limit : Nat) (valid : 3 ≤ limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) :
    cappedNormalFormConstraintUsing proofs limit valid outer inner rows =
      cappedNormalFormConstraint limit valid outer inner rows := by
  let build (cs : List (CompiledConstraint (n+k)))
      (h : Encodes (fun (x : Assignment n) (s : Assignment (k+constraintFamilyAuxiliaryCount cs)) =>
        (existentialPrimaryQubo n k _ (constraintFamilyQubo cs)).eval (joinAssignment x s))
        (fun x => normalFormValue outer inner rows x = true)) : CompiledConstraint n :=
    ⟨k+constraintFamilyAuxiliaryCount cs, existentialPrimaryQubo n k _ (constraintFamilyQubo cs), _, h⟩
  have bind (a b : List (CompiledConstraint (n+k))) (he : a = b) h₁ h₂ :
      build a h₁ = build b h₂ := by
    subst b
    rfl
  exact bind _ _ (cappedNormalFormConstraintsUsing_reassembled proofs limit valid outer inner rows) _ _

end

theorem cappedNormalFormCertificates : CappedNormalFormCertificates where
  assertion := boolean_assertion_encodes
  gate := boolean_gate_encodes
  pullback := pullback_primary_encodes
  flip := flip_input_encodes
  family := constraint_family_encodes
  hide := existential_primary_encodes

theorem capped_normal_form_qubo_encodes_reassembled {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes (fun (x : Assignment n)
      (s : Assignment (cappedNormalFormConstraint limit valid outer inner rows).auxiliaryCount) =>
      (cappedNormalFormConstraint limit valid outer inner rows).qubo.eval (joinAssignment x s))
      (fun x => normalFormValue outer inner rows x=true) := by
  rw [← cappedNormalFormConstraintUsing_reassembled cappedNormalFormCertificates]
  exact capped_normal_form_qubo_encodes_using cappedNormalFormCertificates limit valid outer inner rows

end CryptoQUBO
