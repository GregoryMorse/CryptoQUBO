module
public import CryptoQUBO.CurrentBooleanGroupingSource
public import CryptoQUBO.BooleanDataflow
public import CryptoQUBO.ObservedCircuit
public import CryptoQUBO.CurrentConjunctionSource
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def currentMethodAssignments : (n : Nat) → List (Assignment n)
  | 0 => [Fin.elim0]
  | n+1 => (currentMethodAssignments n).map (fun x => Fin.cases false x) ++
      (currentMethodAssignments n).map (fun x => Fin.cases true x)

theorem current_method_assignments_length (n : Nat) :
    (currentMethodAssignments n).length = 2^n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [currentMethodAssignments,ih,Nat.pow_succ,Nat.mul_two]

theorem current_method_assignments_complete (n : Nat) (x : Assignment n) :
    x ∈ currentMethodAssignments n := by
  induction n with
  | zero =>
    have hx : x=Fin.elim0 := by funext i; exact Fin.elim0 i
    simp [currentMethodAssignments,hx]
  | succ n ih =>
    have ht := ih (fun i => x i.succ)
    have hx := boolean_basis_head_tail n x
    simp only [currentMethodAssignments]
    cases hb : x 0
    · rw [← hx,hb]
      exact List.mem_append.mpr (Or.inl (List.mem_map.mpr ⟨_,ht,rfl⟩))
    · rw [← hx,hb]
      exact List.mem_append.mpr (Or.inr (List.mem_map.mpr ⟨_,ht,rfl⟩))

def currentMethodEquivalent {n : Nat} (f g : Assignment n → Bool) : Bool :=
  (currentMethodAssignments n).all (fun x => decide (f x=g x))

theorem current_method_equivalence_certificate {n : Nat} (f g : Assignment n → Bool) :
    currentMethodEquivalent f g = true ↔ ∀ x, f x=g x := by
  simp only [currentMethodEquivalent,List.all_eq_true,decide_eq_true_eq]
  constructor
  · intro h x; exact h x (current_method_assignments_complete n x)
  · intro h x _; exact h x

def currentMethodNodeCount {n : Nat} : BooleanBasisExpr n → Nat
  | .constant _ | .input _ => 1
  | .negate e => 1+currentMethodNodeCount e
  | .conjoin l r | .disjoin l r => 1+currentMethodNodeCount l+currentMethodNodeCount r

def currentMethodVerifyRows {n : Nat} (e : BooleanBasisExpr n) : Nat :=
  (currentMethodAssignments n).length * currentMethodNodeCount e

theorem current_method_explicit_table_work (n : Nat) (e : BooleanBasisExpr n) :
    currentMethodVerifyRows e = 2^n * currentMethodNodeCount e := by
  rw [currentMethodVerifyRows,current_method_assignments_length]

theorem current_method_verified_heuristic {n : Nat} (e e' : BooleanBasisExpr n)
    (h : currentMethodEquivalent (booleanBasisEval e) (booleanBasisEval e')=true) :
    ∀ x, booleanBasisEval e x=booleanBasisEval e' x :=
  (current_method_equivalence_certificate _ _).mp h

def currentMethodForbiddenLiterals {n : Nat} (model : Assignment n) :
    List (IndexedClauseLiteral n) := List.ofFn (fun i => ⟨i,model i⟩)

theorem current_method_forbidden_clause {n : Nat} (model z : Assignment n) :
    indexedClauseHolds (currentMethodForbiddenLiterals model) z = true ↔ z≠model := by
  rw [indexed_clause_holds_iff]
  simp only [currentMethodForbiddenLiterals,List.mem_ofFn]
  constructor
  · rintro ⟨literal,⟨i,rfl⟩,hi⟩ hz
    rw [hz] at hi
    cases model i <;> simp at hi
  · intro hz
    have hd : ∃ i, z i≠model i :=
      Classical.byContradiction (fun h => hz (funext (fun i =>
        Classical.byContradiction (fun hi => h ⟨i,hi⟩))))
    obtain ⟨i,hi⟩ := hd
    refine ⟨⟨i,model i⟩,⟨i,rfl⟩,?_⟩
    cases h0 : z i <;> cases h1 : model i <;> simp_all

def currentMethodForbiddenConstraint {n : Nat} (model : Assignment n) :
    CompiledConstraint n where
  auxiliaryCount := indexedClauseAuxiliaryCount (currentMethodForbiddenLiterals model)
  qubo := indexedClauseQubo (currentMethodForbiddenLiterals model)
  relation := fun z => z≠model
  certificate := by
    have h := indexed_clause_encodes (currentMethodForbiddenLiterals model)
    refine ⟨h.nonnegative,?_⟩
    intro z
    exact (h.zero_iff z).trans (current_method_forbidden_clause model z)

def currentMethodPredicateConstraints {n : Nat} (p : Assignment n → Bool) :
    List (CompiledConstraint n) :=
  ((currentMethodAssignments n).filter (fun model => !(p model))).map
    currentMethodForbiddenConstraint

theorem current_method_predicate_CNF {n : Nat} (p : Assignment n → Bool)
    (z : Assignment n) :
    (∀ c∈currentMethodPredicateConstraints p, c.relation z) ↔ p z=true := by
  simp only [currentMethodPredicateConstraints,List.forall_mem_map,List.mem_filter,
    currentMethodForbiddenConstraint]
  constructor
  · intro h
    cases hz : p z
    · have hf := h z ⟨current_method_assignments_complete n z,by simp [hz]⟩
      exact False.elim (hf rfl)
    · rfl
  · intro hz model hm he
    subst model
    simp [hz] at hm

theorem current_method_predicate_matrix_encodes {n : Nat} (p : Assignment n → Bool) :
    Encodes
      (fun (z : Assignment n)
        (s : Assignment (constraintFamilyAuxiliaryCount (currentMethodPredicateConstraints p))) =>
        (constraintFamilyQubo (currentMethodPredicateConstraints p)).eval (joinAssignment z s))
      (fun z => p z=true) := by
  have h := constraint_family_encodes (currentMethodPredicateConstraints p)
  refine ⟨h.nonnegative,?_⟩
  intro z
  exact (h.zero_iff z).trans (current_method_predicate_CNF p z)

theorem current_method_predicate_clause_bound {n : Nat} (p : Assignment n → Bool) :
    (currentMethodPredicateConstraints p).length ≤ 2^n := by
  simp only [currentMethodPredicateConstraints,List.length_map]
  rw [← current_method_assignments_length]
  exact List.length_filter_le _ _

def currentMethodMarkerCheck {n m : Nat} (f : Assignment n → Assignment m)
    (z : Assignment (n+m)) : Bool :=
  (List.ofFn fun i => decide (z (auxIndex n m i) =
    f (fun j => z (inputIndex n m j)) i)).all id

theorem current_method_marker_check {n m : Nat} (f : Assignment n → Assignment m)
    (z : Assignment (n+m)) : currentMethodMarkerCheck f z=true ↔
      ∀ i, z (auxIndex n m i)=f (fun j => z (inputIndex n m j)) i := by
  simp [currentMethodMarkerCheck,List.all_eq_true,List.mem_ofFn]

theorem current_method_marker_on_inputs {n m : Nat} (f : Assignment n → Assignment m)
    (x : Assignment n) (y : Assignment m) :
    currentMethodMarkerCheck f (joinAssignment x y)=true ↔ y=f x := by
  rw [current_method_marker_check]
  simp only [joinAssignment_input,joinAssignment_aux]
  exact ⟨fun h => funext h,fun h i => congrFun h i⟩

theorem current_method_marker_reconstruction {n m : Nat} (f : Assignment n → Assignment m)
    (z : Assignment (n+m)) (h : currentMethodMarkerCheck f z=true) :
    z = joinAssignment (fun i => z (inputIndex n m i))
      (f (fun i => z (inputIndex n m i))) := by
  have hm := (current_method_marker_check f z).mp h
  have hs := join_assignment_split n m z
  have hy : (fun i => z (auxIndex n m i))=f (fun i => z (inputIndex n m i)) := funext hm
  rw [hy] at hs
  exact hs.symm

theorem current_method_marker_matrix_pairs {n m : Nat} (f : Assignment n → Assignment m) :
    Encodes
      (fun (xy : Assignment n × Assignment m)
        (s : Assignment (constraintFamilyAuxiliaryCount
          (currentMethodPredicateConstraints (currentMethodMarkerCheck f)))) =>
        (constraintFamilyQubo (currentMethodPredicateConstraints (currentMethodMarkerCheck f))).eval
          (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => xy.2=f xy.1) := by
  have h := current_method_predicate_matrix_encodes (currentMethodMarkerCheck f)
  refine ⟨?_,?_⟩
  · intro xy s; exact h.nonnegative (joinAssignment xy.1 xy.2) s
  · intro xy
    exact (h.zero_iff (joinAssignment xy.1 xy.2)).trans
      (current_method_marker_on_inputs f xy.1 xy.2)

theorem current_method_marker_witness {n m : Nat} (f : Assignment n → Assignment m)
    (x : Assignment n) : ∃ s, (constraintFamilyQubo
      (currentMethodPredicateConstraints (currentMethodMarkerCheck f))).eval
        (joinAssignment (joinAssignment x (f x)) s)=0 :=
  (current_method_marker_matrix_pairs f).zero_iff (x,f x) |>.mpr rfl

theorem current_method_marker_zero_outputs {n : Nat} (f : Assignment n → Assignment 0)
    (z : Assignment (n+0)) : currentMethodMarkerCheck f z=true := by
  simp [currentMethodMarkerCheck]

theorem current_method_marker_zero_inputs {m : Nat} (f : Assignment 0 → Assignment m)
    (y : Assignment m) :
    currentMethodMarkerCheck f (joinAssignment Fin.elim0 y)=true ↔ y=f Fin.elim0 :=
  current_method_marker_on_inputs f Fin.elim0 y

structure CurrentMethodPresolve (n k : Nat) (p : Assignment n → Bool)
    (q : Assignment k → Bool) where
  project : Assignment n → Assignment k
  reconstruct : Assignment k → Assignment n
  sound : ∀ x, p x=true → q (project x)=true
  complete : ∀ y, q y=true → p (reconstruct y)=true

theorem current_method_presolve_equisatisfiable {n k : Nat}
    {p : Assignment n → Bool} {q : Assignment k → Bool}
    (c : CurrentMethodPresolve n k p q) :
    (∃ x,p x=true) ↔ ∃ y,q y=true := by
  constructor
  · rintro ⟨x,hx⟩; exact ⟨c.project x,c.sound x hx⟩
  · rintro ⟨y,hy⟩; exact ⟨c.reconstruct y,c.complete y hy⟩

theorem current_method_presolve_reconstruction {n k : Nat}
    {p : Assignment n → Bool} {q : Assignment k → Bool}
    (c : CurrentMethodPresolve n k p q) (y : Assignment k) (hy : q y=true) :
    p (c.reconstruct y)=true := c.complete y hy

theorem current_method_acyclic_markers {n k : Nat} (c : BooleanDataflow n k)
    (z : Assignment (n+k)) : DataflowRelation c z ↔
      z=dataflowEvaluation c (circuitInitialAssignment n k z) :=
  dataflow_relation_iff_evaluation c z

theorem current_method_circuit_markers {n k : Nat} (c : BooleanCircuit n k) :
    Encodes
      (fun (z : Assignment (n+k)) (s : Assignment (circuitAuxiliaryCount c)) =>
        (circuitStateQubo c).eval (joinAssignment z s))
      (fun z => z=circuitEvaluation c (circuitInitialAssignment n k z)) :=
  circuit_state_qubo_encodes c

theorem current_method_observed_outputs {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) :
    Encodes
      (fun (xy : Assignment n × Assignment m)
        (s : Assignment (observedCircuitAuxiliaryCount c outputs)) =>
        (observedCircuitQubo c outputs).eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => ∀ i,xy.2 i=circuitEvaluation c xy.1 (outputs i)) :=
  observed_circuit_qubo_encodes_pairs c outputs

theorem current_method_direct_sum_square (n : Nat) :
    Encodes (fun (x : Assignment n) (s : Assignment 0) =>
      (parityBitsQubo n 0 (n : Int)).eval (joinAssignment x s))
      (fun x => conjunction n x=true) := conjunctionQubo_correct n

theorem current_method_marker_free_conjunction (n : Nat) :
    ∃ q : Quadratic (n+0), Encodes
      (fun (x : Assignment n) (s : Assignment 0) => q.eval (joinAssignment x s))
      (fun x => conjunction n x=true) :=
  ⟨allPairedConjunctionQubo n,all_paired_conjunction_encodes n⟩

theorem current_method_grouped_gate_encoding {n : Nat} (g : BooleanGateKind)
    (output : Fin n) (inputs : List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (booleanGateAuxiliaryCount g inputs.length)) =>
        (indexedGateQubo g output inputs).eval (joinAssignment x s))
      (fun x => x output=booleanGateValue g inputs.length
        (clauseLiteralAssignment (indexedClauseFlags inputs) (indexedClauseInput inputs x))) :=
  indexed_gate_encodes g output inputs

def currentMethodBinaryGateCNF (g : BooleanGateKind) (r a b : Bool) : Bool :=
  match g with
  | .andGate => ((!r || a) && (!r || b)) && (r || !a || !b)
  | .orGate => ((r || !a) && (r || !b)) && (!r || a || b)
  | .xorGate => (((a || b || !r) && (a || !b || r)) &&
      (!a || b || r)) && (!a || !b || !r)

theorem current_method_binary_Tseitin (g : BooleanGateKind) (r a b : Bool) :
    currentMethodBinaryGateCNF g r a b=true ↔ r=currentGenericPair g a b := by
  cases g <;> cases r <;> cases a <;> cases b <;> decide

theorem current_method_NOT_Tseitin (r a : Bool) :
    ((r || a) && (!r || !a))=true ↔ r=(!a) := by
  cases r <;> cases a <;> decide

theorem current_method_conjunction_presolve (n : Nat) :
    Nonempty (CurrentMethodPresolve n 0 (conjunction n) (fun _ => true)) := by
  refine ⟨⟨(fun _ => Fin.elim0),(fun _ _ => true),(fun _ _ => rfl),?_⟩⟩
  intro y _
  exact (conjunction_true_iff_all n (fun _ => true)).mpr (fun _ => rfl)

theorem current_method_equivalent_output_markers {n m : Nat}
    (f g : Assignment n → Assignment m) (h : ∀ x i, f x i=g x i)
    (z : Assignment (n+m)) : currentMethodMarkerCheck f z=currentMethodMarkerCheck g z := by
  have he : f=g := funext (fun x => funext (h x))
  rw [he]

def currentMethodPredicateClauses {n : Nat} (p : Assignment n → Bool) :
    List (List (IndexedClauseLiteral n)) :=
  ((currentMethodAssignments n).filter (fun model => !(p model))).map
    currentMethodForbiddenLiterals

theorem current_method_predicate_literal_CNF {n : Nat} (p : Assignment n → Bool)
    (z : Assignment n) :
    (∀ cs∈currentMethodPredicateClauses p,indexedClauseHolds cs z=true) ↔ p z=true := by
  simp only [currentMethodPredicateClauses,List.forall_mem_map]
  simp only [current_method_forbidden_clause]
  simpa only [currentMethodPredicateConstraints,List.forall_mem_map,
    currentMethodForbiddenConstraint] using current_method_predicate_CNF p z

def currentMethodPullbackClause {n k : Nat} (w : Fin k → Fin n)
    (cs : List (IndexedClauseLiteral k)) : List (IndexedClauseLiteral n) :=
  cs.map (fun c => ⟨w c.input,c.negated⟩)

theorem current_method_pullback_clause {n k : Nat} (w : Fin k → Fin n)
    (cs : List (IndexedClauseLiteral k)) (z : Assignment n) :
    indexedClauseHolds (currentMethodPullbackClause w cs) z=true ↔
      indexedClauseHolds cs (fun i => z (w i))=true := by
  simp only [indexed_clause_holds_iff,currentMethodPullbackClause,List.mem_map]
  constructor
  · rintro ⟨c,⟨d,hd,rfl⟩,hv⟩; exact ⟨d,hd,hv⟩
  · rintro ⟨d,hd,hv⟩; exact ⟨⟨w d.input,d.negated⟩,⟨d,hd,rfl⟩,hv⟩

def currentMethodGateClauses {n : Nat} (output : Fin n) (g : CircuitGate n) :
    List (List (IndexedClauseLiteral n)) :=
  (currentMethodPredicateClauses (fun z : Assignment (g.arity+1) =>
    decide (z 0=booleanGateValue g.kind g.arity
      (clauseLiteralAssignment g.negations (fun i => z i.succ))))).map
    (currentMethodPullbackClause (Fin.cases output g.inputWires))

theorem current_method_gate_literal_CNF {n : Nat} (output : Fin n) (g : CircuitGate n)
    (z : Assignment n) :
    (∀ cs∈currentMethodGateClauses output g,indexedClauseHolds cs z=true) ↔
      z output=circuitGateValue g z := by
  simp only [currentMethodGateClauses,List.forall_mem_map,current_method_pullback_clause]
  rw [current_method_predicate_literal_CNF]
  change decide (z output=circuitGateValue g z)=true ↔ z output=circuitGateValue g z
  exact ⟨fun h => of_decide_eq_true h,fun h => decide_eq_true h⟩

theorem current_method_pullback_CNF {n k : Nat} (w : Fin k → Fin n)
    (clauses : List (List (IndexedClauseLiteral k))) (z : Assignment n) :
    (∀ cs∈clauses.map (currentMethodPullbackClause w),indexedClauseHolds cs z=true) ↔
      ∀ cs∈clauses,indexedClauseHolds cs (fun i => z (w i))=true := by
  simp only [List.forall_mem_map,current_method_pullback_clause]

def currentMethodCircuitClauses {n : Nat} :
    {k : Nat} → BooleanCircuit n k → List (List (IndexedClauseLiteral (n+k)))
  | _,.empty => []
  | _,.append prior g => currentMethodGateClauses (Fin.last _) (liftCircuitGate g) ++
      (currentMethodCircuitClauses prior).map (currentMethodPullbackClause Fin.castSucc)

theorem current_method_full_Tseitin_CNF {n k : Nat} (c : BooleanCircuit n k)
    (z : Assignment (n+k)) :
    (∀ cs∈currentMethodCircuitClauses c,indexedClauseHolds cs z=true) ↔ CircuitRelation c z := by
  induction c with
  | empty => simp [currentMethodCircuitClauses,CircuitRelation]
  | @append k prior g ih =>
    rw [currentMethodCircuitClauses,List.forall_mem_append,current_method_gate_literal_CNF,
      current_method_pullback_CNF,lifted_circuit_gate_value]
    have hi := ih (circuitPrefixAssignment z)
    change (z (Fin.last _) = circuitGateValue g (circuitPrefixAssignment z) ∧
      (∀ cs∈currentMethodCircuitClauses prior,
        indexedClauseHolds cs (circuitPrefixAssignment z)=true)) ↔ _
    rw [hi]
    exact and_comm

theorem current_method_binary_gate_clause_bound {n : Nat} (output : Fin n)
    (g : CircuitGate n) (hg : g.arity=2) :
    (currentMethodGateClauses output g).length ≤ 8 := by
  simp only [currentMethodGateClauses,currentMethodPredicateClauses,List.length_map]
  have h := List.length_filter_le (fun model : Assignment (g.arity+1) =>
    !(decide (model 0=booleanGateValue g.kind g.arity
      (clauseLiteralAssignment g.negations (fun i => model i.succ)))))
    (currentMethodAssignments (g.arity+1))
  rw [current_method_assignments_length] at h
  have hb : 2^(g.arity+1)=8 := by rw [hg]
  have hb' : 2^(g.arity+1)≤8 := by rw [hb]; exact Nat.le_refl 8
  exact Nat.le_trans h hb'

def currentMethodReverseTuple (n : Nat) (x : Assignment n) : Assignment n :=
  fun i => x i.rev

theorem current_method_reverse_tuple_twice (n : Nat) (x : Assignment n) :
    currentMethodReverseTuple n (currentMethodReverseTuple n x)=x := by
  funext i
  simp [currentMethodReverseTuple]

theorem current_method_printed_descending_markers {n m : Nat}
    (f : Assignment n → Assignment m) (x : Assignment n) (y : Assignment m) :
    currentMethodMarkerCheck
      (fun a => currentMethodReverseTuple m (f (currentMethodReverseTuple n a)))
      (joinAssignment x y)=true ↔
    currentMethodReverseTuple m y=f (currentMethodReverseTuple n x) := by
  rw [current_method_marker_on_inputs]
  constructor
  · intro h
    rw [h,current_method_reverse_tuple_twice]
  · intro h
    have he := congrArg (currentMethodReverseTuple m) h
    rw [current_method_reverse_tuple_twice] at he
    exact he

theorem current_method_printed_input_output_coordinates (n m : Nat)
    (x : Assignment n) (y : Assignment m) :
    (∀ i : Fin n,joinAssignment x y (inputIndex n m i)=x i) ∧
    (∀ j : Fin m,joinAssignment x y (auxIndex n m j)=y j) := by
  exact ⟨fun i => joinAssignment_input x y i,fun j => joinAssignment_aux x y j⟩

end CryptoQUBO
