module
public import Mathlib.Data.List.OfFn

/-! The finite Tseitin construction lists the forbidden gate rows, pulls them
back to circuit wires and appends one unit clause per asserted output. Gate
rows have one literal per input and one for the output. Binary-circuit
clauses therefore have at most three literals. The clauses characterize the
circuit trace and output assertions even when output wires repeat.
The presolve contract preserves satisfiability and reconstructs witnesses. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

abbrev Assignment (n : Nat) := Fin n → Bool

def natBit (b : Bool) : Nat := if b then 1 else 0

def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)

def parity : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => Bool.xor (x 0) (parity arity (fun i => x i.succ))

def disjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => x 0 || disjunction arity (fun i => x i.succ)

def conjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => true
  | arity + 1, x => x 0 && conjunction arity (fun i => x i.succ)

def clauseLiteralAssignment {n : Nat} (flags x : Assignment n) : Assignment n :=
  fun i => Bool.xor (x i) (flags i)

structure IndexedClauseLiteral (n : Nat) where
  input : Fin n
  negated : Bool

def indexedClauseInput {n : Nat} (cs : List (IndexedClauseLiteral n))
    (x : Assignment n) : Assignment cs.length :=
  fun i => x (cs.get i).input

def indexedClauseFlags {n : Nat} (cs : List (IndexedClauseLiteral n)) :
    Assignment cs.length := fun i => (cs.get i).negated

def indexedClauseHolds {n : Nat} (cs : List (IndexedClauseLiteral n))
    (x : Assignment n) : Bool :=
  disjunction cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))

theorem indexed_clause_holds_iff {n : Nat} (cs : List (IndexedClauseLiteral n))
    (x : Assignment n) :
    indexedClauseHolds cs x = true ↔
      ∃ literal ∈ cs, Bool.xor (x literal.input) literal.negated = true := by
  induction cs with
  | nil => simp [indexedClauseHolds,disjunction]
  | cons literal cs ih =>
    change (Bool.xor (x literal.input) literal.negated || indexedClauseHolds cs x) = true ↔ _
    simp [Bool.or_eq_true,ih]

inductive BooleanGateKind where
  | orGate | andGate | xorGate
  deriving DecidableEq

def booleanGateValue (g : BooleanGateKind) (k : Nat) (x : Assignment k) : Bool :=
  match g with
  | .orGate => disjunction k x
  | .andGate => conjunction k x
  | .xorGate => parity k x

structure CircuitGate (n : Nat) where
  kind : BooleanGateKind
  arity : Nat
  inputWires : Fin arity → Fin n
  negations : Assignment arity

def circuitGateValue {n : Nat} (g : CircuitGate n) (z : Assignment n) : Bool :=
  booleanGateValue g.kind g.arity
    (clauseLiteralAssignment g.negations (fun i => z (g.inputWires i)))

def circuitPrefixAssignment {n : Nat} (z : Assignment (n+1)) : Assignment n :=
  fun i => z i.castSucc

inductive BooleanCircuit (n : Nat) : Nat → Type where
  | empty : BooleanCircuit n 0
  | append {k : Nat} (prior : BooleanCircuit n k) (gate : CircuitGate (n+k)) :
      BooleanCircuit n (k+1)

def CircuitRelation {n : Nat} :
    {k : Nat} → BooleanCircuit n k → Assignment (n+k) → Prop
  | _,.empty,_ => True
  | _,.append prior g,z =>
    CircuitRelation prior (circuitPrefixAssignment z) ∧
      z (Fin.last _) = circuitGateValue g (circuitPrefixAssignment z)

def liftCircuitGate {n : Nat} (g : CircuitGate n) : CircuitGate (n+1) where
  kind := g.kind
  arity := g.arity
  inputWires := fun i => (g.inputWires i).castSucc
  negations := g.negations

theorem lifted_circuit_gate_value {n : Nat} (g : CircuitGate n) (z : Assignment (n+1)) :
    circuitGateValue (liftCircuitGate g) z =
      circuitGateValue g (circuitPrefixAssignment z) := by
  rfl

def olderCircuitParityNodes {n : Nat} : {k : Nat} → BooleanCircuit n k → Nat
  | _, .empty => 0
  | _, .append prior gate => olderCircuitParityNodes prior +
      (match gate.kind with | .xorGate => 1 | _ => 0)

def OlderBinaryCircuit {n : Nat} : {k : Nat} → BooleanCircuit n k → Prop
  | _, .empty => True
  | _, .append prior gate => OlderBinaryCircuit prior ∧ gate.arity = 2

theorem boolean_basis_head_tail (n : Nat) (x : Assignment (n+1)) :
    Fin.cases (x 0) (fun i=>x i.succ)=x := by
  funext i
  refine Fin.cases ?_ (fun j=>?_) i <;> rfl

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

def currentMethodPredicateClauses {n : Nat} (p : Assignment n → Bool) :
    List (List (IndexedClauseLiteral n)) :=
  ((currentMethodAssignments n).filter (fun model => !(p model))).map
    currentMethodForbiddenLiterals

theorem current_method_predicate_literal_CNF {n : Nat} (p : Assignment n → Bool)
    (z : Assignment n) :
    (∀ cs ∈ currentMethodPredicateClauses p, indexedClauseHolds cs z = true) ↔
      p z = true := by
  simp only [currentMethodPredicateClauses, List.forall_mem_map,
    current_method_forbidden_clause]
  constructor
  · intro h
    cases hz : p z
    · exact False.elim (h z (List.mem_filter.mpr
        ⟨current_method_assignments_complete n z, by simp [hz]⟩) rfl)
    · rfl
  · intro hz model hm he
    subst model
    simpa [hz] using (List.mem_filter.mp hm).2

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

-- Give the clause traversal its own matcher, as in its canonical module.
set_option bootstrap.genMatcherCode false in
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
  exact Nat.le_trans h (Nat.le_of_eq hb)

def currentMethodCircuitAssertionClauses {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    List (List (IndexedClauseLiteral (n+k))) :=
  currentMethodCircuitClauses c ++ List.ofFn (fun i => [⟨outputs i, !(target i)⟩])

theorem current_method_output_unit_clause {n : Nat} (wire : Fin n)
    (value : Bool) (z : Assignment n) :
    indexedClauseHolds [⟨wire,!value⟩] z = true ↔ z wire = value := by
  rw [indexed_clause_holds_iff]
  simp only [List.mem_singleton,exists_eq_left]
  cases value <;> cases z wire <;> decide

theorem current_method_circuit_assertion_clauses_relation {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
    (target : Assignment m) (z : Assignment (n+k)) :
    (∀ row ∈ currentMethodCircuitAssertionClauses c outputs target,
      indexedClauseHolds row z = true) ↔
      CircuitRelation c z ∧ ∀ i, z (outputs i) = target i := by
  simp only [currentMethodCircuitAssertionClauses,List.forall_mem_append,
    current_method_full_Tseitin_CNF,List.mem_ofFn]
  constructor
  · rintro ⟨hc,ho⟩
    exact ⟨hc,fun i => (current_method_output_unit_clause _ _ _).mp (ho _ ⟨i,rfl⟩)⟩
  · rintro ⟨hc,ho⟩
    refine ⟨hc,?_⟩
    rintro row ⟨i,rfl⟩
    exact (current_method_output_unit_clause _ _ _).mpr (ho i)

theorem older_gate_clause_literal_count {n : Nat} (output : Fin n) (g : CircuitGate n)
    (row : List (IndexedClauseLiteral n)) (h : row ∈ currentMethodGateClauses output g) :
    row.length = g.arity + 1 := by
  obtain ⟨cs, hc, rfl⟩ := List.mem_map.mp h
  obtain ⟨model, _, rfl⟩ := List.mem_map.mp hc
  simp [currentMethodPullbackClause, currentMethodForbiddenLiterals]

theorem older_binary_circuit_clause_arity {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) (row : List (IndexedClauseLiteral (n+k)))
    (h : row ∈ currentMethodCircuitClauses c) : row.length ≤ 3 := by
  induction c with
  | empty => simp [currentMethodCircuitClauses] at h
  | @append k prior gate ih =>
    obtain ⟨hp, hg⟩ := binary
    rcases List.mem_append.mp h with h | h
    · have he := older_gate_clause_literal_count _ _ row h
      simpa [liftCircuitGate, hg] using Nat.le_of_eq he
    · obtain ⟨cs, hc, rfl⟩ := List.mem_map.mp h
      simpa [currentMethodPullbackClause] using ih hp cs hc

theorem older_binary_assertion_clause_arity {n k m : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) (outputs : Fin m → Fin (n+k)) (target : Assignment m)
    (row : List (IndexedClauseLiteral (n+k)))
    (h : row ∈ currentMethodCircuitAssertionClauses c outputs target) : row.length ≤ 3 := by
  rcases List.mem_append.mp h with h | h
  · exact older_binary_circuit_clause_arity c binary row h
  · obtain ⟨i, rfl⟩ := List.mem_ofFn.mp h
    simp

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

end CryptoQUBO
