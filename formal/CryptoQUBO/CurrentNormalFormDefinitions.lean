module
public import CryptoQUBO.NormalForms
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentIntroLiteralValue {n : Nat} (literal : IndexedClauseLiteral n)
    (x : Assignment n) : Bool := Bool.xor (x literal.input) literal.negated

def currentIntroConjunct {n : Nat} (row : List (IndexedClauseLiteral n))
    (x : Assignment n) : Bool :=
  conjunction row.length (clauseLiteralAssignment (indexedClauseFlags row) (indexedClauseInput row x))

def currentIntroExactKCNF {n r : Nat} (k : Nat)
    (rows : Fin r → List (IndexedClauseLiteral n)) : Prop := ∀ i, (rows i).length=k

def currentIntroDistinctVariableKCNF {n r : Nat} (k : Nat)
    (rows : Fin r → List (IndexedClauseLiteral n)) : Prop :=
  ∀ i, (rows i).length=k ∧ ((rows i).map (fun literal=>literal.input)).Nodup

def currentIntroSatisfyingAssignments {n : Nat} (formula : Assignment n → Bool) :
    Assignment n → Prop := fun x=>formula x=true

theorem current_intro_literal_positive {n : Nat} (i : Fin n) (x : Assignment n) :
    currentIntroLiteralValue ⟨i,false⟩ x=x i := by
  change Bool.xor (x i) false=x i;cases x i <;> rfl

theorem current_intro_literal_negative {n : Nat} (i : Fin n) (x : Assignment n) :
    currentIntroLiteralValue ⟨i,true⟩ x= !(x i) := by
  change Bool.xor (x i) true= !(x i);cases x i <;> rfl

theorem current_intro_assignment_boolean {n : Nat} (x : Assignment n) (i : Fin n) :
    x i=false ∨ x i=true := by cases x i <;> simp

theorem current_intro_formula_boolean {n : Nat} (formula : Assignment n → Bool) (x : Assignment n) :
    formula x=false ∨ formula x=true := by cases formula x <;> simp

theorem current_intro_conjunction_true (n : Nat) (x : Assignment n) :
    conjunction n x=true ↔ ∀ i, x i=true := by
  induction n with
  | zero => simp [conjunction]
  | succ n ih =>
    rw [conjunction,Bool.and_eq_true,ih]
    constructor
    · rintro ⟨h0,hs⟩ i; exact Fin.cases h0 hs i
    · intro h; exact ⟨h 0,fun i=>h i.succ⟩

theorem current_intro_conjunct_true {n : Nat} (row : List (IndexedClauseLiteral n))
    (x : Assignment n) :
    currentIntroConjunct row x=true ↔ ∀ literal ∈ row, currentIntroLiteralValue literal x=true := by
  induction row with
  | nil => simp [currentIntroConjunct,conjunction]
  | cons literal row ih =>
    change (currentIntroLiteralValue literal x && currentIntroConjunct row x)=true ↔ _
    simp only [Bool.and_eq_true,ih,List.forall_mem_cons]

theorem current_intro_cnf_definition {n r : Nat}
    (rows : Fin r → List (IndexedClauseLiteral n)) (x : Assignment n) :
    normalFormValue .andGate .orGate rows x=true ↔
      ∀ i, ∃ literal ∈ rows i, currentIntroLiteralValue literal x=true := by
  change conjunction r (fun i=>indexedClauseHolds (rows i) x)=true ↔ _
  rw [current_intro_conjunction_true]
  exact forall_congr' (fun i=>indexed_clause_holds_iff (rows i) x)

theorem current_intro_disjunction_true (n : Nat) (x : Assignment n) :
    disjunction n x=true ↔ ∃ i, x i=true := by
  induction n with
  | zero => simp [disjunction]
  | succ n ih =>
    rw [disjunction,Bool.or_eq_true,ih]
    constructor
    · rintro (h0|⟨i,hi⟩)
      · exact ⟨0,h0⟩
      · exact ⟨i.succ,hi⟩
    · rintro ⟨i,hi⟩
      refine Fin.cases ?_ (fun j=>?_) i hi
      · exact fun h=>Or.inl h
      · exact fun h=>Or.inr ⟨j,h⟩

theorem current_intro_dnf_definition {n r : Nat}
    (rows : Fin r → List (IndexedClauseLiteral n)) (x : Assignment n) :
    normalFormValue .orGate .andGate rows x=true ↔
      ∃ i, ∀ literal ∈ rows i, currentIntroLiteralValue literal x=true := by
  change disjunction r (fun i=>currentIntroConjunct (rows i) x)=true ↔ _
  rw [current_intro_disjunction_true]
  exact exists_congr (fun i=>current_intro_conjunct_true (rows i) x)

theorem current_intro_exact_k_cnf_arity {n r : Nat} (k : Nat)
    (rows : Fin r → List (IndexedClauseLiteral n)) (h : currentIntroExactKCNF k rows) :
    ∀ i, (rows i).length=k := h

theorem current_intro_original_distinct_variable_k_cnf {n r : Nat} (k : Nat)
    (rows : Fin r → List (IndexedClauseLiteral n)) (h : currentIntroDistinctVariableKCNF k rows) :
    currentIntroExactKCNF k rows := fun i=>(h i).1

theorem current_intro_original_distinct_variable_count {n r : Nat} (k : Nat)
    (rows : Fin r → List (IndexedClauseLiteral n)) (h : currentIntroDistinctVariableKCNF k rows) :
    ∀ i, ((rows i).map (fun literal=>literal.input)).length=k ∧
      ((rows i).map (fun literal=>literal.input)).Nodup := by
  intro i;exact ⟨by rw [List.length_map];exact (h i).1,(h i).2⟩

def currentIntroExampleRows : Fin 2 → List (IndexedClauseLiteral 2) :=
  Fin.cases [⟨0,false⟩,⟨1,false⟩] (Fin.cases [⟨0,true⟩,⟨1,false⟩] Fin.elim0)

theorem current_intro_cnf_example_literal (x y : Bool) :
    normalFormValue .andGate .orGate currentIntroExampleRows (Fin.cases x (Fin.cases y Fin.elim0))=
      ((x || y) && (!x || y)) := by cases x <;> cases y <;> rfl

theorem current_intro_cnf_example_value (x y : Bool) :
    normalFormValue .andGate .orGate currentIntroExampleRows (Fin.cases x (Fin.cases y Fin.elim0))=y := by
  rw [current_intro_cnf_example_literal];cases x <;> cases y <;> rfl

theorem current_intro_cnf_example_exact_arity : currentIntroExactKCNF 2 currentIntroExampleRows := by
  intro i;refine Fin.cases rfl (fun j=>?_) i
  exact Fin.cases rfl (fun t=>Fin.elim0 t) j

theorem current_intro_dnf_example_literal (x y : Bool) :
    normalFormValue .orGate .andGate currentIntroExampleRows (Fin.cases x (Fin.cases y Fin.elim0))=
      ((x && y) || (!x && y)) := by cases x <;> cases y <;> rfl

theorem current_intro_dnf_example_value (x y : Bool) :
    normalFormValue .orGate .andGate currentIntroExampleRows (Fin.cases x (Fin.cases y Fin.elim0))=y := by
  rw [current_intro_dnf_example_literal];cases x <;> cases y <;> rfl

theorem current_intro_anf_example_literal (x y : Bool) :
    normalFormValue .xorGate .andGate currentIntroExampleRows (Fin.cases x (Fin.cases y Fin.elim0))=
      Bool.xor (x && y) (!x && y) := by cases x <;> cases y <;> rfl

theorem current_intro_anf_example_value (x y : Bool) :
    normalFormValue .xorGate .andGate currentIntroExampleRows (Fin.cases x (Fin.cases y Fin.elim0))=y := by
  rw [current_intro_anf_example_literal];cases x <;> cases y <;> rfl

theorem current_intro_anf_definition {n r : Nat}
    (rows : Fin r → List (IndexedClauseLiteral n)) (x : Assignment n) :
    normalFormValue .xorGate .andGate rows x=
      parity r (fun i=>currentIntroConjunct (rows i) x) := rfl

theorem current_intro_pes_definition {n r : Nat}
    (rows : Fin r → List (IndexedClauseLiteral n)) (x : Assignment n) :
    normalFormValue .andGate .xorGate rows x=true ↔
      ∀ i, parity (rows i).length
        (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x))=true :=
  current_intro_conjunction_true r _

theorem current_intro_min_term_exact {n : Nat} (formula : Assignment n → Bool) (x : Assignment n) :
    currentIntroSatisfyingAssignments formula x ↔ formula x=true := Iff.rfl

theorem current_intro_min_term_complete_valuation {n : Nat} (formula : Assignment n → Bool)
    (x : Assignment n) (h : currentIntroSatisfyingAssignments formula x) :
    formula x=true ∧ ∀ i, x i=false ∨ x i=true := ⟨h,current_intro_assignment_boolean x⟩

theorem current_intro_cnf_qubo_all_witnesses {n r : Nat}
    (rows : Fin r → List (IndexedClauseLiteral n)) :
    Encodes (fun (x : Assignment n) a=>(normalFormQubo .andGate .orGate rows).eval (joinAssignment x a))
      (fun x=>∀ i, ∃ literal ∈ rows i, currentIntroLiteralValue literal x=true) := by
  have h:=normal_form_encodes .andGate .orGate rows
  exact ⟨h.nonnegative,fun x=>(h.zero_iff x).trans (current_intro_cnf_definition rows x)⟩

theorem current_intro_dnf_qubo_all_witnesses {n r : Nat}
    (rows : Fin r → List (IndexedClauseLiteral n)) :
    Encodes (fun (x : Assignment n) a=>(normalFormQubo .orGate .andGate rows).eval (joinAssignment x a))
      (fun x=>∃ i, ∀ literal ∈ rows i, currentIntroLiteralValue literal x=true) := by
  have h:=normal_form_encodes .orGate .andGate rows
  exact ⟨h.nonnegative,fun x=>(h.zero_iff x).trans (current_intro_dnf_definition rows x)⟩

theorem current_intro_pes_qubo_all_witnesses {n r : Nat}
    (rows : Fin r → List (IndexedClauseLiteral n)) :
    Encodes (fun (x : Assignment n) a=>(normalFormQubo .andGate .xorGate rows).eval (joinAssignment x a))
      (fun x=>∀ i, parity (rows i).length
        (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x))=true) := by
  have h:=normal_form_encodes .andGate .xorGate rows
  exact ⟨h.nonnegative,fun x=>(h.zero_iff x).trans (current_intro_pes_definition rows x)⟩

end CryptoQUBO
