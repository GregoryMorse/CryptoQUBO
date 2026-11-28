module
public import CryptoQUBO.AllClauses
@[expose] public section
namespace CryptoQUBO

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

abbrev indexedClauseAuxiliaryCount {n : Nat} (cs : List (IndexedClauseLiteral n)) : Nat :=
  (cs.length-1).log2

def indexedClauseWires {n : Nat} (cs : List (IndexedClauseLiteral n)) :
    Fin (cs.length+indexedClauseAuxiliaryCount cs) → Fin (n+indexedClauseAuxiliaryCount cs) :=
  fun i =>
    if h : i.val < cs.length then
      inputIndex n (indexedClauseAuxiliaryCount cs) (cs.get ⟨i.val,h⟩).input
    else
      auxIndex n (indexedClauseAuxiliaryCount cs)
        ⟨i.val-cs.length,by have hi := i.isLt; omega⟩

theorem indexed_clause_wires_assignment {n : Nat} (cs : List (IndexedClauseLiteral n))
    (x : Assignment n) (s : Assignment (indexedClauseAuxiliaryCount cs)) :
    (fun i => joinAssignment x s (indexedClauseWires cs i)) =
      joinAssignment (indexedClauseInput cs x) s := by
  funext i
  by_cases hi : i.val < cs.length
  · simp [indexedClauseWires,hi,joinAssignment,indexedClauseInput,inputIndex]
  · have hn : ¬ n+(i.val-cs.length) < n := by omega
    simp [indexedClauseWires,hi,joinAssignment,auxIndex,hn]

def indexedClauseQubo {n : Nat} (cs : List (IndexedClauseLiteral n)) :
    Quadratic (n+indexedClauseAuxiliaryCount cs) :=
  termsCompile (reindexTerms (indexedClauseWires cs)
    (quadraticTermList (optimalSignedClauseQubo cs.length (indexedClauseFlags cs))))

theorem indexed_clause_qubo_eval {n : Nat} (cs : List (IndexedClauseLiteral n))
    (x : Assignment n) (s : Assignment (indexedClauseAuxiliaryCount cs)) :
    (indexedClauseQubo cs).eval (joinAssignment x s) =
      (optimalSignedClauseQubo cs.length (indexedClauseFlags cs)).eval
        (joinAssignment (indexedClauseInput cs x) s) := by
  rw [indexedClauseQubo,termsCompile_correct,reindex_terms_eval,
    indexed_clause_wires_assignment,quadratic_term_list_eval]

theorem indexed_clause_unit_cost {n : Nat} (cs : List (IndexedClauseLiteral n)) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (indexedClauseAuxiliaryCount cs)) =>
        (indexedClauseQubo cs).eval (joinAssignment x s))
      (fun x => if indexedClauseHolds cs x then 0 else 1) := by
  have hc := optimal_signed_clause_unit_cost cs.length (indexedClauseFlags cs)
  refine ⟨?_,?_⟩
  · intro x s
    rw [indexed_clause_qubo_eval]
    exact hc.lower_bound (indexedClauseInput cs x) s
  · intro x
    obtain ⟨s,hs⟩ := hc.attained (indexedClauseInput cs x)
    exact ⟨s,by rw [indexed_clause_qubo_eval]; exact hs⟩

theorem indexed_clause_encodes {n : Nat} (cs : List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (indexedClauseAuxiliaryCount cs)) =>
        (indexedClauseQubo cs).eval (joinAssignment x s))
      (fun x => indexedClauseHolds cs x = true) :=
  unit_cost_encodes _ _ (indexed_clause_unit_cost cs)

theorem indexed_empty_clause_cost {n : Nat} (x : Assignment n)
    (s : Assignment (indexedClauseAuxiliaryCount ([] : List (IndexedClauseLiteral n)))) :
    (indexedClauseQubo ([] : List (IndexedClauseLiteral n))).eval (joinAssignment x s) = 1 := by
  have hc := indexed_clause_unit_cost ([] : List (IndexedClauseLiteral n))
  obtain ⟨s',hs'⟩ := hc.attained x
  have he : s' = s := by funext i; exact Fin.elim0 i
  rw [he] at hs'
  simpa [indexedClauseHolds,disjunction] using hs'


theorem indexed_clause_holds_iff {n : Nat} (cs : List (IndexedClauseLiteral n))
    (x : Assignment n) :
    indexedClauseHolds cs x = true ↔
      ∃ literal ∈ cs, Bool.xor (x literal.input) literal.negated = true := by
  induction cs with
  | nil => simp [indexedClauseHolds,disjunction]
  | cons literal cs ih =>
    change (Bool.xor (x literal.input) literal.negated || indexedClauseHolds cs x) = true ↔ _
    simp [Bool.or_eq_true,ih]

theorem indexed_clause_tautology {n : Nat} (cs : List (IndexedClauseLiteral n))
    (a b : IndexedClauseLiteral n) (ha : a ∈ cs) (hb : b ∈ cs)
    (hv : a.input = b.input) (hp : a.negated ≠ b.negated) (x : Assignment n) :
    indexedClauseHolds cs x = true := by
  rw [indexed_clause_holds_iff]
  have hvalue : Bool.xor (x a.input) a.negated = true ∨
      Bool.xor (x b.input) b.negated = true := by
    rw [← hv]
    cases x a.input <;> cases h0 : a.negated <;> cases h1 : b.negated <;> simp_all
  rcases hvalue with hvalue | hvalue
  · exact ⟨a,ha,hvalue⟩
  · exact ⟨b,hb,hvalue⟩

theorem indexed_tautological_clause_zero_auxiliary {n : Nat}
    (cs : List (IndexedClauseLiteral n))
    (a b : IndexedClauseLiteral n) (ha : a ∈ cs) (hb : b ∈ cs)
    (hv : a.input = b.input) (hp : a.negated ≠ b.negated) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment 0) =>
        (termsCompile ([] : List (QTerm (n+0)))).eval (joinAssignment x s))
      (fun x => if indexedClauseHolds cs x then 0 else 1) := by
  refine ⟨?_,?_⟩
  · intro x s
    simp [indexed_clause_tautology cs a b ha hb hv hp x,termsCompile_correct,termsEval]
  · intro x
    exact ⟨(fun _ => false),by
      simp [indexed_clause_tautology cs a b ha hb hv hp x,termsCompile_correct,termsEval]⟩

end CryptoQUBO
