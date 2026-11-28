module
public import CryptoQUBO.QuadraticCompiler
@[expose] public section
namespace CryptoQUBO

def reindexTerm {n m : Nat} (index : Fin n → Fin m) : QTerm n → QTerm m
  | .constant v => .constant v
  | .linear v i => .linear v (index i)
  | .product v i j => .product v (index i) (index j)

def scaleTerm {n : Nat} (weight : Int) : QTerm n → QTerm n
  | .constant v => .constant (weight * v)
  | .linear v i => .linear (weight * v) i
  | .product v i j => .product (weight * v) i j

def reindexTerms {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) : List (QTerm m) :=
  ts.map (reindexTerm index)

def scaleTerms {n : Nat} (weight : Int) (ts : List (QTerm n)) : List (QTerm n) :=
  ts.map (scaleTerm weight)

theorem reindex_term_eval {n m : Nat} (index : Fin n → Fin m)
    (t : QTerm n) (x : Assignment m) :
    termEval x (reindexTerm index t) = termEval (fun i => x (index i)) t := by
  cases t <;> rfl

theorem scale_term_eval {n : Nat} (weight : Int) (t : QTerm n) (x : Assignment n) :
    termEval x (scaleTerm weight t) = weight * termEval x t := by
  cases t <;> simp [scaleTerm,termEval,Int.mul_assoc]

theorem reindex_terms_eval {n m : Nat} (index : Fin n → Fin m)
    (ts : List (QTerm n)) (x : Assignment m) :
    termsEval (reindexTerms index ts) x = termsEval ts (fun i => x (index i)) := by
  unfold termsEval reindexTerms
  rw [List.map_map]
  congr 1
  apply List.map_congr_left
  intro t _
  exact reindex_term_eval index t x

theorem scale_terms_eval {n : Nat} (weight : Int) (ts : List (QTerm n))
    (x : Assignment n) :
    termsEval (scaleTerms weight ts) x = weight * termsEval ts x := by
  induction ts with
  | nil => simp [scaleTerms,termsEval]
  | cons t ts ih =>
    simp only [scaleTerms,termsEval,List.map_cons,List.sum_cons] at *
    rw [scale_term_eval,ih,Int.mul_add]

theorem append_terms_eval {n : Nat} (ts us : List (QTerm n)) (x : Assignment n) :
    termsEval (ts ++ us) x = termsEval ts x + termsEval us x := by
  simp [termsEval,List.map_append,List.sum_append]

theorem flatmap_terms_eval {n : Nat} {C : Type}
    (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) :
    termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih =>
    simp only [List.flatMap_cons,List.map_cons,List.sum_cons]
    rw [append_terms_eval,ih]

/-- Reindexing permits repeated or reversed variables: compilation folds them exactly. -/
theorem reindexed_qubo_eval {n m : Nat} (index : Fin n → Fin m)
    (ts : List (QTerm n)) (x : Assignment m) :
    (termsCompile (reindexTerms index ts)).eval x =
      (termsCompile ts).eval (fun i => x (index i)) := by
  simp only [termsCompile_correct,reindex_terms_eval]

end CryptoQUBO
