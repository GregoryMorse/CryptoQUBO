module
public import CryptoQUBO.QuboPopulation
@[expose] public section
namespace CryptoQUBO

def manuscriptLinearTerms {total : Nat} (count : Nat)
    (coeff : Fin count → Int) (wire : Fin count → Fin total) : List (QTerm total) :=
  List.ofFn fun i => .linear (coeff i) (wire i)

def manuscriptProductTerms {total : Nat} :
    (rows cols : Nat) → (Fin rows → Fin cols → Int) →
      (Fin rows → Fin total) → (Fin cols → Fin total) → List (QTerm total)
  | 0, _, _, _, _ => []
  | rows+1, cols, coeff, left, right =>
    (List.ofFn fun j => .product (coeff 0 j) (left 0) (right j)) ++
      manuscriptProductTerms rows cols (fun i j => coeff i.succ j)
        (fun i => left i.succ) right

theorem manuscript_linear_terms_eval {total : Nat} (count : Nat)
    (coeff : Fin count → Int) (wire : Fin count → Fin total) (x : Assignment total) :
    termsEval (manuscriptLinearTerms count coeff wire) x=
      sumFn count (fun i => coeff i*bit (x (wire i))) := by
  simp [manuscriptLinearTerms,termsEval,List.map_ofFn,Function.comp_def,termEval,sumFn]

theorem manuscript_product_terms_eval {total : Nat} (rows cols : Nat)
    (coeff : Fin rows → Fin cols → Int) (left : Fin rows → Fin total)
    (right : Fin cols → Fin total) (x : Assignment total) :
    termsEval (manuscriptProductTerms rows cols coeff left right) x=
      sumFn rows (fun i => sumFn cols (fun j => coeff i j*bit (x (left i))*bit (x (right j)))) := by
  induction rows with
  | zero => simp [manuscriptProductTerms,termsEval,sumFn]
  | succ rows ih =>
    simp only [manuscriptProductTerms,termsEval_append]
    rw [ih]
    simp [termsEval,List.map_ofFn,Function.comp_def,termEval,sumFn,List.ofFn_succ]

theorem manuscript_linear_terms_length {total : Nat} (count : Nat)
    (coeff : Fin count → Int) (wire : Fin count → Fin total) :
    (manuscriptLinearTerms count coeff wire).length=count := by
  simp [manuscriptLinearTerms]

theorem manuscript_product_terms_length {total : Nat} (rows cols : Nat)
    (coeff : Fin rows → Fin cols → Int) (left : Fin rows → Fin total)
    (right : Fin cols → Fin total) :
    (manuscriptProductTerms rows cols coeff left right).length=rows*cols := by
  induction rows with
  | zero => simp [manuscriptProductTerms]
  | succ rows ih =>
    simp [manuscriptProductTerms,ih,Nat.succ_mul,Nat.add_comm]

def manuscriptDenseQubo (n : Nat) (matrix : Fin n → Fin n → Int) : Quadratic n :=
  termsCompile (manuscriptProductTerms n n matrix id id)

theorem manuscript_dense_qubo_eq1 (n : Nat) (matrix : Fin n → Fin n → Int)
    (x : Assignment n) :
    (manuscriptDenseQubo n matrix).eval x=
      sumFn n (fun i => sumFn n (fun j => matrix i j*bit (x i)*bit (x j))) := by
  rw [manuscriptDenseQubo,termsCompile_correct,manuscript_product_terms_eval]
  rfl

structure ManuscriptPatternCoefficients (n aux : Nat) where
  primaryLinear : Fin n → Int
  primaryPair : Fin n → Fin n → Int
  crossPair : Fin n → Fin aux → Int
  auxiliaryLinear : Fin aux → Int
  auxiliaryPair : Fin aux → Fin aux → Int
  offset : Int

def manuscriptGeneralPatternEnergy {n aux : Nat}
    (c : ManuscriptPatternCoefficients n aux) (x : Assignment n) (s : Assignment aux) : Int :=
  sumFn n (fun i => c.primaryLinear i*bit (x i))+
  sumFn n (fun i => sumFn n (fun j => c.primaryPair i j*bit (x i)*bit (x j)))+
  sumFn n (fun i => sumFn aux (fun j => c.crossPair i j*bit (x i)*bit (s j)))+
  sumFn aux (fun i => c.auxiliaryLinear i*bit (s i))+
  sumFn aux (fun i => sumFn aux (fun j => c.auxiliaryPair i j*bit (s i)*bit (s j)))+
  c.offset

def manuscriptGeneralPatternTerms {n aux : Nat}
    (c : ManuscriptPatternCoefficients n aux) : List (QTerm (n+aux)) :=
  manuscriptLinearTerms n c.primaryLinear (inputIndex n aux)++
  manuscriptProductTerms n n c.primaryPair (inputIndex n aux) (inputIndex n aux)++
  manuscriptProductTerms n aux c.crossPair (inputIndex n aux) (auxIndex n aux)++
  manuscriptLinearTerms aux c.auxiliaryLinear (auxIndex n aux)++
  manuscriptProductTerms aux aux c.auxiliaryPair (auxIndex n aux) (auxIndex n aux)++
  [.constant c.offset]

def manuscriptGeneralPatternQubo {n aux : Nat}
    (c : ManuscriptPatternCoefficients n aux) : Quadratic (n+aux) :=
  termsCompile (manuscriptGeneralPatternTerms c)

theorem manuscript_general_pattern_eq6 {n aux : Nat}
    (c : ManuscriptPatternCoefficients n aux) (x : Assignment n) (s : Assignment aux) :
    (manuscriptGeneralPatternQubo c).eval (joinAssignment x s)=
      manuscriptGeneralPatternEnergy c x s := by
  simp only [manuscriptGeneralPatternQubo,termsCompile_correct,manuscriptGeneralPatternTerms,
    termsEval_append,manuscript_linear_terms_eval,manuscript_product_terms_eval,
    joinAssignment_input,joinAssignment_aux]
  simp [termsEval,termEval,manuscriptGeneralPatternEnergy,Int.add_assoc]

theorem manuscript_general_pattern_terms_length {n aux : Nat}
    (c : ManuscriptPatternCoefficients n aux) :
    (manuscriptGeneralPatternTerms c).length=
      n+n*n+n*aux+aux+aux*aux+1 := by
  simp [manuscriptGeneralPatternTerms,manuscript_linear_terms_length,
    manuscript_product_terms_length,Nat.add_assoc]

theorem manuscript_general_pattern_encodes_iff {n aux : Nat}
    (c : ManuscriptPatternCoefficients n aux) (relation : Assignment n → Prop) :
    Encodes (fun x s => (manuscriptGeneralPatternQubo c).eval (joinAssignment x s)) relation ↔
      Encodes (manuscriptGeneralPatternEnergy c) relation := by
  have hh : (fun x s => (manuscriptGeneralPatternQubo c).eval (joinAssignment x s))=
      manuscriptGeneralPatternEnergy c := by
    funext x s
    exact manuscript_general_pattern_eq6 c x s
  rw [hh]

end CryptoQUBO
