module
public import Std
/-! P04 mathematical coefficient conventions: arbitrary integer coefficients and dimensions,
offsets, signed literals, diagonal folding, pair ordering and additive accumulation.
Literal accepted declarations with ordinary proofs; no exported fixture or runtime claims.
This is a component delivery, not a claim of full-paper or Palomar completion. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def bit (b : Bool) : Int := if b then 1 else 0

abbrev Assignment (n : Nat) := Fin n → Bool

structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int

def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + (List.ofFn fun i => q.linear i * bit (x i)).sum +
    (List.ofFn fun i => (List.ofFn fun j =>
      if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0).sum).sum

theorem bit_idempotent (b : Bool) : bit b * bit b = bit b := by cases b <;> decide

def sumFn (n : Nat) (f : Fin n → Int) : Int := (List.ofFn f).sum

theorem sumFn_zero (n : Nat) : sumFn n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumFn, List.ofFn_succ, sumFn] at ih ⊢; exact ih

theorem sumFn_congr (n : Nat) (f g : Fin n → Int) (h : ∀ i, f i = g i) :
    sumFn n f = sumFn n g := congrArg (sumFn n) (funext h)

theorem sumFn_add (n : Nat) (f g : Fin n → Int) :
    sumFn n (fun i => f i + g i) = sumFn n f + sumFn n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumFn, List.ofFn_succ, List.sum_cons]
    have ht := ih (fun i => f i.succ) (fun i => g i.succ)
    unfold sumFn at ht
    rw [ht]
    omega

theorem sumFn_single (n : Nat) (i : Fin n) (value : Int) :
    sumFn n (fun j => if j = i then value else 0) = value := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    refine Fin.cases ?_ ?_ i
    · simp [sumFn, List.ofFn_succ, Fin.succ_ne_zero]
      have hz := sumFn_zero n
      unfold sumFn at hz
      omega
    · intro j
      have hz : (0 : Fin (n + 1)) ≠ j.succ := fun h => Fin.succ_ne_zero j h.symm
      simp only [sumFn, List.ofFn_succ, List.sum_cons, hz,
        Fin.succ_inj, ↓reduceIte, Int.zero_add]
      exact ih j

def quadZero (n : Nat) : Quadratic n := ⟨0, fun _ => 0, fun _ _ => 0⟩

def quadAdd {n : Nat} (a b : Quadratic n) : Quadratic n :=
  ⟨a.constant + b.constant, fun i => a.linear i + b.linear i,
    fun i j => a.pair i j + b.pair i j⟩

theorem quadZero_eval (n : Nat) (x : Assignment n) : (quadZero n).eval x = 0 := by
  change 0 + sumFn n (fun i => 0 * bit (x i)) +
    sumFn n (fun i => sumFn n (fun j =>
      if i.val < j.val then 0 * bit (x i) * bit (x j) else 0)) = 0
  simp [sumFn_zero]

theorem quadAdd_eval {n : Nat} (a b : Quadratic n) (x : Assignment n) :
    (quadAdd a b).eval x = a.eval x + b.eval x := by
  have hp : ∀ i j : Fin n,
      (if i.val < j.val then (a.pair i j + b.pair i j) * bit (x i) * bit (x j) else 0) =
      (if i.val < j.val then a.pair i j * bit (x i) * bit (x j) else 0) +
      (if i.val < j.val then b.pair i j * bit (x i) * bit (x j) else 0) := by
    intro i j
    by_cases h : i.val < j.val <;> simp [h, Int.add_mul]
  change (a.constant + b.constant) +
    sumFn n (fun i => (a.linear i + b.linear i) * bit (x i)) +
    sumFn n (fun i => sumFn n (fun j =>
      if i.val < j.val then (a.pair i j + b.pair i j) * bit (x i) * bit (x j) else 0)) = _
  simp only [hp]
  simp only [Int.add_mul, sumFn_add]
  change (a.constant + b.constant) + (_ + _) + (_ + _) =
    (a.constant + _) + _ + ((b.constant + _) + _)
  unfold sumFn
  omega

def quadConstant (n : Nat) (value : Int) : Quadratic n :=
  ⟨value, fun _ => 0, fun _ _ => 0⟩

theorem quadConstant_eval (n : Nat) (value : Int) (x : Assignment n) :
    (quadConstant n value).eval x = value := by
  change value + sumFn n (fun i => 0 * bit (x i)) +
    sumFn n (fun i => sumFn n (fun j =>
      if i.val < j.val then 0 * bit (x i) * bit (x j) else 0)) = value
  simp [sumFn_zero]

def quadLinear {n : Nat} (value : Int) (i : Fin n) : Quadratic n :=
  ⟨0, fun j => if j = i then value else 0, fun _ _ => 0⟩

theorem quadLinear_eval {n : Nat} (value : Int) (i : Fin n) (x : Assignment n) :
    (quadLinear value i).eval x = value * bit (x i) := by
  have hl : (fun j => (if j = i then value else 0) * bit (x j)) =
      (fun j => if j = i then value * bit (x i) else 0) := by
    funext j
    by_cases h : j = i <;> simp [h]
  change 0 + sumFn n (fun j => (if j = i then value else 0) * bit (x j)) +
    sumFn n (fun u => sumFn n (fun v =>
      if u.val < v.val then 0 * bit (x u) * bit (x v) else 0)) = _
  rw [hl, sumFn_single]
  simp [sumFn_zero]

def quadPair {n : Nat} (value : Int) (i j : Fin n) : Quadratic n :=
  ⟨0, fun _ => 0, fun u v => if u = i ∧ v = j then value else 0⟩

theorem quadPair_eval {n : Nat} (value : Int) (i j : Fin n)
    (hij : i.val < j.val) (x : Assignment n) :
    (quadPair value i j).eval x = value * bit (x i) * bit (x j) := by
  have hp : ∀ u v : Fin n,
      (if u.val < v.val then (if u = i ∧ v = j then value else 0) *
        bit (x u) * bit (x v) else 0) =
      (if u = i then (if v = j then value * bit (x i) * bit (x j) else 0) else 0) := by
    intro u v
    by_cases hu : u = i <;> by_cases hv : v = j <;> simp [hu, hv, hij]
  have hr : ∀ u : Fin n, sumFn n (fun v =>
      if u = i then (if v = j then value * bit (x i) * bit (x j) else 0) else 0) =
      (if u = i then value * bit (x i) * bit (x j) else 0) := by
    intro u
    by_cases hu : u = i <;> simp [hu, sumFn_single, sumFn_zero]
  change 0 + sumFn n (fun u => 0 * bit (x u)) +
    sumFn n (fun u => sumFn n (fun v =>
      if u.val < v.val then (if u = i ∧ v = j then value else 0) *
        bit (x u) * bit (x v) else 0)) = _
  simp only [hp, hr]
  simp [sumFn_zero, sumFn_single]

inductive QTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
  | product (value : Int) (i j : Fin n)
deriving Repr

def termEval {n : Nat} (x : Assignment n) : QTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)
  | .product value i j => value * bit (x i) * bit (x j)

def termCompile {n : Nat} : QTerm n → Quadratic n
  | .constant value => quadConstant n value
  | .linear value i => quadLinear value i
  | .product value i j =>
    if i = j then quadLinear value i
    else if i.val < j.val then quadPair value i j else quadPair value j i

theorem termCompile_correct {n : Nat} (t : QTerm n) (x : Assignment n) :
    (termCompile t).eval x = termEval x t := by
  cases t with
  | constant value => exact quadConstant_eval n value x
  | linear value i => exact quadLinear_eval value i x
  | product value i j =>
    by_cases he : i = j
    · subst j
      simp [termCompile, quadLinear_eval, termEval, Int.mul_assoc, bit_idempotent]
    · by_cases ho : i.val < j.val
      · simp [termCompile, he, ho, quadPair_eval, termEval]
      · have hne : i.val ≠ j.val := fun h => he (Fin.ext h)
        have hr : j.val < i.val := by omega
        simp [termCompile, he, ho, quadPair_eval, hr, termEval,
          Int.mul_comm, Int.mul_left_comm]

def termsEval {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : Int :=
  (ts.map (termEval x)).sum

def termsCompile {n : Nat} : List (QTerm n) → Quadratic n
  | [] => quadZero n
  | t :: ts => quadAdd (termCompile t) (termsCompile ts)

theorem termsCompile_correct {n : Nat} (ts : List (QTerm n)) (x : Assignment n) :
    (termsCompile ts).eval x = termsEval ts x := by
  induction ts with
  | nil => simp [termsCompile, termsEval, quadZero_eval]
  | cons t ts ih =>
    simp [termsCompile, termsEval, quadAdd_eval, termCompile_correct, ih]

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

theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by
  simp [termsEval, List.sum_append]

def quadraticTermList {n : Nat} (q : Quadratic n) : List (QTerm n) :=
  [.constant q.constant] ++
    (List.ofFn (fun i : Fin n => QTerm.linear (q.linear i) i)) ++
    (List.ofFn (fun i : Fin n => i)).flatMap
      (fun i => List.ofFn (fun j : Fin n =>
        QTerm.product (if i.val < j.val then q.pair i j else 0) i j))

theorem quadratic_term_list_eval {n : Nat} (q : Quadratic n) (x : Assignment n) :
    termsEval (quadraticTermList q) x = q.eval x := by
  have hp (i j : Fin n) :
      (if i.val < j.val then q.pair i j else 0)*bit (x i)*bit (x j) =
        if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0 := by
    by_cases h : i.val < j.val <;> simp [h]
  simp only [quadraticTermList,append_terms_eval,flatmap_terms_eval]
  simp only [termsEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,
    List.map_ofFn,Function.comp_def]
  simp only [hp,termEval,Int.add_zero,Quadratic.eval]

def complementTerm {n : Nat} (flip : Fin n → Bool) : QTerm n → List (QTerm n)
  | .constant v => [.constant v]
  | .linear v i =>
    if flip i then [.constant v,.linear (-v) i] else [.linear v i]
  | .product v i j =>
    if flip i then
      if flip j then [.constant v,.linear (-v) i,.linear (-v) j,.product v i j]
      else [.linear v j,.product (-v) i j]
    else
      if flip j then [.linear v i,.product (-v) i j]
      else [.product v i j]

def complementTerms {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) : List (QTerm n) :=
  ts.flatMap (complementTerm flip)

theorem complement_term_eval {n : Nat} (flip : Fin n → Bool)
    (t : QTerm n) (x : Assignment n) :
    termsEval (complementTerm flip t) x =
      termEval (fun i => Bool.xor (x i) (flip i)) t := by
  cases t with
  | constant v => simp [complementTerm,termsEval,termEval]
  | linear v i =>
    cases hf : flip i <;> cases hx : x i <;>
      simp [complementTerm,termsEval,termEval,hf,hx,bit] <;> omega
  | product v i j =>
    cases hi : flip i <;> cases hj : flip j <;>
      cases hx : x i <;> cases hy : x j <;>
      simp [complementTerm,termsEval,termEval,hi,hj,hx,hy,bit] <;> omega

theorem complement_terms_eval {n : Nat} (flip : Fin n → Bool)
    (ts : List (QTerm n)) (x : Assignment n) :
    termsEval (complementTerms flip ts) x =
      termsEval ts (fun i => Bool.xor (x i) (flip i)) := by
  unfold complementTerms
  rw [flatmap_terms_eval]
  simp only [complement_term_eval]
  rfl

def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
  ⟨i.val, by omega⟩

def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
  ⟨arity + i.val, by omega⟩

def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) :
    Assignment (arity + aux) := fun i =>
  if h : i.val < arity then x ⟨i.val, h⟩ else
    s ⟨i.val - arity, by have hi := i.isLt; omega⟩

theorem joinAssignment_input {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin arity) : joinAssignment x s (inputIndex arity aux i) = x i := by
  simp [joinAssignment, inputIndex, i.isLt]

theorem joinAssignment_aux {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin aux) : joinAssignment x s (auxIndex arity aux i) = s i := by
  have h : ¬ arity + i.val < arity := by omega
  simp [joinAssignment, auxIndex, h]

def clauseLiteralAssignment {n : Nat} (flags x : Assignment n) : Assignment n :=
  fun i => Bool.xor (x i) (flags i)

theorem complement_join_assignment (n m : Nat) (flags x : Assignment n)
    (s : Assignment m) :
    (fun i => Bool.xor (joinAssignment x s i)
      (joinAssignment flags (fun _ => false : Assignment m) i)) =
      joinAssignment (clauseLiteralAssignment flags x) s := by
  funext i
  by_cases hi : i.val < n <;>
    simp [joinAssignment,hi,clauseLiteralAssignment]

def flipInputQubo (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) : Quadratic (n+m) :=
  termsCompile (complementTerms (joinAssignment flags (fun _ => false : Assignment m))
    (quadraticTermList q))

theorem flip_input_qubo_eval (n m : Nat) (flags x : Assignment n)
    (q : Quadratic (n+m)) (s : Assignment m) :
    (flipInputQubo n m flags q).eval (joinAssignment x s) =
      q.eval (joinAssignment (clauseLiteralAssignment flags x) s) := by
  rw [flipInputQubo,termsCompile_correct,complement_terms_eval,
    complement_join_assignment,quadratic_term_list_eval]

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

structure IndexedClauseLiteral (n : Nat) where
  input : Fin n
  negated : Bool

def currentIntroLiteralValue {n : Nat} (literal : IndexedClauseLiteral n)
    (x : Assignment n) : Bool := Bool.xor (x literal.input) literal.negated

theorem current_intro_literal_positive {n : Nat} (i : Fin n) (x : Assignment n) :
    currentIntroLiteralValue ⟨i,false⟩ x=x i := by
  change Bool.xor (x i) false=x i;cases x i <;> rfl

theorem current_intro_literal_negative {n : Nat} (i : Fin n) (x : Assignment n) :
    currentIntroLiteralValue ⟨i,true⟩ x= !(x i) := by
  change Bool.xor (x i) true= !(x i);cases x i <;> rfl

end CryptoQUBO
