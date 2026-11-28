module
public import CryptoQUBO.QuadraticSpecialization
public import CryptoQUBO.BooleanPopulation
public import CryptoQUBO.QuboPopulation
@[expose] public section
namespace CryptoQUBO

def alternatingCubeSum : (n : Nat) → (Assignment n → Int) → Int
  | 0,f => f Fin.elim0
  | n+1,f =>
    alternatingCubeSum n (fun x => f (Fin.cases false x)) -
    alternatingCubeSum n (fun x => f (Fin.cases true x))

theorem alternating_cube_sum_add (n : Nat) (f g : Assignment n → Int) :
    alternatingCubeSum n (fun x => f x + g x) =
      alternatingCubeSum n f + alternatingCubeSum n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [alternatingCubeSum,ih]
    omega

theorem alternating_cube_sum_scalar (n : Nat) (c : Int) (f : Assignment n → Int) :
    alternatingCubeSum n (fun x => c*f x) = c*alternatingCubeSum n f := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [alternatingCubeSum,ih,Int.mul_sub]

theorem alternating_cube_sum_ignores (n : Nat) (f : Assignment n → Int)
    (i : Fin n)
    (h : ∀ x y : Assignment n, (∀ j : Fin n, j ≠ i → x j = y j) → f x = f y) :
    alternatingCubeSum n f = 0 := by
  induction n with
  | zero => exact Fin.elim0 i
  | succ n ih =>
    by_cases hi : i.val = 0
    · have he : i = 0 := Fin.ext hi
      subst i
      have hf : (fun x => f (Fin.cases false x)) =
          (fun x => f (Fin.cases true x)) := by
        funext x
        apply h
        intro j
        refine Fin.cases ?_ (fun k => ?_) j
        · intro hj
          exact False.elim (hj rfl)
        · intro _
          rfl
      rw [alternatingCubeSum,hf]
      exact Int.sub_self _
    · let k : Fin n := ⟨i.val-1,by have ht := i.isLt; omega⟩
      have he : k.succ = i := Fin.ext (by simp [k]; omega)
      have hf (b : Bool) :
          alternatingCubeSum n (fun x => f (Fin.cases b x)) = 0 := by
        apply ih _ k
        intro x y hxy
        apply h
        intro j
        refine Fin.cases ?_ (fun l => ?_) j
        · intro _
          rfl
        · intro hj
          apply hxy l
          intro hl
          apply hj
          rw [hl,he]
      rw [alternatingCubeSum,hf false,hf true]
      rfl

def monomialVariablesEval {n : Nat} (vs : List (Fin n)) (x : Assignment n) : Int :=
  (vs.map (fun i => bit (x i))).prod

theorem monomial_variables_eval_congr {n : Nat} (vs : List (Fin n))
    (x y : Assignment n) (h : ∀ i ∈ vs, x i = y i) :
    monomialVariablesEval vs x = monomialVariablesEval vs y := by
  induction vs with
  | nil => rfl
  | cons v vs ih =>
    have hv := h v (by simp)
    have ht := ih (fun i hi => h i (by simp [hi]))
    simp only [monomialVariablesEval,List.map_cons,List.prod_cons] at ht ⊢
    rw [hv,ht]

theorem short_variable_list_missing (n : Nat) (vs : List (Fin n)) (hv : vs.length < n) :
    ∃ i : Fin n, i ∉ vs := by
  classical
  by_cases he : ∃ i : Fin n, i ∉ vs
  · exact he
  · have ha : ∀ i : Fin n, i ∈ vs := by
      intro i
      by_cases hi : i ∈ vs
      · exact hi
      · exact False.elim (he ⟨i,hi⟩)
    have hl := (List.nodup_finRange n).length_le_of_subset (fun i _ => ha i)
    simp only [List.length_finRange] at hl
    omega

theorem alternating_cube_monomial_short (n : Nat) (c : Int)
    (vs : List (Fin n)) (hv : vs.length < n) :
    alternatingCubeSum n (fun x => c*monomialVariablesEval vs x) = 0 := by
  obtain ⟨i,hi⟩ := short_variable_list_missing n vs hv
  apply alternating_cube_sum_ignores n _ i
  intro x y hxy
  have he : monomialVariablesEval vs x = monomialVariablesEval vs y := by
    apply monomial_variables_eval_congr
    intro j hj
    apply hxy j
    intro hji
    rw [hji] at hj
    exact hi hj
  rw [he]

structure BooleanMonomial (n : Nat) where
  coefficient : Int
  variables : List (Fin n)

abbrev BooleanPolynomial (n : Nat) := List (BooleanMonomial n)

def BooleanMonomial.eval {n : Nat} (t : BooleanMonomial n) (x : Assignment n) : Int :=
  t.coefficient*monomialVariablesEval t.variables x

def BooleanPolynomial.eval {n : Nat} (p : BooleanPolynomial n) (x : Assignment n) : Int :=
  (p.map (fun t => t.eval x)).sum

def BooleanPolynomial.degreeBound {n : Nat} (p : BooleanPolynomial n) (d : Nat) : Prop :=
  ∀ t ∈ p, t.variables.length ≤ d

theorem alternating_cube_polynomial_short (n d : Nat) (p : BooleanPolynomial n)
    (hdeg : BooleanPolynomial.degreeBound p d) (hd : d < n) :
    alternatingCubeSum n (fun x => BooleanPolynomial.eval p x) = 0 := by
  induction p with
  | nil =>
    have hzero : ∀ n, alternatingCubeSum n (fun _ => 0) = 0 := by
      intro n
      induction n with
      | zero => rfl
      | succ n ih => simp [alternatingCubeSum,ih]
    exact hzero n
  | cons t p ih =>
    have ht : t.variables.length < n := by
      have h := hdeg t (by simp)
      omega
    have hp : BooleanPolynomial.degreeBound p d := fun u hu => hdeg u (by simp [hu])
    change alternatingCubeSum n (fun x => t.eval x + BooleanPolynomial.eval p x) = 0
    rw [alternating_cube_sum_add]
    have htm : alternatingCubeSum n t.eval = 0 :=
      alternating_cube_monomial_short n t.coefficient t.variables ht
    rw [htm,ih hp]
    rfl


theorem alternating_cube_sum_zero (n : Nat) :
    alternatingCubeSum n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [alternatingCubeSum,ih]

theorem alternating_cube_false_support (n : Nat) (f : Assignment n → Int)
    (h : ∀ x : Assignment n, (∃ i : Fin n, x i = true) → f x = 0) :
    alternatingCubeSum n f = f (fun _ => false) := by
  induction n with
  | zero =>
    have he : (Fin.elim0 : Assignment 0) = (fun _ => false) := by
      funext i
      exact Fin.elim0 i
    simp [alternatingCubeSum,he]
  | succ n ih =>
    have ht : (fun x => f (Fin.cases true x)) = (fun _ => 0) := by
      funext x
      apply h
      exact ⟨0,rfl⟩
    have hf := ih (fun x => f (Fin.cases false x)) (by
      intro x hx
      obtain ⟨i,hi⟩ := hx
      apply h
      exact ⟨i.succ,by simpa using hi⟩)
    have he : (Fin.cases false (fun _ => false) : Assignment (n+1)) =
        (fun _ => false) := by
      funext i
      exact Fin.cases rfl (fun _ => rfl) i
    rw [alternatingCubeSum,ht,alternating_cube_sum_zero,hf,he,Int.sub_zero]

theorem monomial_variables_eval_append {n : Nat} (a b : List (Fin n))
    (x : Assignment n) :
    monomialVariablesEval (a++b) x =
      monomialVariablesEval a x * monomialVariablesEval b x := by
  simp [monomialVariablesEval,List.prod_append]

def BooleanMonomial.mul {n : Nat} (a b : BooleanMonomial n) : BooleanMonomial n :=
  ⟨a.coefficient*b.coefficient,a.variables++b.variables⟩

theorem boolean_monomial_mul_eval {n : Nat} (a b : BooleanMonomial n)
    (x : Assignment n) : (a.mul b).eval x = a.eval x * b.eval x := by
  simp only [BooleanMonomial.mul,BooleanMonomial.eval,monomial_variables_eval_append]
  simp only [Int.mul_left_comm,Int.mul_comm]

def BooleanPolynomial.mul {n : Nat} (p q : BooleanPolynomial n) : BooleanPolynomial n :=
  p.flatMap (fun a => q.map (fun b => a.mul b))

theorem boolean_polynomial_mul_eval {n : Nat} (p q : BooleanPolynomial n)
    (x : Assignment n) :
    BooleanPolynomial.eval (BooleanPolynomial.mul p q) x =
      BooleanPolynomial.eval p x * BooleanPolynomial.eval q x := by
  induction p with
  | nil => simp [BooleanPolynomial.mul,BooleanPolynomial.eval]
  | cons a p ih =>
    have hrow : BooleanPolynomial.eval (q.map (fun b => a.mul b)) x =
        a.eval x * BooleanPolynomial.eval q x := by
      clear ih
      induction q with
      | nil => simp [BooleanPolynomial.eval]
      | cons b q ih =>
        simp only [BooleanPolynomial.eval,List.map_cons,List.sum_cons,
          boolean_monomial_mul_eval,Int.mul_add] at ih ⊢
        rw [ih]
    simp only [BooleanPolynomial.mul,List.flatMap_cons,BooleanPolynomial.eval,
      List.map_append,List.sum_append,List.map_cons,List.sum_cons]
    unfold BooleanPolynomial.mul BooleanPolynomial.eval at ih
    unfold BooleanPolynomial.eval at hrow
    rw [hrow,ih,Int.add_mul]

theorem boolean_polynomial_mul_degree {n : Nat} (p q : BooleanPolynomial n)
    (d e : Nat) (hp : BooleanPolynomial.degreeBound p d)
    (hq : BooleanPolynomial.degreeBound q e) :
    BooleanPolynomial.degreeBound (BooleanPolynomial.mul p q) (d+e) := by
  intro t ht
  obtain ⟨a,ha,ht⟩ := List.mem_flatMap.mp ht
  obtain ⟨b,hb,ht⟩ := List.mem_map.mp ht
  subst t
  have hda := hp a ha
  have hdb := hq b hb
  simp only [BooleanMonomial.mul,List.length_append]
  omega

def booleanPolynomialProduct {n : Nat} : List (BooleanPolynomial n) → BooleanPolynomial n
  | [] => [⟨1,[]⟩]
  | p::ps => BooleanPolynomial.mul p (booleanPolynomialProduct ps)

theorem boolean_polynomial_product_eval {n : Nat} (ps : List (BooleanPolynomial n))
    (x : Assignment n) :
    BooleanPolynomial.eval (booleanPolynomialProduct ps) x =
      (ps.map (fun p => BooleanPolynomial.eval p x)).prod := by
  induction ps with
  | nil => simp [booleanPolynomialProduct,BooleanPolynomial.eval,
      BooleanMonomial.eval,monomialVariablesEval]
  | cons p ps ih =>
    simp only [booleanPolynomialProduct,boolean_polynomial_mul_eval,
      List.map_cons,List.prod_cons,ih]

theorem boolean_polynomial_product_degree {n : Nat} (ps : List (BooleanPolynomial n))
    (d : Nat) (hp : ∀ p ∈ ps, BooleanPolynomial.degreeBound p d) :
    BooleanPolynomial.degreeBound (booleanPolynomialProduct ps) (d*ps.length) := by
  induction ps with
  | nil =>
    intro t ht
    simp [booleanPolynomialProduct] at ht
    subst t
    simp
  | cons p ps ih =>
    have hd := hp p (by simp)
    have ht := ih (fun q hq => hp q (by simp [hq]))
    have he := boolean_polynomial_mul_degree p (booleanPolynomialProduct ps) d (d*ps.length) hd ht
    simpa [booleanPolynomialProduct,Nat.mul_add,Nat.add_comm] using he


def termBooleanMonomial {n : Nat} : QTerm n → BooleanMonomial n
  | .constant v => ⟨v,[]⟩
  | .linear v i => ⟨v,[i]⟩
  | .product v i j => ⟨v,[i,j]⟩

theorem term_boolean_monomial_eval {n : Nat} (t : QTerm n) (x : Assignment n) :
    (termBooleanMonomial t).eval x = termEval x t := by
  cases t <;> simp [termBooleanMonomial,BooleanMonomial.eval,
    monomialVariablesEval,termEval,Int.mul_assoc]

def termsBooleanPolynomial {n : Nat} (ts : List (QTerm n)) : BooleanPolynomial n :=
  ts.map termBooleanMonomial

theorem terms_boolean_polynomial_eval {n : Nat} (ts : List (QTerm n))
    (x : Assignment n) :
    BooleanPolynomial.eval (termsBooleanPolynomial ts) x = termsEval ts x := by
  unfold termsBooleanPolynomial BooleanPolynomial.eval termsEval
  rw [List.map_map]
  congr 1
  apply List.map_congr_left
  intro t _
  exact term_boolean_monomial_eval t x

theorem terms_boolean_polynomial_degree {n : Nat} (ts : List (QTerm n)) :
    BooleanPolynomial.degreeBound (termsBooleanPolynomial ts) 2 := by
  intro t ht
  obtain ⟨u,hu,ht⟩ := List.mem_map.mp ht
  subst t
  cases u <;> simp [termBooleanMonomial]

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


def enumBooleanAssignments : (n : Nat) → List (Assignment n)
  | 0 => [Fin.elim0]
  | n+1 =>
    (enumBooleanAssignments n).map (fun tail => Fin.cases false tail) ++
    (enumBooleanAssignments n).map (fun tail => Fin.cases true tail)

theorem enum_boolean_assignments_length (n : Nat) :
    (enumBooleanAssignments n).length = 2^n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [enumBooleanAssignments,List.length_append,List.length_map,ih,Nat.pow_succ]
    omega

theorem enum_boolean_assignments_complete (n : Nat) (s : Assignment n) :
    s ∈ enumBooleanAssignments n := by
  induction n with
  | zero =>
    have he : s = Fin.elim0 := by
      funext i
      exact Fin.elim0 i
    simp [enumBooleanAssignments,he]
  | succ n ih =>
    have ht := ih (fun i => s i.succ)
    have he : Fin.cases (s 0) (fun i => s i.succ) = s := by
      funext i
      exact Fin.cases rfl (fun _ => rfl) i
    cases hb : s 0
    · apply List.mem_append.mpr
      apply Or.inl
      apply List.mem_map.mpr
      exact ⟨fun i => s i.succ,ht,by simpa [hb] using he⟩
    · apply List.mem_append.mpr
      apply Or.inr
      apply List.mem_map.mpr
      exact ⟨fun i => s i.succ,ht,by simpa [hb] using he⟩

def fixedAuxiliaryWires (n m : Nat) (s : Assignment m) : Fin (n+m) → QWire n :=
  fun i => if hi : i.val < n then .variable ⟨i.val,hi⟩ else
    .constant (s ⟨i.val-n,by have ht := i.isLt; omega⟩)

theorem fixed_auxiliary_wires_eval (n m : Nat) (s : Assignment m) (x : Assignment n) :
    (fun i => wireEval x (fixedAuxiliaryWires n m s i)) = joinAssignment x s := by
  funext i
  unfold fixedAuxiliaryWires joinAssignment
  split <;> rfl

def quadraticSlicePolynomial {n m : Nat} (q : Quadratic (n+m))
    (s : Assignment m) : BooleanPolynomial n :=
  termsBooleanPolynomial (specializeTerms (fixedAuxiliaryWires n m s) (quadraticTermList q))

theorem quadratic_slice_polynomial_eval {n m : Nat} (q : Quadratic (n+m))
    (s : Assignment m) (x : Assignment n) :
    BooleanPolynomial.eval (quadraticSlicePolynomial q s) x = q.eval (joinAssignment x s) := by
  rw [quadraticSlicePolynomial,terms_boolean_polynomial_eval,specialize_terms_eval,
    fixed_auxiliary_wires_eval,quadratic_term_list_eval]

theorem quadratic_slice_polynomial_degree {n m : Nat} (q : Quadratic (n+m))
    (s : Assignment m) :
    BooleanPolynomial.degreeBound (quadraticSlicePolynomial q s) 2 :=
  terms_boolean_polynomial_degree _

def quadraticAuxiliaryProduct {n m : Nat} (q : Quadratic (n+m)) : BooleanPolynomial n :=
  booleanPolynomialProduct ((enumBooleanAssignments m).map (quadraticSlicePolynomial q))

theorem quadratic_auxiliary_product_eval {n m : Nat} (q : Quadratic (n+m))
    (x : Assignment n) :
    BooleanPolynomial.eval (quadraticAuxiliaryProduct q) x =
      ((enumBooleanAssignments m).map (fun s => q.eval (joinAssignment x s))).prod := by
  rw [quadraticAuxiliaryProduct,boolean_polynomial_product_eval,List.map_map]
  congr 1
  apply List.map_congr_left
  intro s _
  exact quadratic_slice_polynomial_eval q s x

theorem quadratic_auxiliary_product_degree {n m : Nat} (q : Quadratic (n+m)) :
    BooleanPolynomial.degreeBound (quadraticAuxiliaryProduct q) (2*2^m) := by
  have he := boolean_polynomial_product_degree
    ((enumBooleanAssignments m).map (quadraticSlicePolynomial q)) 2 (by
      intro p hp
      obtain ⟨s,hs,hp⟩ := List.mem_map.mp hp
      subst p
      exact quadratic_slice_polynomial_degree q s)
  simpa [quadraticAuxiliaryProduct,enum_boolean_assignments_length] using he

theorem integer_list_product_nonzero (xs : List Int) (hx : ∀ x ∈ xs, x ≠ 0) :
    xs.prod ≠ 0 := by
  induction xs with
  | nil => decide
  | cons x xs ih =>
    have h0 := hx x (by simp)
    have ht := ih (fun t ht => hx t (by simp [ht]))
    intro h
    have h' : x*xs.prod = 0 := h
    have hh := (Int.mul_eq_zero).mp h'
    rcases hh with h | h
    · exact h0 h
    · exact ht h

theorem integer_list_product_zero (xs : List Int) (hx : (0 : Int) ∈ xs) :
    xs.prod = 0 := by
  induction xs with
  | nil => simp at hx
  | cons x xs ih =>
    simp only [List.mem_cons] at hx
    rcases hx with hx | hx
    · simp [← hx]
    · simp [ih hx]

theorem disjunction_true_of_some (n : Nat) (x : Assignment n)
    (hx : ∃ i : Fin n, x i = true) : disjunction n x = true := by
  induction n with
  | zero => obtain ⟨i,_⟩ := hx; exact Fin.elim0 i
  | succ n ih =>
    obtain ⟨i,hi⟩ := hx
    by_cases hz : i.val = 0
    · have he : i = 0 := Fin.ext hz
      subst i
      simp [disjunction,hi]
    · let j : Fin n := ⟨i.val-1,by have ht := i.isLt; omega⟩
      have he : j.succ = i := Fin.ext (by simp [j]; omega)
      have ht := ih (fun k => x k.succ) ⟨j,by rw [he]; exact hi⟩
      simp [disjunction,ht]

theorem disjunction_all_false (n : Nat) :
    disjunction n (fun _ => false) = false := by
  induction n with
  | zero => rfl
  | succ n ih => simp [disjunction,ih]

theorem disjunction_auxiliary_lower_bound (n m : Nat) (q : Quadratic (n+m))
    (he : Encodes (fun x s => q.eval (joinAssignment x s))
      (fun x : Assignment n => disjunction n x = true)) :
    n ≤ 2*2^m := by
  by_cases hb : n ≤ 2*2^m
  · exact hb
  · have hd : 2*2^m < n := by omega
    have hz := alternating_cube_polynomial_short n (2*2^m)
      (quadraticAuxiliaryProduct q) (quadratic_auxiliary_product_degree q) hd
    have hf : ∀ x : Assignment n, (∃ i : Fin n, x i = true) →
        BooleanPolynomial.eval (quadraticAuxiliaryProduct q) x = 0 := by
      intro x hx
      have hx' := disjunction_true_of_some n x hx
      obtain ⟨s,hs⟩ := (he.zero_iff x).mpr hx'
      rw [quadratic_auxiliary_product_eval]
      apply integer_list_product_zero
      apply List.mem_map.mpr
      exact ⟨s,enum_boolean_assignments_complete m s,hs⟩
    have ha := alternating_cube_false_support n
      (fun x => BooleanPolynomial.eval (quadraticAuxiliaryProduct q) x) hf
    have hnonzero : BooleanPolynomial.eval (quadraticAuxiliaryProduct q)
        (fun _ => false) ≠ 0 := by
      rw [quadratic_auxiliary_product_eval]
      apply integer_list_product_nonzero
      intro e he'
      obtain ⟨s,hs,he'⟩ := List.mem_map.mp he'
      subst e
      intro hz'
      have hx := (he.zero_iff (fun _ => false)).mp ⟨s,hz'⟩
      rw [disjunction_all_false] at hx
      contradiction
    rw [ha] at hz
    exact False.elim (hnonzero hz)

theorem disjunction_auxiliary_log_lower_bound (n m : Nat) (hn : 2 ≤ n)
    (q : Quadratic (n+m))
    (he : Encodes (fun x s => q.eval (joinAssignment x s))
      (fun x : Assignment n => disjunction n x = true)) :
    (n-1).log2 ≤ m := by
  have hb := disjunction_auxiliary_lower_bound n m q he
  obtain ⟨hl,_⟩ := log2_power_bracket (n-1) (by omega)
  by_cases hm : (n-1).log2 ≤ m
  · exact hm
  · have hm' : m+1 ≤ (n-1).log2 := by omega
    have hp := power_two_monotone (m+1) (n-1).log2 hm'
    simp only [Nat.pow_succ] at hp
    omega

end CryptoQUBO
