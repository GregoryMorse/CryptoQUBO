module
public import CryptoQUBO.QuadraticCompiler
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

inductive XagSparseMonomial (n : Nat) where
  | constant
  | linear (i : Fin n)
  | pair (i j : Fin n)
deriving DecidableEq

structure XagSparseTerm (n : Nat) where
  monomial : XagSparseMonomial n
  coefficient : Int
deriving DecidableEq

def xagSparseMonomialEval {n : Nat} (z : Assignment n) : XagSparseMonomial n → Int
  | .constant => 1
  | .linear i => bit (z i)
  | .pair i j => bit (z i)*bit (z j)

def xagSparseTermEval {n : Nat} (z : Assignment n) (t : XagSparseTerm n) : Int :=
  t.coefficient*xagSparseMonomialEval z t.monomial

def xagSparseTermsEval {n : Nat} (ts : List (XagSparseTerm n)) (z : Assignment n) : Int :=
  (ts.map (xagSparseTermEval z)).sum

def xagSparseOfTerm {n : Nat} : QTerm n → XagSparseTerm n
  | .constant c => ⟨.constant,c⟩
  | .linear c i => ⟨.linear i,c⟩
  | .product c i j =>
    if i=j then ⟨.linear i,c⟩
    else if i.val<j.val then ⟨.pair i j,c⟩ else ⟨.pair j i,c⟩

theorem xag_sparse_term_eval {n : Nat} (t : QTerm n) (z : Assignment n) :
    xagSparseTermEval z (xagSparseOfTerm t)=termEval z t := by
  cases t with
  | constant c => simp [xagSparseOfTerm,xagSparseTermEval,xagSparseMonomialEval,termEval]
  | linear c i => rfl
  | product c i j =>
    by_cases he : i=j
    · subst j
      simp [xagSparseOfTerm,xagSparseTermEval,xagSparseMonomialEval,termEval,
        Int.mul_assoc,bit_idempotent]
    · by_cases ho : i.val<j.val
      · simp [xagSparseOfTerm,he,ho,xagSparseTermEval,xagSparseMonomialEval,termEval,
          Int.mul_assoc]
      · simp only [xagSparseOfTerm,he,ho,↓reduceIte,xagSparseTermEval,xagSparseMonomialEval,termEval,Int.mul_assoc]
        rw [Int.mul_comm (bit (z j)) (bit (z i))]

theorem xag_sparse_map_terms_eval {n : Nat} (ts : List (QTerm n)) (z : Assignment n) :
    xagSparseTermsEval (ts.map xagSparseOfTerm) z=termsEval ts z := by
  simp only [xagSparseTermsEval,List.map_map,Function.comp_def,xag_sparse_term_eval,termsEval]

def xagSparseHead {n : Nat} (t : XagSparseTerm n)
    (rest : List (XagSparseTerm n)) : List (XagSparseTerm n) :=
  if t.coefficient=0 then rest else
    match rest with
    | [] => [t]
    | head::tail =>
      if t.monomial=head.monomial then
        if t.coefficient+head.coefficient=0 then tail
        else ⟨t.monomial,t.coefficient+head.coefficient⟩::tail
      else t::head::tail

theorem xag_sparse_head_eval {n : Nat} (t : XagSparseTerm n)
    (rest : List (XagSparseTerm n)) (z : Assignment n) :
    xagSparseTermsEval (xagSparseHead t rest) z=
      xagSparseTermEval z t+xagSparseTermsEval rest z := by
  by_cases hz : t.coefficient=0
  · simp [xagSparseHead,hz,xagSparseTermEval]
  · cases rest with
    | nil => simp [xagSparseHead,hz,xagSparseTermsEval]
    | cons head tail =>
      by_cases hk : t.monomial=head.monomial
      · by_cases hc : t.coefficient+head.coefficient=0
        · simp only [xagSparseHead,hz,↓reduceIte,hk,hc,xagSparseTermsEval,
            List.map_cons,List.sum_cons,xagSparseTermEval]
          have hv : t.coefficient*xagSparseMonomialEval z head.monomial+
              head.coefficient*xagSparseMonomialEval z head.monomial=0 := by
            rw [← Int.add_mul,hc,Int.zero_mul]
          omega
        · simp only [xagSparseHead,hz,↓reduceIte,hk,hc,xagSparseTermsEval,
            List.map_cons,List.sum_cons,xagSparseTermEval,Int.add_mul]
          omega
      · simp [xagSparseHead,hz,hk,xagSparseTermsEval]

def xagSparseMergeRuns {n : Nat} : List (XagSparseTerm n) → List (XagSparseTerm n)
  | [] => []
  | t::ts => xagSparseHead t (xagSparseMergeRuns ts)

theorem xag_sparse_merge_runs_eval {n : Nat}
    (ts : List (XagSparseTerm n)) (z : Assignment n) :
    xagSparseTermsEval (xagSparseMergeRuns ts) z=xagSparseTermsEval ts z := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    rw [xagSparseMergeRuns,xag_sparse_head_eval,ih]
    rfl

theorem xag_sparse_permutation_eval {n : Nat}
    {a b : List (XagSparseTerm n)} (h : a.Perm b) (z : Assignment n) :
    xagSparseTermsEval a z=xagSparseTermsEval b z := by
  induction h with
  | nil => rfl
  | cons t h ih => simpa only [xagSparseTermsEval,List.map_cons,List.sum_cons] using congrArg (fun v => xagSparseTermEval z t+v) ih
  | swap a b ts => simp only [xagSparseTermsEval,List.map_cons,List.sum_cons,Int.add_left_comm]
  | trans h1 h2 ih1 ih2 => exact ih1.trans ih2

def xagSparseMonomialCode {n : Nat} : XagSparseMonomial n → Nat
  | .constant => 0
  | .linear i => 1+i.val
  | .pair i j => 1+n+n*i.val+j.val

def xagSparseMergeFuel {n : Nat} :
    Nat → List (XagSparseTerm n) → List (XagSparseTerm n) → List (XagSparseTerm n)
  | 0,a,b => a++b
  | _+1,[],b => b
  | _+1,a,[] => a
  | fuel+1,a::as,b::bs =>
    if xagSparseMonomialCode a.monomial ≤ xagSparseMonomialCode b.monomial then
      a::xagSparseMergeFuel fuel as (b::bs)
    else b::xagSparseMergeFuel fuel (a::as) bs

theorem xag_sparse_merge_fuel_perm {n : Nat} (fuel : Nat)
    (a b : List (XagSparseTerm n)) :
    (xagSparseMergeFuel fuel a b).Perm (a++b) := by
  induction fuel generalizing a b with
  | zero => exact List.Perm.refl _
  | succ fuel ih =>
    cases a with
    | nil => simp [xagSparseMergeFuel]
    | cons a as =>
      cases b with
      | nil => simp [xagSparseMergeFuel]
      | cons b bs =>
        by_cases hc : xagSparseMonomialCode a.monomial ≤ xagSparseMonomialCode b.monomial
        · simp only [xagSparseMergeFuel,hc,↓reduceIte,List.cons_append]
          exact (ih as (b::bs)).cons a
        · simp only [xagSparseMergeFuel,hc,↓reduceIte]
          exact ((ih (a::as) bs).cons b).trans List.perm_middle.symm

def xagSparseSplit {n : Nat} :
    List (XagSparseTerm n) → List (XagSparseTerm n) × List (XagSparseTerm n)
  | [] => ([],[])
  | t::ts => let halves := xagSparseSplit ts; (t::halves.2,halves.1)

theorem xag_sparse_split_perm {n : Nat} (ts : List (XagSparseTerm n)) :
    ((xagSparseSplit ts).1++(xagSparseSplit ts).2).Perm ts := by
  induction ts with
  | nil => exact List.Perm.refl _
  | cons t ts ih =>
    change (t::((xagSparseSplit ts).2++(xagSparseSplit ts).1)).Perm (t::ts)
    exact (List.perm_append_comm.trans ih).cons t

def xagSparseSortFuel {n : Nat} : Nat → List (XagSparseTerm n) → List (XagSparseTerm n)
  | 0,ts => ts
  | _+1,[] => []
  | _+1,[t] => [t]
  | fuel+1,a::b::ts =>
    let halves := xagSparseSplit (a::b::ts)
    let left := xagSparseSortFuel fuel halves.1
    let right := xagSparseSortFuel fuel halves.2
    xagSparseMergeFuel (left.length+right.length) left right

theorem xag_sparse_sort_fuel_perm {n : Nat} (fuel : Nat)
    (ts : List (XagSparseTerm n)) : (xagSparseSortFuel fuel ts).Perm ts := by
  induction fuel generalizing ts with
  | zero => exact List.Perm.refl _
  | succ fuel ih =>
    cases ts with
    | nil => exact List.Perm.refl _
    | cons a ts =>
      cases ts with
      | nil => exact List.Perm.refl _
      | cons b ts =>
        change (xagSparseMergeFuel _ _ _).Perm (a::b::ts)
        exact (xag_sparse_merge_fuel_perm _ _ _).trans
          (((ih _).append (ih _)).trans (xag_sparse_split_perm (a::b::ts)))

def xagSparseSort {n : Nat} (ts : List (XagSparseTerm n)) : List (XagSparseTerm n) :=
  xagSparseSortFuel ts.length ts

theorem xag_sparse_sort_eval {n : Nat} (ts : List (XagSparseTerm n)) (z : Assignment n) :
    xagSparseTermsEval (xagSparseSort ts) z=xagSparseTermsEval ts z := by
  exact xag_sparse_permutation_eval (xag_sparse_sort_fuel_perm ts.length ts) z

def xagNormalizeSparseTerms {n : Nat} (ts : List (QTerm n)) : List (XagSparseTerm n) :=
  xagSparseMergeRuns (xagSparseSort (ts.map xagSparseOfTerm))

theorem xag_sparse_normalization_eval {n : Nat} (ts : List (QTerm n)) (z : Assignment n) :
    xagSparseTermsEval (xagNormalizeSparseTerms ts) z=termsEval ts z := by
  rw [xagNormalizeSparseTerms,xag_sparse_merge_runs_eval,xag_sparse_sort_eval,xag_sparse_map_terms_eval]

theorem xag_sparse_normalized_equality_eval {n : Nat} (a b : List (QTerm n))
    (h : xagNormalizeSparseTerms a=xagNormalizeSparseTerms b) (z : Assignment n) :
    termsEval a z=termsEval b z := by
  rw [← xag_sparse_normalization_eval a z,← xag_sparse_normalization_eval b z,h]

end CryptoQUBO
