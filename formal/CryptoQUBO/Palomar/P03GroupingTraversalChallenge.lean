module
public import Std

@[expose] public section
noncomputable section
set_option autoImplicit false
set_option maxRecDepth 4096
/-! The two child outputs share the parent's lifted assignment. The gate
certificate refers to the complete fixed Boolean-gate polynomial. -/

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

def Nonnegative {X A : Type} (energy : X → A → Int) : Prop :=
  ∀ x a, 0 ≤ energy x a

structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

theorem bit_idempotent (b : Bool) : bit b * bit b = bit b := by cases b <;> decide

def sumFn (n : Nat) (f : Fin n → Int) : Int := (List.ofFn f).sum

theorem sumFn_zero (n : Nat) : sumFn n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumFn, List.ofFn_succ, sumFn] at ih ⊢; exact ih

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

inductive LTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
deriving Repr

abbrev Affine (n : Nat) := List (LTerm n)

def linearTermEval {n : Nat} (x : Assignment n) : LTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)

def linearTermScale {n : Nat} (scale : Int) : LTerm n → LTerm n
  | .constant value => .constant (scale * value)
  | .linear value i => .linear (scale * value) i

def affineScale {n : Nat} (scale : Int) (a : Affine n) : Affine n :=
  a.map (linearTermScale scale)

def multiplyLinearTerms {n : Nat} : LTerm n → LTerm n → QTerm n
  | .constant a, .constant b => .constant (a * b)
  | .constant a, .linear b j => .linear (a * b) j
  | .linear a i, .constant b => .linear (a * b) i
  | .linear a i, .linear b j => .product (a * b) i j

theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by
  simp [termsEval, List.sum_append]

def affineProduct {n : Nat} : Affine n → Affine n → List (QTerm n)
  | [], _ => []
  | a :: ts, b => b.map (multiplyLinearTerms a) ++ affineProduct ts b

def affineProductQubo {n : Nat} (a b : Affine n) : Quadratic n :=
  termsCompile (affineProduct a b)

def affineDifference {n : Nat} (a b : Affine n) : Affine n := a ++ affineScale (-1) b

def natBit (b : Bool) : Nat := if b then 1 else 0

abbrev registerWidth (cap : Nat) : Nat := if cap = 0 then 0 else cap.log2 + 1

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

def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)

def binaryAffine {total : Nat} : (width : Nat) → (Fin width → Fin total) → Affine total
  | 0, _ => []
  | width + 1, embed => .linear 1 (embed 0) ::
      affineScale 2 (binaryAffine width (fun i => embed i.succ))

theorem boundedAffine._proof_3 (cap : Nat) (i : Fin (cap+1).log2) :
    i.val+1 < registerWidth (cap+1) := by simp [registerWidth]
theorem boundedAffine._proof_4 (cap : Nat) : 0 < registerWidth (cap+1) := by
  simp [registerWidth]
def boundedAffine {total : Nat} :
    (cap : Nat) → (Fin (registerWidth cap) → Fin total) → Affine total
  | 0, _ => []
  | cap + 1, embed =>
    binaryAffine (cap + 1).log2
      (fun i => embed ⟨i.val + 1, boundedAffine._proof_3 cap i⟩) ++
    [.linear ((cap + 2 - 2 ^ (cap + 1).log2 : Nat) : Int)
      (embed ⟨0, boundedAffine._proof_4 cap⟩)]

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

def parityBitsQubo (arity cap : Nat) (offset : Int) :
    Quadratic (arity + registerWidth cap) :=
  let p := populationAffine arity (inputIndex arity (registerWidth cap))
  let t := [LTerm.constant offset] ++
    affineScale 2 (boundedAffine cap (auxIndex arity (registerWidth cap)))
  let d := affineDifference p t
  affineProductQubo d d

abbrev reindexTerm.match_1.{u_1} : {n : Nat} →
    (motive : QTerm n → Sort u_1) → (x : QTerm n) →
    ((v : Int) → motive (.constant v)) →
    ((v : Int) → (i : Fin n) → motive (.linear v i)) →
    ((v : Int) → (i j : Fin n) → motive (.product v i j)) → motive x :=
  fun {n} motive x h_1 h_2 h_3 =>
    @QTerm.casesOn.{u_1} n (fun x => motive x) x
      (fun value => h_1 value) (fun value i => h_2 value i)
      (fun value i j => h_3 value i j)
def reindexTerm {n m : Nat} (index : Fin n → Fin m) : QTerm n → QTerm m :=
  fun x => reindexTerm.match_1 (fun _ => QTerm m) x
    (fun v => .constant v)
    (fun v i => .linear v (index i))
    (fun v i j => .product v (index i) (index j))
def reindexTerms {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) : List (QTerm m) :=
  ts.map (reindexTerm index)

theorem reindex_term_eval {n m : Nat} (index : Fin n → Fin m)
    (t : QTerm n) (x : Assignment m) :
    termEval x (reindexTerm index t) = termEval (fun i => x (index i)) t := by
  cases t <;> rfl

theorem reindex_terms_eval {n m : Nat} (index : Fin n → Fin m)
    (ts : List (QTerm n)) (x : Assignment m) :
    termsEval (reindexTerms index ts) x = termsEval ts (fun i => x (index i)) := by
  unfold termsEval reindexTerms
  rw [List.map_map]
  congr 1
  apply List.map_congr_left
  intro t _
  exact reindex_term_eval index t x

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

abbrev complementTerm.match_1.{u_1} : {n : Nat} →
    (motive : QTerm n → Sort u_1) → (x : QTerm n) →
    ((v : Int) → motive (.constant v)) →
    ((v : Int) → (i : Fin n) → motive (.linear v i)) →
    ((v : Int) → (i j : Fin n) → motive (.product v i j)) → motive x :=
  fun {n} motive x h_1 h_2 h_3 =>
    @QTerm.casesOn.{u_1} n (fun x => motive x) x
      (fun value => h_1 value) (fun value i => h_2 value i)
      (fun value i j => h_3 value i j)
def complementTerm {n : Nat} (flip : Fin n → Bool) : QTerm n → List (QTerm n) :=
  fun x => complementTerm.match_1 (fun _ => List (QTerm n)) x
    (fun v => [.constant v])
    (fun v i => if flip i then [.constant v,.linear (-v) i] else [.linear v i])
    (fun v i j =>
      if flip i then
        if flip j then [.constant v,.linear (-v) i,.linear (-v) j,.product v i j]
        else [.linear v j,.product (-v) i j]
      else if flip j then [.linear v i,.product (-v) i j]
      else [.product v i j])
def complementTerms {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) : List (QTerm n) :=
  ts.flatMap (complementTerm flip)

theorem complement_term_eval {n : Nat} (flip : Fin n → Bool)
    (t : QTerm n) (x : Assignment n) :
    termsEval (complementTerm flip t) x =
      termEval (fun i => Bool.xor (x i) (flip i)) t := by
  cases t with
  | constant v => simp [complementTerm,complementTerm.match_1,termsEval,termEval]
  | linear v i =>
    cases hf : flip i <;> cases hx : x i <;>
      simp [complementTerm,complementTerm.match_1,termsEval,termEval,hf,hx,bit] <;> omega
  | product v i j =>
    cases hi : flip i <;> cases hj : flip j <;>
      cases hx : x i <;> cases hy : x j <;>
      simp [complementTerm,complementTerm.match_1,termsEval,termEval,hi,hj,hx,hy,bit] <;> omega

theorem complement_terms_eval {n : Nat} (flip : Fin n → Bool)
    (ts : List (QTerm n)) (x : Assignment n) :
    termsEval (complementTerms flip ts) x =
      termsEval ts (fun i => Bool.xor (x i) (flip i)) := by
  unfold complementTerms
  rw [flatmap_terms_eval]
  simp only [complement_term_eval]
  rfl

-- Keep the generated matcher distinct from the population register matcher.
set_option bootstrap.genMatcherCode false in
def populationPairTerms {total : Nat} :
    (n : Nat) → (Fin n → Fin total) → List (QTerm total)
  | 0,_ => []
  | n+1,embed =>
    affineProduct [.linear 1 (embed 0)]
      (populationAffine n (fun i => embed i.succ)) ++
        populationPairTerms n (fun i => embed i.succ)

def weightedAffine {total : Nat} :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → Affine total
  | 0,_,_ => []
  | m+1,w,embed => .linear (w 0) (embed 0) ::
      weightedAffine m (fun i => w i.succ) (fun i => embed i.succ)

def olderKSatTerms (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset : Int) : List (QTerm (n+m)) :=
  affineProduct
    ([.constant (1-(n : Int))] ++ weightedAffine m w (auxIndex n m))
    (populationAffine n (inputIndex n m)) ++
  populationPairTerms n (inputIndex n m) ++
  reindexTerms (auxIndex n m) auxiliary ++ [.constant offset]

def olderKSatQubo (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset : Int) : Quadratic (n+m) :=
  termsCompile (olderKSatTerms n m w auxiliary offset)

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

-- Share the weighted matcher at the same two definitions as the canonical source.
set_option bootstrap.genMatcherCode false in
def weightedPairTerms {total : Nat} :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → List (QTerm total)
  | 0,_,_ => []
  | m+1,w,embed =>
    affineProduct [.linear (w 0) (embed 0)]
      (weightedAffine m (fun i => w i.succ) (fun i => embed i.succ)) ++
    weightedPairTerms m (fun i => w i.succ) (fun i => embed i.succ)

set_option bootstrap.genMatcherCode false in
def olderAuxiliaryLinear {total : Nat} (n : Int) :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → List (QTerm total)
  | 0,_,_ => []
  | m+1,w,embed => .linear (w 0*(w 0-(2*n-1))/2) (embed 0) ::
    olderAuxiliaryLinear n m (fun i => w i.succ) (fun i => embed i.succ)

def olderAuxiliaryTerms (n : Nat) (m : Nat) (w : Fin m → Int) : List (QTerm m) :=
  olderAuxiliaryLinear (n : Int) m w id ++ weightedPairTerms m w id

def binaryWeights : (m : Nat) → Fin m → Int
  | 0 => Fin.elim0
  | m+1 => Fin.cases 1 (fun i => 2*binaryWeights m i)

def olderRangeWeights (span : Nat) : (m : Nat) → Fin m → Int
  | 0 => Fin.elim0
  | m+1 => Fin.cases ((span+1-2^(m+1) : Nat) : Int)
      (fun i => 2*binaryWeights m i)

def olderGeneralClauseQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  olderKSatQubo n (n-1).log2 (olderRangeWeights (n-1) (n-1).log2)
    (olderAuxiliaryTerms n (n-1).log2 (olderRangeWeights (n-1) (n-1).log2))
    ((n : Int)*((n : Int)-1)/2)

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

def smallDisjunctionQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  { constant := 1, linear := fun _ => -1, pair := fun _ _ => 1 }

def optimalDisjunctionQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  if 3 ≤ n then olderGeneralClauseQubo n else smallDisjunctionQubo n

def optimalSignedClauseQubo (n : Nat) (flags : Assignment n) :
    Quadratic (n+(n-1).log2) :=
  flipInputQubo n (n-1).log2 flags (optimalDisjunctionQubo n)

abbrev orOutputAuxiliaryCount (k : Nat) := (k+1-1).log2

def orOutputFlags (k : Nat) : Assignment (k+1) := Fin.cases true (fun _ => false)

theorem orOutputQubo._proof_1 {k : Nat} :
    @NeZero Nat (@Zero.ofOfNat0 Nat (@instOfNatNat (nat_lit 0))) (k+1) :=
  instNeZeroNatHAdd_1

def orOutputQubo (k : Nat) : Quadratic ((k+1)+(orOutputAuxiliaryCount k)) :=
  termsCompile
    (quadraticTermList (optimalSignedClauseQubo (k+1) (orOutputFlags k)) ++
     affineProduct [.constant 1,.linear (-1) (inputIndex (k+1) (orOutputAuxiliaryCount k)
       (@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
         (@Fin.instOfNat (k+1) (@orOutputQubo._proof_1 k) (nat_lit 0))))]
       (populationAffine k (fun i => inputIndex (k+1) (orOutputAuxiliaryCount k) i.succ)))

def andOutputQubo (k : Nat) : Quadratic ((k+1)+orOutputAuxiliaryCount k) :=
  flipInputQubo (k+1) (orOutputAuxiliaryCount k) (fun _ => true) (orOutputQubo k)

abbrev xorOutputAuxiliaryCount (k : Nat) := registerWidth (k/2)

def xorOutputQubo (k : Nat) : Quadratic ((k+1)+xorOutputAuxiliaryCount k) :=
  flipInputQubo (k+1) (xorOutputAuxiliaryCount k) (orOutputFlags k)
    (parityBitsQubo (k+1) (k/2) 1)

structure IndexedClauseLiteral (n : Nat) where
  input : Fin n
  negated : Bool

def indexedClauseInput {n : Nat} (cs : List (IndexedClauseLiteral n))
    (x : Assignment n) : Assignment cs.length :=
  fun i => x (cs.get i).input

def indexedClauseFlags {n : Nat} (cs : List (IndexedClauseLiteral n)) :
    Assignment cs.length := fun i => (cs.get i).negated

def familyLeftWires (n m k : Nat) : Fin (n+m) → Fin (n+(m+k)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

def familyTailWires (n m k : Nat) : Fin (n+k) → Fin (n+(m+k)) :=
  fun i => if h : i.val < n then ⟨i.val,by omega⟩ else
    ⟨i.val+m,by have hi := i.isLt; omega⟩

theorem join_assignment_split (n m : Nat) (s : Assignment (n+m)) :
    joinAssignment (fun i => s (inputIndex n m i)) (fun i => s (auxIndex n m i)) = s := by
  funext i
  by_cases hi : i.val < n
  · simp [joinAssignment,hi,inputIndex]
  · simp only [joinAssignment,hi,dite_false,auxIndex]
    apply congrArg s
    apply Fin.ext
    change n+(i.val-n) = i.val
    omega

theorem family_left_wires_assignment (n m k : Nat) (x : Assignment n)
    (s : Assignment m) (t : Assignment k) :
    (fun i => joinAssignment x (joinAssignment s t) (familyLeftWires n m k i)) =
      joinAssignment x s := by
  funext i
  by_cases hi : i.val < n
  · simp [familyLeftWires,joinAssignment,hi]
  · have hin : i.val-n < m := by have hb := i.isLt; omega
    simp [familyLeftWires,joinAssignment,hi,hin]

theorem family_tail_wires_assignment (n m k : Nat) (x : Assignment n)
    (s : Assignment m) (t : Assignment k) :
    (fun i => joinAssignment x (joinAssignment s t) (familyTailWires n m k i)) =
      joinAssignment x t := by
  funext i
  by_cases hi : i.val < n
  · simp [familyTailWires,joinAssignment,hi]
  · have hg : ¬ i.val+m < n := by omega
    have hin : ¬ i.val+m-n < m := by omega
    have he : i.val+m-n-m = i.val-n := by omega
    simp [familyTailWires,joinAssignment,hi,hg,hin,he]

structure CompiledConstraint (n : Nat) where
  auxiliaryCount : Nat
  qubo : Quadratic (n+auxiliaryCount)
  relation : Assignment n → Prop
  certificate : Encodes
    (fun (x : Assignment n) (s : Assignment auxiliaryCount) =>
      qubo.eval (joinAssignment x s)) relation

abbrev constraintFamilyAuxiliaryCount {n : Nat} :
    List (CompiledConstraint n) → Nat
  | [] => 0
  | c::cs => c.auxiliaryCount + constraintFamilyAuxiliaryCount cs

def constraintFamilyTerms {n : Nat} :
    (cs : List (CompiledConstraint n)) →
      List (QTerm (n+constraintFamilyAuxiliaryCount cs))
  | [] => []
  | c::cs =>
    reindexTerms
      (familyLeftWires n c.auxiliaryCount (constraintFamilyAuxiliaryCount cs))
      (quadraticTermList c.qubo) ++
    reindexTerms
      (familyTailWires n c.auxiliaryCount (constraintFamilyAuxiliaryCount cs))
      (constraintFamilyTerms cs)

def constraintFamilyQubo {n : Nat} (cs : List (CompiledConstraint n)) :
    Quadratic (n+constraintFamilyAuxiliaryCount cs) :=
  termsCompile (constraintFamilyTerms cs)

theorem constraint_family_qubo_join {n : Nat} (c : CompiledConstraint n)
    (cs : List (CompiledConstraint n)) (x : Assignment n)
    (s : Assignment c.auxiliaryCount)
    (t : Assignment (constraintFamilyAuxiliaryCount cs)) :
    (constraintFamilyQubo (c::cs)).eval
        (joinAssignment x (joinAssignment s t)) =
      c.qubo.eval (joinAssignment x s) +
      (constraintFamilyQubo cs).eval (joinAssignment x t) := by
  simp only [constraintFamilyQubo,termsCompile_correct]
  rw [constraintFamilyTerms,termsEval_append,reindex_terms_eval,reindex_terms_eval,
    family_left_wires_assignment,family_tail_wires_assignment,
    quadratic_term_list_eval]

theorem constraint_family_encodes {n : Nat} (cs : List (CompiledConstraint n)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (constraintFamilyAuxiliaryCount cs)) =>
        (constraintFamilyQubo cs).eval (joinAssignment x s))
      (fun x => ∀ c ∈ cs, c.relation x) := by
  induction cs with
  | nil =>
    refine ⟨?_,?_⟩
    · intro x s
      simp [constraintFamilyQubo,constraintFamilyTerms,termsCompile_correct,termsEval]
    · intro x
      constructor
      · intro _ c hc
        cases hc
      · intro _
        exact ⟨fun _ => false,by
          simp [constraintFamilyQubo,constraintFamilyTerms,termsCompile_correct,termsEval]⟩
  | cons c cs ih =>
    refine ⟨?_,?_⟩
    · intro x s
      change 0 ≤ (constraintFamilyQubo (c::cs)).eval (joinAssignment x s)
      let a : Assignment c.auxiliaryCount :=
        fun i => s (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
      let b : Assignment (constraintFamilyAuxiliaryCount cs) :=
        fun i => s (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
      have hs : joinAssignment a b = s := join_assignment_split _ _ s
      have ha := c.certificate.nonnegative x a
      have hb := ih.nonnegative x b
      rw [← hs,constraint_family_qubo_join]
      omega
    · intro x
      constructor
      · rintro ⟨s,hs⟩
        let a : Assignment c.auxiliaryCount :=
          fun i => s (inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
        let b : Assignment (constraintFamilyAuxiliaryCount cs) :=
          fun i => s (auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) i)
        have hs' : joinAssignment a b = s := join_assignment_split _ _ s
        rw [← hs',constraint_family_qubo_join] at hs
        have ha := c.certificate.nonnegative x a
        have hb := ih.nonnegative x b
        have hca := (c.certificate.zero_iff x).mp ⟨a,by omega⟩
        have hcb := (ih.zero_iff x).mp ⟨b,by omega⟩
        intro d hd
        rcases List.mem_cons.mp hd with he | ht
        · subst d; exact hca
        · exact hcb d ht
      · intro hx
        obtain ⟨a,ha⟩ := (c.certificate.zero_iff x).mpr (hx c (by simp))
        obtain ⟨b,hb⟩ := (ih.zero_iff x).mpr
          (by intro d hd; exact hx d (by simp [hd]))
        exact ⟨joinAssignment a b,by rw [constraint_family_qubo_join,ha,hb]; rfl⟩

def reassociatePrimaryWires (n k m : Nat) : Fin ((n+k)+m) → Fin (n+(k+m)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

theorem reassociate_primary_assignment (n k m : Nat) (x : Assignment n)
    (r : Assignment k) (s : Assignment m) :
    (fun i => joinAssignment x (joinAssignment r s) (reassociatePrimaryWires n k m i)) =
      joinAssignment (joinAssignment x r) s := by
  funext i
  by_cases hn : i.val < n
  · have hnk : i.val < n+k := by omega
    simp [reassociatePrimaryWires,joinAssignment,hn,hnk]
  · by_cases hnk : i.val < n+k
    · have hk : i.val-n < k := by omega
      simp [reassociatePrimaryWires,joinAssignment,hn,hnk,hk]
    · have hk : ¬ i.val-n < k := by omega
      simp [reassociatePrimaryWires,joinAssignment,hn,hnk,hk]
      apply congrArg s
      apply Fin.ext
      change i.val-n-k = i.val-(n+k)
      omega

def existentialPrimaryQubo (n k m : Nat) (q : Quadratic ((n+k)+m)) :
    Quadratic (n+(k+m)) :=
  termsCompile (reindexTerms (reassociatePrimaryWires n k m) (quadraticTermList q))

theorem existential_primary_qubo_eval (n k m : Nat) (q : Quadratic ((n+k)+m))
    (x : Assignment n) (r : Assignment k) (s : Assignment m) :
    (existentialPrimaryQubo n k m q).eval
      (joinAssignment x (joinAssignment r s)) =
      q.eval (joinAssignment (joinAssignment x r) s) := by
  rw [existentialPrimaryQubo,termsCompile_correct,reindex_terms_eval,
    reassociate_primary_assignment,quadratic_term_list_eval]

theorem existential_primary_encodes (n k m : Nat)
    (q : Quadratic ((n+k)+m)) (relation : Assignment (n+k) → Prop)
    (he : Encodes
      (fun (z : Assignment (n+k)) (s : Assignment m) =>
        q.eval (joinAssignment z s)) relation) :
    Encodes
      (fun (x : Assignment n) (a : Assignment (k+m)) =>
        (existentialPrimaryQubo n k m q).eval (joinAssignment x a))
      (fun x => ∃ r : Assignment k, relation (joinAssignment x r)) := by
  refine ⟨?_,?_⟩
  · intro x a
    change 0 ≤ (existentialPrimaryQubo n k m q).eval (joinAssignment x a)
    let r : Assignment k := fun i => a (inputIndex k m i)
    let s : Assignment m := fun i => a (auxIndex k m i)
    have ha : joinAssignment r s = a := join_assignment_split _ _ a
    rw [← ha,existential_primary_qubo_eval]
    exact he.nonnegative (joinAssignment x r) s
  · intro x
    constructor
    · rintro ⟨a,ha⟩
      let r : Assignment k := fun i => a (inputIndex k m i)
      let s : Assignment m := fun i => a (auxIndex k m i)
      have heq : joinAssignment r s = a := join_assignment_split _ _ a
      rw [← heq,existential_primary_qubo_eval] at ha
      exact ⟨r,(he.zero_iff (joinAssignment x r)).mp ⟨s,ha⟩⟩
    · rintro ⟨r,hr⟩
      obtain ⟨s,hs⟩ := (he.zero_iff (joinAssignment x r)).mpr hr
      exact ⟨joinAssignment r s,by rw [existential_primary_qubo_eval]; exact hs⟩

theorem pullbackPrimaryWires._proof_2 {arity aux : Nat} (i : Fin (arity + aux))
    (h : ¬ i.val < arity) : i.val - arity < aux := by
  have hi := i.isLt
  omega

def pullbackPrimaryWires (n k m : Nat) (w : Fin k → Fin n) :
    Fin (k+m) → Fin (n+m) :=
  fun i => if h : i.val < k then inputIndex n m (w ⟨i.val,h⟩)
    else auxIndex n m ⟨i.val-k,pullbackPrimaryWires._proof_2 i h⟩

theorem pullback_primary_assignment (n k m : Nat) (w : Fin k → Fin n)
    (x : Assignment n) (s : Assignment m) :
    (fun i => joinAssignment x s (pullbackPrimaryWires n k m w i)) =
      joinAssignment (fun i => x (w i)) s := by
  funext i
  by_cases hi : i.val < k
  · simp [pullbackPrimaryWires,hi,joinAssignment,inputIndex]
  · have hn : ¬ n+(i.val-k) < n := by omega
    simp [pullbackPrimaryWires,hi,joinAssignment,auxIndex,hn]

def pullbackPrimaryQubo (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) : Quadratic (n+m) :=
  termsCompile (reindexTerms (pullbackPrimaryWires n k m w) (quadraticTermList q))

theorem pullback_primary_qubo_eval (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (x : Assignment n) (s : Assignment m) :
    (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s) =
      q.eval (joinAssignment (fun i => x (w i)) s) := by
  rw [pullbackPrimaryQubo,termsCompile_correct,reindex_terms_eval,
    pullback_primary_assignment,quadratic_term_list_eval]

inductive BooleanGateKind where
  | orGate | andGate | xorGate
  deriving DecidableEq

def booleanGateValue (g : BooleanGateKind) (k : Nat) (x : Assignment k) : Bool :=
  match g with
  | .orGate => disjunction k x
  | .andGate => conjunction k x
  | .xorGate => parity k x

abbrev booleanGateAuxiliaryCount (g : BooleanGateKind) (k : Nat) : Nat :=
  match g with
  | .orGate => orOutputAuxiliaryCount k
  | .andGate => orOutputAuxiliaryCount k
  | .xorGate => xorOutputAuxiliaryCount k

def booleanGateQubo (g : BooleanGateKind) (k : Nat) :
    Quadratic ((k+1)+booleanGateAuxiliaryCount g k) :=
  match g with
  | .orGate => orOutputQubo k
  | .andGate => andOutputQubo k
  | .xorGate => xorOutputQubo k

theorem GroupingTraversalGateCertificate._proof_1 {k : Nat} :
    @NeZero Nat (@Zero.ofOfNat0 Nat (@instOfNatNat (nat_lit 0))) (k+1) :=
  instNeZeroNatHAdd_1

def GroupingTraversalGateCertificate : Prop :=
  ∀ (g : BooleanGateKind) (k : Nat),
    Encodes
      (fun (z : Assignment (k+1)) (s : Assignment (booleanGateAuxiliaryCount g k)) =>
        (booleanGateQubo g k).eval (joinAssignment z s))
      (fun z => z (@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
        (@Fin.instOfNat (k+1) (@GroupingTraversalGateCertificate._proof_1 k) (nat_lit 0))) =
        booleanGateValue g k (fun i => z i.succ))

def indexedGatePrimaryMap {n : Nat} (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) : Fin (cs.length+1) → Fin n :=
  Fin.cases output (fun i => (cs.get i).input)

def indexedGateFlags {n : Nat} (cs : List (IndexedClauseLiteral n)) :
    Assignment (cs.length+1) := Fin.cases false (indexedClauseFlags cs)

theorem indexed_gate_signed_assignment {n : Nat} (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) (x : Assignment n) :
    clauseLiteralAssignment (indexedGateFlags cs)
        (fun i => x (indexedGatePrimaryMap output cs i)) =
      Fin.cases (x output)
        (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · simp [clauseLiteralAssignment,indexedGateFlags,indexedGatePrimaryMap]
  · rfl

def indexedGateQubo {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) :
    Quadratic (n+booleanGateAuxiliaryCount g cs.length) :=
  pullbackPrimaryQubo n (cs.length+1) (booleanGateAuxiliaryCount g cs.length)
    (indexedGatePrimaryMap output cs)
    (flipInputQubo (cs.length+1) (booleanGateAuxiliaryCount g cs.length)
      (indexedGateFlags cs) (booleanGateQubo g cs.length))

theorem indexed_gate_qubo_eval {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) (x : Assignment n)
    (s : Assignment (booleanGateAuxiliaryCount g cs.length)) :
    (indexedGateQubo g output cs).eval (joinAssignment x s) =
      (booleanGateQubo g cs.length).eval
        (joinAssignment
          (Fin.cases (x output)
            (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))) s) := by
  rw [indexedGateQubo,pullback_primary_qubo_eval,flip_input_qubo_eval,
    indexed_gate_signed_assignment]

theorem grouping_indexed_gate_encodes (certificate : GroupingTraversalGateCertificate) {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (booleanGateAuxiliaryCount g cs.length)) =>
        (indexedGateQubo g output cs).eval (joinAssignment x s))
      (fun x => x output = booleanGateValue g cs.length
        (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))) := by
  have he := certificate g cs.length
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (indexedGateQubo g output cs).eval (joinAssignment x s)
    rw [indexed_gate_qubo_eval]
    let z : Assignment (cs.length+1) := Fin.cases (x output)
      (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
    have hn : 0 ≤ (booleanGateQubo g cs.length).eval (joinAssignment z s) :=
      he.nonnegative z s
    exact hn
  · intro x
    simp only [indexed_gate_qubo_eval]
    let z : Assignment (cs.length+1) := Fin.cases (x output)
      (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
    have hz := he.zero_iff z
    simpa only [z,Fin.cases_zero,Fin.cases_succ] using hz

def groupingIndexedGateConstraint (certificate : GroupingTraversalGateCertificate) {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) : CompiledConstraint n where
  auxiliaryCount := booleanGateAuxiliaryCount g cs.length
  qubo := indexedGateQubo g output cs
  relation := fun x => x output = booleanGateValue g cs.length
    (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
  certificate := grouping_indexed_gate_encodes certificate g output cs

def currentGenericPair (g : BooleanGateKind) (a b : Bool) : Bool :=
  match g with
  | .andGate => a && b
  | .orGate => a || b
  | .xorGate => a ^^ b

inductive CurrentGroupingExpr (n : Nat) where
  | constant (value : Bool)
  | literal (wire : Fin n) (negative : Bool)
  | branch (gate : BooleanGateKind) (left right : CurrentGroupingExpr n)

def currentGroupingEval {n : Nat} : CurrentGroupingExpr n → Assignment n → Bool
  | .constant v,_ => v
  | .literal w s,x => x w ^^ s
  | .branch g l r,x => currentGenericPair g (currentGroupingEval l x)
      (currentGroupingEval r x)

theorem grouping_binary_gate_relation_with (certificate : GroupingTraversalGateCertificate) {P : Nat} (g : BooleanGateKind)
    (out a b : Fin P) (x : Assignment P) :
    (groupingIndexedGateConstraint certificate g out [⟨a,false⟩,⟨b,false⟩]).relation x ↔
      x out = currentGenericPair g (x a) (x b) := by
  cases g <;> simp [groupingIndexedGateConstraint,booleanGateValue,currentGenericPair,
    conjunction,disjunction,parity,clauseLiteralAssignment,indexedClauseFlags,
    indexedClauseInput]

def groupingTraversalConstraintWith (certificate : GroupingTraversalGateCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) : CompiledConstraint P :=
  match e with
  | .constant v => groupingIndexedGateConstraint certificate (if v then .andGate else .orGate) out []
  | .literal i negative => groupingIndexedGateConstraint certificate .andGate out [⟨wire i,negative⟩]
  | .branch g l r =>
    let lift := inputIndex P 2
    let cs := [groupingTraversalConstraintWith certificate l (fun i => lift (wire i)) (auxIndex P 2 0),
      groupingTraversalConstraintWith certificate r (fun i => lift (wire i)) (auxIndex P 2 1),
      groupingIndexedGateConstraint certificate g (lift out) [⟨auxIndex P 2 0,false⟩,⟨auxIndex P 2 1,false⟩]]
    { auxiliaryCount := 2+constraintFamilyAuxiliaryCount cs
      qubo := existentialPrimaryQubo P 2 _ (constraintFamilyQubo cs)
      relation := fun x => ∃ s : Assignment 2,∀ c∈cs,c.relation (joinAssignment x s)
      certificate := existential_primary_encodes P 2 _ _ _ (constraint_family_encodes cs) }

theorem grouping_traversal_relation_with (certificate : GroupingTraversalGateCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) (x : Assignment P) :
    (groupingTraversalConstraintWith certificate e wire out).relation x ↔
      x out = currentGroupingEval e (fun i => x (wire i)) := by
  induction e generalizing P with
  | constant v =>
    cases v <;> simp [groupingTraversalConstraintWith,groupingIndexedGateConstraint,currentGroupingEval,
      booleanGateValue,conjunction,disjunction]
  | literal i negative =>
    simp [groupingTraversalConstraintWith,groupingIndexedGateConstraint,currentGroupingEval,
      booleanGateValue,conjunction,clauseLiteralAssignment,indexedClauseFlags,
      indexedClauseInput]
  | branch g l r il ir =>
    change (∃ s : Assignment 2,∀ c∈[
      groupingTraversalConstraintWith certificate l (fun i => inputIndex P 2 (wire i)) (auxIndex P 2 0),
      groupingTraversalConstraintWith certificate r (fun i => inputIndex P 2 (wire i)) (auxIndex P 2 1),
      groupingIndexedGateConstraint certificate g (inputIndex P 2 out)
        [⟨auxIndex P 2 0,false⟩,⟨auxIndex P 2 1,false⟩]],
      c.relation (joinAssignment x s)) ↔ _
    simp only [List.forall_mem_cons,List.not_mem_nil,forall_false,il,ir,
      grouping_binary_gate_relation_with,joinAssignment_input,joinAssignment_aux,currentGroupingEval]
    constructor
    · rintro ⟨s,hl,hr,ho⟩
      rw [hl,hr] at ho
      exact ho.1
    · intro ho
      let s : Assignment 2 := Fin.cases (currentGroupingEval l (fun i => x (wire i)))
        (fun _ => currentGroupingEval r (fun i => x (wire i)))
      exact ⟨s, rfl, rfl, ho, fun _ => trivial⟩

theorem grouping_traversal_qubo_encodes_with (certificate : GroupingTraversalGateCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (groupingTraversalConstraintWith certificate e wire out).auxiliaryCount) =>
      (groupingTraversalConstraintWith certificate e wire out).qubo.eval (joinAssignment x s))
      (fun x => x out = currentGroupingEval e (fun i => x (wire i))) := by
  have he := (groupingTraversalConstraintWith certificate e wire out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans (grouping_traversal_relation_with certificate e wire out x)⟩

end CryptoQUBO
end
