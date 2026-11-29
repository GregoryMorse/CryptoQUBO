module
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Algebra.BigOperators.Ring.List
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Data.List.FinRange
public import Mathlib.Tactic.Abel
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Basic.Real.Basic
public import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! # QUBO encodings for Boolean logic and cryptography

The newer paper’s fixed-output XOR–AND compiler realizes its prescribed output
relation by a nonnegative QUBO. For the older paper, a weighted family of
equal-arity clauses has a real QUBO that attains the violated-clause cost.
The auxiliary lower bound ranges over real quadratic encodings of the clauses
when each clause is encoded separately. -/

@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
noncomputable section
abbrev Assignment (n : Nat) := Fin n → Bool
local notation "coreIntSum" =>
  @List.sum Int Int.instAdd (@Zero.ofOfNat0 Int (@instOfNat (nat_lit 0)))
local notation "powTwo" =>
  @HPow.hPow Nat Nat Nat (@instHPow Nat Nat (@instPowNat Nat instNatPowNat)) 2

def bit (b : Bool) : Int := if b then 1 else 0

structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int

def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + coreIntSum (List.ofFn fun i => q.linear i * bit (x i)) +
    coreIntSum (List.ofFn fun i => coreIntSum (List.ofFn fun j =>
      if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0))

def quadZero (n : Nat) : Quadratic n := ⟨0, fun _ => 0, fun _ _ => 0⟩

def quadAdd {n : Nat} (a b : Quadratic n) : Quadratic n :=
  ⟨a.constant + b.constant, fun i => a.linear i + b.linear i,
    fun i j => a.pair i j + b.pair i j⟩

def quadConstant (n : Nat) (value : Int) : Quadratic n :=
  ⟨value, fun _ => 0, fun _ _ => 0⟩

def quadLinear {n : Nat} (value : Int) (i : Fin n) : Quadratic n :=
  ⟨0, fun j => if j = i then value else 0, fun _ _ => 0⟩

def quadPair {n : Nat} (value : Int) (i j : Fin n) : Quadratic n :=
  ⟨0, fun _ => 0, fun u v => if u = i ∧ v = j then value else 0⟩

inductive QTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
  | product (value : Int) (i j : Fin n)
deriving Repr

def termEval {n : Nat} (x : Assignment n) : QTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)
  | .product value i j => value * bit (x i) * bit (x j)

def termsEval {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : Int :=
  coreIntSum (ts.map (termEval x))

def termCompile {n : Nat} : QTerm n → Quadratic n
  | .constant value => quadConstant n value
  | .linear value i => quadLinear value i
  | .product value i j =>
    if i = j then quadLinear value i
    else if i.val < j.val then quadPair value i j else quadPair value j i

def termsCompile {n : Nat} : List (QTerm n) → Quadratic n
  | [] => quadZero n
  | t :: ts => quadAdd (termCompile t) (termsCompile ts)
-- Evaluation of compiled quadratic terms

private theorem ofFn_sum {n : Nat} (f : Fin n → Int) :
    coreIntSum (List.ofFn f) = ∑ i, f i := by
  induction n with
  | zero => simp
  | succ n ih => rw [List.ofFn_succ, List.sum_cons, Fin.sum_univ_succ, ih]

theorem quadZero_eval (n : Nat) (x : Assignment n) : (quadZero n).eval x = 0 := by
  simp [quadZero, Quadratic.eval]

theorem quadAdd_eval {n : Nat} (a b : Quadratic n) (x : Assignment n) :
    (quadAdd a b).eval x = a.eval x + b.eval x := by
  have splitPair (i j : Fin n) : (if i.val < j.val then
      (a.pair i j + b.pair i j) * bit (x i) * bit (x j) else 0) =
    (if i.val < j.val then a.pair i j * bit (x i) * bit (x j) else 0) +
    (if i.val < j.val then b.pair i j * bit (x i) * bit (x j) else 0) := by
    split <;> simp [*, add_mul]
  simp only [quadAdd, Quadratic.eval, ofFn_sum, splitPair]
  simp only [add_mul, Finset.sum_add_distrib]
  abel

theorem bit_idempotent (b : Bool) : bit b * bit b = bit b := by cases b <;> decide

theorem quadConstant_eval (n : Nat) (value : Int) (x : Assignment n) :
    (quadConstant n value).eval x = value := by simp [quadConstant, Quadratic.eval]

theorem quadLinear_eval {n : Nat} (value : Int) (i : Fin n) (x : Assignment n) :
    (quadLinear value i).eval x = value * bit (x i) := by
  have localize (j : Fin n) :
      (if j = i then value else 0) * bit (x j) = if j = i then value * bit (x i) else 0 := by
    split <;> simp_all
  simp [Quadratic.eval, quadLinear, ofFn_sum, localize]

theorem quadPair_eval {n : Nat} (value : Int) (i j : Fin n) (hij : i.val < j.val)
    (x : Assignment n) : (quadPair value i j).eval x = value * bit (x i) * bit (x j) := by
  have localize (u v : Fin n) :
      (if u.val < v.val then (if u = i ∧ v = j then value else 0) *
        bit (x u) * bit (x v) else 0) =
      (if u = i then (if v = j then value * bit (x i) * bit (x j) else 0) else 0) := by
    by_cases hu : u = i <;> by_cases hv : v = j <;> simp [hu, hv, hij]
  have collapse (u : Fin n) :
      (∑ v : Fin n, if u = i then (if v = j then value * bit (x i) * bit (x j) else 0) else 0) =
      if u = i then value * bit (x i) * bit (x j) else 0 := by
    by_cases hu : u = i <;> simp [hu]
  simp only [Quadratic.eval, quadPair, zero_mul, ofFn_sum, localize, collapse]
  simp

theorem termCompile_correct {n : Nat} (t : QTerm n) (x : Assignment n) : (termCompile t).eval x = termEval x t := by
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

theorem termsCompile_correct {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : (termsCompile ts).eval x = termsEval ts x := by
  induction ts with
  | nil => simp [termsCompile, termsEval, quadZero_eval]
  | cons t ts ih =>
    simp [termsCompile, termsEval, quadAdd_eval, termCompile_correct, ih]
-- Assignments and wire reindexing

def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
  ⟨i.val, by omega⟩

def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
  ⟨arity + i.val, by omega⟩

def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) : Assignment (arity + aux) := fun i =>
  if h : i.val < arity then x ⟨i.val, h⟩ else
    s ⟨i.val - arity, by have hi := i.isLt; omega⟩

set_option bootstrap.genMatcherCode false in
def reindexTerm {n m : Nat} (index : Fin n → Fin m) : QTerm n → QTerm m
  | .constant v => .constant v
  | .linear v i => .linear v (index i)
  | .product v i j => .product v (index i) (index j)

def reindexTerms {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) : List (QTerm m) :=
  ts.map (reindexTerm index)

theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by simp [termsEval, List.sum_append]

def natBit (b : Bool) : Nat := if b then 1 else 0

inductive LTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
deriving Repr

abbrev Affine (n : Nat) := List (LTerm n)

def linearTermEval {n : Nat} (x : Assignment n) : LTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)

def affineEval {n : Nat} (a : Affine n) (x : Assignment n) : Int :=
  coreIntSum (a.map (linearTermEval x))

def multiplyLinearTerms {n : Nat} : LTerm n → LTerm n → QTerm n
  | .constant a, .constant b => .constant (a * b)
  | .constant a, .linear b j => .linear (a * b) j
  | .linear a i, .constant b => .linear (a * b) i
  | .linear a i, .linear b j => .product (a * b) i j

def affineProduct {n : Nat} : Affine n → Affine n → List (QTerm n)
  | [], _ => []
  | a :: ts, b => b.map (multiplyLinearTerms a) ++ affineProduct ts b

def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)

def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)

def Nonnegative {X A : Type} (energy : X → A → Int) : Prop := ∀ x a, 0 ≤ energy x a

structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

theorem flatmap_terms_eval {n : Nat} {C : Type} (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) : termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih => rw [List.flatMap_cons,List.map_cons,List.sum_cons,termsEval_append,ih]

set_option linter.auxLemma false in
abbrev complementTerm.match_1.{u_1} {n : Nat}
    (motive : QTerm n → Sort u_1) (term : QTerm n)
    (constant : (v : Int) → motive (.constant v))
    (linear : (v : Int) → (i : Fin n) → motive (.linear v i))
    (product : (v : Int) → (i j : Fin n) → motive (.product v i j)) : motive term :=
  QTerm.casesOn term (fun v => constant v) (fun v i => linear v i) (fun v i j => product v i j)

set_option linter.auxLemma false in
def complementTerm {n : Nat} (flip : Fin n → Bool) (term : QTerm n) : List (QTerm n) :=
  complementTerm.match_1 (fun _ => List (QTerm n)) term
    (fun v => [.constant v])
    (fun v i =>
      if flip i then [.constant v,.linear (-v) i] else [.linear v i])
    (fun v i j =>
      if flip i then
        if flip j then [.constant v,.linear (-v) i,.linear (-v) j,.product v i j]
        else [.linear v j,.product (-v) i j]
      else
        if flip j then [.linear v i,.product (-v) i j]
        else [.product v i j])

def complementTerms {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) : List (QTerm n) :=
  ts.flatMap (complementTerm flip)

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
  simp only [quadraticTermList,termsEval_append,flatmap_terms_eval]
  simp only [termsEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,
    List.map_ofFn,Function.comp_def]
  simp only [hp,termEval,Int.add_zero,Quadratic.eval]

def clauseLiteralAssignment {n : Nat} (flags x : Assignment n) : Assignment n :=
  fun i => Bool.xor (x i) (flags i)

def flipInputQubo (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) : Quadratic (n+m) :=
  termsCompile (complementTerms (joinAssignment flags (fun _ => false : Assignment m))
    (quadraticTermList q))

def conjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => true
  | arity + 1, x => x 0 && conjunction arity (fun i => x i.succ)

def parity : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => Bool.xor (x 0) (parity arity (fun i => x i.succ))

def circuitBinaryAndQubo : Quadratic (3+0) :=
  termsCompile [.linear 3 0,.product 1 1 2,.product (-2) 0 1,.product (-2) 0 2]

def orOutputFlags (k : Nat) : Assignment (k+1) := Fin.cases true (fun _ => false)

abbrev registerWidth (cap : Nat) : Nat := if cap = 0 then 0 else cap.log2 + 1

def linearTermScale {n : Nat} (scale : Int) : LTerm n → LTerm n
  | .constant value => .constant (scale * value)
  | .linear value i => .linear (scale * value) i

def affineScale {n : Nat} (scale : Int) (a : Affine n) : Affine n :=
  a.map (linearTermScale scale)

def affineProductQubo {n : Nat} (a b : Affine n) : Quadratic n :=
  termsCompile (affineProduct a b)

def affineDifference {n : Nat} (a b : Affine n) : Affine n := a ++ affineScale (-1) b

def binaryAffine {total : Nat} : (width : Nat) → (Fin width → Fin total) → Affine total
  | 0, _ => []
  | width + 1, embed => .linear 1 (embed 0) ::
      affineScale 2 (binaryAffine width (fun i => embed i.succ))

set_option linter.auxLemma false in
theorem boundedAffine._proof_3 (cap : Nat) (i : Fin (cap+1).log2) :
    i.val+1 < registerWidth (cap+1) := by simp [registerWidth]

set_option linter.auxLemma false in
theorem boundedAffine._proof_4 (cap : Nat) : 0 < registerWidth (cap+1) := by simp [registerWidth]

set_option linter.auxLemma false in
def boundedAffine {total : Nat} :
    (cap : Nat) → (Fin (registerWidth cap) → Fin total) → Affine total
  | 0, _ => []
  | cap + 1, embed =>
    binaryAffine (cap + 1).log2
      (fun i => embed ⟨i.val + 1, boundedAffine._proof_3 cap i⟩) ++
    [.linear ((cap + 2 - powTwo (cap + 1).log2 : Nat) : Int)
      (embed ⟨0, boundedAffine._proof_4 cap⟩)]

def parityBitsQubo (arity cap : Nat) (offset : Int) :
    Quadratic (arity + registerWidth cap) :=
  let p := populationAffine arity (inputIndex arity (registerWidth cap))
  let t := [LTerm.constant offset] ++
    affineScale 2 (boundedAffine cap (auxIndex arity (registerWidth cap)))
  let d := affineDifference p t
  affineProductQubo d d

abbrev xorOutputAuxiliaryCount (k : Nat) := registerWidth (k/2)

def xorOutputQubo (k : Nat) : Quadratic ((k+1)+xorOutputAuxiliaryCount k) :=
  flipInputQubo (k+1) (xorOutputAuxiliaryCount k) (orOutputFlags k)
    (parityBitsQubo (k+1) (k/2) 1)

set_option linter.auxLemma false in
theorem pullbackPrimaryWires._proof_2 (k m : Nat) (i : Fin (k+m))
    (h : ¬ i.val < k) : i.val-k < m := by
  have hi := i.isLt
  omega

set_option linter.auxLemma false in
def pullbackPrimaryWires (n k m : Nat) (w : Fin k → Fin n) :
    Fin (k+m) → Fin (n+m) :=
  fun i => if h : i.val < k then inputIndex n m (w ⟨i.val,h⟩)
    else auxIndex n m ⟨i.val-k,pullbackPrimaryWires._proof_2 k m i h⟩

def pullbackPrimaryQubo (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) : Quadratic (n+m) :=
  termsCompile (reindexTerms (pullbackPrimaryWires n k m w) (quadraticTermList q))

structure CircuitConstraintData (n : Nat) where
  auxiliaryCount : Nat
  qubo : Quadratic (n+auxiliaryCount)
  relation : Assignment n → Prop

def pullbackCircuitData {n k : Nat} (w : Fin k → Fin n)
    (c : CircuitConstraintData k) : CircuitConstraintData n where
  auxiliaryCount := c.auxiliaryCount
  qubo := pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo
  relation := fun x => c.relation (fun i => x (w i))

def flipCircuitData {n : Nat} (flags : Assignment n)
    (c : CircuitConstraintData n) : CircuitConstraintData n where
  auxiliaryCount := c.auxiliaryCount
  qubo := flipInputQubo n c.auxiliaryCount flags c.qubo
  relation := fun x => c.relation (clauseLiteralAssignment flags x)

def xagSupportParity {n : Nat} (support : List (Fin n)) (z : Assignment n) : Bool :=
  match support with
  | [] => false
  | i::is => Bool.xor (z i) (xagSupportParity is z)

set_option linter.auxLemma false in
theorem xagXorData._proof_1 {n : Nat} :
    @NeZero Nat (@Zero.ofOfNat0 Nat (@instOfNatNat (nat_lit 0))) (n+1) :=
  instNeZeroNatHAdd_1
set_option linter.auxLemma false in
/-- The XOR branch with its canonical register width and sign on the output. -/

def xagXorData (k : Nat) : CircuitConstraintData (k+1) :=
  ⟨xorOutputAuxiliaryCount k, xorOutputQubo k,
    fun z => z (@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
      (@Fin.instOfNat (k+1) (@xagXorData._proof_1 k) (nat_lit 0))) = parity k (fun i => z i.succ)⟩
/-- The binary AND branch uses the Rosenberg quadratic with no auxiliary bits. -/

def xagAndData : CircuitConstraintData 3 :=
  ⟨0, circuitBinaryAndQubo, fun z => z 0 = conjunction 2 (fun i => z i.succ)⟩

def xagXorPort {n k : Nat} (output : Fin n) (inputs : Fin k → Fin n) : CircuitConstraintData n :=
  pullbackCircuitData (Fin.cases output inputs)
    (flipCircuitData (Fin.cases false (fun _ => false)) (xagXorData k))

def xagAndPort {n : Nat} (output x y : Fin n) : CircuitConstraintData n :=
  pullbackCircuitData (Fin.cases output (Fin.cases x (fun _ => y)))
    (flipCircuitData (Fin.cases false (fun _ => false)) xagAndData)

def familyLeftWires (n m k : Nat) : Fin (n+m) → Fin (n+(m+k)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

def familyTailWires (n m k : Nat) : Fin (n+k) → Fin (n+(m+k)) :=
  fun i => if h : i.val < n then ⟨i.val,by omega⟩ else
    ⟨i.val+m,by have hi := i.isLt; omega⟩

def reassociatePrimaryWires (n k m : Nat) : Fin ((n+k)+m) → Fin (n+(k+m)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

def existentialPrimaryQubo (n k m : Nat) (q : Quadratic ((n+k)+m)) :
    Quadratic (n+(k+m)) :=
  termsCompile (reindexTerms (reassociatePrimaryWires n k m) (quadraticTermList q))

def xagDataFamily {n : Nat} (cs : List (CircuitConstraintData n)) :
    Σ a : Nat, List (QTerm (n+a)) :=
  cs.foldr (fun c tail =>
    ⟨c.auxiliaryCount + tail.1,
      reindexTerms (familyLeftWires n c.auxiliaryCount tail.1) (quadraticTermList c.qubo) ++
      reindexTerms (familyTailWires n c.auxiliaryCount tail.1) tail.2⟩) ⟨0, []⟩

def xagDataObserve (n internal observed primary : Nat)
    (reorder : Fin primary → Fin ((n+observed)+internal))
    (cs : List (CircuitConstraintData primary)) :
    Σ a : Nat, Quadratic ((n+observed)+a) :=
  let family := xagDataFamily cs
  ⟨internal + family.1, existentialPrimaryQubo (n+observed) internal family.1
    (pullbackPrimaryQubo ((n+observed)+internal) primary family.1 reorder (termsCompile family.2))⟩

def appendCircuitAssignment {n : Nat} (z : Assignment n) (b : Bool) : Assignment (n+1) :=
  fun i => if h : i.val<n then z ⟨i.val,h⟩ else b

def circuitPrefixAssignment {n : Nat} (z : Assignment (n+1)) : Assignment n :=
  fun i => z i.castSucc

structure XagSupportGate (n : Nat) where
  leftSupport : List (Fin n)
  rightSupport : List (Fin n)

def xagSupportGateValue {n : Nat} (g : XagSupportGate n) (z : Assignment n) : Bool :=
  xagSupportParity g.leftSupport z && xagSupportParity g.rightSupport z

inductive XagSupportCircuit (n : Nat) : Nat → Type where
  | empty : XagSupportCircuit n 0
  | append {k : Nat} (prior : XagSupportCircuit n k) (gate : XagSupportGate (n+k)) :
      XagSupportCircuit n (k+1)

def xagEvaluation {n : Nat} :
    {k : Nat} → XagSupportCircuit n k → Assignment n → Assignment (n+k)
  | _,.empty,x => x
  | _,.append prior g,x =>
    appendCircuitAssignment (xagEvaluation prior x)
      (xagSupportGateValue g (xagEvaluation prior x))

def tailCircuitReorderWires (n k m : Nat) :
    Fin (n+(k+m)) → Fin ((n+m)+k) :=
  fun i => if h1 : i.val<n then ⟨i.val,by omega⟩
    else if h2 : i.val<n+k then ⟨i.val+m,by omega⟩
    else ⟨i.val-k,by have hi := i.isLt; omega⟩

def reorderCircuitObservableWires (n k m : Nat) :
    Fin ((n+k)+m) → Fin ((n+m)+k) :=
  fun i => if h1 : i.val<n then ⟨i.val,by omega⟩
    else if h2 : i.val<n+k then ⟨i.val+m,by omega⟩
    else ⟨i.val-k,by have hi := i.isLt; omega⟩

def xagNodeRows {n : Nat} (g : XagSupportGate n) : List (CircuitConstraintData (n+(2+1))) :=
  [xagAndPort (Fin.last (n+2)) (Fin.last n).castSucc.castSucc (Fin.last (n+1)).castSucc,
   pullbackCircuitData Fin.castSucc (xagXorPort (Fin.last (n+1))
     (fun i => (g.rightSupport.get i).castSucc.castSucc)),
   pullbackCircuitData Fin.castSucc (pullbackCircuitData Fin.castSucc
     (xagXorPort (Fin.last n) (fun i => (g.leftSupport.get i).castSucc)))]

def xagLocalNodeData {n : Nat} (g : XagSupportGate n) : CircuitConstraintData (n+1) :=
  let packed := xagDataObserve n 2 1 (n+(2+1)) (tailCircuitReorderWires n 2 1) (xagNodeRows g)
  ⟨packed.1, packed.2, fun z => z (Fin.last n) = xagSupportGateValue g (circuitPrefixAssignment z)⟩

def xagLocalStateData {n : Nat} : {k : Nat} → XagSupportCircuit n k → List (CircuitConstraintData (n+k))
  | _, .empty => []
  | _, .append prior g => xagLocalNodeData g ::
      (xagLocalStateData prior).map (pullbackCircuitData Fin.castSucc)

def xagLocalObservableData (n k m : Nat) (i : Fin m) (support : List (Fin (n+k))) :
    CircuitConstraintData ((n+k)+m) :=
  xagXorPort (auxIndex (n+k) m i) (fun j => inputIndex (n+k) m (support.get j))

def xagLocalOutputDataConstraints {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) : List (CircuitConstraintData ((n+k)+m)) :=
  (xagLocalStateData c).map (pullbackCircuitData (inputIndex (n+k) m)) ++
    List.ofFn (fun i => xagLocalObservableData n k m i (outputs i))

def xagLocalOutputData {n k m : Nat} (c : XagSupportCircuit n k) (outputs : Fin m → List (Fin (n+k))) :
    Σ a : Nat, Quadratic ((n+m)+a) :=
  xagDataObserve n k m ((n+k)+m) (reorderCircuitObservableWires n k m) (xagLocalOutputDataConstraints c outputs)

inductive QWire (n : Nat) where
  | constant (value : Bool)
  | variable (index : Fin n)

def wireEval {n : Nat} (x : Assignment n) : QWire n → Bool
  | .constant b => b
  | .variable i => x i

set_option linter.auxLemma false in
abbrev specializeTerm.match_3.{u_1} {n : Nat}
    (motive : QTerm n → Sort u_1) (term : QTerm n)
    (constant : (v : Int) → motive (.constant v))
    (linear : (v : Int) → (i : Fin n) → motive (.linear v i))
    (product : (v : Int) → (i j : Fin n) → motive (.product v i j)) : motive term :=
  QTerm.casesOn term (fun v => constant v) (fun v i => linear v i) (fun v i j => product v i j)
set_option linter.auxLemma false in
def specializeTerm {n m : Nat} (wire : Fin n → QWire m) (term : QTerm n) : QTerm m :=
  specializeTerm.match_3 (fun _ => QTerm m) term
    (fun v => .constant v)
    (fun v i =>
      match wire i with
      | .constant b => .constant (v * bit b)
      | .variable j => .linear v j)
    (fun v i j =>
      match wire i, wire j with
      | .constant a,.constant b => .constant (v * bit a * bit b)
      | .constant a,.variable k => .linear (v * bit a) k
      | .variable k,.constant b => .linear (v * bit b) k
      | .variable k,.variable l => .product v k l)

def specializeTerms {n m : Nat} (wire : Fin n → QWire m)
    (ts : List (QTerm n)) : List (QTerm m) := ts.map (specializeTerm wire)

set_option linter.auxLemma false in
theorem specialize_term_eval {n m : Nat} (wire : Fin n → QWire m)
    (t : QTerm n) (x : Assignment m) :
    termEval x (specializeTerm wire t) = termEval (fun i => wireEval x (wire i)) t := by
  cases t with
  | constant v => rfl
  | linear v i => cases hi : wire i <;> simp [specializeTerm,specializeTerm.match_3,termEval,wireEval,hi]
  | product v i j =>
    cases hi : wire i <;> cases hj : wire j <;>
      simp [specializeTerm,specializeTerm.match_3,termEval,wireEval,hi,hj,Int.mul_comm,Int.mul_left_comm]

theorem specialize_terms_eval {n m : Nat} (wire : Fin n → QWire m)
    (ts : List (QTerm n)) (x : Assignment m) :
    termsEval (specializeTerms wire ts) x = termsEval ts (fun i => wireEval x (wire i)) := by
  unfold termsEval specializeTerms
  rw [List.map_map]
  congr 1
  apply List.map_congr_left
  intro t _
  exact specialize_term_eval wire t x

set_option linter.auxLemma false in
theorem restrictPrimaryWires._proof_2 (r k m : Nat) (i : Fin ((r+k)+m))
    (h : i.val < r) : i.val < r+m := by omega
set_option linter.auxLemma false in
theorem restrictPrimaryWires._proof_4 (r k m : Nat) (i : Fin ((r+k)+m))
    (h1 : ¬ i.val < r) (h2 : i.val < r+k) : i.val-r < k := by omega
set_option linter.auxLemma false in
theorem restrictPrimaryWires._proof_6 (r k m : Nat) (i : Fin ((r+k)+m))
    (h2 : ¬ i.val < r+k) : i.val-k < r+m := by have hi := i.isLt; omega
set_option linter.auxLemma false in
def restrictPrimaryWires (r k m : Nat) (fixed : Assignment k) :
    Fin ((r+k)+m) → QWire (r+m) :=
  fun i => if h1 : i.val < r then .variable ⟨i.val,restrictPrimaryWires._proof_2 r k m i h1⟩
    else if h2 : i.val < r+k then .constant (fixed ⟨i.val-r,restrictPrimaryWires._proof_4 r k m i h1 h2⟩)
    else .variable ⟨i.val-k,restrictPrimaryWires._proof_6 r k m i h2⟩

theorem restrict_primary_wires_eval (r k m : Nat) (fixed : Assignment k)
    (x : Assignment r) (s : Assignment m) :
    (fun i => wireEval (joinAssignment x s) (restrictPrimaryWires r k m fixed i)) =
      joinAssignment (joinAssignment x fixed) s := by
  funext i
  by_cases h1 : i.val < r
  · have h2 : i.val < r+k := by omega
    simp [restrictPrimaryWires,wireEval,joinAssignment,h1,h2]
  · by_cases h2 : i.val < r+k
    · simp [restrictPrimaryWires,wireEval,joinAssignment,h1,h2]
    · have h3 : ¬ i.val-k < r := by omega
      simp [restrictPrimaryWires,wireEval,joinAssignment,h1,h2,h3]
      congr 1
      apply Fin.ext
      change i.val-k-r = i.val-(r+k)
      omega

def restrictPrimaryQubo (r k m : Nat) (fixed : Assignment k)
    (q : Quadratic ((r+k)+m)) : Quadratic (r+m) :=
  termsCompile (specializeTerms (restrictPrimaryWires r k m fixed) (quadraticTermList q))

theorem restrict_primary_qubo_eval (r k m : Nat) (fixed : Assignment k)
    (q : Quadratic ((r+k)+m)) (x : Assignment r) (s : Assignment m) :
    (restrictPrimaryQubo r k m fixed q).eval (joinAssignment x s) =
      q.eval (joinAssignment (joinAssignment x fixed) s) := by
  rw [restrictPrimaryQubo,termsCompile_correct,specialize_terms_eval,
    restrict_primary_wires_eval,quadratic_term_list_eval]

def fixedLocalXagOutputData {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    Σ a : Nat, Quadratic (n+a) :=
  let q := xagLocalOutputData c outputs
  ⟨q.1, restrictPrimaryQubo n m q.1 target q.2⟩

/-- The complete fixed-output claim for the restricted compiler polynomial. -/
def xagFixedOutputClaim {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) : Prop :=
  let fixed := fixedLocalXagOutputData c outputs target
  Encodes (fun (x : Assignment n) (s : Assignment fixed.1) =>
    fixed.2.eval (joinAssignment x s))
    (fun x => ∀ i, target i = xagSupportParity (outputs i) (xagEvaluation c x))

/-- Correctness of the fixed-output compiler for every represented circuit and target. -/
theorem xag_fixed_output_principal_verified {n k m : Nat} (c : XagSupportCircuit n k)
    (outputs : Fin m → List (Fin (n+k))) (target : Assignment m) :
    xagFixedOutputClaim c outputs target := by
  sorry

end
end CryptoQUBO

namespace CryptoQUBO

open scoped BigOperators
open Finset

/-! ## Separate-clause auxiliary optimality for weighted MaxSAT -/

structure IndexedClauseLiteral (n : Nat) where
  input : Fin n
  negated : Bool

def disjunction : (arity : Nat) → Assignment arity → Bool | 0, _ => false | arity + 1, x => x 0 || disjunction arity (fun i => x i.succ)

def indexedClauseInput {n : Nat} (cs : List (IndexedClauseLiteral n)) (x : Assignment n) : Assignment cs.length := fun i => x (cs.get i).input

def indexedClauseFlags {n : Nat} (cs : List (IndexedClauseLiteral n)) : Assignment cs.length := fun i => (cs.get i).negated

def indexedClauseHolds {n : Nat} (cs : List (IndexedClauseLiteral n)) (x : Assignment n) : Bool := disjunction cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))

structure WeightedIndexedClause (n : Nat) where
  literals : List (IndexedClauseLiteral n)
  weight : Int

def indexedFamilyCost {n : Nat} (cs : List (WeightedIndexedClause n)) (x : Assignment n) : Int := (cs.map (fun c => c.weight*(if indexedClauseHolds c.literals x then 0 else 1))).sum

def realBit (b : Bool) : ℝ := if b then 1 else 0

def realBoolVector {n : Nat} (x : Fin n → Bool) : Fin n → ℝ := fun i => realBit (x i)

noncomputable def realQuadraticMatrix {n : Nat} (Q : Fin n → Fin n → ℝ) (x : Fin n → ℝ) : ℝ := ∑ i, ∑ j, x i * Q i j * x j

noncomputable def realBoolMatrixEnergy {n : Nat} (Q : Fin n → Fin n → ℝ) (x : Fin n → Bool) : ℝ := realQuadraticMatrix Q (realBoolVector x)

abbrev RealBooleanDegreeAssignment (n : Nat) := Fin n → Bool

def realBooleanDegreeJoin {n m : Nat} (x : RealBooleanDegreeAssignment n) (a : RealBooleanDegreeAssignment m) (i : Fin (n+m)) : Bool := if h : i.val<n then x ⟨i.val,h⟩ else a ⟨i.val-n,by omega⟩

structure RealRealizesCost {X A : Type} (energy : X → A → ℝ) (cost : X → ℝ) : Prop where
  lower_bound : ∀ x a, cost x≤energy x a
  attained : ∀ x, ∃ a, energy x a=cost x

def RealNonnegative {X A : Type} (energy : X → A → ℝ) : Prop := ∀ x a, 0≤energy x a

structure RealEncodes {X A : Type} (energy : X → A → ℝ) (relation : X → Prop) : Prop where
  nonnegative : RealNonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a=0) ↔ relation x

/-- An attaining real QUBO and the lower bound on the total separate-clause auxiliary width. -/
theorem older_k_sat_manuscript_separate_clause_optimum {n : Nat}
    (cs : List (WeightedIndexedClause n)) (k : Nat)
    (hk : ∀ c∈cs,c.literals.length=k) (hw : ∀ c∈cs,0≤c.weight) :
    (∃ (c : ℝ) (Q : Fin (n+cs.length*(k-1).log2) → Fin (n+cs.length*(k-1).log2) → ℝ),
      RealRealizesCost
        (fun (x : Assignment n) (s : Assignment (cs.length*(k-1).log2)) =>
          c+realBoolMatrixEnergy Q (realBooleanDegreeJoin x s))
        (fun x => (indexedFamilyCost cs x : ℝ))) ∧
    ∀ (widths : Fin cs.length → Nat) (flags : Fin cs.length → Assignment k)
      (offsets : Fin cs.length → ℝ)
      (matrices : (i : Fin cs.length) → Fin (k+widths i) → Fin (k+widths i) → ℝ),
      (∀ i,RealEncodes
        (fun (x : Assignment k) (s : Assignment (widths i)) =>
          offsets i+realBoolMatrixEnergy (matrices i) (realBooleanDegreeJoin x s))
        (fun x => disjunction k (clauseLiteralAssignment (flags i) x)=true)) →
      cs.length*(k-1).log2≤(List.ofFn widths).sum := by
  sorry

end CryptoQUBO
