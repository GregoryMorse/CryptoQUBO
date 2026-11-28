module
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.List.FinRange
public import Mathlib.Data.List.OfFn
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
/-! Trace reconstruction and projected encoding using the exact AND/OR assertion compiler. -/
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
def sumFn (n : Nat) (f : Fin n → Int) : Int := coreIntSum (List.ofFn f)
def termCompile {n : Nat} : QTerm n → Quadratic n
  | .constant value => quadConstant n value
  | .linear value i => quadLinear value i
  | .product value i j =>
    if i = j then quadLinear value i
    else if i.val < j.val then quadPair value i j else quadPair value j i
def termsCompile {n : Nat} : List (QTerm n) → Quadratic n
  | [] => quadZero n
  | t :: ts => quadAdd (termCompile t) (termsCompile ts)
def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
  ⟨i.val, by omega⟩
def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
  ⟨arity + i.val, by omega⟩
def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) : Assignment (arity + aux) := fun i =>
  if h : i.val < arity then x ⟨i.val, h⟩ else
    s ⟨i.val - arity, by have hi := i.isLt; omega⟩
theorem joinAssignment_input {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) (i : Fin arity) : joinAssignment x s (inputIndex arity aux i) = x i := by
  simp [joinAssignment, inputIndex, i.isLt]
theorem joinAssignment_aux {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin aux) : joinAssignment x s (auxIndex arity aux i) = s i := by
  have h : ¬ arity + i.val < arity := by omega
  simp [joinAssignment, auxIndex, h]
set_option bootstrap.genMatcherCode false in
def reindexTerm {n m : Nat} (index : Fin n → Fin m) : QTerm n → QTerm m
  | .constant v => .constant v
  | .linear v i => .linear v (index i)
  | .product v i j => .product v (index i) (index j)
def reindexTerms {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) : List (QTerm m) :=
  ts.map (reindexTerm index)
def natBit (b : Bool) : Nat := if b then 1 else 0
inductive LTerm (n : Nat) where
  | constant (value : Int)
  | linear (value : Int) (i : Fin n)
deriving Repr
abbrev Affine (n : Nat) := List (LTerm n)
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
def disjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => false
  | arity + 1, x => x 0 || disjunction arity (fun i => x i.succ)
def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)
set_option bootstrap.genMatcherCode false in
def populationPairTerms {total : Nat} :
    (n : Nat) → (Fin n → Fin total) → List (QTerm total)
  | 0,_ => []
  | n+1,embed =>
    affineProduct [.linear 1 (embed 0)]
      (populationAffine n (fun i => embed i.succ)) ++
        populationPairTerms n (fun i => embed i.succ)
set_option bootstrap.genMatcherCode false in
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
def Nonnegative {X A : Type} (energy : X → A → Int) : Prop := ∀ x a, 0 ≤ energy x a

structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x


-- Keep the matcher name from the separate complement module.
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

set_option linter.auxLemma false in
def quadraticTermList {n : Nat} (q : Quadratic n) : List (QTerm n) :=
  [.constant q.constant] ++
    (List.ofFn (fun i : Fin n => QTerm.linear (q.linear i) i)) ++
    (List.ofFn (fun i : Fin n => i)).flatMap
      (fun i => List.ofFn (fun j : Fin n =>
        QTerm.product (if i.val < j.val then q.pair i j else 0) i j))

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

inductive BooleanGateKind where
  | orGate | andGate | xorGate
  deriving DecidableEq

def booleanGateValue (g : BooleanGateKind) (k : Nat) (x : Assignment k) : Bool :=
  match g with
  | .orGate => disjunction k x
  | .andGate => conjunction k x
  | .xorGate => parity k x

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

-- Preserve the proof name used by the canonical wire pullback.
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

def weightedPairTerms {total : Nat} :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → List (QTerm total)
  | 0,_,_ => []
  | m+1,w,embed =>
    affineProduct [.linear (w 0) (embed 0)]
      (weightedAffine m (fun i => w i.succ) (fun i => embed i.succ)) ++
    weightedPairTerms m (fun i => w i.succ) (fun i => embed i.succ)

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
  | m+1 => Fin.cases ((span+1-powTwo (m+1) : Nat) : Int)
      (fun i => 2*binaryWeights m i)

def olderGeneralClauseQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  olderKSatQubo n (n-1).log2 (olderRangeWeights (n-1) (n-1).log2)
    (olderAuxiliaryTerms n (n-1).log2 (olderRangeWeights (n-1) (n-1).log2))
    ((n : Int)*((n : Int)-1)/2)

def smallDisjunctionQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  { constant := 1, linear := fun _ => -1, pair := fun _ _ => 1 }

def optimalDisjunctionQubo (n : Nat) : Quadratic (n+(n-1).log2) :=
  if 3 ≤ n then olderGeneralClauseQubo n else smallDisjunctionQubo n

def optimalSignedClauseQubo (n : Nat) (flags : Assignment n) : Quadratic (n+(n-1).log2) :=
  flipInputQubo n (n-1).log2 flags (optimalDisjunctionQubo n)

abbrev orOutputAuxiliaryCount (k : Nat) := (k+1-1).log2

def orOutputFlags (k : Nat) : Assignment (k+1) := Fin.cases true (fun _ => false)

set_option linter.auxLemma false in
theorem orOutputQubo._proof_1 {k : Nat} :
    @NeZero Nat (@Zero.ofOfNat0 Nat (@instOfNatNat (nat_lit 0))) (k+1) := instNeZeroNatHAdd_1
set_option linter.auxLemma false in
def orOutputQubo (k : Nat) : Quadratic ((k+1)+(orOutputAuxiliaryCount k)) :=
  termsCompile
    (quadraticTermList (optimalSignedClauseQubo (k+1) (orOutputFlags k)) ++
     affineProduct [.constant 1,.linear (-1) (inputIndex (k+1) (orOutputAuxiliaryCount k) (@OfNat.ofNat (Fin (k+1)) (nat_lit 0) (@Fin.instOfNat (k+1) (@orOutputQubo._proof_1 k) (nat_lit 0))))]
       (populationAffine k (fun i => inputIndex (k+1) (orOutputAuxiliaryCount k) i.succ)))

set_option linter.auxLemma false in
theorem booleanGateConstraint._proof_1 {k : Nat} :
    @NeZero Nat (@Zero.ofOfNat0 Nat (@instOfNatNat (nat_lit 0))) (k+1) := instNeZeroNatHAdd_1
set_option linter.auxLemma false in
theorem conjunction_true_iff_all (n : Nat) (x : Assignment n) :
    conjunction n x = true ↔ ∀ i, x i = true := by
  induction n with
  | zero =>
    constructor
    · intro _ i; exact Fin.elim0 i
    · intro _; rfl
  | succ n ih =>
    rw [conjunction,Bool.and_eq_true,ih]
    constructor
    · rintro ⟨h0,ht⟩ i
      exact Fin.cases h0 ht i
    · intro h
      exact ⟨h 0,fun i => h i.succ⟩

def conjunctionPairEven (p : Nat) (i : Fin p) : Fin (2*p) :=
  ⟨2*i.val,by have hi := i.isLt; omega⟩

def conjunctionPairOdd (p : Nat) (i : Fin p) : Fin (2*p) :=
  ⟨2*i.val+1,by have hi := i.isLt; omega⟩

def pairedConjunctionTerms (p : Nat) : List (QTerm (2*p)) :=
  (List.ofFn (fun i : Fin p => i)).flatMap (fun i =>
    [.constant 1,.product (-1) (conjunctionPairEven p i) (conjunctionPairOdd p i)])

def pairedConjunctionQubo (p : Nat) : Quadratic (2*p+0) :=
  termsCompile (pairedConjunctionTerms p)

def oddPairedConjunctionTerms (p : Nat) : List (QTerm (2*p+1)) :=
  reindexTerms (inputIndex (2*p) 1) (pairedConjunctionTerms p) ++
    [.constant 1,.linear (-1) (auxIndex (2*p) 1 0)]

def oddPairedConjunctionQubo (p : Nat) : Quadratic ((2*p+1)+0) :=
  termsCompile (oddPairedConjunctionTerms p)

def allPairedConjunctionQubo (n : Nat) : Quadratic (n+0) :=
  if h : n%2 = 0 then
    cast (congrArg (fun k => Quadratic (k+0)) (by omega : 2*(n/2)=n))
      (pairedConjunctionQubo (n/2))
  else
    cast (congrArg (fun k => Quadratic (k+0)) (by omega : 2*(n/2)+1=n))
      (oddPairedConjunctionQubo (n/2))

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

structure CircuitGate (n : Nat) where
  kind : BooleanGateKind
  arity : Nat
  inputWires : Fin arity → Fin n
  negations : Assignment arity

def circuitGateValue {n : Nat} (g : CircuitGate n) (z : Assignment n) : Bool :=
  booleanGateValue g.kind g.arity
    (clauseLiteralAssignment g.negations (fun i => z (g.inputWires i)))

def appendCircuitAssignment {n : Nat} (z : Assignment n) (b : Bool) : Assignment (n+1) :=
  fun i => if h : i.val<n then z ⟨i.val,h⟩ else b

def circuitPrefixAssignment {n : Nat} (z : Assignment (n+1)) : Assignment n :=
  fun i => z i.castSucc

theorem circuit_prefix_append {n : Nat} (z : Assignment n) (b : Bool) :
    circuitPrefixAssignment (appendCircuitAssignment z b) = z := by
  funext i
  simp [circuitPrefixAssignment,appendCircuitAssignment]

theorem circuit_last_append {n : Nat} (z : Assignment n) (b : Bool) :
    appendCircuitAssignment z b (Fin.last n) = b := by
  simp [appendCircuitAssignment]

theorem circuit_append_prefix_last {n : Nat} (z : Assignment (n+1)) :
    appendCircuitAssignment (circuitPrefixAssignment z) (z (Fin.last n)) = z := by
  funext i
  by_cases hi : i.val<n
  · simp [appendCircuitAssignment,circuitPrefixAssignment,hi]
  · have he : Fin.last n = i := by
      apply Fin.ext
      have h := i.isLt
      simp only [Fin.val_last]
      omega
    simp [appendCircuitAssignment,hi,he]

theorem circuit_append_prior {n : Nat} (z : Assignment n) (b : Bool) (i : Fin n) :
    appendCircuitAssignment z b i.castSucc = z i := by
  simp [appendCircuitAssignment]

def circuitInitialAssignment (n k : Nat) (z : Assignment (n+k)) : Assignment n :=
  fun i => z (inputIndex n k i)

theorem circuit_initial_zero (n : Nat) (z : Assignment (n+0)) :
    circuitInitialAssignment n 0 z = z := by
  funext i
  rfl

theorem circuit_initial_prefix (n k : Nat) (z : Assignment (n+(k+1))) :
    circuitInitialAssignment n k (circuitPrefixAssignment z) =
      circuitInitialAssignment n (k+1) z := by
  funext i
  rfl

inductive BooleanCircuit (n : Nat) : Nat → Type where
  | empty : BooleanCircuit n 0
  | append {k : Nat} (prior : BooleanCircuit n k) (gate : CircuitGate (n+k)) :
      BooleanCircuit n (k+1)

def circuitEvaluation {n : Nat} :
    {k : Nat} → BooleanCircuit n k → Assignment n → Assignment (n+k)
  | _,.empty,x => x
  | _,.append prior g,x =>
    appendCircuitAssignment (circuitEvaluation prior x)
      (circuitGateValue g (circuitEvaluation prior x))

def CircuitRelation {n : Nat} :
    {k : Nat} → BooleanCircuit n k → Assignment (n+k) → Prop
  | _,.empty,_ => True
  | _,.append prior g,z =>
    CircuitRelation prior (circuitPrefixAssignment z) ∧
      z (Fin.last _) = circuitGateValue g (circuitPrefixAssignment z)

theorem circuit_evaluation_initial {n k : Nat} (c : BooleanCircuit n k) (x : Assignment n) :
    circuitInitialAssignment n k (circuitEvaluation c x) = x := by
  induction c with
  | empty => exact circuit_initial_zero n x
  | @append k prior g ih =>
    rw [← circuit_initial_prefix,circuitEvaluation,circuit_prefix_append]
    exact ih

theorem circuit_evaluation_relation {n k : Nat} (c : BooleanCircuit n k) (x : Assignment n) :
    CircuitRelation c (circuitEvaluation c x) := by
  induction c with
  | empty => trivial
  | @append k prior g ih =>
    simp only [CircuitRelation,circuitEvaluation,circuit_prefix_append,circuit_last_append]
    exact ⟨ih,True.intro⟩

theorem circuit_relation_iff_evaluation {n k : Nat} (c : BooleanCircuit n k)
    (z : Assignment (n+k)) :
    CircuitRelation c z ↔ z = circuitEvaluation c (circuitInitialAssignment n k z) := by
  induction c with
  | empty => simp [CircuitRelation,circuitEvaluation,circuit_initial_zero]
  | @append k prior g ih =>
    constructor
    · rintro ⟨hp,hl⟩
      have he := (ih (circuitPrefixAssignment z)).mp hp
      rw [circuit_initial_prefix] at he
      rw [circuitEvaluation,← he,← hl]
      exact (circuit_append_prefix_last z).symm
    · intro hz
      rw [hz]
      exact circuit_evaluation_relation (.append prior g) _

def liftCircuitGate {n : Nat} (g : CircuitGate n) : CircuitGate (n+1) where
  kind := g.kind
  arity := g.arity
  inputWires := fun i => (g.inputWires i).castSucc
  negations := g.negations

theorem lifted_circuit_gate_value {n : Nat} (g : CircuitGate n) (z : Assignment (n+1)) :
    circuitGateValue (liftCircuitGate g) z =
      circuitGateValue g (circuitPrefixAssignment z) := by
  rfl

theorem boolean_basis_head_tail (n : Nat) (x : Assignment (n+1)) :
    Fin.cases (x 0) (fun i=>x i.succ)=x := by
  funext i
  refine Fin.cases ?_ (fun j=>?_) i <;> rfl

set_option bootstrap.genMatcherCode false in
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

def reassociatePrimaryWires (n k m : Nat) : Fin ((n+k)+m) → Fin (n+(k+m)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

def existentialPrimaryQubo (n k m : Nat) (q : Quadratic ((n+k)+m)) :
    Quadratic (n+(k+m)) :=
  termsCompile (reindexTerms (reassociatePrimaryWires n k m) (quadraticTermList q))

theorem constraint_family_of_fn_relation {n k : Nat}
    (cs : Fin k → CompiledConstraint n) (x : Assignment n) :
    (∀ c ∈ List.ofFn cs, c.relation x) ↔ ∀ i, (cs i).relation x := by
  constructor
  · intro h i
    exact h (cs i) (List.mem_ofFn.mpr ⟨i,rfl⟩)
  · intro h c hc
    obtain ⟨i,hi⟩ := List.mem_ofFn.mp hc
    subst c
    exact h i

def normalFormRowMap {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n))
    (i : Fin k) : Fin ((rows i).length+1) → Fin (n+k) :=
  Fin.cases (auxIndex n k i) (fun j => inputIndex n k ((rows i).get j).input)

def normalFormRowFlags {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n))
    (i : Fin k) : Assignment ((rows i).length+1) :=
  Fin.cases false (indexedClauseFlags (rows i))

def AssertionFlipCertificate : Prop :=
  ∀ (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) (relation : Assignment n → Prop)
    (_he : Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
      relation),
    Encodes
      (fun (x : Assignment n) (s : Assignment m) => (flipInputQubo n m flags q).eval (joinAssignment x s))
      (fun x => relation (clauseLiteralAssignment flags x))

def AssertionPullbackCertificate : Prop :=
  ∀ (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (relation : Assignment k → Prop)
    (_he : Encodes (fun (z : Assignment k) (s : Assignment m) =>
      q.eval (joinAssignment z s)) relation),
    Encodes (fun (x : Assignment n) (s : Assignment m) =>
      (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s))
      (fun x => relation (fun i => x (w i)))

def AssertionFamilyCertificate : Prop :=
  ∀ {n : Nat} (cs : List (CompiledConstraint n)),
    Encodes
      (fun (x : Assignment n) (s : Assignment (constraintFamilyAuxiliaryCount cs)) =>
        (constraintFamilyQubo cs).eval (joinAssignment x s))
      (fun x => ∀ c ∈ cs, c.relation x)

def AssertionProjectionCertificate : Prop :=
  ∀ (n k m : Nat)
    (q : Quadratic ((n+k)+m)) (relation : Assignment (n+k) → Prop)
    (_he : Encodes
      (fun (z : Assignment (n+k)) (s : Assignment m) =>
        q.eval (joinAssignment z s)) relation),
    Encodes
      (fun (x : Assignment n) (a : Assignment (k+m)) =>
        (existentialPrimaryQubo n k m q).eval (joinAssignment x a))
      (fun x => ∃ r : Assignment k, relation (joinAssignment x r))

def AssertionOuterCertificate : Prop :=
  ∀ (n : Nat),
    Encodes
      (fun (x : Assignment n) (s : Assignment 0) =>
        (allPairedConjunctionQubo n).eval (joinAssignment x s))
      (fun x => conjunction n x = true)

set_option linter.auxLemma false in
def AssertionRowCertificate : Prop :=
  ∀ k : Nat,
    Encodes
      (fun (z : Assignment (k+1)) (s : Assignment (orOutputAuxiliaryCount k)) =>
        (orOutputQubo k).eval (joinAssignment z s))
      (fun z => z (@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
        (@Fin.instOfNat (k+1) (@booleanGateConstraint._proof_1 k) (nat_lit 0))) =
        disjunction k (fun i => z i.succ))

def assertionPullbackWith (pullback : AssertionPullbackCertificate) {n k : Nat} (w : Fin k → Fin n)
    (c : CompiledConstraint k) : CompiledConstraint n where
  auxiliaryCount := c.auxiliaryCount
  qubo := pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo
  relation := fun x => c.relation (fun i => x (w i))
  certificate := pullback n k c.auxiliaryCount w c.qubo
    c.relation c.certificate

def assertionFlipWith (flip : AssertionFlipCertificate) {n : Nat} (flags : Assignment n)
    (c : CompiledConstraint n) : CompiledConstraint n where
  auxiliaryCount := c.auxiliaryCount
  qubo := flipInputQubo n c.auxiliaryCount flags c.qubo
  relation := fun x => c.relation (clauseLiteralAssignment flags x)
  certificate := flip n c.auxiliaryCount flags c.qubo
    c.relation c.certificate

set_option linter.auxLemma false in
def assertionOrGateWith (row : AssertionRowCertificate) (k : Nat) : CompiledConstraint (k+1) where
  auxiliaryCount := orOutputAuxiliaryCount k
  qubo := orOutputQubo k
  relation := fun z => z (@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
    (@Fin.instOfNat (k+1) (@booleanGateConstraint._proof_1 k) (nat_lit 0))) =
    disjunction k (fun i => z i.succ)
  certificate := row k

def assertionAndWith (outer : AssertionOuterCertificate) (k : Nat) : CompiledConstraint k where
  auxiliaryCount := 0
  qubo := allPairedConjunctionQubo k
  relation := fun z => conjunction k z = true
  certificate := outer k

section
variable (flip : AssertionFlipCertificate) (pullback : AssertionPullbackCertificate)
variable (outer : AssertionOuterCertificate) (row : AssertionRowCertificate)

def assertionRowWith {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n))
    (i : Fin k) : CompiledConstraint (n+k) :=
  assertionPullbackWith pullback (normalFormRowMap rows i)
    (assertionFlipWith flip (normalFormRowFlags rows i)
      (assertionOrGateWith row (rows i).length))

def assertionOuterWith (n k : Nat) : CompiledConstraint (n+k) :=
  assertionPullbackWith pullback (auxIndex n k) (assertionAndWith outer k)

def assertionConstraintsWith {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n)) :
    List (CompiledConstraint (n+k)) :=
  assertionOuterWith pullback outer n k :: List.ofFn (assertionRowWith flip pullback row rows)

abbrev assertionTraceAuxiliaryCountWith {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n)) :=
  k + constraintFamilyAuxiliaryCount (assertionConstraintsWith flip pullback outer row rows)

def assertionTraceQuboWith {n k : Nat} (rows : Fin k → List (IndexedClauseLiteral n)) :
    Quadratic (n+assertionTraceAuxiliaryCountWith flip pullback outer row rows) :=
  existentialPrimaryQubo n k
    (constraintFamilyAuxiliaryCount (assertionConstraintsWith flip pullback outer row rows))
    (constraintFamilyQubo (assertionConstraintsWith flip pullback outer row rows))
end

theorem normal_form_row_signed_assignment {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) (i : Fin k)
    (x : Assignment n) (r : Assignment k) :
    clauseLiteralAssignment (normalFormRowFlags rows i)
        (fun j => joinAssignment x r (normalFormRowMap rows i j)) =
      Fin.cases (r i)
        (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x)) := by
  funext j
  refine Fin.cases ?_ (fun t => ?_) j
  · simp [normalFormRowFlags,normalFormRowMap,clauseLiteralAssignment,joinAssignment_aux]
  · simp [normalFormRowFlags,normalFormRowMap,clauseLiteralAssignment,
      indexedClauseInput,joinAssignment_input]

section
variable (flip : AssertionFlipCertificate) (pullback : AssertionPullbackCertificate)
variable (outer : AssertionOuterCertificate) (row : AssertionRowCertificate)

private theorem assertion_constraints_with_relation {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) (r : Assignment k) :
    (∀ c ∈ assertionConstraintsWith flip pullback outer row rows, c.relation (joinAssignment x r)) ↔
      conjunction k r = true ∧ ∀ i, r i = indexedClauseHolds (rows i) x := by
  change (∀ c ∈ assertionOuterWith pullback outer n k ::
    List.ofFn (assertionRowWith flip pullback row rows), c.relation (joinAssignment x r)) ↔ _
  rw [List.forall_mem_cons, constraint_family_of_fn_relation]
  have hout : (assertionOuterWith pullback outer n k).relation (joinAssignment x r) ↔
      conjunction k r = true := by
    change conjunction k (fun i => joinAssignment x r (auxIndex n k i)) = true ↔ _
    simp only [joinAssignment_aux]
  have hrow (i : Fin k) :
      (assertionRowWith flip pullback row rows i).relation (joinAssignment x r) ↔
      r i = indexedClauseHolds (rows i) x := by
    change
      (clauseLiteralAssignment (normalFormRowFlags rows i)
        (fun j => joinAssignment x r (normalFormRowMap rows i j))) 0 =
        disjunction (rows i).length
          (fun j => (clauseLiteralAssignment (normalFormRowFlags rows i)
            (fun t => joinAssignment x r (normalFormRowMap rows i t))) j.succ) ↔ _
    rw [normal_form_row_signed_assignment]
    rfl
  simp only [hout, hrow]

private theorem assertion_constraints_with_existence {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) :
    (∃ r : Assignment k, ∀ c ∈ assertionConstraintsWith flip pullback outer row rows,
      c.relation (joinAssignment x r)) ↔
      conjunction k (fun i => indexedClauseHolds (rows i) x) = true := by
  constructor
  · rintro ⟨r, hr⟩
    obtain ⟨h, eq⟩ := (assertion_constraints_with_relation flip pullback outer row rows x r).mp hr
    rwa [funext eq] at h
  · intro h
    exact ⟨_, (assertion_constraints_with_relation flip pullback outer row rows x _).mpr
      ⟨h, fun _ => rfl⟩⟩

theorem assertion_trace_with_encodes (family : AssertionFamilyCertificate)
    (projection : AssertionProjectionCertificate) {n k : Nat}
    (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (assertionTraceAuxiliaryCountWith flip pullback outer row rows)) =>
        (assertionTraceQuboWith flip pullback outer row rows).eval (joinAssignment x a))
      (fun x => conjunction k (fun i => indexedClauseHolds (rows i) x) = true) := by
  let cs := assertionConstraintsWith flip pullback outer row rows
  have h := projection n k (constraintFamilyAuxiliaryCount cs) (constraintFamilyQubo cs)
    (fun z => ∀ c ∈ cs, c.relation z) (family cs)
  exact ⟨h.nonnegative, fun x =>
    (h.zero_iff x).trans (assertion_constraints_with_existence flip pullback outer row rows x)⟩
end

def currentMethodCircuitAssertionClauses {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    List (List (IndexedClauseLiteral (n+k))) :=
  currentMethodCircuitClauses c ++ List.ofFn (fun i => [⟨outputs i, !(target i)⟩])

def currentMethodCircuitAssertionRows {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Fin (currentMethodCircuitAssertionClauses c outputs target).length →
      List (IndexedClauseLiteral (n+k)) :=
  (currentMethodCircuitAssertionClauses c outputs target).get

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

theorem current_method_circuit_assertion_rows_relation {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
    (target : Assignment m) (z : Assignment (n+k)) :
    conjunction (currentMethodCircuitAssertionClauses c outputs target).length
      (fun i => indexedClauseHolds (currentMethodCircuitAssertionRows c outputs target i) z) = true ↔
      CircuitRelation c z ∧ ∀ i, z (outputs i) = target i := by
  rw [conjunction_true_iff_all]
  constructor
  · intro h
    apply (current_method_circuit_assertion_clauses_relation c outputs target z).mp
    intro row member
    obtain ⟨i,rfl⟩ := List.mem_iff_get.mp member
    exact h i
  · intro h i
    exact (current_method_circuit_assertion_clauses_relation c outputs target z).mpr h _
      (List.get_mem _ i)

section
variable (flip : AssertionFlipCertificate) (pullback : AssertionPullbackCertificate)
variable (outer : AssertionOuterCertificate) (row : AssertionRowCertificate)
variable (family : AssertionFamilyCertificate) (projection : AssertionProjectionCertificate)

include family projection in
theorem current_method_circuit_assertion_trace_encodes_with {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Encodes
      (fun (z : Assignment (n+k))
        (s : Assignment (assertionTraceAuxiliaryCountWith flip pullback outer row
          (currentMethodCircuitAssertionRows c outputs target))) =>
        (assertionTraceQuboWith flip pullback outer row (currentMethodCircuitAssertionRows c outputs target)).eval
          (joinAssignment z s))
      (fun z => CircuitRelation c z ∧ ∀ i, z (outputs i) = target i) := by
  have he := assertion_trace_with_encodes flip pullback outer row family projection
    (currentMethodCircuitAssertionRows c outputs target)
  refine ⟨he.nonnegative,?_⟩
  intro z
  exact (he.zero_iff z).trans
    (current_method_circuit_assertion_rows_relation c outputs target z)

include family projection in
theorem current_method_circuit_assertion_reconstruction_with {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
    (target : Assignment m) (z : Assignment (n+k))
    (s : Assignment (assertionTraceAuxiliaryCountWith flip pullback outer row
      (currentMethodCircuitAssertionRows c outputs target)))
    (zero : (assertionTraceQuboWith flip pullback outer row
      (currentMethodCircuitAssertionRows c outputs target)).eval (joinAssignment z s) = 0) :
    z = circuitEvaluation c (circuitInitialAssignment n k z) ∧
      ∀ i, circuitEvaluation c (circuitInitialAssignment n k z) (outputs i) = target i := by
  obtain ⟨relation,values⟩ :=
    (current_method_circuit_assertion_trace_encodes_with flip pullback outer row family projection c outputs target).zero_iff z |>.mp ⟨s,zero⟩
  have reconstructed := (circuit_relation_iff_evaluation c z).mp relation
  exact ⟨reconstructed,fun i => reconstructed ▸ values i⟩

def currentMethodCircuitAssertionAuxiliaryCountWith {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) : Nat :=
  k + assertionTraceAuxiliaryCountWith flip pullback outer row
    (currentMethodCircuitAssertionRows c outputs target)

def currentMethodCircuitAssertionQuboWith {n k m : Nat} (c : BooleanCircuit n k)
    (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Quadratic (n+currentMethodCircuitAssertionAuxiliaryCountWith flip pullback outer row c outputs target) :=
  existentialPrimaryQubo n k
    (assertionTraceAuxiliaryCountWith flip pullback outer row (currentMethodCircuitAssertionRows c outputs target))
    (assertionTraceQuboWith flip pullback outer row (currentMethodCircuitAssertionRows c outputs target))

theorem current_method_circuit_assertion_projected_relation {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k))
    (target : Assignment m) (x : Assignment n) :
    (∃ r : Assignment k, CircuitRelation c (joinAssignment x r) ∧
      ∀ i, joinAssignment x r (outputs i) = target i) ↔
      ∀ i, circuitEvaluation c x (outputs i) = target i := by
  have initial (r : Assignment k) :
      circuitInitialAssignment n k (joinAssignment x r) = x := by
    funext i
    exact joinAssignment_input x r i
  constructor
  · rintro ⟨r,relation,values⟩
    have reconstructed := (circuit_relation_iff_evaluation c (joinAssignment x r)).mp relation
    rw [initial] at reconstructed
    intro i
    rw [←reconstructed]
    exact values i
  · intro values
    let r : Assignment k := fun i => circuitEvaluation c x (auxIndex n k i)
    have joined : joinAssignment x r = circuitEvaluation c x := by
      have split := join_assignment_split n k (circuitEvaluation c x)
      change joinAssignment (circuitInitialAssignment n k (circuitEvaluation c x)) r = _ at split
      rw [circuit_evaluation_initial] at split
      exact split
    exact ⟨r,joined ▸ circuit_evaluation_relation c x,fun i => joined ▸ values i⟩

include family projection in
theorem current_method_circuit_assertion_qubo_encodes_with {n k m : Nat}
    (c : BooleanCircuit n k) (outputs : Fin m → Fin (n+k)) (target : Assignment m) :
    Encodes
      (fun (x : Assignment n)
        (a : Assignment (currentMethodCircuitAssertionAuxiliaryCountWith flip pullback outer row c outputs target)) =>
        (currentMethodCircuitAssertionQuboWith flip pullback outer row c outputs target).eval (joinAssignment x a))
      (fun x => ∀ i, circuitEvaluation c x (outputs i) = target i) := by
  have he := projection n k
    (assertionTraceAuxiliaryCountWith flip pullback outer row (currentMethodCircuitAssertionRows c outputs target))
    (assertionTraceQuboWith flip pullback outer row (currentMethodCircuitAssertionRows c outputs target))
    (fun z => CircuitRelation c z ∧ ∀ i, z (outputs i) = target i)
    (current_method_circuit_assertion_trace_encodes_with flip pullback outer row family projection c outputs target)
  refine ⟨he.nonnegative,?_⟩
  intro x
  exact (he.zero_iff x).trans
    (current_method_circuit_assertion_projected_relation c outputs target x)
end

end
end CryptoQUBO
