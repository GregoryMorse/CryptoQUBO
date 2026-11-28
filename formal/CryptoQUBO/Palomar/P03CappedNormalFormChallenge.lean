module
public import Std

@[expose] public section
noncomputable section
set_option autoImplicit false
set_option maxRecDepth 4096
/-! Capped normal forms share one valuation for row outputs and paired split markers.
Each certificate concerns a fixed QUBO defined in this file. -/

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

def sumFn (n : Nat) (f : Fin n → Int) : Int := (List.ofFn f).sum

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

def termCompile {n : Nat} : QTerm n → Quadratic n
  | .constant value => quadConstant n value
  | .linear value i => quadLinear value i
  | .product value i j =>
    if i = j then quadLinear value i
    else if i.val < j.val then quadPair value i j else quadPair value j i

def termsEval {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : Int :=
  (ts.map (termEval x)).sum

def termsCompile {n : Nat} : List (QTerm n) → Quadratic n
  | [] => quadZero n
  | t :: ts => quadAdd (termCompile t) (termsCompile ts)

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

def flipInputQubo (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) : Quadratic (n+m) :=
  termsCompile (complementTerms (joinAssignment flags (fun _ => false : Assignment m))
    (quadraticTermList q))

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

def reassociatePrimaryWires (n k m : Nat) : Fin ((n+k)+m) → Fin (n+(k+m)) :=
  fun i => ⟨i.val,by have hi := i.isLt; omega⟩

def existentialPrimaryQubo (n k m : Nat) (q : Quadratic ((n+k)+m)) :
    Quadratic (n+(k+m)) :=
  termsCompile (reindexTerms (reassociatePrimaryWires n k m) (quadraticTermList q))

theorem pullbackPrimaryWires._proof_2 {arity aux : Nat} (i : Fin (arity + aux))
    (h : ¬ i.val < arity) : i.val - arity < aux := by
  have hi := i.isLt
  omega

def pullbackPrimaryWires (n k m : Nat) (w : Fin k → Fin n) :
    Fin (k+m) → Fin (n+m) :=
  fun i => if h : i.val < k then inputIndex n m (w ⟨i.val,h⟩)
    else auxIndex n m ⟨i.val-k,pullbackPrimaryWires._proof_2 i h⟩

def pullbackPrimaryQubo (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) : Quadratic (n+m) :=
  termsCompile (reindexTerms (pullbackPrimaryWires n k m w) (quadraticTermList q))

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

-- Use the separate matcher from the canonical assertion module.
set_option bootstrap.genMatcherCode false in
abbrev booleanAssertionAuxiliaryCount (g : BooleanGateKind) (k : Nat) : Nat :=
  match g with
  | .orGate => (k-1).log2
  | .andGate => 0
  | .xorGate => registerWidth ((k-1)/2)

set_option bootstrap.genMatcherCode false in
def booleanAssertionQubo (g : BooleanGateKind) (k : Nat) :
    Quadratic (k+booleanAssertionAuxiliaryCount g k) :=
  match g with
  | .orGate => optimalDisjunctionQubo k
  | .andGate => allPairedConjunctionQubo k
  | .xorGate => parityBitsQubo k ((k-1)/2) 1

def pesSplitPopulation (values : List Bool) : Nat := (values.map natBit).sum

def pesSplitFirstRow (front : List Bool) (eq : Bool) : List Bool := (!eq)::front

def pesSplitResidualRow (tail : List Bool) (eq : Bool) : List Bool := tail++[eq]

theorem current_pes_split_population_append (front tail : List Bool) :
    pesSplitPopulation (front++tail)=pesSplitPopulation front+pesSplitPopulation tail := by
  simp [pesSplitPopulation,List.map_append,List.sum_append]

theorem current_pes_split_first_population (front : List Bool) (eq : Bool) :
    pesSplitPopulation (pesSplitFirstRow front eq)=natBit (!eq)+pesSplitPopulation front := by
  simp [pesSplitFirstRow,pesSplitPopulation]

theorem current_pes_split_residual_population (tail : List Bool) (eq : Bool) :
    pesSplitPopulation (pesSplitResidualRow tail eq)=pesSplitPopulation tail+natBit eq := by
  simp [pesSplitResidualRow,pesSplitPopulation]

theorem current_pes_split_odd_equivalence (front tail : List Bool) :
    pesSplitPopulation (front++tail)%2=1 ↔
      ∃ eq : Bool, pesSplitPopulation (pesSplitFirstRow front eq)%2=1 ∧
        pesSplitPopulation (pesSplitResidualRow tail eq)%2=1 := by
  rw [current_pes_split_population_append]
  constructor
  · intro h
    by_cases hp : pesSplitPopulation front%2=1
    · refine ⟨true,?_,?_⟩ <;> simp [current_pes_split_first_population,current_pes_split_residual_population,natBit] <;> omega
    · refine ⟨false,?_,?_⟩ <;> simp [current_pes_split_first_population,current_pes_split_residual_population,natBit] <;> omega
  · rintro ⟨eq,hp,ht⟩
    cases eq <;> simp [current_pes_split_first_population,current_pes_split_residual_population,natBit] at hp ht <;> omega

theorem current_pes_split_witness_value (front : List Bool) (eq : Bool) :
    pesSplitPopulation (pesSplitFirstRow front eq)%2=1 ↔
      eq=decide (pesSplitPopulation front%2=1) := by
  cases eq <;> rw [current_pes_split_first_population] <;>
    simp [natBit] <;> omega

theorem population_sum (arity : Nat) (x : Assignment arity) :
    population arity x = (List.ofFn fun i => natBit (x i)).sum := by
  induction arity with
  | zero => simp [population]
  | succ arity ih => simp [population, List.ofFn_succ, ih]

theorem population_mod_two (arity : Nat) (x : Assignment arity) :
    population arity x % 2 = natBit (parity arity x) := by
  induction arity with
  | zero => rfl
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> cases hp : parity arity (fun i => x i.succ) <;>
      simp [population, parity, natBit, hb, hp] at ht ⊢ <;> omega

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

def normalFormRowValues {n k : Nat} (inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) : Assignment k :=
  fun i => booleanGateValue inner (rows i).length
    (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x))

def normalFormValue {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) : Bool :=
  booleanGateValue outer k (normalFormRowValues inner rows x)

structure CappedNormalFormCertificates : Prop where
  assertion : ∀ (g : BooleanGateKind) (k : Nat),
      Encodes
        (fun (x : Assignment k) (s : Assignment (booleanAssertionAuxiliaryCount g k)) =>
          (booleanAssertionQubo g k).eval (joinAssignment x s))
        (fun x => booleanGateValue g k x = true)
  gate : ∀ (g : BooleanGateKind) (k : Nat),
      Encodes
        (fun (z : Assignment (k+1)) (s : Assignment (booleanGateAuxiliaryCount g k)) =>
          (booleanGateQubo g k).eval (joinAssignment z s))
        (fun z => z 0 = booleanGateValue g k (fun i => z i.succ))
  pullback : ∀ (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (relation : Assignment k → Prop)
    (_he : Encodes (fun (z : Assignment k) (s : Assignment m) =>
      q.eval (joinAssignment z s)) relation),
      Encodes (fun (x : Assignment n) (s : Assignment m) =>
        (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s))
        (fun x => relation (fun i => x (w i)))
  flip : ∀ (n m : Nat) (flags : Assignment n)
    (q : Quadratic (n+m)) (relation : Assignment n → Prop)
    (_he : Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
      relation),
      Encodes
        (fun (x : Assignment n) (s : Assignment m) => (flipInputQubo n m flags q).eval (joinAssignment x s))
        (fun x => relation (clauseLiteralAssignment flags x))
  family : ∀ {n : Nat} (cs : List (CompiledConstraint n)),
      Encodes
        (fun (x : Assignment n) (s : Assignment (constraintFamilyAuxiliaryCount cs)) =>
          (constraintFamilyQubo cs).eval (joinAssignment x s))
        (fun x => ∀ c ∈ cs, c.relation x)
  hide : ∀ (n k m : Nat)
    (q : Quadratic ((n+k)+m)) (relation : Assignment (n+k) → Prop)
    (_he : Encodes
      (fun (z : Assignment (n+k)) (s : Assignment m) =>
        q.eval (joinAssignment z s)) relation),
      Encodes
        (fun (x : Assignment n) (a : Assignment (k+m)) =>
          (existentialPrimaryQubo n k m q).eval (joinAssignment x a))
        (fun x => ∃ r : Assignment k, relation (joinAssignment x r))

section

variable (proofs : CappedNormalFormCertificates)

def pullbackCompiledConstraintUsing {n k : Nat} (w : Fin k → Fin n)
    (c : CompiledConstraint k) : CompiledConstraint n where
  auxiliaryCount := c.auxiliaryCount
  qubo := pullbackPrimaryQubo n k c.auxiliaryCount w c.qubo
  relation := fun x => c.relation (fun i => x (w i))
  certificate := proofs.pullback n k c.auxiliaryCount w c.qubo
    c.relation c.certificate

def flipCompiledConstraintUsing {n : Nat} (flags : Assignment n)
    (c : CompiledConstraint n) : CompiledConstraint n where
  auxiliaryCount := c.auxiliaryCount
  qubo := flipInputQubo n c.auxiliaryCount flags c.qubo
  relation := fun x => c.relation (clauseLiteralAssignment flags x)
  certificate := proofs.flip n c.auxiliaryCount flags c.qubo
    c.relation c.certificate

def booleanAssertionConstraintUsing (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint k where
  auxiliaryCount := booleanAssertionAuxiliaryCount g k
  qubo := booleanAssertionQubo g k
  relation := fun x => booleanGateValue g k x = true
  certificate := proofs.assertion g k

theorem booleanGateConstraintUsing._proof_1 {k : Nat} :
    @NeZero Nat (@Zero.ofOfNat0 Nat (@instOfNatNat (nat_lit 0))) (k+1) :=
  instNeZeroNatHAdd_1

def booleanGateConstraintUsing (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint (k+1) where
  auxiliaryCount := booleanGateAuxiliaryCount g k
  qubo := booleanGateQubo g k
  relation := fun z => z (@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
    (@Fin.instOfNat (k+1) (@booleanGateConstraintUsing._proof_1 k) (nat_lit 0))) =
    booleanGateValue g k (fun i => z i.succ)
  certificate := proofs.gate g k

def cappedSignedValues {P : Nat} (cs : List (IndexedClauseLiteral P))
    (x : Assignment P) : List Bool := cs.map (fun l => x l.input ^^ l.negated)

def cappedParityAssertionUsing {P : Nat} (cs : List (IndexedClauseLiteral P)) : CompiledConstraint P :=
  pullbackCompiledConstraintUsing proofs (fun i => (cs.get i).input)
    (flipCompiledConstraintUsing proofs (indexedClauseFlags cs) (booleanAssertionConstraintUsing proofs .xorGate cs.length))

theorem capped_signed_population {P : Nat} (cs : List (IndexedClauseLiteral P))
    (x : Assignment P) :
    population cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) =
      pesSplitPopulation (cappedSignedValues cs x) := by
  have hv : List.ofFn (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) =
      cappedSignedValues cs x := by
    calc
      _ = (List.ofFn (fun i : Fin cs.length => cs[i.val])).map
          (fun l => x l.input ^^ l.negated) := List.map_ofFn.symm
      _ = _ := by rw [List.ofFn_getElem]; rfl
  rw [population_sum]
  change (List.ofFn (fun i => natBit ((clauseLiteralAssignment (indexedClauseFlags cs)
    (indexedClauseInput cs x)) i))).sum = _
  calc
    _ = ((List.ofFn (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))).map natBit).sum := congrArg List.sum List.map_ofFn.symm
    _ = _ := by rw [hv]; rfl

theorem capped_parity_assertion_relation_using {P : Nat} (cs : List (IndexedClauseLiteral P))
    (x : Assignment P) :
    (cappedParityAssertionUsing proofs cs).relation x ↔ pesSplitPopulation (cappedSignedValues cs x)%2=1 := by
  change parity cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))=true ↔ _
  have hp := population_mod_two cs.length
    (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
  rw [capped_signed_population] at hp
  rw [hp]
  cases parity cs.length (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)) <;> simp [natBit]

def cappedLiftLiterals {P : Nat} (cs : List (IndexedClauseLiteral P)) :
    List (IndexedClauseLiteral (P+1)) := cs.map (fun l => ⟨inputIndex P 1 l.input,l.negated⟩)

theorem capped_signed_lift {P : Nat} (cs : List (IndexedClauseLiteral P))
    (x : Assignment P) (s : Assignment 1) :
    cappedSignedValues (cappedLiftLiterals cs) (joinAssignment x s)=cappedSignedValues cs x := by
  simp [cappedSignedValues,cappedLiftLiterals,List.map_map,joinAssignment_input]

/-- Fixed symbolic capped parity compiler. A fresh marker is shared by the
    first parity row and the recursive residual; no coefficients depend on x. -/
def cappedParityConstraintUsing (limit : Nat) (valid : 3≤limit) {P : Nat}
    (cs : List (IndexedClauseLiteral P)) : CompiledConstraint P :=
  if active : limit<cs.length then
    let first := (⟨auxIndex P 1 0,true⟩ : IndexedClauseLiteral (P+1)) ::
      cappedLiftLiterals (cs.take (limit-1))
    let tail := cappedLiftLiterals (cs.drop (limit-1)) ++ [⟨auxIndex P 1 0,false⟩]
    let family := [cappedParityAssertionUsing proofs first,cappedParityConstraintUsing limit valid tail]
    { auxiliaryCount := 1+constraintFamilyAuxiliaryCount family
      qubo := existentialPrimaryQubo P 1 _ (constraintFamilyQubo family)
      relation := fun x => ∃ s : Assignment 1,∀ c∈family,c.relation (joinAssignment x s)
      certificate := proofs.hide P 1 _ _ _ (proofs.family family) }
  else cappedParityAssertionUsing proofs cs
termination_by cs.length
decreasing_by
  simp only [List.length_append,List.length_singleton,cappedLiftLiterals,List.length_map,List.length_drop]
  omega

theorem capped_parity_relation_using (limit : Nat) (valid : 3≤limit) {P : Nat}
    (cs : List (IndexedClauseLiteral P)) (x : Assignment P) :
    (cappedParityConstraintUsing proofs limit valid cs).relation x ↔
      pesSplitPopulation (cappedSignedValues cs x)%2=1 := by
  generalize hn : cs.length = n
  induction n using Nat.strongRecOn generalizing P cs with
  | ind n ih =>
    by_cases active : limit<cs.length
    · let first : List (IndexedClauseLiteral (P+1)) := ⟨auxIndex P 1 0,true⟩ ::
        cappedLiftLiterals (cs.take (limit-1))
      let tail : List (IndexedClauseLiteral (P+1)) :=
        cappedLiftLiterals (cs.drop (limit-1)) ++ [⟨auxIndex P 1 0,false⟩]
      have shorter : tail.length<n := by
        simp only [tail,List.length_append,List.length_singleton,cappedLiftLiterals,List.length_map,List.length_drop]
        omega
      have recurse (s : Assignment 1) := ih tail.length shorter tail (joinAssignment x s) rfl
      rw [cappedParityConstraintUsing]
      simp only [dite_eq_left active]
      change (∃ s : Assignment 1,∀ c∈[cappedParityAssertionUsing proofs first,cappedParityConstraintUsing proofs limit valid tail],
        c.relation (joinAssignment x s)) ↔ _
      simp only [List.forall_mem_cons,List.not_mem_nil,forall_false]
      have first_values (s : Assignment 1) : cappedSignedValues first (joinAssignment x s)=
          pesSplitFirstRow (cappedSignedValues (cs.take (limit-1)) x) (s 0) := by
        change ((joinAssignment x s (auxIndex P 1 0)) ^^ true)::
          cappedSignedValues (cappedLiftLiterals (cs.take (limit-1))) (joinAssignment x s) =
          (!s 0)::cappedSignedValues (cs.take (limit-1)) x
        rw [joinAssignment_aux,Bool.xor_true,capped_signed_lift]
      have tail_values (s : Assignment 1) : cappedSignedValues tail (joinAssignment x s)=
          pesSplitResidualRow (cappedSignedValues (cs.drop (limit-1)) x) (s 0) := by
        simp only [tail,cappedSignedValues,List.map_append,List.map_cons,List.map_nil,pesSplitResidualRow]
        change cappedSignedValues (cappedLiftLiterals (cs.drop (limit-1))) (joinAssignment x s) ++
          [joinAssignment x s (auxIndex P 1 0) ^^ false] = cappedSignedValues (cs.drop (limit-1)) x ++ [s 0]
        rw [joinAssignment_aux,Bool.xor_false,capped_signed_lift]
      have joined : cappedSignedValues (cs.take (limit-1)) x ++ cappedSignedValues (cs.drop (limit-1)) x =
          cappedSignedValues cs x := by
        simp [cappedSignedValues,List.take_append_drop]
      rw [← joined,current_pes_split_odd_equivalence]
      constructor
      · rintro ⟨s,hf,ht,_⟩
        refine ⟨s 0,?_,?_⟩
        · exact (first_values s) ▸ ((capped_parity_assertion_relation_using proofs first _).mp hf)
        · exact (tail_values s) ▸ ((recurse s).mp ht)
      · rintro ⟨eq,hf,ht⟩
        let s : Assignment 1 := fun _ => eq
        refine ⟨s,(capped_parity_assertion_relation_using proofs first _).mpr ?_,(recurse s).mpr ?_,fun _ => trivial⟩
        · simpa only [first_values,s] using hf
        · simpa only [tail_values,s] using ht
    · rw [cappedParityConstraintUsing]
      simp only [dite_eq_right active]
      exact capped_parity_assertion_relation_using proofs cs x

def normalFormRowConstraintUsing {n k : Nat} (inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (i : Fin k) :
    CompiledConstraint (n+k) :=
  pullbackCompiledConstraintUsing proofs (normalFormRowMap rows i)
    (flipCompiledConstraintUsing proofs (normalFormRowFlags rows i)
      (booleanGateConstraintUsing proofs inner (rows i).length))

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

theorem normal_form_row_relation_using {n k : Nat} (inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (i : Fin k)
    (x : Assignment n) (r : Assignment k) :
    (normalFormRowConstraintUsing proofs inner rows i).relation (joinAssignment x r) ↔
      r i = normalFormRowValues inner rows x i := by
  change
    (clauseLiteralAssignment (normalFormRowFlags rows i)
      (fun j => joinAssignment x r (normalFormRowMap rows i j))) 0 =
      booleanGateValue inner (rows i).length
        (fun j => (clauseLiteralAssignment (normalFormRowFlags rows i)
          (fun t => joinAssignment x r (normalFormRowMap rows i t))) j.succ) ↔ _
  rw [normal_form_row_signed_assignment]
  rfl

def normalFormOuterConstraintUsing (n k : Nat) (outer : BooleanGateKind) :
    CompiledConstraint (n+k) :=
  pullbackCompiledConstraintUsing proofs (auxIndex n k) (booleanAssertionConstraintUsing proofs outer k)

theorem normal_form_outer_relation_using (n k : Nat) (outer : BooleanGateKind)
    (x : Assignment n) (r : Assignment k) :
    (normalFormOuterConstraintUsing proofs n k outer).relation (joinAssignment x r) ↔
      booleanGateValue outer k r = true := by
  change booleanGateValue outer k (fun i => joinAssignment x r (auxIndex n k i)) = true ↔ _
  simp only [joinAssignment_aux]

def normalFormConstraintsUsing {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) : List (CompiledConstraint (n+k)) :=
  normalFormOuterConstraintUsing proofs n k outer ::
    List.ofFn (normalFormRowConstraintUsing proofs inner rows)

theorem normal_form_constraints_relation_using {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) (r : Assignment k) :
    (∀ c ∈ normalFormConstraintsUsing proofs outer inner rows, c.relation (joinAssignment x r)) ↔
      booleanGateValue outer k r = true ∧ ∀ i, r i = normalFormRowValues inner rows x i := by
  change (∀ c ∈ normalFormOuterConstraintUsing proofs n k outer ::
    List.ofFn (normalFormRowConstraintUsing proofs inner rows), c.relation (joinAssignment x r)) ↔ _
  rw [List.forall_mem_cons,constraint_family_of_fn_relation,normal_form_outer_relation_using]
  constructor
  · rintro ⟨ho,hr⟩
    exact ⟨ho,fun i => (normal_form_row_relation_using proofs inner rows i x r).mp (hr i)⟩
  · rintro ⟨ho,hr⟩
    exact ⟨ho,fun i => (normal_form_row_relation_using proofs inner rows i x r).mpr (hr i)⟩

theorem normal_form_existential_relation_using {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) :
    (∃ r : Assignment k, ∀ c ∈ normalFormConstraintsUsing proofs outer inner rows,
      c.relation (joinAssignment x r)) ↔ normalFormValue outer inner rows x = true := by
  constructor
  · rintro ⟨r,hr⟩
    obtain ⟨ho,he⟩ := (normal_form_constraints_relation_using proofs outer inner rows x r).mp hr
    have hfun : r = normalFormRowValues inner rows x := by
      funext i
      exact he i
    rw [hfun] at ho
    exact ho
  · intro hx
    refine ⟨normalFormRowValues inner rows x,?_⟩
    apply (normal_form_constraints_relation_using proofs outer inner rows x _).mpr
    exact ⟨hx,fun _ => rfl⟩

theorem capped_values_of_fn {P k : Nat} (wire : Fin k → Fin P) (x : Assignment P) :
    cappedSignedValues (List.ofFn (fun i => (⟨wire i,false⟩ : IndexedClauseLiteral P))) x =
      List.ofFn (fun i => x (wire i)) := by
  simp [cappedSignedValues,List.map_ofFn,Function.comp_def]

theorem capped_population_of_fn {k : Nat} (x : Assignment k) :
    pesSplitPopulation (List.ofFn x)=population k x := by
  rw [population_sum]
  simp [pesSplitPopulation,List.map_ofFn,Function.comp_def]

def cappedUniformAssertionUsing (limit : Nat) (valid : 3≤limit) (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint k :=
  match g with
  | .xorGate => cappedParityConstraintUsing proofs limit valid (List.ofFn (fun i => ⟨i,false⟩))
  | _ => booleanAssertionConstraintUsing proofs g k

theorem capped_uniform_assertion_relation_using (limit : Nat) (valid : 3≤limit)
    (g : BooleanGateKind) (k : Nat) (x : Assignment k) :
    (cappedUniformAssertionUsing proofs limit valid g k).relation x ↔
      (booleanAssertionConstraintUsing proofs g k).relation x := by
  cases g with
  | orGate => rfl
  | andGate => rfl
  | xorGate =>
    change (cappedParityConstraintUsing proofs limit valid _).relation x ↔ parity k x=true
    rw [capped_parity_relation_using,capped_values_of_fn,capped_population_of_fn,population_mod_two]
    cases parity k x <;> simp [natBit]

def cappedUniformGateUsing (limit : Nat) (valid : 3≤limit) (g : BooleanGateKind) (k : Nat) :
    CompiledConstraint (k+1) :=
  match g with
  | .xorGate => cappedParityConstraintUsing proofs limit valid
      (⟨@OfNat.ofNat (Fin (k+1)) (nat_lit 0)
          (@Fin.instOfNat (k+1) (@booleanGateConstraintUsing._proof_1 k) (nat_lit 0)),true⟩ ::
        List.ofFn (fun i : Fin k => ⟨i.succ,false⟩))
  | _ => booleanGateConstraintUsing proofs g k

theorem capped_uniform_gate_relation_using (limit : Nat) (valid : 3≤limit)
    (g : BooleanGateKind) (k : Nat) (x : Assignment (k+1)) :
    (cappedUniformGateUsing proofs limit valid g k).relation x ↔ (booleanGateConstraintUsing proofs g k).relation x := by
  cases g with
  | orGate => rfl
  | andGate => rfl
  | xorGate =>
    change (cappedParityConstraintUsing proofs limit valid _).relation x ↔ x 0=parity k (fun i => x i.succ)
    rw [capped_parity_relation_using]
    have hv : cappedSignedValues
        ((⟨0,true⟩ : IndexedClauseLiteral (k+1))::List.ofFn (fun i : Fin k => ⟨i.succ,false⟩)) x =
        pesSplitFirstRow (List.ofFn (fun i : Fin k => x i.succ)) (x 0) := by
      change (x 0 ^^ true)::cappedSignedValues (List.ofFn (fun i : Fin k => ⟨i.succ,false⟩)) x = _
      rw [Bool.xor_true,capped_values_of_fn]
      rfl
    rw [hv,current_pes_split_witness_value,capped_population_of_fn,population_mod_two]
    cases parity k (fun i => x i.succ) <;> simp [natBit]

def cappedNormalFormRowUsing {n k : Nat} (limit : Nat) (valid : 3≤limit) (inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (i : Fin k) : CompiledConstraint (n+k) :=
  pullbackCompiledConstraintUsing proofs (normalFormRowMap rows i)
    (flipCompiledConstraintUsing proofs (normalFormRowFlags rows i)
      (cappedUniformGateUsing proofs limit valid inner (rows i).length))

def cappedNormalFormOuterUsing (n k limit : Nat) (valid : 3≤limit) (outer : BooleanGateKind) :
    CompiledConstraint (n+k) :=
  pullbackCompiledConstraintUsing proofs (auxIndex n k) (cappedUniformAssertionUsing proofs limit valid outer k)

def cappedNormalFormConstraintsUsing {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) :
    List (CompiledConstraint (n+k)) :=
  cappedNormalFormOuterUsing proofs n k limit valid outer :: List.ofFn (cappedNormalFormRowUsing proofs limit valid inner rows)

theorem capped_normal_form_constraints_relation_using {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) (z : Assignment (n+k)) :
    (∀ c∈cappedNormalFormConstraintsUsing proofs limit valid outer inner rows,c.relation z) ↔
      ∀ c∈normalFormConstraintsUsing proofs outer inner rows,c.relation z := by
  change (∀ c∈cappedNormalFormOuterUsing proofs n k limit valid outer :: List.ofFn (cappedNormalFormRowUsing proofs limit valid inner rows),c.relation z) ↔ _
  rw [List.forall_mem_cons]
  change _ ↔ (∀ c∈normalFormOuterConstraintUsing proofs n k outer :: List.ofFn (normalFormRowConstraintUsing proofs inner rows),c.relation z)
  rw [List.forall_mem_cons,constraint_family_of_fn_relation,constraint_family_of_fn_relation]
  apply and_congr
  · exact capped_uniform_assertion_relation_using proofs limit valid outer k (fun i => z (auxIndex n k i))
  · apply forall_congr'
    intro i
    exact capped_uniform_gate_relation_using proofs limit valid inner (rows i).length
      (clauseLiteralAssignment (normalFormRowFlags rows i) (fun j => z (normalFormRowMap rows i j)))

theorem capped_normal_form_existential_relation_using {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) :
    (∃ r : Assignment k,∀ c∈cappedNormalFormConstraintsUsing proofs limit valid outer inner rows,
      c.relation (joinAssignment x r)) ↔ normalFormValue outer inner rows x=true := by
  calc
    _ ↔ ∃ r : Assignment k,∀ c∈normalFormConstraintsUsing proofs outer inner rows,c.relation (joinAssignment x r) :=
      exists_congr (fun r => capped_normal_form_constraints_relation_using proofs limit valid outer inner rows (joinAssignment x r))
    _ ↔ _ := normal_form_existential_relation_using proofs outer inner rows x

/-- The actual capped CNF/DNF/ANF/PES family, with one common valuation of
    all row outputs and all split markers. No preservation premise is supplied. -/
def cappedNormalFormConstraintUsing {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) : CompiledConstraint n where
  auxiliaryCount := k+constraintFamilyAuxiliaryCount (cappedNormalFormConstraintsUsing proofs limit valid outer inner rows)
  qubo := existentialPrimaryQubo n k _ (constraintFamilyQubo (cappedNormalFormConstraintsUsing proofs limit valid outer inner rows))
  relation := fun x => normalFormValue outer inner rows x=true
  certificate := by
    have he := proofs.hide n k _ _ _
      (proofs.family (cappedNormalFormConstraintsUsing proofs limit valid outer inner rows))
    exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
      (capped_normal_form_existential_relation_using proofs limit valid outer inner rows x)⟩

theorem capped_normal_form_qubo_encodes_using {n k : Nat} (limit : Nat) (valid : 3≤limit)
    (outer inner : BooleanGateKind) (rows : Fin k → List (IndexedClauseLiteral n)) :
    Encodes (fun (x : Assignment n)
      (s : Assignment (cappedNormalFormConstraintUsing proofs limit valid outer inner rows).auxiliaryCount) =>
      (cappedNormalFormConstraintUsing proofs limit valid outer inner rows).qubo.eval (joinAssignment x s))
      (fun x => normalFormValue outer inner rows x=true) :=
  (cappedNormalFormConstraintUsing proofs limit valid outer inner rows).certificate

end

end CryptoQUBO
end
