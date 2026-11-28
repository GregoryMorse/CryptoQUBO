module
public import Std

@[expose] public section
noncomputable section
set_option autoImplicit false
set_option maxRecDepth 4096
/-! The fixed depth-first simplifier and traversal encode signed normal forms.
The gate, sum and hiding certificates refer to the exact polynomials below. -/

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

def indexedGatePrimaryMap {n : Nat} (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) : Fin (cs.length+1) → Fin n :=
  Fin.cases output (fun i => (cs.get i).input)

def indexedGateFlags {n : Nat} (cs : List (IndexedClauseLiteral n)) :
    Assignment (cs.length+1) := Fin.cases false (indexedClauseFlags cs)

def indexedGateQubo {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) :
    Quadratic (n+booleanGateAuxiliaryCount g cs.length) :=
  pullbackPrimaryQubo n (cs.length+1) (booleanGateAuxiliaryCount g cs.length)
    (indexedGatePrimaryMap output cs)
    (flipInputQubo (cs.length+1) (booleanGateAuxiliaryCount g cs.length)
      (indexedGateFlags cs) (booleanGateQubo g cs.length))

def GroupingIndexedGateCertificate : Prop :=
  ∀ {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)),
    Encodes
      (fun (x : Assignment n) (s : Assignment (booleanGateAuxiliaryCount g cs.length)) =>
        (indexedGateQubo g output cs).eval (joinAssignment x s))
      (fun x => x output = booleanGateValue g cs.length
        (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x)))

def groupingIndexedGateConstraint (certificate : GroupingIndexedGateCertificate) {n : Nat} (g : BooleanGateKind) (output : Fin n)
    (cs : List (IndexedClauseLiteral n)) : CompiledConstraint n where
  auxiliaryCount := booleanGateAuxiliaryCount g cs.length
  qubo := indexedGateQubo g output cs
  relation := fun x => x output = booleanGateValue g cs.length
    (clauseLiteralAssignment (indexedClauseFlags cs) (indexedClauseInput cs x))
  certificate := certificate g output cs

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

def currentGenericIdentity (g : BooleanGateKind) : Bool :=
  match g with
  | .andGate => true
  | .orGate | .xorGate => false

theorem current_generic_pair_comm (g : BooleanGateKind) (a b : Bool) :
    currentGenericPair g a b = currentGenericPair g b a := by
  cases g <;> cases a <;> cases b <;> rfl

def currentGroupingComplement {n : Nat} : CurrentGroupingExpr n → CurrentGroupingExpr n
  | .constant v => .constant (!v)
  | .literal w s => .literal w (!s)
  | .branch .andGate l r => .branch .orGate
      (currentGroupingComplement l) (currentGroupingComplement r)
  | .branch .orGate l r => .branch .andGate
      (currentGroupingComplement l) (currentGroupingComplement r)
  | .branch .xorGate l r => .branch .xorGate (currentGroupingComplement l) r

theorem current_grouping_complement_eval {n : Nat} (e : CurrentGroupingExpr n)
    (x : Assignment n) : currentGroupingEval (currentGroupingComplement e) x =
      !(currentGroupingEval e x) := by
  induction e with
  | constant v => rfl
  | literal w s =>
    simp only [currentGroupingComplement,currentGroupingEval]
    cases x w <;> cases s <;> rfl
  | branch g l r il ir =>
    cases g <;> simp only [currentGroupingComplement,currentGroupingEval,il,ir]
    all_goals cases currentGroupingEval l x <;> cases currentGroupingEval r x <;> rfl

def currentGroupingConstantLeft {n : Nat} (g : BooleanGateKind) (v : Bool)
    (e : CurrentGroupingExpr n) : CurrentGroupingExpr n :=
  match g,v with
  | .andGate,false => .constant false
  | .andGate,true => e
  | .orGate,false => e
  | .orGate,true => .constant true
  | .xorGate,false => e
  | .xorGate,true => currentGroupingComplement e

theorem current_grouping_constant_left_eval {n : Nat} (g : BooleanGateKind)
    (v : Bool) (e : CurrentGroupingExpr n) (x : Assignment n) :
    currentGroupingEval (currentGroupingConstantLeft g v e) x =
      currentGenericPair g v (currentGroupingEval e x) := by
  cases g <;> cases v <;>
    simp [currentGroupingConstantLeft,currentGroupingEval,currentGenericPair,
      current_grouping_complement_eval]

def currentGroupingSmart {n : Nat} (g : BooleanGateKind)
    (l r : CurrentGroupingExpr n) : CurrentGroupingExpr n :=
  match l,r with
  | .constant v,e => currentGroupingConstantLeft g v e
  | e,.constant v => currentGroupingConstantLeft g v e
  | .literal a s,.literal b t =>
    if a=b then
      if s=t then
        match g with
        | .xorGate => .constant false
        | .andGate | .orGate => .literal a s
      else
        match g with
        | .andGate => .constant false
        | .orGate | .xorGate => .constant true
    else .branch g l r
  | _,_ => .branch g l r

theorem current_grouping_smart_eval {n : Nat} (g : BooleanGateKind)
    (l r : CurrentGroupingExpr n) (x : Assignment n) :
    currentGroupingEval (currentGroupingSmart g l r) x =
      currentGenericPair g (currentGroupingEval l x) (currentGroupingEval r x) := by
  cases l with
  | constant v => exact current_grouping_constant_left_eval g v r x
  | literal a s =>
    cases r with
    | constant v =>
      simpa [currentGroupingSmart,currentGroupingEval,current_generic_pair_comm] using
        current_grouping_constant_left_eval g v (.literal a s) x
    | literal b t =>
      by_cases hab : a=b
      · subst b
        by_cases hst : s=t
        · subst t
          cases g <;> cases x a <;> cases s <;>
            simp [currentGroupingSmart,currentGroupingEval,currentGenericPair]
        · cases g <;> cases s <;> cases t <;> cases x a <;>
            simp_all [currentGroupingSmart,currentGroupingEval,currentGenericPair]
      · simp [currentGroupingSmart,hab,currentGroupingEval]
    | branch h a b => rfl
  | branch h a b =>
    cases r with
    | constant v =>
      simpa [currentGroupingSmart,currentGroupingEval,current_generic_pair_comm] using
        current_grouping_constant_left_eval g v (.branch h a b) x
    | literal w s => rfl
    | branch h' a' b' => rfl

def currentGroupingSimplify {n : Nat} : CurrentGroupingExpr n → CurrentGroupingExpr n
  | .constant v => .constant v
  | .literal w s => .literal w s
  | .branch g l r => currentGroupingSmart g
      (currentGroupingSimplify l) (currentGroupingSimplify r)

theorem current_grouping_depth_first_eval {n : Nat} (e : CurrentGroupingExpr n)
    (x : Assignment n) : currentGroupingEval (currentGroupingSimplify e) x =
      currentGroupingEval e x := by
  induction e with
  | constant v => rfl
  | literal w s => rfl
  | branch g l r il ir =>
    simp only [currentGroupingSimplify,current_grouping_smart_eval,il,ir,currentGroupingEval]

def currentGroupingListEval {n : Nat} (g : BooleanGateKind)
    (es : List (CurrentGroupingExpr n)) (x : Assignment n) : Bool :=
  match es with
  | [] => currentGenericIdentity g
  | e::es => currentGenericPair g (currentGroupingEval e x) (currentGroupingListEval g es x)

def normalFormRowValues {n k : Nat} (inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) : Assignment k :=
  fun i => booleanGateValue inner (rows i).length
    (clauseLiteralAssignment (indexedClauseFlags (rows i)) (indexedClauseInput (rows i) x))

def normalFormValue {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) : Bool :=
  booleanGateValue outer k (normalFormRowValues inner rows x)

structure GroupingAssemblyCertificate : Prop where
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

theorem grouping_binary_gate_relation_with (certificate : GroupingIndexedGateCertificate) {P : Nat} (g : BooleanGateKind)
    (out a b : Fin P) (x : Assignment P) :
    (groupingIndexedGateConstraint certificate g out [⟨a,false⟩,⟨b,false⟩]).relation x ↔
      x out = currentGenericPair g (x a) (x b) := by
  cases g <;> simp [groupingIndexedGateConstraint,booleanGateValue,currentGenericPair,
    conjunction,disjunction,parity,clauseLiteralAssignment,indexedClauseFlags,
    indexedClauseInput]

-- Preserve separate matchers for the compiler and the simplifier as in their source modules.
set_option bootstrap.genMatcherCode false in
def groupingNormalTraversal (certificate : GroupingIndexedGateCertificate)
    (assembly : GroupingAssemblyCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) : CompiledConstraint P :=
  match e with
  | .constant v => groupingIndexedGateConstraint certificate (if v then .andGate else .orGate) out []
  | .literal i negative => groupingIndexedGateConstraint certificate .andGate out [⟨wire i,negative⟩]
  | .branch g l r =>
    let lift := inputIndex P 2
    let cs := [groupingNormalTraversal certificate assembly l (fun i => lift (wire i)) (auxIndex P 2 0),
      groupingNormalTraversal certificate assembly r (fun i => lift (wire i)) (auxIndex P 2 1),
      groupingIndexedGateConstraint certificate g (lift out) [⟨auxIndex P 2 0,false⟩,⟨auxIndex P 2 1,false⟩]]
    { auxiliaryCount := 2+constraintFamilyAuxiliaryCount cs
      qubo := existentialPrimaryQubo P 2 _ (constraintFamilyQubo cs)
      relation := fun x => ∃ s : Assignment 2,∀ c∈cs,c.relation (joinAssignment x s)
      certificate := assembly.hide P 2 _ _ _ (assembly.family cs) }

theorem grouping_normal_traversal_relation (certificate : GroupingIndexedGateCertificate)
    (assembly : GroupingAssemblyCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) (x : Assignment P) :
    (groupingNormalTraversal certificate assembly e wire out).relation x ↔
      x out = currentGroupingEval e (fun i => x (wire i)) := by
  induction e generalizing P with
  | constant v =>
    cases v <;> simp [groupingNormalTraversal,groupingIndexedGateConstraint,currentGroupingEval,
      booleanGateValue,conjunction,disjunction]
  | literal i negative =>
    simp [groupingNormalTraversal,groupingIndexedGateConstraint,currentGroupingEval,
      booleanGateValue,conjunction,clauseLiteralAssignment,indexedClauseFlags,
      indexedClauseInput]
  | branch g l r il ir =>
    change (∃ s : Assignment 2,∀ c∈[
      groupingNormalTraversal certificate assembly l (fun i => inputIndex P 2 (wire i)) (auxIndex P 2 0),
      groupingNormalTraversal certificate assembly r (fun i => inputIndex P 2 (wire i)) (auxIndex P 2 1),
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

theorem grouping_normal_traversal_encodes (certificate : GroupingIndexedGateCertificate)
    (assembly : GroupingAssemblyCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (groupingNormalTraversal certificate assembly e wire out).auxiliaryCount) =>
      (groupingNormalTraversal certificate assembly e wire out).qubo.eval (joinAssignment x s))
      (fun x => x out = currentGroupingEval e (fun i => x (wire i))) := by
  have he := (groupingNormalTraversal certificate assembly e wire out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans (grouping_normal_traversal_relation certificate assembly e wire out x)⟩

def groupingSimplifiedConstraintUsing (certificate : GroupingIndexedGateCertificate)
    (assembly : GroupingAssemblyCertificate) {n : Nat} (e : CurrentGroupingExpr n)
    {P : Nat} (wire : Fin n → Fin P) (out : Fin P) : CompiledConstraint P where
  auxiliaryCount := (groupingNormalTraversal certificate assembly (currentGroupingSimplify e) wire out).auxiliaryCount
  qubo := (groupingNormalTraversal certificate assembly (currentGroupingSimplify e) wire out).qubo
  relation := fun x => x out = currentGroupingEval e (fun i => x (wire i))
  certificate := by
    have he := grouping_normal_traversal_encodes certificate assembly (currentGroupingSimplify e) wire out
    refine ⟨he.nonnegative,fun x => (he.zero_iff x).trans ?_⟩
    rw [current_grouping_depth_first_eval]

set_option bootstrap.genMatcherCode false in
def groupingFoldExpression {n : Nat} (g : BooleanGateKind) :
    List (CurrentGroupingExpr n) → CurrentGroupingExpr n
  | [] => .constant (currentGenericIdentity g)
  | e::es => .branch g e (groupingFoldExpression g es)

theorem grouping_fold_expression_eval {n : Nat} (g : BooleanGateKind)
    (es : List (CurrentGroupingExpr n)) (x : Assignment n) :
    currentGroupingEval (groupingFoldExpression g es) x = currentGroupingListEval g es x := by
  induction es with
  | nil => rfl
  | cons e es ih => simp only [groupingFoldExpression,currentGroupingEval,currentGroupingListEval,ih]

def groupingNormalFormExpression {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) : CurrentGroupingExpr n :=
  groupingFoldExpression outer (List.ofFn (fun i => groupingFoldExpression inner
    ((rows i).map (fun literal => CurrentGroupingExpr.literal literal.input literal.negated))))

theorem grouping_normal_form_expression_eval {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) :
    currentGroupingEval (groupingNormalFormExpression outer inner rows) x =
      normalFormValue outer inner rows x := by
  have hfinite : ∀ (m : Nat) (g : BooleanGateKind) (es : Fin m → CurrentGroupingExpr n),
      currentGroupingListEval g (List.ofFn es) x =
        booleanGateValue g m (fun i => currentGroupingEval (es i) x) := by
    intro m
    induction m with
    | zero => intro g es; cases g <;> rfl
    | succ m ih =>
      intro g es
      rw [List.ofFn_succ]
      cases g <;> simp [currentGroupingListEval,currentGenericPair,ih,
        booleanGateValue,conjunction,disjunction,parity]
  rw [groupingNormalFormExpression,grouping_fold_expression_eval,hfinite]
  unfold normalFormValue
  congr 1
  funext i
  have hrow : (rows i).map (fun literal => CurrentGroupingExpr.literal literal.input literal.negated) =
      List.ofFn (fun j : Fin (rows i).length =>
        CurrentGroupingExpr.literal (rows i)[j.val].input (rows i)[j.val].negated) := by
    calc
      _ = (List.ofFn (fun j : Fin (rows i).length => (rows i)[j.val])).map
          (fun literal => CurrentGroupingExpr.literal literal.input literal.negated) := by
        rw [List.ofFn_getElem]
      _ = _ := List.map_ofFn
  rw [grouping_fold_expression_eval,hrow,hfinite]
  rfl

/-- All four named forms: CNF=(and,or),DNF=(or,and),ANF=(xor,and),PES=(and,xor).
    Empty/duplicate/signed rows are retained by the same finite traversal. -/
theorem grouping_normal_form_qubo_encodes_with (certificate : GroupingIndexedGateCertificate)
    (assembly : GroupingAssemblyCertificate) {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) {P : Nat} (wire : Fin n → Fin P) (out : Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (groupingSimplifiedConstraintUsing certificate assembly (groupingNormalFormExpression outer inner rows) wire out).auxiliaryCount) =>
      (groupingSimplifiedConstraintUsing certificate assembly (groupingNormalFormExpression outer inner rows) wire out).qubo.eval
        (joinAssignment x s))
      (fun x => x out = normalFormValue outer inner rows (fun i => x (wire i))) := by
  have he := (groupingSimplifiedConstraintUsing certificate assembly (groupingNormalFormExpression outer inner rows) wire out).certificate
  refine ⟨he.nonnegative,fun x => (he.zero_iff x).trans ?_⟩
  change (x out = currentGroupingEval (groupingNormalFormExpression outer inner rows)
    (fun i => x (wire i))) ↔ _
  rw [grouping_normal_form_expression_eval]

end CryptoQUBO
end
