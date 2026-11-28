module
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Fintype.Fin
public import Mathlib.Data.List.FinRange

/-! The exact output-data view of the circuit compiler and its binary circuit counts.
The Solution verifies equality of every generated count, coefficient and relation. -/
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

def linearTermEval {n : Nat} (x : Assignment n) : LTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)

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

def circuitBinaryAndQubo : Quadratic (3+0) :=
  termsCompile [.linear 3 0,.product 1 1 2,.product (-2) 0 1,.product (-2) 0 2]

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

def andOutputQubo (k : Nat) : Quadratic ((k+1)+orOutputAuxiliaryCount k) :=
  flipInputQubo (k+1) (orOutputAuxiliaryCount k) (fun _ => true) (orOutputQubo k)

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
theorem boundedAffine._proof_4 (cap : Nat) : 0 < registerWidth (cap+1) := by
  simp [registerWidth]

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

def circuitBinaryOrQubo : Quadratic (3+0) :=
  flipInputQubo 3 0 (fun _ => true) circuitBinaryAndQubo

structure CircuitGate (n : Nat) where
  kind : BooleanGateKind
  arity : Nat
  inputWires : Fin arity → Fin n
  negations : Assignment arity

inductive BooleanCircuit (n : Nat) : Nat → Type where
  | empty : BooleanCircuit n 0
  | append {k : Nat} (prior : BooleanCircuit n k) (gate : CircuitGate (n+k)) :
      BooleanCircuit n (k+1)

def liftCircuitGate {n : Nat} (g : CircuitGate n) : CircuitGate (n+1) where
  kind := g.kind
  arity := g.arity
  inputWires := fun i => (g.inputWires i).castSucc
  negations := g.negations

def olderCircuitParityNodes {n : Nat} : {k : Nat} → BooleanCircuit n k → Nat
  | _, .empty => 0
  | _, .append prior gate => olderCircuitParityNodes prior +
      (match gate.kind with | .xorGate => 1 | _ => 0)

def OlderBinaryCircuit {n : Nat} : {k : Nat} → BooleanCircuit n k → Prop
  | _, .empty => True
  | _, .append prior gate => OlderBinaryCircuit prior ∧ gate.arity = 2

/-- The three data fields of a compiled constraint. The certificate is a
proof about these fields. The Solution proves that this compiler computes
exactly the canonical fields, for every gate and circuit. -/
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

def booleanGateData (g : BooleanGateKind) (k : Nat) : CircuitConstraintData (k+1) :=
  ⟨booleanGateAuxiliaryCount g k, booleanGateQubo g k,
    fun z => z ⟨0, Nat.zero_lt_succ k⟩ =
      booleanGateValue g k (fun i => z i.succ)⟩

def binaryAndCircuitData : CircuitConstraintData 3 :=
  ⟨0, circuitBinaryAndQubo, fun z => z 0 = booleanGateValue .andGate 2 (fun i => z i.succ)⟩

def binaryOrCircuitData : CircuitConstraintData 3 :=
  ⟨0, circuitBinaryOrQubo, fun z => z 0 = booleanGateValue .orGate 2 (fun i => z i.succ)⟩

def localCircuitGateData (g : BooleanGateKind) (k : Nat) : CircuitConstraintData (k+1) :=
  match g,k with
  | .andGate,2 => binaryAndCircuitData
  | .orGate,2 => binaryOrCircuitData
  | g,k => booleanGateData g k

def circuitGateData {n : Nat} (output : Fin n) (g : CircuitGate n) :
    CircuitConstraintData n :=
  pullbackCircuitData (Fin.cases output g.inputWires)
    (flipCircuitData (Fin.cases false g.negations) (localCircuitGateData g.kind g.arity))

set_option bootstrap.genMatcherCode false in
/-- One data record per node of the canonical circuit compiler, in its
original order. Pullback preserves the relation and full quadratic data. -/
def compiledCircuitData {n : Nat} :
    {k : Nat} → BooleanCircuit n k → List (CircuitConstraintData (n+k))
  | _,.empty => []
  | _,.append prior g =>
    circuitGateData (Fin.last _) (liftCircuitGate g) ::
      (compiledCircuitData prior).map (pullbackCircuitData Fin.castSucc)

def circuitDataAuxiliaryCount {n : Nat} : List (CircuitConstraintData n) → Nat
  | [] => 0
  | c::cs => c.auxiliaryCount + circuitDataAuxiliaryCount cs

abbrev compiledCircuitDataAuxiliaries {n k : Nat} (c : BooleanCircuit n k) :=
  circuitDataAuxiliaryCount (compiledCircuitData c)

private theorem circuit_data_pullback_preserves_count {n m : Nat}
    (w : Fin n → Fin m) (cs : List (CircuitConstraintData n)) :
    circuitDataAuxiliaryCount (cs.map (pullbackCircuitData w)) =
      circuitDataAuxiliaryCount cs := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    simp only [List.map_cons, circuitDataAuxiliaryCount, pullbackCircuitData, ih]

theorem older_binary_gate_data_auxiliary_count (kind : BooleanGateKind) :
    (localCircuitGateData kind 2).auxiliaryCount =
      BooleanGateKind.rec (motive := fun _ => Nat) 0 0 1 kind := by
  cases kind <;> decide

theorem older_binary_circuit_data_auxiliary_count {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) :
    compiledCircuitDataAuxiliaries c = olderCircuitParityNodes c := by
  induction c with
  | empty => rfl
  | @append k prior gate ih =>
    obtain ⟨hp, hg⟩ := binary
    change (circuitGateData (Fin.last (n+k)) (liftCircuitGate gate)).auxiliaryCount +
      circuitDataAuxiliaryCount ((compiledCircuitData prior).map
        (pullbackCircuitData Fin.castSucc)) = _
    rw [circuit_data_pullback_preserves_count]
    change (localCircuitGateData gate.kind gate.arity).auxiliaryCount +
      compiledCircuitDataAuxiliaries prior = olderCircuitParityNodes prior +
        (match gate.kind with | .xorGate => 1 | _ => 0)
    rw [hg, older_binary_gate_data_auxiliary_count, ih hp]
    cases gate.kind <;> exact Nat.add_comm _ _

theorem older_binary_circuit_data_total_variables {n k : Nat} (c : BooleanCircuit n k)
    (binary : OlderBinaryCircuit c) :
    (n+k)+compiledCircuitDataAuxiliaries c = n+k+olderCircuitParityNodes c := by
  rw [older_binary_circuit_data_auxiliary_count c binary]

end
end CryptoQUBO
