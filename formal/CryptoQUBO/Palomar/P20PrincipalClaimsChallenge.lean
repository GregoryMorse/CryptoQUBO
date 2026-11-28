module
public import Std
public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Linarith
import Lean.Meta.Tactic.AuxLemma
import Lean.Elab.Command
public import Mathlib.Tactic.FinCases
public import Mathlib.Tactic.Ring
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Data.List.FinRange
public import Mathlib.Algebra.Order.BigOperators.Group.List
@[expose] public section
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
set_option linter.auxLemma false
namespace CryptoQUBO
def bit (b : Bool) : Int := if b then 1 else 0
abbrev Assignment (n : Nat) := Fin n → Bool
structure Quadratic (n : Nat) where
 constant : Int
 linear : Fin n → Int
 pair : Fin n → Fin n → Int
def quadZero (n : Nat) : Quadratic n := ⟨0, fun _ => 0, fun _ _ => 0⟩
def quadAdd {n : Nat} (a b : Quadratic n) : Quadratic n := ⟨a.constant + b.constant, fun i => a.linear i + b.linear i, fun i j => a.pair i j + b.pair i j⟩
def quadConstant (n : Nat) (value : Int) : Quadratic n := ⟨value, fun _ => 0, fun _ _ => 0⟩
def quadLinear {n : Nat} (value : Int) (i : Fin n) : Quadratic n := ⟨0, fun j => if j = i then value else 0, fun _ _ => 0⟩
def quadPair {n : Nat} (value : Int) (i j : Fin n) : Quadratic n := ⟨0, fun _ => 0, fun u v => if u = i ∧ v = j then value else 0⟩
inductive QTerm (n : Nat) where
 | constant (value : Int)
 | linear (value : Int) (i : Fin n)
 | product (value : Int) (i j : Fin n)
deriving Repr
def termEval {n : Nat} (x : Assignment n) : QTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)
  | .product value i j => value * bit (x i) * bit (x j)
def termCompile {n : Nat} : QTerm n → Quadratic n | .constant value => quadConstant n value | .linear value i => quadLinear value i | .product value i j => if i = j then quadLinear value i else if i.val < j.val then quadPair value i j else quadPair value j i
def termsCompile {n : Nat} : List (QTerm n) → Quadratic n | [] => quadZero n | t :: ts => quadAdd (termCompile t) (termsCompile ts)
inductive LTerm (n : Nat) where
 | constant (value : Int)
 | linear (value : Int) (i : Fin n)
deriving Repr
abbrev Affine (n : Nat) := List (LTerm n)
def linearTermEval {n : Nat} (x : Assignment n) : LTerm n → Int
  | .constant value => value
  | .linear value i => value * bit (x i)
def linearTermScale {n : Nat} (scale : Int) : LTerm n → LTerm n | .constant value => .constant (scale * value) | .linear value i => .linear (scale * value) i
def affineScale {n : Nat} (scale : Int) (a : Affine n) : Affine n := a.map (linearTermScale scale)
def multiplyLinearTerms {n : Nat} : LTerm n → LTerm n → QTerm n | .constant a, .constant b => .constant (a * b) | .constant a, .linear b j => .linear (a * b) j | .linear a i, .constant b => .linear (a * b) i | .linear a i, .linear b j => .product (a * b) i j
def affineProduct {n : Nat} : Affine n → Affine n → List (QTerm n) | [], _ => [] | a :: ts, b => b.map (multiplyLinearTerms a) ++ affineProduct ts b
def affineProductQubo {n : Nat} (a b : Affine n) : Quadratic n := termsCompile (affineProduct a b)
def affineDifference {n : Nat} (a b : Affine n) : Affine n := a ++ affineScale (-1) b
abbrev registerWidth (cap : Nat) : Nat := if cap = 0 then 0 else cap.log2 + 1
def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total | 0, _ => [] | arity + 1, embed => .linear 1 (embed 0) :: populationAffine arity (fun i => embed i.succ)
def binaryAffine {total : Nat} : (width : Nat) → (Fin width → Fin total) → Affine total | 0, _ => [] | width + 1, embed => .linear 1 (embed 0) :: affineScale 2 (binaryAffine width (fun i => embed i.succ))
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
section
attribute [local instance 2000] instPowNat
theorem boundedAffine._proof_3 (cap : Nat) (i : Fin (cap+1).log2) :
    i.val+1 < registerWidth (cap+1) := by simp [registerWidth]
theorem boundedAffine._proof_4 (cap : Nat) :
    0 < registerWidth (cap+1) := by simp [registerWidth]
def boundedAffine {total : Nat} :
    (cap : Nat) → (Fin (registerWidth cap) → Fin total) → Affine total
  | 0, _ => []
  | cap + 1, embed =>
    binaryAffine (cap + 1).log2
      (fun i => embed ⟨i.val + 1, boundedAffine._proof_3 cap i⟩) ++
    [.linear ((cap + 2 - 2 ^ (cap + 1).log2 : Nat) : Int)
      (embed ⟨0, boundedAffine._proof_4 cap⟩)]
end
def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
 ⟨i.val, by omega⟩
def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
 ⟨arity + i.val, by omega⟩
def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) : Assignment (arity + aux) := fun i =>
 if h : i.val < arity then x ⟨i.val, h⟩ else
   s ⟨i.val - arity, by have hi := i.isLt; omega⟩
def parityBitsQubo (arity cap : Nat) (offset : Int) : Quadratic (arity + registerWidth cap) :=
 let p := populationAffine arity (inputIndex arity (registerWidth cap)); let t := [LTerm.constant offset] ++ affineScale 2 (boundedAffine cap (auxIndex arity (registerWidth cap))); let d := affineDifference p t
 affineProductQubo d d
-- The canonical scaling operation uses the case splitter shared with reindexing.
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
def scaleTerm {n : Nat} (weight : Int) : QTerm n → QTerm n :=
  fun x => reindexTerm.match_1 (fun _ => QTerm n) x
    (fun v => .constant (weight * v))
    (fun v i => .linear (weight * v) i)
    (fun v i j => .product (weight * v) i j)
def reindexTerms {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) : List (QTerm m) := ts.map (reindexTerm index)
def scaleTerms {n : Nat} (weight : Int) (ts : List (QTerm n)) : List (QTerm n) := ts.map (scaleTerm weight)
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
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
def complementTerms {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) : List (QTerm n) := ts.flatMap (complementTerm flip)
def quadraticTermList {n : Nat} (q : Quadratic n) : List (QTerm n) := [.constant q.constant] ++ (List.ofFn (fun i : Fin n => QTerm.linear (q.linear i) i)) ++ (List.ofFn (fun i : Fin n => i)).flatMap (fun i => List.ofFn (fun j : Fin n => QTerm.product (if i.val < j.val then q.pair i j else 0) i j))
def flipInputQubo (n m : Nat) (flags : Assignment n) (q : Quadratic (n+m)) : Quadratic (n+m) := termsCompile (complementTerms (joinAssignment flags (fun _ => false : Assignment m)) (quadraticTermList q))
def familyLeftWires (n m k : Nat) : Fin (n+m) → Fin (n+(m+k)) :=
 fun i => ⟨i.val,by have hi := i.isLt; omega⟩
def familyTailWires (n m k : Nat) : Fin (n+k) → Fin (n+(m+k)) :=
 fun i => if h : i.val < n then ⟨i.val,by omega⟩ else
   ⟨i.val+m,by have hi := i.isLt; omega⟩
def reassociatePrimaryWires (n k m : Nat) : Fin ((n+k)+m) → Fin (n+(k+m)) :=
 fun i => ⟨i.val,by have hi := i.isLt; omega⟩
def existentialPrimaryQubo (n k m : Nat) (q : Quadratic ((n+k)+m)) : Quadratic (n+(k+m)) := termsCompile (reindexTerms (reassociatePrimaryWires n k m) (quadraticTermList q))
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def pullbackPrimaryWires (n k m : Nat) (w : Fin k → Fin n) :
    Fin (k+m) → Fin (n+m) :=
  fun i => if h : i.val < k then inputIndex n m (w ⟨i.val,h⟩)
    else auxIndex n m ⟨i.val-k,by have hi := i.isLt; omega⟩
def pullbackPrimaryQubo (n k m : Nat) (w : Fin k → Fin n) (q : Quadratic (k+m)) : Quadratic (n+m) := termsCompile (reindexTerms (pullbackPrimaryWires n k m w) (quadraticTermList q))
def PolynomialConstraint (n : Nat) := (a : Nat) × Quadratic (n+a)
def PolynomialConstraint.auxiliaryCount {n : Nat} (c : PolynomialConstraint n) : Nat := c.1
def PolynomialConstraint.qubo {n : Nat} (c : PolynomialConstraint n) : Quadratic (n+c.auxiliaryCount) := c.2
def polynomialFamilyAuxiliaryCount {n : Nat} : List (PolynomialConstraint n) → Nat | [] => 0 | c::cs => c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs
def polynomialFamilyTerms {n : Nat} : (cs : List (PolynomialConstraint n)) → List (QTerm (n+polynomialFamilyAuxiliaryCount cs)) | [] => [] | c::cs => reindexTerms (familyLeftWires n c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs)) (quadraticTermList c.qubo) ++ reindexTerms (familyTailWires n c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs)) (polynomialFamilyTerms cs)
def polynomialFamilyQubo {n : Nat} (cs : List (PolynomialConstraint n)) : Quadratic (n+polynomialFamilyAuxiliaryCount cs) := termsCompile (polynomialFamilyTerms cs)
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
theorem publishedGF4Terms._proof_1 : @NeZero Nat Zero.ofOfNat0 (7+1) := ⟨by decide⟩
local macro "gf4Wire" "[" i:num "]" : term =>
  `(@OfNat.ofNat (Fin 8) (nat_lit $i) (@Fin.instOfNat 8 publishedGF4Terms._proof_1 (nat_lit $i)))
def currentGF4Terms : List (QTerm 8) := [ .linear 4 gf4Wire[0], .product (-4) gf4Wire[0] gf4Wire[1], .product (-3) gf4Wire[0] gf4Wire[3], .product (-4) gf4Wire[0] gf4Wire[4], .product 6 gf4Wire[0] gf4Wire[5], .product 8 gf4Wire[0] gf4Wire[6], .product (-15) gf4Wire[0] gf4Wire[7], .product 1 gf4Wire[1] gf4Wire[2], .product 4 gf4Wire[1] gf4Wire[3], .product 2 gf4Wire[1] gf4Wire[4], .product (-7) gf4Wire[1] gf4Wire[5], .product (-7) gf4Wire[1] gf4Wire[6], .product 13 gf4Wire[1] gf4Wire[7], .product (-2) gf4Wire[2] gf4Wire[4], .product (-10) gf4Wire[2] gf4Wire[5], .product 11 gf4Wire[2] gf4Wire[6], .product 5 gf4Wire[2] gf4Wire[7], .product 2 gf4Wire[3] gf4Wire[4], .product (-5) gf4Wire[3] gf4Wire[5], .product (-7) gf4Wire[3] gf4Wire[6], .product 9 gf4Wire[3] gf4Wire[7], .linear 3 gf4Wire[4], .product (-4) gf4Wire[4] gf4Wire[5], .product (-8) gf4Wire[4] gf4Wire[6], .product 10 gf4Wire[4] gf4Wire[7], .linear 17 gf4Wire[5], .product (-18) gf4Wire[5] gf4Wire[7], .linear 11 gf4Wire[6], .product (-17) gf4Wire[6] gf4Wire[7], .linear 11 gf4Wire[7] ]
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
theorem publishedGF16Terms._proof_1 : @NeZero Nat Zero.ofOfNat0 (8+1) := ⟨by decide⟩
local macro "gf16Wire" "[" i:num "]" : term =>
  `(@OfNat.ofNat (Fin 9) (nat_lit $i) (@Fin.instOfNat 9 publishedGF16Terms._proof_1 (nat_lit $i)))
def currentGF16Terms : List (QTerm 9) := [ .constant 10, .linear (-3) gf16Wire[0], .product 35 gf16Wire[0] gf16Wire[1], .product (-26) gf16Wire[0] gf16Wire[2], .product (-22) gf16Wire[0] gf16Wire[3], .product 38 gf16Wire[0] gf16Wire[4], .product 8 gf16Wire[0] gf16Wire[5], .product (-38) gf16Wire[0] gf16Wire[6], .product (-3) gf16Wire[0] gf16Wire[7], .product 38 gf16Wire[0] gf16Wire[8], .linear (-9) gf16Wire[1], .product (-12) gf16Wire[1] gf16Wire[2], .product (-14) gf16Wire[1] gf16Wire[3], .product 21 gf16Wire[1] gf16Wire[4], .product 3 gf16Wire[1] gf16Wire[5], .product (-27) gf16Wire[1] gf16Wire[6], .product 2 gf16Wire[1] gf16Wire[7], .product 38 gf16Wire[1] gf16Wire[8], .linear 36 gf16Wire[2], .product 17 gf16Wire[2] gf16Wire[3], .product (-38) gf16Wire[2] gf16Wire[4], .product (-17) gf16Wire[2] gf16Wire[5], .product 16 gf16Wire[2] gf16Wire[6], .product (-16) gf16Wire[2] gf16Wire[8], .linear 35 gf16Wire[3], .product (-31) gf16Wire[3] gf16Wire[4], .product (-7) gf16Wire[3] gf16Wire[5], .product 9 gf16Wire[3] gf16Wire[6], .product (-6) gf16Wire[3] gf16Wire[7], .product (-34) gf16Wire[3] gf16Wire[8], .linear (-7) gf16Wire[4], .product 19 gf16Wire[4] gf16Wire[5], .product (-19) gf16Wire[4] gf16Wire[6], .product 3 gf16Wire[4] gf16Wire[7], .product 38 gf16Wire[4] gf16Wire[8], .linear (-3) gf16Wire[5], .product (-5) gf16Wire[5] gf16Wire[6], .product 1 gf16Wire[5] gf16Wire[7], .product 9 gf16Wire[5] gf16Wire[8], .linear 32 gf16Wire[6], .product 5 gf16Wire[6] gf16Wire[7], .product 38 gf16Wire[6] gf16Wire[8], .linear (-3) gf16Wire[7], .product 38 gf16Wire[7] gf16Wire[8], .linear (-10) gf16Wire[8] ]
def orOutputFlags (k : Nat) : Assignment (k+1) := Fin.cases true (fun _ => false)
abbrev xorOutputAuxiliaryCount (k : Nat) := registerWidth (k/2)
def xorOutputQubo (k : Nat) : Quadratic ((k+1)+xorOutputAuxiliaryCount k) := flipInputQubo (k+1) (xorOutputAuxiliaryCount k) (orOutputFlags k) (parityBitsQubo (k+1) (k/2) 1)
def aesColumnRow (i : Fin 32) : Fin 4 := ⟨i.val/8,by have hi := i.isLt; omega⟩
def aesColumnBit (i : Fin 32) : Fin 8 := ⟨i.val%8,Nat.mod_lt _ (by decide)⟩
def xagDominanceWeight (bound : Nat) : Int := (bound/2+1 : Nat)
def xagSupportAffine {n : Nat} (support : List (Fin n)) : Affine n := support.map (fun i => LTerm.linear 1 i)
structure XagMaterializedFactor (n : Nat) where
 support : List (Fin n)
 constant : Bool
 quotient : Fin (registerWidth (support.length/2)) → Fin n
def xagFactorAffine {n : Nat} (f : XagMaterializedFactor n) : Affine n := if f.constant then [.constant 1] ++ affineScale (-1) (xagSupportAffine f.support) ++ affineScale 2 (binaryAffine (registerWidth (f.support.length/2)) f.quotient) else xagSupportAffine f.support ++ affineScale (-2) (binaryAffine (registerWidth (f.support.length/2)) f.quotient)
def aesShiftColumnIndex (c r : Fin 4) : Fin 4 :=
 ⟨(c.val+r.val)%4,Nat.mod_lt _ (by decide)⟩
inductive AesKeySize where
 | aes128
 | aes192
 | aes256
deriving DecidableEq, Repr
def aesKeyWords : AesKeySize → Nat | .aes128 => 4 | .aes192 => 6 | .aes256 => 8
def aesRoundCount : AesKeySize → Nat | .aes128 => 10 | .aes192 => 12 | .aes256 => 14
def aesExpandedWordCount (size : AesKeySize) : Nat := 4*(aesRoundCount size+1)
theorem aes_round_key_index_bound (size : AesKeySize) (round : Fin (aesRoundCount size+1)) (c : Fin 4) : 4*round.val+c.val<aesExpandedWordCount size := by have hr := round.isLt; have hc := c.isLt; unfold aesExpandedWordCount; omega
def aesRectBitIndex {n : Nat} (column : Fin n) (row : Fin 4) (bit : Fin 8) : Fin (32*n) :=
 ⟨32*column.val+8*row.val+bit.val,by
   have hc := column.isLt; have hr := row.isLt; have hb := bit.isLt; omega⟩
def aesRectColumn {n : Nat} (i : Fin (32*n)) : Fin n :=
 ⟨i.val/32,by have hi := i.isLt; omega⟩
def aesRectRow {n : Nat} (i : Fin (32*n)) : Fin 4 :=
 ⟨(i.val%32)/8,by have hm := Nat.mod_lt i.val (by decide : 0<32); omega⟩
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesRectBit {n : Nat} (i : Fin (32*n)) : Fin 8 :=
  ⟨i.val%8,Nat.mod_lt _ (by decide)⟩
def aesSourceByteReverse (r : Fin 4) : Fin 4 :=
 ⟨3-r.val,by have h := r.isLt; omega⟩
def aesSourceStoredIndex (slot : Fin 4) (bit : Fin 8) : Fin 32 :=
 ⟨8*slot.val+bit.val,by
   have hs := slot.isLt; have hb := bit.isLt; omega⟩
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesSourceStoredSlot (i : Fin 32) : Fin 4 :=
  ⟨i.val/8,by have hi := i.isLt; omega⟩
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesSourceStoredBit (i : Fin 32) : Fin 8 :=
  ⟨i.val%8,Nat.mod_lt _ (by decide)⟩
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesSourceRotSubSlot (slot : Fin 4) : Fin 4 :=
  ⟨(slot.val+3)%4,Nat.mod_lt _ (by decide)⟩
def aesSourceRoundConstantBits (j : Fin 10) : Assignment 32 :=
 fun i => (match j.val with
   | 0 => 16777216 | 1 => 33554432 | 2 => 67108864 | 3 => 134217728
   | 4 => 268435456 | 5 => 536870912 | 6 => 1073741824 | 7 => 2147483648
   | 8 => 452984832 | _ => 905969664 : Nat).testBit i.val
def quboBlockAuxIndex {m a : Nat} (block : Fin m) (i : Fin a) : Fin (a*m) :=
 ⟨a*block.val+i.val,by
   have hi := i.isLt; have hb := Nat.mul_le_mul_left a (show block.val+1≤m by have h := block.isLt; omega)
   simp only [Nat.mul_add,Nat.mul_one] at hb; omega⟩
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def quboBlockWires {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (block : Fin m) : Fin (k+a) → Fin (n+a*m) :=
  fun i => if hi : i.val<k then inputIndex n (a*m) (wire block ⟨i.val,hi⟩)
    else auxIndex n (a*m) (quboBlockAuxIndex block
      ⟨i.val-k,by have hib := i.isLt; omega⟩)
def quboBlockTerms {n m k a : Nat} (wire : Fin m → Fin k → Fin n) (q : Fin m → Quadratic (k+a)) : List (QTerm (n+a*m)) := (List.finRange m).flatMap (fun block => reindexTerms (quboBlockWires wire block) (quadraticTermList (q block)))
def quboBlockQubo {n m k a : Nat} (wire : Fin m → Fin k → Fin n) (q : Fin m → Quadratic (k+a)) : Quadratic (n+a*m) := termsCompile (quboBlockTerms wire q)
def aesSboxLayerColumn (byte : Fin 16) : Fin 4 :=
 ⟨byte.val/4,by have h := byte.isLt; omega⟩
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesSboxLayerRow (byte : Fin 16) : Fin 4 :=
  ⟨byte.val%4,Nat.mod_lt _ (by decide)⟩
def aesSboxLayerWires (byte : Fin 16) : Fin 16 → Fin 256 :=
 fun i => if hi : i.val<8 then inputIndex 128 128
   (aesRectBitIndex (aesSboxLayerColumn byte) (aesSboxLayerRow byte) ⟨7-i.val,by omega⟩)
 else auxIndex 128 128
   (aesRectBitIndex (aesSboxLayerColumn byte) (aesSboxLayerRow byte) ⟨15-i.val,by have h := i.isLt; omega⟩)
def aesSboxLayerQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (256+a*16) := quboBlockQubo aesSboxLayerWires (fun _ : Fin 16 => q)
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesWordSboxWires (slot : Fin 4) : Fin 16 → Fin 64 :=
  fun i => if hi : i.val<8 then inputIndex 32 32
    (aesSourceStoredIndex slot ⟨7-i.val,by omega⟩)
  else auxIndex 32 32
    (aesSourceStoredIndex slot ⟨15-i.val,by have h := i.isLt; omega⟩)
def aesWordSboxQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (64+a*4) := quboBlockQubo aesWordSboxWires (fun _ : Fin 4 => q)
def quboRowWires {n m k : Nat} (lookup : Fin m → Fin k → Fin n) (row : Fin m) : Fin (k+1) → Fin (n+m) := Fin.cases (auxIndex n m row) (fun j => inputIndex n m (lookup row j))
def quboRowQubo {n m k : Nat} (lookup : Fin m → Fin k → Fin n) : Quadratic ((n+m)+xorOutputAuxiliaryCount k*m) := quboBlockQubo (quboRowWires lookup) (fun _ : Fin m => xorOutputQubo k)
def aesWordXorRowInput (row : Fin 32) (j : Fin 2) : Fin 64 := if j.val=0 then inputIndex 32 32 row else auxIndex 32 32 row
def aesWordXorQubo : Quadratic 128 := quboRowQubo aesWordXorRowInput
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def quboLiftWires {n k a : Nat} (wire : Fin k → Fin n) :
    Fin (k+a) → Fin (n+a) :=
  fun i => if hi : i.val<k then inputIndex n a (wire ⟨i.val,hi⟩)
    else auxIndex n a ⟨i.val-k,by have h := i.isLt; omega⟩
def quboLiftQubo {n k a : Nat} (wire : Fin k → Fin n) (q : Quadratic (k+a)) : Quadratic (n+a) := termsCompile (reindexTerms (quboLiftWires wire) (quadraticTermList q))
def quboSharedPair {n a b : Nat} (p : Quadratic (n+a)) (q : Quadratic (n+b)) : Quadratic (n+(a+b)) := termsCompile (reindexTerms (familyLeftWires n a b) (quadraticTermList p) ++ reindexTerms (familyTailWires n a b) (quadraticTermList q))
def aesSourceRotWordBitIndex (i : Fin 32) : Fin 32 := aesSourceStoredIndex (aesSourceRotSubSlot (aesSourceStoredSlot i)) (aesSourceStoredBit i)
def aesRotWordSboxWires (i : Fin 64) : Fin 64 := if hi : i.val<32 then inputIndex 32 32 (aesSourceRotWordBitIndex ⟨i.val,hi⟩) else i
def aesRotWordSboxQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (64+a*4) := quboLiftQubo (a:=a*4) aesRotWordSboxWires (aesWordSboxQubo q)
def aesWordOutputFlipFlags (c : Assignment 32) : Assignment 64 := joinAssignment (fun _ => false : Assignment 32) c
def aesWordOutputFlipQubo {a : Nat} (q : Quadratic (64+a)) (c : Assignment 32) : Quadratic (64+a) := flipInputQubo 64 a (aesWordOutputFlipFlags c) q
def aesRotSubConstantQubo {a : Nat} (q : Quadratic (16+a)) (c : Assignment 32) : Quadratic (64+a*4) := aesWordOutputFlipQubo (aesRotWordSboxQubo q) c
def aesKeyWordTempWires : Fin 64 → Fin 128 :=
 fun i => if hi : i.val<32 then
   inputIndex 96 32 (inputIndex 64 32 (inputIndex 32 32 ⟨i.val,hi⟩))
 else auxIndex 96 32 ⟨i.val-32,by have h := i.isLt; omega⟩
def aesKeyWordXorWires : Fin 96 → Fin 128 :=
 fun i => if hi : i.val<32 then
   inputIndex 96 32 (inputIndex 64 32 (auxIndex 32 32 ⟨i.val,hi⟩))
 else if hj : i.val<64 then auxIndex 96 32 ⟨i.val-32,by omega⟩
 else inputIndex 96 32 (auxIndex 64 32 ⟨i.val-64,by have h := i.isLt; omega⟩)
def aesKeyWordCoreQubo {a : Nat} (q : Quadratic (64+a)) : Quadratic (128+(a+32)) := quboSharedPair (quboLiftQubo (n:=128) (k:=64) (a:=a) aesKeyWordTempWires q) (quboLiftQubo (n:=128) (k:=96) (a:=32) aesKeyWordXorWires aesWordXorQubo)
def aesKeyWordFlatQubo {a : Nat} (q : Quadratic (64+a)) : Quadratic (96+(32+(a+32))) := existentialPrimaryQubo 96 32 (a+32) (aesKeyWordCoreQubo q)
def aesSourceRoundConstantAt (j : Nat) : Assignment 32 :=
 if h : 0<j ∧ j≤10 then aesSourceRoundConstantBits ⟨j-1,by omega⟩
 else fun _ => false
def aesSubWordWriteQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (96+(32+(a*4+32))) := aesKeyWordFlatQubo (aesWordSboxQubo q)
def aesRotRconWordWriteQubo {a : Nat} (q : Quadratic (16+a)) (c : Assignment 32) : Quadratic (96+(32+(a*4+32))) := aesKeyWordFlatQubo (aesRotSubConstantQubo q c)
-- Keep the module-local case splitter used by the original definition.
abbrev aesSourceKeyGroupCount.match_1.{u_1} : (motive : AesKeySize → Sort u_1) →
    (x : AesKeySize) → (Unit → motive .aes128) →
    (Unit → motive .aes192) → (Unit → motive .aes256) → motive x :=
  fun motive x h128 h192 h256 =>
    @AesKeySize.casesOn.{u_1} (fun x => motive x) x
      (h128 ()) (h192 ()) (h256 ())
def aesSourceKeyGroupCount : AesKeySize → Nat :=
  fun x => aesSourceKeyGroupCount.match_1 (fun _ => Nat) x
    (fun _ => 10) (fun _ => 8) (fun _ => 7)
def aesSourceKeyGroupWidth (size : AesKeySize) (group : Fin (aesSourceKeyGroupCount size)) : Nat :=
 match size with
 | .aes128 => 4
 | .aes192 => if group.val=7 then 4 else 6
 | .aes256 => if group.val=6 then 4 else 8
abbrev AesSourceKeyGroupEntry (size : AesKeySize) := Sigma (fun group : Fin (aesSourceKeyGroupCount size) => Fin (aesSourceKeyGroupWidth size group))
def aesSourceKeyGroupIndex (size : AesKeySize) (entry : AesSourceKeyGroupEntry size) : Nat := aesKeyWords size*(entry.1.val+1)+entry.2.val
theorem aes_source_key_group_index_bounds (size : AesKeySize) : ∀ entry : AesSourceKeyGroupEntry size, aesKeyWords size≤aesSourceKeyGroupIndex size entry ∧ aesSourceKeyGroupIndex size entry<aesExpandedWordCount size := by
 intro entry
 cases entry with
 | mk group offset =>
   cases size <;> revert group offset <;> decide +kernel
def aesSourceKeyGroupedProgram (size : AesKeySize) : List (AesSourceKeyGroupEntry size) := (List.finRange (aesSourceKeyGroupCount size)).flatMap (fun group => (List.finRange (aesSourceKeyGroupWidth size group)).map (fun offset => ⟨group,offset⟩))
def aesKeyTraceIndex (size : AesKeySize) (word : Nat) (hw : word<aesExpandedWordCount size) (bit : Fin 32) : Fin (aesExpandedWordCount size*32) :=
 ⟨word*32+bit.val,by have hb := bit.isLt; omega⟩
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesKeyScheduleWordWires (size : AesKeySize) (entry : AesSourceKeyGroupEntry size) :
    Fin 96 → Fin (aesExpandedWordCount size*32) :=
  fun bit =>
    if hb : bit.val<32 then
      aesKeyTraceIndex size (aesSourceKeyGroupIndex size entry-1)
        (by have h := aes_source_key_group_index_bounds size entry; omega) ⟨bit.val,hb⟩
    else if hc : bit.val<64 then
      aesKeyTraceIndex size (aesSourceKeyGroupIndex size entry-aesKeyWords size)
        (by have h := aes_source_key_group_index_bounds size entry; omega)
        ⟨bit.val-32,by omega⟩
    else aesKeyTraceIndex size (aesSourceKeyGroupIndex size entry)
      (aes_source_key_group_index_bounds size entry).2
      ⟨bit.val-64,by have h := bit.isLt; omega⟩
def polynomialConstraintPullback {n k : Nat} (wire : Fin k → Fin n) (c : PolynomialConstraint k) : PolynomialConstraint n := ⟨c.auxiliaryCount,pullbackPrimaryQubo n k c.auxiliaryCount wire c.qubo⟩
def aesKeyGeneratedWordPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) (i : Nat) : PolynomialConstraint 96 := if i%aesKeyWords size=0 then ⟨32+(a*4+32),aesRotRconWordWriteQubo q (aesSourceRoundConstantAt (i/aesKeyWords size))⟩ else if 6<aesKeyWords size ∧ i%aesKeyWords size=4 then ⟨32+(a*4+32),aesSubWordWriteQubo q⟩ else ⟨32,aesWordXorQubo⟩
def aesKeyScheduleWordPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) (entry : AesSourceKeyGroupEntry size) : PolynomialConstraint (aesExpandedWordCount size*32) := polynomialConstraintPullback (aesKeyScheduleWordWires size entry) (aesKeyGeneratedWordPolynomialData q size (aesSourceKeyGroupIndex size entry))
def aesKeySchedulePolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) : List (PolynomialConstraint (aesExpandedWordCount size*32)) := (aesSourceKeyGroupedProgram size).map (aesKeyScheduleWordPolynomialData q size)
def aesRoundStateIndex (slot : Fin 5) (i : Fin 128) : Fin 640 :=
 ⟨128*slot.val+i.val,by have hs := slot.isLt; have hi := i.isLt; omega⟩
def aesShiftRowsBitIndex (i : Fin 128) : Fin 128 := aesRectBitIndex (aesShiftColumnIndex (aesRectColumn (n:=4) i) (aesRectRow (n:=4) i)) (aesRectRow (n:=4) i) (aesRectBit (n:=4) i)
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesMixForwardPaddedRows (row : Fin 32) : List (Fin 32) :=
  ([[7, 8, 15, 16, 24, 0, 0], [0, 7, 8, 9, 15, 17, 25], [1, 9, 10, 18, 26, 0, 0], [2, 7, 10, 11, 15, 19, 27], [3, 7, 11, 12, 15, 20, 28], [4, 12, 13, 21, 29, 0, 0], [5, 13, 14, 22, 30, 0, 0], [6, 14, 15, 23, 31, 0, 0], [0, 15, 16, 23, 24, 0, 0], [1, 8, 15, 16, 17, 23, 25], [2, 9, 17, 18, 26, 0, 0], [3, 10, 15, 18, 19, 23, 27], [4, 11, 15, 19, 20, 23, 28], [5, 12, 20, 21, 29, 0, 0], [6, 13, 21, 22, 30, 0, 0], [7, 14, 22, 23, 31, 0, 0], [0, 8, 23, 24, 31, 0, 0], [1, 9, 16, 23, 24, 25, 31], [2, 10, 17, 25, 26, 0, 0], [3, 11, 18, 23, 26, 27, 31], [4, 12, 19, 23, 27, 28, 31], [5, 13, 20, 28, 29, 0, 0], [6, 14, 21, 29, 30, 0, 0], [7, 15, 22, 30, 31, 0, 0], [0, 7, 8, 16, 31, 0, 0], [0, 1, 7, 9, 17, 24, 31], [1, 2, 10, 18, 25, 0, 0], [2, 3, 7, 11, 19, 26, 31], [3, 4, 7, 12, 20, 27, 31], [4, 5, 13, 21, 28, 0, 0], [5, 6, 14, 22, 29, 0, 0], [6, 7, 15, 23, 30, 0, 0]] : List (List (Fin 32))).getD row.val []
def aesMixInversePaddedRows (row : Fin 32) : List (Fin 32) :=
  ([[5, 6, 7, 8, 13, 15, 16, 21, 22, 24, 29, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 8, 9, 13, 14, 15, 17, 21, 23, 25, 29, 30, 0, 0, 0, 0, 0, 0], [0, 1, 6, 9, 10, 14, 15, 16, 18, 22, 26, 30, 31, 0, 0, 0, 0, 0, 0], [0, 1, 2, 5, 6, 8, 10, 11, 13, 16, 17, 19, 21, 22, 23, 24, 27, 29, 31], [1, 2, 3, 5, 9, 11, 12, 13, 14, 15, 17, 18, 20, 21, 23, 25, 28, 29, 30], [2, 3, 4, 6, 10, 12, 13, 14, 15, 18, 19, 21, 22, 26, 29, 30, 31, 0, 0], [3, 4, 5, 7, 11, 13, 14, 15, 19, 20, 22, 23, 27, 30, 31, 0, 0, 0, 0], [4, 5, 6, 12, 14, 15, 20, 21, 23, 28, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 13, 14, 15, 16, 21, 23, 24, 29, 30, 0, 0, 0, 0, 0, 0, 0, 0], [1, 5, 6, 8, 13, 16, 17, 21, 22, 23, 25, 29, 31, 0, 0, 0, 0, 0, 0], [2, 6, 7, 8, 9, 14, 17, 18, 22, 23, 24, 26, 30, 0, 0, 0, 0, 0, 0], [0, 3, 5, 7, 8, 9, 10, 13, 14, 16, 18, 19, 21, 24, 25, 27, 29, 30, 31], [1, 4, 5, 6, 9, 10, 11, 13, 17, 19, 20, 21, 22, 23, 25, 26, 28, 29, 31], [2, 5, 6, 7, 10, 11, 12, 14, 18, 20, 21, 22, 23, 26, 27, 29, 30, 0, 0], [3, 6, 7, 11, 12, 13, 15, 19, 21, 22, 23, 27, 28, 30, 31, 0, 0, 0, 0], [4, 7, 12, 13, 14, 20, 22, 23, 28, 29, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 6, 8, 13, 21, 22, 23, 24, 29, 31, 0, 0, 0, 0, 0, 0, 0, 0], [1, 5, 7, 9, 13, 14, 16, 21, 24, 25, 29, 30, 31, 0, 0, 0, 0, 0, 0], [0, 2, 6, 10, 14, 15, 16, 17, 22, 25, 26, 30, 31, 0, 0, 0, 0, 0, 0], [0, 1, 3, 5, 6, 7, 8, 11, 13, 15, 16, 17, 18, 21, 22, 24, 26, 27, 29], [1, 2, 4, 5, 7, 9, 12, 13, 14, 17, 18, 19, 21, 25, 27, 28, 29, 30, 31], [2, 3, 5, 6, 10, 13, 14, 15, 18, 19, 20, 22, 26, 28, 29, 30, 31, 0, 0], [3, 4, 6, 7, 11, 14, 15, 19, 20, 21, 23, 27, 29, 30, 31, 0, 0, 0, 0], [4, 5, 7, 12, 15, 20, 21, 22, 28, 30, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 7, 8, 13, 14, 16, 21, 29, 30, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 1, 5, 6, 7, 9, 13, 15, 17, 21, 22, 24, 29, 0, 0, 0, 0, 0, 0], [1, 2, 6, 7, 8, 10, 14, 18, 22, 23, 24, 25, 30, 0, 0, 0, 0, 0, 0], [0, 2, 3, 5, 8, 9, 11, 13, 14, 15, 16, 19, 21, 23, 24, 25, 26, 29, 30], [1, 3, 4, 5, 6, 7, 9, 10, 12, 13, 15, 17, 20, 21, 22, 25, 26, 27, 29], [2, 4, 5, 6, 7, 10, 11, 13, 14, 18, 21, 22, 23, 26, 27, 28, 30, 0, 0], [3, 5, 6, 7, 11, 12, 14, 15, 19, 22, 23, 27, 28, 29, 31, 0, 0, 0, 0], [4, 6, 7, 12, 13, 15, 20, 23, 28, 29, 30, 0, 0, 0, 0, 0, 0, 0, 0]] : List (List (Fin 32))).getD row.val []
def aesMixInversePaddedInput (row : Fin 32) (j : Fin 19) : Fin 32 :=
  (aesMixInversePaddedRows row).getD j.val 0
def aesMixInverseColumnQubo : Quadratic 192 := quboRowQubo aesMixInversePaddedInput
def aesMixLayerBitIndex (column : Fin 4) (i : Fin 32) : Fin 128 := aesRectBitIndex column (aesColumnRow i) (aesColumnBit i)
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesMixLayerWires (column : Fin 4) (i : Fin 64) : Fin 256 :=
  if hi : i.val<32 then inputIndex 128 128
    (aesMixLayerBitIndex column ⟨i.val,hi⟩)
  else auxIndex 128 128
    (aesMixLayerBitIndex column ⟨i.val-32,by have h := i.isLt; omega⟩)
def aesMixLayerQubo {a : Nat} (q : Quadratic (64+a)) : Quadratic (256+a*4) := quboBlockQubo aesMixLayerWires (fun _ : Fin 4 => q)
def aesAddRoundKeyRowInput (row : Fin 128) (j : Fin 2) : Fin 256 := if j.val=0 then inputIndex 128 128 row else auxIndex 128 128 row
def aesAddRoundKeyQubo : Quadratic 512 := quboRowQubo aesAddRoundKeyRowInput
def aesSourceInverseRoundSubWires (i : Fin 256) : Fin 640 :=
 if hi : i.val<128 then aesRoundStateIndex 3 ⟨i.val,hi⟩
 else aesRoundStateIndex 0 ⟨i.val-128,by have h := i.isLt; omega⟩
def aesSourceInverseRoundMixWires (i : Fin 256) : Fin 640 :=
 if hi : i.val<128 then aesRoundStateIndex 4 ⟨i.val,hi⟩
 else aesRoundStateIndex 3 (aesShiftRowsBitIndex ⟨i.val-128,by have h := i.isLt; omega⟩)
def aesSourceInverseRoundAddWires (i : Fin 384) : Fin 640 :=
 if hi : i.val<128 then aesRoundStateIndex 2 ⟨i.val,hi⟩
 else if hk : i.val<256 then aesRoundStateIndex 1 ⟨i.val-128,by omega⟩
 else aesRoundStateIndex 4 ⟨i.val-256,by have h := i.isLt; omega⟩
def aesSourceInverseRoundMixLift : Quadratic (640+512) := quboLiftQubo (a:=512) aesSourceInverseRoundMixWires (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo)
def aesSourceInverseRoundAddLift : Quadratic (640+128) := quboLiftQubo (a:=128) aesSourceInverseRoundAddWires aesAddRoundKeyQubo
def aesSourceInverseLastRoundSubWires (i : Fin 256) : Fin 512 :=
 if hi : i.val<128 then ⟨384+i.val,by omega⟩
 else ⟨i.val-128,by have h := i.isLt; omega⟩
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesSourceInverseLastRoundAddWires (i : Fin 384) : Fin 512 :=
  if hi : i.val<128 then ⟨256+i.val,by omega⟩
  else if hk : i.val<256 then ⟨i.val,by omega⟩
  else ⟨384+(aesShiftRowsBitIndex ⟨i.val-256,by have h := i.isLt; omega⟩).val,
    by have h := (aesShiftRowsBitIndex ⟨i.val-256,by have h := i.isLt; omega⟩).isLt; omega⟩
def aesSourceInverseLastRoundAddLift : Quadratic (512+128) := quboLiftQubo (a:=128) aesSourceInverseLastRoundAddWires aesAddRoundKeyQubo
def aesKeyScheduleRoundWires (size : AesKeySize) (round : Fin (aesRoundCount size+1)) : Fin 128 → Fin (aesExpandedWordCount size*32) := fun bit => aesKeyTraceIndex size (4*round.val+(aesRectColumn (n:=4) bit).val) (aes_round_key_index_bound size round (aesRectColumn (n:=4) bit)) (aesSourceStoredIndex (aesSourceByteReverse (aesRectRow (n:=4) bit)) (aesRectBit (n:=4) bit))
def aesCipherStateCount (size : AesKeySize) : Nat := aesRoundCount size+2
def aesCipherLogicalCount (size : AesKeySize) : Nat := aesExpandedWordCount size*32+aesCipherStateCount size*128
def aesCipherStateIndex (size : AesKeySize) (slot : Fin (aesCipherStateCount size)) (bit : Fin 128) : Fin (aesCipherStateCount size*128) :=
 ⟨slot.val*128+bit.val,by have hs := slot.isLt; have hb := bit.isLt; omega⟩
def aesCipherRoundInputSlot (size : AesKeySize) (round : Fin (aesRoundCount size+1)) : Fin (aesCipherStateCount size) :=
 ⟨round.val,by have h := round.isLt; unfold aesCipherStateCount; omega⟩
def aesCipherRoundOutputSlot (size : AesKeySize) (round : Fin (aesRoundCount size+1)) : Fin (aesCipherStateCount size) :=
 ⟨round.val+1,by have h := round.isLt; unfold aesCipherStateCount; omega⟩
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesCipherRoundWires (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
    Fin 384 → Fin (aesCipherLogicalCount size) :=
  fun bit =>
    if hi : bit.val<128 then
      auxIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
        (aesCipherStateIndex size (aesCipherRoundInputSlot size round) ⟨bit.val,hi⟩)
    else if hk : bit.val<256 then
      inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
        (aesKeyScheduleRoundWires size round ⟨bit.val-128,by omega⟩)
    else auxIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)
      (aesCipherStateIndex size (aesCipherRoundOutputSlot size round)
        ⟨bit.val-256,by have h := bit.isLt; omega⟩)
abbrev aesCipherExternalCount (size : AesKeySize) : Nat := aesKeyWords size*32+256
abbrev aesCipherIntermediateCount (size : AesKeySize) : Nat := (aesExpandedWordCount size-aesKeyWords size)*32+aesRoundCount size*128
def aesCipherFlatLogicalIndex (size : AesKeySize) (i : Nat) : Nat := if i<aesExpandedWordCount size*32 then if i<aesKeyWords size*32 then i else aesCipherExternalCount size+(i-aesKeyWords size*32) else if i-aesExpandedWordCount size*32<128 then aesKeyWords size*32+(i-aesExpandedWordCount size*32) else if (aesRoundCount size+1)*128≤i-aesExpandedWordCount size*32 then aesKeyWords size*32+128+(i-aesExpandedWordCount size*32-(aesRoundCount size+1)*128) else aesCipherExternalCount size+(aesExpandedWordCount size-aesKeyWords size)*32+ (i-aesExpandedWordCount size*32-128)
theorem aes_cipher_flat_logical_index_bound (size : AesKeySize) (i : Nat) (hi : i<aesCipherLogicalCount size) : aesCipherFlatLogicalIndex size i<aesCipherExternalCount size+aesCipherIntermediateCount size := by
 unfold aesCipherFlatLogicalIndex
 cases size with
 | aes128 =>
   have hK : aesExpandedWordCount .aes128*32=1408 := rfl; have hN : aesKeyWords .aes128*32=128 := rfl; have hL : (aesRoundCount .aes128+1)*128=1408 := rfl; have hV : aesCipherLogicalCount .aes128=2944 := rfl; have hE : aesCipherExternalCount .aes128=384 := rfl; have hG : (aesExpandedWordCount .aes128-aesKeyWords .aes128)*32=1280 := rfl; have hI : aesCipherIntermediateCount .aes128=2560 := rfl; simp only [hK,hN,hL,hV,hE,hG,hI] at *
   repeat (first | omega | split)
 | aes192 =>
   have hK : aesExpandedWordCount .aes192*32=1664 := rfl; have hN : aesKeyWords .aes192*32=192 := rfl; have hL : (aesRoundCount .aes192+1)*128=1664 := rfl; have hV : aesCipherLogicalCount .aes192=3456 := rfl; have hE : aesCipherExternalCount .aes192=448 := rfl; have hG : (aesExpandedWordCount .aes192-aesKeyWords .aes192)*32=1472 := rfl; have hI : aesCipherIntermediateCount .aes192=3008 := rfl; simp only [hK,hN,hL,hV,hE,hG,hI] at *
   repeat (first | omega | split)
 | aes256 =>
   have hK : aesExpandedWordCount .aes256*32=1920 := rfl; have hN : aesKeyWords .aes256*32=256 := rfl; have hL : (aesRoundCount .aes256+1)*128=1920 := rfl; have hV : aesCipherLogicalCount .aes256=3968 := rfl; have hE : aesCipherExternalCount .aes256=512 := rfl; have hG : (aesExpandedWordCount .aes256-aesKeyWords .aes256)*32=1664 := rfl; have hI : aesCipherIntermediateCount .aes256=3456 := rfl; simp only [hK,hN,hL,hV,hE,hG,hI] at *
   repeat (first | omega | split)
def aesCipherFlatLogicalWires (size : AesKeySize) : Fin (aesCipherLogicalCount size) → Fin (aesCipherExternalCount size+aesCipherIntermediateCount size) := fun i => ⟨aesCipherFlatLogicalIndex size i.val,aes_cipher_flat_logical_index_bound size i.val i.isLt⟩
def aesInverseNormalLogicalPolynomial {a : Nat} (q : Quadratic (16+a)) : Quadratic (640+((a*16+512)+128)) := quboSharedPair (n:=640) (a:=a*16+512) (b:=128) (quboSharedPair (n:=640) (a:=a*16) (b:=512) (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q)) aesSourceInverseRoundMixLift) aesSourceInverseRoundAddLift
def aesInverseLastLogicalPolynomial {a : Nat} (q : Quadratic (16+a)) : Quadratic (512+(a*16+128)) := quboSharedPair (n:=512) (a:=a*16) (b:=128) (quboLiftQubo (a:=a*16) aesSourceInverseLastRoundSubWires (aesSboxLayerQubo q)) aesSourceInverseLastRoundAddLift
def aesInverseNormalPolynomial {a : Nat} (q : Quadratic (16+a)) : Quadratic (384+(256+((a*16+512)+128))) := existentialPrimaryQubo 384 256 ((a*16+512)+128) (aesInverseNormalLogicalPolynomial q)
def aesInverseLastPolynomial {a : Nat} (q : Quadratic (16+a)) : Quadratic (384+(128+(a*16+128))) := existentialPrimaryQubo 384 128 (a*16+128) (aesInverseLastLogicalPolynomial q)
def aesInverseRoundLocalPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) (round : Fin (aesRoundCount size+1)) : PolynomialConstraint 384 := if round.val=0 then ⟨128,aesAddRoundKeyQubo⟩ else if round.val=aesRoundCount size then ⟨128+(a*16+128),aesInverseLastPolynomial q⟩ else ⟨256+((a*16+512)+128),aesInverseNormalPolynomial q⟩
def aesInverseRoundPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) (round : Fin (aesRoundCount size+1)) : PolynomialConstraint (aesCipherLogicalCount size) := polynomialConstraintPullback (aesCipherRoundWires size round) (aesInverseRoundLocalPolynomialData q size round)
def aesInverseRoundsPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) : List (PolynomialConstraint (aesCipherLogicalCount size)) := List.ofFn (aesInverseRoundPolynomialData q size)
def aesCipherKeyPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) : List (PolynomialConstraint (aesCipherLogicalCount size)) := (aesKeySchedulePolynomialData q size).map (polynomialConstraintPullback (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)))
def aesInverseCipherPolynomialData {a b : Nat} (key : Quadratic (16+a)) (byte : Quadratic (16+b)) (size : AesKeySize) : List (PolynomialConstraint (aesCipherLogicalCount size)) := aesCipherKeyPolynomialData key size ++ aesInverseRoundsPolynomialData byte size
def aesInverseCipherPolynomialFlatQubo {a b : Nat} (key : Quadratic (16+a)) (byte : Quadratic (16+b)) (size : AesKeySize) : Quadratic (aesCipherExternalCount size+(aesCipherIntermediateCount size+ polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size))) := existentialPrimaryQubo (aesCipherExternalCount size) (aesCipherIntermediateCount size) (polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size)) (pullbackPrimaryQubo (aesCipherExternalCount size+aesCipherIntermediateCount size) (aesCipherLogicalCount size) (polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size)) (aesCipherFlatLogicalWires size) (polynomialFamilyQubo (aesInverseCipherPolynomialData key byte size)))
def xagSquareTerms {n : Nat} (row : Affine n) : List (QTerm n) := affineProduct row row
def xagSquareRowsTerms {n : Nat} : List (Affine n) → List (QTerm n) | [] => [] | row::rows => xagSquareTerms row ++ xagSquareRowsTerms rows
def xagAffineRangeTerms {n : Nat} (row : Affine n) : List (QTerm n) := affineProduct row row ++ affineProduct (affineScale (-1) row) [.constant 1]
def xagAffineRangesTerms {n : Nat} : List (Affine n) → List (QTerm n) | [] => [] | row::rows => xagAffineRangeTerms row ++ xagAffineRangesTerms rows
inductive TowerSourceBlock (n : Nat) where
 | gf4 (wires : Fin 8 → Fin n)
 | gf16 (wires : Fin 9 → Fin n)
 | xor (residual : Affine n)
def towerSourceBlockTerms {n : Nat} : TowerSourceBlock n → List (QTerm n) | .gf4 w => reindexTerms w currentGF4Terms | .gf16 w => reindexTerms w currentGF16Terms | .xor row => xagSquareTerms row
def towerSourceProgramTerms {n : Nat} : List (TowerSourceBlock n) → List (QTerm n) | [] => [] | b::bs => towerSourceBlockTerms b ++ towerSourceProgramTerms bs
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
theorem towerForward4Terms._proof_1 : @NeZero Nat Zero.ofOfNat0 (109+1) := ⟨by decide⟩
local macro "forward4Wire" "[" i:num "]" : term =>
  `(@OfNat.ofNat (Fin 110) (nat_lit $i) (@Fin.instOfNat 110 towerForward4Terms._proof_1 (nat_lit $i)))
def towerForward4Blocks : List (TowerSourceBlock 110) := [
  .xor [.constant (-2), .linear (1) forward4Wire[0], .linear (1) forward4Wire[5], .linear (1) forward4Wire[6], .linear (-1) forward4Wire[83], .linear (2) forward4Wire[16]],
  .xor [.constant (-2), .linear (1) forward4Wire[4], .linear (1) forward4Wire[83], .linear (-1) forward4Wire[109], .linear (2) forward4Wire[17]],
  .xor [.constant (-4), .linear (1) forward4Wire[0], .linear (1) forward4Wire[1], .linear (1) forward4Wire[3], .linear (1) forward4Wire[4], .linear (1) forward4Wire[7], .linear (-1) forward4Wire[107], .linear (2) forward4Wire[28], .linear (2) forward4Wire[39]],
  .xor [.constant (-2), .linear (1) forward4Wire[1], .linear (1) forward4Wire[83], .linear (-1) forward4Wire[94], .linear (2) forward4Wire[50]],
  .xor [.constant (-2), .linear (1) forward4Wire[7], .linear (1) forward4Wire[83], .linear (-1) forward4Wire[72], .linear (2) forward4Wire[61]],
  .xor [.constant (-4), .linear (1) forward4Wire[2], .linear (1) forward4Wire[3], .linear (1) forward4Wire[5], .linear (1) forward4Wire[94], .linear (-1) forward4Wire[71], .linear (2) forward4Wire[67], .linear (2) forward4Wire[68]],
  .xor [.constant (-2), .linear (1) forward4Wire[2], .linear (1) forward4Wire[7], .linear (1) forward4Wire[94], .linear (-1) forward4Wire[74], .linear (2) forward4Wire[69]],
  .gf4 (fun i => ([forward4Wire[71], forward4Wire[83], forward4Wire[72], forward4Wire[94], forward4Wire[103], forward4Wire[105], forward4Wire[70], forward4Wire[18]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward4Wire[0], forward4Wire[107], forward4Wire[109], forward4Wire[74], forward4Wire[80], forward4Wire[81], forward4Wire[19], forward4Wire[20]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .xor [.constant (-2), .linear (1) forward4Wire[74], .linear (1) forward4Wire[94], .linear (-1) forward4Wire[75], .linear (2) forward4Wire[21]],
  .xor [.constant (-2), .linear (1) forward4Wire[72], .linear (1) forward4Wire[109], .linear (-1) forward4Wire[73], .linear (2) forward4Wire[22]],
  .xor [.constant (-2), .linear (1) forward4Wire[83], .linear (1) forward4Wire[107], .linear (-1) forward4Wire[108], .linear (2) forward4Wire[23]],
  .xor [.constant (-2), .linear (1) forward4Wire[0], .linear (1) forward4Wire[71], .linear (-1) forward4Wire[106], .linear (2) forward4Wire[24]],
  .gf4 (fun i => ([forward4Wire[106], forward4Wire[108], forward4Wire[73], forward4Wire[75], forward4Wire[76], forward4Wire[77], forward4Wire[25], forward4Wire[26]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .xor [.constant (-4), .linear (1) forward4Wire[71], .linear (1) forward4Wire[72], .linear (1) forward4Wire[76], .linear (1) forward4Wire[77], .linear (1) forward4Wire[103], .linear (-1) forward4Wire[78], .linear (2) forward4Wire[27], .linear (2) forward4Wire[29]],
  .xor [.constant (-4), .linear (1) forward4Wire[73], .linear (1) forward4Wire[76], .linear (1) forward4Wire[81], .linear (1) forward4Wire[106], .linear (-1) forward4Wire[84], .linear (2) forward4Wire[30], .linear (2) forward4Wire[31]],
  .xor [.constant (-6), .linear (1) forward4Wire[1], .linear (1) forward4Wire[74], .linear (1) forward4Wire[76], .linear (1) forward4Wire[77], .linear (1) forward4Wire[80], .linear (1) forward4Wire[107], .linear (-1) forward4Wire[82], .linear (2) forward4Wire[32], .linear (4) forward4Wire[33]],
  .xor [.constant (-4), .linear (1) forward4Wire[1], .linear (1) forward4Wire[71], .linear (1) forward4Wire[72], .linear (1) forward4Wire[76], .linear (1) forward4Wire[105], .linear (-1) forward4Wire[79], .linear (2) forward4Wire[34], .linear (2) forward4Wire[35]],
  .gf16 (fun i => ([forward4Wire[78], forward4Wire[79], forward4Wire[82], forward4Wire[84], forward4Wire[85], forward4Wire[86], forward4Wire[87], forward4Wire[88], forward4Wire[36]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward4Wire[85], forward4Wire[86], forward4Wire[71], forward4Wire[83], forward4Wire[89], forward4Wire[90], forward4Wire[37], forward4Wire[38]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward4Wire[87], forward4Wire[88], forward4Wire[0], forward4Wire[107], forward4Wire[91], forward4Wire[92], forward4Wire[40], forward4Wire[41]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward4Wire[85], forward4Wire[86], forward4Wire[72], forward4Wire[94], forward4Wire[93], forward4Wire[95], forward4Wire[42], forward4Wire[43]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward4Wire[87], forward4Wire[88], forward4Wire[109], forward4Wire[74], forward4Wire[102], forward4Wire[104], forward4Wire[44], forward4Wire[45]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .xor [.constant (-2), .linear (1) forward4Wire[86], .linear (1) forward4Wire[88], .linear (-1) forward4Wire[97], .linear (2) forward4Wire[46]],
  .xor [.constant (-2), .linear (1) forward4Wire[85], .linear (1) forward4Wire[87], .linear (-1) forward4Wire[96], .linear (2) forward4Wire[47]],
  .gf4 (fun i => ([forward4Wire[96], forward4Wire[97], forward4Wire[73], forward4Wire[75], forward4Wire[98], forward4Wire[99], forward4Wire[48], forward4Wire[49]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward4Wire[96], forward4Wire[97], forward4Wire[106], forward4Wire[108], forward4Wire[100], forward4Wire[101], forward4Wire[51], forward4Wire[52]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .xor [.constant (-4), .linear (1) forward4Wire[90], .linear (1) forward4Wire[98], .linear (1) forward4Wire[100], .linear (1) forward4Wire[104], .linear (-1) forward4Wire[15], .linear (2) forward4Wire[53], .linear (2) forward4Wire[54]],
  .xor [.constant (-3), .linear (1) forward4Wire[90], .linear (1) forward4Wire[92], .linear (1) forward4Wire[15], .linear (1) forward4Wire[14], .linear (2) forward4Wire[55]],
  .xor [.constant (-7), .linear (1) forward4Wire[91], .linear (1) forward4Wire[93], .linear (1) forward4Wire[98], .linear (1) forward4Wire[99], .linear (1) forward4Wire[100], .linear (1) forward4Wire[101], .linear (1) forward4Wire[13], .linear (2) forward4Wire[56], .linear (4) forward4Wire[57]],
  .xor [.constant (-2), .linear (1) forward4Wire[92], .linear (1) forward4Wire[100], .linear (1) forward4Wire[15], .linear (-1) forward4Wire[12], .linear (2) forward4Wire[58]],
  .xor [.constant (-5), .linear (1) forward4Wire[89], .linear (1) forward4Wire[91], .linear (1) forward4Wire[95], .linear (1) forward4Wire[98], .linear (1) forward4Wire[8], .linear (2) forward4Wire[59], .linear (2) forward4Wire[60]],
  .xor [.constant (-4), .linear (1) forward4Wire[90], .linear (1) forward4Wire[91], .linear (1) forward4Wire[8], .linear (1) forward4Wire[101], .linear (-1) forward4Wire[9], .linear (2) forward4Wire[62], .linear (2) forward4Wire[63]],
  .xor [.constant (-2), .linear (1) forward4Wire[89], .linear (1) forward4Wire[91], .linear (1) forward4Wire[12], .linear (-1) forward4Wire[11], .linear (2) forward4Wire[64]],
  .xor [.constant (-5), .linear (1) forward4Wire[98], .linear (1) forward4Wire[99], .linear (1) forward4Wire[102], .linear (1) forward4Wire[13], .linear (1) forward4Wire[15], .linear (1) forward4Wire[10], .linear (2) forward4Wire[65], .linear (2) forward4Wire[66]]
]
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesBytePairReverseWires (i : Fin 16) : Fin 16 :=
  if h : i.val<8 then inputIndex 8 8 ⟨7-i.val,by omega⟩
  else auxIndex 8 8 ⟨15-i.val,by have hi := i.isLt; omega⟩
def aesLsbToMsbQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (16+a) := pullbackPrimaryQubo 16 16 a aesBytePairReverseWires q
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
theorem towerForward0Terms._proof_1 : @NeZero Nat Zero.ofOfNat0 (109+1) := ⟨by decide⟩
local macro "forward0Wire" "[" i:num "]" : term =>
  `(@OfNat.ofNat (Fin 110) (nat_lit $i) (@Fin.instOfNat 110 towerForward0Terms._proof_1 (nat_lit $i)))
def towerForward0Blocks : List (TowerSourceBlock 110) := [
  .xor [.constant (-4), .linear (1) forward0Wire[0], .linear (1) forward0Wire[1], .linear (1) forward0Wire[3], .linear (1) forward0Wire[4], .linear (1) forward0Wire[7], .linear (-1) forward0Wire[74], .linear (2) forward0Wire[16], .linear (2) forward0Wire[17]],
  .xor [.constant (-2), .linear (1) forward0Wire[0], .linear (1) forward0Wire[5], .linear (1) forward0Wire[6], .linear (-1) forward0Wire[94], .linear (2) forward0Wire[28]],
  .xor [.constant (-2), .linear (1) forward0Wire[4], .linear (1) forward0Wire[94], .linear (-1) forward0Wire[106], .linear (2) forward0Wire[39]],
  .xor [.constant (-2), .linear (1) forward0Wire[1], .linear (1) forward0Wire[94], .linear (-1) forward0Wire[83], .linear (2) forward0Wire[50]],
  .xor [.constant (-4), .linear (1) forward0Wire[2], .linear (1) forward0Wire[3], .linear (1) forward0Wire[5], .linear (1) forward0Wire[83], .linear (-1) forward0Wire[72], .linear (2) forward0Wire[61], .linear (2) forward0Wire[67]],
  .xor [.constant (-2), .linear (1) forward0Wire[7], .linear (1) forward0Wire[94], .linear (-1) forward0Wire[71], .linear (2) forward0Wire[68]],
  .xor [.constant (-2), .linear (1) forward0Wire[2], .linear (1) forward0Wire[7], .linear (1) forward0Wire[83], .linear (-1) forward0Wire[108], .linear (2) forward0Wire[69]],
  .gf4 (fun i => ([forward0Wire[71], forward0Wire[83], forward0Wire[72], forward0Wire[94], forward0Wire[103], forward0Wire[105], forward0Wire[70], forward0Wire[18]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward0Wire[106], forward0Wire[108], forward0Wire[0], forward0Wire[74], forward0Wire[80], forward0Wire[81], forward0Wire[19], forward0Wire[20]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .xor [.constant (-2), .linear (1) forward0Wire[74], .linear (1) forward0Wire[94], .linear (-1) forward0Wire[75], .linear (2) forward0Wire[21]],
  .xor [.constant (-2), .linear (1) forward0Wire[0], .linear (1) forward0Wire[72], .linear (-1) forward0Wire[73], .linear (2) forward0Wire[22]],
  .xor [.constant (-2), .linear (1) forward0Wire[83], .linear (1) forward0Wire[108], .linear (-1) forward0Wire[109], .linear (2) forward0Wire[23]],
  .xor [.constant (-2), .linear (1) forward0Wire[71], .linear (1) forward0Wire[106], .linear (-1) forward0Wire[107], .linear (2) forward0Wire[24]],
  .gf4 (fun i => ([forward0Wire[107], forward0Wire[109], forward0Wire[73], forward0Wire[75], forward0Wire[76], forward0Wire[77], forward0Wire[25], forward0Wire[26]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .xor [.constant (-4), .linear (1) forward0Wire[71], .linear (1) forward0Wire[72], .linear (1) forward0Wire[76], .linear (1) forward0Wire[77], .linear (1) forward0Wire[103], .linear (-1) forward0Wire[78], .linear (2) forward0Wire[27], .linear (2) forward0Wire[29]],
  .xor [.constant (-4), .linear (1) forward0Wire[73], .linear (1) forward0Wire[76], .linear (1) forward0Wire[81], .linear (1) forward0Wire[107], .linear (-1) forward0Wire[84], .linear (2) forward0Wire[30], .linear (2) forward0Wire[31]],
  .xor [.constant (-6), .linear (1) forward0Wire[1], .linear (1) forward0Wire[74], .linear (1) forward0Wire[76], .linear (1) forward0Wire[77], .linear (1) forward0Wire[80], .linear (1) forward0Wire[108], .linear (-1) forward0Wire[82], .linear (2) forward0Wire[32], .linear (4) forward0Wire[33]],
  .xor [.constant (-4), .linear (1) forward0Wire[1], .linear (1) forward0Wire[71], .linear (1) forward0Wire[72], .linear (1) forward0Wire[76], .linear (1) forward0Wire[105], .linear (-1) forward0Wire[79], .linear (2) forward0Wire[34], .linear (2) forward0Wire[35]],
  .gf16 (fun i => ([forward0Wire[78], forward0Wire[79], forward0Wire[82], forward0Wire[84], forward0Wire[85], forward0Wire[86], forward0Wire[87], forward0Wire[88], forward0Wire[36]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward0Wire[85], forward0Wire[86], forward0Wire[71], forward0Wire[83], forward0Wire[89], forward0Wire[90], forward0Wire[37], forward0Wire[38]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward0Wire[85], forward0Wire[86], forward0Wire[72], forward0Wire[94], forward0Wire[96], forward0Wire[97], forward0Wire[40], forward0Wire[41]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward0Wire[87], forward0Wire[88], forward0Wire[0], forward0Wire[74], forward0Wire[98], forward0Wire[99], forward0Wire[42], forward0Wire[43]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward0Wire[87], forward0Wire[88], forward0Wire[106], forward0Wire[108], forward0Wire[102], forward0Wire[104], forward0Wire[44], forward0Wire[45]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .xor [.constant (-2), .linear (1) forward0Wire[86], .linear (1) forward0Wire[88], .linear (-1) forward0Wire[92], .linear (2) forward0Wire[46]],
  .xor [.constant (-2), .linear (1) forward0Wire[85], .linear (1) forward0Wire[87], .linear (-1) forward0Wire[91], .linear (2) forward0Wire[47]],
  .gf4 (fun i => ([forward0Wire[91], forward0Wire[92], forward0Wire[107], forward0Wire[109], forward0Wire[93], forward0Wire[95], forward0Wire[48], forward0Wire[49]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .gf4 (fun i => ([forward0Wire[91], forward0Wire[92], forward0Wire[73], forward0Wire[75], forward0Wire[100], forward0Wire[101], forward0Wire[51], forward0Wire[52]] : List (Fin 110)).get ⟨i.val,i.isLt⟩),
  .xor [.constant (-4), .linear (1) forward0Wire[93], .linear (1) forward0Wire[97], .linear (1) forward0Wire[100], .linear (1) forward0Wire[104], .linear (-1) forward0Wire[15], .linear (2) forward0Wire[53], .linear (2) forward0Wire[54]],
  .xor [.constant (-3), .linear (1) forward0Wire[97], .linear (1) forward0Wire[99], .linear (1) forward0Wire[15], .linear (1) forward0Wire[14], .linear (2) forward0Wire[55]],
  .xor [.constant (-7), .linear (1) forward0Wire[89], .linear (1) forward0Wire[93], .linear (1) forward0Wire[95], .linear (1) forward0Wire[98], .linear (1) forward0Wire[100], .linear (1) forward0Wire[101], .linear (1) forward0Wire[13], .linear (2) forward0Wire[56], .linear (4) forward0Wire[57]],
  .xor [.constant (-2), .linear (1) forward0Wire[99], .linear (1) forward0Wire[100], .linear (1) forward0Wire[15], .linear (-1) forward0Wire[12], .linear (2) forward0Wire[58]],
  .xor [.constant (-5), .linear (1) forward0Wire[90], .linear (1) forward0Wire[93], .linear (1) forward0Wire[96], .linear (1) forward0Wire[98], .linear (1) forward0Wire[8], .linear (2) forward0Wire[59], .linear (2) forward0Wire[60]],
  .xor [.constant (-4), .linear (1) forward0Wire[97], .linear (1) forward0Wire[98], .linear (1) forward0Wire[8], .linear (1) forward0Wire[101], .linear (-1) forward0Wire[9], .linear (2) forward0Wire[62], .linear (2) forward0Wire[63]],
  .xor [.constant (-2), .linear (1) forward0Wire[96], .linear (1) forward0Wire[98], .linear (1) forward0Wire[12], .linear (-1) forward0Wire[11], .linear (2) forward0Wire[64]],
  .xor [.constant (-5), .linear (1) forward0Wire[93], .linear (1) forward0Wire[95], .linear (1) forward0Wire[102], .linear (1) forward0Wire[13], .linear (1) forward0Wire[15], .linear (1) forward0Wire[10], .linear (2) forward0Wire[65], .linear (2) forward0Wire[66]]
]
structure XagFactoredGate (n : Nat) where
 left : XagMaterializedFactor n
 right : XagMaterializedFactor n
 output : Fin n
def xagFactoredGateTerms {n : Nat} (g : XagFactoredGate n) : List (QTerm n) := affineProduct (xagFactorAffine g.left) (xagFactorAffine g.right) ++ scaleTerms (-2) (affineProduct (xagFactorAffine g.left) [.linear 1 g.output]) ++ scaleTerms (-2) (affineProduct (xagFactorAffine g.right) [.linear 1 g.output]) ++ [.linear 3 g.output]
def xagFactoredAtomTerms {n : Nat} : List (XagFactoredGate n) → List (QTerm n) | [] => [] | g::gs => xagFactoredGateTerms g ++ xagFactoredAtomTerms gs
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
/-- Preserve the index lemma names used by the original finite layout. -/
local macro "layoutBounds " owner:ident " := " "[" rules:(num " ↦ " num),* "]" : command => do
  let mut proofs : Array Lean.Syntax := #[]
  for rule in rules.getElems do
    let some index := rule.raw[0].isNatLit?
      | Lean.Macro.throwErrorAt rule.raw "expected a lemma index"
    let wire : Lean.TSyntax `num := ⟨rule.raw[2]⟩
    let name := Lean.mkIdentFrom owner (Lean.Name.str owner.getId s!"_proof_{index}")
    let proof ← `(theorem $name : $wire < (141 : Nat) := by decide)
    proofs := proofs.push proof.raw
  pure ⟨Lean.mkNullNode proofs⟩
-- Explicit Fin bounds retain the original compiler-generated declaration names.
layoutBounds optimizedInverse34LayoutFactor0 := [3 ↦ 0, 4 ↦ 1, 5 ↦ 6, 6 ↦ 7, 7 ↦ 66, 8 ↦ 67]
layoutBounds optimizedInverse34LayoutFactor18 := [3 ↦ 39, 4 ↦ 44, 5 ↦ 46, 6 ↦ 47, 7 ↦ 88, 8 ↦ 90, 9 ↦ 91]
layoutBounds optimizedInverse34LayoutFactor2 := [3 ↦ 100]
layoutBounds optimizedInverse34LayoutFactor35 := [3 ↦ 20]

/-- Quotient coordinates in low-to-high order. The fallback is outside the register. -/
local syntax "quotientWires" "[" term,* "]" : term
local macro_rules
  | `(quotientWires []) => `(fun i => match i.val with
      | _ => ⟨0, optimizedInverse34LayoutFactor0._proof_3⟩)
  | `(quotientWires [$a]) => `(fun i => match i.val with
      | 0 => $a
      | _ => ⟨0, optimizedInverse34LayoutFactor0._proof_3⟩)
  | `(quotientWires [$a, $b]) => `(fun i => match i.val with
      | 0 => $a
      | 1 => $b
      | _ => ⟨0, optimizedInverse34LayoutFactor0._proof_3⟩)
  | `(quotientWires [$a, $b, $c]) => `(fun i => match i.val with
      | 0 => $a
      | 1 => $b
      | 2 => $c
      | _ => ⟨0, optimizedInverse34LayoutFactor0._proof_3⟩)

/-- The table records the XOR support, constant phase and quotient wires of each factor. -/
local macro "layoutFactor " index:num " := " "[" support:term,* "]" ","
    phase:term:max "," "[" quotient:term,* "]" : command => do
  let name := Lean.mkIdentFrom index (Lean.Name.mkSimple s!"optimizedInverse34LayoutFactor{index.getNat}")
  `(def $name : XagMaterializedFactor 141 := ⟨[$support,*], $phase, quotientWires [$quotient,*]⟩)
/-- A coordinate of the 141-wire block. -/
local macro "wire(" index:num ")" : term => `(⟨$index, by decide⟩)
local macro "wire(" index:num "," bound:term ")" : term => `(⟨$index, $bound⟩)

layoutFactor 0 := [wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(6, optimizedInverse34LayoutFactor0._proof_5), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(66, optimizedInverse34LayoutFactor0._proof_7), wire(67, optimizedInverse34LayoutFactor0._proof_8)]
layoutFactor 1 := [wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(2), wire(3), wire(5)], false, [wire(78), wire(89)]
layoutFactor 2 := [wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(3)], false, [wire(100, optimizedInverse34LayoutFactor2._proof_3)]
layoutFactor 3 := [wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(3)], true, [wire(111)]
layoutFactor 4 := [wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(3), wire(6, optimizedInverse34LayoutFactor0._proof_5), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(122), wire(133)]
layoutFactor 5 := [wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(2), wire(5)], true, [wire(139)]
layoutFactor 6 := [wire(3), wire(4), wire(6, optimizedInverse34LayoutFactor0._proof_5), wire(7, optimizedInverse34LayoutFactor0._proof_6)], false, [wire(140), wire(68)]
layoutFactor 7 := [wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(2), wire(4), wire(6, optimizedInverse34LayoutFactor0._proof_5)], true, [wire(69), wire(70)]
layoutFactor 8 := [wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(3)], true, [wire(71)]
layoutFactor 9 := [wire(3), wire(4), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(72)]
layoutFactor 10 := [wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(4), wire(6, optimizedInverse34LayoutFactor0._proof_5), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(73), wire(74)]
layoutFactor 11 := [wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(2), wire(3), wire(6, optimizedInverse34LayoutFactor0._proof_5), wire(7, optimizedInverse34LayoutFactor0._proof_6)], false, [wire(75), wire(76)]
layoutFactor 12 := [wire(3), wire(4)], false, [wire(77)]
layoutFactor 13 := [wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(3), wire(5), wire(6, optimizedInverse34LayoutFactor0._proof_5), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(79), wire(80)]
layoutFactor 14 := [wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(3), wire(4)], true, [wire(81), wire(82)]
layoutFactor 15 := [wire(3), wire(4), wire(5), wire(6, optimizedInverse34LayoutFactor0._proof_5)], true, [wire(83), wire(84)]
layoutFactor 16 := [wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(1, optimizedInverse34LayoutFactor0._proof_4)], true, [wire(85)]
layoutFactor 17 := [wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(4), wire(7, optimizedInverse34LayoutFactor0._proof_6)], false, [wire(86), wire(87)]
layoutFactor 18 := [wire(39, optimizedInverse34LayoutFactor18._proof_3), wire(44, optimizedInverse34LayoutFactor18._proof_4), wire(46, optimizedInverse34LayoutFactor18._proof_5), wire(47, optimizedInverse34LayoutFactor18._proof_6), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(2), wire(3), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(88, optimizedInverse34LayoutFactor18._proof_7), wire(90, optimizedInverse34LayoutFactor18._proof_8), wire(91, optimizedInverse34LayoutFactor18._proof_9)]
layoutFactor 19 := [wire(16), wire(17), wire(46, optimizedInverse34LayoutFactor18._proof_5), wire(47, optimizedInverse34LayoutFactor18._proof_6), wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(4), wire(5), wire(6, optimizedInverse34LayoutFactor0._proof_5), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(92), wire(93), wire(94)]
layoutFactor 20 := [wire(39, optimizedInverse34LayoutFactor18._proof_3), wire(45), wire(46, optimizedInverse34LayoutFactor18._proof_5), wire(48), wire(49), wire(2), wire(3), wire(4)], true, [wire(95), wire(96), wire(97)]
layoutFactor 21 := [wire(17), wire(28), wire(47, optimizedInverse34LayoutFactor18._proof_6), wire(48), wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(5), wire(6, optimizedInverse34LayoutFactor0._proof_5)], false, [wire(98), wire(99), wire(101)]
layoutFactor 22 := [wire(16), wire(28), wire(46, optimizedInverse34LayoutFactor18._proof_5), wire(48), wire(49), wire(4), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(102), wire(103)]
layoutFactor 23 := [wire(44, optimizedInverse34LayoutFactor18._proof_4), wire(45), wire(47, optimizedInverse34LayoutFactor18._proof_6), wire(48), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(4), wire(7, optimizedInverse34LayoutFactor0._proof_6)], false, [wire(104), wire(105)]
layoutFactor 24 := [wire(39, optimizedInverse34LayoutFactor18._proof_3), wire(45), wire(46, optimizedInverse34LayoutFactor18._proof_5), wire(48), wire(2), wire(3), wire(4)], true, [wire(106), wire(107)]
layoutFactor 25 := [wire(16), wire(28), wire(46, optimizedInverse34LayoutFactor18._proof_5), wire(48), wire(4), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(108), wire(109)]
layoutFactor 26 := [wire(19), wire(23), wire(39, optimizedInverse34LayoutFactor18._proof_3), wire(44, optimizedInverse34LayoutFactor18._proof_4), wire(46, optimizedInverse34LayoutFactor18._proof_5), wire(47, optimizedInverse34LayoutFactor18._proof_6), wire(49), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(2), wire(3), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(110), wire(112), wire(113)]
layoutFactor 27 := [wire(23), wire(44, optimizedInverse34LayoutFactor18._proof_4), wire(45), wire(47, optimizedInverse34LayoutFactor18._proof_6), wire(48), wire(49), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(4), wire(7, optimizedInverse34LayoutFactor0._proof_6)], false, [wire(114), wire(115), wire(116)]
layoutFactor 28 := [wire(19), wire(39, optimizedInverse34LayoutFactor18._proof_3), wire(45), wire(46, optimizedInverse34LayoutFactor18._proof_5), wire(48), wire(2), wire(3), wire(4)], true, [wire(117), wire(118), wire(119)]
layoutFactor 29 := [wire(16), wire(17), wire(18), wire(21), wire(46, optimizedInverse34LayoutFactor18._proof_5), wire(47, optimizedInverse34LayoutFactor18._proof_6), wire(49), wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(4), wire(5), wire(6, optimizedInverse34LayoutFactor0._proof_5), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(120), wire(121), wire(123)]
layoutFactor 30 := [wire(17), wire(21), wire(28), wire(47, optimizedInverse34LayoutFactor18._proof_6), wire(48), wire(49), wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(1, optimizedInverse34LayoutFactor0._proof_4), wire(5), wire(6, optimizedInverse34LayoutFactor0._proof_5)], false, [wire(124), wire(125), wire(126)]
layoutFactor 31 := [wire(16), wire(18), wire(28), wire(46, optimizedInverse34LayoutFactor18._proof_5), wire(48), wire(4), wire(7, optimizedInverse34LayoutFactor0._proof_6)], true, [wire(127), wire(128)]
layoutFactor 32 := [wire(16), wire(18), wire(19), wire(28), wire(39, optimizedInverse34LayoutFactor18._proof_3), wire(45), wire(2), wire(3), wire(7, optimizedInverse34LayoutFactor0._proof_6)], false, [wire(129), wire(130), wire(131)]
layoutFactor 33 := [wire(16), wire(17), wire(18), wire(19), wire(21), wire(23), wire(39, optimizedInverse34LayoutFactor18._proof_3), wire(44, optimizedInverse34LayoutFactor18._proof_4), wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(2), wire(3), wire(4), wire(5), wire(6, optimizedInverse34LayoutFactor0._proof_5)], false, [wire(132), wire(134), wire(135)]
layoutFactor 34 := [wire(17), wire(21), wire(23), wire(28), wire(44, optimizedInverse34LayoutFactor18._proof_4), wire(45), wire(0, optimizedInverse34LayoutFactor0._proof_3), wire(4), wire(5), wire(6, optimizedInverse34LayoutFactor0._proof_5), wire(7, optimizedInverse34LayoutFactor0._proof_6)], false, [wire(136), wire(137), wire(138)]
layoutFactor 35 := [wire(20, optimizedInverse34LayoutFactor35._proof_3)], false, []
layoutFactor 36 := [wire(22)], false, []

def optimizedInverse34LayoutCache : List (XagMaterializedFactor 141) := [optimizedInverse34LayoutFactor0,optimizedInverse34LayoutFactor1,optimizedInverse34LayoutFactor2,optimizedInverse34LayoutFactor3,optimizedInverse34LayoutFactor4,optimizedInverse34LayoutFactor5,optimizedInverse34LayoutFactor6,optimizedInverse34LayoutFactor7,optimizedInverse34LayoutFactor8,optimizedInverse34LayoutFactor9,optimizedInverse34LayoutFactor10,optimizedInverse34LayoutFactor11,optimizedInverse34LayoutFactor12,optimizedInverse34LayoutFactor13,optimizedInverse34LayoutFactor14,optimizedInverse34LayoutFactor15,optimizedInverse34LayoutFactor16,optimizedInverse34LayoutFactor17,optimizedInverse34LayoutFactor18,optimizedInverse34LayoutFactor19,optimizedInverse34LayoutFactor20,optimizedInverse34LayoutFactor21,optimizedInverse34LayoutFactor22,optimizedInverse34LayoutFactor23,optimizedInverse34LayoutFactor24,optimizedInverse34LayoutFactor25,optimizedInverse34LayoutFactor26,optimizedInverse34LayoutFactor27,optimizedInverse34LayoutFactor28,optimizedInverse34LayoutFactor29,optimizedInverse34LayoutFactor30,optimizedInverse34LayoutFactor31,optimizedInverse34LayoutFactor32,optimizedInverse34LayoutFactor33,optimizedInverse34LayoutFactor34]
def optimizedInverse34LayoutGates : List (XagFactoredGate 141) :=
 [ ⟨optimizedInverse34LayoutFactor0,optimizedInverse34LayoutFactor1,⟨16,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor2,optimizedInverse34LayoutFactor3,⟨17,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor4,optimizedInverse34LayoutFactor5,⟨28,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor6,optimizedInverse34LayoutFactor7,⟨39, optimizedInverse34LayoutFactor18._proof_3⟩⟩,
   ⟨optimizedInverse34LayoutFactor8,optimizedInverse34LayoutFactor9,⟨44, optimizedInverse34LayoutFactor18._proof_4⟩⟩,
   ⟨optimizedInverse34LayoutFactor10,optimizedInverse34LayoutFactor11,⟨45,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor12,optimizedInverse34LayoutFactor13,⟨46, optimizedInverse34LayoutFactor18._proof_5⟩⟩,
   ⟨optimizedInverse34LayoutFactor14,optimizedInverse34LayoutFactor15,⟨47, optimizedInverse34LayoutFactor18._proof_6⟩⟩,
   ⟨optimizedInverse34LayoutFactor16,optimizedInverse34LayoutFactor17,⟨48,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor18,optimizedInverse34LayoutFactor19,⟨49,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor20,optimizedInverse34LayoutFactor21,⟨18,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor22,optimizedInverse34LayoutFactor23,⟨19,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor19,optimizedInverse34LayoutFactor24,⟨20, optimizedInverse34LayoutFactor35._proof_3⟩⟩,
   ⟨optimizedInverse34LayoutFactor21,optimizedInverse34LayoutFactor35,⟨21,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor25,optimizedInverse34LayoutFactor18,⟨22,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor23,optimizedInverse34LayoutFactor36,⟨23,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor26,optimizedInverse34LayoutFactor1,⟨24,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor27,optimizedInverse34LayoutFactor3,⟨25,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor28,optimizedInverse34LayoutFactor5,⟨26,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor29,optimizedInverse34LayoutFactor7,⟨27,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor30,optimizedInverse34LayoutFactor9,⟨29,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor31,optimizedInverse34LayoutFactor11,⟨30,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor32,optimizedInverse34LayoutFactor13,⟨31,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor33,optimizedInverse34LayoutFactor15,⟨32,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor34,optimizedInverse34LayoutFactor17,⟨33,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor26,optimizedInverse34LayoutFactor0,⟨34,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor27,optimizedInverse34LayoutFactor2,⟨35,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor28,optimizedInverse34LayoutFactor4,⟨36,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor29,optimizedInverse34LayoutFactor6,⟨37,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor30,optimizedInverse34LayoutFactor8,⟨38,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor31,optimizedInverse34LayoutFactor10,⟨40,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor32,optimizedInverse34LayoutFactor12,⟨41,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor33,optimizedInverse34LayoutFactor14,⟨42,by decide⟩⟩,
   ⟨optimizedInverse34LayoutFactor34,optimizedInverse34LayoutFactor16,⟨43,by decide⟩⟩
 ]
-- Recreate the original import boundary between the gate and physical-row definitions.
-- Only the local name-sharing cache is cleared. All proofs still elaborate and check normally.
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
-- Explicit Fin bounds retain the original compiler-generated declaration names.
layoutBounds optimizedInverse34PhysicalOutputRow0 := [3 ↦ 34, 4 ↦ 36, 5 ↦ 41, 6 ↦ 43, 7 ↦ 15, 8 ↦ 50, 9 ↦ 51]
layoutBounds optimizedInverse34PhysicalOutputRow1 := [1 ↦ 24, 2 ↦ 26, 3 ↦ 27, 4 ↦ 30, 5 ↦ 8, 6 ↦ 11, 7 ↦ 52, 8 ↦ 53]
layoutBounds optimizedInverse34PhysicalOutputRow2 := [1 ↦ 25, 2 ↦ 29, 3 ↦ 13, 4 ↦ 54, 5 ↦ 55]
layoutBounds optimizedInverse34PhysicalOutputRow3 := [1 ↦ 32, 2 ↦ 33, 3 ↦ 14, 4 ↦ 56, 5 ↦ 57]
layoutBounds optimizedInverse34PhysicalOutputRow4 := [1 ↦ 37, 2 ↦ 38, 3 ↦ 42, 4 ↦ 9, 5 ↦ 10, 6 ↦ 58, 7 ↦ 59]
layoutBounds optimizedInverse34PhysicalOutputRow5 := [1 ↦ 35, 2 ↦ 40, 3 ↦ 60, 4 ↦ 61]
layoutBounds optimizedInverse34PhysicalOutputRow6 := [1 ↦ 12, 2 ↦ 62, 3 ↦ 63]
layoutBounds optimizedInverse34PhysicalOutputRow7 := [1 ↦ 31, 2 ↦ 64, 3 ↦ 65]
def optimizedInverse34PhysicalSourceOutputAffine0 : Affine 141 :=
  [.linear (-1) ⟨34, optimizedInverse34PhysicalOutputRow0._proof_3⟩, .linear (1) ⟨36, optimizedInverse34PhysicalOutputRow0._proof_4⟩, .linear (1) ⟨41, optimizedInverse34PhysicalOutputRow0._proof_5⟩, .linear (1) ⟨43, optimizedInverse34PhysicalOutputRow0._proof_6⟩, .linear (-2) ⟨50, optimizedInverse34PhysicalOutputRow0._proof_8⟩, .linear (-4) ⟨51, optimizedInverse34PhysicalOutputRow0._proof_9⟩, .linear (1) ⟨15, optimizedInverse34PhysicalOutputRow0._proof_7⟩]
def optimizedInverse34PhysicalSourceOutputAffine1 : Affine 141 :=
  [.linear (-1) ⟨24, optimizedInverse34PhysicalOutputRow1._proof_1⟩, .linear (1) ⟨26, optimizedInverse34PhysicalOutputRow1._proof_2⟩, .linear (1) ⟨27, optimizedInverse34PhysicalOutputRow1._proof_3⟩, .linear (1) ⟨30, optimizedInverse34PhysicalOutputRow1._proof_4⟩, .linear (-2) ⟨52, optimizedInverse34PhysicalOutputRow1._proof_7⟩, .linear (-4) ⟨53, optimizedInverse34PhysicalOutputRow1._proof_8⟩, .linear (1) ⟨8, optimizedInverse34PhysicalOutputRow1._proof_5⟩, .linear (1) ⟨11, optimizedInverse34PhysicalOutputRow1._proof_6⟩]
def optimizedInverse34PhysicalSourceOutputAffine2 : Affine 141 :=
  [.linear (-1) ⟨24, optimizedInverse34PhysicalOutputRow1._proof_1⟩, .linear (1) ⟨25, optimizedInverse34PhysicalOutputRow2._proof_1⟩, .linear (1) ⟨27, optimizedInverse34PhysicalOutputRow1._proof_3⟩, .linear (1) ⟨29, optimizedInverse34PhysicalOutputRow2._proof_2⟩, .linear (-2) ⟨54, optimizedInverse34PhysicalOutputRow2._proof_4⟩, .linear (-4) ⟨55, optimizedInverse34PhysicalOutputRow2._proof_5⟩, .linear (1) ⟨8, optimizedInverse34PhysicalOutputRow1._proof_5⟩, .linear (1) ⟨13, optimizedInverse34PhysicalOutputRow2._proof_3⟩]
def optimizedInverse34PhysicalSourceOutputAffine3 : Affine 141 :=
  [.linear (-1) ⟨29, optimizedInverse34PhysicalOutputRow2._proof_2⟩, .linear (1) ⟨30, optimizedInverse34PhysicalOutputRow1._proof_4⟩, .linear (1) ⟨32, optimizedInverse34PhysicalOutputRow3._proof_1⟩, .linear (1) ⟨33, optimizedInverse34PhysicalOutputRow3._proof_2⟩, .linear (-2) ⟨56, optimizedInverse34PhysicalOutputRow3._proof_4⟩, .linear (-4) ⟨57, optimizedInverse34PhysicalOutputRow3._proof_5⟩, .linear (1) ⟨8, optimizedInverse34PhysicalOutputRow1._proof_5⟩, .linear (1) ⟨14, optimizedInverse34PhysicalOutputRow3._proof_3⟩]
def optimizedInverse34PhysicalSourceOutputAffine4 : Affine 141 :=
  [.linear (-1) ⟨37, optimizedInverse34PhysicalOutputRow4._proof_1⟩, .linear (1) ⟨38, optimizedInverse34PhysicalOutputRow4._proof_2⟩, .linear (1) ⟨41, optimizedInverse34PhysicalOutputRow0._proof_5⟩, .linear (1) ⟨42, optimizedInverse34PhysicalOutputRow4._proof_3⟩, .linear (-2) ⟨58, optimizedInverse34PhysicalOutputRow4._proof_6⟩, .linear (-4) ⟨59, optimizedInverse34PhysicalOutputRow4._proof_7⟩, .linear (1) ⟨9, optimizedInverse34PhysicalOutputRow4._proof_4⟩, .linear (1) ⟨10, optimizedInverse34PhysicalOutputRow4._proof_5⟩, .linear (1) ⟨15, optimizedInverse34PhysicalOutputRow0._proof_7⟩]
def optimizedInverse34PhysicalSourceOutputAffine5 : Affine 141 :=
  [.linear (-1) ⟨35, optimizedInverse34PhysicalOutputRow5._proof_1⟩, .linear (1) ⟨36, optimizedInverse34PhysicalOutputRow0._proof_4⟩, .linear (1) ⟨38, optimizedInverse34PhysicalOutputRow4._proof_2⟩, .linear (1) ⟨40, optimizedInverse34PhysicalOutputRow5._proof_2⟩, .linear (-2) ⟨60, optimizedInverse34PhysicalOutputRow5._proof_3⟩, .linear (-4) ⟨61, optimizedInverse34PhysicalOutputRow5._proof_4⟩, .linear (1) ⟨8, optimizedInverse34PhysicalOutputRow1._proof_5⟩, .linear (1) ⟨10, optimizedInverse34PhysicalOutputRow4._proof_5⟩, .linear (1) ⟨11, optimizedInverse34PhysicalOutputRow1._proof_6⟩, .linear (1) ⟨13, optimizedInverse34PhysicalOutputRow2._proof_3⟩]
def optimizedInverse34PhysicalSourceOutputAffine6 : Affine 141 :=
  [.linear (-1) ⟨35, optimizedInverse34PhysicalOutputRow5._proof_1⟩, .linear (1) ⟨36, optimizedInverse34PhysicalOutputRow0._proof_4⟩, .linear (1) ⟨42, optimizedInverse34PhysicalOutputRow4._proof_3⟩, .linear (1) ⟨43, optimizedInverse34PhysicalOutputRow0._proof_6⟩, .linear (-2) ⟨62, optimizedInverse34PhysicalOutputRow6._proof_2⟩, .linear (-4) ⟨63, optimizedInverse34PhysicalOutputRow6._proof_3⟩, .linear (1) ⟨8, optimizedInverse34PhysicalOutputRow1._proof_5⟩, .linear (1) ⟨11, optimizedInverse34PhysicalOutputRow1._proof_6⟩, .linear (1) ⟨12, optimizedInverse34PhysicalOutputRow6._proof_1⟩, .linear (1) ⟨14, optimizedInverse34PhysicalOutputRow3._proof_3⟩]
def optimizedInverse34PhysicalSourceOutputAffine7 : Affine 141 :=
  [.linear (-1) ⟨27, optimizedInverse34PhysicalOutputRow1._proof_3⟩, .linear (1) ⟨30, optimizedInverse34PhysicalOutputRow1._proof_4⟩, .linear (1) ⟨31, optimizedInverse34PhysicalOutputRow7._proof_1⟩, .linear (1) ⟨33, optimizedInverse34PhysicalOutputRow3._proof_2⟩, .linear (-2) ⟨64, optimizedInverse34PhysicalOutputRow7._proof_2⟩, .linear (-4) ⟨65, optimizedInverse34PhysicalOutputRow7._proof_3⟩, .linear (1) ⟨8, optimizedInverse34PhysicalOutputRow1._proof_5⟩, .linear (1) ⟨9, optimizedInverse34PhysicalOutputRow4._proof_4⟩, .linear (1) ⟨10, optimizedInverse34PhysicalOutputRow4._proof_5⟩, .linear (1) ⟨15, optimizedInverse34PhysicalOutputRow0._proof_7⟩]
-- The physical row layout and its affine form use the same row indices.
/-- The canonical eight-row selector used by the affine output layout. -/
def optimizedInverse34PhysicalOutputRowAt (i : Fin 8) : Nat :=
  match i.val with
  | 0 => 0
  | 1 => 1
  | 2 => 2
  | 3 => 3
  | 4 => 4
  | 5 => 5
  | 6 => 6
  | 7 => 7
  | _ => 0

def optimizedInverse34PhysicalSourceOutputAffineAt (i : Fin 8) : Affine 141 :=
  match i.val with
  | 0 => optimizedInverse34PhysicalSourceOutputAffine0
  | 1 => optimizedInverse34PhysicalSourceOutputAffine1
  | 2 => optimizedInverse34PhysicalSourceOutputAffine2
  | 3 => optimizedInverse34PhysicalSourceOutputAffine3
  | 4 => optimizedInverse34PhysicalSourceOutputAffine4
  | 5 => optimizedInverse34PhysicalSourceOutputAffine5
  | 6 => optimizedInverse34PhysicalSourceOutputAffine6
  | 7 => optimizedInverse34PhysicalSourceOutputAffine7
  | _ => optimizedInverse34PhysicalSourceOutputAffine0
def optimizedInverse34SourceOutputs : List (Affine 141) := List.ofFn optimizedInverse34PhysicalSourceOutputAffineAt
def optimizedInverse34SourceProgramTerms : List (QTerm 141) := xagFactoredAtomTerms optimizedInverse34LayoutGates ++ xagSquareRowsTerms optimizedInverse34SourceOutputs ++ scaleTerms (xagDominanceWeight 6520) (xagAffineRangesTerms (optimizedInverse34LayoutCache.map xagFactorAffine))
def aesStructuralForward0Polynomial : Quadratic (16+94) := aesLsbToMsbQubo (a:=94) (termsCompile (towerSourceProgramTerms towerForward0Blocks))
def aesStructuralForward4Polynomial : Quadratic (16+94) := aesLsbToMsbQubo (a:=94) (termsCompile (towerSourceProgramTerms towerForward4Blocks))
def aesStructuralInverse34Polynomial : Quadratic (16+125) := termsCompile optimizedInverse34SourceProgramTerms
-- Keep the module-local case splitter used by the original definition.
abbrev aesStructuralSelectedKeyPolynomial.match_1.{u_1} : (motive : AesKeySize → Sort u_1) →
    (x : AesKeySize) → (Unit → motive .aes128) →
    (Unit → motive .aes192) → (Unit → motive .aes256) → motive x :=
  fun motive x h128 h192 h256 =>
    @AesKeySize.casesOn.{u_1} (fun x => motive x) x
      (h128 ()) (h192 ()) (h256 ())
def aesStructuralSelectedKeyPolynomial (size : AesKeySize) : Quadratic (16+94) :=
  aesStructuralSelectedKeyPolynomial.match_1 (fun _ => Quadratic (16+94)) size
    (fun _ => aesStructuralForward4Polynomial) (fun _ => aesStructuralForward4Polynomial)
    (fun _ => aesStructuralForward0Polynomial)
def aesStructuralSelectedInverse34PolynomialQubo (size : AesKeySize) := aesInverseCipherPolynomialFlatQubo (aesStructuralSelectedKeyPolynomial size) aesStructuralInverse34Polynomial size
noncomputable def realIntegerQuadraticMatrix {n : Nat} (q : Quadratic n) :
    Fin n → Fin n → ℝ :=
  fun i j => if i=j then (q.linear i : ℝ) else if i<j then (q.pair i j : ℝ) else 0

noncomputable section

/-- The real symmetric Q matrix; the polynomial's constant remains separate. -/
def paperSymmetricRealMatrix {n : Nat} (q : Quadratic n)
    (i j : Fin n) : ℝ :=
  (1/2 : ℝ)*(realIntegerQuadraticMatrix q i j+realIntegerQuadraticMatrix q j i)

/-- Twice an entry avoids rounding odd off-diagonal polynomial coefficients. -/
def paperTwiceSymmetricEntry {n : Nat} (q : Quadratic n) (i j : Fin n) : Int :=
  if i=j then 2*q.linear i else if i.val<j.val then q.pair i j else q.pair j i

def paperInverse34MergedCipherMetrics {n : Nat} (q : Quadratic n) : Prop :=
  (∀ i, (q.linear i).natAbs≤234808) ∧
  (∀ i j, i.val<j.val → (q.pair i j).natAbs≤442614) ∧
  (∀ i j, (if i=j then 2*q.linear i else if i.val<j.val then q.pair i j else q.pair j i).natAbs≤469616) ∧
  (∃ i, 2*q.linear i=469616)

private theorem checked_symmetric_real_matrix_twice {n : Nat} (q : Quadratic n)
    (i j : Fin n) :
    2*paperSymmetricRealMatrix q i j=(paperTwiceSymmetricEntry q i j : ℝ) := by
  by_cases hij : i=j
  · subst j
    simp [paperSymmetricRealMatrix,paperTwiceSymmetricEntry,realIntegerQuadraticMatrix]
    ring
  · have hji : j≠i := Ne.symm hij
    by_cases hlt : i<j
    · have hval : i.val<j.val := hlt
      have hn : ¬j<i := not_lt_of_ge (le_of_lt hlt)
      simp [paperSymmetricRealMatrix,paperTwiceSymmetricEntry,
        realIntegerQuadraticMatrix,hij,hji,hlt,hn,hval]
    · have hgt : j<i := lt_of_le_of_ne (le_of_not_gt hlt) hji
      have hval : ¬i.val<j.val := hlt
      simp [paperSymmetricRealMatrix,paperTwiceSymmetricEntry,
        realIntegerQuadraticMatrix,hij,hji,hlt,hgt,hval]

/-- A single algorithm-independent conversion of doubled integral bounds. -/
private theorem checked_symmetric_real_matrix_bound {n : Nat} (q : Quadratic n) (M : Nat)
    (h : ∀ i j, (paperTwiceSymmetricEntry q i j).natAbs≤2*M) :
    ∀ i j, |paperSymmetricRealMatrix q i j|≤(M : ℝ) := by
  intro i j
  have hi : |paperTwiceSymmetricEntry q i j|≤((2*M : Nat) : Int) := by
    simpa only [Int.natCast_natAbs] using (Int.ofNat_le.mpr (h i j))
  have hr : |(paperTwiceSymmetricEntry q i j : ℝ)|≤2*(M : ℝ) := by
    exact_mod_cast hi
  rw [← checked_symmetric_real_matrix_twice,abs_mul] at hr
  norm_num only [abs_of_pos (show (0 : ℝ)<2 by norm_num)] at hr
  linarith

private theorem checked_symmetric_real_matrix_attained {n : Nat} (q : Quadratic n) (M : Nat)
    (h : ∃ i, 2*q.linear i=2*(M : Int)) :
    ∃ i, paperSymmetricRealMatrix q i i=(M : ℝ) := by
  obtain ⟨i,hi⟩ := h
  refine ⟨i,?_⟩
  have ht := checked_symmetric_real_matrix_twice q i i
  simp only [paperTwiceSymmetricEntry,ite_true] at ht
  rw [hi] at ht
  push_cast at ht
  linarith

end

theorem append_linear {n : Nat} (xs ys : List (QTerm n)) (v : Fin n) :
    (termsCompile (xs ++ ys)).linear v =
      (termsCompile xs).linear v + (termsCompile ys).linear v := by
  induction xs with
  | nil => simp [termsCompile, quadZero]
  | cons t ts ih => simp only [List.cons_append, termsCompile, quadAdd, ih]; omega

theorem ofFn_linear {n k : Nat} (ts : Fin k → QTerm n) (v : Fin n) :
    (termsCompile (List.ofFn ts)).linear v =
      ∑ i : Fin k, (termCompile (ts i)).linear v := by
  induction k with
  | zero => simp [termsCompile, quadZero]
  | succ k ih =>
    rw [List.ofFn_succ, Fin.sum_univ_succ]
    change (termCompile (ts 0)).linear v +
      (termsCompile (List.ofFn (fun i => ts i.succ))).linear v = _
    rw [ih]

theorem flatMap_linear {n : Nat} {α : Type} (xs : List α)
    (f : α → List (QTerm n)) (v : Fin n) :
    (termsCompile (xs.flatMap f)).linear v =
      (xs.map (fun x => (termsCompile (f x)).linear v)).sum := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp only [List.flatMap_cons, append_linear, ih, List.map_cons, List.sum_cons]

theorem quadratic_list_linear {n : Nat} (q : Quadratic n) (v : Fin n) :
    (termsCompile (quadraticTermList q)).linear v = q.linear v := by
  unfold quadraticTermList
  rw [append_linear, append_linear, ofFn_linear, flatMap_linear]
  have hz (i : Fin n) :
      (termsCompile (List.ofFn (fun j : Fin n =>
        QTerm.product (if i.val < j.val then q.pair i j else 0) i j))).linear v = 0 := by
    rw [ofFn_linear]
    apply Finset.sum_eq_zero
    intro j _
    by_cases h : i = j
    · subst j; simp [termCompile, quadLinear]
    · simp only [termCompile, h, ↓reduceIte]
      split <;> rfl
  simp only [hz, List.map_const', List.sum_replicate, Int.nsmul_eq_mul, Int.mul_zero, add_zero]
  simp [termsCompile, termCompile, quadConstant, quadZero, quadAdd, quadLinear]

/-- A routed coordinate receives the original diagonal of its unique preimage.
    Collisions at other coordinates cannot change this coefficient. -/
theorem diagonal_at_preimage {n m : Nat} (w : Fin n → Fin m) (v : Fin m)
    (source : Option (Fin n)) (h : ∀ i, w i = v ↔ some i = source)
    (ts : List (QTerm n)) :
    (termsCompile (reindexTerms w ts)).linear v =
      (source.map ((termsCompile ts).linear)).getD 0 := by
  have term (t : QTerm n) :
      (termCompile (reindexTerm w t)).linear v =
        (source.map ((termCompile t).linear)).getD 0 := by
    cases source with
    | none =>
      have miss (i : Fin n) : w i ≠ v := fun e => nomatch (h i).mp e
      cases t with
      | constant c => rfl
      | linear c i => simp [reindexTerm,termCompile,quadLinear,(miss i).symm]
      | product c i j =>
        simp only [reindexTerm,termCompile]
        split <;> try split <;> simp [quadLinear,quadPair,(miss i).symm]
    | some p =>
      have hit (i : Fin n) : w i = v ↔ i = p := by simpa using h i
      have hit' (i : Fin n) : v = w i ↔ p = i :=
        ⟨fun e => ((hit i).mp e.symm).symm,fun e => ((hit i).mpr e.symm).symm⟩
      cases t with
      | constant c => rfl
      | linear c i => simp [reindexTerm,termCompile,quadLinear,hit']
      | product c i j =>
        by_cases same : i = j
        · subst j; simp [reindexTerm,termCompile,quadLinear,hit']
        · have miss : w i = w j → w i ≠ v := fun e hi =>
            same (((hit i).mp hi).trans (((hit j).mp (e.symm.trans hi)).symm))
          simp only [reindexTerm,termCompile,same,ite_false,Option.map_some,Option.getD_some]
          split
          · rename_i e
            by_cases order : i.val < j.val <;>
              simp [order,quadLinear,quadPair,(miss e).symm]
          · split <;> split <;> rfl
  induction ts with
  | nil => cases source <;> rfl
  | cons t ts ih =>
    change (termCompile (reindexTerm w t)).linear v +
      (termsCompile (reindexTerms w ts)).linear v = _
    rw [term,ih]
    cases source <;> rfl

theorem reindexed_diagonal_bound {n m B : Nat} (w : Fin n → Fin m)
    (hw : Function.Injective w) (q : Quadratic n)
    (bound : ∀ i, (q.linear i).natAbs ≤ B) (v : Fin m) :
    ((termsCompile (reindexTerms w (quadraticTermList q))).linear v).natAbs ≤ B := by
  classical
  by_cases h : ∃ i, w i = v
  · obtain ⟨i, rfl⟩ := h
    rw [diagonal_at_preimage w _ (some i) (fun j => by simpa using hw.eq_iff)]
    simpa [quadratic_list_linear] using bound i
  · rw [diagonal_at_preimage w v none (fun j => by have miss : w j ≠ v := fun eq => h ⟨j,eq⟩; simp [miss])]
    simp

local macro "flatCases" : tactic =>
  `(tactic| (simp only [aesCipherFlatLogicalIndex] at *; split_ifs at * <;>
    simp only [aesCipherLogicalCount, aesCipherStateCount, aesExpandedWordCount, aesCipherExternalCount,
      aesCipherIntermediateCount, aesKeyWords, aesRoundCount, Nat.reduceAdd, Nat.reduceSub, Nat.reduceMul] at * <;> omega))
theorem lift_injective {n k a : Nat} (w : Fin k → Fin n) (hw : Function.Injective w) :
    Function.Injective (pullbackPrimaryWires n k a w) := by
  have eq : pullbackPrimaryWires n k a w = finSumFinEquiv ∘ Sum.map w id ∘ finSumFinEquiv.symm := by
    funext i
    refine Fin.addCases (fun j => ?_) (fun j => ?_) i
    · ext; simp [pullbackPrimaryWires, inputIndex, j.isLt]
    · ext; simp [pullbackPrimaryWires, auxIndex, show ¬ k+j.val<k by omega]
  rw [eq]
  exact finSumFinEquiv.injective.comp ((hw.sumMap Function.injective_id).comp finSumFinEquiv.symm.injective)
private theorem flat_injective (size : AesKeySize) : Function.Injective (aesCipherFlatLogicalWires size) := by
  intro x y same
  have equal : aesCipherFlatLogicalIndex size x.val = aesCipherFlatLogicalIndex size y.val := congrArg Fin.val same
  have hx := x.isLt
  have hy := y.isLt
  exact Fin.ext (by cases size <;> flatCases)

/-- The selected circuit family before the final variable reindexing. -/
def inverse34MetricFamily (size : AesKeySize) :=
  aesInverseCipherPolynomialData (aesStructuralSelectedKeyPolynomial size)
    aesStructuralInverse34Polynomial size

theorem inverse34_metric_diagonal_bound_from_parts (size : AesKeySize)
    (logical : ∀ i, ((polynomialFamilyQubo (inverse34MetricFamily size)).linear
      (inputIndex _ _ i)).natAbs ≤ 187388)
    (privateDiagonal : ∀ i, ((polynomialFamilyQubo (inverse34MetricFamily size)).linear
      (auxIndex _ _ i)).natAbs ≤ 234808) :
    ∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs ≤ 234808 := by
  have allFamily : ∀ i, ((polynomialFamilyQubo (inverse34MetricFamily size)).linear i).natAbs ≤ 234808 :=
    Fin.addCases (fun i => (logical i).trans (by decide)) privateDiagonal
  have injective := lift_injective (a := polynomialFamilyAuxiliaryCount (inverse34MetricFamily size))
    (aesCipherFlatLogicalWires size) (flat_injective size)
  unfold aesStructuralSelectedInverse34PolynomialQubo aesInverseCipherPolynomialFlatQubo
  change ∀ i, ((existentialPrimaryQubo _ _ _ (pullbackPrimaryQubo _ _ _ _
    (polynomialFamilyQubo (inverse34MetricFamily size)))).linear i).natAbs ≤ 234808
  apply reindexed_diagonal_bound
  · intro i j eq
    exact Fin.ext (congrArg (fun x : Fin (_ + (_ + _)) => x.val) eq)
  · exact reindexed_diagonal_bound _ injective _ allFamily

theorem inverse34_metric_diagonal_maximum {n : Nat} (q : Quadratic n)
    (diagonal : ∀ i, (q.linear i).natAbs ≤ 234808)
    (witness : ∃ i, q.linear i = 234808) :
    (∀ i, (q.linear i).natAbs ≤ 234808) ∧ (∃ i, q.linear i = 234808) :=
  ⟨diagonal, witness⟩

theorem inverse34_metric_assemble {n : Nat} (q : Quadratic n)
    (diagonal : ∀ i, (q.linear i).natAbs ≤ 234808)
    (pair : ∀ i j, i.val < j.val → (q.pair i j).natAbs ≤ 442614)
    (witness : ∃ i, q.linear i = 234808) :
    paperInverse34MergedCipherMetrics q := by
  obtain ⟨w, hw⟩ := witness
  refine ⟨diagonal, pair, ?_, ⟨w, by rw [hw]; decide⟩⟩
  intro i j
  split_ifs with same order
  · rw [Int.natAbs_mul]
    have h := diagonal i
    change 2 * (q.linear i).natAbs ≤ 469616
    omega
  · exact (pair i j order).trans (by decide)
  · have ne : i.val ≠ j.val := fun h => same (Fin.ext h)
    exact (pair j i (by omega)).trans (by decide)

theorem inverse34_metric_transport {n m : Nat} (q : Quadratic n) (p : Quadratic m)
    (width : n = m) (polynomial : HEq q p) (metrics : paperInverse34MergedCipherMetrics q) :
    paperInverse34MergedCipherMetrics p := by
  cases width
  cases eq_of_heq polynomial
  exact metrics

theorem inverse34_real_maximum_from_metrics {n : Nat} (q : Quadratic n)
    (metrics : paperInverse34MergedCipherMetrics q) :
    (∀ i j, |paperSymmetricRealMatrix q i j| ≤ 234808) ∧
      (∃ i, paperSymmetricRealMatrix q i i = 234808) :=
  ⟨checked_symmetric_real_matrix_bound _ 234808 metrics.2.2.1, checked_symmetric_real_matrix_attained _ 234808 metrics.2.2.2⟩


/-- The magnitude of every diagonal of the selected inverse-cipher polynomial. -/
def p20DiagonalBound (size : AesKeySize) : Prop :=
  ∀ i, ((aesStructuralSelectedInverse34PolynomialQubo size).linear i).natAbs ≤ 234808

/-- The positive diagonal attaining the absolute diagonal maximum. -/
def p20DiagonalMaximum (size : AesKeySize) : Prop :=
  p20DiagonalBound size ∧
    ∃ i, (aesStructuralSelectedInverse34PolynomialQubo size).linear i = 234808

/-- The doubled symmetric matrix bound and positive diagonal attainment. -/
def p20SymmetricMaximum (size : AesKeySize) : Prop :=
  let q := aesStructuralSelectedInverse34PolynomialQubo size
  (∀ i j, (paperTwiceSymmetricEntry q i j).natAbs ≤ 469616) ∧
    ∃ i, 2 * q.linear i = 469616

/-- The complete bound, including the separate ascending-pair coefficient bound. -/
def p20DirectMetrics (size : AesKeySize) : Prop :=
  paperInverse34MergedCipherMetrics (aesStructuralSelectedInverse34PolynomialQubo size)

/-- Each named claim is fixed by the concrete generated QUBO for every key size. -/
theorem p20_exact_principal_statements (size : AesKeySize) :
    let q := aesStructuralSelectedInverse34PolynomialQubo size
    (p20DiagonalBound size = (∀ i, (q.linear i).natAbs ≤ 234808)) ∧
    (p20DiagonalMaximum size =
      ((∀ i, (q.linear i).natAbs ≤ 234808) ∧ ∃ i, q.linear i = 234808)) ∧
    (p20SymmetricMaximum size =
      ((∀ i j, (paperTwiceSymmetricEntry q i j).natAbs ≤ 469616) ∧
        ∃ i, 2 * q.linear i = 469616)) ∧
    (p20DirectMetrics size =
      ((∀ i, (q.linear i).natAbs ≤ 234808) ∧
        (∀ i j, i.val < j.val → (q.pair i j).natAbs ≤ 442614) ∧
        (∀ i j, (paperTwiceSymmetricEntry q i j).natAbs ≤ 469616) ∧
        ∃ i, 2 * q.linear i = 469616)) :=
  ⟨rfl, rfl, rfl, rfl⟩

end CryptoQUBO
