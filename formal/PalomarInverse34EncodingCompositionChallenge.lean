module
public import Std
import Lean.Elab.Tactic.Cbv
import Lean.Meta.Tactic.AuxLemma
import all Lean.Meta.Match.Match
import Lean.Elab.Command
import Mathlib.Data.List.Perm.Subperm
public import Mathlib.Tactic.FinCases
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Data.List.FinRange
import Mathlib.Logic.Equiv.Fin.Basic
public import Mathlib.Algebra.Order.BigOperators.Group.List
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
@[expose] public section
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxRecDepth 16384
set_option maxHeartbeats 600000
set_option Elab.async false
set_option linter.auxLemma false
namespace CryptoQUBO
def bit (b : Bool) : Int := if b then 1 else 0
local elab "layoutDecl " cmd:command : command => do
  Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
  Lean.Elab.Command.elabCommand cmd
local elab "sourceDecl " cmd:command : command => do
  Lean.modifyEnv fun env => Lean.Meta.Match.matcherExt.setState
    (Lean.Meta.auxLemmasExt.setState env {}) {}
  Lean.Elab.Command.elabCommand cmd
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
layoutDecl section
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
def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) := ⟨i.val, by omega⟩
def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) := ⟨arity + i.val, by omega⟩
def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) : Assignment (arity + aux) := fun i =>
 if h : i.val < arity then x ⟨i.val, h⟩ else
   s ⟨i.val - arity, by have hi := i.isLt; omega⟩
def parityBitsQubo (arity cap : Nat) (offset : Int) : Quadratic (arity + registerWidth cap) :=
 let p := populationAffine arity (inputIndex arity (registerWidth cap)); let t := [LTerm.constant offset] ++ affineScale 2 (boundedAffine cap (auxIndex arity (registerWidth cap))); let d := affineDifference p t
 affineProductQubo d d
sourceDecl def reindexTerm {n m : Nat} (index : Fin n → Fin m) : QTerm n → QTerm m
  | .constant v => .constant v
  | .linear v i => .linear v (index i)
  | .product v i j => .product v (index i) (index j)
def scaleTerm {n : Nat} (weight : Int) : QTerm n → QTerm n
  | .constant v => .constant (weight * v)
  | .linear v i => .linear (weight * v) i
  | .product v i j => .product (weight * v) i j
def reindexTerms {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) : List (QTerm m) := ts.map (reindexTerm index)
def scaleTerms {n : Nat} (weight : Int) (ts : List (QTerm n)) : List (QTerm n) := ts.map (scaleTerm weight)
sourceDecl def complementTerm {n : Nat} (flip : Fin n → Bool) : QTerm n → List (QTerm n)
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
def complementTerms {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) : List (QTerm n) := ts.flatMap (complementTerm flip)
def quadraticTermList {n : Nat} (q : Quadratic n) : List (QTerm n) := [.constant q.constant] ++ (List.ofFn (fun i : Fin n => QTerm.linear (q.linear i) i)) ++ (List.ofFn (fun i : Fin n => i)).flatMap (fun i => List.ofFn (fun j : Fin n => QTerm.product (if i.val < j.val then q.pair i j else 0) i j))
def flipInputQubo (n m : Nat) (flags : Assignment n) (q : Quadratic (n+m)) : Quadratic (n+m) := termsCompile (complementTerms (joinAssignment flags (fun _ => false : Assignment m)) (quadraticTermList q))
def familyLeftWires (n m k : Nat) : Fin (n+m) → Fin (n+(m+k)) := fun i => ⟨i.val,by have hi := i.isLt; omega⟩
def familyTailWires (n m k : Nat) : Fin (n+k) → Fin (n+(m+k)) :=
 fun i => if h : i.val < n then ⟨i.val,by omega⟩ else
   ⟨i.val+m,by have hi := i.isLt; omega⟩
def reassociatePrimaryWires (n k m : Nat) : Fin ((n+k)+m) → Fin (n+(k+m)) := fun i => ⟨i.val,by have hi := i.isLt; omega⟩
def existentialPrimaryQubo (n k m : Nat) (q : Quadratic ((n+k)+m)) : Quadratic (n+(k+m)) := termsCompile (reindexTerms (reassociatePrimaryWires n k m) (quadraticTermList q))
layoutDecl def pullbackPrimaryWires (n k m : Nat) (w : Fin k → Fin n) :
    Fin (k+m) → Fin (n+m) :=
  fun i => if h : i.val < k then inputIndex n m (w ⟨i.val,h⟩)
    else auxIndex n m ⟨i.val-k,by have hi := i.isLt; omega⟩
def pullbackPrimaryQubo (n k m : Nat) (w : Fin k → Fin n) (q : Quadratic (k+m)) : Quadratic (n+m) := termsCompile (reindexTerms (pullbackPrimaryWires n k m w) (quadraticTermList q))
def PolynomialConstraint (n : Nat) := (a : Nat) × Quadratic (n+a)
def PolynomialConstraint.auxiliaryCount {n : Nat} (c : PolynomialConstraint n) : Nat := c.1
def PolynomialConstraint.qubo {n : Nat} (c : PolynomialConstraint n) : Quadratic (n+c.auxiliaryCount) := c.2
layoutDecl theorem publishedGF4Terms._proof_1 : @NeZero Nat Zero.ofOfNat0 (7+1) := ⟨by decide⟩
local macro "gf4Wire" "[" i:num "]" : term =>
  `(@OfNat.ofNat (Fin 8) (nat_lit $i) (@Fin.instOfNat 8 publishedGF4Terms._proof_1 (nat_lit $i)))
def currentGF4Terms : List (QTerm 8) := [ .linear 4 gf4Wire[0], .product (-4) gf4Wire[0] gf4Wire[1], .product (-3) gf4Wire[0] gf4Wire[3], .product (-4) gf4Wire[0] gf4Wire[4], .product 6 gf4Wire[0] gf4Wire[5], .product 8 gf4Wire[0] gf4Wire[6], .product (-15) gf4Wire[0] gf4Wire[7], .product 1 gf4Wire[1] gf4Wire[2], .product 4 gf4Wire[1] gf4Wire[3], .product 2 gf4Wire[1] gf4Wire[4], .product (-7) gf4Wire[1] gf4Wire[5], .product (-7) gf4Wire[1] gf4Wire[6], .product 13 gf4Wire[1] gf4Wire[7], .product (-2) gf4Wire[2] gf4Wire[4], .product (-10) gf4Wire[2] gf4Wire[5], .product 11 gf4Wire[2] gf4Wire[6], .product 5 gf4Wire[2] gf4Wire[7], .product 2 gf4Wire[3] gf4Wire[4], .product (-5) gf4Wire[3] gf4Wire[5], .product (-7) gf4Wire[3] gf4Wire[6], .product 9 gf4Wire[3] gf4Wire[7], .linear 3 gf4Wire[4], .product (-4) gf4Wire[4] gf4Wire[5], .product (-8) gf4Wire[4] gf4Wire[6], .product 10 gf4Wire[4] gf4Wire[7], .linear 17 gf4Wire[5], .product (-18) gf4Wire[5] gf4Wire[7], .linear 11 gf4Wire[6], .product (-17) gf4Wire[6] gf4Wire[7], .linear 11 gf4Wire[7] ]
layoutDecl theorem publishedGF16Terms._proof_1 : @NeZero Nat Zero.ofOfNat0 (8+1) := ⟨by decide⟩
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
def aesShiftColumnIndex (c r : Fin 4) : Fin 4 := ⟨(c.val+r.val)%4,Nat.mod_lt _ (by decide)⟩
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
def aesRectColumn {n : Nat} (i : Fin (32*n)) : Fin n := ⟨i.val/32,by have hi := i.isLt; omega⟩
def aesRectRow {n : Nat} (i : Fin (32*n)) : Fin 4 :=
 ⟨(i.val%32)/8,by have hm := Nat.mod_lt i.val (by decide : 0<32); omega⟩
layoutDecl def aesRectBit {n : Nat} (i : Fin (32*n)) : Fin 8 := ⟨i.val%8,Nat.mod_lt _ (by decide)⟩
def aesSourceByteReverse (r : Fin 4) : Fin 4 := ⟨3-r.val,by have h := r.isLt; omega⟩
def aesSourceStoredIndex (slot : Fin 4) (bit : Fin 8) : Fin 32 :=
 ⟨8*slot.val+bit.val,by
   have hs := slot.isLt; have hb := bit.isLt; omega⟩
layoutDecl def aesSourceStoredSlot (i : Fin 32) : Fin 4 := ⟨i.val/8,by have hi := i.isLt; omega⟩
layoutDecl def aesSourceStoredBit (i : Fin 32) : Fin 8 := ⟨i.val%8,Nat.mod_lt _ (by decide)⟩
layoutDecl def aesSourceRotSubSlot (slot : Fin 4) : Fin 4 := ⟨(slot.val+3)%4,Nat.mod_lt _ (by decide)⟩
def aesSourceRoundConstantBits (j : Fin 10) : Assignment 32 :=
 fun i => (match j.val with
   | 0 => 16777216 | 1 => 33554432 | 2 => 67108864 | 3 => 134217728
   | 4 => 268435456 | 5 => 536870912 | 6 => 1073741824 | 7 => 2147483648
   | 8 => 452984832 | _ => 905969664 : Nat).testBit i.val
def quboBlockAuxIndex {m a : Nat} (block : Fin m) (i : Fin a) : Fin (a*m) :=
 ⟨a*block.val+i.val,by
   have hi := i.isLt; have hb := Nat.mul_le_mul_left a (show block.val+1≤m by have h := block.isLt; omega)
   simp only [Nat.mul_add,Nat.mul_one] at hb; omega⟩
layoutDecl def quboBlockWires {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (block : Fin m) : Fin (k+a) → Fin (n+a*m) :=
  fun i => if hi : i.val<k then inputIndex n (a*m) (wire block ⟨i.val,hi⟩)
    else auxIndex n (a*m) (quboBlockAuxIndex block
      ⟨i.val-k,by have hib := i.isLt; omega⟩)
def quboBlockTerms {n m k a : Nat} (wire : Fin m → Fin k → Fin n) (q : Fin m → Quadratic (k+a)) : List (QTerm (n+a*m)) := (List.finRange m).flatMap (fun block => reindexTerms (quboBlockWires wire block) (quadraticTermList (q block)))
def quboBlockQubo {n m k a : Nat} (wire : Fin m → Fin k → Fin n) (q : Fin m → Quadratic (k+a)) : Quadratic (n+a*m) := termsCompile (quboBlockTerms wire q)
def aesSboxLayerColumn (byte : Fin 16) : Fin 4 := ⟨byte.val/4,by have h := byte.isLt; omega⟩
layoutDecl def aesSboxLayerRow (byte : Fin 16) : Fin 4 := ⟨byte.val%4,Nat.mod_lt _ (by decide)⟩
def aesSboxLayerWires (byte : Fin 16) : Fin 16 → Fin 256 :=
 fun i => if hi : i.val<8 then inputIndex 128 128
   (aesRectBitIndex (aesSboxLayerColumn byte) (aesSboxLayerRow byte) ⟨7-i.val,by omega⟩)
 else auxIndex 128 128
   (aesRectBitIndex (aesSboxLayerColumn byte) (aesSboxLayerRow byte) ⟨15-i.val,by have h := i.isLt; omega⟩)
def aesSboxLayerQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (256+a*16) := quboBlockQubo aesSboxLayerWires (fun _ : Fin 16 => q)
layoutDecl def aesWordSboxWires (slot : Fin 4) : Fin 16 → Fin 64 :=
  fun i => if hi : i.val<8 then inputIndex 32 32
    (aesSourceStoredIndex slot ⟨7-i.val,by omega⟩)
  else auxIndex 32 32
    (aesSourceStoredIndex slot ⟨15-i.val,by have h := i.isLt; omega⟩)
def aesWordSboxQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (64+a*4) := quboBlockQubo aesWordSboxWires (fun _ : Fin 4 => q)
def quboRowWires {n m k : Nat} (lookup : Fin m → Fin k → Fin n) (row : Fin m) : Fin (k+1) → Fin (n+m) := Fin.cases (auxIndex n m row) (fun j => inputIndex n m (lookup row j))
def quboRowQubo {n m k : Nat} (lookup : Fin m → Fin k → Fin n) : Quadratic ((n+m)+xorOutputAuxiliaryCount k*m) := quboBlockQubo (quboRowWires lookup) (fun _ : Fin m => xorOutputQubo k)
def aesWordXorRowInput (row : Fin 32) (j : Fin 2) : Fin 64 := if j.val=0 then inputIndex 32 32 row else auxIndex 32 32 row
def aesWordXorQubo : Quadratic 128 := quboRowQubo aesWordXorRowInput
layoutDecl def quboLiftWires {n k a : Nat} (wire : Fin k → Fin n) :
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
sourceDecl def aesSourceKeyGroupCount : AesKeySize → Nat
  | .aes128 => 10
  | .aes192 => 8
  | .aes256 => 7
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
layoutDecl def aesKeyScheduleWordWires (size : AesKeySize) (entry : AesSourceKeyGroupEntry size) :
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
layoutDecl theorem aesMixForwardPaddedRows._proof_1 : @NeZero Nat Zero.ofOfNat0 (31+1) := ⟨by decide⟩
attribute [local instance] aesMixForwardPaddedRows._proof_1
def aesMixInversePaddedRows (row : Fin 32) : List (Fin 32) :=
  ([[5, 6, 7, 8, 13, 15, 16, 21, 22, 24, 29, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 8, 9, 13, 14, 15, 17, 21, 23, 25, 29, 30, 0, 0, 0, 0, 0, 0], [0, 1, 6, 9, 10, 14, 15, 16, 18, 22, 26, 30, 31, 0, 0, 0, 0, 0, 0], [0, 1, 2, 5, 6, 8, 10, 11, 13, 16, 17, 19, 21, 22, 23, 24, 27, 29, 31], [1, 2, 3, 5, 9, 11, 12, 13, 14, 15, 17, 18, 20, 21, 23, 25, 28, 29, 30], [2, 3, 4, 6, 10, 12, 13, 14, 15, 18, 19, 21, 22, 26, 29, 30, 31, 0, 0], [3, 4, 5, 7, 11, 13, 14, 15, 19, 20, 22, 23, 27, 30, 31, 0, 0, 0, 0], [4, 5, 6, 12, 14, 15, 20, 21, 23, 28, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 13, 14, 15, 16, 21, 23, 24, 29, 30, 0, 0, 0, 0, 0, 0, 0, 0], [1, 5, 6, 8, 13, 16, 17, 21, 22, 23, 25, 29, 31, 0, 0, 0, 0, 0, 0], [2, 6, 7, 8, 9, 14, 17, 18, 22, 23, 24, 26, 30, 0, 0, 0, 0, 0, 0], [0, 3, 5, 7, 8, 9, 10, 13, 14, 16, 18, 19, 21, 24, 25, 27, 29, 30, 31], [1, 4, 5, 6, 9, 10, 11, 13, 17, 19, 20, 21, 22, 23, 25, 26, 28, 29, 31], [2, 5, 6, 7, 10, 11, 12, 14, 18, 20, 21, 22, 23, 26, 27, 29, 30, 0, 0], [3, 6, 7, 11, 12, 13, 15, 19, 21, 22, 23, 27, 28, 30, 31, 0, 0, 0, 0], [4, 7, 12, 13, 14, 20, 22, 23, 28, 29, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 6, 8, 13, 21, 22, 23, 24, 29, 31, 0, 0, 0, 0, 0, 0, 0, 0], [1, 5, 7, 9, 13, 14, 16, 21, 24, 25, 29, 30, 31, 0, 0, 0, 0, 0, 0], [0, 2, 6, 10, 14, 15, 16, 17, 22, 25, 26, 30, 31, 0, 0, 0, 0, 0, 0], [0, 1, 3, 5, 6, 7, 8, 11, 13, 15, 16, 17, 18, 21, 22, 24, 26, 27, 29], [1, 2, 4, 5, 7, 9, 12, 13, 14, 17, 18, 19, 21, 25, 27, 28, 29, 30, 31], [2, 3, 5, 6, 10, 13, 14, 15, 18, 19, 20, 22, 26, 28, 29, 30, 31, 0, 0], [3, 4, 6, 7, 11, 14, 15, 19, 20, 21, 23, 27, 29, 30, 31, 0, 0, 0, 0], [4, 5, 7, 12, 15, 20, 21, 22, 28, 30, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 5, 7, 8, 13, 14, 16, 21, 29, 30, 31, 0, 0, 0, 0, 0, 0, 0, 0], [0, 1, 5, 6, 7, 9, 13, 15, 17, 21, 22, 24, 29, 0, 0, 0, 0, 0, 0], [1, 2, 6, 7, 8, 10, 14, 18, 22, 23, 24, 25, 30, 0, 0, 0, 0, 0, 0], [0, 2, 3, 5, 8, 9, 11, 13, 14, 15, 16, 19, 21, 23, 24, 25, 26, 29, 30], [1, 3, 4, 5, 6, 7, 9, 10, 12, 13, 15, 17, 20, 21, 22, 25, 26, 27, 29], [2, 4, 5, 6, 7, 10, 11, 13, 14, 18, 21, 22, 23, 26, 27, 28, 30, 0, 0], [3, 5, 6, 7, 11, 12, 14, 15, 19, 22, 23, 27, 28, 29, 31, 0, 0, 0, 0], [4, 6, 7, 12, 13, 15, 20, 23, 28, 29, 30, 0, 0, 0, 0, 0, 0, 0, 0]] : List (List (Fin 32))).getD row.val []
def aesMixInversePaddedInput (row : Fin 32) (j : Fin 19) : Fin 32 := (aesMixInversePaddedRows row).getD j.val 0
def aesMixInverseColumnQubo : Quadratic 192 := quboRowQubo aesMixInversePaddedInput
def aesMixLayerBitIndex (column : Fin 4) (i : Fin 32) : Fin 128 := aesRectBitIndex column (aesColumnRow i) (aesColumnBit i)
layoutDecl def aesMixLayerWires (column : Fin 4) (i : Fin 64) : Fin 256 :=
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
layoutDecl def aesSourceInverseLastRoundAddWires (i : Fin 384) : Fin 512 :=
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
layoutDecl def aesCipherRoundWires (size : AesKeySize) (round : Fin (aesRoundCount size+1)) :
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
def aesInverseNormalLogicalPolynomial {a : Nat} (q : Quadratic (16+a)) : Quadratic (640+((a*16+512)+128)) := quboSharedPair (n:=640) (a:=a*16+512) (b:=128) (quboSharedPair (n:=640) (a:=a*16) (b:=512) (quboLiftQubo (a:=a*16) aesSourceInverseRoundSubWires (aesSboxLayerQubo q)) aesSourceInverseRoundMixLift) aesSourceInverseRoundAddLift
def aesInverseLastLogicalPolynomial {a : Nat} (q : Quadratic (16+a)) : Quadratic (512+(a*16+128)) := quboSharedPair (n:=512) (a:=a*16) (b:=128) (quboLiftQubo (a:=a*16) aesSourceInverseLastRoundSubWires (aesSboxLayerQubo q)) aesSourceInverseLastRoundAddLift
def aesInverseNormalPolynomial {a : Nat} (q : Quadratic (16+a)) : Quadratic (384+(256+((a*16+512)+128))) := existentialPrimaryQubo 384 256 ((a*16+512)+128) (aesInverseNormalLogicalPolynomial q)
def aesInverseLastPolynomial {a : Nat} (q : Quadratic (16+a)) : Quadratic (384+(128+(a*16+128))) := existentialPrimaryQubo 384 128 (a*16+128) (aesInverseLastLogicalPolynomial q)
def aesInverseRoundLocalPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) (round : Fin (aesRoundCount size+1)) : PolynomialConstraint 384 := if round.val=0 then ⟨128,aesAddRoundKeyQubo⟩ else if round.val=aesRoundCount size then ⟨128+(a*16+128),aesInverseLastPolynomial q⟩ else ⟨256+((a*16+512)+128),aesInverseNormalPolynomial q⟩
def aesInverseRoundPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) (round : Fin (aesRoundCount size+1)) : PolynomialConstraint (aesCipherLogicalCount size) := polynomialConstraintPullback (aesCipherRoundWires size round) (aesInverseRoundLocalPolynomialData q size round)
def aesInverseRoundsPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) : List (PolynomialConstraint (aesCipherLogicalCount size)) := List.ofFn (aesInverseRoundPolynomialData q size)
def aesCipherKeyPolynomialData {a : Nat} (q : Quadratic (16+a)) (size : AesKeySize) : List (PolynomialConstraint (aesCipherLogicalCount size)) := (aesKeySchedulePolynomialData q size).map (polynomialConstraintPullback (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)))
def aesInverseCipherPolynomialData {a b : Nat} (key : Quadratic (16+a)) (byte : Quadratic (16+b)) (size : AesKeySize) : List (PolynomialConstraint (aesCipherLogicalCount size)) := aesCipherKeyPolynomialData key size ++ aesInverseRoundsPolynomialData byte size
def polynomialFamilyAuxiliaryCount {n : Nat} : List (PolynomialConstraint n) → Nat
  | [] => 0
  | c::cs => c.auxiliaryCount+polynomialFamilyAuxiliaryCount cs
def polynomialFamilyTerms {n : Nat} : (cs : List (PolynomialConstraint n)) →
    List (QTerm (n+polynomialFamilyAuxiliaryCount cs))
  | [] => []
  | c::cs =>
    reindexTerms (familyLeftWires n c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs))
      (quadraticTermList c.qubo) ++
    reindexTerms (familyTailWires n c.auxiliaryCount (polynomialFamilyAuxiliaryCount cs))
      (polynomialFamilyTerms cs)
def polynomialFamilyQubo {n : Nat} (cs : List (PolynomialConstraint n)) := termsCompile (polynomialFamilyTerms cs)
abbrev aesCipherExternalCount (size : AesKeySize) : Nat := aesKeyWords size*32+256
abbrev aesCipherIntermediateCount (size : AesKeySize) : Nat :=
  (aesExpandedWordCount size-aesKeyWords size)*32+aesRoundCount size*128
def aesCipherFlatLogicalIndex (size : AesKeySize) (i : Nat) : Nat :=
  if i<aesExpandedWordCount size*32 then
    if i<aesKeyWords size*32 then i
    else aesCipherExternalCount size+(i-aesKeyWords size*32)
  else if i-aesExpandedWordCount size*32<128 then aesKeyWords size*32+(i-aesExpandedWordCount size*32)
  else if (aesRoundCount size+1)*128≤i-aesExpandedWordCount size*32 then
    aesKeyWords size*32+128+(i-aesExpandedWordCount size*32-(aesRoundCount size+1)*128)
  else aesCipherExternalCount size+(aesExpandedWordCount size-aesKeyWords size)*32+
    (i-aesExpandedWordCount size*32-128)
local macro "flatCases" : tactic =>
  `(tactic| (simp only [aesCipherFlatLogicalIndex] at *; split_ifs at * <;>
    simp only [aesCipherLogicalCount, aesCipherStateCount, aesExpandedWordCount, aesCipherExternalCount,
      aesCipherIntermediateCount, aesKeyWords, aesRoundCount, Nat.reduceAdd, Nat.reduceSub, Nat.reduceMul] at * <;> omega))
theorem aes_cipher_flat_logical_index_bound (size : AesKeySize) (i : Nat)
    (hi : i<aesCipherLogicalCount size) :
    aesCipherFlatLogicalIndex size i<aesCipherExternalCount size+aesCipherIntermediateCount size := by cases size <;> flatCases
def aesCipherFlatLogicalWires (size : AesKeySize) :
    Fin (aesCipherLogicalCount size) → Fin (aesCipherExternalCount size+aesCipherIntermediateCount size) :=
  fun i => ⟨aesCipherFlatLogicalIndex size i.val,aes_cipher_flat_logical_index_bound size i.val i.isLt⟩
def aesInverseCipherPolynomialFlatQubo {a b : Nat}
    (key : Quadratic (16+a)) (byte : Quadratic (16+b)) (size : AesKeySize) :=
  existentialPrimaryQubo (aesCipherExternalCount size) (aesCipherIntermediateCount size)
    (polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size))
    (pullbackPrimaryQubo
      (aesCipherExternalCount size+aesCipherIntermediateCount size) (aesCipherLogicalCount size)
      (polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData key byte size))
      (aesCipherFlatLogicalWires size)
      (polynomialFamilyQubo (aesInverseCipherPolynomialData key byte size)))

def quadEnergy {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + (∑ i, q.linear i * bit (x i)) +
    ∑ i, ∑ j, (if i.val < j.val then q.pair i j else 0) * bit (x i) * bit (x j)

def termEnergy {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : Int := (ts.map (termEval x)).sum
theorem term_energy_flatMap {n : Nat} {α : Type} (xs : List α)
    (f : α → List (QTerm n)) (x : Assignment n) :
    termEnergy (xs.flatMap f) x = (xs.map (fun i => termEnergy (f i) x)).sum := by
  simp only [termEnergy, List.flatMap_def, List.map_flatten, List.sum_flatten,
    List.map_map, Function.comp_def]
private theorem append_score {n : Nat} (x : Assignment n) (a b : List (QTerm n)) :
    termEnergy (a ++ b) x = termEnergy a x + termEnergy b x := by simp [termEnergy]
private theorem pair_energy {n : Nat} (x : Assignment n) (c : Int) (i j : Fin n)
    (order : i.val < j.val) : quadEnergy (quadPair c i j) x = c * bit (x i) * bit (x j) := by
  have term (u v : Fin n) : (u < v ∧ u = i ∧ v = j) ↔ u = i ∧ v = j := by
    exact ⟨And.right, fun ⟨rfl,rfl⟩ => ⟨order,rfl,rfl⟩⟩
  simp [quadEnergy, quadPair, ite_mul, ← ite_and, term]
  simp [ite_and, Finset.sum_ite_irrel]
private theorem single_term_energy {n : Nat} (x : Assignment n) (t : QTerm n) :
    quadEnergy (termCompile t) x = termEval x t := by
  have linear (c : Int) (i : Fin n) : quadEnergy (quadLinear c i) x = c * bit (x i) := by
    simp [quadEnergy, quadLinear, ite_mul]
  cases t with
  | constant c => simp [quadEnergy, termCompile, quadConstant, termEval]
  | linear c i => exact linear c i
  | product c i j =>
    simp only [termCompile, termEval]
    split
    · subst j
      cases h : x i <;> simp [linear, h, bit]
    · split
      · rw [pair_energy _ _ _ _ (by assumption)]
      · have ord : j.val < i.val := by
          have neq : i.val ≠ j.val := fun e => ‹i ≠ j› (Fin.ext e)
          omega
        rw [pair_energy _ _ _ _ ord]
        ac_rfl

theorem compile_energy {n : Nat} (ts : List (QTerm n)) (x : Assignment n) :
    quadEnergy (termsCompile ts) x = termEnergy ts x := by
  have add (p q : Quadratic n) : quadEnergy (quadAdd p q) x = quadEnergy p x + quadEnergy q x := by
    simp only [quadEnergy, quadAdd, ite_add_zero, add_mul, Finset.sum_add_distrib]
    omega
  induction ts with
  | nil => simp [termsCompile, quadEnergy, quadZero, termEnergy]
  | cons t ts ih => simp only [termsCompile, add, single_term_energy, ih, termEnergy, List.map_cons, List.sum_cons]

theorem quadratic_list_energy {n : Nat} (q : Quadratic n) (x : Assignment n) :
    termEnergy (quadraticTermList q) x = quadEnergy q x := by
  simp [quadraticTermList, termEnergy, List.flatMap_def, List.map_flatten, List.sum_flatten,
    List.map_ofFn, List.sum_ofFn, Function.comp_def, termEval, quadEnergy, add_assoc]

theorem reindex_energy {n m : Nat} (w : Fin n → Fin m) (ts : List (QTerm n)) (x : Assignment m) :
    termEnergy (reindexTerms w ts) x = termEnergy ts (x ∘ w) := by
  simp only [termEnergy, reindexTerms, List.map_map]
  congr 1
  exact List.map_congr_left fun t _ => by cases t <;> rfl

local notation "coreIntSum" =>
  @List.sum Int Int.instAdd (@Zero.ofOfNat0 Int (@instOfNat (nat_lit 0)))

def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + coreIntSum (List.ofFn fun i => q.linear i * bit (x i)) +
    coreIntSum (List.ofFn fun i => coreIntSum (List.ofFn fun j =>
      if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0))

private theorem eval_eq_energy {n : Nat} (q : Quadratic n) (x : Assignment n) :
    q.eval x = quadEnergy q x := by
  simp only [Quadratic.eval, quadEnergy, List.sum_ofFn, ite_mul, zero_mul]


def termsEval {n : Nat} (ts : List (QTerm n)) (x : Assignment n) : Int :=
  termEnergy ts x

private theorem termsCompile_correct {n : Nat} (ts : List (QTerm n)) (x : Assignment n) :
    (termsCompile ts).eval x = termsEval ts x :=
  (eval_eq_energy _ _).trans (compile_energy ts x)

private theorem termsEval_append {n : Nat} (ts us : List (QTerm n)) (x : Assignment n) :
    termsEval (ts ++ us) x = termsEval ts x + termsEval us x :=
  append_score x ts us

private theorem quadratic_term_list_eval {n : Nat} (q : Quadratic n) (x : Assignment n) :
    termsEval (quadraticTermList q) x = q.eval x :=
  (quadratic_list_energy q x).trans (eval_eq_energy q x).symm

private theorem reindex_terms_eval {n m : Nat} (w : Fin n → Fin m) (ts : List (QTerm n))
    (x : Assignment m) :
    termsEval (reindexTerms w ts) x = termsEval ts (fun i => x (w i)) :=
  reindex_energy w ts x

def Nonnegative {X A : Type} (energy : X → A → Int) : Prop := ∀ x a, 0 ≤ energy x a

structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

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
      simp [constraintFamilyQubo,constraintFamilyTerms,termsCompile_correct,termsEval,termEnergy]
    · intro x
      constructor
      · intro _ c hc
        cases hc
      · intro _
        exact ⟨fun _ => false,by
          simp [constraintFamilyQubo,constraintFamilyTerms,termsCompile_correct,termsEval,termEnergy]⟩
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

theorem pullback_primary_assignment (n k m : Nat) (w : Fin k → Fin n)
    (x : Assignment n) (s : Assignment m) :
    (fun i => joinAssignment x s (pullbackPrimaryWires n k m w i)) =
      joinAssignment (fun i => x (w i)) s := by
  funext i
  by_cases hi : i.val < k
  · simp [pullbackPrimaryWires,hi,joinAssignment,inputIndex]
  · have hn : ¬ n+(i.val-k) < n := by omega
    simp [pullbackPrimaryWires,hi,joinAssignment,auxIndex,hn]

theorem pullback_primary_qubo_eval (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (x : Assignment n) (s : Assignment m) :
    (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s) =
      q.eval (joinAssignment (fun i => x (w i)) s) := by
  rw [pullbackPrimaryQubo,termsCompile_correct,reindex_terms_eval,
    pullback_primary_assignment,quadratic_term_list_eval]

theorem pullback_primary_encodes (n k m : Nat) (w : Fin k → Fin n)
    (q : Quadratic (k+m)) (relation : Assignment k → Prop)
    (he : Encodes (fun (z : Assignment k) (s : Assignment m) =>
      q.eval (joinAssignment z s)) relation) :
    Encodes (fun (x : Assignment n) (s : Assignment m) =>
      (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s))
      (fun x => relation (fun i => x (w i))) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (pullbackPrimaryQubo n k m w q).eval (joinAssignment x s)
    rw [pullback_primary_qubo_eval]
    exact he.nonnegative (fun i => x (w i)) s
  · intro x
    simp only [pullback_primary_qubo_eval]
    exact he.zero_iff (fun i => x (w i))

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


def CompiledConstraint.polynomialData {n : Nat} (c : CompiledConstraint n) :
    PolynomialConstraint n := ⟨c.auxiliaryCount,c.qubo⟩

theorem polynomial_family_data_packet {n : Nat} (cs : List (CompiledConstraint n)) :
    (⟨polynomialFamilyAuxiliaryCount (cs.map CompiledConstraint.polynomialData),
      polynomialFamilyTerms (cs.map CompiledConstraint.polynomialData)⟩ :
      (a : Nat) × List (QTerm (n+a))) =
    ⟨constraintFamilyAuxiliaryCount cs,constraintFamilyTerms cs⟩ := by
  induction cs with
  | nil => rfl
  | cons c cs ih =>
    let prepend (p : (a : Nat) × List (QTerm (n+a))) :
        (a : Nat) × List (QTerm (n+a)) :=
      ⟨c.auxiliaryCount+p.1,
        reindexTerms (familyLeftWires n c.auxiliaryCount p.1) (quadraticTermList c.qubo) ++
          reindexTerms (familyTailWires n c.auxiliaryCount p.1) p.2⟩
    exact congrArg prepend ih

def aesCipherUnflattenLogical (size : AesKeySize)
    (flat : Assignment (aesCipherExternalCount size+aesCipherIntermediateCount size)) :
    Assignment (aesCipherLogicalCount size) :=
  fun i => flat (aesCipherFlatLogicalWires size i)

/-- The selected forward byte polynomial for the inverse-cipher key schedule. -/
def inverse34SelectedForwardQuboWith (forward0 forward4 : Quadratic (16+94))
    (size : AesKeySize) : Quadratic (16+94) :=
  AesKeySize.casesOn size forward4 forward4 forward0

/-- The full flattened inverse-cipher polynomial, with its three selected byte polynomials
supplied as parameters. The key schedule, round maps, dimensions and clauses are fixed. -/
def inverse34SelectedLayoutQuboWith (forward0 forward4 : Quadratic (16+94))
    (inverse34 : Quadratic (16+125)) (size : AesKeySize) :=
  aesInverseCipherPolynomialFlatQubo (inverse34SelectedForwardQuboWith forward0 forward4 size)
    inverse34 size

/-- Project only the intermediate wires, using the exact paper permutation. -/
def inverse34ProjectedTraceWith (size : AesKeySize)
    (trace : Assignment (aesCipherLogicalCount size) → Prop)
    (x : Assignment (aesCipherExternalCount size)) : Prop :=
  ∃ r : Assignment (aesCipherIntermediateCount size),
    trace (aesCipherUnflattenLogical size (joinAssignment x r))

/-- The selected full integer energy at its exact visible and auxiliary arities. -/
def inverse34PackedEnergyWith (forward0 forward4 : Quadratic (16+94))
    (inverse34 : Quadratic (16+125)) (size : AesKeySize)
    (x : Assignment (aesCipherExternalCount size))
    (s : Assignment (aesCipherIntermediateCount size +
      polynomialFamilyAuxiliaryCount (aesInverseCipherPolynomialData
        (inverse34SelectedForwardQuboWith forward0 forward4 size) inverse34 size))) : Int :=
  (inverse34SelectedLayoutQuboWith forward0 forward4 inverse34 size).eval (joinAssignment x s)

theorem inverse34_flattened_trace_from_exact_constraints
    (forward0 forward4 : Quadratic (16+94)) (inverse34 : Quadratic (16+125)) (size : AesKeySize)
    (cs : List (CompiledConstraint (aesCipherLogicalCount size)))
    (layout : cs.map CompiledConstraint.polynomialData =
      aesInverseCipherPolynomialData (inverse34SelectedForwardQuboWith forward0 forward4 size) inverse34 size)
    (trace : Assignment (aesCipherLogicalCount size) → Prop)
    (semantics : ∀ z, (∀ c ∈ cs, c.relation z) ↔ trace z) :
    Encodes (inverse34PackedEnergyWith forward0 forward4 inverse34 size)
      (inverse34ProjectedTraceWith size trace) := by
  let data := aesInverseCipherPolynomialData
    (inverse34SelectedForwardQuboWith forward0 forward4 size) inverse34 size
  have each := constraint_family_encodes cs
  let familyEncodes (p : (a : Nat) × List (QTerm (aesCipherLogicalCount size+a))) :=
    Encodes (fun x s => (termsCompile p.2).eval (joinAssignment x s)) trace
  have semantic : familyEncodes ⟨constraintFamilyAuxiliaryCount cs, constraintFamilyTerms cs⟩ :=
    ⟨each.nonnegative, fun z => (each.zero_iff z).trans (semantics z)⟩
  have hp := polynomial_family_data_packet cs
  rw [layout] at hp
  have logical :
      Encodes (fun x s => (polynomialFamilyQubo data).eval (joinAssignment x s)) trace :=
    (congrArg familyEncodes hp).mpr semantic
  exact existential_primary_encodes _ _ _ _ _
    (pullback_primary_encodes _ _ _ (aesCipherFlatLogicalWires size) _ trace logical)

theorem inverse34_encoded_trace_readouts {X A : Type} (energy : X → A → Int)
    (trace encrypt decrypt : X → Prop)
    (traceToEncrypt : ∀ x, trace x ↔ encrypt x)
    (encryptToDecrypt : ∀ x, encrypt x ↔ decrypt x)
    (h : Encodes energy trace) :
    Encodes energy encrypt ∧ Encodes energy decrypt :=
  ⟨⟨h.nonnegative, fun x => (h.zero_iff x).trans (traceToEncrypt x)⟩,
   ⟨h.nonnegative, fun x => ((h.zero_iff x).trans (traceToEncrypt x)).trans (encryptToDecrypt x)⟩⟩

theorem inverse34_transport_encoding {n a b : Nat} {q : Quadratic (n+a)} {p : Quadratic (n+b)}
    (width : a = b) (polynomial : HEq q p) (relation : Assignment n → Prop)
    (h : Encodes (fun x s => q.eval (joinAssignment x s)) relation) :
    Encodes (fun x s => p.eval (joinAssignment x s)) relation := by
  cases width
  cases eq_of_heq polynomial
  exact h

end CryptoQUBO
