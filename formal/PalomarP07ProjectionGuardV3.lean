module
public import Std
import Lean.Meta.Tactic.AuxLemma
import Lean.Elab.Command
public import Mathlib.Tactic.FinCases
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith
public import Mathlib.Data.Fintype.Pi
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
public import Mathlib.Algebra.BigOperators.Ring.List
public import Mathlib.Algebra.Order.Ring.Abs
public import Mathlib.Algebra.Order.Ring.Unbundled.Basic
public import Mathlib.Algebra.Order.BigOperators.Group.List
@[expose] public section
set_option autoImplicit false
set_option linter.unusedVariables false
set_option maxRecDepth 4096
set_option maxHeartbeats 400000
set_option Elab.async false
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
abbrev registerWidth (cap : Nat) : Nat := if cap = 0 then 0 else cap.log2 + 1
def populationAffine {total : Nat} : (arity : Nat) → (Fin arity → Fin total) → Affine total
  | 0, _ => []
  | arity + 1, embed => .linear 1 (embed 0) ::
      populationAffine arity (fun i => embed i.succ)
def binaryAffine {total : Nat} : (width : Nat) → (Fin width → Fin total) → Affine total | 0, _ => [] | width + 1, embed => .linear 1 (embed 0) :: affineScale 2 (binaryAffine width (fun i => embed i.succ))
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
def scaleTerm {n : Nat} (weight : Int) : QTerm n → QTerm n :=
  fun x => reindexTerm.match_1 (fun _ => QTerm n) x
    (fun v => .constant (weight * v))
    (fun v i => .linear (weight * v) i)
    (fun v i j => .product (weight * v) i j)
def scaleTerms {n : Nat} (weight : Int) (ts : List (QTerm n)) : List (QTerm n) := ts.map (scaleTerm weight)
def xagDominanceWeight (bound : Nat) : Int := (bound/2+1 : Nat)
def xagSupportAffine {n : Nat} (support : List (Fin n)) : Affine n := support.map (fun i => LTerm.linear 1 i)
structure XagMaterializedFactor (n : Nat) where
 support : List (Fin n)
 constant : Bool
 quotient : Fin (registerWidth (support.length/2)) → Fin n
def xagFactorAffine {n : Nat} (f : XagMaterializedFactor n) : Affine n := if f.constant then [.constant 1] ++ affineScale (-1) (xagSupportAffine f.support) ++ affineScale 2 (binaryAffine (registerWidth (f.support.length/2)) f.quotient) else xagSupportAffine f.support ++ affineScale (-2) (binaryAffine (registerWidth (f.support.length/2)) f.quotient)
def xagSquareTerms {n : Nat} (row : Affine n) : List (QTerm n) := affineProduct row row
def xagSquareRowsTerms {n : Nat} : List (Affine n) → List (QTerm n) | [] => [] | row::rows => xagSquareTerms row ++ xagSquareRowsTerms rows
def xagAffineRangeTerms {n : Nat} (row : Affine n) : List (QTerm n) := affineProduct row row ++ affineProduct (affineScale (-1) row) [.constant 1]
def xagAffineRangesTerms {n : Nat} : List (Affine n) → List (QTerm n) | [] => [] | row::rows => xagAffineRangeTerms row ++ xagAffineRangesTerms rows
structure XagFactoredGate (n : Nat) where
 left : XagMaterializedFactor n
 right : XagMaterializedFactor n
 output : Fin n
def xagFactoredGateTerms {n : Nat} (g : XagFactoredGate n) : List (QTerm n) := affineProduct (xagFactorAffine g.left) (xagFactorAffine g.right) ++ scaleTerms (-2) (affineProduct (xagFactorAffine g.left) [.linear 1 g.output]) ++ scaleTerms (-2) (affineProduct (xagFactorAffine g.right) [.linear 1 g.output]) ++ [.linear 3 g.output]
def xagFactoredAtomTerms {n : Nat} : List (XagFactoredGate n) → List (QTerm n) | [] => [] | g::gs => xagFactoredGateTerms g ++ xagFactoredAtomTerms gs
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
def xagDirectAssemblyQubo {n : Nat} (q : Quadratic n)
    (ranges outputs : List (Affine n)) (bound : Nat) : Quadratic n :=
  quadAdd q (termsCompile (xagSquareRowsTerms outputs ++
    scaleTerms (xagDominanceWeight bound) (xagAffineRangesTerms ranges)))
def xagDirectFactoredProgramQubo {n : Nat} (gates : List (XagFactoredGate n))
    (cache : List (XagMaterializedFactor n)) (outputs : List (Affine n))
    (bound : Nat) : Quadratic n :=
  xagDirectAssemblyQubo (termsCompile (xagFactoredAtomTerms gates))
    (cache.map xagFactorAffine) outputs bound

def paperInverse34ProgramQubo : Quadratic 141 :=
  xagDirectFactoredProgramQubo optimizedInverse34LayoutGates optimizedInverse34LayoutCache
    (List.ofFn optimizedInverse34PhysicalSourceOutputAffineAt) 6520
end CryptoQUBO

namespace CryptoQUBO

def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + @List.sum Int Int.instAdd (Zero.ofOfNat0 : Zero Int)
    (List.ofFn fun i => q.linear i * bit (x i)) +
    @List.sum Int Int.instAdd (Zero.ofOfNat0 : Zero Int) (List.ofFn fun i =>
      @List.sum Int Int.instAdd (Zero.ofOfNat0 : Zero Int) (List.ofFn fun j =>
        if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0))

def Nonnegative {X A : Type} (energy : X → A → Int) : Prop :=
  ∀ x a, 0 ≤ energy x a
structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x
def joinAssignment {arity aux : Nat} (x : Assignment arity) (s : Assignment aux) :
    Assignment (arity + aux) := fun i =>
  if h : i.val < arity then x ⟨i.val, h⟩ else
    s ⟨i.val - arity, by have hi := i.isLt; omega⟩

section
attribute [local instance 2000] instPowNat
abbrev AesByte := Fin 256
def aesByteFromNat (n : Nat) : AesByte := ⟨n % 256,Nat.mod_lt n (by decide)⟩
def aesByteXor (a b : AesByte) : AesByte := aesByteFromNat (Nat.xor a.val b.val)

def aesCarrylessProduct (a b : AesByte) : Nat :=
  (List.range 8).foldl (fun acc i =>
    Nat.xor acc (if b.val.testBit i then a.val * 2^i else 0)) 0
def aesPolynomialReduce (p : Nat) : Nat :=
  (List.range 7).foldl (fun acc i =>
    let k := 14-i
    if acc.testBit k then Nat.xor acc (283 * 2^(k-8)) else acc) p
def aesPolynomialMul (a b : AesByte) : AesByte :=
  aesByteFromNat (aesPolynomialReduce (aesCarrylessProduct a b))

def aesPowerBits : Nat → AesByte → Nat → AesByte → AesByte
  | 0,_,_,acc => acc
  | k+1,base,e,acc =>
    aesPowerBits k (aesPolynomialMul base base) (e / 2)
      (if e.testBit 0 then aesPolynomialMul acc base else acc)
def aesPolynomialPow (a : AesByte) (e : Nat) : AesByte := aesPowerBits (e.log2+1) a e 1
def aesPolynomialInv (a : AesByte) : AesByte :=
  if a.val = 0 then 0 else aesPolynomialPow a 254

def aesInverseLinearBit (a : AesByte) (i : Nat) : Bool :=
  Bool.xor (a.val.testBit ((i+2)%8))
    (Bool.xor (a.val.testBit ((i+5)%8)) (a.val.testBit ((i+7)%8)))
def aesInverseLinear (a : AesByte) : AesByte :=
  aesByteFromNat (@List.sum Nat instAddNat (Zero.ofOfNat0 : Zero Nat)
    (List.ofFn fun (i : Fin 8) => if aesInverseLinearBit a i.val then 2^i.val else 0))
def aesInverseAffine (a : AesByte) : AesByte := aesInverseLinear (aesByteXor a 99)
def aesReferenceInverseSbox (a : AesByte) : AesByte := aesPolynomialInv (aesInverseAffine a)

def natBit (b : Bool) : Nat := if b then 1 else 0
def binaryValue : (width : Nat) → Assignment width → Nat
  | 0, _ => 0
  | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)
theorem binaryValue_bound (width : Nat) (x : Assignment width) :
    binaryValue width x < 2 ^ width := by
  induction width with
  | zero => simp [binaryValue]
  | succ width ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp only [binaryValue, hb, natBit, Bool.false_eq_true,
      ↓reduceIte, Nat.pow_succ] <;> omega
def binaryEncode (width : Nat) (x : Assignment width) : Fin (2 ^ width) :=
  ⟨binaryValue width x, binaryValue_bound width x⟩
def aesMsbAssignment (a : AesByte) : Assignment 8 :=
  fun i => a.val.testBit (7-i.val)
def aesMsbReverse (x : Assignment 8) : Assignment 8 :=
  fun i => x ⟨7-i.val,by have hi := i.isLt; omega⟩
def aesMsbByte (x : Assignment 8) : AesByte :=
  binaryEncode 8 (aesMsbReverse x)

set_option maxHeartbeats 3000000 in
theorem aes_msb_byte_assignment (a : AesByte) :
    aesMsbByte (aesMsbAssignment a) = a := by
  have h : ∀ a : AesByte, aesMsbByte (aesMsbAssignment a) = a := by decide
  exact h a

set_option maxRecDepth 8192 in
set_option maxHeartbeats 5000000 in
theorem aes_msb_assignment_byte (x : Assignment 8) : aesMsbAssignment (aesMsbByte x) = x := by
  have inverse : ∀ a : Assignment 8, ∀ i : Fin 8, aesMsbAssignment (aesMsbByte a) i = a i := by
    decide +kernel
  exact funext (inverse x)
end
theorem bit_idempotent (b : Bool) : bit b * bit b = bit b := by cases b <;> decide

open scoped BigOperators
private theorem eval_as_sum {n : Nat} (q : Quadratic n) (x : Assignment n) :
    q.eval x = q.constant + (∑ i, q.linear i * bit (x i)) +
      ∑ i, ∑ j, if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0 := by
  simp only [Quadratic.eval, List.sum_ofFn]
theorem quadAdd_eval {n : Nat} (a b : Quadratic n) (x : Assignment n) :
    (quadAdd a b).eval x = a.eval x + b.eval x := by
  have splitPair (i j : Fin n) :
      (if i.val < j.val then (a.pair i j + b.pair i j) * bit (x i) * bit (x j) else 0) =
      (if i.val < j.val then a.pair i j * bit (x i) * bit (x j) else 0) +
      (if i.val < j.val then b.pair i j * bit (x i) * bit (x j) else 0) := by
    split <;> simp [*, add_mul]
  simp only [eval_as_sum, quadAdd, splitPair]
  simp only [add_mul, Finset.sum_add_distrib]
  ring
theorem quadLinear_eval {n : Nat} (value : Int) (i : Fin n) (x : Assignment n) :
    (quadLinear value i).eval x = value * bit (x i) := by
  simp [eval_as_sum, quadLinear, ite_mul]
theorem quadPair_eval {n : Nat} (value : Int) (i j : Fin n)
    (hij : i.val < j.val) (x : Assignment n) :
    (quadPair value i j).eval x = value * bit (x i) * bit (x j) := by
  have term (u v : Fin n) :
      (if u.val < v.val then (if u = i ∧ v = j then value else 0) * bit (x u) * bit (x v) else 0) =
      if u = i then (if v = j then value * bit (x u) * bit (x v) else 0) else 0 := by
    by_cases hu : u = i <;> by_cases hv : v = j <;> simp [hu, hv, hij]
  have row (u : Fin n) :
      (∑ v : Fin n, if u = i then (if v = j then value * bit (x u) * bit (x v) else 0) else 0) =
      if u = i then value * bit (x u) * bit (x j) else 0 := by
    by_cases hu : u = i <;> simp [hu]
  simp only [eval_as_sum, quadPair, term, row, zero_mul, Finset.sum_const_zero,
    Fintype.sum_ite_eq', zero_add]
theorem termCompile_correct {n : Nat} (t : QTerm n) (x : Assignment n) :
    (termCompile t).eval x = termEval x t := by
  cases t with
  | constant value => simp [termCompile, termEval, eval_as_sum, quadConstant]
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

theorem termsCompile_correct {n : Nat} (ts : List (QTerm n)) (x : Assignment n) :
    (termsCompile ts).eval x = termsEval ts x := by
  induction ts with
  | nil => simp [termsCompile, termsEval, eval_as_sum, quadZero]
  | cons t ts ih =>
    simp [termsCompile, termsEval, quadAdd_eval, termCompile_correct, ih]

def affineEval {n : Nat} (a : Affine n) (x : Assignment n) : Int :=
  (a.map (linearTermEval x)).sum
theorem affineEval_append {n : Nat} (a b : Affine n) (x : Assignment n) :
    affineEval (a ++ b) x = affineEval a x + affineEval b x := by
  simp [affineEval, List.sum_append]
theorem linearTermScale_eval {n : Nat} (scale : Int) (t : LTerm n) (x : Assignment n) :
    linearTermEval x (linearTermScale scale t) = scale * linearTermEval x t := by
  cases t <;> simp [linearTermScale, linearTermEval, Int.mul_assoc]
theorem affineScale_eval {n : Nat} (scale : Int) (a : Affine n) (x : Assignment n) :
    affineEval (affineScale scale a) x = scale * affineEval a x := by
  simp only [affineEval, affineScale, List.map_map, Function.comp_def,
    linearTermScale_eval, List.sum_map_mul_left]
theorem multiplyLinearTerms_correct {n : Nat} (a b : LTerm n) (x : Assignment n) :
    termEval x (multiplyLinearTerms a b) = linearTermEval x a * linearTermEval x b := by
  cases a <;> cases b <;>
    simp [multiplyLinearTerms, termEval, linearTermEval,
      Int.mul_comm, Int.mul_left_comm]
theorem termsEval_append {n : Nat} (a b : List (QTerm n)) (x : Assignment n) :
    termsEval (a ++ b) x = termsEval a x + termsEval b x := by
  simp [termsEval, List.sum_append]
theorem affineProduct_row {n : Nat} (a : LTerm n) (b : Affine n) (x : Assignment n) :
    termsEval (b.map (multiplyLinearTerms a)) x = linearTermEval x a * affineEval b x := by
  simp only [termsEval, affineEval, List.map_map, Function.comp_def,
    multiplyLinearTerms_correct, List.sum_map_mul_left]

theorem affineProduct_eval {n : Nat} (a b : Affine n) (x : Assignment n) :
    termsEval (affineProduct a b) x = affineEval a x * affineEval b x := by
  induction a with
  | nil => simp [affineProduct, termsEval, affineEval]
  | cons t ts ih =>
    change termsEval (b.map (multiplyLinearTerms t) ++ affineProduct ts b) x =
      (linearTermEval x t + affineEval ts x) * affineEval b x
    rw [termsEval_append, affineProduct_row, ih, Int.add_mul]
theorem scale_term_eval {n : Nat} (weight : Int) (t : QTerm n) (x : Assignment n) :
    termEval x (scaleTerm weight t) = weight * termEval x t := by
  cases t <;> simp [scaleTerm,termEval,Int.mul_assoc]
theorem scale_terms_eval {n : Nat} (weight : Int) (ts : List (QTerm n))
    (x : Assignment n) :
    termsEval (scaleTerms weight ts) x = weight * termsEval ts x := by
  simp only [termsEval, scaleTerms, List.map_map, Function.comp_def,
    scale_term_eval, List.sum_map_mul_left]
theorem affineEval_nil (n : Nat) (x : Assignment n) : affineEval ([] : Affine n) x = 0 := rfl
theorem affineEval_cons {n : Nat} (t : LTerm n) (ts : Affine n) (x : Assignment n) :
    affineEval (t :: ts) x = linearTermEval x t + affineEval ts x := rfl
def xagSupportParity {n : Nat} (support : List (Fin n)) (z : Assignment n) : Bool :=
  match support with
  | [] => false
  | i::is => Bool.xor (z i) (xagSupportParity is z)
def xagIntegerBit (u : Int) : Bool := decide (u=1)
def xagIntegerAndPenalty (a b : Int) (output : Bool) : Int :=
  a*b-2*a*bit output-2*b*bit output+3*bit output
theorem xag_integer_and_penalty_correct (a b : Int) (output : Bool)
    (ha : a=0 ∨ a=1) (hb : b=0 ∨ b=1) :
    0 ≤ xagIntegerAndPenalty a b output ∧
      (xagIntegerAndPenalty a b output=0 ↔
        output=(xagIntegerBit a && xagIntegerBit b)) := by
  rcases ha with ha|ha <;> rcases hb with hb|hb <;>
    rw [ha,hb] <;> cases output <;> decide
def xagSupportPopulation {n : Nat} (support : List (Fin n)) (z : Assignment n) : Nat :=
  (support.map (fun i => natBit (z i))).sum
def xagFactorParity {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) : Bool :=
  Bool.xor (xagSupportParity f.support z) f.constant

theorem xag_factored_gate_terms_eval {n : Nat} (g : XagFactoredGate n)
    (z : Assignment n) :
    termsEval (xagFactoredGateTerms g) z=
      xagIntegerAndPenalty (affineEval (xagFactorAffine g.left) z)
        (affineEval (xagFactorAffine g.right) z) (z g.output) := by
  rw [xagFactoredGateTerms,termsEval_append,termsEval_append,termsEval_append,
    scale_terms_eval,scale_terms_eval,affineProduct_eval,affineProduct_eval,
    affineProduct_eval]
  simp only [affineEval_cons,affineEval_nil,linearTermEval,Int.one_mul,Int.add_zero,
    termsEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,termEval]
  unfold xagIntegerAndPenalty
  simp only [Int.mul_assoc]
  omega

def XagFactorCacheValid {n : Nat} (cache : List (XagMaterializedFactor n))
    (z : Assignment n) : Prop :=
  ∀ f ∈ cache, affineEval (xagFactorAffine f) z=0 ∨ affineEval (xagFactorAffine f) z=1
def XagFactoredGatesCovered {n : Nat} (cache : List (XagMaterializedFactor n))
    (gates : List (XagFactoredGate n)) : Prop :=
  ∀ g ∈ gates, (g.left.support.length ≤ 1 ∨ g.left ∈ cache) ∧
    (g.right.support.length ≤ 1 ∨ g.right ∈ cache)
theorem optimized_inverse34_layout_source_cache_coverage : XagFactoredGatesCovered optimizedInverse34LayoutCache optimizedInverse34LayoutGates := by
  simp [XagFactoredGatesCovered,optimizedInverse34LayoutCache,optimizedInverse34LayoutGates,optimizedInverse34LayoutFactor35, optimizedInverse34LayoutFactor36]

private def intParity (a : Int) : Bool := decide (a % 2 = 1)
private theorem int_parity_add (a b : Int) :
    intParity (a + b) = Bool.xor (intParity a) (intParity b) := by
  unfold intParity
  by_cases ha : a % 2 = 1 <;> by_cases hb : b % 2 = 1 <;> by_cases hc : (a+b) % 2 = 1 <;>
    simp [ha, hb, hc]
  all_goals omega
private theorem xor_shuffle (a b c d : Bool) :
    Bool.xor (Bool.xor a b) (Bool.xor c d) = Bool.xor (Bool.xor a c) (Bool.xor b d) := by decide +revert
def oddWires {n : Nat} : Affine n → List (Fin n)
  | [] => []
  | .constant _ :: rest => oddWires rest
  | .linear c i :: rest => if c % 2 = 1 then i :: oddWires rest else oddWires rest
private theorem parity_of_difference {n : Nat} (row : Affine n) (z w : Assignment n) :
    xagSupportParity (oddWires row) (fun i => Bool.xor (z i) (w i)) =
      Bool.xor (intParity (affineEval row z)) (intParity (affineEval row w)) := by
  induction row with
  | nil => rfl
  | cons t rest ih =>
    simp only [affineEval_cons, int_parity_add]
    rw [← xor_shuffle]
    cases t with
    | constant c =>
      simp only [linearTermEval, oddWires, Bool.xor_self, Bool.false_xor]
      exact ih
    | linear c i =>
      by_cases hc : c % 2 = 1
      · have hbit (b : Bool) : intParity (c * bit b) = b := by
          cases b <;> simp [bit, intParity, hc]
        simp only [linearTermEval, hbit, oddWires, hc, ↓reduceIte, xagSupportParity, ih]
      · have hbit (b : Bool) : intParity (c * bit b) = false := by
          cases b <;> simp [bit, intParity, hc]
        simp only [linearTermEval, hbit, oddWires, hc, ↓reduceIte, Bool.xor_self,
          Bool.false_xor, ih]
private def gateCost {n : Nat} (z : Assignment n) (g : XagFactoredGate n) : Int :=
  xagIntegerAndPenalty (affineEval (xagFactorAffine g.left) z)
    (affineEval (xagFactorAffine g.right) z) (z g.output)

private theorem small_factor_boolean {n : Nat} (f : XagMaterializedFactor n) (z : Assignment n)
    (small : f.support.length ≤ 1) :
    affineEval (xagFactorAffine f) z = 0 ∨ affineEval (xagFactorAffine f) z = 1 := by
  rcases f with ⟨support, phase, q⟩
  rcases support with _ | ⟨i, _ | ⟨j, tail⟩⟩
  · cases phase <;> simp [xagFactorAffine, xagSupportAffine, registerWidth, binaryAffine, affineScale,
        affineEval, linearTermEval]
  · cases phase <;> cases hi : z i <;>
      simp [xagFactorAffine, xagSupportAffine, registerWidth, binaryAffine, affineScale, affineEval,
        linearTermScale, linearTermEval, bit, hi]
  · simp only [List.length_cons] at small
    omega

private def factorLayoutOK (f : XagMaterializedFactor 141) : Bool :=
  let row := xagFactorAffine f
  decide (oddWires row = f.support ∧ intParity (affineEval row (fun _ => false)) = f.constant)
private theorem factor_layout_checked :
    optimizedInverse34LayoutGates.all (fun g => factorLayoutOK g.left && factorLayoutOK g.right) =
      true := by decide +kernel
private theorem factor_bit (z : Assignment 141) (f : XagMaterializedFactor 141)
    (cache : XagFactorCacheValid optimizedInverse34LayoutCache z)
    (covered : f.support.length ≤ 1 ∨ f ∈ optimizedInverse34LayoutCache)
    (layout : factorLayoutOK f = true) :
    let a := affineEval (xagFactorAffine f) z
    (a = 0 ∨ a = 1) ∧ xagIntegerBit a = xagFactorParity f z := by
  obtain ⟨wires, phase⟩ := of_decide_eq_true layout
  have bits : affineEval (xagFactorAffine f) z = 0 ∨ affineEval (xagFactorAffine f) z = 1 := by
    rcases covered with h | h
    · exact small_factor_boolean f z h
    · exact cache f h
  have parity := parity_of_difference (xagFactorAffine f) z (fun _ => false)
  simp only [wires, phase, Bool.xor_false] at parity
  refine ⟨bits, ?_⟩
  have decoded : xagIntegerBit (affineEval (xagFactorAffine f) z) =
      intParity (affineEval (xagFactorAffine f) z) := by
    rcases bits with h | h <;> rw [h] <;> decide
  rw [decoded, xagFactorParity, parity]
  cases f.constant <;> cases intParity (affineEval (xagFactorAffine f) z) <;> rfl

private theorem checkedSum {α : Type} (xs : List α) (cost : α → Int)
    (nonnegative : ∀ a ∈ xs, 0 ≤ cost a) :
    0 ≤ (xs.map cost).sum ∧
      ((xs.map cost).sum = 0 ↔ ∀ a ∈ xs, cost a = 0) := by
  induction xs with
  | nil => simp
  | cons a xs ih =>
    obtain ⟨ha, hs⟩ := List.forall_mem_cons.mp nonnegative
    obtain ⟨hpos, hzero⟩ := ih hs
    rw [List.map_cons, List.sum_cons, List.forall_mem_cons, ← hzero]
    omega

private def rangePenalty (a : Int) : Int := a * (a - 1)
private theorem rangePenalty_zero (a : Int) :
    rangePenalty a = 0 ↔ a = 0 ∨ a = 1 := by
  rw [rangePenalty, Int.mul_eq_zero]
  omega

private theorem rangePenalty_nonnegative (a : Int) : 0 ≤ rangePenalty a := by
  by_cases ha : 1 ≤ a
  · exact Int.mul_nonneg (by omega) (by omega)
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)

private theorem affineGuard_eval {n : Nat} (rows : List (Affine n)) (z : Assignment n) :
    termsEval (xagAffineRangesTerms rows) z =
      (rows.map (fun row => rangePenalty (affineEval row z))).sum := by
  induction rows with
  | nil => rfl
  | cons r rows ih =>
    rw [xagAffineRangesTerms, termsEval_append, ih, xagAffineRangeTerms, termsEval_append,
      affineProduct_eval, affineProduct_eval, affineScale_eval]
    simp [affineEval, linearTermEval, rangePenalty, Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg, Int.mul_one]
private theorem squareRows_eval {n : Nat} (rows : List (Affine n)) (z : Assignment n) :
    termsEval (xagSquareRowsTerms rows) z = (rows.map (fun row => affineEval row z ^ 2)).sum := by
  induction rows with
  | nil => rfl
  | cons r rows ih =>
    rw [xagSquareRowsTerms, termsEval_append, xagSquareTerms, affineProduct_eval, ih]
    simp [pow_two]
private theorem gateCosts_eval {n : Nat} (gs : List (XagFactoredGate n)) (z : Assignment n) :
    termsEval (xagFactoredAtomTerms gs) z = (gs.map (gateCost z)).sum := by
  induction gs with
  | nil => rfl
  | cons g gs ih => simp [xagFactoredAtomTerms, termsEval_append, xag_factored_gate_terms_eval, ih, gateCost]
private def cacheCost (z : Assignment 141) (factor : XagMaterializedFactor 141) : Int :=
  rangePenalty (affineEval (xagFactorAffine factor) z)
private theorem covered_factor_cost (z : Assignment 141) (f : XagMaterializedFactor 141)
    (covered : f.support.length ≤ 1 ∨ f ∈ optimizedInverse34LayoutCache) :
    cacheCost z f ≤ (optimizedInverse34LayoutCache.map (cacheCost z)).sum := by
  have hn : ∀ v ∈ optimizedInverse34LayoutCache.map (cacheCost z), 0 ≤ v := by
    intro v hv
    obtain ⟨g, _, rfl⟩ := List.mem_map.mp hv
    exact rangePenalty_nonnegative _
  rcases covered with small | mem
  · rw [show cacheCost z f = 0 from (rangePenalty_zero _).mpr (small_factor_boolean f z small)]
    exact List.sum_nonneg hn
  · exact List.single_le_sum hn _ (List.mem_map.mpr ⟨f, mem, rfl⟩)

private theorem guard_and_identity (a b : Int) (out : Bool) :
    2 * xagIntegerAndPenalty a b out + rangePenalty a + rangePenalty b =
      rangePenalty (a + b - 2 * bit out) := by
  cases out <;> simp [xagIntegerAndPenalty, rangePenalty, bit] <;> ring

private theorem selectedGates_paid (z : Assignment 141) :
    -34 * (optimizedInverse34LayoutCache.map (cacheCost z)).sum ≤
      (optimizedInverse34LayoutGates.map (gateCost z)).sum := by
  let c := (optimizedInverse34LayoutCache.map (cacheCost z)).sum
  have lower (g : XagFactoredGate 141) (hg : g ∈ optimizedInverse34LayoutGates) : -c ≤ gateCost z g := by
    let a := affineEval (xagFactorAffine g.left) z
    let b := affineEval (xagFactorAffine g.right) z
    have cover := optimized_inverse34_layout_source_cache_coverage g hg
    have ha : rangePenalty a ≤ c := covered_factor_cost z g.left cover.1
    have hb : rangePenalty b ≤ c := covered_factor_cost z g.right cover.2
    have hn := rangePenalty_nonnegative (a + b - 2 * bit (z g.output))
    have split := guard_and_identity a b (z g.output)
    change -c ≤ xagIntegerAndPenalty a b (z g.output)
    omega
  have count : optimizedInverse34LayoutGates.length = 34 := rfl
  have bound := List.sum_le_sum lower
  rw [List.map_const', List.sum_replicate_int, count, Int.mul_neg] at bound
  change -(34*c) ≤ (optimizedInverse34LayoutGates.map (gateCost z)).sum at bound
  rw [Int.neg_mul]
  exact bound

private def outputCost (z : Assignment 141) (row : Affine 141) : Int := affineEval row z ^ 2

private theorem selectedEnergy (z : Assignment 141) : paperInverse34ProgramQubo.eval z =
    (optimizedInverse34LayoutGates.map (gateCost z)).sum +
    (optimizedInverse34SourceOutputs.map (outputCost z)).sum +
    3261 * (optimizedInverse34LayoutCache.map (cacheCost z)).sum := by
  rw [paperInverse34ProgramQubo, xagDirectFactoredProgramQubo, xagDirectAssemblyQubo, quadAdd_eval,
    termsCompile_correct, termsCompile_correct, termsEval_append, scale_terms_eval,
    gateCosts_eval, squareRows_eval, affineGuard_eval, List.map_map]
  exact (Int.add_assoc _ _ _).symm
private theorem chosenGate_facts (z : Assignment 141)
    (cache : XagFactorCacheValid optimizedInverse34LayoutCache z)
    (g : XagFactoredGate 141) (hg : g ∈ optimizedInverse34LayoutGates) :
    0 ≤ gateCost z g ∧
      (gateCost z g = 0 ↔ z g.output = (xagFactorParity g.left z && xagFactorParity g.right z)) := by
  obtain ⟨hl, hr⟩ := optimized_inverse34_layout_source_cache_coverage g hg
  obtain ⟨left, right⟩ := Bool.and_eq_true_iff.mp (List.all_eq_true.mp factor_layout_checked g hg)
  obtain ⟨hlb, hlp⟩ := factor_bit z g.left cache hl left
  obtain ⟨hrb, hrp⟩ := factor_bit z g.right cache hr right
  simpa only [gateCost, hlp, hrp] using
    xag_integer_and_penalty_correct _ _ (z g.output) hlb hrb

theorem inverse34_program_energy_spec (z : Assignment 141) :
    0 ≤ paperInverse34ProgramQubo.eval z ∧
    (paperInverse34ProgramQubo.eval z = 0 ↔
      XagFactorCacheValid optimizedInverse34LayoutCache z ∧
      (∀ g ∈ optimizedInverse34LayoutGates,
        z g.output = (xagFactorParity g.left z && xagFactorParity g.right z)) ∧
      (∀ i : Fin 8, affineEval (optimizedInverse34PhysicalSourceOutputAffineAt i) z = 0)) := by
  have hc := checkedSum optimizedInverse34LayoutCache (cacheCost z)
    (fun f _ => rangePenalty_nonnegative (affineEval (xagFactorAffine f) z))
  have hc0 : (optimizedInverse34LayoutCache.map (cacheCost z)).sum = 0 ↔
      XagFactorCacheValid optimizedInverse34LayoutCache z := by
    rw [hc.2]
    simp only [cacheCost, rangePenalty_zero, XagFactorCacheValid]
  have ho := checkedSum optimizedInverse34SourceOutputs (outputCost z) (fun _ _ => sq_nonneg _)
  have ho0 : (optimizedInverse34SourceOutputs.map (outputCost z)).sum = 0 ↔
      ∀ i : Fin 8, affineEval (optimizedInverse34PhysicalSourceOutputAffineAt i) z = 0 := by
    rw [ho.2]
    change (∀ row ∈ List.ofFn optimizedInverse34PhysicalSourceOutputAffineAt, outputCost z row = 0) ↔ _
    simp only [outputCost, pow_two, Int.mul_eq_zero, or_self]
    constructor
    · intro h i
      exact h _ (List.mem_ofFn.mpr ⟨i, rfl⟩)
    · intro h row hr
      obtain ⟨i, rfl⟩ := List.mem_ofFn.mp hr
      exact h i
  rw [selectedEnergy, ← hc0, ← ho0]
  by_cases good : (optimizedInverse34LayoutCache.map (cacheCost z)).sum = 0
  · have facts := chosenGate_facts z (hc0.mp good)
    have hg := checkedSum optimizedInverse34LayoutGates (gateCost z) (fun g h => (facts g h).1)
    have hg0 : (optimizedInverse34LayoutGates.map (gateCost z)).sum = 0 ↔
        ∀ g ∈ optimizedInverse34LayoutGates,
          z g.output = (xagFactorParity g.left z && xagFactorParity g.right z) := by
      rw [hg.2]
      exact ⟨fun h g hm => (facts g hm).2.mp (h g hm), fun h g hm => (facts g hm).2.mpr (h g hm)⟩
    rw [← hg0]
    have hgn := hg.1
    have hon := ho.1
    omega
  · have hCache := hc.1
    have hAtom := selectedGates_paid z
    have hon := ho.1
    have hpos : 0 < (optimizedInverse34LayoutGates.map (gateCost z)).sum +
        (optimizedInverse34SourceOutputs.map (outputCost z)).sum +
        3261 * (optimizedInverse34LayoutCache.map (cacheCost z)).sum := by omega
    exact ⟨Int.le_of_lt hpos, by simp [good, ne_of_gt hpos]⟩

namespace Inverse34Physical
def inputWires : List (Fin 141) :=
  List.ofFn (fun i : Fin 8 => ⟨i.val, by omega⟩)
def outputWire (i : Fin 8) : Fin 141 := (i.natAdd 8).castAdd 125
def gateOrder (ready : List (Fin 141)) : List (XagFactoredGate 141) → Bool
  | [] => true
  | g :: rest =>
    (g.left.support ++ g.right.support).all ready.contains &&
      gateOrder (ready ++ [g.output]) rest
def coreWires : List (Fin 141) :=
  inputWires ++ optimizedInverse34LayoutGates.map XagFactoredGate.output
theorem gate_order_checked : gateOrder inputWires optimizedInverse34LayoutGates = true := by
  decide +kernel
def view (state : Nat) : Assignment 141 := fun i => state.testBit i.val
def writeBit (state : Nat) (i : Fin 141) (b : Bool) : Nat :=
  if view state i == b then state else Nat.xor state (1 <<< i.val)
def writeRegister {width : Nat} (state : Nat) (wire : Fin width → Fin 141)
    (bits : Fin width → Bool) : Nat :=
  (List.finRange width).foldl (fun mask i => writeBit mask (wire i) (bits i)) state
def gateStep (state : Nat) (g : XagFactoredGate 141) : Nat :=
  writeBit state g.output (xagFactorParity g.left (view state) &&
    xagFactorParity g.right (view state))

def generatedState (a : AesByte) : Nat :=
  let ports := writeRegister (writeRegister 0 (fun i : Fin 8 => ⟨i.val, by omega⟩)
    (aesMsbAssignment a)) outputWire (aesMsbAssignment (aesReferenceInverseSbox a))
  let core := optimizedInverse34LayoutGates.foldl gateStep ports
  let outputs := (List.finRange 8).foldl (fun mask i =>
    let row := optimizedInverse34PhysicalSourceOutputAffineAt i
    let half := (affineEval row (view core) / 2).toNat
    row.foldl (fun current term =>
      match term with
      | .constant _ => current
      | .linear coefficient wire =>
        if coefficient < 0 && coefficient % 2 == 0 then
          writeBit current wire (half.testBit ((-coefficient).toNat.log2 - 1))
        else current) mask) core
  optimizedInverse34LayoutCache.foldl (fun mask factor =>
    let half := xagSupportPopulation factor.support (view core) / 2
    writeRegister mask factor.quotient (fun j => half.testBit j.val)) outputs
def GateValues (z : Assignment 141) : Prop :=
  ∀ g ∈ optimizedInverse34LayoutGates,
    z g.output = (xagFactorParity g.left z && xagFactorParity g.right z)
def OutputValues (z : Assignment 141) : Prop :=
  ∀ i : Fin 8, affineEval (optimizedInverse34PhysicalSourceOutputAffineAt i) z = 0

/-- The graph evaluation and binary quotient algorithm preserve both ports and
satisfy every guard, gate and output equation of the mathematical byte layout. -/
def Generated (a : AesByte) : Prop :=
  let z := view (generatedState a)
  (∀ i : Fin 8, z ⟨i.val, by omega⟩ = aesMsbAssignment a i) ∧
  (∀ i : Fin 8, z (outputWire i) = aesMsbAssignment (aesReferenceInverseSbox a) i) ∧
  XagFactorCacheValid optimizedInverse34LayoutCache z ∧ GateValues z ∧ OutputValues z
instance (a : AesByte) : Decidable (Generated a) := by
  unfold Generated GateValues OutputValues XagFactorCacheValid
  infer_instance
def byteOfNibbles (hi lo : Fin 16) : AesByte :=
  ⟨16 * hi.val + lo.val, by omega⟩
set_option maxHeartbeats 12000000 in
theorem generated_by_nibbles (hi : Fin 16) :
    ∀ lo : Fin 16, Generated (byteOfNibbles hi lo) := by
  fin_cases hi <;> decide +kernel
theorem generated_for_each_byte (a : AesByte) : Generated a := by
  let hi : Fin 16 := ⟨a.val / 16, by omega⟩
  let lo : Fin 16 := ⟨a.val % 16, Nat.mod_lt _ (by decide)⟩
  have h : byteOfNibbles hi lo = a := by
    apply Fin.ext
    change 16 * (a.val / 16) + a.val % 16 = a.val
    omega
  rw [← h]
  exact generated_by_nibbles hi lo

private theorem parity_congr {n : Nat} (wires : List (Fin n)) (z w : Assignment n)
    (he : ∀ i ∈ wires, z i = w i) : xagSupportParity wires z = xagSupportParity wires w := by
  induction wires with
  | nil => rfl
  | cons i tail ih =>
    rw [xagSupportParity, xagSupportParity, he i List.mem_cons_self,
      ih (fun j hj => he j (List.mem_cons_of_mem _ hj))]
private theorem ordered_gates_agree (gs : List (XagFactoredGate 141)) (ready : List (Fin 141))
    (z w : Assignment 141) (order : gateOrder ready gs = true)
    (hz : ∀ g ∈ gs, z g.output = (xagFactorParity g.left z && xagFactorParity g.right z))
    (hw : ∀ g ∈ gs, w g.output = (xagFactorParity g.left w && xagFactorParity g.right w))
    (initial : ∀ i ∈ ready, z i = w i) :
    ∀ i ∈ ready ++ gs.map XagFactoredGate.output, z i = w i := by
  induction gs generalizing ready with
  | nil => simpa using initial
  | cons g gs ih =>
    have ho := Bool.and_eq_true_iff.mp order
    have reads : ∀ i ∈ g.left.support ++ g.right.support, z i = w i :=
      fun i hi => initial i (List.contains_iff_mem.mp (List.all_eq_true.mp ho.1 i hi))
    have hg : z g.output = w g.output := by
      rw [hz g List.mem_cons_self, hw g List.mem_cons_self, xagFactorParity,
        xagFactorParity, xagFactorParity, xagFactorParity,
        parity_congr _ z w (fun i hi => reads i (List.mem_append_left _ hi)),
        parity_congr _ z w (fun i hi => reads i (List.mem_append_right _ hi))]
    have previous : ∀ i ∈ ready ++ [g.output], z i = w i := by
      simpa [List.mem_append, List.mem_singleton, or_comm, forall_and] using And.intro hg initial
    simpa only [List.map_cons, List.append_assoc, List.singleton_append] using
      ih (ready ++ [g.output]) ho.2 (fun e he => hz e (List.mem_cons_of_mem _ he))
        (fun e he => hw e (List.mem_cons_of_mem _ he)) previous
theorem core_agrees (z w : Assignment 141) (hz : GateValues z) (hw : GateValues w)
    (input : ∀ i : Fin 8, z ⟨i.val, by omega⟩ = w ⟨i.val, by omega⟩) :
    ∀ i ∈ coreWires, z i = w i := by
  apply ordered_gates_agree _ _ z w gate_order_checked hz hw
  intro i hi
  obtain ⟨j, rfl⟩ := List.mem_ofFn.mp hi
  exact input j
def embedOutput (y : Assignment 8) (i : Fin 141) : Bool :=
  if h : 8 ≤ i.val ∧ i.val < 16 then y ⟨i.val - 8, by omega⟩ else false
private theorem source_row_support :
    ∀ i : Fin 8, (oddWires (optimizedInverse34PhysicalSourceOutputAffineAt i)).all
      (fun wire => coreWires.contains wire || decide (8 ≤ wire.val ∧ wire.val < 16)) = true := by
  decide +kernel

private def outputParityMap (y : Assignment 8) (i : Fin 8) : Bool :=
  xagSupportParity (oddWires (optimizedInverse34PhysicalSourceOutputAffineAt i)) (embedOutput y)

set_option maxRecDepth 8192 in
set_option maxHeartbeats 4000000 in
private theorem output_parity_map_checked :
    ∀ a : AesByte, (∀ i, outputParityMap (aesMsbAssignment a) i = false) → a = 0 := by
  decide +kernel
private theorem output_parity_kernel (y : Assignment 8) (h : ∀ i, outputParityMap y i = false) :
    y = fun _ => false := by
  have z := output_parity_map_checked (aesMsbByte y) (by simpa only [aes_msb_assignment_byte] using h)
  rw [← aes_msb_assignment_byte y, z]
  decide +kernel
theorem outputs_agree (z w : Assignment 141) (hz : OutputValues z) (hw : OutputValues w)
    (core : ∀ i ∈ coreWires, z i = w i) : ∀ i : Fin 8, z (outputWire i) = w (outputWire i) := by
  let dif : Assignment 8 := fun j => Bool.xor (z (outputWire j)) (w (outputWire j))
  have he := output_parity_kernel dif (by
    intro i
    unfold outputParityMap
    calc
      _ = xagSupportParity (oddWires (optimizedInverse34PhysicalSourceOutputAffineAt i))
          (fun j => Bool.xor (z j) (w j)) := by
        apply parity_congr
        intro j hj
        have support := List.all_eq_true.mp (source_row_support i) j hj
        unfold embedOutput
        split
        · rename_i inside
          have index : outputWire ⟨j.val - 8, by omega⟩ = j := Fin.ext (by
            change 8 + (j.val - 8) = j.val
            omega)
          simp only [dif, index]
        · rename_i outside
          have mem : j ∈ coreWires := by
            simpa only [decide_eq_false outside, Bool.or_false, List.contains_iff_mem] using support
          rw [core j mem, Bool.xor_self]
      _ = false := by rw [parity_of_difference, hz i, hw i]; rfl)
  intro j
  have h := congrFun he j
  exact (Bool.xor_right_inj.mp (h.trans (Bool.xor_self _).symm)).symm

private theorem join_as_addCases {n m : Nat} (x : Assignment n) (y : Assignment m) :
    joinAssignment x y = Fin.addCases x y := by
  funext i
  refine Fin.addCases (m := n) (n := m) (motive := fun i => joinAssignment x y i = Fin.addCases x y i)
    (fun j => by simp [joinAssignment, dite_eq_left j.isLt])
    (fun j => by simp [joinAssignment, Fin.addCases_right]) i
private def inputOf (z : Assignment 141) : Assignment 8 :=
  fun i => z ((i.castAdd 8).castAdd 125)
private def outputOf (z : Assignment 141) : Assignment 8 := fun i => z (outputWire i)
private def auxiliaryOf (z : Assignment 141) : Assignment 125 := fun i => z (i.natAdd 16)
private theorem joined_ports (x y : Assignment 8) (s : Assignment 125) :
    (inputOf (joinAssignment (joinAssignment x y) s), outputOf (joinAssignment (joinAssignment x y) s)) =
      (x, y) := by
  apply Prod.ext <;> funext i <;>
    simp only [join_as_addCases, inputOf, outputOf, outputWire, Fin.addCases_left, Fin.addCases_right]
private theorem joined_reconstruct (z : Assignment 141) :
    joinAssignment (joinAssignment (inputOf z) (outputOf z)) (auxiliaryOf z) = z := by
  rw [join_as_addCases, join_as_addCases]
  funext i
  induction i using Fin.addCases with
  | left i =>
    rw [Fin.addCases_left]
    induction i using Fin.addCases <;> simp only [inputOf, outputOf, outputWire, Fin.addCases_left, Fin.addCases_right]
  | right i => simp [auxiliaryOf, Fin.addCases_right]
end Inverse34Physical
open Inverse34Physical

theorem paper_inverse34_program_encodes_bits :
    Encodes (fun (xy : Assignment 8 × Assignment 8) (s : Assignment 125) =>
      paperInverse34ProgramQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2 = aesReferenceInverseSbox (aesMsbByte xy.1)) := by
  refine ⟨fun _ _ => (inverse34_program_energy_spec _).1, ?_⟩
  intro xy
  let a := aesMsbByte xy.1
  let w := view (generatedState a)
  obtain ⟨hi, ho, cache, gates, outs⟩ := generated_for_each_byte a
  have input : inputOf w = xy.1 := (funext hi).trans (aes_msb_assignment_byte _)
  constructor
  · rintro ⟨s, zero⟩
    let z := joinAssignment (joinAssignment xy.1 xy.2) s
    have ports := joined_ports xy.1 xy.2 s
    have energy := (inverse34_program_energy_spec z).2.mp zero
    have agree := outputs_agree z w energy.2.2 outs
      (core_agrees z w energy.2.1 gates fun i => congrFun ((congrArg Prod.fst ports).trans input.symm) i)
    have output : xy.2 = aesMsbAssignment (aesReferenceInverseSbox a) :=
      (congrArg Prod.snd ports).symm.trans ((funext agree).trans (funext ho))
    exact (congrArg aesMsbByte output).trans (aes_msb_byte_assignment _)
  · intro valid
    have output : outputOf w = xy.2 := (funext ho).trans
      ((congrArg aesMsbAssignment valid.symm).trans (aes_msb_assignment_byte _))
    refine ⟨auxiliaryOf w, ?_⟩
    rw [← input, ← output, joined_reconstruct]
    exact (inverse34_program_energy_spec w).2.mpr ⟨cache, gates, outs⟩

theorem paper_inverse34_program_encodes_bytes :
    Encodes (fun (ab : AesByte × AesByte) (s : Assignment 125) =>
      paperInverse34ProgramQubo.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2 = aesReferenceInverseSbox ab.1) :=
  ⟨fun ab s => paper_inverse34_program_encodes_bits.nonnegative
      (aesMsbAssignment ab.1, aesMsbAssignment ab.2) s,
    fun ab => by
      simpa only [aes_msb_byte_assignment] using paper_inverse34_program_encodes_bits.zero_iff
        (aesMsbAssignment ab.1, aesMsbAssignment ab.2)⟩

theorem paper_inverse34_program_global_nonnegative (z : Assignment 141) :
    0 ≤ paperInverse34ProgramQubo.eval z := (inverse34_program_energy_spec z).1

def AesVariableAuxInverseByteCertificate (byteAux : Nat) :=
  {qubo : Quadratic (16+byteAux) // Encodes
    (fun (ab : AesByte × AesByte) (s : Assignment byteAux) => qubo.eval
      (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
    (fun ab => ab.2=aesReferenceInverseSbox ab.1) ∧ ∀ z, 0≤qubo.eval z}

def AesVariableAuxInverseByteCertificate.qubo {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) : Quadratic (16+byteAux) := byte.val

def AesVariableAuxInverseByteCertificate.encodes {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) : Encodes
    (fun (ab : AesByte × AesByte) (s : Assignment byteAux) => byte.qubo.eval
      (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
    (fun ab => ab.2=aesReferenceInverseSbox ab.1) := byte.property.1

def AesVariableAuxInverseByteCertificate.nonnegative {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux) (z : Assignment (16+byteAux)) :
    0≤byte.qubo.eval z := byte.property.2 z

def paperInverse34ByteCertificate : AesVariableAuxInverseByteCertificate 125 :=
  ⟨paperInverse34ProgramQubo, ⟨paper_inverse34_program_encodes_bytes,
    paper_inverse34_program_global_nonnegative⟩⟩

end CryptoQUBO
