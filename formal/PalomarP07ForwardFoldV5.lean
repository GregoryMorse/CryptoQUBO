module
public import Std
import Lean.Meta.Tactic.AuxLemma
import Lean.Elab.Command
import Lean.Meta.LitValues
public import Mathlib.Tactic.Eval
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
set_option maxRecDepth 20000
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
def multiplyLinearTerms {n : Nat} : LTerm n → LTerm n → QTerm n | .constant a, .constant b => .constant (a * b) | .constant a, .linear b j => .linear (a * b) j | .linear a i, .constant b => .linear (a * b) i | .linear a i, .linear b j => .product (a * b) i j
def affineProduct {n : Nat} : Affine n → Affine n → List (QTerm n) | [], _ => [] | a :: ts, b => b.map (multiplyLinearTerms a) ++ affineProduct ts b
abbrev reindexTerm.match_1.{u_1} : {n : Nat} →
    (motive : QTerm n → Sort u_1) → (x : QTerm n) →
    ((v : Int) → motive (.constant v)) →
    ((v : Int) → (i : Fin n) → motive (.linear v i)) →
    ((v : Int) → (i j : Fin n) → motive (.product v i j)) → motive x :=
  fun {n} motive x h_1 h_2 h_3 =>
    @QTerm.casesOn.{u_1} n (fun x => motive x) x
      (fun value => h_1 value) (fun value i => h_2 value i)
      (fun value i j => h_3 value i j)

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

def aesAffineBit (a : AesByte) (i : Nat) : Bool :=
  Bool.xor (a.val.testBit i)
    (Bool.xor (a.val.testBit ((i+4)%8))
      (Bool.xor (a.val.testBit ((i+5)%8))
        (Bool.xor (a.val.testBit ((i+6)%8)) (a.val.testBit ((i+7)%8)))))
def aesAffineLinear (a : AesByte) : AesByte :=
  aesByteFromNat (@List.sum Nat instAddNat (Zero.ofOfNat0 : Zero Nat)
    (List.ofFn fun (i : Fin 8) => if aesAffineBit a i.val then 2^i.val else 0))
def aesAffine (a : AesByte) : AesByte := aesByteXor (aesAffineLinear a) 99
def aesReferenceSbox (a : AesByte) : AesByte := aesAffine (aesPolynomialInv a)
def aesMsbAssignment (a : AesByte) : Assignment 8 :=
  fun i => a.val.testBit (7-i.val)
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
theorem affineEval_cons {n : Nat} (t : LTerm n) (ts : Affine n) (x : Assignment n) :
    affineEval (t :: ts) x = linearTermEval x t + affineEval ts x := rfl
def xagSupportParity {n : Nat} (support : List (Fin n)) (z : Assignment n) : Bool :=
  match support with
  | [] => false
  | i::is => Bool.xor (z i) (xagSupportParity is z)
def intParity (a : Int) : Bool := decide (a % 2 = 1)
private theorem int_parity_add (a b : Int) :
    intParity (a + b) = Bool.xor (intParity a) (intParity b) := by
  unfold intParity
  by_cases ha : a % 2 = 1 <;> by_cases hb : b % 2 = 1 <;> by_cases hc : (a+b) % 2 = 1 <;>
    simp [ha, hb, hc]
  all_goals omega
def oddWires {n : Nat} : Affine n → List (Fin n)
  | [] => []
  | .constant _ :: rest => oddWires rest
  | .linear c i :: rest => if c % 2 = 1 then i :: oddWires rest else oddWires rest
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
theorem parity_congr {n : Nat} (wires : List (Fin n)) (z w : Assignment n)
    (he : ∀ i ∈ wires, z i = w i) : xagSupportParity wires z = xagSupportParity wires w := by
  induction wires with
  | nil => rfl
  | cons i tail ih =>
    rw [xagSupportParity, xagSupportParity, he i List.mem_cons_self,
      ih (fun j hj => he j (List.mem_cons_of_mem _ hj))]
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def inputIndex (arity aux : Nat) (i : Fin arity) : Fin (arity + aux) :=
  ⟨i.val, by omega⟩
def auxIndex (arity aux : Nat) (i : Fin aux) : Fin (arity + aux) :=
  ⟨arity + i.val, by omega⟩
theorem joinAssignment_input {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin arity) : joinAssignment x s (inputIndex arity aux i) = x i := by
  simp [joinAssignment, inputIndex, i.isLt]
theorem joinAssignment_aux {arity aux : Nat} (x : Assignment arity) (s : Assignment aux)
    (i : Fin aux) : joinAssignment x s (auxIndex arity aux i) = s i := by
  have h : ¬ arity + i.val < arity := by omega
  simp [joinAssignment, auxIndex, h]
theorem join_assignment_split (n m : Nat) (s : Assignment (n+m)) :
    joinAssignment (fun i => s (inputIndex n m i)) (fun i => s (auxIndex n m i)) = s := by
  funext i
  by_cases h : i.val < n
  · simp [joinAssignment,h,inputIndex]
  · simp only [joinAssignment,h,dite_false,auxIndex]
    apply congrArg s
    exact Fin.ext (by change n + (i.val-n) = i.val; omega)
theorem flatmap_terms_eval {n : Nat} {C : Type}
    (terms : C → List (QTerm n)) (cs : List C) (x : Assignment n) :
    termsEval (cs.flatMap terms) x = (cs.map (fun c => termsEval (terms c) x)).sum := by
  induction cs with
  | nil => simp [termsEval]
  | cons c cs ih =>
    simp only [List.flatMap_cons,List.map_cons,List.sum_cons]
    rw [termsEval_append,ih]
def reindexTerm {n m : Nat} (index : Fin n → Fin m) : QTerm n → QTerm m :=
  fun x => reindexTerm.match_1 (fun _ => QTerm m) x
    (fun v => .constant v)
    (fun v i => .linear v (index i))
    (fun v i j => .product v (index i) (index j))
def reindexTerms {n m : Nat} (index : Fin n → Fin m) (ts : List (QTerm n)) : List (QTerm m) :=
  ts.map (reindexTerm index)
theorem reindex_terms_eval {n m : Nat} (index : Fin n → Fin m)
    (ts : List (QTerm n)) (x : Assignment m) :
    termsEval (reindexTerms index ts) x = termsEval ts (fun i => x (index i)) := by
  simp only [termsEval,reindexTerms,List.map_map,Function.comp_def]
  congr 1
  exact List.map_congr_left (fun t _ => by cases t <;> rfl)
def quadraticTermList {n : Nat} (q : Quadratic n) : List (QTerm n) :=
  [.constant q.constant] ++
    (List.ofFn (fun i : Fin n => QTerm.linear (q.linear i) i)) ++
    (List.ofFn (fun i : Fin n => i)).flatMap
      (fun i => List.ofFn (fun j : Fin n =>
        QTerm.product (if i.val < j.val then q.pair i j else 0) i j))
theorem quadratic_term_list_eval {n : Nat} (q : Quadratic n) (x : Assignment n) :
    termsEval (quadraticTermList q) x = q.eval x := by
  simp only [quadraticTermList, termsEval_append, flatmap_terms_eval]
  simp [termsEval, List.map_ofFn, Function.comp_def, termEval, Quadratic.eval, ite_mul, Int.add_assoc]
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def pullbackPrimaryWires (n k m : Nat) (w : Fin k → Fin n) :
    Fin (k+m) → Fin (n+m) :=
  fun i => if h : i.val < k then inputIndex n m (w ⟨i.val,h⟩)
    else auxIndex n m ⟨i.val-k,by have hi := i.isLt; omega⟩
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

run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def aesLsbAssignment (a : AesByte) : Assignment 8 := fun i => a.val.testBit i.val
def aesBytePairReverseWires (i : Fin 16) : Fin 16 :=
  if h : i.val<8 then inputIndex 8 8 ⟨7-i.val,by omega⟩
  else auxIndex 8 8 ⟨15-i.val,by have hi := i.isLt; omega⟩
theorem reverse_byte_ports (a b : AesByte) :
    (fun i => joinAssignment (aesMsbAssignment a) (aesMsbAssignment b)
      (aesBytePairReverseWires i)) = joinAssignment (aesLsbAssignment a) (aesLsbAssignment b) := by
  funext i
  fin_cases i <;> rfl
def aesLsbToMsbQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (16+a) :=
  pullbackPrimaryQubo 16 16 a aesBytePairReverseWires q
def aesPhysicalInput {aux : Nat} (z : Assignment (16+aux)) : Assignment 8 := fun i => z ⟨i.val,by omega⟩
def aesPhysicalOutput {aux : Nat} (z : Assignment (16+aux)) : Assignment 8 := fun i => z ⟨8+i.val,by omega⟩
theorem aes_physical_join {aux : Nat} (x y : Assignment 8) (s : Assignment aux) :
    aesPhysicalInput (joinAssignment (joinAssignment x y) s) = x ∧
    aesPhysicalOutput (joinAssignment (joinAssignment x y) s) = y := by
  constructor <;> funext i
  · exact (joinAssignment_input _ _ (inputIndex 8 8 i)).trans (joinAssignment_input x y i)
  · exact (joinAssignment_input _ _ (auxIndex 8 8 i)).trans (joinAssignment_aux x y i)
theorem aes_physical_reconstruct {aux : Nat} (z : Assignment (16+aux)) :
    joinAssignment (joinAssignment (aesPhysicalInput z) (aesPhysicalOutput z))
      (fun i => z (auxIndex 16 aux i)) = z := by
  rw [show joinAssignment (aesPhysicalInput z) (aesPhysicalOutput z) =
      (fun i => z (inputIndex 16 aux i)) from
    join_assignment_split 8 8 (fun i => z (inputIndex 16 aux i)),
    join_assignment_split]
theorem aes_lsb_physical_assignment_injective : Function.Injective aesLsbAssignment := by
  intro a b h
  apply Fin.ext
  apply Nat.eq_of_testBit_eq
  intro i
  by_cases hi : i < 8
  · exact congrFun h ⟨i, hi⟩
  · have hb : 256 ≤ 2 ^ i := Nat.pow_le_pow_right (n := 2) (by decide) (by omega : 8 ≤ i)
    rw [Nat.testBit_lt_two_pow (a.isLt.trans_le hb),
      Nat.testBit_lt_two_pow (b.isLt.trans_le hb)]
abbrev GF4 := Bool × Bool
abbrev GF16 := GF4 × GF4
def gf4Add (a b : GF4) : GF4 := (Bool.xor a.1 b.1, Bool.xor a.2 b.2)
def gf4Mul (a b : GF4) : GF4 :=
  (Bool.xor (a.2 && b.2) (Bool.xor (a.2 && b.1) (a.1 && b.2)),
   Bool.xor (a.2 && b.1) (Bool.xor (a.1 && b.2) (a.1 && b.1)))
def gf4Square (a : GF4) : GF4 := (a.2, a.1)
def gf4Scale (a : GF4) : GF4 := (Bool.xor a.2 a.1, a.1)
def gf16Norm (a : GF16) : GF4 :=
  gf4Add (gf4Scale (gf4Square (gf4Add a.1 a.2))) (gf4Mul a.1 a.2)
def gf16Inv (a : GF16) : GF16 :=
  let n := gf4Square (gf16Norm a)
  (gf4Mul n a.2,gf4Mul n a.1)

def currentGF4Terms : List (QTerm 8) := [
  .linear 4 0, .product (-4) 0 1, .product (-3) 0 3, .product (-4) 0 4, .product 6 0 5, .product 8 0 6, .product (-15) 0 7, .product 1 1 2, .product 4 1 3, .product 2 1 4, .product (-7) 1 5, .product (-7) 1 6,
  .product 13 1 7, .product (-2) 2 4, .product (-10) 2 5, .product 11 2 6, .product 5 2 7, .product 2 3 4, .product (-5) 3 5, .product (-7) 3 6, .product 9 3 7, .linear 3 4, .product (-4) 4 5, .product (-8) 4 6,
  .product 10 4 7, .linear 17 5, .product (-18) 5 7, .linear 11 6, .product (-17) 6 7, .linear 11 7
]
def currentGF16Terms : List (QTerm 9) := [
  .constant 10, .linear (-3) 0, .product 35 0 1, .product (-26) 0 2, .product (-22) 0 3, .product 38 0 4, .product 8 0 5, .product (-38) 0 6, .product (-3) 0 7, .product 38 0 8, .linear (-9) 1, .product (-12) 1 2,
  .product (-14) 1 3, .product 21 1 4, .product 3 1 5, .product (-27) 1 6, .product 2 1 7, .product 38 1 8, .linear 36 2, .product 17 2 3, .product (-38) 2 4, .product (-17) 2 5, .product 16 2 6, .product (-16) 2 8,
  .linear 35 3, .product (-31) 3 4, .product (-7) 3 5, .product 9 3 6, .product (-6) 3 7, .product (-34) 3 8, .linear (-7) 4, .product 19 4 5, .product (-19) 4 6, .product 3 4 7, .product 38 4 8, .linear (-3) 5,
  .product (-5) 5 6, .product 1 5 7, .product 9 5 8, .linear 32 6, .product 5 6 7, .product 38 6 8, .linear (-3) 7, .product 38 7 8, .linear (-10) 8
]
def packedAssignment {n : Nat} (u : BitVec n) : Assignment n := fun i => u.getLsbD i.val
theorem packed_assignment_surjective (n : Nat) :
    Function.Surjective (@packedAssignment n) := by
  intro z
  refine ⟨(BitVec.ofBoolListLE (List.ofFn z)).cast (by simp), ?_⟩
  funext i
  rw [packedAssignment, BitVec.getLsbD_cast, BitVec.getLsbD_ofBoolListLE, List.getD_eq_getElem?_getD]
  simp [i.isLt]
def GadgetFacts {n : Nat} (terms : List (QTerm n)) (graph : Assignment n → Prop)
    (z : Assignment n) : Prop :=
  0 ≤ termsEval terms z ∧ (termsEval terms z = 0 → graph z)
instance {n : Nat} (ts : List (QTerm n)) (g : Assignment n → Prop) (z : Assignment n)
    [Decidable (g z)] : Decidable (GadgetFacts ts g z) :=
  inferInstanceAs (Decidable (_ ∧ (_ → g z)))
def gf4Graph (z : Assignment 8) : Prop :=
  (z 4,z 5) = gf4Mul (z 0,z 1) (z 2,z 3)
def gf16Graph (z : Assignment 9) : Prop :=
  ((z 4,z 5),(z 6,z 7)) = gf16Inv ((z 0,z 1),(z 2,z 3))
instance (z : Assignment 8) : Decidable (gf4Graph z) := inferInstanceAs (Decidable (_ = _))
instance (z : Assignment 9) : Decidable (gf16Graph z) := inferInstanceAs (Decidable (_ = _))
set_option maxHeartbeats 12000000 in
theorem gf4Facts (z : Assignment 8) : GadgetFacts currentGF4Terms gf4Graph z := by
  obtain ⟨u,rfl⟩ := packed_assignment_surjective 8 z
  have certificate : ∀ w : Fin 256, GadgetFacts currentGF4Terms gf4Graph
      (packedAssignment (BitVec.ofFin w)) := by decide +kernel
  exact certificate u.toFin
set_option maxHeartbeats 12000000 in
theorem gf16Facts (z : Assignment 9) : GadgetFacts currentGF16Terms gf16Graph z := by
  obtain ⟨u,rfl⟩ := packed_assignment_surjective 9 z
  have certificate : ∀ w : Fin 512, GadgetFacts currentGF16Terms gf16Graph
      (packedAssignment (BitVec.ofFin w)) := by decide +kernel
  exact certificate u.toFin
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
    xagSparseTermEval z (xagSparseOfTerm t) = termEval z t := by
  cases t with
  | constant c => simp [xagSparseOfTerm, xagSparseTermEval, xagSparseMonomialEval, termEval]
  | linear c i => rfl
  | product c i j =>
    by_cases h : i = j
    · subst j
      simp [xagSparseOfTerm, xagSparseTermEval, xagSparseMonomialEval, termEval,
        Int.mul_assoc, bit_idempotent]
    · by_cases ho : i.val < j.val <;>
        simp [xagSparseOfTerm, xagSparseTermEval, xagSparseMonomialEval, termEval,
          h, ho, Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
theorem xag_sparse_map_terms_eval {n : Nat} (ts : List (QTerm n)) (z : Assignment n) :
    xagSparseTermsEval (ts.map xagSparseOfTerm) z = termsEval ts z := by
  simp only [xagSparseTermsEval, List.map_map, Function.comp_def, xag_sparse_term_eval, termsEval]
def xagSparseHead {n : Nat} (t : XagSparseTerm n)
    (rest : List (XagSparseTerm n)) : List (XagSparseTerm n) :=
  if t.coefficient = 0 then rest else
    match rest with
    | [] => [t]
    | head :: tail =>
      if t.monomial = head.monomial then
        let c := t.coefficient + head.coefficient
        if c = 0 then tail else ⟨t.monomial,c⟩ :: tail
      else t :: head :: tail
theorem xag_sparse_head_eval {n : Nat} (t : XagSparseTerm n)
    (rest : List (XagSparseTerm n)) (z : Assignment n) :
    xagSparseTermsEval (xagSparseHead t rest) z =
      xagSparseTermEval z t + xagSparseTermsEval rest z := by
  by_cases hz : t.coefficient = 0
  · simp [xagSparseHead,hz,xagSparseTermEval]
  cases rest with
  | nil => simp [xagSparseHead,hz,xagSparseTermsEval]
  | cons head tail =>
    by_cases hk : t.monomial = head.monomial
    · have sum := Int.add_mul t.coefficient head.coefficient (xagSparseMonomialEval z head.monomial)
      simp only [xagSparseHead,hz,hk,ite_false,ite_true]
      split <;> simp_all [xagSparseTermsEval,xagSparseTermEval,add_assoc] <;> omega
    · simp [xagSparseHead,hz,hk,xagSparseTermsEval]
theorem xag_sparse_merge_runs_eval {n : Nat} (ts : List (XagSparseTerm n)) (z : Assignment n) :
    xagSparseTermsEval (ts.foldr xagSparseHead []) z = xagSparseTermsEval ts z := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    rw [List.foldr_cons, xag_sparse_head_eval, ih]
    rfl
def sparseFold {n : Nat} : Nat → List (Nat × XagSparseTerm n) → List (XagSparseTerm n)
  | 0, ts => (ts.map Prod.snd).foldr xagSparseHead []
  | _+1, [] => []
  | k+1, t::ts =>
    let sides := (t::ts).partition fun a => !a.1.testBit k
    sparseFold k sides.1 ++ sparseFold k sides.2

private theorem sparse_fold_eval {n : Nat} (z : Assignment n) (k : Nat)
    (ts : List (Nat × XagSparseTerm n)) :
    xagSparseTermsEval (sparseFold k ts) z = xagSparseTermsEval (ts.map Prod.snd) z := by
  induction k generalizing ts with
  | zero => exact xag_sparse_merge_runs_eval _ z
  | succ k ih =>
    cases ts with
    | nil => rfl
    | cons t ts =>
      let p := fun a : Nat × XagSparseTerm n => !a.1.testBit k
      simp only [sparseFold, List.partition_eq_filter_filter, xagSparseTermsEval, List.map_append, List.sum_append]
      exact (congrArg₂ (· + ·) (ih _) (ih _)).trans (by
        simpa only [xagSparseTermsEval, List.map_append, List.sum_append, p, Function.comp_def] using
          (((List.filter_append_perm p (t::ts)).map Prod.snd).map (xagSparseTermEval z)).sum_eq)
theorem xag_square_terms_eval {n : Nat} (row : Affine n) (z : Assignment n) :
    termsEval (affineProduct row row) z = (affineEval row z)^2 := by
  rw [affineProduct_eval,pow_two]
def xagAffineConstant {n : Nat} : Affine n → Int
  | [] => 0
  | .constant c::rest => c+xagAffineConstant rest
  | .linear _ _::rest => xagAffineConstant rest
inductive TowerSourceBlock (n : Nat) where
  | gf4 (wires : Fin 8 → Fin n)
  | gf16 (wires : Fin 9 → Fin n)
  | xor (residual : Affine n)
def towerSourceBlockTerms {n : Nat} : TowerSourceBlock n → List (QTerm n)
  | .gf4 w => reindexTerms w currentGF4Terms
  | .gf16 w => reindexTerms w currentGF16Terms
  | .xor row => affineProduct row row
def towerSourceBlockEnergy {n : Nat} (z : Assignment n) : TowerSourceBlock n → Int
  | .gf4 w => termsEval currentGF4Terms (fun i => z (w i))
  | .gf16 w => termsEval currentGF16Terms (fun i => z (w i))
  | .xor row => (affineEval row z)^2
def TowerSourceBlockGraph {n : Nat} (z : Assignment n) : TowerSourceBlock n → Prop
  | .gf4 w => gf4Graph (fun i => z (w i))
  | .gf16 w => gf16Graph (fun i => z (w i))
  | .xor row => intParity (affineEval row z) = false
theorem block_energy {n : Nat} (b : TowerSourceBlock n) (z : Assignment n) :
    termsEval (towerSourceBlockTerms b) z = towerSourceBlockEnergy z b := by
  cases b <;> simp only [towerSourceBlockTerms, reindex_terms_eval, xag_square_terms_eval,
    towerSourceBlockEnergy]
theorem block_facts {n : Nat} (b : TowerSourceBlock n) (z : Assignment n) :
    0 ≤ towerSourceBlockEnergy z b ∧
      (towerSourceBlockEnergy z b = 0 → TowerSourceBlockGraph z b) := by
  cases b with
  | gf4 w => exact gf4Facts _
  | gf16 w => exact gf16Facts _
  | xor row =>
    refine ⟨Int.sq_nonneg _, ?_⟩
    intro h
    simp [TowerSourceBlockGraph,
      (pow_eq_zero_iff (by decide : 2 ≠ 0)).mp h, intParity]
def towerSourceProgramTerms {n : Nat} (bs : List (TowerSourceBlock n)) : List (QTerm n) :=
  bs.flatMap towerSourceBlockTerms
theorem program_energy {n : Nat} (bs : List (TowerSourceBlock n)) (z : Assignment n) :
    termsEval (towerSourceProgramTerms bs) z = (bs.map (towerSourceBlockEnergy z)).sum := by
  simp only [towerSourceProgramTerms, flatmap_terms_eval, block_energy]
theorem program_facts {n : Nat} (bs : List (TowerSourceBlock n)) (z : Assignment n) :
    0 ≤ termsEval (towerSourceProgramTerms bs) z ∧
    (termsEval (towerSourceProgramTerms bs) z = 0 → ∀ b ∈ bs, TowerSourceBlockGraph z b) := by
  rw [program_energy]
  obtain ⟨nonneg, zero⟩ := checkedSum bs (towerSourceBlockEnergy z)
    (fun b _ => (block_facts b z).1)
  exact ⟨nonneg, fun h b hb => (block_facts b z).2 (zero.mp h b hb)⟩

/-- The shared order of variables in the two forward coefficient lists. -/
def forwardCoefficientOrder : List Nat :=
  List.range' 16 55 ++ List.range 8 ++ List.range' 71 29 ++
    [8, 100, 101, 9, 102, 103, 104] ++ List.range' 10 6 ++ List.range' 105 5

def forwardCoefficientKey (t : XagSparseTerm 110) : Nat :=
  let rank := forwardCoefficientOrder.idxOf
  match t.monomial with
  | .constant => 0
  | .linear i => 1 + 111 * rank i.val + rank i.val
  | .pair i j => 1 + 111 * min (rank i.val) (rank j.val) + max (rank i.val) (rank j.val)

def termOf {n : Nat} (t : XagSparseTerm n) : QTerm n :=
  match t.monomial with
  | .constant => .constant t.coefficient
  | .linear i => .linear t.coefficient i
  | .pair i j => .product t.coefficient i j

theorem termOf_eval {n : Nat} (t : XagSparseTerm n) (z : Assignment n) :
    termEval z (termOf t) = xagSparseTermEval z t := by
  rcases t with ⟨monomial, coefficient⟩
  cases monomial <;> simp [termOf, termEval, xagSparseTermEval, xagSparseMonomialEval, mul_assoc]

/-- Merge the source terms directly in the selected coefficient order. -/
def forwardCoefficientTerms (blocks : List (TowerSourceBlock 110)) : List (QTerm 110) :=
  let keyed := (towerSourceProgramTerms blocks).map fun t =>
    let a := xagSparseOfTerm t
    (forwardCoefficientKey a, a)
  (sparseFold 14 keyed).map termOf

theorem forward_terms_energy (bs : List (TowerSourceBlock 110)) (z : Assignment 110) :
    termsEval (forwardCoefficientTerms bs) z = termsEval (towerSourceProgramTerms bs) z := by
  simp only [forwardCoefficientTerms, termsEval, List.map_map, Function.comp_def, termOf_eval]
  exact (sparse_fold_eval z 14 _).trans (by
    simp only [xagSparseTermsEval, List.map_map, Function.comp_def, xag_sparse_term_eval])

deriving instance Lean.ToExpr, DecidableEq for QTerm

open Lean Elab Term in
elab "forwardCoefficients(" bs:term ")" : term => do
  let quoted ← elabTerm (← `(eval% forwardCoefficientTerms $bs)) none
  let some (_, entries) := (← instantiateMVars quoted).listLit?
    | throwError "Expected a quoted coefficient list"
  let terms : Array (TSyntax `term) ← entries.toArray.mapM fun e => PrettyPrinter.delab e
  elabTerm (← `(([$(Syntax.TSepArray.ofElems terms),*] : List (QTerm 110)))) none

def parityBlock (c : Int) (row : List (Int × Fin 110)) : TowerSourceBlock 110 :=
  .xor (.constant c :: row.map (fun (weight, wire) => .linear weight wire))
def multiplyBlock (wires : List (Fin 110)) (count : wires.length = 8) : TowerSourceBlock 110 :=
  .gf4 (fun i => wires.get (i.cast count.symm))
def inverseBlock (wires : List (Fin 110)) (count : wires.length = 9) : TowerSourceBlock 110 :=
  .gf16 (fun i => wires.get (i.cast count.symm))
def towerForward0Blocks : List (TowerSourceBlock 110) := [
  parityBlock (-4) [(1,0),(1,1),(1,3),(1,4),(1,7),(-1,74),(2,16),(2,17)], parityBlock (-2) [(1,0),(1,5),(1,6),(-1,94),(2,28)],
  parityBlock (-2) [(1,4),(1,94),(-1,106),(2,39)], parityBlock (-2) [(1,1),(1,94),(-1,83),(2,50)],
  parityBlock (-4) [(1,2),(1,3),(1,5),(1,83),(-1,72),(2,61),(2,67)], parityBlock (-2) [(1,7),(1,94),(-1,71),(2,68)],
  parityBlock (-2) [(1,2),(1,7),(1,83),(-1,108),(2,69)], multiplyBlock [71,83,72,94,103,105,70,18] rfl, multiplyBlock [106,108,0,74,80,81,19,20] rfl,
  parityBlock (-2) [(1,74),(1,94),(-1,75),(2,21)], parityBlock (-2) [(1,0),(1,72),(-1,73),(2,22)], parityBlock (-2) [(1,83),(1,108),(-1,109),(2,23)],
  parityBlock (-2) [(1,71),(1,106),(-1,107),(2,24)], multiplyBlock [107,109,73,75,76,77,25,26] rfl,
  parityBlock (-4) [(1,71),(1,72),(1,76),(1,77),(1,103),(-1,78),(2,27),(2,29)], parityBlock (-4) [(1,73),(1,76),(1,81),(1,107),(-1,84),(2,30),(2,31)],
  parityBlock (-6) [(1,1),(1,74),(1,76),(1,77),(1,80),(1,108),(-1,82),(2,32),(4,33)],
  parityBlock (-4) [(1,1),(1,71),(1,72),(1,76),(1,105),(-1,79),(2,34),(2,35)], inverseBlock [78,79,82,84,85,86,87,88,36] rfl,
  multiplyBlock [85,86,71,83,89,90,37,38] rfl, multiplyBlock [85,86,72,94,96,97,40,41] rfl, multiplyBlock [87,88,0,74,98,99,42,43] rfl,
  multiplyBlock [87,88,106,108,102,104,44,45] rfl, parityBlock (-2) [(1,86),(1,88),(-1,92),(2,46)], parityBlock (-2) [(1,85),(1,87),(-1,91),(2,47)],
  multiplyBlock [91,92,107,109,93,95,48,49] rfl, multiplyBlock [91,92,73,75,100,101,51,52] rfl,
  parityBlock (-4) [(1,93),(1,97),(1,100),(1,104),(-1,15),(2,53),(2,54)], parityBlock (-3) [(1,97),(1,99),(1,15),(1,14),(2,55)],
  parityBlock (-7) [(1,89),(1,93),(1,95),(1,98),(1,100),(1,101),(1,13),(2,56),(4,57)], parityBlock (-2) [(1,99),(1,100),(1,15),(-1,12),(2,58)],
  parityBlock (-5) [(1,90),(1,93),(1,96),(1,98),(1,8),(2,59),(2,60)], parityBlock (-4) [(1,97),(1,98),(1,8),(1,101),(-1,9),(2,62),(2,63)],
  parityBlock (-2) [(1,96),(1,98),(1,12),(-1,11),(2,64)], parityBlock (-5) [(1,93),(1,95),(1,102),(1,13),(1,15),(1,10),(2,65),(2,66)]
]
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
set_option maxHeartbeats 18000000 in
def towerForward0Terms : List (QTerm 110) := forwardCoefficients(towerForward0Blocks)
def towerForward0Qubo : Quadratic 110 := termsCompile towerForward0Terms
theorem tower_forward0_source_full_coefficients :
    forwardCoefficientTerms towerForward0Blocks = towerForward0Terms := by
  decide +kernel

run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
def towerForward4Blocks : List (TowerSourceBlock 110) := [
  parityBlock (-2) [(1,0),(1,5),(1,6),(-1,83),(2,16)], parityBlock (-2) [(1,4),(1,83),(-1,109),(2,17)],
  parityBlock (-4) [(1,0),(1,1),(1,3),(1,4),(1,7),(-1,107),(2,28),(2,39)], parityBlock (-2) [(1,1),(1,83),(-1,94),(2,50)],
  parityBlock (-2) [(1,7),(1,83),(-1,72),(2,61)], parityBlock (-4) [(1,2),(1,3),(1,5),(1,94),(-1,71),(2,67),(2,68)],
  parityBlock (-2) [(1,2),(1,7),(1,94),(-1,74),(2,69)], multiplyBlock [71,83,72,94,103,105,70,18] rfl, multiplyBlock [0,107,109,74,80,81,19,20] rfl,
  parityBlock (-2) [(1,74),(1,94),(-1,75),(2,21)], parityBlock (-2) [(1,72),(1,109),(-1,73),(2,22)], parityBlock (-2) [(1,83),(1,107),(-1,108),(2,23)],
  parityBlock (-2) [(1,0),(1,71),(-1,106),(2,24)], multiplyBlock [106,108,73,75,76,77,25,26] rfl,
  parityBlock (-4) [(1,71),(1,72),(1,76),(1,77),(1,103),(-1,78),(2,27),(2,29)], parityBlock (-4) [(1,73),(1,76),(1,81),(1,106),(-1,84),(2,30),(2,31)],
  parityBlock (-6) [(1,1),(1,74),(1,76),(1,77),(1,80),(1,107),(-1,82),(2,32),(4,33)],
  parityBlock (-4) [(1,1),(1,71),(1,72),(1,76),(1,105),(-1,79),(2,34),(2,35)], inverseBlock [78,79,82,84,85,86,87,88,36] rfl,
  multiplyBlock [85,86,71,83,89,90,37,38] rfl, multiplyBlock [87,88,0,107,91,92,40,41] rfl, multiplyBlock [85,86,72,94,93,95,42,43] rfl,
  multiplyBlock [87,88,109,74,102,104,44,45] rfl, parityBlock (-2) [(1,86),(1,88),(-1,97),(2,46)], parityBlock (-2) [(1,85),(1,87),(-1,96),(2,47)],
  multiplyBlock [96,97,73,75,98,99,48,49] rfl, multiplyBlock [96,97,106,108,100,101,51,52] rfl,
  parityBlock (-4) [(1,90),(1,98),(1,100),(1,104),(-1,15),(2,53),(2,54)], parityBlock (-3) [(1,90),(1,92),(1,15),(1,14),(2,55)],
  parityBlock (-7) [(1,91),(1,93),(1,98),(1,99),(1,100),(1,101),(1,13),(2,56),(4,57)], parityBlock (-2) [(1,92),(1,100),(1,15),(-1,12),(2,58)],
  parityBlock (-5) [(1,89),(1,91),(1,95),(1,98),(1,8),(2,59),(2,60)], parityBlock (-4) [(1,90),(1,91),(1,8),(1,101),(-1,9),(2,62),(2,63)],
  parityBlock (-2) [(1,89),(1,91),(1,12),(-1,11),(2,64)], parityBlock (-5) [(1,98),(1,99),(1,102),(1,13),(1,15),(1,10),(2,65),(2,66)]
]
run_cmd Lean.modifyEnv fun env => Lean.Meta.auxLemmasExt.setState env {}
set_option maxHeartbeats 18000000 in
def towerForward4Terms : List (QTerm 110) := forwardCoefficients(towerForward4Blocks)
def towerForward4Qubo : Quadratic 110 := termsCompile towerForward4Terms
theorem tower_forward4_source_full_coefficients :
    forwardCoefficientTerms towerForward4Blocks = towerForward4Terms := by
  decide +kernel

inductive AesKeySize where
  | aes128
  | aes192
  | aes256
deriving DecidableEq, Repr
def AesVariableAuxByteCertificate (byteAux : Nat) :=
  {qubo : Quadratic (16+byteAux) // Encodes
    (fun (ab : AesByte × AesByte) (s : Assignment byteAux) => qubo.eval
      (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
    (fun ab => ab.2=aesReferenceSbox ab.1) ∧ ∀ z, 0≤qubo.eval z}

end CryptoQUBO

namespace CryptoQUBO.KeyLayout
structure Write where
  output : Fin 110
  inputs : List (Fin 110)
  value : Assignment 110 → Bool
  respectsInputs : ∀ (z w : Assignment 110),
    (∀ i ∈ inputs, z i = w i) → value z = value w
def readFin {k : Nat} (inputs : Fin k → Fin 110) (output : Fin 110)
    (value : Assignment k → Bool) : Write :=
  ⟨output, List.ofFn inputs, fun z => value (fun i => z (inputs i)),
    fun _ _ h => congrArg value (funext fun i => h _ (List.mem_ofFn.mpr ⟨i,rfl⟩))⟩
private theorem odd_row_parity (row : Affine 110) (z : Assignment 110) :
    intParity (affineEval row z) =
      Bool.xor (intParity (xagAffineConstant row)) (xagSupportParity (oddWires row) z) := by
  induction row with
  | nil => rfl
  | cons t row ih =>
    rw [affineEval_cons, int_parity_add, ih]
    cases t with
    | constant c =>
      simp [linearTermEval, xagAffineConstant, oddWires, int_parity_add]
    | linear c i =>
      by_cases h : c % 2 = 1 <;> cases hz : z i <;>
        by_cases hk : xagAffineConstant row % 2 = 1 <;>
        simp [linearTermEval, bit, hz, h, xagAffineConstant, oddWires, intParity,
          xagSupportParity, hk]
private theorem parity_append (a b : List (Fin 110)) (z : Assignment 110) :
    xagSupportParity (a ++ b) z = Bool.xor (xagSupportParity a z) (xagSupportParity b z) := by
  induction a with
  | nil => simp [xagSupportParity]
  | cons i a ih =>
    change Bool.xor (z i) (xagSupportParity (a ++ b) z) =
      Bool.xor (Bool.xor (z i) (xagSupportParity a z)) (xagSupportParity b z)
    rw [ih, Bool.xor_assoc]
def xorWrites (row : Affine 110) : List Write :=
  let wires := oddWires row
  match wires.getLast? with
  | none => []
  | some out =>
    let constant := intParity (xagAffineConstant row)
    [⟨out, wires.dropLast, fun z => Bool.xor constant (xagSupportParity wires.dropLast z),
      fun z w h => congrArg (Bool.xor constant) (CryptoQUBO.parity_congr wires.dropLast z w h)⟩]
private theorem xor_writes_respected (row : Affine 110) (z : Assignment 110)
    (hz : intParity (affineEval row z) = false) (g : Write) (hg : g ∈ xorWrites row) :
    z g.output = g.value z := by
  cases h : (oddWires row).getLast? with
  | none => simp [xorWrites,h] at hg
  | some out =>
    simp only [xorWrites,h,List.mem_singleton] at hg
    subst g
    have split := List.dropLast_append_getLast? out (l := oddWires row) (by simp [h])
    have parity := (odd_row_parity row z).symm.trans hz
    have hp := parity_append (oddWires row).dropLast [out] z
    rw [split] at hp
    rw [hp] at parity
    simp only [xagSupportParity, Bool.xor_false, ← Bool.xor_assoc] at parity
    exact (Bool.xor_left_inj.mp (parity.trans (Bool.xor_self _).symm)).symm
def gf4Writes (w : Fin 8 → Fin 110) : List Write :=
  let ins (i : Fin 4) := w (i.castAdd 4)
  [readFin ins (w 4) (fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).1),
   readFin ins (w 5) (fun x => (gf4Mul (x 0,x 1) (x 2,x 3)).2)]
def gf16Writes (w : Fin 9 → Fin 110) : List Write :=
  let ins (i : Fin 4) := w (i.castAdd 5)
  [readFin ins (w 4) (fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).1.1),
   readFin ins (w 5) (fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).1.2),
   readFin ins (w 6) (fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).2.1),
   readFin ins (w 7) (fun x => (gf16Inv ((x 0,x 1),(x 2,x 3))).2.2)]
def writesOf : TowerSourceBlock 110 → List Write
  | .xor row => xorWrites row
  | .gf4 w => gf4Writes w
  | .gf16 w => gf16Writes w
def writes (blocks : List (TowerSourceBlock 110)) : List Write := blocks.flatMap writesOf

theorem writes_respected (blocks : List (TowerSourceBlock 110))
    (z : Assignment 110) (graph : ∀ b ∈ blocks, TowerSourceBlockGraph z b) :
    ∀ g ∈ writes blocks, z g.output = g.value z := by
  intro g hg
  obtain ⟨b,hb,hm⟩ := List.mem_flatMap.mp hg
  have h := graph b hb
  cases b with
  | xor row => exact xor_writes_respected row z h g hm
  | gf4 w =>
    simp only [writesOf,gf4Writes,List.mem_cons,List.not_mem_nil,or_false] at hm
    rcases hm with rfl | rfl
    · exact congrArg Prod.fst h
    · exact congrArg Prod.snd h
  | gf16 w =>
    simp only [writesOf,gf16Writes,List.mem_cons,List.not_mem_nil,or_false] at hm
    rcases hm with rfl | rfl | rfl | rfl
    · exact congrArg (fun x : GF16 => x.1.1) h
    · exact congrArg (fun x : GF16 => x.1.2) h
    · exact congrArg (fun x : GF16 => x.2.1) h
    · exact congrArg (fun x : GF16 => x.2.2) h
def inputPort (i : Fin 8) : Fin 110 := i.castAdd 102
def outputPort (i : Fin 8) : Fin 110 := (i.natAdd 8).castAdd 94
def orderedWrites : List (Fin 110) → List Write → Bool
  | _, [] => true
  | known, g :: gs => g.inputs.all known.contains && orderedWrites (g.output :: known) gs
theorem ordered_agreement (gs : List Write) (known : List (Fin 110))
    (ordered : orderedWrites known gs = true) (z w : Assignment 110)
    (initial : ∀ i ∈ known, z i = w i)
    (hz : ∀ g ∈ gs, z g.output = g.value z)
    (hw : ∀ g ∈ gs, w g.output = g.value w) :
    ∀ i ∈ gs.map Write.output ++ known, z i = w i := by
  induction gs generalizing known with
  | nil => exact initial
  | cons g gs ih =>
    have h : g.inputs.all known.contains && orderedWrites (g.output :: known) gs = true := ordered
    have checks := Bool.and_eq_true_iff.mp h
    have ins (i : Fin 110) (h : i ∈ g.inputs) : z i = w i :=
      initial i (List.contains_iff_mem.mp (List.all_eq_true.mp checks.1 i h))
    have eq : z g.output = w g.output :=
      (hz g (by simp)).trans ((g.respectsInputs z w ins).trans (hw g (by simp)).symm)
    have next := ih (g.output :: known) checks.2
      (by simpa only [List.mem_cons,forall_eq_or_imp] using And.intro eq initial)
      (fun g h => hz g (List.mem_cons_of_mem _ h)) (fun g h => hw g (List.mem_cons_of_mem _ h))
    intro i hi
    apply next
    simpa only [List.map_cons,List.cons_append,List.mem_cons,List.mem_append,or_left_comm,or_assoc]
      using hi
def inputs : List (Fin 110) := List.ofFn inputPort
def HasOutputPorts (gs : List Write) : Prop :=
  ∀ i : Fin 8, outputPort i ∈ gs.map Write.output ++ inputs
instance (gs : List Write) : Decidable (HasOutputPorts gs) :=
  inferInstanceAs (Decidable (∀ i : Fin 8, outputPort i ∈ gs.map Write.output ++ inputs))
theorem forward0_order : orderedWrites inputs (writes towerForward0Blocks) = true := by decide +kernel
theorem forward4_order : orderedWrites inputs (writes towerForward4Blocks) = true := by decide +kernel
theorem forward0_ports : HasOutputPorts (writes towerForward0Blocks) := by decide +kernel
theorem forward4_ports : HasOutputPorts (writes towerForward4Blocks) := by decide +kernel
def assignmentOf (word : Nat) : Assignment 110 := fun i => word.testBit i.val
def writeBit (word : Nat) (i : Fin 110) (b : Bool) : Nat :=
  if assignmentOf word i == b then word else Nat.xor word (1 <<< i.val)
def blockZero (z : Assignment 110) (b : TowerSourceBlock 110) := decide (towerSourceBlockEnergy z b = 0)
def currentGF4Witness (z : Assignment 8) : GF4 :=
  let (x0,x1,y0,y1,b0,b1) := (z 0,z 1,z 2,z 3,z 4,z 5)
  let common := !y0 && y1
  let first := common && ((!x0 && x1 && b0 && !b1) ||
    (x0 && !x1 && b0 && b1) || (x0 && x1 && !b0 && b1))
  let last := x0 && ((x1 && common && !b0 && b1) ||
    (!x1 && ((y0 && !y1 && !b0 && b1) || (common && b0 && b1) ||
      (!y0 && !y1 && !b0 && !b1))))
  (first,last)
def currentGF16Witness (z : Assignment 9) : Bool :=
  !z 0 && !z 1 && !z 6 && !z 7 &&
    ((!z 2 && !z 3 && !z 4 && !z 5) ||
     (z 2 && z 3 && z 4 && !z 5) ||
     (!z 2 && z 3 && !z 4 && z 5))
/-- Fill the binary carries after the parity output is set. The two layouts put
larger carry weights later in the row. The witness theorem checks every row. -/
def fillCarries (row : Affine 110) (word : Nat) : Nat :=
  (row.reverse.foldl (fun (state, deficit) term =>
    match term with
    | .constant _ => (state, deficit)
    | .linear weight wire =>
      if 0 < weight ∧ weight % 2 = 0 ∧ weight ≤ deficit then
        (writeBit state wire true, deficit - weight)
      else (state, deficit)) (word, -affineEval row (assignmentOf word))).1
def witnessStep (word : Nat) (block : TowerSourceBlock 110) : Nat :=
  let base := (writesOf block).foldl
    (fun state w => writeBit state w.output (w.value (assignmentOf state))) word
  match block with
  | .gf4 w =>
    let s := currentGF4Witness (fun j => assignmentOf base (w j))
    writeBit (writeBit base (w 6) s.1) (w 7) s.2
  | .gf16 w => writeBit base (w 8) (currentGF16Witness (fun j => assignmentOf base (w j)))
  | .xor row => fillCarries row base
def witnessWord (blocks : List (TowerSourceBlock 110)) (a : AesByte) := blocks.foldl witnessStep a.val
def Witness (blocks : List (TowerSourceBlock 110)) (a : AesByte) : Prop :=
  let word := witnessWord blocks a
  word % 256 = a.val ∧ word / 256 % 256 = (aesReferenceSbox a).val ∧
    blocks.all (blockZero (assignmentOf word)) = true
instance (blocks : List (TowerSourceBlock 110)) (a : AesByte) : Decidable (Witness blocks a) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _))
def nibbleByte (hi lo : Fin 16) : AesByte := finProdFinEquiv (hi,lo)
theorem witness_by_nibbles (blocks : List (TowerSourceBlock 110))
    (check : ∀ hi lo : Fin 16, Witness blocks (nibbleByte hi lo)) (a : AesByte) :
    Witness blocks a := by
  let p := (finProdFinEquiv (m:=16) (n:=16)).symm a
  exact ((finProdFinEquiv (m:=16) (n:=16)).apply_symm_apply a) ▸ check p.1 p.2
theorem witness_input (blocks : List (TowerSourceBlock 110)) (a : AesByte)
    (h : Witness blocks a) (i : Fin 8) :
    assignmentOf (witnessWord blocks a) (inputPort i) = aesLsbAssignment a i := by
  have hh := congrArg (fun x : Nat => x.testBit i.val) h.1
  change ((witnessWord blocks a) % 2^8).testBit i.val = _ at hh
  simpa only [assignmentOf,inputPort,aesLsbAssignment,Fin.val_castAdd,Nat.testBit_mod_two_pow,
    i.isLt,decide_true,Bool.true_and] using hh
theorem witness_output (blocks : List (TowerSourceBlock 110)) (a : AesByte)
    (h : Witness blocks a) (i : Fin 8) :
    assignmentOf (witnessWord blocks a) (outputPort i) =
      aesLsbAssignment (aesReferenceSbox a) i := by
  have hh := congrArg (fun x : Nat => x.testBit i.val) h.2.1
  change ((witnessWord blocks a) / 2^8 % 2^8).testBit i.val = _ at hh
  simpa only [assignmentOf,outputPort,aesLsbAssignment,Fin.val_castAdd,Fin.val_natAdd,
    Nat.testBit_mod_two_pow,Nat.testBit_div_two_pow,i.isLt,decide_true,Bool.true_and,Nat.add_comm] using hh
theorem witness_zero (blocks : List (TowerSourceBlock 110)) (a : AesByte)
    (h : Witness blocks a) :
    termsEval (towerSourceProgramTerms blocks) (assignmentOf (witnessWord blocks a)) = 0 := by
  rw [program_energy]
  apply List.sum_eq_zero
  intro v hr
  obtain ⟨b,hb,rfl⟩ := List.mem_map.mp hr
  exact of_decide_eq_true (List.all_eq_true.mp h.2.2 b hb)
set_option maxHeartbeats 16000000 in
theorem forward_witness_by_nibbles (forward4 : Bool) (hi : Fin 16) :
    ∀ lo : Fin 16, Witness (if forward4 then towerForward4Blocks else towerForward0Blocks)
      (nibbleByte hi lo) := by
  cases forward4 <;> fin_cases hi <;> decide +kernel
end CryptoQUBO.KeyLayout
namespace CryptoQUBO
open KeyLayout
/-- Transport the interaction polynomial along the same bit reversal used by
the byte ports, while leaving the auxiliary coordinates in place. -/
theorem reversed_energy (q : Quadratic 110) (z : Assignment 110) :
    (aesLsbToMsbQubo (a:=94) q).eval z =
      q.eval (fun i => z (pullbackPrimaryWires 16 16 94 aesBytePairReverseWires i)) := by
  rw [aesLsbToMsbQubo, pullbackPrimaryQubo, termsCompile_correct,
    reindex_terms_eval, quadratic_term_list_eval]
theorem reversed_join_energy (q : Quadratic 110) (a b : AesByte) (s : Assignment 94) :
    (aesLsbToMsbQubo (a:=94) q).eval
        (joinAssignment (joinAssignment (aesMsbAssignment a) (aesMsbAssignment b)) s) =
      q.eval (joinAssignment (joinAssignment (aesLsbAssignment a) (aesLsbAssignment b)) s) := by
  rw [reversed_energy]
  rw [pullback_primary_assignment 16 16 94 aesBytePairReverseWires
    (joinAssignment (aesMsbAssignment a) (aesMsbAssignment b)) s,
    reverse_byte_ports]
def ByteEnergy (q : Quadratic 110) (ab : AesByte × AesByte) (s : Assignment 94) : Int :=
  q.eval (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s)

theorem forward_facts (ts : List (QTerm 110)) (bs : List (TowerSourceBlock 110))
    (coefficients : forwardCoefficientTerms bs = ts)
    (ordered : orderedWrites inputs (writes bs) = true) (ports : HasOutputPorts (writes bs))
    (hw : ∀ a : AesByte, Witness bs a) :
    let msb := aesLsbToMsbQubo (a:=94) (termsCompile ts)
    Encodes (ByteEnergy msb) (fun ab => ab.2 = aesReferenceSbox ab.1) ∧
      (∀ z, 0 ≤ msb.eval z) := by
  let q := termsCompile ts
  have energy (z : Assignment 110) : q.eval z = termsEval (towerSourceProgramTerms bs) z :=
    (termsCompile_correct _ z).trans (coefficients ▸ forward_terms_energy bs z)
  have hn (z : Assignment 110) : 0 ≤ (aesLsbToMsbQubo (a:=94) q).eval z := by
    rw [reversed_energy, energy]
    exact (program_facts _ _).1
  refine ⟨⟨fun _ _ => hn _, ?_⟩, hn⟩
  intro ab
  let x := aesLsbAssignment ab.1
  let y := aesLsbAssignment ab.2
  let w := assignmentOf (witnessWord bs ab.1)
  have hInput : aesPhysicalInput (aux:=94) w = x := funext (witness_input _ _ (hw _))
  have hOutput := funext (witness_output _ _ (hw ab.1))
  have hZero : termsEval (towerSourceProgramTerms bs) w = 0 := witness_zero _ _ (hw _)
  change (∃ s, ByteEnergy (aesLsbToMsbQubo (a:=94) q) ab s = 0) ↔ _
  simp only [ByteEnergy, reversed_join_energy, energy]
  constructor
  · rintro ⟨s,hz⟩
    let z := joinAssignment (joinAssignment x y) s
    have initial (i : Fin 110) (hi : i ∈ inputs) : z i = w i := by
      obtain ⟨j,rfl⟩ := List.mem_ofFn.mp hi
      exact congrFun ((aes_physical_join x y s).1.trans hInput.symm) j
    have same := ordered_agreement (writes bs) inputs ordered z w initial
      (writes_respected _ _ ((program_facts _ z).2 hz))
      (writes_respected _ _ ((program_facts _ w).2 hZero))
    apply aes_lsb_physical_assignment_injective
    exact (aes_physical_join x y s).2.symm.trans ((funext fun i => same _ (ports i)).trans hOutput)
  · intro valid
    have hy : aesPhysicalOutput (aux:=94) w = y :=
      hOutput.trans (congrArg aesLsbAssignment valid.symm)
    refine ⟨fun i => w (auxIndex 16 94 i), ?_⟩
    change termsEval _ (joinAssignment (joinAssignment x y) _) = 0
    rw [← hInput, ← hy, aes_physical_reconstruct]
    exact hZero
def towerForward0MsbQubo : Quadratic 110 :=
  aesLsbToMsbQubo (a:=94) towerForward0Qubo
def towerForward4MsbQubo : Quadratic 110 :=
  aesLsbToMsbQubo (a:=94) towerForward4Qubo
theorem tower_forward0_msb_qubo_encodes_bytes :
    Encodes (fun (ab : AesByte × AesByte) (s : Assignment 94) => towerForward0MsbQubo.eval
      (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2 = aesReferenceSbox ab.1) :=
  (forward_facts _ _ tower_forward0_source_full_coefficients forward0_order forward0_ports (witness_by_nibbles _ (forward_witness_by_nibbles false))).1
theorem tower_forward4_msb_qubo_encodes_bytes :
    Encodes (fun (ab : AesByte × AesByte) (s : Assignment 94) => towerForward4MsbQubo.eval
      (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2 = aesReferenceSbox ab.1) :=
  (forward_facts _ _ tower_forward4_source_full_coefficients forward4_order forward4_ports (witness_by_nibbles _ (forward_witness_by_nibbles true))).1
theorem tower_forward0_msb_qubo_global_nonnegative (z : Assignment 110) :
    0 ≤ towerForward0MsbQubo.eval z :=
  (forward_facts _ _ tower_forward0_source_full_coefficients forward0_order forward0_ports (witness_by_nibbles _ (forward_witness_by_nibbles false))).2 z
theorem tower_forward4_msb_qubo_global_nonnegative (z : Assignment 110) :
    0 ≤ towerForward4MsbQubo.eval z :=
  (forward_facts _ _ tower_forward4_source_full_coefficients forward4_order forward4_ports (witness_by_nibbles _ (forward_witness_by_nibbles true))).2 z
def towerForward0VariableByteCertificate : AesVariableAuxByteCertificate 94 :=
  ⟨towerForward0MsbQubo,⟨tower_forward0_msb_qubo_encodes_bytes,
    tower_forward0_msb_qubo_global_nonnegative⟩⟩
def towerForward4VariableByteCertificate : AesVariableAuxByteCertificate 94 :=
  ⟨towerForward4MsbQubo,⟨tower_forward4_msb_qubo_encodes_bytes,
    tower_forward4_msb_qubo_global_nonnegative⟩⟩
def aesTowerDefaultInverseKeyByteCertificate (size : AesKeySize) :
    AesVariableAuxByteCertificate 94 :=
  match size with
  | .aes128 => towerForward4VariableByteCertificate
  | .aes192 => towerForward4VariableByteCertificate
  | .aes256 => towerForward0VariableByteCertificate
end CryptoQUBO
