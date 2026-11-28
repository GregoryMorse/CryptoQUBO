module
public import CryptoQUBO.AesMixColumnsConstructorDomain
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

/-- Data containers are decoded as data, never as formula children. -/
def aesAffineValueSequence : AesAffinePythonValue → Option (List AesAffinePythonValue)
  | .list _ children => some children
  | .tuple children => some children
  | _ => none

/-- Source-selected marker indices and bit positions are nonnegative. Bool is
accepted as numeric0/1, as in the existing exact numerical payload decoder. -/
def aesAffineValueNat (value : AesAffinePythonValue) : Option Nat := do
  let integer ← aesAffineNumericScalar value
  if integer < 0 then none else some integer.toNat

/-- Actual ordered, most-significant-input-first accumulation. Repetitions and
aliases are retained; no freely supplied truth-table index occurs. -/
def aesAffineValueTruthIndex (bits : List Bool) : Nat :=
  bits.foldl (fun index bit => 2 * index + bit.toNat) 0

def aesAffineValueWeightedSum (coefficients : List Int) (bits : List Bool) : Int :=
  (List.zipWith (fun coefficient bit => coefficient * (bit.toNat : Int)) coefficients bits).sum

/-- Literal two source MUL_GF2_2 output expressions, in their source order. -/
def aesAffineValueGf4 (bits : List Bool) : Option (List Bool) :=
  match bits with
  | [x0,x1,y0,y1] => some
      [Bool.xor (Bool.xor (x1 && y1) (x1 && y0)) (x0 && y1),
       Bool.xor (Bool.xor (x1 && y0) (x0 && y1)) (x0 && y0)]
  | _ => none

/-- Literal four source MODINV_GF2_4 output expressions. Their field-theoretic
correctness is a separate accepted AES specification; this is their value codec. -/
def aesAffineValueGf16Inverse (bits : List Bool) : Option (List Bool) :=
  match bits with
  | [x0,x1,x2,x3] => some
      [Bool.xor (Bool.xor (Bool.xor (Bool.xor x2 (x0 && x2)) (x0 && x3)) (x1 && x3)) (x1 && x2 && x3),
       Bool.xor (Bool.xor (Bool.xor (Bool.xor x2 x3) (x0 && x3)) (x1 && x3)) (x0 && x2 && x3),
       Bool.xor (Bool.xor (Bool.xor (Bool.xor x0 (x0 && x2)) (x1 && x2)) (x1 && x3)) (x0 && x1 && x3),
       Bool.xor (Bool.xor (Bool.xor (Bool.xor x0 x1) (x1 && x2)) (x0 && x1 && x2)) (x1 && x3)]
  | _ => none

/-- Every numeric output descriptor dispatched by wff_submap_to_sol. Unknown
codes, wrong arities and unsupported data fail explicitly. Signed masks and
signed sum coefficients/constants are retained; source zip truncation is exact.
This function consumes actual input bits, not a Boolean atom-value callback. -/
def aesAffineNumericalOutput (descriptor : AesAffinePythonValue) (bits : List Bool) : Option Bool := do
  let fields ← aesAffineValueSequence descriptor
  match fields with
  | tag :: arguments =>
    let code ← aesAffineValueNat tag
    match code, arguments with
    | 2, [position,coefficients,constant] => do
      let j ← aesAffineValueNat position
      let cs ← aesAffineNumericSequence coefficients
      let c ← aesAffineNumericScalar constant
      pure (decide (Int.land (c + aesAffineValueWeightedSum cs bits) (1 <<< (j : Int)) ≠ 0))
    | 3, [] => match bits with
      | [a,b,c] => some (if a then b else c)
      | _ => none
    | 4, [] => match bits with
      | [a,b,c] => some (decide (2 ≤ a.toNat + b.toNat + c.toNat))
      | _ => none
    | 5, [] => match bits with
      | [a,b,c] => some (Bool.xor a (b || !c))
      | _ => none
    | 6, [position] => do
      let j ← aesAffineValueNat position
      let outputs ← aesAffineValueGf16Inverse bits
      outputs[j]?
    | 7, [position] => do
      let j ← aesAffineValueNat position
      let outputs ← aesAffineValueGf4 bits
      outputs[j]?
    | 8, [table] => do
      let mask ← aesAffineNumericScalar table
      pure (decide (Int.land (mask >>> (aesAffineValueTruthIndex bits : Int)) 1 ≠ 0))
    | _, _ => none
  | [] => none

/-- Literal AFFINEOUTPUTBASIS solution row, allowing signed source numerical
payloads. Nonnegative constructor masks remain the separately accepted domain. -/
def aesAffineValueAffineRow (bits : List Bool) (mask constant : Int) : Bool :=
  let selected := ((List.range bits.length).filter
    (fun position : Nat => decide (Int.land mask (1 <<< (position : Int)) ≠ 0))).map
      (fun position => (bits.getD position false).toNat)
  decide (Int.xor constant ((selected.sum % 2 : Nat) : Int) ≠ 0)

/-- The complete17/18/23 data selectors and four logical marker reductions.
Tag18 coefficients and substitution functions are retained in its payload but
do not participate in the source's output-value dispatcher. Its QUBO/zero-set
contract is not inferred here. Empty logical reductions fail like reduce with
no initializer. Valid affine23 payloads retain BOTH constructor length guards. -/
def aesAffineMarkerValue (tag index : Nat) (specification : AesAffinePythonValue)
    (bits : List Bool) : Option Bool :=
  match tag with
  | 17 => do
    let mask ← aesAffineSelectedTruthTable specification index
    pure (decide (Int.land mask (1 <<< (aesAffineValueTruthIndex bits : Int)) ≠ 0))
  | 18 => do
    let fields ← aesAffineValueSequence specification
    match fields with
    | [_,_,outfuncs] => do
      let outputs ← aesAffineValueSequence outfuncs
      let descriptor ← outputs[index]?
      aesAffineNumericalOutput descriptor bits
    | _ => none
  | 19 => if index ≠ 0 then none else match bits with
    | [] => none
    | bit :: rest => some (rest.foldl Bool.and bit)
  | 20 => if index ≠ 0 then none else match bits with
    | [] => none
    | bit :: rest => some (rest.foldl Bool.or bit)
  | 21 => if index ≠ 0 then none else match bits with
    | [] => none
    | bit :: rest => some (rest.foldl Bool.xor bit)
  | 22 => if index ≠ 0 then none else match bits with
    | [] => none
    | bit :: rest => some (!(rest.foldl Bool.xor bit))
  | 23 => do
    let fields ← aesAffineValueSequence specification
    match fields with
    | [sourceMasks,sourceConstants,equationBasis] => do
      let masks ← aesAffineNumericSequence sourceMasks
      let constants ← aesAffineNumericSequence sourceConstants
      let basis ← aesAffineValueSequence equationBasis
      if masks.length ≠ constants.length ∨ basis.length ≠ masks.length then none else do
        let mask ← masks[index]?
        let constant ← constants[index]?
        pure (aesAffineValueAffineRow bits mask constant)
    | _ => none
  | _ => none

/-- All ten actual nontrivial binary operators, in their immutable source tags.
Trivial opcodes are simplified away by proper WFF constructors and are not
silently interpreted as truth-table masks. -/
def aesAffineBinaryValue (tag : Nat) (left right : Bool) : Option Bool :=
  match tag with
  | 7 => some (left && right)
  | 8 => some (!(left && right))
  | 9 => some (left || right)
  | 10 => some (!(left || right))
  | 11 => some (left && !right)
  | 12 => some (!left || right)
  | 13 => some (!left && right)
  | 14 => some (left || !right)
  | 15 => some (!(Bool.xor left right))
  | 16 => some (Bool.xor left right)
  | _ => none

/-- Finite raw WFF value interpreter. The ONLY external valuation is the name
assignment. Every marker bit/index is computed from recursively evaluated
ordered source children. Bare Int/None, malformed syntax and insufficient fuel
fail; numerical marker data is never traversed as a formula. No normalization
or assumed invariance under key equality is built into this interpreter. -/
def aesAffineWffValueFuel (assignment : String → Bool) :
    Nat → AesAffinePythonValue → Option Bool
  | 0, _ => none
  | fuel + 1, value =>
    match value with
    | .boolean bit => some bit
    | .text name => some (assignment name)
    | .integer _ => none
    | .none => none
    | .list _ children | .tuple children =>
      match children with
      | [.text name] => some (assignment name)
      | [tag,child] => do
        let code ← aesAffineValueNat tag
        if code = 0 then (aesAffineWffValueFuel assignment fuel child).map Bool.not else none
      | [left,tag,right] => do
        let code ← aesAffineValueNat tag
        let a ← aesAffineWffValueFuel assignment fuel left
        let b ← aesAffineWffValueFuel assignment fuel right
        aesAffineBinaryValue code a b
      | [tag,index,specification,args] => do
        let code ← aesAffineValueNat tag
        let selected ← aesAffineValueNat index
        let inputs ← aesAffineValueSequence args
        let bits ← inputs.mapM (aesAffineWffValueFuel assignment fuel)
        aesAffineMarkerValue code selected specification bits
      | _ => none

theorem aes_affine_value_index_source (bits : List Bool) :
    aesAffineValueTruthIndex bits =
      ∑ i : Fin bits.length, (bits.get i.rev).toNat <<< i.val := by
  have binary := current_cnf_nary_truth_index_binary bits.length bits.get
  simp only [cnfNaryTruthIndex,List.ofFn_get] at binary
  rw [aesAffineValueTruthIndex,binary,manuscript_binary_value_weighted_sum]
  apply Finset.sum_congr rfl
  intro i _
  simp only [Nat.shiftLeft_eq]
  cases bits.get i.rev <;> simp [natBit]

theorem aes_affine_value_index_bound (bits : List Bool) :
    aesAffineValueTruthIndex bits < 2 ^ bits.length := by
  simpa only [cnfNaryTruthIndex,List.ofFn_get,aesAffineValueTruthIndex] using
    current_cnf_nary_truth_index_bound bits.length bits.get

theorem aes_affine_value_index_named (names : List String) (assignment : String → Bool) :
    aesAffineValueTruthIndex (names.map assignment) = cnfNaryMetadataIndex names assignment := by
  simp only [aesAffineValueTruthIndex,cnfNaryMetadataIndex,List.foldl_map]

theorem aes_affine_value_index_shift_step (index : Nat) (bit : Bool) :
    2 * index + bit.toNat = (index <<< 1) ||| bit.toNat := by
  have bound : bit.toNat < 2 ^ 1 := by cases bit <;> decide
  simpa [Nat.shiftLeft_eq,Nat.mul_comm] using Nat.shiftLeft_add_eq_or_of_lt bound index

theorem aes_affine_value_index_shift_fold (bits : List Bool) :
    aesAffineValueTruthIndex bits =
      bits.foldl (fun index bit => (index <<< 1) ||| bit.toNat) 0 := by
  unfold aesAffineValueTruthIndex
  congr 1
  funext index bit
  exact aes_affine_value_index_shift_step index bit

theorem aes_affine_value_nat_of_nat (value : Nat) :
    aesAffineValueNat (.integer (Int.ofNat value)) = some value := by
  have nonnegative : ¬ Int.ofNat value < 0 := not_lt.mpr (Int.natCast_nonneg value)
  simp only [aesAffineValueNat,aesAffineNumericScalar,bind,Option.bind,
    nonnegative,ite_false]
  rfl

theorem aes_affine_value_numeric_sequence_of_ints (values : List Int) :
    aesAffineNumericSequence (.tuple (values.map AesAffinePythonValue.integer)) = some values := by
  induction values with
  | nil => rfl
  | cons value rest ih =>
    simp only [aesAffineNumericSequence,List.map_cons,List.mapM_cons,aesAffineNumericScalar] at *
    rw [ih]
    rfl

theorem aes_affine_numerical_output_sum (position : Nat) (coefficients : List Int)
    (constant : Int) (bits : List Bool) :
    aesAffineNumericalOutput (.tuple [.integer 2,.integer (Int.ofNat position),
      .tuple (coefficients.map AesAffinePythonValue.integer),.integer constant]) bits =
      some (decide (Int.land (constant + aesAffineValueWeightedSum coefficients bits)
        (1 <<< (position : Int)) ≠ 0)) := by
  have code : aesAffineValueNat (.integer 2) = some 2 := rfl
  simp only [aesAffineNumericalOutput,aesAffineValueSequence,code,aes_affine_value_nat_of_nat,
    bind,Option.bind,aes_affine_value_numeric_sequence_of_ints,aesAffineNumericScalar,pure]

theorem aes_affine_numerical_output_selection (a b c : Bool) :
    aesAffineNumericalOutput (.tuple [.integer 3]) [a,b,c] = some (if a then b else c) := by
  rfl

theorem aes_affine_numerical_output_majority (a b c : Bool) :
    aesAffineNumericalOutput (.tuple [.integer 4]) [a,b,c] =
      some (decide (2 ≤ a.toNat + b.toNat + c.toNat)) := by
  rfl

theorem aes_affine_numerical_output_xorcimply (a b c : Bool) :
    aesAffineNumericalOutput (.tuple [.integer 5]) [a,b,c] = some (Bool.xor a (b || !c)) := by
  rfl

theorem aes_affine_numerical_output_gf16 (position : Nat) (bits : List Bool) :
    aesAffineNumericalOutput (.tuple [.integer 6,.integer (Int.ofNat position)]) bits =
      (aesAffineValueGf16Inverse bits).bind (fun outputs => outputs[position]?) := by
  have code : aesAffineValueNat (.integer 6) = some 6 := rfl
  simp only [aesAffineNumericalOutput,aesAffineValueSequence,code,aes_affine_value_nat_of_nat,bind,Option.bind]

theorem aes_affine_numerical_output_gf4 (position : Nat) (bits : List Bool) :
    aesAffineNumericalOutput (.tuple [.integer 7,.integer (Int.ofNat position)]) bits =
      (aesAffineValueGf4 bits).bind (fun outputs => outputs[position]?) := by
  have code : aesAffineValueNat (.integer 7) = some 7 := rfl
  simp only [aesAffineNumericalOutput,aesAffineValueSequence,code,aes_affine_value_nat_of_nat,bind,Option.bind]

theorem aes_affine_numerical_output_truth_table (mask : Int) (bits : List Bool) :
    aesAffineNumericalOutput (.tuple [.integer 8,.integer mask]) bits =
      some (decide (Int.land (mask >>> (aesAffineValueTruthIndex bits : Int)) 1 ≠ 0)) := by
  rfl

theorem aes_affine_value_sequence_list_tuple (identity : Nat)
    (children : List AesAffinePythonValue) :
    aesAffineValueSequence (.list identity children) = aesAffineValueSequence (.tuple children) := by
  rfl

theorem aes_affine_numerical_output_list_tuple (identity : Nat)
    (fields : List AesAffinePythonValue) (bits : List Bool) :
    aesAffineNumericalOutput (.list identity fields) bits =
      aesAffineNumericalOutput (.tuple fields) bits := by
  rfl

theorem aes_affine_marker_logic_actual_index (tables : AesAffinePythonValue) (selected : Nat)
    (bits : List Bool) :
    aesAffineMarkerValue 17 selected tables bits =
      (aesAffineSelectedTruthTable tables selected).map (fun mask => decide
        (Int.land mask (1 <<< ((∑ i : Fin bits.length,
          (bits.get i.rev).toNat <<< i.val) : Int)) ≠ 0)) := by
  simp only [aesAffineMarkerValue,aes_affine_value_index_source,Nat.cast_sum]
  cases aesAffineSelectedTruthTable tables selected <;> rfl

theorem aes_affine_marker_qubo_selected (coefficients substitutions : AesAffinePythonValue)
    (outputs : List AesAffinePythonValue) (selected : Nat) (bits : List Bool) :
    aesAffineMarkerValue 18 selected (.tuple [coefficients,substitutions,.tuple outputs]) bits =
      (outputs[selected]?).bind (fun descriptor => aesAffineNumericalOutput descriptor bits) := by
  rfl

theorem aes_affine_wff_value_boolean (assignment : String → Bool) (fuel : Nat) (bit : Bool) :
    aesAffineWffValueFuel assignment (fuel + 1) (.boolean bit) = some bit := by
  rfl

theorem aes_affine_wff_value_named (assignment : String → Bool) (fuel identity : Nat) (name : String) :
    aesAffineWffValueFuel assignment (fuel + 1) (.list identity [.text name]) =
      some (assignment name) := by
  rfl

theorem aes_affine_wff_value_list_tuple (assignment : String → Bool) (fuel identity : Nat)
    (fields : List AesAffinePythonValue) :
    aesAffineWffValueFuel assignment fuel (.list identity fields) =
      aesAffineWffValueFuel assignment fuel (.tuple fields) := by
  cases fuel <;> rfl

theorem aes_affine_wff_value_not (assignment : String → Bool) (fuel identity : Nat)
    (child : AesAffinePythonValue) :
    aesAffineWffValueFuel assignment (fuel + 1) (.list identity [.integer 0,child]) =
      (aesAffineWffValueFuel assignment fuel child).map Bool.not := by
  rfl

/-- Actual child evaluations, then their actual computed ordered bit index.
No atom truth-value function or independently chosen index is a parameter. -/
theorem aes_affine_wff_value_marker (assignment : String → Bool) (fuel identity tag selected : Nat)
    (specification : AesAffinePythonValue) (inputs : List AesAffinePythonValue) :
    aesAffineWffValueFuel assignment (fuel + 1) (.list identity
      [.integer (Int.ofNat tag),.integer (Int.ofNat selected),specification,.tuple inputs]) =
      (inputs.mapM (aesAffineWffValueFuel assignment fuel)).bind
        (aesAffineMarkerValue tag selected specification) := by
  simp only [aesAffineWffValueFuel,aes_affine_value_nat_of_nat,aesAffineValueSequence,bind,Option.bind]

theorem aes_affine_wff_value_named_inputs (assignment : String → Bool)
    (fuel : Nat) (identity : String → Nat) (names : List String) :
    ((names.map (fun name => AesAffinePythonValue.list (identity name) [.text name])).mapM
      (aesAffineWffValueFuel assignment (fuel + 1))) = some (names.map assignment) := by
  induction names with
  | nil => rfl
  | cons name rest ih =>
    simp only [List.map_cons,List.mapM_cons,aes_affine_wff_value_named,ih]
    rfl

/-- The full selected tag17 value with indices derived from ACTUAL name reads;
arbitrary names/repetition/aliases and arbitrary signed numerical masks remain. -/
theorem aes_affine_wff_logic_named_value (assignment : String → Bool) (fuel identity selected : Nat)
    (identities : String → Nat) (tables : AesAffinePythonValue) (names : List String) :
    aesAffineWffValueFuel assignment (fuel + 2) (.list identity
      [.integer 17,.integer (Int.ofNat selected),tables,
       .tuple (names.map (fun name => .list (identities name) [.text name]))]) =
      (aesAffineSelectedTruthTable tables selected).map (fun mask => decide
        (Int.land mask (1 <<< (cnfNaryMetadataIndex names assignment : Int)) ≠ 0)) := by
  have marker := aes_affine_wff_value_marker assignment (fuel + 1) identity 17 selected tables
    (names.map (fun name => AesAffinePythonValue.list (identities name) [.text name]))
  have evaluation : aesAffineWffValueFuel assignment (fuel + 2) (.list identity
      [.integer 17,.integer (Int.ofNat selected),tables,
       .tuple (names.map (fun name => .list (identities name) [.text name]))]) =
      ((names.map (fun name => AesAffinePythonValue.list (identities name) [.text name])).mapM
        (aesAffineWffValueFuel assignment (fuel + 1))).bind
        (aesAffineMarkerValue 17 selected tables) := by
    simpa [Nat.add_assoc] using marker
  rw [evaluation,aes_affine_wff_value_named_inputs]
  simp only [bind,Option.bind,aesAffineMarkerValue,aes_affine_value_index_named]
  cases aesAffineSelectedTruthTable tables selected <;> rfl

/-- Identity18 key equality reconstructs the ENTIRE actual raw payload under
the common live heap. Consequently the full recursive interpreter,including
all numerical output cases,agrees without a per-output value certificate. -/
theorem aes_affine_wff_qubo_equal_keys (heap : Nat → List AesAffinePythonValue)
    (assignment : String → Bool) (fuel first second : Nat)
    (a b c d e f : AesAffinePythonValue)
    (left : AesAffineStableHeap heap (.list first [.integer 18,a,b,c]))
    (right : AesAffineStableHeap heap (.list second [.integer 18,d,e,f]))
    (same : aesAffineSeparatedFreeze (.list first [.integer 18,a,b,c]) =
      aesAffineSeparatedFreeze (.list second [.integer 18,d,e,f])) :
    aesAffineWffValueFuel assignment fuel (.list first [.integer 18,a,b,c]) =
      aesAffineWffValueFuel assignment fuel (.list second [.integer 18,d,e,f]) := by
  obtain ⟨rfl,rfl,rfl,rfl⟩ := aes_affine_atomic_equal_keys_full_payload
    heap first second a b c d e f left right same
  rfl

end CryptoQUBO
