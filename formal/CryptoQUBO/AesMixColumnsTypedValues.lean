module
public import CryptoQUBO.AesMixColumnsMarkerValues
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- Numerical descriptor typing contains only data shapes, decoder equations,
arities and selected-position bounds. It never supplies an output bit. -/
inductive AesAffineOutputDescriptorDomain : Nat → AesAffinePythonValue → Prop where
  | sum : (arity : Nat) → (descriptor position coefficients constant : AesAffinePythonValue) →
      (j : Nat) → (cs : List Int) → (c : Int) →
      aesAffineValueSequence descriptor = some [.integer 2,position,coefficients,constant] →
      aesAffineValueNat position = some j → aesAffineNumericSequence coefficients = some cs →
      aesAffineNumericScalar constant = some c → AesAffineOutputDescriptorDomain arity descriptor
  | selection : (descriptor : AesAffinePythonValue) →
      aesAffineValueSequence descriptor = some [.integer 3] → AesAffineOutputDescriptorDomain 3 descriptor
  | majority : (descriptor : AesAffinePythonValue) →
      aesAffineValueSequence descriptor = some [.integer 4] → AesAffineOutputDescriptorDomain 3 descriptor
  | xorcimply : (descriptor : AesAffinePythonValue) →
      aesAffineValueSequence descriptor = some [.integer 5] → AesAffineOutputDescriptorDomain 3 descriptor
  | inverse : (descriptor position : AesAffinePythonValue) → (j : Nat) →
      aesAffineValueSequence descriptor = some [.integer 6,position] →
      aesAffineValueNat position = some j → j < 4 → AesAffineOutputDescriptorDomain 4 descriptor
  | product : (descriptor position : AesAffinePythonValue) → (j : Nat) →
      aesAffineValueSequence descriptor = some [.integer 7,position] →
      aesAffineValueNat position = some j → j < 2 → AesAffineOutputDescriptorDomain 4 descriptor
  | truthTable : (arity : Nat) → (descriptor table : AesAffinePythonValue) → (mask : Int) →
      aesAffineValueSequence descriptor = some [.integer 8,table] →
      aesAffineNumericScalar table = some mask → AesAffineOutputDescriptorDomain arity descriptor

/-- Marker typing checks the complete data layout and bounds. In particular,
all actual QUBO output descriptors have the declared input arity. Logical
reductions have their single output0 and nonempty inputs. -/
inductive AesAffineMarkerDomain : Nat → Nat → Nat → AesAffinePythonValue → Prop where
  | logic : (arity selected : Nat) → (specification : AesAffinePythonValue) → (tables : List Int) →
      aesAffineNumericSequence specification = some tables → selected < tables.length →
      AesAffineMarkerDomain arity 17 selected specification
  | qubo : (arity selected : Nat) →
      (specification coefficients substitutions outfuncs : AesAffinePythonValue) →
      (outputs : List AesAffinePythonValue) →
      aesAffineValueSequence specification = some [coefficients,substitutions,outfuncs] →
      aesAffineValueSequence outfuncs = some outputs → selected < outputs.length →
      (∀ descriptor ∈ outputs, AesAffineOutputDescriptorDomain arity descriptor) →
      AesAffineMarkerDomain arity 18 selected specification
  | logical : (arity tag : Nat) → (specification : AesAffinePythonValue) →
      19 ≤ tag → tag ≤ 22 → 0 < arity → AesAffineMarkerDomain arity tag 0 specification
  | affine : (arity selected : Nat) →
      (specification sourceMasks sourceConstants equationBasis : AesAffinePythonValue) →
      (masks constants : List Int) → (basis : List AesAffinePythonValue) →
      aesAffineValueSequence specification = some [sourceMasks,sourceConstants,equationBasis] →
      aesAffineNumericSequence sourceMasks = some masks →
      aesAffineNumericSequence sourceConstants = some constants →
      aesAffineValueSequence equationBasis = some basis →
      masks.length = constants.length → basis.length = masks.length → selected < masks.length →
      AesAffineMarkerDomain arity 23 selected specification

/-- Sufficient raw formula syntax. Numerical data is typed separately and is
never interpreted as a formula. The only leaves carrying values are Booleans
and names. No evaluator success, Boolean provider, heap or execution is assumed.
Bare text is an internal name leaf; source make_sym roots are singletons. -/
inductive AesAffineTypedFormula : AesAffinePythonValue → Prop where
  | boolean : (bit : Bool) → AesAffineTypedFormula (.boolean bit)
  | text : (name : String) → AesAffineTypedFormula (.text name)
  | variable : (root : AesAffinePythonValue) → (name : String) →
      aesAffineValueSequence root = some [.text name] → AesAffineTypedFormula root
  | negation : (root child : AesAffinePythonValue) →
      aesAffineValueSequence root = some [.integer 0,child] →
      AesAffineTypedFormula child → AesAffineTypedFormula root
  | binary : (root left right : AesAffinePythonValue) → (tag : Nat) →
      aesAffineValueSequence root = some [left,.integer (Int.ofNat tag),right] →
      7 ≤ tag → tag ≤ 16 → AesAffineTypedFormula left → AesAffineTypedFormula right →
      AesAffineTypedFormula root
  | marker : (root specification args : AesAffinePythonValue) → (tag selected : Nat) →
      (inputs : List AesAffinePythonValue) →
      aesAffineValueSequence root = some [.integer (Int.ofNat tag),.integer (Int.ofNat selected),specification,args] →
      aesAffineValueSequence args = some inputs →
      AesAffineMarkerDomain inputs.length tag selected specification →
      (∀ child ∈ inputs, AesAffineTypedFormula child) → AesAffineTypedFormula root

theorem aes_affine_descriptor_typed_total (arity : Nat) (descriptor : AesAffinePythonValue)
    (proper : AesAffineOutputDescriptorDomain arity descriptor) (bits : List Bool)
    (width : bits.length = arity) : ∃ bit, aesAffineNumericalOutput descriptor bits = some bit := by
  cases proper with
  | sum arity descriptor position coefficients constant j cs c shape pos coeff scalar =>
    simp only [aesAffineNumericalOutput,shape,show aesAffineValueNat (.integer 2) = some 2 from rfl,
      bind,Option.bind,pos,coeff,scalar]
    exact ⟨_,rfl⟩
  | selection descriptor shape =>
    obtain ⟨a,b,c,rfl⟩ := List.length_eq_three.mp width
    simp only [aesAffineNumericalOutput,shape,show aesAffineValueNat (.integer 3) = some 3 from rfl,bind,Option.bind]
    exact ⟨_,rfl⟩
  | majority descriptor shape =>
    obtain ⟨a,b,c,rfl⟩ := List.length_eq_three.mp width
    simp only [aesAffineNumericalOutput,shape,show aesAffineValueNat (.integer 4) = some 4 from rfl,bind,Option.bind]
    exact ⟨_,rfl⟩
  | xorcimply descriptor shape =>
    obtain ⟨a,b,c,rfl⟩ := List.length_eq_three.mp width
    simp only [aesAffineNumericalOutput,shape,show aesAffineValueNat (.integer 5) = some 5 from rfl,bind,Option.bind]
    exact ⟨_,rfl⟩
  | inverse descriptor position j shape pos bound =>
    obtain ⟨a,b,c,d,rfl⟩ := List.length_eq_four.mp width
    simp only [aesAffineNumericalOutput,shape,bind,Option.bind,show aesAffineValueNat (.integer 6) = some 6 from rfl,
      pos,aesAffineValueGf16Inverse]
    exact ⟨_,List.getElem?_eq_getElem (by simpa using bound)⟩
  | product descriptor position j shape pos bound =>
    obtain ⟨a,b,c,d,rfl⟩ := List.length_eq_four.mp width
    simp only [aesAffineNumericalOutput,shape,bind,Option.bind,show aesAffineValueNat (.integer 7) = some 7 from rfl,
      pos,aesAffineValueGf4]
    exact ⟨_,List.getElem?_eq_getElem (by simpa using bound)⟩
  | truthTable arity descriptor table mask shape scalar =>
    simp only [aesAffineNumericalOutput,shape,show aesAffineValueNat (.integer 8) = some 8 from rfl,
      bind,Option.bind,scalar]
    exact ⟨_,rfl⟩

theorem aes_affine_marker_typed_total (arity tag selected : Nat)
    (specification : AesAffinePythonValue) (proper : AesAffineMarkerDomain arity tag selected specification)
    (bits : List Bool) (width : bits.length = arity) :
    ∃ bit, aesAffineMarkerValue tag selected specification bits = some bit := by
  cases proper with
  | logic arity selected tables numeric bound =>
    simp only [aesAffineMarkerValue,aesAffineSelectedTruthTable,numeric,bind,Option.bind,
      List.getElem?_eq_getElem bound]
    exact ⟨_,rfl⟩
  | qubo arity selected coefficients substitutions outfuncs outputs shape seq bound typed =>
    simp only [aesAffineMarkerValue,shape,seq,bind,Option.bind,List.getElem?_eq_getElem bound]
    exact aes_affine_descriptor_typed_total arity outputs[selected]
      (typed _ (List.getElem_mem bound)) bits width
  | logical arity tag lower upper nonempty =>
    have positive : 0 < bits.length := by omega
    cases bits with
    | nil => simp at positive
    | cons bit rest =>
      have options : tag = 19 ∨ tag = 20 ∨ tag = 21 ∨ tag = 22 := by omega
      rcases options with rfl | rfl | rfl | rfl <;> exact ⟨_,rfl⟩
  | affine arity selected sourceMasks sourceConstants equationBasis masks constants basis
      shape numeric scalar seq same size bound =>
    have cbound : selected < constants.length := by omega
    simp only [aesAffineMarkerValue,shape,numeric,scalar,seq,same,size,bind,Option.bind,
      ne_eq,not_true_eq_false,or_self,ite_false,
      List.getElem?_eq_getElem bound,List.getElem?_eq_getElem cbound]
    exact ⟨_,rfl⟩

theorem aes_affine_binary_typed_total (tag : Nat) (lower : 7 ≤ tag) (upper : tag ≤ 16)
    (left right : Bool) : ∃ bit, aesAffineBinaryValue tag left right = some bit := by
  have options : tag = 7 ∨ tag = 8 ∨ tag = 9 ∨ tag = 10 ∨ tag = 11 ∨ tag = 12 ∨
      tag = 13 ∨ tag = 14 ∨ tag = 15 ∨ tag = 16 := by omega
  rcases options with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    exact ⟨_,rfl⟩

theorem aes_affine_value_sequence_evaluator (root : AesAffinePythonValue)
    (children : List AesAffinePythonValue) (sequence : aesAffineValueSequence root = some children)
    (assignment : String → Bool) (fuel : Nat) :
    aesAffineWffValueFuel assignment fuel root = aesAffineWffValueFuel assignment fuel (.tuple children) := by
  cases root <;> simp only [aesAffineValueSequence,Option.some.injEq,reduceCtorEq] at sequence
  · subst children
    rfl
  · subst children
    exact aes_affine_wff_value_list_tuple assignment fuel _ _

theorem aes_affine_value_sequence_child_work (root child : AesAffinePythonValue)
    (children : List AesAffinePythonValue) (sequence : aesAffineValueSequence root = some children)
    (member : child ∈ children) : aesAffinePythonWork child < aesAffinePythonWork root := by
  have bound : aesAffinePythonWork child ≤ (children.map aesAffinePythonWork).sum := by
    exact List.le_sum_of_mem (List.mem_map.mpr ⟨child,member,rfl⟩)
  cases root <;> simp only [aesAffineValueSequence,Option.some.injEq,reduceCtorEq] at sequence
  · subst children
    rw [(aes_affine_work_container _ 0).2]
    omega
  · subst children
    rw [(aes_affine_work_container _ _).1]
    omega

/-- Internal list composition for the actual evaluator. Its stability premises
are derived from typed child induction; they are not grammar constructors. -/
theorem aes_affine_evaluator_children_stable (assignment : String → Bool)
    (inputs : List AesAffinePythonValue)
    (children : ∀ child ∈ inputs, ∃ bit, ∀ fuel, aesAffinePythonWork child ≤ fuel →
      aesAffineWffValueFuel assignment fuel child = some bit) :
    ∃ bits : List Bool, bits.length = inputs.length ∧
      ∀ fuel, (∀ child ∈ inputs, aesAffinePythonWork child ≤ fuel) →
        inputs.mapM (aesAffineWffValueFuel assignment fuel) = some bits := by
  induction inputs with
  | nil => exact ⟨[],rfl,by simp⟩
  | cons child rest ih =>
    obtain ⟨bit,first⟩ := children child (by simp)
    obtain ⟨bits,size,later⟩ := ih (fun value member => children value (by simp [member]))
    refine ⟨bit :: bits,by simp [size],?_⟩
    intro fuel bound
    simp only [List.mapM_cons,first fuel (bound child (by simp)),bind,Option.bind]
    rw [later fuel (fun value member => bound value (by simp [member]))]
    rfl

/-- A typed formula has one stable Boolean value for every fuel at least its
structural source work. The bit is derived, and is independent of the fuel. -/
theorem aes_affine_typed_value_stable (assignment : String → Bool)
    (root : AesAffinePythonValue) (typed : AesAffineTypedFormula root) :
    ∃ bit, ∀ fuel, aesAffinePythonWork root ≤ fuel →
      aesAffineWffValueFuel assignment fuel root = some bit := by
  induction typed with
  | boolean bit =>
    refine ⟨bit,?_⟩
    intro fuel enough
    cases fuel with
    | zero => have positive := aes_affine_work_positive (.boolean bit); omega
    | succ fuel => rfl
  | text name =>
    refine ⟨assignment name,?_⟩
    intro fuel enough
    cases fuel with
    | zero => have positive := aes_affine_work_positive (.text name); omega
    | succ fuel => rfl
  | «variable» root name sequence =>
    refine ⟨assignment name,?_⟩
    intro fuel enough
    cases fuel with
    | zero => have positive := aes_affine_work_positive root; omega
    | succ fuel => rw [aes_affine_value_sequence_evaluator root _ sequence]; rfl
  | negation root child sequence proper ih =>
    obtain ⟨bit,stable⟩ := ih
    refine ⟨!bit,?_⟩
    intro fuel enough
    cases fuel with
    | zero => have positive := aes_affine_work_positive root; omega
    | succ fuel =>
      have smaller := aes_affine_value_sequence_child_work root child _ sequence (by simp)
      rw [aes_affine_value_sequence_evaluator root _ sequence]
      simp only [aesAffineWffValueFuel,bind,Option.bind]
      rw [stable fuel (by omega)]
      rfl
  | binary root left right tag sequence lower upper leftTyped rightTyped leftIH rightIH =>
    obtain ⟨a,leftStable⟩ := leftIH
    obtain ⟨b,rightStable⟩ := rightIH
    obtain ⟨bit,value⟩ := aes_affine_binary_typed_total tag lower upper a b
    refine ⟨bit,?_⟩
    intro fuel enough
    cases fuel with
    | zero => have positive := aes_affine_work_positive root; omega
    | succ fuel =>
      have leftSmall := aes_affine_value_sequence_child_work root left _ sequence (by simp)
      have rightSmall := aes_affine_value_sequence_child_work root right _ sequence (by simp)
      rw [aes_affine_value_sequence_evaluator root _ sequence]
      simp only [aesAffineWffValueFuel,aes_affine_value_nat_of_nat,bind,Option.bind]
      rw [leftStable fuel (by omega),rightStable fuel (by omega)]
      exact value
  | marker root specification args tag selected inputs sequence inputSequence domain proper ih =>
    obtain ⟨bits,size,children⟩ := aes_affine_evaluator_children_stable assignment inputs ih
    obtain ⟨bit,value⟩ := aes_affine_marker_typed_total inputs.length tag selected specification domain bits size
    refine ⟨bit,?_⟩
    intro fuel enough
    cases fuel with
    | zero => have positive := aes_affine_work_positive root; omega
    | succ fuel =>
      have argsSmall := aes_affine_value_sequence_child_work root args _ sequence (by simp)
      have bounds : ∀ child ∈ inputs, aesAffinePythonWork child ≤ fuel := by
        intro child member
        have smaller := aes_affine_value_sequence_child_work args child inputs inputSequence member
        omega
      rw [aes_affine_value_sequence_evaluator root _ sequence]
      simp only [aesAffineWffValueFuel,aes_affine_value_nat_of_nat,bind,Option.bind,inputSequence]
      rw [children fuel bounds]
      exact value

theorem aes_affine_typed_value_total (assignment : String → Bool)
    (root : AesAffinePythonValue) (typed : AesAffineTypedFormula root) :
    ∃ bit, aesAffineWffValueFuel assignment (aesAffinePythonWork root) root = some bit := by
  obtain ⟨bit,stable⟩ := aes_affine_typed_value_stable assignment root typed
  exact ⟨bit,stable _ le_rfl⟩

theorem aes_affine_typed_value_fuel_independent (assignment : String → Bool)
    (root : AesAffinePythonValue) (typed : AesAffineTypedFormula root) (first second : Nat)
    (firstEnough : aesAffinePythonWork root ≤ first) (secondEnough : aesAffinePythonWork root ≤ second) :
    aesAffineWffValueFuel assignment first root = aesAffineWffValueFuel assignment second root := by
  obtain ⟨bit,stable⟩ := aes_affine_typed_value_stable assignment root typed
  rw [stable first firstEnough,stable second secondEnough]

theorem aes_affine_value_sequence_iterable (root : AesAffinePythonValue)
    (children : List AesAffinePythonValue) (sequence : aesAffineValueSequence root = some children) :
    aesAffinePythonIterable root = some children := by
  cases root <;> simp [aesAffineValueSequence] at sequence
  all_goals subst children; rfl

theorem aes_affine_typed_pending_domain (root : AesAffinePythonValue)
    (typed : AesAffineTypedFormula root) : AesAffinePendingDomain root := by
  induction typed with
  | boolean bit => exact aes_affine_domain_boolean bit
  | text name => exact aes_affine_domain_text name
  | «variable» root name sequence =>
    cases root <;> simp [aesAffineValueSequence] at sequence
    · subst sequence; exact (aes_affine_domain_variable 0 name).2
    · subst sequence; exact (aes_affine_domain_variable _ name).1
  | negation root child sequence proper ih =>
    cases root <;> simp [aesAffineValueSequence] at sequence
    · subst sequence; exact (aes_affine_domain_negation 0 child ih).2
    · subst sequence; exact (aes_affine_domain_negation _ child ih).1
  | binary root left right tag sequence lower upper leftTyped rightTyped leftIH rightIH =>
    cases root <;> simp [aesAffineValueSequence] at sequence
    · subst sequence; exact (aes_affine_domain_binary 0 _ left right leftIH rightIH).2
    · subst sequence; exact (aes_affine_domain_binary _ _ left right leftIH rightIH).1
  | marker root specification args tag selected inputs sequence inputSequence domain proper ih =>
    have both : ∀ identity,
        AesAffinePendingDomain (.list identity [.integer (Int.ofNat tag),.integer (Int.ofNat selected),specification,args]) ∧
        AesAffinePendingDomain (.tuple [.integer (Int.ofNat tag),.integer (Int.ofNat selected),specification,args]) := by
      intro identity
      by_cases parity : (Int.ofNat tag : Int) = 21 ∨ (Int.ofNat tag : Int) = 22
      · exact aes_affine_domain_nary identity _ _ _ args inputs parity
          (aes_affine_value_sequence_iterable args inputs inputSequence) ih
      · exact aes_affine_domain_atomic_marker identity _ _ _ args parity
    cases root <;> simp [aesAffineValueSequence] at sequence
    · subst sequence; exact (both 0).2
    · subst sequence; exact (both _).1

/-- Both actual evaluation and corrected affine construction now succeed from
typed syntax. Constructor length guards are retained. This does not yet assert
the symbolic output-value equation, allocation or protected compiler contract. -/
theorem aes_affine_typed_inputs_constructor_total [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (masks constants : List Nat)
    (basis : List (Nat × Option Nat)) (inputsIdentity : Nat) (outputIdentity : Nat → Nat)
    (same : masks.length = constants.length) (width : basis.length = masks.length)
    (typed : ∀ term ∈ inputs, AesAffineTypedFormula term) :
    ∃ outputs, aesAffineSeparatedFullCall inputs masks constants basis inputsIdentity outputIdentity = some outputs := by
  exact aes_affine_separated_full_call_total inputs masks constants basis inputsIdentity outputIdentity
    same width (fun term member => aes_affine_typed_pending_domain term (typed term member))

end CryptoQUBO
