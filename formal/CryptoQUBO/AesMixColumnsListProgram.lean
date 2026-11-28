module
public import CryptoQUBO.AesMixColumnsSourceProgram
public import CryptoQUBO.AesMixColumnsListCodec
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- The WFF `not_` branch restricted to concrete Python Booleans. -/
def aesPythonBoolNot (a : Bool) : Bool := if a = false then true else false

/-- Concrete Booleans exit through the first two branches of WFF `xor`. -/
def aesPythonBoolXor (a b : Bool) : Bool :=
  if a = false then b else aesPythonBoolNot b

/-- Concrete Booleans exit through the first two branches of WFF `and_`. -/
def aesPythonBoolAnd (a b : Bool) : Bool := if a = false then false else b

def aesPythonBinaryApply {α β γ : Type} (op : α → β → γ)
    (a : List α) (b : List β) : List γ :=
  (a.zip b).map (fun pair => op pair.1 pair.2)

def aesPythonBinaryApplyOne {α β γ : Type} (op : α → β → γ)
    (a : List α) (b : β) : List γ := a.map (fun x => op x b)

/-- The explicit-length branch used by `integer_to_bits(0x1B, 8)`. -/
def aesPythonIntegerBits (n width : Nat) : List Bool :=
  (List.range width).map (fun i => decide (n &&& (1 <<< i) ≠ 0))

/-- Literal list operations of `xtime`. The correspondence theorem below has
all eight input bits; its indexed reads are consequently in range. -/
def aesPythonXtimeList (a : List Bool) : List Bool :=
  aesPythonBinaryApply aesPythonBoolXor
    (false :: a.take (a.length - 1))
    (aesPythonBinaryApplyOne aesPythonBoolAnd (aesPythonIntegerBits 27 8)
      (a.getLastD false))

/-- Ordered source writes, retaining the saved original `t` and `u` values.
Only outer slots are replaced; this value model asserts no container separation. -/
def aesPythonForwardList (a : List (List Bool)) : List (List Bool) :=
  let xor := aesPythonBinaryApply aesPythonBoolXor
  let t := xor (xor (a.getD 0 []) (a.getD 1 []))
    (xor (a.getD 2 []) (a.getD 3 []))
  let u := a.getD 0 []
  let a := a.set 0 (xor (xor (a.getD 0 []) t)
    (aesPythonXtimeList (xor (a.getD 0 []) (a.getD 1 []))))
  let a := a.set 1 (xor (xor (a.getD 1 []) t)
    (aesPythonXtimeList (xor (a.getD 1 []) (a.getD 2 []))))
  let a := a.set 2 (xor (xor (a.getD 2 []) t)
    (aesPythonXtimeList (xor (a.getD 2 []) (a.getD 3 []))))
  a.set 3 (xor (xor (a.getD 3 []) t)
    (aesPythonXtimeList (xor (a.getD 3 []) u)))

def aesPythonInverseExpandedList (a : List (List Bool)) : List (List Bool) :=
  let xor := aesPythonBinaryApply aesPythonBoolXor
  let u := aesPythonXtimeList (aesPythonXtimeList
    (xor (a.getD 0 []) (a.getD 2 [])))
  let v := aesPythonXtimeList (aesPythonXtimeList
    (xor (a.getD 1 []) (a.getD 3 [])))
  let a := a.set 0 (xor (a.getD 0 []) u)
  let a := a.set 1 (xor (a.getD 1 []) v)
  let a := a.set 2 (xor (a.getD 2 []) u)
  let a := a.set 3 (xor (a.getD 3 []) v)
  aesPythonForwardList a

theorem aes_python_boolean_primitives :
    aesPythonBoolNot = Bool.not ∧ aesPythonBoolXor = Bool.xor ∧
      aesPythonBoolAnd = Bool.and := by
  constructor
  · funext a; cases a <;> rfl
  · constructor
    · funext a b; cases a <;> cases b <;> rfl
    · funext a b; cases a <;> cases b <;> rfl

theorem aes_python_binary_apply_byte {α β γ : Type} (op : α → β → γ)
    (a : Fin 8 → α) (b : Fin 8 → β) :
    aesPythonBinaryApply op (List.ofFn a) (List.ofFn b) =
      List.ofFn (fun i => op (a i) (b i)) := by rfl

theorem aes_python_binary_apply_one {α β γ : Type} {n : Nat} (op : α → β → γ)
    (a : Fin n → α) (b : β) :
    aesPythonBinaryApplyOne op (List.ofFn a) b =
      List.ofFn (fun i => op (a i) b) := by
  exact List.map_ofFn

theorem aes_python_xtime_list (a : Fin 8 → Bool) :
    aesPythonXtimeList (List.ofFn a) =
      List.ofFn (aesSourceXtime false Bool.xor a) := by
  unfold aesPythonXtimeList
  rw [aes_python_boolean_primitives.2.1, aes_python_boolean_primitives.2.2]
  have shifted : false :: (List.ofFn a).take ((List.ofFn a).length - 1) =
      List.ofFn (fun i : Fin 8 =>
        if h : i.val = 0 then false else a ⟨i.val - 1, by omega⟩) := by rfl
  have taps : aesPythonIntegerBits 27 8 = List.ofFn (fun i : Fin 8 =>
      decide ((27 / 2 ^ i.val) % 2 = 1)) := by rfl
  have last : (List.ofFn a).getLastD false = a 7 := by rfl
  rw [shifted, taps, last, aes_python_binary_apply_one, aes_python_binary_apply_byte]
  exact congrArg List.ofFn (aes_python_xtime_bits a)

theorem aes_python_column_list_forward (a : Fin 4 → Fin 8 → Bool) :
    aesPythonForwardList (List.ofFn (fun r => List.ofFn (a r))) =
      List.ofFn (fun r => List.ofFn (aesSourceForward false Bool.xor a r)) := by
  change aesPythonForwardList [List.ofFn (a 0), List.ofFn (a 1),
    List.ofFn (a 2), List.ofFn (a 3)] = _
  simp only [aesPythonForwardList, List.getD_cons_zero, List.getD_cons_succ,
    List.set_cons_zero, List.set_cons_succ, aes_python_boolean_primitives.2.1,
    aes_python_binary_apply_byte, aes_python_xtime_list]
  rfl

theorem aes_python_column_list_inverse (a : Fin 4 → Fin 8 → Bool) :
    aesPythonInverseExpandedList (List.ofFn (fun r => List.ofFn (a r))) =
      List.ofFn (fun r => List.ofFn (aesSourceInverseExpanded false Bool.xor a r)) := by
  change aesPythonInverseExpandedList [List.ofFn (a 0), List.ofFn (a 1),
    List.ofFn (a 2), List.ofFn (a 3)] = _
  simp only [aesPythonInverseExpandedList, List.getD_cons_zero, List.getD_cons_succ,
    List.set_cons_zero, List.set_cons_succ, aes_python_boolean_primitives.2.1,
    aes_python_binary_apply_byte, aes_python_xtime_list]
  change aesPythonForwardList (List.ofFn (fun r => List.ofFn
    (aesSourceColumn
      (aesSourceByteXor Bool.xor (a 0) (aesSourceXtime false Bool.xor
        (aesSourceXtime false Bool.xor (aesSourceByteXor Bool.xor (a 0) (a 2)))))
      (aesSourceByteXor Bool.xor (a 1) (aesSourceXtime false Bool.xor
        (aesSourceXtime false Bool.xor (aesSourceByteXor Bool.xor (a 1) (a 3)))))
      (aesSourceByteXor Bool.xor (a 2) (aesSourceXtime false Bool.xor
        (aesSourceXtime false Bool.xor (aesSourceByteXor Bool.xor (a 0) (a 2)))))
      (aesSourceByteXor Bool.xor (a 3) (aesSourceXtime false Bool.xor
        (aesSourceXtime false Bool.xor (aesSourceByteXor Bool.xor (a 1) (a 3))))) r))) = _
  rw [aes_python_column_list_forward]
  rfl

theorem aes_source_encoded_column_flatten {α : Type} (a : Fin 4 → Fin 8 → α) :
    (List.ofFn (fun r => List.ofFn (a r))).flatten =
      List.ofFn (aesSourceFlatten a) := by rfl

theorem aes_python_forward_list_all_inputs (z : Assignment 32) :
    (aesPythonForwardList (aesSourceByteSlices (List.ofFn z))).flatten =
      List.ofFn (xagApplyLinearRows aesMixForwardSourceRows z) := by
  rw [aes_source_byte_slices]
  change (aesPythonForwardList (List.ofFn (fun r =>
    List.ofFn (aesSourceUnflatten z r)))).flatten = _
  rw [aes_python_column_list_forward, aes_source_encoded_column_flatten]
  exact congrArg List.ofFn (aes_source_forward_program_all_inputs z)

theorem aes_python_inverse_list_all_inputs (z : Assignment 32) :
    (aesPythonInverseExpandedList (aesSourceByteSlices (List.ofFn z))).flatten =
      List.ofFn (xagApplyLinearRows aesMixInverseSourceRows z) := by
  rw [aes_source_byte_slices]
  change (aesPythonInverseExpandedList (List.ofFn (fun r =>
    List.ofFn (aesSourceUnflatten z r)))).flatten = _
  rw [aes_python_column_list_inverse, aes_source_encoded_column_flatten]
  exact congrArg List.ofFn (aes_source_inverse_program_all_inputs z)

end CryptoQUBO
