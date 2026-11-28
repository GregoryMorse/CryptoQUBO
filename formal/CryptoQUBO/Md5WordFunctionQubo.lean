module
public import CryptoQUBO.HashMixedRadixWordBits
public import CryptoQUBO.ManuscriptHashGateFormulas
public import CryptoQUBO.ManuscriptMd5GateCorrection
public import CryptoQUBO.QuboBlockComposition
public import CryptoQUBO.ObservedCircuit
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem md5_gate_join_assignment (x : Assignment 4) (s : Assignment 1) :
    joinAssignment x s = currentSelectionAssignment (x 0) (x 1) (x 2) (x 3) (s 0) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 ∨ i.val = 4 := by omega
  rcases hi with h | h | h | h | h
  · have he : i = (0 : Fin 5) := Fin.ext h
    subst i
    rfl
  · have he : i = (1 : Fin 5) := Fin.ext h
    subst i
    rfl
  · have he : i = (2 : Fin 5) := Fin.ext h
    subst i
    rfl
  · have he : i = (3 : Fin 5) := Fin.ext h
    subst i
    rfl
  · have he : i = (4 : Fin 5) := Fin.ext h
    subst i
    rfl

theorem md5_selection_bit_encodes :
    Encodes (fun (x : Assignment 4) (s : Assignment 1) =>
      currentSelectionQubo.eval (joinAssignment x s))
      (fun x => x 3 = ((x 0 && x 1) || (!x 0 && x 2))) := by
  have he := current_selection_eq42_qubo_encodes
  refine ⟨?_, ?_⟩
  · intro x s
    change 0 ≤ currentSelectionQubo.eval (joinAssignment x s)
    rw [md5_gate_join_assignment]
    exact he.nonnegative (x 0, x 1, x 2, x 3) (s 0)
  · intro x
    constructor
    · rintro ⟨s, hs⟩
      apply (he.zero_iff (x 0, x 1, x 2, x 3)).mp
      exact ⟨s 0, by simpa only [md5_gate_join_assignment] using hs⟩
    · intro hx
      obtain ⟨s, hs⟩ := (he.zero_iff (x 0, x 1, x 2, x 3)).mpr hx
      exact ⟨fun _ => s, by simpa only [md5_gate_join_assignment] using hs⟩

theorem md5_corrected_i_bit_encodes :
    Encodes (fun (x : Assignment 4) (s : Assignment 1) =>
      currentMd5GateQubo.eval (joinAssignment x s))
      (fun x => x 3 = (x 0 ^^ (x 1 || !x 2))) := by
  have he := corrected_md5_eq44_qubo_encodes
  have hj : ∀ (x : Assignment 4) (s : Assignment 1),
      joinAssignment x s = currentMd5GateAssignment (x 0) (x 1) (x 2) (x 3) (s 0) :=
    md5_gate_join_assignment
  refine ⟨?_, ?_⟩
  · intro x s
    change 0 ≤ currentMd5GateQubo.eval (joinAssignment x s)
    rw [hj]
    exact he.nonnegative (x 0, x 1, x 2, x 3) (s 0)
  · intro x
    constructor
    · rintro ⟨s, hs⟩
      apply (he.zero_iff (x 0, x 1, x 2, x 3)).mp
      exact ⟨s 0, by simpa only [hj] using hs⟩
    · intro hx
      obtain ⟨s, hs⟩ := (he.zero_iff (x 0, x 1, x 2, x 3)).mpr hx
      exact ⟨fun _ => s, by simpa only [hj] using hs⟩

def md5GPrimaryMap (i : Fin 4) : Fin 4 :=
  match i.val with | 0 => 2 | 1 => 0 | 2 => 1 | _ => 3

def md5HPrimaryMap (i : Fin 4) : Fin 4 :=
  match i.val with | 0 => 3 | 1 => 0 | 2 => 1 | _ => 2

def md5IPrimaryMap (i : Fin 4) : Fin 4 :=
  match i.val with | 0 => 1 | 1 => 0 | 2 => 2 | _ => 3

/-- Actual published/corrected quadratic gadgets, in primary order b,c,d,out. -/
def md5FunctionBitQubo : Md5Kind → Quadratic (4+1)
  | .f => currentSelectionQubo
  | .g => pullbackPrimaryQubo 4 4 1 md5GPrimaryMap currentSelectionQubo
  | .h => pullbackPrimaryQubo 4 4 1 md5HPrimaryMap (xorOutputQubo 3)
  | .i => pullbackPrimaryQubo 4 4 1 md5IPrimaryMap currentMd5GateQubo

theorem md5_function_bit_qubo_encodes (kind : Md5Kind) :
    Encodes (fun (x : Assignment 4) (s : Assignment 1) =>
      (md5FunctionBitQubo kind).eval (joinAssignment x s))
      (fun x => x 3 = md5BitFunction kind (x 0) (x 1) (x 2)) := by
  cases kind with
  | f => exact md5_selection_bit_encodes
  | g =>
    have he := pullback_primary_encodes 4 4 1 md5GPrimaryMap currentSelectionQubo
      _ md5_selection_bit_encodes
    simpa [md5FunctionBitQubo, md5GPrimaryMap, md5BitFunction, Bool.and_comm] using he
  | h =>
    have he := pullback_primary_encodes 4 4 1 md5HPrimaryMap (xorOutputQubo 3)
      _ (xor_output_encodes_assignments 3)
    simpa [md5FunctionBitQubo, md5HPrimaryMap, md5BitFunction, parity, Bool.xor_assoc] using he
  | i =>
    have he := pullback_primary_encodes 4 4 1 md5IPrimaryMap currentMd5GateQubo
      _ md5_corrected_i_bit_encodes
    simpa [md5FunctionBitQubo, md5IPrimaryMap, md5BitFunction] using he

def md5FunctionBitWires {P : Nat} (b c d out : Fin 32 → Fin P)
    (i : Fin 32) (j : Fin 4) : Fin P :=
  match j.val with | 0 => b i | 1 => c i | 2 => d i | _ => out i

/-- All bit auxiliaries have disjoint slots; primary maps may alias arbitrarily. -/
def md5FunctionWordQubo {P : Nat} (kind : Md5Kind) (b c d out : Fin 32 → Fin P) :
    Quadratic (P+32) :=
  quboBlockQubo (md5FunctionBitWires b c d out) (fun _ => md5FunctionBitQubo kind)

theorem md5_function_word_qubo_encodes {P : Nat} (kind : Md5Kind)
    (b c d out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment 32) =>
      (md5FunctionWordQubo kind b c d out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) =
        md5ReferenceFunction kind (hashFlatWord 32 (fun i => x (b i)))
          (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))) := by
  have he := qubo_block_qubo_encodes (md5FunctionBitWires b c d out)
    (fun _ : Fin 32 => md5FunctionBitQubo kind)
    (fun _ x => x 3 = md5BitFunction kind (x 0) (x 1) (x 2))
    (fun _ => md5_function_bit_qubo_encodes kind)
  have flatbit : ∀ (bits : Assignment 32) (i : Fin 32),
      (hashFlatWord 32 bits).getLsbD i.val = bits i :=
    fun bits i => congrFun (hash_flat_word_bits 32 bits) i
  refine ⟨he.nonnegative, ?_⟩
  intro x
  change (∃ s, (quboBlockQubo (md5FunctionBitWires b c d out)
    (fun _ => md5FunctionBitQubo kind)).eval (joinAssignment x s) = 0) ↔ _
  rw [he.zero_iff]
  constructor
  · intro hx
    apply BitVec.eq_of_getLsbD_eq_iff.mpr
    intro i hi
    rw [flatbit _ ⟨i, hi⟩, md5_reference_function_bit kind _ _ _ ⟨i, hi⟩,
      flatbit, flatbit, flatbit]
    simpa [md5FunctionBitWires] using hx ⟨i, hi⟩
  · intro hx i
    have hb := congrArg (fun word : Md5Word => word.getLsbD i.val) hx
    rw [flatbit, md5_reference_function_bit kind _ _ _ i, flatbit, flatbit, flatbit] at hb
    simpa [md5FunctionBitWires] using hb

def md5FunctionWordConstraint {P : Nat} (kind : Md5Kind) (b c d out : Fin 32 → Fin P) :
    CompiledConstraint P where
  auxiliaryCount := 32
  qubo := md5FunctionWordQubo kind b c d out
  relation := fun x => hashFlatWord 32 (fun i => x (out i)) =
    md5ReferenceFunction kind (hashFlatWord 32 (fun i => x (b i)))
      (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
  certificate := md5_function_word_qubo_encodes kind b c d out

def md5RotationConstraints {P : Nat} (s : Nat) (hs : s < 32)
    (input out : Fin 32 → Fin P) : List (CompiledConstraint P) :=
  List.ofFn (fun i : Fin 32 =>
    circuitEqualityConstraint (out i) (input (hashRotateBitIndex 32 s hs i)))

theorem md5_rotation_constraints_relation {P : Nat} (s : Nat) (hs : s < 32)
    (input out : Fin 32 → Fin P) (x : Assignment P) :
    (∀ c ∈ md5RotationConstraints s hs input out, c.relation x) ↔
      hashFlatWord 32 (fun i => x (out i)) = (hashFlatWord 32 (fun i => x (input i))).rotateLeft s := by
  have flatbit : ∀ (bits : Assignment 32) (i : Fin 32),
      (hashFlatWord 32 bits).getLsbD i.val = bits i :=
    fun bits i => congrFun (hash_flat_word_bits 32 bits) i
  change (∀ c ∈ List.ofFn (fun i : Fin 32 =>
    circuitEqualityConstraint (out i) (input (hashRotateBitIndex 32 s hs i))), c.relation x) ↔ _
  rw [constraint_family_of_fn_relation]
  constructor
  · intro hx
    apply BitVec.eq_of_getLsbD_eq_iff.mpr
    intro i hi
    rw [flatbit _ ⟨i, hi⟩, hash_word_rotate_bit 32 s hs _ ⟨i, hi⟩, flatbit]
    exact (circuit_equality_constraint_relation _ _ x).mp (hx ⟨i, hi⟩)
  · intro hx i
    apply (circuit_equality_constraint_relation _ _ x).mpr
    have hb := congrArg (fun word : Md5Word => word.getLsbD i.val) hx
    rw [flatbit, hash_word_rotate_bit 32 s hs _ i, flatbit] at hb
    exact hb

def md5RotationWordConstraint {P : Nat} (s : Nat) (hs : s < 32)
    (input out : Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := constraintFamilyAuxiliaryCount (md5RotationConstraints s hs input out)
  qubo := constraintFamilyQubo (md5RotationConstraints s hs input out)
  relation := fun x => hashFlatWord 32 (fun i => x (out i)) =
    (hashFlatWord 32 (fun i => x (input i))).rotateLeft s
  certificate := by
    have he := constraint_family_encodes (md5RotationConstraints s hs input out)
    exact ⟨he.nonnegative, fun x => (he.zero_iff x).trans (md5_rotation_constraints_relation s hs input out x)⟩

end CryptoQUBO
