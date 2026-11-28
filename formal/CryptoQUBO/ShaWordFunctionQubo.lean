module
public import CryptoQUBO.Md5WordFunctionQubo
public import CryptoQUBO.ShaSourceCore
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem sha_choice_word_qubo_encodes {P : Nat} (b c d out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment 32) =>
      (md5FunctionWordQubo .f b c d out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) =
        shaFipsChoice (hashFlatWord 32 (fun i => x (b i)))
          (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))) := by
  simpa only [← sha_source_choice, md5ReferenceFunction, shaSourceChoice] using
    md5_function_word_qubo_encodes .f b c d out

def shaChoiceWordConstraint {P : Nat} (b c d out : Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := 32
  qubo := md5FunctionWordQubo .f b c d out
  relation := fun x => hashFlatWord 32 (fun i => x (out i)) =
    shaFipsChoice (hashFlatWord 32 (fun i => x (b i)))
      (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
  certificate := sha_choice_word_qubo_encodes b c d out

theorem sha_majority_bit_qubo_encodes :
    Encodes (fun (x : Assignment 4) (s : Assignment 0) => currentMajorityQubo.eval (joinAssignment x s))
      (fun x => x 3 = ((x 0 && x 1) || (x 0 && x 2) || (x 1 && x 2))) := by
  have hj : ∀ (x : Assignment 4) (s : Assignment 0),
      joinAssignment x s = currentMajorityAssignment (x 0) (x 1) (x 2) (x 3) := by
    intro x s
    funext i
    have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 := by have h := i.isLt; omega
    rcases hi with h | h | h | h
    · have he : i = (0 : Fin 4) := Fin.ext h
      subst i
      rfl
    · have he : i = (1 : Fin 4) := Fin.ext h
      subst i
      rfl
    · have he : i = (2 : Fin 4) := Fin.ext h
      subst i
      rfl
    · have he : i = (3 : Fin 4) := Fin.ext h
      subst i
      rfl
  have he := current_majority_eq43_no_aux_qubo_encodes
  refine ⟨?_, ?_⟩
  · intro x s
    change 0 ≤ currentMajorityQubo.eval (joinAssignment x s)
    rw [hj]
    exact he.nonnegative (x 0,x 1,x 2,x 3) ()
  · intro x
    constructor
    · rintro ⟨s,hs⟩
      exact (he.zero_iff (x 0,x 1,x 2,x 3)).mp ⟨(),by simpa only [hj] using hs⟩
    · intro hx
      obtain ⟨_,hs⟩ := (he.zero_iff (x 0,x 1,x 2,x 3)).mpr hx
      exact ⟨fun _ => false,by simpa only [hj] using hs⟩

def shaMajorityWordQubo {P : Nat} (b c d out : Fin 32 → Fin P) : Quadratic (P+0) :=
  quboBlockQubo (a := 0) (md5FunctionBitWires b c d out) (fun _ => currentMajorityQubo)

theorem sha_majority_word_qubo_encodes {P : Nat} (b c d out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P) (s : Assignment 0) =>
      (shaMajorityWordQubo b c d out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) =
        shaFipsMajority (hashFlatWord 32 (fun i => x (b i)))
          (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))) := by
  have he := qubo_block_qubo_encodes (a := 0) (md5FunctionBitWires b c d out)
    (fun _ : Fin 32 => currentMajorityQubo)
    (fun _ x => x 3 = ((x 0 && x 1) || (x 0 && x 2) || (x 1 && x 2)))
    (fun _ => sha_majority_bit_qubo_encodes)
  have flatbit : ∀ (bits : Assignment 32) (i : Fin 32),
      (hashFlatWord 32 bits).getLsbD i.val = bits i :=
    fun bits i => congrFun (hash_flat_word_bits 32 bits) i
  refine ⟨he.nonnegative, ?_⟩
  intro x
  change (∃ s, (quboBlockQubo (a := 0) (md5FunctionBitWires b c d out)
    (fun _ => currentMajorityQubo)).eval (joinAssignment x s) = 0) ↔ _
  rw [he.zero_iff, ← sha_source_majority]
  constructor
  · intro hx
    apply BitVec.eq_of_getLsbD_eq_iff.mpr
    intro i hi
    simp only [shaSourceMajority, BitVec.getLsbD_or, BitVec.getLsbD_and,
      flatbit _ ⟨i,hi⟩]
    simpa [md5FunctionBitWires] using hx ⟨i,hi⟩
  · intro hx i
    have hb := congrArg (fun word : ShaWord => word.getLsbD i.val) hx
    simp only [shaSourceMajority, BitVec.getLsbD_or, BitVec.getLsbD_and, flatbit] at hb
    simpa [md5FunctionBitWires] using hb

def shaMajorityWordConstraint {P : Nat} (b c d out : Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := 0
  qubo := shaMajorityWordQubo b c d out
  relation := fun x => hashFlatWord 32 (fun i => x (out i)) =
    shaFipsMajority (hashFlatWord 32 (fun i => x (b i)))
      (hashFlatWord 32 (fun i => x (c i))) (hashFlatWord 32 (fun i => x (d i)))
  certificate := sha_majority_word_qubo_encodes b c d out

def shaRotateRightWires {P : Nat} (s : Nat) (input : Fin 32 → Fin P) (i : Fin 32) : Fin P :=
  input ⟨(s%32+i.val)%32,Nat.mod_lt _ (by decide)⟩

theorem sha_rotate_right_wires_eval {P : Nat} (s : Nat) (input : Fin 32 → Fin P) (x : Assignment P) :
    hashFlatWord 32 (fun i => x (shaRotateRightWires s input i)) =
      (hashFlatWord 32 (fun i => x (input i))).rotateRight s := by
  have flatbit : ∀ (bits : Assignment 32) (i : Fin 32),
      (hashFlatWord 32 bits).getLsbD i.val = bits i :=
    fun bits i => congrFun (hash_flat_word_bits 32 bits) i
  apply BitVec.eq_of_getLsbD_eq_iff.mpr
  intro i hi
  rw [flatbit _ ⟨i,hi⟩, BitVec.getLsbD_rotateRight]
  have hs : s%32 < 32 := Nat.mod_lt _ (by decide)
  by_cases h : i < 32-s%32
  · have hj : s%32+i < 32 := by omega
    rw [ite_eq_left h, flatbit _ ⟨s%32+i,hj⟩]
    simp only [shaRotateRightWires, Nat.mod_eq_of_lt hj]
  · have hj : i-(32-s%32) < 32 := by omega
    rw [ite_eq_right h]
    simp only [hi, decide_true, Bool.true_and, flatbit _ ⟨i-(32-s%32),hj⟩]
    change x (input ⟨(s%32+i)%32,_⟩) = x (input ⟨i-(32-s%32),hj⟩)
    apply congrArg (fun j : Fin 32 => x (input j))
    apply Fin.ext
    change (s%32+i)%32 = i-(32-s%32)
    omega

def shaShiftRightWires {P : Nat} (s : Nat) (input : Fin 32 → Fin P) (zero : Fin P) (i : Fin 32) : Fin P :=
  if h : s+i.val < 32 then input ⟨s+i.val,h⟩ else zero

theorem sha_shift_right_wires_eval {P : Nat} (s : Nat) (input : Fin 32 → Fin P) (zero : Fin P)
    (x : Assignment P) (hz : x zero = false) :
    hashFlatWord 32 (fun i => x (shaShiftRightWires s input zero i)) =
      (hashFlatWord 32 (fun i => x (input i))) >>> s := by
  have flatbit : ∀ (bits : Assignment 32) (i : Fin 32),
      (hashFlatWord 32 bits).getLsbD i.val = bits i :=
    fun bits i => congrFun (hash_flat_word_bits 32 bits) i
  apply BitVec.eq_of_getLsbD_eq_iff.mpr
  intro i hi
  rw [flatbit _ ⟨i,hi⟩, BitVec.getLsbD_ushiftRight]
  by_cases h : s+i < 32
  · simp only [shaShiftRightWires, h, ↓reduceDIte, flatbit _ ⟨s+i,h⟩]
  · simp only [shaShiftRightWires, h, ↓reduceDIte, hz]
    exact (BitVec.getLsbD_of_ge _ (s+i) (by omega : 32 ≤ s+i)).symm

def shaSigmaChain {P : Nat} (r0 r1 r2 : Nat) (logical : Bool)
    (input out : Fin 32 → Fin P) : CompiledConstraint (P+1) :=
  let lifted := fun i => inputIndex P 1 (input i)
  md5FunctionWordConstraint .h (shaRotateRightWires r0 lifted) (shaRotateRightWires r1 lifted)
    (if logical then shaShiftRightWires r2 lifted (auxIndex P 1 0) else shaRotateRightWires r2 lifted)
    (fun i => inputIndex P 1 (out i))

def shaSigmaWordQubo {P : Nat} (r0 r1 r2 : Nat) (logical : Bool)
    (input out : Fin 32 → Fin P) : Quadratic (P+(shaSigmaChain r0 r1 r2 logical input out).auxiliaryCount) :=
  restrictPrimaryQubo P 1 _ (fun _ => false) (shaSigmaChain r0 r1 r2 logical input out).qubo

theorem sha_sigma_word_qubo_encodes {P : Nat} (r0 r1 r2 : Nat) (logical : Bool)
    (input out : Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (shaSigmaChain r0 r1 r2 logical input out).auxiliaryCount) =>
        (shaSigmaWordQubo r0 r1 r2 logical input out).eval (joinAssignment x s))
      (fun x => hashFlatWord 32 (fun i => x (out i)) =
        ((hashFlatWord 32 (fun i => x (input i))).rotateRight r0 ^^^
          (hashFlatWord 32 (fun i => x (input i))).rotateRight r1) ^^^
        (if logical then (hashFlatWord 32 (fun i => x (input i))) >>> r2
          else (hashFlatWord 32 (fun i => x (input i))).rotateRight r2)) := by
  have he := restrict_primary_encodes P 1 _ (fun _ => false) _ _
    (shaSigmaChain r0 r1 r2 logical input out).certificate
  refine ⟨he.nonnegative, ?_⟩
  intro x
  have flat : ∀ wire : Fin 32 → Fin P,
      hashFlatWord 32 (fun i => joinAssignment x (fun _ => false) (inputIndex P 1 (wire i))) =
        hashFlatWord 32 (fun i => x (wire i)) := by
    intro wire
    simp only [joinAssignment_input]
  exact (he.zero_iff x).trans (by
    change hashFlatWord 32 (fun i => joinAssignment x (fun _ => false) (inputIndex P 1 (out i))) =
      md5ReferenceFunction .h _ _ _ ↔ _
    simp only [md5ReferenceFunction, sha_rotate_right_wires_eval, flat]
    cases logical with
    | false => simp only [Bool.false_eq_true, ↓reduceIte, sha_rotate_right_wires_eval, flat]
    | true =>
      have hz : joinAssignment x (fun _ => false) (auxIndex P 1 0) = false := by
        simp only [joinAssignment_aux]
      have hh := sha_shift_right_wires_eval r2 (fun i => inputIndex P 1 (input i))
        (auxIndex P 1 0) (joinAssignment x (fun _ => false)) hz
      simp only [↓reduceIte]
      rw [hh, flat])

inductive Sha256SigmaKind where
  | small0 : Sha256SigmaKind
  | small1 : Sha256SigmaKind
  | big0 : Sha256SigmaKind
  | big1 : Sha256SigmaKind

def sha256SigmaShape : Sha256SigmaKind → Nat × Nat × Nat × Bool
  | .small0 => (7,18,3,true)
  | .small1 => (17,19,10,true)
  | .big0 => (2,13,22,false)
  | .big1 => (6,11,25,false)

def sha256SigmaSpec : Sha256SigmaKind → ShaWord → ShaWord
  | .small0 => sha256FipsSmall0
  | .small1 => sha256FipsSmall1
  | .big0 => sha256FipsBig0
  | .big1 => sha256FipsBig1

def sha256SigmaWordConstraint {P : Nat} (kind : Sha256SigmaKind) (input out : Fin 32 → Fin P) :
    CompiledConstraint P where
  auxiliaryCount := (shaSigmaChain (sha256SigmaShape kind).1 (sha256SigmaShape kind).2.1
    (sha256SigmaShape kind).2.2.1 (sha256SigmaShape kind).2.2.2 input out).auxiliaryCount
  qubo := shaSigmaWordQubo (sha256SigmaShape kind).1 (sha256SigmaShape kind).2.1
    (sha256SigmaShape kind).2.2.1 (sha256SigmaShape kind).2.2.2 input out
  relation := fun x => hashFlatWord 32 (fun i => x (out i)) =
    sha256SigmaSpec kind (hashFlatWord 32 (fun i => x (input i)))
  certificate := by
    cases kind <;> exact sha_sigma_word_qubo_encodes _ _ _ _ input out

end CryptoQUBO
