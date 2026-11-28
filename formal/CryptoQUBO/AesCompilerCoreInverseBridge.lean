module
public import Init.Data.Fin.Lemmas
public import CryptoQUBO.AesCompilerCorePolynomial
public import CryptoQUBO.AesCompilerCoreAtoms
@[expose] public section
set_option autoImplicit false
set_option backward.isDefEq.respectTransparency false
namespace CryptoQUBO

def aesCorePhysicalInput (z : Assignment 79) : GF256 :=
  (((z 0,z 1),(z 2,z 3)),((z 4,z 5),(z 6,z 7)))

def aesCorePhysicalOutput (z : Assignment 79) : GF256 :=
  (((z 8,z 9),(z 10,z 11)),((z 12,z 13),(z 14,z 15)))

def aesCorePhysicalWires (z : Assignment 79) : AesCoreAtomicWires :=
  (((z 20,z 21),(z 24,z 25),(z 28,z 29)),
   ((z 40,z 41),(z 42,z 43)),
   ((z 47,z 48),(z 51,z 52),(z 55,z 56)),
   ((z 59,z 60),(z 63,z 64),(z 67,z 68)))

def aesCorePhysicalWitness (z : Assignment 79) : AesCoreAtomicWitness :=
  (((z 22,z 23),(z 26,z 27),(z 30,z 31)),z 44,
   ((z 49,z 50),(z 53,z 54),(z 57,z 58)),
   ((z 61,z 62),(z 65,z 66),(z 69,z 70)))

def aesCoreTagParity (tag : Fin 89) (z : Assignment 79) : Bool :=
  if h : tag.val < 10 then xagSupportParity (aesCoreCacheFactor ⟨tag.val,h⟩).support z
  else z ⟨tag.val - 10,by omega⟩

theorem aes_core_cache_constants (i : Fin 10) : (aesCoreCacheFactor i).constant = false := by
  have h : ∀ i : Fin 10, (aesCoreCacheFactor i).constant = false := by decide +kernel
  exact h i

theorem aes_core_tag_parity (z : Assignment 79)
    (h : ∀ row ∈ aesCoreRanges, affineEval row z = 0 ∨ affineEval row z = 1)
    (tag : Fin 89) : xagIntegerBit (affineEval (aesCoreTagForm tag) z) =
      aesCoreTagParity tag z := by
  unfold aesCoreTagForm aesCoreTagParity
  split
  · rename_i ht
    have hb := aes_core_tag_boolean z h tag
    simp only [aesCoreTagForm, ht, ↓reduceDIte] at hb
    have hg := (adjacentPenalty_zero_iff _ 0).mpr (by simpa only [Int.zero_add] using hb)
    have hd := xag_factor_guard_decodes (aesCoreCacheFactor ⟨tag.val,ht⟩) z hg
    simpa only [xagFactorParity,aes_core_cache_constants,Bool.xor_false] using hd
  · simp only [affineEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,
      linearTermEval,Int.one_mul,Int.add_zero,xag_integer_bit_inverse]

/-- The nine GF4 calls of the already-proved joint trace,with actual physical wires. -/
def aesCoreMulTraceInput (r : Fin 9) (z : Assignment 79) : GF4MulInput :=
  let a := aesCorePhysicalInput z
  let w := aesCorePhysicalWires z
  let i := w.2.1
  let rows : List GF4MulInput :=
    [⟨gf4Add a.2.2 a.2.1,gf4Add a.1.2 a.1.1,w.1.1⟩,
     ⟨a.2.1,a.1.1,w.1.2.1⟩,⟨a.2.2,a.1.2,w.1.2.2⟩,
     ⟨gf4Add i.2 i.1,gf4Add a.2.2 a.2.1,w.2.2.1.1⟩,
     ⟨i.1,a.2.1,w.2.2.1.2.1⟩,⟨i.2,a.2.2,w.2.2.1.2.2⟩,
     ⟨gf4Add i.2 i.1,gf4Add a.1.2 a.1.1,w.2.2.2.1⟩,
     ⟨i.1,a.1.1,w.2.2.2.2.1⟩,⟨i.2,a.1.2,w.2.2.2.2.2⟩]
  rows[r.val]?.getD ⟨gf4Zero,gf4Zero,gf4Zero⟩

def aesCoreMulTraceWitness (r : Fin 9) (z : Assignment 79) : GF4 :=
  let s := aesCorePhysicalWitness z
  ([s.1.1,s.1.2.1,s.1.2.2,s.2.2.1.1,s.2.2.1.2.1,s.2.2.1.2.2,
    s.2.2.2.1,s.2.2.2.2.1,s.2.2.2.2.2] : List GF4)[r.val]?.getD gf4Zero

theorem aes_core_mul_parity_assignment (r : Fin 9) (z : Assignment 79) :
    (fun i => aesCoreTagParity (aesCoreMulTags r i) z) =
      gf4GadgetAssignment (aesCoreMulTraceInput r z) (aesCoreMulTraceWitness r z) := by
  funext i
  rcases r with ⟨r,hr⟩
  rcases i with ⟨i,hi⟩
  match r,i with
  | 0,0 =>
    change (Bool.xor (z 4) (Bool.xor (z 6) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 0,1 =>
    change (Bool.xor (z 5) (Bool.xor (z 7) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 0,2 =>
    change (Bool.xor (z 0) (Bool.xor (z 2) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 0,3 =>
    change (Bool.xor (z 1) (Bool.xor (z 3) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 0,4 =>
    change (z 20) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 0,5 =>
    change (z 21) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 0,6 =>
    change (z 22) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 0,7 =>
    change (z 23) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 1,0 =>
    change (z 4) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 1,1 =>
    change (z 5) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 1,2 =>
    change (z 0) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 1,3 =>
    change (z 1) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 1,4 =>
    change (z 24) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 1,5 =>
    change (z 25) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 1,6 =>
    change (z 26) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 1,7 =>
    change (z 27) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 2,0 =>
    change (z 6) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 2,1 =>
    change (z 7) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 2,2 =>
    change (z 2) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 2,3 =>
    change (z 3) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 2,4 =>
    change (z 28) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 2,5 =>
    change (z 29) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 2,6 =>
    change (z 30) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 2,7 =>
    change (z 31) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 3,0 =>
    change (Bool.xor (z 40) (Bool.xor (z 42) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 3,1 =>
    change (Bool.xor (z 41) (Bool.xor (z 43) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 3,2 =>
    change (Bool.xor (z 4) (Bool.xor (z 6) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 3,3 =>
    change (Bool.xor (z 5) (Bool.xor (z 7) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 3,4 =>
    change (z 47) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 3,5 =>
    change (z 48) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 3,6 =>
    change (z 49) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 3,7 =>
    change (z 50) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 4,0 =>
    change (z 40) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 4,1 =>
    change (z 41) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 4,2 =>
    change (z 4) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 4,3 =>
    change (z 5) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 4,4 =>
    change (z 51) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 4,5 =>
    change (z 52) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 4,6 =>
    change (z 53) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 4,7 =>
    change (z 54) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 5,0 =>
    change (z 42) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 5,1 =>
    change (z 43) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 5,2 =>
    change (z 6) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 5,3 =>
    change (z 7) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 5,4 =>
    change (z 55) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 5,5 =>
    change (z 56) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 5,6 =>
    change (z 57) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 5,7 =>
    change (z 58) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 6,0 =>
    change (Bool.xor (z 40) (Bool.xor (z 42) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 6,1 =>
    change (Bool.xor (z 41) (Bool.xor (z 43) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 6,2 =>
    change (Bool.xor (z 0) (Bool.xor (z 2) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 6,3 =>
    change (Bool.xor (z 1) (Bool.xor (z 3) (false))) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 6,4 =>
    change (z 59) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 6,5 =>
    change (z 60) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 6,6 =>
    change (z 61) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 6,7 =>
    change (z 62) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 7,0 =>
    change (z 40) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 7,1 =>
    change (z 41) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 7,2 =>
    change (z 0) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 7,3 =>
    change (z 1) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 7,4 =>
    change (z 63) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 7,5 =>
    change (z 64) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 7,6 =>
    change (z 65) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 7,7 =>
    change (z 66) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 8,0 =>
    change (z 42) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 8,1 =>
    change (z 43) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 8,2 =>
    change (z 2) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 8,3 =>
    change (z 3) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 8,4 =>
    change (z 67) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 8,5 =>
    change (z 68) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceInput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,Bool.xor_comm]
  | 8,6 =>
    change (z 69) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | 8,7 =>
    change (z 70) = _
    simp [gf4GadgetAssignment,aesCoreMulTraceWitness,aesCorePhysicalWitness]
  | k+9,_ => omega
  | _,k+8 => omega

theorem aes_core_inv_parity_assignment (z : Assignment 79) :
    (fun i => aesCoreTagParity (aesCoreInvTags i) z) =
      gf16GadgetAssignment
        ⟨aesCoreInverseInput (aesCorePhysicalInput z) (aesCorePhysicalWires z).1,
          (aesCorePhysicalWires z).2.1⟩ (aesCorePhysicalWitness z).2.1 := by
  funext i
  rcases i with ⟨i,hi⟩
  match i with
  | 0 =>
    change (Bool.xor (z 0) (Bool.xor (z 4) (Bool.xor (z 20) (Bool.xor (z 21) (Bool.xor (z 24) (false)))))) = _
    simp [gf16GadgetAssignment,aesCoreInverseInput,aesCoreSquareScaled,aesCoreMulOutput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,gf4Scale,gf16Add,Bool.xor_comm,Bool.xor_left_comm]
  | 1 =>
    change (Bool.xor (z 0) (Bool.xor (z 1) (Bool.xor (z 4) (Bool.xor (z 5) (Bool.xor (z 20) (Bool.xor (z 25) (false))))))) = _
    simp [gf16GadgetAssignment,aesCoreInverseInput,aesCoreSquareScaled,aesCoreMulOutput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,gf4Scale,gf16Add,Bool.xor_comm,Bool.xor_left_comm]
  | 2 =>
    change (Bool.xor (z 1) (Bool.xor (z 3) (Bool.xor (z 5) (Bool.xor (z 7) (Bool.xor (z 20) (Bool.xor (z 21) (Bool.xor (z 28) (false)))))))) = _
    simp [gf16GadgetAssignment,aesCoreInverseInput,aesCoreSquareScaled,aesCoreMulOutput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,gf4Scale,gf16Add,Bool.xor_comm,Bool.xor_left_comm]
  | 3 =>
    change (Bool.xor (z 0) (Bool.xor (z 2) (Bool.xor (z 4) (Bool.xor (z 6) (Bool.xor (z 20) (Bool.xor (z 29) (false))))))) = _
    simp [gf16GadgetAssignment,aesCoreInverseInput,aesCoreSquareScaled,aesCoreMulOutput,aesCorePhysicalInput,aesCorePhysicalWires,gf4Add,gf4Scale,gf16Add,Bool.xor_comm,Bool.xor_left_comm]
  | 4 =>
    change (z 40) = _
    simp [gf16GadgetAssignment,aesCorePhysicalWires]
  | 5 =>
    change (z 41) = _
    simp [gf16GadgetAssignment,aesCorePhysicalWires]
  | 6 =>
    change (z 42) = _
    simp [gf16GadgetAssignment,aesCorePhysicalWires]
  | 7 =>
    change (z 43) = _
    simp [gf16GadgetAssignment,aesCorePhysicalWires]
  | 8 =>
    change (z 44) = _
    simp [gf16GadgetAssignment,aesCorePhysicalWitness]
  | k+9 => omega

theorem aes_core_polynomial_atom_trace (z : Assignment 79)
    (h : ∀ row ∈ aesCoreRanges, affineEval row z = 0 ∨ affineEval row z = 1) :
    termsEval aesCoreAtomTerms z = aesCoreAtomicEnergy (aesCorePhysicalInput z)
      (aesCorePhysicalWires z) (aesCorePhysicalWitness z) := by
  have hi : termsEval (aesCoreSubstituteTerms
      (fun i => aesCoreTagForm (aesCoreInvTags i)) currentGF16Terms) z =
      currentGF16Energy
        ⟨aesCoreInverseInput (aesCorePhysicalInput z) (aesCorePhysicalWires z).1,
          (aesCorePhysicalWires z).2.1⟩ (aesCorePhysicalWitness z).2.1 := by
    rw [aes_core_substitute_eval _ _ _ (fun i => aes_core_tag_boolean z h _)]
    simp only [aes_core_tag_parity z h]
    rw [aes_core_inv_parity_assignment]
    rfl
  have hm (r : Fin 9) : termsEval (aesCoreSubstituteTerms
      (fun i => aesCoreTagForm (aesCoreMulTags r i)) currentGF4Terms) z =
      publishedGF4Energy (aesCoreMulTraceInput r z) (aesCoreMulTraceWitness r z) := by
    rw [aes_core_substitute_eval _ _ _ (fun i => aes_core_tag_boolean z h _)]
    simp only [aes_core_tag_parity z h]
    rw [aes_core_mul_parity_assignment]
    rfl
  rw [aesCoreAtomTerms,termsEval_append,hi,xag_terms_eval_flatten]
  simp only [List.map_ofFn,Function.comp_def]
  simp only [hm]
  simp [List.ofFn_succ,List.ofFn_zero,
    aesCoreMulTraceInput,aesCoreMulTraceWitness,aesCoreAtomicEnergy,aesCoreMulEnergy]
  omega

theorem aes_core_output_parity (z : Assignment 79)
    (h : ∀ row ∈ aesCoreOutputRows, affineEval row z = 0) (i : Fin 8) :
    z ⟨i.val+8,by omega⟩ = xagSupportParity
      (aesCorePlanOutputFactors.get ⟨i.val,by change i.val < 8;exact i.isLt⟩).support z := by
  let f := aesCorePlanOutputFactors.get ⟨i.val,by change i.val < 8;exact i.isLt⟩
  have hr := h (affineDifference (xagFactorAffine f) [.linear 1 ⟨i.val+8,by omega⟩])
    (List.mem_ofFn.mpr ⟨i,rfl⟩)
  rw [affineDifference_eval] at hr
  have hv : affineEval (xagFactorAffine f) z = bit (z ⟨i.val+8,by omega⟩) := by
    simpa only [affineEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,
      linearTermEval,Int.one_mul,Int.add_zero,Int.sub_eq_zero] using hr
  have hb : affineEval (xagFactorAffine f) z = 0 ∨ affineEval (xagFactorAffine f) z = 1 := by
    rw [hv]
    cases z ⟨i.val+8,by omega⟩ <;> simp [bit]
  have hd := xag_factor_guard_decodes f z
    ((adjacentPenalty_zero_iff _ 0).mpr (by simpa only [Int.zero_add] using hb))
  have hc : f.constant = false := by
    have hall : ∀ i : Fin 8, (aesCorePlanOutputFactors.get
      ⟨i.val,by change i.val < 8;exact i.isLt⟩).constant = false := by decide +kernel
    exact hall i
  simpa only [hv,xag_integer_bit_inverse,xagFactorParity,hc,Bool.xor_false] using hd

theorem aes_core_output_trace (z : Assignment 79)
    (h : ∀ row ∈ aesCoreOutputRows, affineEval row z = 0) :
    aesCorePhysicalOutput z = aesCoreAtomicOutput (aesCorePhysicalWires z) := by
  have swap (a b c : Bool) : Bool.xor a (Bool.xor b c) = Bool.xor c (Bool.xor b a) := by
    cases a <;> cases b <;> cases c <;> rfl
  refine Prod.ext (Prod.ext (Prod.ext ?_ ?_) (Prod.ext ?_ ?_))
    (Prod.ext (Prod.ext ?_ ?_) (Prod.ext ?_ ?_))
  · have hh := aes_core_output_parity z h ⟨0,by decide⟩
    change z 8 = (Bool.xor (z 47) (Bool.xor (z 48) (Bool.xor (z 51) (false)))) at hh
    simp only [Bool.xor_false] at hh
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,
      gf4Add,gf4Scale]
    first | exact hh | exact hh.trans (Bool.xor_comm _ _) | exact hh.trans (swap _ _ _)
  · have hh := aes_core_output_parity z h ⟨1,by decide⟩
    change z 9 = (Bool.xor (z 47) (Bool.xor (z 52) (false))) at hh
    simp only [Bool.xor_false] at hh
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,
      gf4Add,gf4Scale]
    first | exact hh | exact hh.trans (Bool.xor_comm _ _) | exact hh.trans (swap _ _ _)
  · have hh := aes_core_output_parity z h ⟨2,by decide⟩
    change z 10 = (Bool.xor (z 47) (Bool.xor (z 48) (Bool.xor (z 55) (false)))) at hh
    simp only [Bool.xor_false] at hh
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,
      gf4Add,gf4Scale]
    first | exact hh | exact hh.trans (Bool.xor_comm _ _) | exact hh.trans (swap _ _ _)
  · have hh := aes_core_output_parity z h ⟨3,by decide⟩
    change z 11 = (Bool.xor (z 47) (Bool.xor (z 56) (false))) at hh
    simp only [Bool.xor_false] at hh
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,
      gf4Add,gf4Scale]
    first | exact hh | exact hh.trans (Bool.xor_comm _ _) | exact hh.trans (swap _ _ _)
  · have hh := aes_core_output_parity z h ⟨4,by decide⟩
    change z 12 = (Bool.xor (z 59) (Bool.xor (z 60) (Bool.xor (z 63) (false)))) at hh
    simp only [Bool.xor_false] at hh
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,
      gf4Add,gf4Scale]
    first | exact hh | exact hh.trans (Bool.xor_comm _ _) | exact hh.trans (swap _ _ _)
  · have hh := aes_core_output_parity z h ⟨5,by decide⟩
    change z 13 = (Bool.xor (z 59) (Bool.xor (z 64) (false))) at hh
    simp only [Bool.xor_false] at hh
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,
      gf4Add,gf4Scale]
    first | exact hh | exact hh.trans (Bool.xor_comm _ _) | exact hh.trans (swap _ _ _)
  · have hh := aes_core_output_parity z h ⟨6,by decide⟩
    change z 14 = (Bool.xor (z 59) (Bool.xor (z 60) (Bool.xor (z 67) (false)))) at hh
    simp only [Bool.xor_false] at hh
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,
      gf4Add,gf4Scale]
    first | exact hh | exact hh.trans (Bool.xor_comm _ _) | exact hh.trans (swap _ _ _)
  · have hh := aes_core_output_parity z h ⟨7,by decide⟩
    change z 15 = (Bool.xor (z 59) (Bool.xor (z 68) (false))) at hh
    simp only [Bool.xor_false] at hh
    dsimp [aesCorePhysicalOutput,aesCoreAtomicOutput,aesCorePhysicalWires,aesCoreMulOutput,
      gf4Add,gf4Scale]
    first | exact hh | exact hh.trans (Bool.xor_comm _ _) | exact hh.trans (swap _ _ _)

/-- Every actual polynomial zero has the canonical atom trace and independent inverse. -/
theorem aes_core_polynomial_inverse_sound (z : Assignment 79)
    (h : aesCorePolynomial.eval z = 0) :
    aesCorePhysicalWires z = aesCoreAtomicCanonical (aesCorePhysicalInput z) ∧
      aesCorePhysicalOutput z = gf256Inv (aesCorePhysicalInput z) := by
  obtain ⟨hc,ha,ho⟩ := (aes_core_polynomial_zero_iff z).mp h
  rw [aes_core_polynomial_atom_trace z hc] at ha
  have hw := aes_core_atomic_zero_sound _ _ _ ha
  refine ⟨hw,?_⟩
  rw [aes_core_output_trace z ho,hw]
  exact aes_core_atomic_canonical_output _

end CryptoQUBO
