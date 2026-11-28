module
public import CryptoQUBO.AesMixColumnQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesMixReverseColumnWires (i : Fin 64) : Fin 64 :=
  if hi : i.val<32 then auxIndex 32 32 ⟨i.val,hi⟩
  else inputIndex 32 32 ⟨i.val-32,by have h := i.isLt; omega⟩

theorem aes_mixcolumn_reverse_wires_join (x y : Assignment 32) :
    (fun i => joinAssignment x y (aesMixReverseColumnWires i))=joinAssignment y x := by
  funext i
  by_cases hi : i.val<32
  · simp only [aesMixReverseColumnWires,dite_eq_left hi]
    rw [joinAssignment_aux]
    simp only [joinAssignment,dite_eq_left hi]
  · simp only [aesMixReverseColumnWires,dite_eq_right hi]
    rw [joinAssignment_input]
    simp only [joinAssignment,dite_eq_right hi]

def aesMixReverseColumnQubo : Quadratic 128 :=
  quboBlockQubo (a:=64) (fun _ : Fin 1 => aesMixReverseColumnWires)
    (fun _ : Fin 1 => aesMixForwardColumnQubo)

theorem aes_mixcolumn_reverse_column_qubo_eval (x y : Assignment 32) (s : Assignment 64) :
    aesMixReverseColumnQubo.eval (joinAssignment (joinAssignment x y) s)=
      aesMixForwardColumnQubo.eval (joinAssignment (joinAssignment y x) s) := by
  rw [aesMixReverseColumnQubo,qubo_block_qubo_eval (a:=64)]
  change aesMixForwardColumnQubo.eval (joinAssignment
    (fun i => joinAssignment x y (aesMixReverseColumnWires i))
    (quboBlockAuxSlice (m:=1) (a:=64) s 0))+0=_
  have hs : quboBlockAuxSlice (m:=1) (a:=64) s 0=s := by
    funext i
    unfold quboBlockAuxSlice
    apply congrArg s
    apply Fin.ext
    simp only [quboBlockAuxIndex,Fin.val_mk,Fin.val_zero,Nat.mul_zero,Nat.zero_add]
  rw [aes_mixcolumn_reverse_wires_join,hs,Int.add_zero]

theorem aes_mixcolumn_reverse_column_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 32 × Assignment 32) (s : Assignment 64) =>
        aesMixReverseColumnQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => xy.2=xagApplyLinearRows aesMixInverseSourceRows xy.1) := by
  refine ⟨?_,?_⟩
  · intro xy s
    dsimp only
    rw [aes_mixcolumn_reverse_column_qubo_eval]
    exact aes_mixcolumn_forward_column_qubo_encodes_bits.nonnegative (xy.2,xy.1) s
  · intro xy
    have h := aes_mixcolumn_forward_column_qubo_encodes_bits.zero_iff (xy.2,xy.1)
    dsimp only at h
    simp only [aes_mixcolumn_reverse_column_qubo_eval]
    rw [h]
    have hr := aes_mixcolumn_reverse_equations xy.1 xy.2
    constructor
    · intro he
      apply hr.mp
      intro i
      exact (congrFun he i).symm
    · intro he
      have hf := hr.mpr he
      funext i
      exact (hf i).symm

theorem aes_mixcolumn_reverse_column_qubo_encodes_bytes :
    Encodes
      (fun (xy : AesColumn × AesColumn) (s : Assignment 64) =>
        aesMixReverseColumnQubo.eval (joinAssignment
          (joinAssignment (aesColumnLsbAssignment xy.1) (aesColumnLsbAssignment xy.2)) s))
      (fun xy => xy.2=aesInverseMixColumnReference xy.1) := by
  refine ⟨fun xy s => aes_mixcolumn_reverse_column_qubo_encodes_bits.nonnegative
    (aesColumnLsbAssignment xy.1,aesColumnLsbAssignment xy.2) s,?_⟩
  intro xy
  have hz := aes_mixcolumn_reverse_column_qubo_encodes_bits.zero_iff
    (aesColumnLsbAssignment xy.1,aesColumnLsbAssignment xy.2)
  dsimp only at hz
  rw [aes_mixcolumn_inverse_fips_bits] at hz
  constructor
  · intro h
    exact aes_column_lsb_injective (hz.mp h)
  · intro h
    apply hz.mpr
    rw [h]

theorem aes_mixcolumn_reverse_column_qubo_global_nonnegative (z : Assignment 128) :
    0≤aesMixReverseColumnQubo.eval z :=
  qubo_block_qubo_global_nonnegative (a:=64) (fun _ : Fin 1 => aesMixReverseColumnWires)
    (fun _ : Fin 1 => aesMixForwardColumnQubo)
    (fun _ => aes_mixcolumn_forward_column_qubo_global_nonnegative) z

end CryptoQUBO
