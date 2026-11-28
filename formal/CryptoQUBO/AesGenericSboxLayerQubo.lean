module
public import CryptoQUBO.QuboBlockComposition
public import CryptoQUBO.AesCipherBits
public import CryptoQUBO.AesPhysicalEncoding




@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesSboxLayerColumn (byte : Fin 16) : Fin 4 :=
  ⟨byte.val/4,by have h := byte.isLt; omega⟩

def aesSboxLayerRow (byte : Fin 16) : Fin 4 :=
  ⟨byte.val%4,Nat.mod_lt _ (by decide)⟩

def aesSboxLayerByteIndex (column row : Fin 4) : Fin 16 :=
  ⟨4*column.val+row.val,by
    have hc := column.isLt
    have hr := row.isLt
    omega⟩

theorem aes_sbox_layer_column_index (column row : Fin 4) :
    aesSboxLayerColumn (aesSboxLayerByteIndex column row)=column := by
  apply Fin.ext
  simp only [aesSboxLayerColumn,aesSboxLayerByteIndex,Fin.val_mk]
  have hr := row.isLt
  omega

theorem aes_sbox_layer_row_index (column row : Fin 4) :
    aesSboxLayerRow (aesSboxLayerByteIndex column row)=row := by
  apply Fin.ext
  simp only [aesSboxLayerRow,aesSboxLayerByteIndex,Fin.val_mk]
  have hr := row.isLt
  omega

theorem aes_sbox_layer_byte_index_coordinates (byte : Fin 16) :
    aesSboxLayerByteIndex (aesSboxLayerColumn byte) (aesSboxLayerRow byte)=byte := by
  apply Fin.ext
  simp only [aesSboxLayerByteIndex,aesSboxLayerColumn,aesSboxLayerRow,Fin.val_mk]
  omega

def aesSboxLayerWires (byte : Fin 16) : Fin 16 → Fin 256 :=
  fun i => if hi : i.val<8 then inputIndex 128 128
    (aesRectBitIndex (aesSboxLayerColumn byte) (aesSboxLayerRow byte)
      ⟨7-i.val,by omega⟩)
  else auxIndex 128 128
    (aesRectBitIndex (aesSboxLayerColumn byte) (aesSboxLayerRow byte)
      ⟨15-i.val,by have h := i.isLt; omega⟩)

theorem aes_sbox_layer_wires_assignment (input output : AesState) (byte : Fin 16) :
    (fun i => joinAssignment (aesRectLsbAssignment input) (aesRectLsbAssignment output)
      (aesSboxLayerWires byte i)) =
        joinAssignment
          (aesMsbAssignment (input (aesSboxLayerColumn byte) (aesSboxLayerRow byte)))
          (aesMsbAssignment (output (aesSboxLayerColumn byte) (aesSboxLayerRow byte))) := by
  funext i
  by_cases hi : i.val<8
  · simp only [aesSboxLayerWires,dite_eq_left hi]
    change joinAssignment (arity:=128) (aux:=128)
      (aesRectLsbAssignment input) (aesRectLsbAssignment output)
        (inputIndex 128 128 (aesRectBitIndex (aesSboxLayerColumn byte)
          (aesSboxLayerRow byte) ⟨7-i.val,by omega⟩))=_
    rw [joinAssignment_input,aes_rect_lsb_at]
    simp only [joinAssignment,dite_eq_left hi,aesMsbAssignment,aesLsbAssignment]
  · simp only [aesSboxLayerWires,dite_eq_right hi]
    change joinAssignment (arity:=128) (aux:=128)
      (aesRectLsbAssignment input) (aesRectLsbAssignment output)
        (auxIndex 128 128 (aesRectBitIndex (aesSboxLayerColumn byte)
          (aesSboxLayerRow byte) ⟨15-i.val,by have h := i.isLt; omega⟩))=_
    rw [joinAssignment_aux,aes_rect_lsb_at]
    simp only [joinAssignment,dite_eq_right hi,aesMsbAssignment,aesLsbAssignment]
    have he : 7-(i.val-8)=15-i.val := by have h := i.isLt; omega
    rw [he]

def aesSboxLocalBitRelation (box : AesByte → AesByte) (x : Assignment 16) : Prop :=
  aesMsbByte (fun i => x (auxIndex 8 8 i))=
    box (aesMsbByte (fun i => x (inputIndex 8 8 i)))

theorem aes_sbox_local_bit_qubo_encodes {a : Nat} (q : Quadratic (16+a))
    (box : AesByte → AesByte)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=box ab.1)) :
    Encodes (fun (x : Assignment 16) (s : Assignment a) => q.eval (joinAssignment x s))
      (aesSboxLocalBitRelation box) := by
  have hb := aes_physical_qubo_encodes_bits q box he
  refine ⟨?_,?_⟩
  · intro x s
    have h := hb.nonnegative
      ((fun i => x (inputIndex 8 8 i)),(fun i => x (auxIndex 8 8 i))) s
    simpa only [join_assignment_split] using h
  · intro x
    have h := hb.zero_iff
      ((fun i => x (inputIndex 8 8 i)),(fun i => x (auxIndex 8 8 i)))
    simpa only [join_assignment_split,aesSboxLocalBitRelation] using h

def aesSboxLayerReference (box : AesByte → AesByte) (input : AesState) : AesState :=
  fun c r => box (input c r)

theorem aes_sbox_layer_logical_at (box : AesByte → AesByte)
    (input output : AesState) (byte : Fin 16) :
    aesSboxLocalBitRelation box (fun i =>
      joinAssignment (aesRectLsbAssignment input) (aesRectLsbAssignment output)
        (aesSboxLayerWires byte i)) ↔
      output (aesSboxLayerColumn byte) (aesSboxLayerRow byte)=
        box (input (aesSboxLayerColumn byte) (aesSboxLayerRow byte)) := by
  rw [aes_sbox_layer_wires_assignment]
  simp only [aesSboxLocalBitRelation,joinAssignment_aux,joinAssignment_input,
    aes_msb_byte_assignment]

theorem aes_sbox_layer_logical_relation (box : AesByte → AesByte)
    (input output : AesState) :
    (∀ byte, aesSboxLocalBitRelation box (fun i =>
      joinAssignment (aesRectLsbAssignment input) (aesRectLsbAssignment output)
        (aesSboxLayerWires byte i))) ↔ output=aesSboxLayerReference box input := by
  constructor
  · intro h
    funext c r
    change output c r=box (input c r)
    have hc := (aes_sbox_layer_logical_at box input output
      (aesSboxLayerByteIndex c r)).mp (h (aesSboxLayerByteIndex c r))
    simpa only [aes_sbox_layer_column_index,aes_sbox_layer_row_index] using hc
  · intro h byte
    apply (aes_sbox_layer_logical_at box input output byte).mpr
    rw [h]
    rfl

def aesSboxLayerQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (256+a*16) :=
  quboBlockQubo aesSboxLayerWires (fun _ : Fin 16 => q)

theorem aes_sbox_layer_qubo_encodes {a : Nat} (q : Quadratic (16+a))
    (box : AesByte → AesByte)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=box ab.1)) :
    Encodes
      (fun (states : AesState × AesState) (s : Assignment (a*16)) =>
        (aesSboxLayerQubo q).eval (joinAssignment
          (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2)) s))
      (fun states => states.2=aesSboxLayerReference box states.1) := by
  have hb := qubo_block_qubo_encodes aesSboxLayerWires (fun _ : Fin 16 => q)
    (fun _ => aesSboxLocalBitRelation box)
    (fun _ => aes_sbox_local_bit_qubo_encodes q box he)
  refine ⟨fun states s => hb.nonnegative
    (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2)) s,?_⟩
  intro states
  have h := hb.zero_iff
    (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2))
  rw [aes_sbox_layer_logical_relation] at h
  exact h

theorem aes_sbox_layer_qubo_global_nonnegative {a : Nat} (q : Quadratic (16+a))
    (hn : ∀ z, 0≤q.eval z) (z : Assignment (256+a*16)) :
    0≤(aesSboxLayerQubo q).eval z :=
  qubo_block_qubo_global_nonnegative aesSboxLayerWires (fun _ : Fin 16 => q)
    (fun _ => hn) z

end CryptoQUBO
