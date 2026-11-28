module
public import CryptoQUBO.AesMixReverseColumnQubo
public import CryptoQUBO.AesCipherBits
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

theorem qubo_pair_local_encodes {n a : Nat} (q : Quadratic ((n+n)+a))
    (relation : Assignment n → Assignment n → Prop)
    (he : Encodes
      (fun (xy : Assignment n × Assignment n) (s : Assignment a) =>
        q.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => relation xy.1 xy.2)) :
    Encodes
      (fun (z : Assignment (n+n)) (s : Assignment a) => q.eval (joinAssignment z s))
      (fun z => relation (fun i => z (inputIndex n n i)) (fun i => z (auxIndex n n i))) := by
  refine ⟨?_,?_⟩
  · intro z s
    have h := he.nonnegative
      ((fun i => z (inputIndex n n i)),(fun i => z (auxIndex n n i))) s
    simpa only [join_assignment_split] using h
  · intro z
    have h := he.zero_iff
      ((fun i => z (inputIndex n n i)),(fun i => z (auxIndex n n i)))
    simpa only [join_assignment_split] using h

def aesMixLayerBitIndex (column : Fin 4) (i : Fin 32) : Fin 128 :=
  aesRectBitIndex column (aesColumnRow i) (aesColumnBit i)

theorem aes_mix_layer_column_assignment (state : AesState) (column : Fin 4) :
    (fun i => aesRectLsbAssignment state (aesMixLayerBitIndex column i))=
      aesColumnLsbAssignment (state column) := by
  funext i
  exact aes_rect_lsb_at state column (aesColumnRow i) (aesColumnBit i)

def aesMixLayerWires (column : Fin 4) (i : Fin 64) : Fin 256 :=
  if hi : i.val<32 then inputIndex 128 128
    (aesMixLayerBitIndex column ⟨i.val,hi⟩)
  else auxIndex 128 128
    (aesMixLayerBitIndex column ⟨i.val-32,by have h := i.isLt; omega⟩)

theorem aes_mix_layer_wires_assignment (input output : AesState) (column : Fin 4) :
    (fun i => joinAssignment (aesRectLsbAssignment input) (aesRectLsbAssignment output)
      (aesMixLayerWires column i))=
        joinAssignment (aesColumnLsbAssignment (input column))
          (aesColumnLsbAssignment (output column)) := by
  funext i
  by_cases hi : i.val<32
  · simp only [aesMixLayerWires,dite_eq_left hi]
    change joinAssignment (arity:=128) (aux:=128)
      (aesRectLsbAssignment input) (aesRectLsbAssignment output)
        (inputIndex 128 128 (aesMixLayerBitIndex column ⟨i.val,hi⟩))=_
    rw [joinAssignment_input]
    simp only [joinAssignment,dite_eq_left hi]
    exact congrFun (aes_mix_layer_column_assignment input column) ⟨i.val,hi⟩
  · simp only [aesMixLayerWires,dite_eq_right hi]
    change joinAssignment (arity:=128) (aux:=128)
      (aesRectLsbAssignment input) (aesRectLsbAssignment output)
        (auxIndex 128 128
          (aesMixLayerBitIndex column ⟨i.val-32,by have h := i.isLt; omega⟩))=_
    rw [joinAssignment_aux]
    simp only [joinAssignment,dite_eq_right hi]
    exact congrFun (aes_mix_layer_column_assignment output column) ⟨i.val-32,by
      have h := i.isLt
      omega⟩

def aesMixLayerQubo {a : Nat} (q : Quadratic (64+a)) : Quadratic (256+a*4) :=
  quboBlockQubo aesMixLayerWires (fun _ : Fin 4 => q)

theorem aes_mix_layer_qubo_encodes {a : Nat} (q : Quadratic (64+a))
    (relation : Assignment 32 → Assignment 32 → Prop) (reference : AesColumn → AesColumn)
    (he : Encodes
      (fun (xy : Assignment 32 × Assignment 32) (s : Assignment a) =>
        q.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => relation xy.1 xy.2))
    (hr : ∀ input output : AesColumn,
      relation (aesColumnLsbAssignment input) (aesColumnLsbAssignment output) ↔
        output=reference input) :
    Encodes
      (fun (states : AesState × AesState) (s : Assignment (a*4)) =>
        (aesMixLayerQubo q).eval (joinAssignment
          (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2)) s))
      (fun states => states.2=(fun column => reference (states.1 column))) := by
  have hb := qubo_block_qubo_encodes aesMixLayerWires (fun _ : Fin 4 => q)
    (fun _ z => relation (fun i => z (inputIndex 32 32 i)) (fun i => z (auxIndex 32 32 i)))
    (fun _ => qubo_pair_local_encodes q relation he)
  have hl : ∀ (input output : AesState) (column : Fin 4),
      relation
        (fun i => joinAssignment (aesRectLsbAssignment input) (aesRectLsbAssignment output)
          (aesMixLayerWires column (inputIndex 32 32 i)))
        (fun i => joinAssignment (aesRectLsbAssignment input) (aesRectLsbAssignment output)
          (aesMixLayerWires column (auxIndex 32 32 i))) ↔
            output column=reference (input column) := by
    intro input output column
    have hw := aes_mix_layer_wires_assignment input output column
    have hi := congrArg (fun z : Assignment 64 => fun i : Fin 32 => z (inputIndex 32 32 i)) hw
    have ho := congrArg (fun z : Assignment 64 => fun i : Fin 32 => z (auxIndex 32 32 i)) hw
    simp only [joinAssignment_input] at hi
    simp only [joinAssignment_aux] at ho
    rw [hi,ho]
    exact hr _ _
  refine ⟨fun states s => hb.nonnegative
    (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2)) s,?_⟩
  intro states
  have h := hb.zero_iff
    (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2))
  constructor
  · intro hz
    funext column
    exact (hl states.1 states.2 column).mp (h.mp hz column)
  · intro heq
    apply h.mpr
    intro column
    exact (hl states.1 states.2 column).mpr (congrFun heq column)

theorem aes_mix_layer_qubo_global_nonnegative {a : Nat} (q : Quadratic (64+a))
    (hn : ∀ z, 0≤q.eval z) (z : Assignment (256+a*4)) :
    0≤(aesMixLayerQubo q).eval z :=
  qubo_block_qubo_global_nonnegative aesMixLayerWires (fun _ : Fin 4 => q) (fun _ => hn) z

theorem aes_mixcolumns_forward_layer_qubo_encodes :
    Encodes
      (fun (states : AesState × AesState) (s : Assignment (64*4)) =>
        (aesMixLayerQubo (a:=64) aesMixForwardColumnQubo).eval (joinAssignment
          (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2)) s))
      (fun states => states.2=aesMixColumnsStateReference states.1) := by
  refine aes_mix_layer_qubo_encodes (a:=64) aesMixForwardColumnQubo
    (fun input output => output=xagApplyLinearRows aesMixForwardSourceRows input)
    aesMixColumnReference aes_mixcolumn_forward_column_qubo_encodes_bits ?_
  intro input output
  rw [aes_mixcolumn_forward_fips_bits]
  exact ⟨fun h => aes_column_lsb_injective h,fun h => congrArg aesColumnLsbAssignment h⟩

theorem aes_mixcolumns_forward_layer_global_nonnegative
    (z : Assignment (256+64*4)) : 0≤(aesMixLayerQubo (a:=64) aesMixForwardColumnQubo).eval z :=
  aes_mix_layer_qubo_global_nonnegative (a:=64) aesMixForwardColumnQubo aes_mixcolumn_forward_column_qubo_global_nonnegative z

theorem aes_mixcolumns_inverse_layer_qubo_encodes :
    Encodes
      (fun (states : AesState × AesState) (s : Assignment (128*4)) =>
        (aesMixLayerQubo (a:=128) aesMixInverseColumnQubo).eval (joinAssignment
          (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2)) s))
      (fun states => states.2=aesInverseMixColumnsStateReference states.1) := by
  refine aes_mix_layer_qubo_encodes (a:=128) aesMixInverseColumnQubo
    (fun input output => output=xagApplyLinearRows aesMixInverseSourceRows input)
    aesInverseMixColumnReference aes_mixcolumn_inverse_column_qubo_encodes_bits ?_
  intro input output
  rw [aes_mixcolumn_inverse_fips_bits]
  exact ⟨fun h => aes_column_lsb_injective h,fun h => congrArg aesColumnLsbAssignment h⟩

theorem aes_mixcolumns_inverse_layer_global_nonnegative
    (z : Assignment (256+128*4)) : 0≤(aesMixLayerQubo (a:=128) aesMixInverseColumnQubo).eval z :=
  aes_mix_layer_qubo_global_nonnegative (a:=128) aesMixInverseColumnQubo aes_mixcolumn_inverse_column_qubo_global_nonnegative z

theorem aes_mixcolumns_reverse_layer_qubo_encodes :
    Encodes
      (fun (states : AesState × AesState) (s : Assignment (64*4)) =>
        (aesMixLayerQubo (a:=64) aesMixReverseColumnQubo).eval (joinAssignment
          (joinAssignment (aesRectLsbAssignment states.1) (aesRectLsbAssignment states.2)) s))
      (fun states => states.2=aesInverseMixColumnsStateReference states.1) := by
  refine aes_mix_layer_qubo_encodes (a:=64) aesMixReverseColumnQubo
    (fun input output => output=xagApplyLinearRows aesMixInverseSourceRows input)
    aesInverseMixColumnReference aes_mixcolumn_reverse_column_qubo_encodes_bits ?_
  intro input output
  rw [aes_mixcolumn_inverse_fips_bits]
  exact ⟨fun h => aes_column_lsb_injective h,fun h => congrArg aesColumnLsbAssignment h⟩

theorem aes_mixcolumns_reverse_layer_global_nonnegative
    (z : Assignment (256+64*4)) : 0≤(aesMixLayerQubo (a:=64) aesMixReverseColumnQubo).eval z :=
  aes_mix_layer_qubo_global_nonnegative (a:=64) aesMixReverseColumnQubo aes_mixcolumn_reverse_column_qubo_global_nonnegative z

end CryptoQUBO
