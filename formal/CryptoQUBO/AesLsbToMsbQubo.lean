module
public import CryptoQUBO.ConstraintFamily
public import CryptoQUBO.AesLsbPhysicalEncoding
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesBytePairReverseWires (i : Fin 16) : Fin 16 :=
  if h : i.val<8 then inputIndex 8 8 ⟨7-i.val,by omega⟩
  else auxIndex 8 8 ⟨15-i.val,by have hi := i.isLt; omega⟩

theorem aes_byte_pair_reverse_wires_involution (i : Fin 16) :
    aesBytePairReverseWires (aesBytePairReverseWires i)=i := by
  have h : ∀ i : Fin 16,
      aesBytePairReverseWires (aesBytePairReverseWires i)=i := by decide +kernel
  exact h i

theorem aes_byte_pair_reverse_wires_injective :
    Function.Injective aesBytePairReverseWires := by
  intro i j h
  have he := congrArg aesBytePairReverseWires h
  simpa only [aes_byte_pair_reverse_wires_involution] using he

theorem aes_byte_pair_reverse_assignment (x y : Assignment 8) :
    (fun i => joinAssignment x y (aesBytePairReverseWires i))=
      joinAssignment (aesMsbReverse x) (aesMsbReverse y) := by
  funext i
  by_cases hi : i.val<8
  · simp only [aesBytePairReverseWires,dite_eq_left hi,joinAssignment_input]
    simp only [joinAssignment,dite_eq_left hi,aesMsbReverse]
  · simp only [aesBytePairReverseWires,dite_eq_right hi,joinAssignment_aux]
    simp only [joinAssignment,dite_eq_right hi,aesMsbReverse]
    have h : 7-(i.val-8)=15-i.val := by have hi' := i.isLt; omega
    apply congrArg y
    apply Fin.ext
    exact h.symm

def aesLsbToMsbQubo {a : Nat} (q : Quadratic (16+a)) : Quadratic (16+a) :=
  pullbackPrimaryQubo 16 16 a aesBytePairReverseWires q

theorem aes_lsb_to_msb_qubo_eval {a : Nat} (q : Quadratic (16+a))
    (x y : Assignment 8) (s : Assignment a) :
    (aesLsbToMsbQubo q).eval (joinAssignment (joinAssignment x y) s)=
      q.eval (joinAssignment (joinAssignment (aesMsbReverse x) (aesMsbReverse y)) s) := by
  rw [aesLsbToMsbQubo,pullback_primary_qubo_eval,aes_byte_pair_reverse_assignment]

theorem aes_lsb_to_msb_qubo_global_nonnegative {a : Nat} (q : Quadratic (16+a))
    (hn : ∀ z, 0≤q.eval z) (z : Assignment (16+a)) :
    0≤(aesLsbToMsbQubo q).eval z := by
  have he := pullback_primary_qubo_eval 16 16 a aesBytePairReverseWires q
    (fun i => z (inputIndex 16 a i)) (fun i => z (auxIndex 16 a i))
  rw [join_assignment_split] at he
  change 0≤(pullbackPrimaryQubo 16 16 a aesBytePairReverseWires q).eval z
  rw [he]
  exact hn _

theorem aes_lsb_to_msb_qubo_encodes_bytes {a : Nat} (q : Quadratic (16+a))
    (box : AesByte → AesByte)
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesLsbAssignment ab.1) (aesLsbAssignment ab.2)) s))
      (fun ab => ab.2=box ab.1)) :
    Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => (aesLsbToMsbQubo q).eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=box ab.1) := by
  refine ⟨?_,?_⟩
  · intro ab s
    change 0≤(aesLsbToMsbQubo q).eval (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s)
    rw [aes_lsb_to_msb_qubo_eval,← aes_lsb_reverse_msb,← aes_lsb_reverse_msb]
    exact he.nonnegative ab s
  · intro ab
    simp only [aes_lsb_to_msb_qubo_eval,← aes_lsb_reverse_msb]
    exact he.zero_iff ab

end CryptoQUBO
