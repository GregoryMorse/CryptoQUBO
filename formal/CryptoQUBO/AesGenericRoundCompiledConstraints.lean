module
public import CryptoQUBO.AesGenericNormalRoundQuboSemantics
public import CryptoQUBO.AesGenericLastRoundQubo
public import CryptoQUBO.AesAddRoundKeyQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesTripleStateInput (v : Assignment 384) : Assignment 128 :=
  fun i => v (inputIndex 256 128 (inputIndex 128 128 i))

def aesTripleStateKey (v : Assignment 384) : Assignment 128 :=
  fun i => v (inputIndex 256 128 (auxIndex 128 128 i))

def aesTripleStateOutput (v : Assignment 384) : Assignment 128 :=
  fun i => v (auxIndex 256 128 i)

def aesTripleStateGraph (f : Assignment 128 → Assignment 128 → Assignment 128)
    (v : Assignment 384) : Prop :=
  aesTripleStateOutput v=f (aesTripleStateInput v) (aesTripleStateKey v)

theorem aes_triple_state_reconstruct (v : Assignment 384) :
    aesRoundExternalBits (aesTripleStateInput v) (aesTripleStateKey v)
      (aesTripleStateOutput v)=v := by
  have hp : joinAssignment (aesTripleStateInput v) (aesTripleStateKey v)=
      (fun i => v (inputIndex 256 128 i)) :=
    join_assignment_split 128 128 (fun i => v (inputIndex 256 128 i))
  rw [aesRoundExternalBits,hp]
  exact join_assignment_split 256 128 v

theorem aes_triple_state_graph_join
    (f : Assignment 128 → Assignment 128 → Assignment 128)
    (input key output : Assignment 128) :
    aesTripleStateGraph f (aesRoundExternalBits input key output) ↔ output=f input key := by
  have hi : aesTripleStateInput (aesRoundExternalBits input key output)=input := by
    funext i
    change joinAssignment (joinAssignment input key) output
      (inputIndex 256 128 (inputIndex 128 128 i))=input i
    rw [joinAssignment_input,joinAssignment_input]
  have hk : aesTripleStateKey (aesRoundExternalBits input key output)=key := by
    funext i
    change joinAssignment (joinAssignment input key) output
      (inputIndex 256 128 (auxIndex 128 128 i))=key i
    rw [joinAssignment_input,joinAssignment_aux]
  have ho : aesTripleStateOutput (aesRoundExternalBits input key output)=output := by
    funext i
    exact joinAssignment_aux (joinAssignment input key) output i
  rw [aesTripleStateGraph,hi,hk,ho]

theorem aes_triple_state_qubo_encodes_logical {a : Nat} (q : Quadratic (384+a))
    (f : Assignment 128 → Assignment 128 → Assignment 128)
    (he : Encodes
      (fun (states : Assignment 128 × Assignment 128 × Assignment 128) (s : Assignment a) =>
        q.eval (joinAssignment (aesRoundExternalBits states.1 states.2.1 states.2.2) s))
      (fun states => states.2.2=f states.1 states.2.1)) :
    Encodes (fun (v : Assignment 384) (s : Assignment a) =>
      q.eval (joinAssignment v s)) (aesTripleStateGraph f) := by
  refine ⟨?_,?_⟩
  · intro v s
    have h := he.nonnegative (aesTripleStateInput v,aesTripleStateKey v,aesTripleStateOutput v) s
    simpa only [aes_triple_state_reconstruct] using h
  · intro v
    have h := he.zero_iff (aesTripleStateInput v,aesTripleStateKey v,aesTripleStateOutput v)
    simpa only [aes_triple_state_reconstruct,aesTripleStateGraph] using h

def aesInitialAddRoundKeyConstraint : CompiledConstraint 384 where
  auxiliaryCount := 128
  qubo := aesAddRoundKeyQubo
  relation := aesTripleStateGraph (fun input key => fun i => Bool.xor (input i) (key i))
  certificate := aes_triple_state_qubo_encodes_logical (a:=128) aesAddRoundKeyQubo
    (fun input key => fun i => Bool.xor (input i) (key i)) aes_addroundkey_qubo_encodes_bits

theorem aes_initial_add_round_key_constraint_relation (input key output : Assignment 128) :
    aesInitialAddRoundKeyConstraint.relation (aesRoundExternalBits input key output) ↔
      output=(fun i => Bool.xor (input i) (key i)) :=
  aes_triple_state_graph_join (fun input key => fun i => Bool.xor (input i) (key i)) input key output

end CryptoQUBO
