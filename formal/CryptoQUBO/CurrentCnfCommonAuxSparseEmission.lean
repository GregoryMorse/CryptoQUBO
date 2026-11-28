module
public import CryptoQUBO.CurrentCnfCommonSignKinds
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual ilp_to_bqm source store order for n=3,nsubs=1 (offset first).
def cnfCommonAuxTerms {N : Nat} (q : Fin 11 → Int) (a b c s : Fin N) : List (QTerm N) :=
  [.constant (q 10),.linear (q 0) a,.product (q 3) a b,.product (q 4) a c,
    .linear (q 1) b,.product (q 5) b c,.linear (q 2) c,
    .product (q 6) a s,.product (q 7) b s,.product (q 8) c s,.linear (q 9) s]

def cnfCommonAuxEvents {α : Type} (q : Fin 11 → Int) (a b c s : α) :
    List (PesNamedEmissionEvent α) :=
  [.inl (q 10),.inr (q 0,a,a),.inr (q 3,a,b),.inr (q 4,a,c),
    .inr (q 1,b,b),.inr (q 5,b,c),.inr (q 2,c,c),
    .inr (q 6,a,s),.inr (q 7,b,s),.inr (q 8,c,s),.inr (q 9,s,s)]

theorem current_cnf_common_aux_events_map {α : Type} {N : Nat} (names : Fin N → α)
    (q : Fin 11 → Int) (a b c s : Fin N) :
    (cnfCommonAuxTerms q a b c s).map (pesNamedEmissionEvent names)=
      cnfCommonAuxEvents q (names a) (names b) (names c) (names s) := rfl

theorem current_cnf_common_aux_terms_energy {N : Nat} (q : Fin 11 → Int)
    (a b c s : Fin N) (x : Assignment N) :
    termsEval (cnfCommonAuxTerms q a b c s) x=cnfCommonAuxEnergy q (x a) (x b) (x c) (x s) := by
  simp [cnfCommonAuxTerms,termsEval,termEval,cnfCommonAuxEnergy,bit]
  ring

theorem current_cnf_common_aux_sparse_energy {N : Nat} (names : Fin N ↪o String)
    (q : Fin 11 → Int) (a b c s : Fin N) (initial : PesNamedSparseState String)
    (x : String → Bool) :
    pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial
      (cnfCommonAuxEvents q (names a) (names b) (names c) (names s))) x=
      pesNamedFiniteEnergy names initial x+
        cnfCommonAuxEnergy q (x (names a)) (x (names b)) (x (names c)) (x (names s)) := by
  rw [←current_cnf_common_aux_events_map,current_pes_named_events_emit,
    current_pes_named_energy_pullback,current_pes_named_emit_transport,
    current_pes_sparse_emit_energy,current_cnf_common_aux_terms_energy]
  rfl

theorem current_cnf_common_aux_source_sparse {N : Nat} (names : Fin N ↪o String)
    (kind : Fin 8) (column : Fin 10) (q : Fin 11 → Int)
    (hq : cnfCommonAuxSourcePacket kind column=some q)
    (a b c s : Fin N) (initial : PesNamedSparseState String) (x : String → Bool) :
    let final := pesNamedEmissionEventRun initial
      (cnfCommonAuxEvents q (names a) (names b) (names c) (names s))
    0≤pesNamedFiniteEnergy names final x-pesNamedFiniteEnergy names initial x ∧
      (pesNamedFiniteEnergy names final x=pesNamedFiniteEnergy names initial x →
        cnfCommonAuxTruth kind (x (names a)) (x (names b)) (x (names c))=true) := by
  have hf := current_cnf_common_aux_source_feasible kind column q hq
  have hn := current_cnf_common_aux_nonnegative q _ _ hf (x (names a)) (x (names b)) (x (names c)) (x (names s))
  dsimp only
  rw [current_cnf_common_aux_sparse_energy]
  constructor
  · omega
  · intro he
    exact current_cnf_common_aux_zero_truth q _ _ hf (x (names a)) (x (names b))
      (x (names c)) (x (names s)) (by omega)

end CryptoQUBO
