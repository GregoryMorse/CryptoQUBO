module
public import CryptoQUBO.CurrentIlpSourceTerms
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

theorem current_ilp_source_input_row_energy {n m N : Nat} (q : Quadratic (n+m))
    (inputs : Fin n → Fin N) (i : Fin n) (x : Assignment N) :
    termsEval (ilpSourceInputRow q inputs i) x=
      q.linear (i.castAdd m)*bit (x (inputs i))+
        ∑ j : Fin n,if i<j then q.pair (i.castAdd m) (j.castAdd m)*bit (x (inputs i))*bit (x (inputs j)) else 0 := by
  simp only [ilpSourceInputRow,append_terms_eval,current_pes_emission_flatten_energy]
  simp [termsEval,termEval,List.map_ofFn,List.sum_ofFn,apply_ite]

theorem current_ilp_source_cross_row_energy {n m N : Nat} (q : Quadratic (n+m))
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (j : Fin m) (x : Assignment N) :
    termsEval (ilpSourceCrossRow q inputs aux j) x=
      ∑ i : Fin n,q.pair (i.castAdd m) (j.natAdd n)*bit (x (inputs i))*bit (x (aux j)) := by
  simp [ilpSourceCrossRow,termsEval,termEval,List.map_ofFn,List.sum_ofFn]

theorem current_ilp_source_aux_row_energy {n m N : Nat} (q : Quadratic (n+m))
    (aux : Fin m → Fin N) (i : Fin m) (x : Assignment N) :
    termsEval (ilpSourceAuxRow q aux i) x=
      q.linear (i.natAdd n)*bit (x (aux i))+
        ∑ j : Fin m,if i<j then q.pair (i.natAdd n) (j.natAdd n)*bit (x (aux i))*bit (x (aux j)) else 0 := by
  simp only [ilpSourceAuxRow,append_terms_eval,current_pes_emission_flatten_energy]
  simp [termsEval,termEval,List.map_ofFn,List.sum_ofFn,apply_ite]

theorem current_ilp_source_terms_energy {n m N : Nat} (q : Quadratic (n+m))
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (x : Assignment N) :
    termsEval (ilpSourceTerms q inputs aux) x=
      q.eval (olderSynthesisJoin (fun i => x (inputs i)) (fun j => x (aux j))) := by
  rw [←older_synthesis_feature_dot_eval]
  simp only [ilpSourceTerms,append_terms_eval,current_pes_emission_flatten_energy,
    current_ilp_source_input_row_energy,current_ilp_source_cross_row_energy,current_ilp_source_aux_row_energy]
  simp only [termsEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,termEval,add_zero,
    Finset.sum_add_distrib]
  have hc : (∑ j : Fin m,∑ i : Fin n,q.pair (i.castAdd m) (j.natAdd n)*bit (x (inputs i))*bit (x (aux j)))=
      ∑ i : Fin n,∑ j : Fin m,q.pair (i.castAdd m) (j.natAdd n)*bit (x (inputs i))*bit (x (aux j)) :=
    Finset.sum_comm
  rw [hc]
  unfold olderSynthesisFeatureDot
  ring

theorem current_ilp_source_named_energy {n m N : Nat} (names : Fin N ↪o String)
    (initial : PesNamedSparseState String) (q : Quadratic (n+m))
    (inputs : Fin n → Fin N) (aux : Fin m → Fin N) (x : String → Bool) :
    pesNamedFiniteEnergy names (pesNamedEmit names initial (ilpSourceTerms q inputs aux)) x=
      pesNamedFiniteEnergy names initial x+
        q.eval (olderSynthesisJoin (fun i => x (names (inputs i))) (fun j => x (names (aux j)))) := by
  rw [current_pes_named_energy_pullback,current_pes_named_emit_transport,
    current_pes_sparse_emit_energy,current_ilp_source_terms_energy]
  rfl

end CryptoQUBO
