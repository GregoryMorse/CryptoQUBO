module
public import CryptoQUBO.CurrentCnfPreludeDictionaryReserved
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPreludeEmissionNames {n m : Nat} (inputs : Fin n → String) (aux : Fin m → String)
    (i : Fin (n+m)) : String :=
  if h : i.val<n then inputs ⟨i.val,h⟩ else aux ⟨i.val-n,by omega⟩

theorem current_cnf_prelude_emission_name_inputs {n m : Nat} (inputs : Fin n → String) (aux : Fin m → String) :
    cnfPreludeEmissionNames inputs aux ∘ Fin.castAdd m=inputs := by
  funext i
  simp [cnfPreludeEmissionNames]

theorem current_cnf_prelude_emission_name_aux {n m : Nat} (inputs : Fin n → String) (aux : Fin m → String) :
    cnfPreludeEmissionNames inputs aux ∘ Fin.natAdd n=aux := by
  funext j
  have hn : ¬n+j.val<n := by omega
  simp [cnfPreludeEmissionNames,hn]

theorem current_cnf_prelude_emission_events_reserved {n m : Nat} (used : List String)
    (coeffs : PesEmissionCoefficients n m) (flags : Assignment n)
    (inputs : Fin n → String) (aux : Fin m → String)
    (hi : ∀ i,inputs i∈used) (ha : ∀ j,aux j∈used) :
    ∀ event∈pesNamedEmissionEvents coeffs flags inputs aux,cnfNussleinLongEventReserved used event := by
  let names := cnfPreludeEmissionNames inputs aux
  have hn : ∀ i,names i∈used := by
    intro i
    dsimp [names,cnfPreludeEmissionNames]
    split <;> first | exact hi _ | exact ha _
  have he := current_pes_named_emission_events names coeffs flags (Fin.castAdd m) (Fin.natAdd n)
  rw [current_cnf_prelude_emission_name_inputs,current_cnf_prelude_emission_name_aux] at he
  rw [←he]
  intro event hm
  obtain ⟨term,_,rfl⟩ := List.mem_map.mp hm
  cases term with
  | constant v => trivial
  | linear v i => exact ⟨hn i,hn i⟩
  | product v i j => exact ⟨hn i,hn j⟩

theorem current_cnf_prelude_nf_sparse_support (state : PesTaggedCallerState) (seeds : List String)
    (call : PesTaggedCall) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesTaggedCallAvailable state seeds call) (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used) :
    ∀ u v,((pesLiteralNfNamedEmit (state,call) initial).entries (u,v)).getD 0≠0 →
      u∈(pesLiteralCallerStep state (.nf call)).used ∧ v∈(pesLiteralCallerStep state (.nf call)).used := by
  refine current_cnf_nusslein_long_events_support (pesLiteralCallerStep state (.nf call)).used
    (pesLiteralNfNamedEvents (state,call)) ?_ initial ?_
  · apply current_cnf_prelude_emission_events_reserved
    · intro i
      exact current_pes_literal_step_used_mono state (.nf call) _
        (current_pes_tagged_ready_inputs_reserved state seeds h call ha i)
    · intro j
      exact List.mem_append_right _ (List.mem_ofFn.mpr ⟨j,rfl⟩)
  · intro u v hv
    obtain ⟨hu,hv⟩ := hs u v hv
    exact ⟨current_pes_literal_step_used_mono state (.nf call) u hu,
      current_pes_literal_step_used_mono state (.nf call) v hv⟩

theorem current_cnf_prelude_run_sparse_support (state : PesTaggedCallerState) (seeds : List String)
    (operations : List PesLiteralCallerOperation) (h : PesTaggedReady state.dictionary seeds state.used)
    (ha : PesLiteralCallerOperationsAvailable seeds state operations) (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈state.used ∧ v∈state.used) :
    ∀ u v,((pesLiteralNamedSparseRun state operations initial).entries (u,v)).getD 0≠0 →
      u∈(pesLiteralCallerRun state operations).used ∧ v∈(pesLiteralCallerRun state operations).used := by
  induction operations generalizing state initial with
  | nil => exact hs
  | cons op rest ih =>
    apply ih (pesLiteralCallerStep state op) (current_pes_literal_step_ready state seeds op h ha.1) ha.2
    cases op with
    | equality C limit candidate =>
      intro u v hv
      obtain ⟨hu,hv⟩ := hs u v hv
      exact ⟨current_pes_literal_step_used_mono state (.equality C limit candidate) u hu,
        current_pes_literal_step_used_mono state (.equality C limit candidate) v hv⟩
    | nf call => exact current_cnf_prelude_nf_sparse_support state seeds call h ha.1 initial hs

end CryptoQUBO
