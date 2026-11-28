module
public import CryptoQUBO.CurrentIlpSourceEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def ilpSourceNamedEvents {n m : Nat} (q : Quadratic (n+m))
    (inputs : Fin n → String) (aux : Fin m → String) : List (PesNamedEmissionEvent String) :=
  [.inl q.constant] ++
    (List.ofFn fun i => [.inr (q.linear (i.castAdd m),inputs i,inputs i)] ++
      (List.ofFn fun j : Fin n => if i<j then
        [.inr (q.pair (i.castAdd m) (j.castAdd m),inputs i,inputs j)] else []).flatten).flatten ++
    (List.ofFn fun j : Fin m => List.ofFn fun i : Fin n =>
      .inr (q.pair (i.castAdd m) (j.natAdd n),inputs i,aux j)).flatten ++
    (List.ofFn fun i => [.inr (q.linear (i.natAdd n),aux i,aux i)] ++
      (List.ofFn fun j : Fin m => if i<j then
        [.inr (q.pair (i.natAdd n) (j.natAdd n),aux i,aux j)] else []).flatten).flatten

theorem current_ilp_source_named_events {n m N : Nat} (names : Fin N → String)
    (q : Quadratic (n+m)) (inputs : Fin n → Fin N) (aux : Fin m → Fin N) :
    (ilpSourceTerms q inputs aux).map (pesNamedEmissionEvent names)=
      ilpSourceNamedEvents q (names ∘ inputs) (names ∘ aux) := by
  simp [ilpSourceTerms,ilpSourceInputRow,ilpSourceCrossRow,ilpSourceAuxRow,ilpSourceNamedEvents,
    List.map_append,List.map_flatten,List.map_ofFn,List.map_map,Function.comp_def,pesNamedEmissionEvent,apply_ite]
  rfl

theorem current_ilp_source_named_events_energy {n m N : Nat} (names : Fin N ↪o String)
    (initial : PesNamedSparseState String) (q : Quadratic (n+m))
    (inputs : Fin n → String) (aux : Fin m → String)
    (hi : ∀ i,∃ v,names v=inputs i) (ha : ∀ j,∃ v,names v=aux j) (x : String → Bool) :
    pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial (ilpSourceNamedEvents q inputs aux)) x=
      pesNamedFiniteEnergy names initial x+
        q.eval (olderSynthesisJoin (fun i => x (inputs i)) (fun j => x (aux j))) := by
  classical
  let wires := fun i => Classical.choose (hi i)
  let subs := fun j => Classical.choose (ha j)
  have hw : names ∘ wires=inputs := funext (fun i => Classical.choose_spec (hi i))
  have hs : names ∘ subs=aux := funext (fun j => Classical.choose_spec (ha j))
  have he := current_ilp_source_named_events names q wires subs
  rw [hw,hs] at he
  rw [←he,current_pes_named_events_emit,current_ilp_source_named_energy]
  change _+q.eval (olderSynthesisJoin (x ∘ (names ∘ wires)) (x ∘ (names ∘ subs)))=_
  rw [hw,hs]
  rfl

theorem current_ilp_source_events_reserved {n m : Nat} (used : List String)
    (q : Quadratic (n+m)) (inputs : Fin n → String) (aux : Fin m → String)
    (hi : ∀ i,inputs i∈used) (ha : ∀ j,aux j∈used) :
    ∀ event∈ilpSourceNamedEvents q inputs aux,cnfNussleinLongEventReserved used event := by
  let names := cnfPreludeEmissionNames inputs aux
  have hn : ∀ i,names i∈used := by
    intro i
    dsimp [names,cnfPreludeEmissionNames]
    split <;> first | exact hi _ | exact ha _
  have he := current_ilp_source_named_events names q (Fin.castAdd m) (Fin.natAdd n)
  rw [current_cnf_prelude_emission_name_inputs,current_cnf_prelude_emission_name_aux] at he
  rw [←he]
  intro event hm
  obtain ⟨term,_,rfl⟩ := List.mem_map.mp hm
  cases term with
  | constant v => trivial
  | linear v i => exact ⟨hn i,hn i⟩
  | product v i j => exact ⟨hn i,hn j⟩

theorem current_ilp_source_events_canonical {n m : Nat} (q : Quadratic (n+m))
    (inputs : Fin n → String) (aux : Fin m → String) (initial : PesNamedSparseState String)
    (hc : cnfSparseCanonical initial.entries) :
    cnfSparseCanonical (pesNamedEmissionEventRun initial (ilpSourceNamedEvents q inputs aux)).entries :=
  current_cnf_prelude_events_canonical initial hc _

theorem current_ilp_source_events_support {n m : Nat} (used : List String)
    (q : Quadratic (n+m)) (inputs : Fin n → String) (aux : Fin m → String)
    (hi : ∀ i,inputs i∈used) (ha : ∀ j,aux j∈used)
    (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used) :
    ∀ u v,((pesNamedEmissionEventRun initial (ilpSourceNamedEvents q inputs aux)).entries (u,v)).getD 0≠0 →
      u∈used ∧ v∈used :=
  current_cnf_nusslein_long_events_support used _ (current_ilp_source_events_reserved used q inputs aux hi ha) initial hs

end CryptoQUBO
