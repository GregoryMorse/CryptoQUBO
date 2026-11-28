module
public import CryptoQUBO.CurrentCnfNussleinLongStateMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinLongEventReserved (used : List String) : PesNamedEmissionEvent String → Prop
  | .inl _ => True
  | .inr (_,a,b) => a∈used ∧ b∈used

theorem current_cnf_nusslein_long_event_support (used : List String)
    (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (event : PesNamedEmissionEvent String) (he : cnfNussleinLongEventReserved used event) :
    ∀ u v,((pesNamedEmissionEventStep initial event).entries (u,v)).getD 0≠0 → u∈used ∧ v∈used := by
  cases event with
  | inl c => exact hs
  | inr p =>
    rcases p with ⟨c,a,b⟩
    intro u v hv
    by_cases hk : (u,v)=pesNamedSparseKey a b
    · have hkey : (pesNamedSparseKey a b).1∈used ∧ (pesNamedSparseKey a b).2∈used := by
        unfold pesNamedSparseKey
        split <;> exact (by first | exact he | exact ⟨he.2,he.1⟩)
      simpa only [←hk] using hkey
    · apply hs u v
      simpa only [pesNamedEmissionEventStep,pesNamedSparseAdd,Function.update_of_ne hk] using hv

theorem current_cnf_nusslein_long_events_support (used : List String)
    (events : List (PesNamedEmissionEvent String))
    (he : ∀ event∈events,cnfNussleinLongEventReserved used event)
    (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used) :
    ∀ u v,((pesNamedEmissionEventRun initial events).entries (u,v)).getD 0≠0 → u∈used ∧ v∈used := by
  induction events generalizing initial with
  | nil => exact hs
  | cons event rest ih =>
    change ∀ u v,((pesNamedEmissionEventRun (pesNamedEmissionEventStep initial event) rest).entries (u,v)).getD 0≠0 → _
    exact ih (fun e hm => he e (List.mem_cons_of_mem event hm)) _
      (current_cnf_nusslein_long_event_support used initial hs event (he event (by simp)))

theorem current_cnf_nusslein_long_pair_reserved (used : List String) (a b : Int × Option String)
    (ha : ∀ name,a.2=some name → name∈used) (hb : ∀ name,b.2=some name → name∈used) :
    cnfNussleinLongEventReserved used (cnfNussleinLongPairEvent a b) := by
  rcases a with ⟨a,oa⟩;rcases b with ⟨b,ob⟩
  cases oa with
  | none => cases ob with
    | none => trivial
    | some v => exact ⟨hb v rfl,hb v rfl⟩
  | some u => cases ob with
    | none => exact ⟨ha u rfl,ha u rfl⟩
    | some v => exact ⟨ha u rfl,hb v rfl⟩

theorem current_cnf_nusslein_long_terms_reserved {n : Nat} (used : List String)
    (flags : Assignment n) (inputs : Fin n → String) (aux : Fin (cnfNussleinLongWidth n) → String)
    (hi : ∀ i,inputs i∈used) (ha : ∀ j,aux j∈used)
    (term : Int × Option String) (ht : term∈cnfNussleinLongTerms flags inputs aux)
    (name : String) (hn : term.2=some name) : name∈used := by
  simp only [cnfNussleinLongTerms,List.mem_append,List.mem_singleton,List.mem_ofFn] at ht
  rcases ht with (ht|ht)|ht
  · subst term;simp at hn
  · obtain ⟨i,rfl⟩ := ht
    have he : inputs i=name := Option.some.inj hn
    exact he ▸ hi i
  · obtain ⟨j,rfl⟩ := ht
    have he : aux j=name := Option.some.inj hn
    exact he ▸ ha j

theorem current_cnf_nusslein_long_physical_support {n : Nat} (used : List String)
    (flags : Assignment n) (inputs : Fin n → String) (aux : Fin (cnfNussleinLongWidth n) → String)
    (hi : ∀ i,inputs i∈used) (ha : ∀ j,aux j∈used)
    (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used) :
    ∀ u v,((cnfNussleinLongPhysicalRun flags inputs aux initial).entries (u,v)).getD 0≠0 → u∈used ∧ v∈used := by
  apply current_cnf_nusslein_long_events_support used _ _ initial hs
  intro event he
  simp only [cnfNussleinLongSquareEvents,List.mem_flatten] at he
  obtain ⟨row,hrow,hevent⟩ := he
  obtain ⟨a,ha',harow⟩ := List.mem_map.mp hrow
  rw [←harow] at hevent
  obtain ⟨b,hb',hbevent⟩ := List.mem_map.mp hevent
  rw [←hbevent]
  exact current_cnf_nusslein_long_pair_reserved used a b
    (current_cnf_nusslein_long_terms_reserved used flags inputs aux hi ha a ha')
    (current_cnf_nusslein_long_terms_reserved used flags inputs aux hi ha b hb')

end CryptoQUBO
