module
public import CryptoQUBO.CurrentCnfNfInputReconstruction
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

noncomputable def cnfEqualityPartial (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (completed : String → Option Bool) : String → Option Bool :=
  Function.update completed (pesFreshName used candidate)
    (some (decide (CnfSourceClause (C.take (limit-1)) (fun name => (completed name).getD false))))

theorem current_cnf_equality_keys (state : PesTaggedCallerState)
    (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (hk : ∀ key∈state.dictionary.keys,key∈state.used) :
    (cnfEqualityCallerStep state C limit candidate).dictionary.keys=
      state.dictionary.keys++[pesFreshName state.used candidate] := by
  apply current_pes_tagged_insert_fresh_keys
  intro hm
  exact current_pes_fresh_unused state.used candidate (hk _ hm)

theorem current_cnf_equality_keys_reserved (state : PesTaggedCallerState)
    (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (hk : ∀ key∈state.dictionary.keys,key∈state.used) :
    ∀ key∈(cnfEqualityCallerStep state C limit candidate).dictionary.keys,
      key∈(cnfEqualityCallerStep state C limit candidate).used := by
  rw [current_cnf_equality_keys state C limit candidate hk]
  intro key hkey
  rcases List.mem_append.mp hkey with old | fresh
  · exact List.mem_cons_of_mem _ (hk key old)
  · exact List.mem_cons.mpr (Or.inl (List.mem_singleton.mp fresh))

theorem current_cnf_equality_partial_frame (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (completed : String → Option Bool)
    (name : String) (hn : name∈used) :
    cnfEqualityPartial C limit used candidate completed name=completed name := by
  have he : name≠pesFreshName used candidate := by
    intro he;exact current_pes_fresh_unused used candidate (he ▸ hn)
  simp [cnfEqualityPartial,he]

theorem current_cnf_equality_partial_lookup (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (completed : String → Option Bool) :
    cnfEqualityPartial C limit used candidate completed (pesFreshName used candidate)=
      some (decide (CnfSourceClause (C.take (limit-1)) (fun name => (completed name).getD false))) := by
  simp [cnfEqualityPartial]

theorem current_cnf_equality_partial_decode (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (completed : String → Option Bool) :
    (fun name => (cnfEqualityPartial C limit used candidate completed name).getD false)=
      cnfSourceEqualitySolution C limit used candidate (fun name => (completed name).getD false) := by
  funext name
  by_cases he : name=pesFreshName used candidate
  · simp [cnfEqualityPartial,cnfSourceEqualitySolution,he]
  · simp [cnfEqualityPartial,cnfSourceEqualitySolution,he]

theorem current_cnf_equality_full_run (state : PesTaggedCallerState)
    (C : List (Bool × String)) (limit : Nat) (hl : 1≤limit) (candidate : String)
    (hk : ∀ key∈state.dictionary.keys,key∈state.used)
    (seed completed : String → Option Bool)
    (hp : pesTaggedRun state.dictionary.values state.dictionary.keys seed=some completed)
    (hs : ∀ p∈C.take (limit-1),completed p.2=some ((completed p.2).getD false)) :
    pesTaggedRun (cnfEqualityCallerStep state C limit candidate).dictionary.values
      (cnfEqualityCallerStep state C limit candidate).dictionary.keys seed=
      some (cnfEqualityPartial C limit state.used candidate completed) := by
  rw [current_cnf_equality_keys state C limit candidate hk,current_pes_tagged_run_append,
    current_cnf_equality_old_run state C limit candidate hk seed,hp]
  simp only [Option.bind_some]
  have hv := current_pes_tagged_available_literal (cnfSourceEqualityPayload C limit) completed
    (fun name => (completed name).getD false) (by
      intro name hn
      have hm : name∈(C.take (limit-1)).map Prod.snd := by
        simpa only [pesTaggedDependencies,cnfSourceEqualityPayload,Int.reduceEq,↓reduceIte] using hn
      obtain ⟨p,hp,rfl⟩ := List.mem_map.mp hm
      exact hs p hp)
  rw [current_cnf_source_payload_value C limit _ hl] at hv
  have hm : (cnfEqualityCallerStep state C limit candidate).dictionary.values
      (pesFreshName state.used candidate)=some (cnfSourceEqualityPayload C limit) :=
    current_pes_tagged_insert_lookup _ _ _
  simp only [pesTaggedRun,pesTaggedStep,hm,hv,Option.map_some,Option.bind_some]
  rfl

theorem current_cnf_nf_keys_reserved {n : Nat} (state : PesTaggedCallerState)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n) (wires : Fin n → String)
    (hk : ∀ key∈state.dictionary.keys,key∈state.used) :
    ∀ key∈(cnfNfCallerStep state candidates flags wires).dictionary.keys,
      key∈(cnfNfCallerStep state candidates flags wires).used := by
  dsimp only [cnfNfCallerStep]
  rw [current_cnf_nf_dictionary_keys state.dictionary state.used candidates flags wires hk]
  intro key hkey
  rcases List.mem_append.mp hkey with old | fresh
  · exact List.mem_append_left _ (hk key old)
  · exact List.mem_append_right _ fresh

end CryptoQUBO
