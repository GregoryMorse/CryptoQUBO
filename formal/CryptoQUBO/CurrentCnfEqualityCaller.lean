module
public import CryptoQUBO.CurrentCnfNfDictionary
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfSplitEqualityDictionary (state : PesOrderedTaggedDictionary)
    (C : List (Bool × String)) (limit : Nat) (used : List String)
    (candidate : String) : PesOrderedTaggedDictionary :=
  pesOrderedTaggedInsert state (pesFreshName used candidate) (cnfSourceEqualityPayload C limit)

theorem current_cnf_split_dictionary_ready (state : PesOrderedTaggedDictionary)
    (C : List (Bool × String)) (limit : Nat) (seeds used : List String)
    (candidate : String) (h : PesTaggedReady state seeds used)
    (hi : ∀ p∈C.take (limit-1), p.2∈pesTaggedAvailableNames state.values state.keys seeds) :
    PesTaggedReady (cnfSplitEqualityDictionary state C limit used candidate) seeds
      (pesFreshName used candidate::used) := by
  let eqname := pesFreshName used candidate
  let next := cnfSplitEqualityDictionary state C limit used candidate
  have hf := current_pes_fresh_unused used candidate
  have hk : eqname∉state.keys := fun hm => hf (h.keysReserved _ hm)
  have hs : ∀ name∈seeds, name≠eqname := by
    intro name hn he
    have hu : eqname∈used := he ▸ h.seedsReserved name hn
    exact hf hu
  have hnkeys : next.keys=state.keys++[eqname] :=
    current_pes_tagged_insert_fresh_keys state eqname _ hk
  have hm : ∀ key∈state.keys, next.values key=state.values key := by
    intro key hkey
    apply current_pes_tagged_insert_frame state eqname key _
    intro he
    have hu : eqname∈used := he ▸ h.keysReserved key hkey
    exact hf hu
  constructor
  · rw [hnkeys,List.nodup_append]
    refine ⟨h.distinct,by simp,?_⟩
    intro key hkey other hother he
    have ho : other=eqname := by simpa using hother
    exact hk (ho ▸ he ▸ hkey)
  · intro name hn
    rw [hnkeys]
    simp only [List.mem_append,List.mem_singleton,not_or]
    exact ⟨h.seedDisjoint name hn,hs name hn⟩
  · rw [hnkeys,current_pes_tagged_order_append]
    refine ⟨(current_pes_tagged_order_metadata_congr next.values state.values state.keys seeds hm).mpr h.ordered,?_⟩
    rw [current_pes_tagged_available_names_congr next.values state.values state.keys seeds hm]
    refine ⟨cnfSourceEqualityPayload C limit,current_pes_tagged_insert_lookup state eqname _,?_,by trivial⟩
    intro name hn
    have hn' : name∈(C.take (limit-1)).map Prod.snd := by
      simpa [pesTaggedDependencies,cnfSourceEqualityPayload] using hn
    obtain ⟨p,hp,rfl⟩ := List.mem_map.mp hn'
    exact hi p hp
  · intro name hn
    exact List.mem_cons.mpr (Or.inr (h.seedsReserved name hn))
  · intro name hn
    rw [hnkeys] at hn
    rcases List.mem_append.mp hn with old | fresh
    · exact List.mem_cons.mpr (Or.inr (h.keysReserved name old))
    · exact List.mem_cons.mpr (Or.inl (by simpa using fresh))

def cnfEqualityCallerStep (state : PesTaggedCallerState)
    (C : List (Bool × String)) (limit : Nat) (candidate : String) : PesTaggedCallerState :=
  ⟨cnfSplitEqualityDictionary state.dictionary C limit state.used candidate,
    pesFreshName state.used candidate::state.used,state.counter+1⟩

theorem current_cnf_equality_cursor (state : PesTaggedCallerState) (seeds : List String)
    (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (hk : ∀ key∈state.dictionary.keys, key∈state.used) :
    let next := cnfEqualityCallerStep state C limit candidate
    pesTaggedAvailableNames next.dictionary.values next.dictionary.keys seeds=
      pesFreshName state.used candidate::
        pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds := by
  dsimp only
  let eqname := pesFreshName state.used candidate
  let next := cnfSplitEqualityDictionary state.dictionary C limit state.used candidate
  have hf := current_pes_fresh_unused state.used candidate
  have hn : eqname∉state.dictionary.keys := fun hm => hf (hk _ hm)
  have hkeys : next.keys=state.dictionary.keys++[eqname] :=
    current_pes_tagged_insert_fresh_keys _ _ _ hn
  have hm : ∀ key∈state.dictionary.keys, next.values key=state.dictionary.values key := by
    intro key hkey
    apply current_pes_tagged_insert_frame
    intro he
    have hu : pesFreshName state.used candidate∈state.used := he ▸ hk key hkey
    exact hf hu
  have hc : pesTaggedAvailableNames next.values (state.dictionary.keys++[eqname]) seeds=
      eqname::pesTaggedAvailableNames next.values state.dictionary.keys seeds := by
    unfold pesTaggedAvailableNames
    rw [List.foldl_append]
    have hl : next.values eqname=some (cnfSourceEqualityPayload C limit) :=
      current_pes_tagged_insert_lookup state.dictionary eqname _
    simp only [List.foldl_cons,List.foldl_nil,hl]
    simp [cnfSourceEqualityPayload,pesTaggedRecognized]
  change pesTaggedAvailableNames next.values next.keys seeds=_
  rw [hkeys,hc,current_pes_tagged_available_names_congr _ _ _ _ hm]

theorem current_cnf_equality_ready (state : PesTaggedCallerState) (seeds : List String)
    (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (h : PesTaggedReady state.dictionary seeds state.used)
    (hi : ∀ p∈C.take (limit-1),p.2∈pesTaggedAvailableNames state.dictionary.values state.dictionary.keys seeds) :
    PesTaggedReady (cnfEqualityCallerStep state C limit candidate).dictionary seeds
      (cnfEqualityCallerStep state C limit candidate).used :=
  current_cnf_split_dictionary_ready _ _ _ _ _ _ h hi

theorem current_cnf_equality_old_frame (state : PesTaggedCallerState)
    (C : List (Bool × String)) (limit : Nat) (candidate key : String) (hk : key∈state.used) :
    (cnfEqualityCallerStep state C limit candidate).dictionary.values key=state.dictionary.values key := by
  apply current_pes_tagged_insert_frame
  intro he
  exact current_pes_fresh_unused state.used candidate (he ▸ hk)

theorem current_cnf_equality_old_run (state : PesTaggedCallerState)
    (C : List (Bool × String)) (limit : Nat) (candidate : String)
    (hk : ∀ key∈state.dictionary.keys,key∈state.used) (sol : String → Option Bool) :
    pesTaggedRun (cnfEqualityCallerStep state C limit candidate).dictionary.values state.dictionary.keys sol=
      pesTaggedRun state.dictionary.values state.dictionary.keys sol := by
  apply current_pes_tagged_run_metadata_congr
  intro key hkey
  exact current_cnf_equality_old_frame state C limit candidate key (hk key hkey)

theorem current_cnf_equality_solution_metadata (C : List (Bool × String)) (limit : Nat)
    (used : List String) (candidate : String) (sol : String → Bool)
    (hl : 1≤limit) (hi : ∀ p∈C,p.2∈used) :
    some (cnfSourceEqualitySolution C limit used candidate sol (pesFreshName used candidate))=
      pesTaggedValue (cnfSourceEqualityPayload C limit)
        (cnfSourceEqualitySolution C limit used candidate sol) := by
  rw [current_cnf_source_payload_value C limit _ hl]
  have hf := current_cnf_source_solution_prefix C limit used candidate sol hi
  change some (cnfSourceEqualitySolution C limit used candidate sol (pesFreshName used candidate))=
    some (decide (0<pesCallerSignedCount (C.take (limit-1)) (cnfSourceEqualitySolution C limit used candidate sol)))
  rw [hf]
  simp [cnfSourceEqualitySolution,CnfSourceClause]

end CryptoQUBO
