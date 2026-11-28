module
public import CryptoQUBO.CurrentCnfNussleinLongTerminalHandoff
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfSparseValue (v : Int) : Option Int := if v=0 then none else some v
def cnfSparseCanonical (store : (String × String) → Option Int) : Prop := ∀ key,store key≠some 0
def cnfSparseMerge (a b : PesNamedSparseState String) : PesNamedSparseState String :=
  ⟨a.offset+b.offset,fun key => cnfSparseValue ((a.entries key).getD 0+(b.entries key).getD 0)⟩

theorem current_cnf_sparse_value_getD (v : Int) : (cnfSparseValue v).getD 0=v := by
  by_cases h : v=0 <;> simp [cnfSparseValue,h]

theorem current_cnf_sparse_value_canonical (v : Int) : cnfSparseValue v≠some 0 := by
  by_cases h : v=0 <;> simp [cnfSparseValue,h]

theorem current_cnf_sparse_value_restore (v : Option Int) (hv : v≠some 0) : cnfSparseValue (v.getD 0)=v := by
  cases v with
  | none => rfl
  | some v =>
    have hn : v≠0 := by intro he;subst v;exact hv rfl
    simp [cnfSparseValue,hn]

theorem current_cnf_sparse_merge_canonical (a b : PesNamedSparseState String) :
    cnfSparseCanonical (cnfSparseMerge a b).entries := fun _ => current_cnf_sparse_value_canonical _

theorem current_cnf_sparse_add_canonical (store : (String × String) → Option Int)
    (hc : cnfSparseCanonical store) (a b : String) (v : Int) :
    cnfSparseCanonical (pesNamedSparseAdd store a b v) := by
  intro key
  by_cases h : key=pesNamedSparseKey a b
  · subst key
    simp only [pesNamedSparseAdd,Function.update_self]
    change cnfSparseValue ((store (pesNamedSparseKey a b)).getD 0+v)≠some 0
    exact current_cnf_sparse_value_canonical _
  · simpa only [pesNamedSparseAdd,Function.update_of_ne h] using hc key

theorem current_cnf_sparse_add_value (store : (String × String) → Option Int)
    (a b : String) (v : Int) (key : String × String) :
    (pesNamedSparseAdd store a b v key).getD 0=
      (store key).getD 0+(if key=pesNamedSparseKey a b then v else 0) := by
  by_cases h : key=pesNamedSparseKey a b
  · subst key
    simp only [pesNamedSparseAdd,Function.update_self]
    change (cnfSparseValue ((store (pesNamedSparseKey a b)).getD 0+v)).getD 0=_
    rw [current_cnf_sparse_value_getD]
    simp
  · simp [pesNamedSparseAdd,h]

theorem current_cnf_sparse_state_ext (a b : PesNamedSparseState String)
    (ho : a.offset=b.offset) (he : a.entries=b.entries) : a=b := by
  cases a
  cases b
  cases ho
  cases he
  rfl

theorem current_cnf_sparse_merge_empty (a : PesNamedSparseState String) (hc : cnfSparseCanonical a.entries) :
    cnfSparseMerge a cnfNussleinEmptyStore=a := by
  apply current_cnf_sparse_state_ext
  · simp only [cnfSparseMerge,cnfNussleinEmptyStore,add_zero]
  · funext key
    simp only [cnfSparseMerge,cnfNussleinEmptyStore,Option.getD_none,add_zero]
    exact current_cnf_sparse_value_restore _ (hc key)

theorem current_cnf_sparse_merge_event (a b : PesNamedSparseState String) (e : PesNamedEmissionEvent String) :
    cnfSparseMerge a (pesNamedEmissionEventStep b e)=pesNamedEmissionEventStep (cnfSparseMerge a b) e := by
  cases e with
  | inl v =>
    apply current_cnf_sparse_state_ext
    · change a.offset+(b.offset+v)=(a.offset+b.offset)+v
      omega
    · rfl
  | inr p =>
    rcases p with ⟨v,u,w⟩
    apply current_cnf_sparse_state_ext
    · rfl
    · funext key
      by_cases h : key=pesNamedSparseKey u w
      · subst key
        simp only [cnfSparseMerge,pesNamedEmissionEventStep,pesNamedSparseAdd,Function.update_self]
        change cnfSparseValue ((a.entries (pesNamedSparseKey u w)).getD 0+
          (cnfSparseValue ((b.entries (pesNamedSparseKey u w)).getD 0+v)).getD 0)=
          cnfSparseValue ((cnfSparseValue ((a.entries (pesNamedSparseKey u w)).getD 0+
            (b.entries (pesNamedSparseKey u w)).getD 0)).getD 0+v)
        rw [current_cnf_sparse_value_getD,current_cnf_sparse_value_getD,add_assoc]
      · simp only [cnfSparseMerge,pesNamedEmissionEventStep,pesNamedSparseAdd,Function.update_of_ne h]

theorem current_cnf_sparse_merge_events (a b : PesNamedSparseState String)
    (events : List (PesNamedEmissionEvent String)) :
    pesNamedEmissionEventRun (cnfSparseMerge a b) events=cnfSparseMerge a (pesNamedEmissionEventRun b events) := by
  induction events generalizing b with
  | nil => rfl
  | cons e events ih =>
    change pesNamedEmissionEventRun (pesNamedEmissionEventStep (cnfSparseMerge a b) e) events=_
    rw [←current_cnf_sparse_merge_event,ih]
    rfl

theorem current_cnf_sparse_seed_events (a : PesNamedSparseState String)
    (hc : cnfSparseCanonical a.entries) (events : List (PesNamedEmissionEvent String)) :
    pesNamedEmissionEventRun a events=cnfSparseMerge a (pesNamedEmissionEventRun cnfNussleinEmptyStore events) := by
  rw [←current_cnf_sparse_merge_events,current_cnf_sparse_merge_empty a hc]

theorem current_cnf_sparse_events_canonical (a : PesNamedSparseState String)
    (hc : cnfSparseCanonical a.entries) (events : List (PesNamedEmissionEvent String)) :
    cnfSparseCanonical (pesNamedEmissionEventRun a events).entries := by
  induction events generalizing a with
  | nil => exact hc
  | cons event rest ih =>
    apply ih
    cases event with
    | inl v => exact hc
    | inr p => exact current_cnf_sparse_add_canonical _ hc p.2.1 p.2.2 p.1

def cnfSparseDictionaryEntries (store extra : (String × String) → Option Int)
    (keys : List (String × String)) : (String × String) → Option Int :=
  keys.foldl (fun current key => pesNamedSparseAdd current key.1 key.2 ((extra key).getD 0)) store

def cnfSparseDictionaryMerge (a b : PesNamedSparseState String) (keys : List (String × String)) :
    PesNamedSparseState String := ⟨a.offset+b.offset,cnfSparseDictionaryEntries a.entries b.entries keys⟩

theorem current_cnf_sparse_dictionary_value (store extra : (String × String) → Option Int)
    (keys : List (String × String)) (hn : keys.Nodup)
    (hk : ∀ key∈keys,pesNamedSparseKey key.1 key.2=key) (key : String × String) :
    (cnfSparseDictionaryEntries store extra keys key).getD 0=
      (store key).getD 0+(if key∈keys then (extra key).getD 0 else 0) := by
  induction keys generalizing store with
  | nil => simp only [cnfSparseDictionaryEntries,List.foldl_nil,List.not_mem_nil,↓reduceIte,add_zero]
  | cons head tail ih =>
    change (cnfSparseDictionaryEntries (pesNamedSparseAdd store head.1 head.2 ((extra head).getD 0)) extra tail key).getD 0=_
    rw [ih _ (List.nodup_cons.mp hn).2 (fun k hm => hk k (List.mem_cons_of_mem head hm)),
      current_cnf_sparse_add_value,hk head (by simp)]
    by_cases h : key=head
    · subst key
      simp only [List.mem_cons_self,↓reduceIte,ite_true,if_neg (List.nodup_cons.mp hn).1,add_zero]
    · by_cases ht : key∈tail <;> simp [h,ht]

theorem current_cnf_sparse_dictionary_canonical (store extra : (String × String) → Option Int)
    (keys : List (String × String)) (hc : cnfSparseCanonical store) :
    cnfSparseCanonical (cnfSparseDictionaryEntries store extra keys) := by
  induction keys generalizing store with
  | nil => exact hc
  | cons key rest ih => exact ih _ (current_cnf_sparse_add_canonical _ hc key.1 key.2 _)

theorem current_cnf_sparse_dictionary_merge (a b : PesNamedSparseState String)
    (keys : List (String × String)) (hc : cnfSparseCanonical a.entries) (hn : keys.Nodup)
    (hk : ∀ key∈keys,pesNamedSparseKey key.1 key.2=key)
    (hd : ∀ key,key∉keys → (b.entries key).getD 0=0) :
    cnfSparseDictionaryMerge a b keys=cnfSparseMerge a b := by
  apply current_cnf_sparse_state_ext
  · rfl
  · funext key
    have hcan := current_cnf_sparse_dictionary_canonical a.entries b.entries keys hc key
    have hval := current_cnf_sparse_dictionary_value a.entries b.entries keys hn hk key
    have hv : (cnfSparseDictionaryEntries a.entries b.entries keys key).getD 0=
        (a.entries key).getD 0+(b.entries key).getD 0 := by
      rw [hval]
      by_cases h : key∈keys
      · simp only [if_pos h]
      · simp only [if_neg h,hd key h]
    change cnfSparseDictionaryEntries a.entries b.entries keys key=cnfSparseValue _
    rw [←current_cnf_sparse_value_restore _ hcan,hv]

end CryptoQUBO
