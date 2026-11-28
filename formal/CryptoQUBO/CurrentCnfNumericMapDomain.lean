module
public import CryptoQUBO.CurrentCnfFamilyNumericMap
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_literal_numeric_keys_nodup (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (C : List (Bool × String))
    (hc : 0≤cursor.1.counter) :
    ((cnfLiteralNumericEntries base limit hl eqCandidate nfCandidate cursor C).map Prod.fst).Nodup := by
  rw [cnfLiteralNumericEntries]
  split_ifs with hloop
  · let next := cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate
    let residual := cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate
    have hh := current_cnf_literal_head_counter_ge cursor C limit eqCandidate nfCandidate
    change cursor.1.counter+1≤next.1.counter at hh
    have hn : 0≤next.1.counter := by omega
    apply List.nodup_cons.mpr
    refine ⟨?_,current_cnf_literal_numeric_keys_nodup base limit hl eqCandidate nfCandidate next residual hn⟩
    intro he
    obtain ⟨entry,hm,hkey⟩ := List.mem_map.mp he
    have hlo := (current_cnf_literal_numeric_entries_bounds base limit hl eqCandidate nfCandidate next residual hn entry hm).1
    omega
  · simp
termination_by C.length
decreasing_by
  simp only [cnfSourceSplitResidual,List.length_append,List.length_drop,List.length_singleton]
  omega

theorem current_cnf_family_numeric_keys_nodup (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hc : 0≤cursor.1.counter) :
    ((cnfFamilyNumericEntries base limit hl eqCandidate nfCandidate cursor rows).map Prod.fst).Nodup := by
  induction rows generalizing cursor with
  | nil => simp [cnfFamilyNumericEntries]
  | cons C rest ih =>
    let next := cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C
    have hn : 0≤next.1.counter := le_trans hc (current_cnf_literal_execution_counter_mono limit hl eqCandidate nfCandidate cursor C)
    rw [cnfFamilyNumericEntries,List.map_append]
    apply List.nodup_append'.mpr
    refine ⟨current_cnf_literal_numeric_keys_nodup base limit hl eqCandidate nfCandidate cursor C hc,ih next hn,?_⟩
    apply List.disjoint_left.mpr
    intro key hfirst hrest
    obtain ⟨first,hf,hfk⟩ := List.mem_map.mp hfirst
    obtain ⟨last,hr,hrk⟩ := List.mem_map.mp hrest
    have hup := (current_cnf_literal_numeric_entries_bounds base limit hl eqCandidate nfCandidate cursor C hc first hf).2.1
    have hlo := (current_cnf_family_numeric_entries_bounds base limit hl eqCandidate nfCandidate next rest hn last hr).1
    change first.1≤base+next.1.counter.toNat at hup
    omega

theorem current_cnf_numeric_entries_run_lookup (vm : Nat → Option String) (entries : List (Nat × String))
    (hd : (entries.map Prod.fst).Nodup) (entry : Nat × String) (he : entry∈entries) :
    cnfNumericEntriesRun vm entries entry.1=some entry.2 := by
  induction entries generalizing vm with
  | nil => simp at he
  | cons first rest ih =>
    obtain ⟨hf,hr⟩ := List.nodup_cons.mp hd
    rcases List.mem_cons.mp he with he | he
    · subst entry
      change cnfNumericEntriesRun (Function.update vm first.1 (some first.2)) rest first.1=some first.2
      rw [current_cnf_numeric_entries_run_frame]
      · simp
      · intro other hm hk
        exact hf (List.mem_map.mpr ⟨other,hm,hk.symm⟩)
    · exact ih (Function.update vm first.1 (some first.2)) hr he

theorem current_cnf_family_optional_numeric_map_inserted (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) (hc : 0≤cursor.1.counter)
    (entry : Nat × String) (he : entry∈cnfFamilyOptionalNumericEntries base limit hl cursor rows) :
    cnfFamilyOptionalNumericMapRun base limit hl cursor vm rows entry.1=some entry.2 := by
  exact current_cnf_numeric_entries_run_lookup vm _
    (current_cnf_family_numeric_keys_nodup base _ _ _ _ cursor rows hc) entry he

def cnfFamilyOptionalFinalNumericDomain (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (rows : List (List (Bool × String))) (initialKeys : List Nat) : List Nat :=
  initialKeys++(cnfFamilyOptionalNumericEntries base limit hl cursor rows).map Prod.fst

theorem current_cnf_family_optional_final_numeric_domain (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) (initialKeys : List Nat)
    (hi : ∀ key,vm key≠none ↔ key∈initialKeys) (key : Nat) :
    cnfFamilyOptionalNumericMapRun base limit hl cursor vm rows key≠none ↔
      key∈cnfFamilyOptionalFinalNumericDomain base limit hl cursor rows initialKeys := by
  rw [current_cnf_family_optional_numeric_map_domain,hi]
  exact List.mem_append.symm

theorem current_cnf_family_optional_final_numeric_domain_nodup (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (initialKeys : List Nat) (hc : 0≤cursor.1.counter) (hd : initialKeys.Nodup)
    (hb : ∀ key∈initialKeys,key≤base+cursor.1.counter.toNat) :
    (cnfFamilyOptionalFinalNumericDomain base limit hl cursor rows initialKeys).Nodup := by
  apply List.nodup_append'.mpr
  refine ⟨hd,current_cnf_family_numeric_keys_nodup base _ _ _ _ cursor rows hc,?_⟩
  apply List.disjoint_left.mpr
  intro key hk he
  obtain ⟨entry,hm,hkey⟩ := List.mem_map.mp he
  have hlo := (current_cnf_family_numeric_entries_bounds base _ _ _ _ cursor rows hc entry hm).1
  have hup := hb key hk
  omega

theorem current_cnf_family_optional_actual_numeric_domain_perm (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) (initialKeys actualKeys : List Nat)
    (hc : 0≤cursor.1.counter) (hd : initialKeys.Nodup)
    (hb : ∀ key∈initialKeys,key≤base+cursor.1.counter.toNat)
    (hi : ∀ key,vm key≠none ↔ key∈initialKeys) (ha : actualKeys.Nodup)
    (he : ∀ key,cnfFamilyOptionalNumericMapRun base limit hl cursor vm rows key≠none ↔ key∈actualKeys) :
    actualKeys.Perm (cnfFamilyOptionalFinalNumericDomain base limit hl cursor rows initialKeys) := by
  apply (List.perm_ext_iff_of_nodup ha
    (current_cnf_family_optional_final_numeric_domain_nodup base limit hl cursor rows initialKeys hc hd hb)).mpr
  intro key
  exact (he key).symm.trans (current_cnf_family_optional_final_numeric_domain base limit hl cursor vm rows initialKeys hi key)

theorem current_cnf_family_optional_final_source_base_bound (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) (terminalRows : List (List Int)) (actualKeys : List Nat)
    (he : ∀ key,cnfFamilyOptionalNumericMapRun base limit hl cursor vm rows key≠none ↔ key∈actualKeys) :
    ∀ key,cnfFamilyOptionalNumericMapRun base limit hl cursor vm rows key≠none →
      key≤cnfCallerSourceBase terminalRows actualKeys := by
  exact current_cnf_caller_source_base_variable terminalRows actualKeys _ (fun key hk => (he key).mp hk)

theorem current_cnf_source_numeric_equality_key (base : Nat) (counter : Int) (hc : 0≤counter) :
    ((base+counter.toNat+1 : Nat) : Int)=(base : Int)+counter+1 := by
  omega

end CryptoQUBO
