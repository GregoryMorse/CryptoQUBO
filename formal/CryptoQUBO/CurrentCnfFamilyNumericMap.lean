module
public import CryptoQUBO.CurrentCnfFamilyNumericTrace
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNumericEntriesRun (vm : Nat → Option String) (entries : List (Nat × String)) : Nat → Option String :=
  entries.foldl (fun current entry => Function.update current entry.1 (some entry.2)) vm

theorem current_cnf_numeric_entries_run_append (vm : Nat → Option String) (a b : List (Nat × String)) :
    cnfNumericEntriesRun vm (a++b)=cnfNumericEntriesRun (cnfNumericEntriesRun vm a) b := by
  exact List.foldl_append

theorem current_cnf_numeric_entries_run_frame (vm : Nat → Option String) (entries : List (Nat × String))
    (key : Nat) (hf : ∀ entry∈entries,key≠entry.1) :
    cnfNumericEntriesRun vm entries key=vm key := by
  induction entries generalizing vm with
  | nil => rfl
  | cons entry rest ih =>
    change cnfNumericEntriesRun (Function.update vm entry.1 (some entry.2)) rest key=vm key
    rw [ih _ (fun e he => hf e (List.mem_cons_of_mem _ he))]
    exact Function.update_of_ne (hf entry List.mem_cons_self) _ _

theorem current_cnf_numeric_entries_run_domain (vm : Nat → Option String) (entries : List (Nat × String))
    (key : Nat) :
    cnfNumericEntriesRun vm entries key≠none ↔ vm key≠none ∨ key∈entries.map Prod.fst := by
  induction entries generalizing vm with
  | nil => simp [cnfNumericEntriesRun]
  | cons entry rest ih =>
    change cnfNumericEntriesRun (Function.update vm entry.1 (some entry.2)) rest key≠none ↔ _
    rw [ih]
    by_cases hk : key=entry.1
    · simp [hk]
    · simp [Function.update_apply,hk]

theorem current_cnf_numeric_entries_run_reserved (vm : Nat → Option String) (entries : List (Nat × String))
    (used : List String) (hv : ∀ key name,vm key=some name → name∈used)
    (he : ∀ entry∈entries,entry.2∈used) :
    ∀ key name,cnfNumericEntriesRun vm entries key=some name → name∈used := by
  induction entries generalizing vm with
  | nil => exact hv
  | cons entry rest ih =>
    apply ih
    · intro key name hh
      by_cases hk : key=entry.1
      · have hn : entry.2=name := by simpa [Function.update_apply,hk] using hh
        exact hn ▸ he entry List.mem_cons_self
      · exact hv key name (by simpa [Function.update_apply,hk] using hh)
    · exact fun e hm => he e (List.mem_cons_of_mem _ hm)

def cnfLiteralNumericMapRun (base limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (C : List (Bool × String)) : Nat → Option String :=
  cnfNumericEntriesRun vm (cnfLiteralNumericEntries base limit hl eqCandidate nfCandidate cursor C)

theorem current_cnf_literal_numeric_map_recursion (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (C : List (Bool × String)) :
    cnfLiteralNumericMapRun base limit hl eqCandidate nfCandidate cursor vm C=
      if limit<C.length then
        cnfLiteralNumericMapRun base limit hl eqCandidate nfCandidate
          (cnfLiteralSplitHead cursor C limit eqCandidate nfCandidate)
          (Function.update vm (base+cursor.1.counter.toNat+1)
            (some (pesFreshName cursor.1.used (eqCandidate cursor.1.counter))))
          (cnfSourceSplitResidual cursor.1.used cursor.1.counter C limit eqCandidate)
      else vm := by
  unfold cnfLiteralNumericMapRun
  rw [cnfLiteralNumericEntries]
  split_ifs <;> rfl

def cnfFamilyNumericMapRun (base limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) : Nat → Option String :=
  cnfNumericEntriesRun vm (cnfFamilyNumericEntries base limit hl eqCandidate nfCandidate cursor rows)

theorem current_cnf_family_numeric_map_recursion (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (C : List (Bool × String)) (rest : List (List (Bool × String))) :
    cnfFamilyNumericMapRun base limit hl eqCandidate nfCandidate cursor vm (C::rest)=
      cnfFamilyNumericMapRun base limit hl eqCandidate nfCandidate
        (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C)
        (cnfLiteralNumericMapRun base limit hl eqCandidate nfCandidate cursor vm C) rest := by
  exact current_cnf_numeric_entries_run_append vm _ _

def cnfFamilyOptionalNumericMapRun (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) : Nat → Option String :=
  cnfNumericEntriesRun vm (cnfFamilyOptionalNumericEntries base limit hl cursor rows)

theorem current_cnf_family_optional_numeric_map_none (base : Nat)
    (hl : ∀ bound,(none : Option Nat)=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) :
    cnfFamilyOptionalNumericMapRun base none hl cursor vm rows=vm := by
  unfold cnfFamilyOptionalNumericMapRun
  rw [current_cnf_family_optional_numeric_entries_none]
  rfl

theorem current_cnf_family_optional_numeric_map_domain (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) (key : Nat) :
    cnfFamilyOptionalNumericMapRun base limit hl cursor vm rows key≠none ↔
      vm key≠none ∨ key∈(cnfFamilyOptionalNumericEntries base limit hl cursor rows).map Prod.fst := by
  exact current_cnf_numeric_entries_run_domain vm _ key

theorem current_cnf_family_optional_numeric_map_frame (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) (hc : 0≤cursor.1.counter)
    (key : Nat) (hk : key≤base+cursor.1.counter.toNat) :
    cnfFamilyOptionalNumericMapRun base limit hl cursor vm rows key=vm key := by
  apply current_cnf_numeric_entries_run_frame
  intro entry he
  have hh := current_cnf_family_numeric_entries_bounds base _ _ _ _ cursor rows hc entry he
  omega

theorem current_cnf_family_optional_numeric_map_bound (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) (hc : 0≤cursor.1.counter)
    (hb : ∀ key name,vm key=some name → key≤base+cursor.1.counter.toNat) :
    ∀ key name,cnfFamilyOptionalNumericMapRun base limit hl cursor vm rows key=some name →
      key≤base+(cnfFamilyOptionalExecute limit hl cursor rows).1.counter.toNat := by
  intro key name he
  have hd := (current_cnf_family_optional_numeric_map_domain base limit hl cursor vm rows key).mp
    (by rw [he];simp)
  rcases hd with old | new
  · cases ho : vm key with
    | none => exact False.elim (old ho)
    | some value =>
      have hh := hb key value ho
      have hm := Int.toNat_le_toNat (current_cnf_family_counter_mono (cnfFamilyEffectiveLimit limit rows)
        (current_cnf_family_effective_limit_ge limit hl rows) cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate cursor rows)
      exact le_trans hh (Nat.add_le_add_left hm base)
  · obtain ⟨entry,hm,hk⟩ := List.mem_map.mp new
    have hh := current_cnf_family_numeric_entries_bounds base _ _ _ _ cursor rows hc entry hm
    exact hk ▸ hh.2.1

theorem current_cnf_family_optional_numeric_map_reserved (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List (Bool × String))) (hc : 0≤cursor.1.counter)
    (hv : ∀ key name,vm key=some name → name∈cursor.1.used) :
    ∀ key name,cnfFamilyOptionalNumericMapRun base limit hl cursor vm rows key=some name →
      name∈(cnfFamilyOptionalExecute limit hl cursor rows).1.used := by
  apply current_cnf_numeric_entries_run_reserved
  · intro key name he
    exact current_cnf_family_used_mono _ _ _ _ cursor rows name (hv key name he)
  · intro entry he
    exact (current_cnf_family_numeric_entries_bounds base _ _ _ _ cursor rows hc entry he).2.2

end CryptoQUBO
