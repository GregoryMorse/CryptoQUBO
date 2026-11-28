module
public import CryptoQUBO.CurrentCnfLiteralNumericTrace
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFamilyNumericEntries (base limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    (PesTaggedCallerState × PesNamedSparseState String) → List (List (Bool × String)) → List (Nat × String)
  | _,[] => []
  | cursor,C::rest => cnfLiteralNumericEntries base limit hl eqCandidate nfCandidate cursor C++
      cnfFamilyNumericEntries base limit hl eqCandidate nfCandidate
        (cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C) rest

theorem current_cnf_family_counter_mono (limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String))) :
    cursor.1.counter≤(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.counter := by
  induction rows generalizing cursor with
  | nil => exact le_refl _
  | cons C rest ih =>
    exact le_trans (current_cnf_literal_execution_counter_mono limit hl eqCandidate nfCandidate cursor C) (ih _)

theorem current_cnf_family_numeric_entries_bounds (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hc : 0≤cursor.1.counter) :
    ∀ entry∈cnfFamilyNumericEntries base limit hl eqCandidate nfCandidate cursor rows,
      base+cursor.1.counter.toNat<entry.1 ∧
      entry.1≤base+(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.counter.toNat ∧
      entry.2∈(cnfFamilyExecute limit hl eqCandidate nfCandidate cursor rows).1.used := by
  induction rows generalizing cursor with
  | nil => simp [cnfFamilyNumericEntries]
  | cons C rest ih =>
    let next := cnfLiteralExecute limit hl eqCandidate nfCandidate cursor C
    have hm := current_cnf_literal_execution_counter_mono limit hl eqCandidate nfCandidate cursor C
    have hn : 0≤next.1.counter := le_trans hc hm
    intro entry he
    rcases List.mem_append.mp he with he | he
    · obtain ⟨hlo,hup,hr⟩ := current_cnf_literal_numeric_entries_bounds base limit hl eqCandidate nfCandidate cursor C hc entry he
      have hf := Int.toNat_le_toNat (current_cnf_family_counter_mono limit hl eqCandidate nfCandidate next rest)
      refine ⟨hlo,?_,current_cnf_family_used_mono limit hl eqCandidate nfCandidate next rest entry.2 hr⟩
      change entry.1≤base+(cnfFamilyExecute limit hl eqCandidate nfCandidate next rest).1.counter.toNat
      change entry.1≤base+next.1.counter.toNat at hup
      omega
    · obtain ⟨hlo,hup,hr⟩ := ih next hn entry he
      have hmn := Int.toNat_le_toNat hm
      change cursor.1.counter.toNat≤next.1.counter.toNat at hmn
      exact ⟨by omega,hup,hr⟩

theorem current_cnf_family_numeric_entries_no_split (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String)))
    (hrows : ∀ C∈rows,C.length≤limit) :
    cnfFamilyNumericEntries base limit hl eqCandidate nfCandidate cursor rows=[] := by
  induction rows generalizing cursor with
  | nil => rfl
  | cons C rest ih =>
    rw [cnfFamilyNumericEntries,current_cnf_literal_numeric_entries_no_split base limit hl eqCandidate nfCandidate cursor C
      (hrows C List.mem_cons_self)]
    exact ih _ (fun D hD => hrows D (List.mem_cons_of_mem _ hD))

def cnfFamilyOptionalNumericEntries (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String))) :
    List (Nat × String) :=
  cnfFamilyNumericEntries base (cnfFamilyEffectiveLimit limit rows)
    (current_cnf_family_effective_limit_ge limit hl rows)
    cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate cursor rows

theorem current_cnf_family_optional_numeric_entries_none (base : Nat)
    (hl : ∀ bound,(none : Option Nat)=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String))) :
    cnfFamilyOptionalNumericEntries base none hl cursor rows=[] := by
  exact current_cnf_family_numeric_entries_no_split _ _ _ _ _ cursor rows
    (current_cnf_family_no_split_bound rows).2

theorem current_cnf_family_optional_numeric_entries_some (base bound : Nat) (hb : 3≤bound)
    (hl : ∀ b,(some bound : Option Nat)=some b → 3≤b)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (rows : List (List (Bool × String))) :
    cnfFamilyOptionalNumericEntries base (some bound) hl cursor rows=
      cnfFamilyNumericEntries base bound hb cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate cursor rows := rfl

end CryptoQUBO
