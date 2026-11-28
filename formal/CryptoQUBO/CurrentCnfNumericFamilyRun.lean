module
public import CryptoQUBO.CurrentCnfNumericLiteralRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNumericSourceFamilyRun (base limit : Nat) (hl : 3≤limit) (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String) :
    (PesTaggedCallerState × PesNamedSparseState String) → (Nat → Option String) → List (List Int) →
      (PesTaggedCallerState × PesNamedSparseState String) × (Nat → Option String)
  | cursor,vm,[] => (cursor,vm)
  | cursor,vm,C::rest =>
      let next := cnfNumericSourceLiteralRun base limit hl eqCandidate nfCandidate cursor vm C
      cnfNumericSourceFamilyRun base limit hl eqCandidate nfCandidate next.1 next.2 rest

theorem current_cnf_literal_numeric_map_frame (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (C : List (Bool × String)) (hc : 0≤cursor.1.counter)
    (key : Nat) (hk : key≤base+cursor.1.counter.toNat) :
    cnfLiteralNumericMapRun base limit hl eqCandidate nfCandidate cursor vm C key=vm key := by
  apply current_cnf_numeric_entries_run_frame
  intro entry he
  have hh := (current_cnf_literal_numeric_entries_bounds base limit hl eqCandidate nfCandidate cursor C hc entry he).1
  omega

theorem current_cnf_numeric_source_family_refines (base limit : Nat) (hl : 3≤limit)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List Int)) (hc : 0≤cursor.1.counter)
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base+cursor.1.counter.toNat) :
    cnfNumericSourceFamilyRun base limit hl eqCandidate nfCandidate cursor vm rows=
      (cnfFamilyExecute limit hl eqCandidate nfCandidate cursor (rows.map (cnfNumericPhysicalRow vm)),
       cnfFamilyNumericMapRun base limit hl eqCandidate nfCandidate cursor vm (rows.map (cnfNumericPhysicalRow vm))) := by
  induction rows generalizing cursor vm with
  | nil => rfl
  | cons C rest ih =>
    let physical := cnfNumericPhysicalRow vm C
    let next := cnfLiteralExecute limit hl eqCandidate nfCandidate cursor physical
    let updated := cnfLiteralNumericMapRun base limit hl eqCandidate nfCandidate cursor vm physical
    have hm := current_cnf_literal_execution_counter_mono limit hl eqCandidate nfCandidate cursor physical
    change cursor.1.counter≤next.1.counter at hm
    have hn : 0≤next.1.counter := le_trans hc hm
    have hrest : ∀ D∈rest,∀ lit∈D,lit.natAbs≤base+next.1.counter.toNat := by
      intro D hD lit hlit
      have hh := hb D (List.mem_cons_of_mem _ hD) lit hlit
      omega
    have hframe : rest.map (cnfNumericPhysicalRow updated)=rest.map (cnfNumericPhysicalRow vm) := by
      apply List.map_congr_left
      intro D hD
      apply current_cnf_numeric_physical_frame
      intro lit hlit
      exact current_cnf_literal_numeric_map_frame base limit hl eqCandidate nfCandidate cursor vm physical hc
        lit.natAbs (hb D (List.mem_cons_of_mem _ hD) lit hlit)
    rw [cnfNumericSourceFamilyRun,current_cnf_numeric_source_literal_refines base limit hl eqCandidate nfCandidate cursor vm C hc
      (hb C List.mem_cons_self)]
    change cnfNumericSourceFamilyRun base limit hl eqCandidate nfCandidate next updated rest=_
    rw [ih next updated hn hrest,hframe]
    simp only [List.map_cons,cnfFamilyExecute,current_cnf_family_numeric_map_recursion]
    rfl

def cnfNumericSourceOptionalFamilyRun (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List Int)) : (PesTaggedCallerState × PesNamedSparseState String) × (Nat → Option String) :=
  cnfNumericSourceFamilyRun base (cnfFamilyEffectiveLimit limit (rows.map (cnfNumericPhysicalRow vm)))
    (current_cnf_family_effective_limit_ge limit hl (rows.map (cnfNumericPhysicalRow vm)))
    cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate cursor vm rows

theorem current_cnf_numeric_source_optional_family_refines (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List Int)) (hc : 0≤cursor.1.counter)
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base+cursor.1.counter.toNat) :
    cnfNumericSourceOptionalFamilyRun base limit hl cursor vm rows=
      (cnfFamilyOptionalExecute limit hl cursor (rows.map (cnfNumericPhysicalRow vm)),
       cnfFamilyOptionalNumericMapRun base limit hl cursor vm (rows.map (cnfNumericPhysicalRow vm))) := by
  exact current_cnf_numeric_source_family_refines base _ _ _ _ cursor vm rows hc hb

theorem current_cnf_numeric_source_optional_none (base : Nat)
    (hl : ∀ bound,(none : Option Nat)=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String) (vm : Nat → Option String)
    (rows : List (List Int)) (hc : 0≤cursor.1.counter)
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base+cursor.1.counter.toNat) :
    cnfNumericSourceOptionalFamilyRun base none hl cursor vm rows=
      ((rows.map (cnfNumericPhysicalRow vm)).foldl
        (fun next C => cnfLiteralNfStep next C cnfFamilySourceNfCandidate) cursor,vm) := by
  rw [current_cnf_numeric_source_optional_family_refines base none hl cursor vm rows hc hb,
    current_cnf_family_optional_none,current_cnf_family_optional_numeric_map_none]

end CryptoQUBO
