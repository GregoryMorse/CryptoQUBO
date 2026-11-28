module
public import CryptoQUBO.CurrentCnfPreludeSourceTrace
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfPreludeSourceFamilyOperations (limit : Option Nat) (state : PesTaggedCallerState) :
    List (List (Bool × String)) → Option (List PesLiteralCallerOperation)
  | [] => some []
  | C::rows => (cnfPreludeSourceRowOperations limit C.length state C).bind (fun first =>
      (cnfPreludeSourceFamilyOperations limit (pesLiteralCallerRun state first) rows).map (fun rest => first++rest))

def cnfPreludeSourceRows (maps : List (Bool × List String × String)) : List (List (Bool × String)) :=
  maps.map (fun m => cnfPreludeSourceRow m.1 m.2.1 m.2.2)

theorem current_cnf_prelude_source_family_total (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (state : PesTaggedCallerState)
    (rows : List (List (Bool × String))) :
    ∃ operations,cnfPreludeSourceFamilyOperations limit state rows=some operations := by
  induction rows generalizing state with
  | nil => exact ⟨[],rfl⟩
  | cons C rows ih =>
    have ht : ∃ first,cnfPreludeSourceRowOperations limit C.length state C=some first := by
      cases limit with
      | none => exact ⟨_,current_cnf_prelude_source_none C.length state C⟩
      | some bound => exact current_cnf_prelude_source_total bound C.length (hl bound rfl) state C (le_refl _)
    obtain ⟨first,hf⟩ := ht
    obtain ⟨rest,hr⟩ := ih (pesLiteralCallerRun state first)
    exact ⟨first++rest,by simp only [cnfPreludeSourceFamilyOperations,hf,Option.bind_some,hr,Option.map_some]⟩

theorem current_cnf_prelude_source_family_trace (limit : Option Nat) (bound : Nat)
    (state : PesTaggedCallerState) (rows : List (List (Bool × String)))
    (operations : List PesLiteralCallerOperation)
    (hl : limit=some bound ∨ (limit=none ∧ ∀ C∈rows,C.length≤bound))
    (h : cnfPreludeSourceFamilyOperations limit state rows=some operations) :
    PesLiteralParityFamilyTrace bound cnfPreludeSourceEqualityCandidate cnfPreludeSourceNfCandidate state rows operations := by
  induction rows generalizing state operations with
  | nil =>
    simp only [cnfPreludeSourceFamilyOperations,Option.some.injEq] at h
    subst operations
    exact .nil state
  | cons C rows ih =>
    simp only [cnfPreludeSourceFamilyOperations] at h
    obtain ⟨first,hf,hrest⟩ := Option.bind_eq_some_iff.mp h
    obtain ⟨rest,hr,he⟩ := Option.map_eq_some_iff.mp hrest
    have hh : PesLiteralParityTrace bound cnfPreludeSourceEqualityCandidate cnfPreludeSourceNfCandidate state C first := by
      rcases hl with he | ⟨he,hb⟩
      · subst limit
        exact current_cnf_prelude_source_trace bound C.length state C first hf
      · subst limit
        simp only [current_cnf_prelude_source_none,Option.some.injEq] at hf
        subst first
        exact .stop state C (hb C (List.mem_cons_self))
    have ht : limit=some bound ∨ (limit=none ∧ ∀ C∈rows,C.length≤bound) := by
      rcases hl with he | ⟨he,hb⟩
      · exact Or.inl he
      · exact Or.inr ⟨he,fun C hm => hb C (List.mem_cons_of_mem _ hm)⟩
    subst operations
    exact .cons state C rows first rest hh (ih _ _ ht hr)

theorem current_cnf_prelude_source_rows_positive (maps : List (Bool × List String × String)) :
    ∀ C∈cnfPreludeSourceRows maps,1≤C.length := by
  intro C hC
  obtain ⟨m,_,rfl⟩ := List.mem_map.mp hC
  rw [current_cnf_prelude_source_row_length]
  omega

theorem current_cnf_prelude_source_rows_bound (rows : List (List (Bool × String))) :
    ∀ C∈rows,C.length≤(rows.map List.length).sum := by
  induction rows with
  | nil => simp
  | cons C rows ih =>
    intro row hr
    rcases List.mem_cons.mp hr with rfl | hr
    · simp only [List.map_cons,List.sum_cons];omega
    · have h := ih row hr
      simp only [List.map_cons,List.sum_cons];omega

theorem current_cnf_prelude_source_family_actual_trace (limit : Option Nat)
    (state : PesTaggedCallerState) (rows : List (List (Bool × String)))
    (operations : List PesLiteralCallerOperation)
    (h : cnfPreludeSourceFamilyOperations limit state rows=some operations) :
    PesLiteralParityFamilyTrace (limit.getD (rows.map List.length).sum)
      cnfPreludeSourceEqualityCandidate cnfPreludeSourceNfCandidate state rows operations := by
  apply current_cnf_prelude_source_family_trace limit _ state rows operations _ h
  cases limit with
  | none => exact Or.inr ⟨rfl,current_cnf_prelude_source_rows_bound rows⟩
  | some bound => exact Or.inl rfl

end CryptoQUBO
