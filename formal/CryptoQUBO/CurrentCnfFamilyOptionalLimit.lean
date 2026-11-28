module
public import CryptoQUBO.CurrentMixedSourceCnfFamily
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFamilyNoSplitBound (rows : List (List (Bool × String))) : Nat :=
  3+(rows.map List.length).sum

def cnfFamilyEffectiveLimit (limit : Option Nat) (rows : List (List (Bool × String))) : Nat :=
  limit.getD (cnfFamilyNoSplitBound rows)

theorem current_cnf_family_no_split_bound (rows : List (List (Bool × String))) :
    3≤cnfFamilyNoSplitBound rows ∧ ∀ C∈rows,C.length≤cnfFamilyNoSplitBound rows := by
  have hs : ∀ C∈rows,C.length≤(rows.map List.length).sum := by
    induction rows with
    | nil => simp
    | cons row rest ih =>
      intro C hC
      rcases List.mem_cons.mp hC with he | hm
      · subst C; simp only [List.map_cons,List.sum_cons]; omega
      · have hh := ih C hm
        simp only [List.map_cons,List.sum_cons]; omega
  constructor
  · unfold cnfFamilyNoSplitBound; omega
  · intro C hC
    have hh := hs C hC
    unfold cnfFamilyNoSplitBound; omega

theorem current_cnf_family_effective_limit_ge (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (rows : List (List (Bool × String))) :
    3≤cnfFamilyEffectiveLimit limit rows := by
  cases limit with
  | none => exact (current_cnf_family_no_split_bound rows).1
  | some bound => exact hl bound rfl

def cnfFamilyOptionalExecute (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (rows : List (List (Bool × String))) : PesTaggedCallerState × PesNamedSparseState String :=
  cnfFamilyExecute (cnfFamilyEffectiveLimit limit rows)
    (current_cnf_family_effective_limit_ge limit hl rows)
    cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate cursor rows

theorem current_cnf_family_execute_no_split (bound : Nat) (hb : 3≤bound)
    (eqCandidate : Int → String)
    (nfCandidate : (n : Nat) → Int → Fin (cnfSourceAuxWidth n) → String)
    (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (rows : List (List (Bool × String))) (hrows : ∀ C∈rows,C.length≤bound) :
    cnfFamilyExecute bound hb eqCandidate nfCandidate cursor rows=
      rows.foldl (fun next C => cnfLiteralNfStep next C nfCandidate) cursor := by
  induction rows generalizing cursor with
  | nil => rfl
  | cons C rest ih =>
    have hC := hrows C (List.mem_cons_self)
    have hr : ∀ D∈rest,D.length≤bound := fun D hm => hrows D (List.mem_cons_of_mem _ hm)
    simp only [cnfFamilyExecute,List.foldl_cons]
    rw [cnfLiteralExecute,if_neg (by omega)]
    exact ih _ hr

theorem current_cnf_family_optional_none
    (hl : ∀ bound,(none : Option Nat)=some bound → 3≤bound)
    (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (rows : List (List (Bool × String))) :
    cnfFamilyOptionalExecute none hl cursor rows=
      rows.foldl (fun next C => cnfLiteralNfStep next C cnfFamilySourceNfCandidate) cursor := by
  exact current_cnf_family_execute_no_split _ _ _ _ cursor rows
    (current_cnf_family_no_split_bound rows).2

theorem current_cnf_family_optional_some (bound : Nat) (hb : 3≤bound)
    (hl : ∀ b,(some bound : Option Nat)=some b → 3≤b)
    (cursor : PesTaggedCallerState × PesNamedSparseState String)
    (rows : List (List (Bool × String))) :
    cnfFamilyOptionalExecute (some bound) hl cursor rows=
      cnfFamilyExecute bound hb cnfPreludeSourceEqualityCandidate cnfFamilySourceNfCandidate cursor rows := rfl

end CryptoQUBO
