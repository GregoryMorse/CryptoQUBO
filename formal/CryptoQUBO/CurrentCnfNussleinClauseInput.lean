module
public import CryptoQUBO.CurrentCnfNussleinAllocatedHelper
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinRowLiteral (row : List Int) (i : Fin 3) : Int :=
  (row[i.val]?).getD 0

def cnfNussleinRowKind (row : List Int) : Fin 8 :=
  (cnfCommonSourceKind (cnfNussleinRowLiteral row 0) (cnfNussleinRowLiteral row 1)
    (cnfNussleinRowLiteral row 2)).getD 0

def cnfNussleinRowName (vm : Nat → Option String) (row : List Int) (i : Fin 3) : String :=
  (vm (cnfNussleinRowLiteral row i).natAbs).getD ""

theorem current_cnf_nusslein_row_literal_member (row : List Int) (hl : row.length=3) (i : Fin 3) :
    cnfNussleinRowLiteral row i∈row := by
  obtain ⟨a,b,c,rfl⟩ := List.length_eq_three.mp hl
  fin_cases i <;> simp [cnfNussleinRowLiteral]

theorem current_cnf_nusslein_row_kind_spec (row : List Int) (hl : row.length=3)
    (hn : ∀ lit∈row,lit≠0) :
    cnfCommonSourceKind (cnfNussleinRowLiteral row 0) (cnfNussleinRowLiteral row 1)
      (cnfNussleinRowLiteral row 2)=some (cnfNussleinRowKind row) := by
  have h := (current_cnf_common_source_kind_exists (cnfNussleinRowLiteral row 0)
    (cnfNussleinRowLiteral row 1) (cnfNussleinRowLiteral row 2)).mpr
    ⟨hn _ (current_cnf_nusslein_row_literal_member row hl 0),
     hn _ (current_cnf_nusslein_row_literal_member row hl 1),
     hn _ (current_cnf_nusslein_row_literal_member row hl 2)⟩
  obtain ⟨kind,hk⟩ := h
  simp only [cnfNussleinRowKind,hk,Option.getD_some]

theorem current_cnf_nusslein_row_truth (row : List Int) (hl : row.length=3)
    (hn : ∀ lit∈row,lit≠0) (vm : Nat → Option String) (x : String → Bool) :
    cnfCommonAuxTruth (cnfNussleinRowKind row) (x (cnfNussleinRowName vm row 0))
      (x (cnfNussleinRowName vm row 1)) (x (cnfNussleinRowName vm row 2))=
        cnfSignedTruth row (fun v => x ((vm v).getD "")) := by
  have h := current_cnf_nusslein_row_kind_spec row hl hn
  obtain ⟨a,b,c,rfl⟩ := List.length_eq_three.mp hl
  simpa [cnfNussleinRowName,cnfNussleinRowLiteral] using
    current_cnf_common_source_kind_signed_truth a b c _ h (fun v => x ((vm v).getD ""))

theorem current_cnf_nusslein_row_inputs_reserved (row : List Int) (hl : row.length=3)
    (vm : Nat → Option String) (used : List String)
    (hv : ∀ key name,vm key=some name → name∈used)
    (hinput : ∀ lit∈row,∃ name,vm lit.natAbs=some name) (i : Fin 3) :
    cnfNussleinRowName vm row i∈used := by
  obtain ⟨name,he⟩ := hinput _ (current_cnf_nusslein_row_literal_member row hl i)
  simpa only [cnfNussleinRowName,he,Option.getD_some] using hv _ name he

def cnfNussleinDictionaryHelper (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (rows : List (List Int)) (initial : PesNamedSparseState String) :
    Nat × (Nat → Option String) × (String → Option (List String × Nat × Nat)) × PesNamedSparseState String :=
  cnfNussleinHelperResult base start used vm metadata (fun j : Fin rows.length => cnfNussleinRowKind (rows.get j))
    (fun j => cnfNussleinRowName vm (rows.get j) 0) (fun j => cnfNussleinRowName vm (rows.get j) 1)
    (fun j => cnfNussleinRowName vm (rows.get j) 2) initial

theorem current_cnf_nusslein_dictionary_helper_zero_set (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option (List String × Nat × Nat)) (rows : List (List Int))
    (hl : ∀ row∈rows,row.length=3) (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (hinput : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used) (original : String → Bool) :
    let names := cnfCommonTraceNames used start rows.length
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinDictionaryHelper base start used vm metadata rows initial).2.2.2 x=
        pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈rows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  have hr := fun j (i : Fin 3) => current_cnf_nusslein_row_inputs_reserved (rows.get j)
    (hl _ (List.get_mem _ j)) vm used hv (hinput _ (List.get_mem _ j)) i
  have h := current_cnf_nusslein_helper_projected_zero base start used vm metadata
    (fun j : Fin rows.length => cnfNussleinRowKind (rows.get j))
    (fun j => cnfNussleinRowName vm (rows.get j) 0) (fun j => cnfNussleinRowName vm (rows.get j) 1)
    (fun j => cnfNussleinRowName vm (rows.get j) 2) (fun j => hr j 0) (fun j => hr j 1)
    (fun j => hr j 2) initial hs original
  apply h.trans
  constructor
  · intro ht row hm
    obtain ⟨j,rfl⟩ := List.mem_iff_get.mp hm
    rw [←current_cnf_nusslein_row_truth _ (hl _ (List.get_mem _ j)) (hn _ (List.get_mem _ j)) vm original]
    exact ht j
  · intro ht j
    rw [current_cnf_nusslein_row_truth _ (hl _ (List.get_mem _ j)) (hn _ (List.get_mem _ j)) vm original]
    exact ht _ (List.get_mem _ j)

end CryptoQUBO
