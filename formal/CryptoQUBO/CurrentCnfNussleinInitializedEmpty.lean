module
public import CryptoQUBO.CurrentCnfNussleinInitializedAssembly
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_empty_filtered_caller (variableKeys : List Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option (List String × Nat × Nat))
    (store : PesNamedSparseState String) (normalizeGroup : List (List Int) → List (List Int)) :
    cnfNussleinFilteredCaller variableKeys used vm metadata [] normalizeGroup store=(0,used,vm,metadata,store) := by
  rfl

theorem current_cnf_normalized_empty_iff (raw : List (List Int)) (keys : List (Finset Int))
    (hp : keys.Perm (cnfNormalizationKeys raw)) (enumerate : Finset Int → List Int) :
    cnfNormalizeWithKeys keys enumerate=[] ↔ raw=[] := by
  simp only [cnfNormalizeWithKeys,List.map_eq_nil_iff]
  constructor
  · intro he
    have hn : cnfNormalizationKeys raw=[] := (he ▸ hp).symm.eq_nil
    simpa [cnfNormalizationKeys] using hn
  · intro he
    subst raw
    exact hp.eq_nil

theorem current_cnf_nusslein_initialized_terminal_empty_iff (rows : List (List Int))
    (initialKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (normalKeys : List (Finset Int)) (enumerate : Finset Int → List Int) :
    let result := cnfNussleinLongPhase (cnfCallerSourceBase rows initialKeys)
      (rows.map (List.map cnfNussleinNumericLiteral)) (cnfNussleinSourceInitial used vm)
    let rawTerminal := result.2.map (List.map cnfNussleinSignedLiteral)
    normalKeys.Perm (cnfNormalizationKeys rawTerminal) →
    (cnfNormalizeWithKeys normalKeys enumerate=[] ↔ rows=[]) := by
  intro result rawTerminal hp
  rw [current_cnf_normalized_empty_iff rawTerminal normalKeys hp enumerate]
  change result.2.map (List.map cnfNussleinSignedLiteral)=[] ↔ rows=[]
  rw [List.map_eq_nil_iff,current_cnf_nusslein_long_phase_empty_iff]
  simp only [List.map_eq_nil_iff]

theorem current_cnf_nusslein_initialized_skip_final (rows : List (List Int))
    (initialKeys variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (normalKeys : List (Finset Int)) (enumerate : Finset Int → List Int)
    (normalizeGroup : List (List Int) → List (List Int)) :
    let result := cnfNussleinLongPhase (cnfCallerSourceBase rows initialKeys)
      (rows.map (List.map cnfNussleinNumericLiteral)) (cnfNussleinSourceInitial used vm)
    let rawTerminal := result.2.map (List.map cnfNussleinSignedLiteral)
    let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
    normalKeys.Perm (cnfNormalizationKeys rawTerminal) → terminalRows=[] →
    cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1 result.1.2.2.2.1
      terminalRows normalizeGroup result.1.2.2.2.2=result.1 := by
  intro result rawTerminal terminalRows hp he
  have hrows := (current_cnf_nusslein_initialized_terminal_empty_iff rows initialKeys used vm normalKeys enumerate hp).mp he
  subst rows
  rw [he]
  exact current_cnf_nusslein_empty_filtered_caller variableKeys used vm (fun _ => none) cnfNussleinEmptyStore normalizeGroup

end CryptoQUBO
