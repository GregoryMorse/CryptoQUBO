module
public import CryptoQUBO.CurrentCnfNussleinSourceInitial
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_normalized_initial_inputs (raw : List (List Int))
    (keys : List (Finset Int)) (hp : keys.Perm (cnfNormalizationKeys raw))
    (enumerate : Finset Int → List Int) (hr : ∀ key∈keys,(enumerate key).toFinset=key)
    (vm : Nat → Option String) (hi : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    ∀ row∈cnfNormalizeWithKeys keys enumerate,∀ lit∈row,∃ name,vm lit.natAbs=some name := by
  intro row hm lit hl
  obtain ⟨original,ho,hlit⟩ := current_cnf_normalize_with_keys_literal raw keys hp enumerate hr row hm lit hl
  exact hi original ho lit hlit

theorem current_cnf_nusslein_normalized_initial_nonzero (raw : List (List Int))
    (keys : List (Finset Int)) (hp : keys.Perm (cnfNormalizationKeys raw))
    (enumerate : Finset Int → List Int) (hr : ∀ key∈keys,(enumerate key).toFinset=key)
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0) :
    ∀ row∈cnfNormalizeWithKeys keys enumerate,∀ lit∈row,lit≠0 := by
  intro row hm lit hl
  obtain ⟨original,ho,hlit⟩ := current_cnf_normalize_with_keys_literal raw keys hp enumerate hr row hm lit hl
  exact hn original ho lit hlit

theorem current_cnf_nusslein_normalized_initial_valid (raw : List (List Int))
    (keys : List (Finset Int)) (hp : keys.Perm (cnfNormalizationKeys raw))
    (enumerate : Finset Int → List Int) (hr : ∀ key∈keys,(enumerate key).toFinset=key)
    (variableKeys : List Nat) (used : List String) (vm : Nat → Option String)
    (hv : ∀ key name,vm key=some name → name∈used)
    (hi : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name) :
    cnfNussleinLongRowsValid (cnfCallerSourceBase (cnfNormalizeWithKeys keys enumerate) variableKeys)
      (cnfNussleinSourceInitial used vm) ((cnfNormalizeWithKeys keys enumerate).map (List.map cnfNussleinNumericLiteral)) :=
  current_cnf_nusslein_source_initial_rows _ variableKeys used vm hv
    (current_cnf_nusslein_normalized_initial_inputs raw keys hp enumerate hr vm hi)

end CryptoQUBO
