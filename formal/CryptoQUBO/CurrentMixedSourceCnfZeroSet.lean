module
public import CryptoQUBO.CurrentMixedSourceCnfLower
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_mixed_source_cnf_source_zero_set
    (base : Nat) (used : List String) (vm : Nat → Option String)
    (limit : Option Nat) (maps : List MixedSourceMap)
    (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (hb : ∀ key name,vm key=some name → key≤base)
    (hvm : ∀ key name,vm key=some name → name∈used)
    (rows : List (List Int))
    (hrows : ∀ row∈rows.map (List.map cnfNussleinNumericLiteral),∀ lit∈row,
      lit.2≤base ∧ ∃ name,vm lit.2=some name ∧ name∈used)
    (hs : (rows.map List.toFinset).Nodup) (hi : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (variableKeys : List Nat) (hda : variableKeys.Nodup)
    (normalKeys : List (Finset Int)) (enumerate : Finset Int → List Int)
    (hr : ∀ key,(enumerate key).toFinset=key) (hd : ∀ key,(enumerate key).Nodup)
    (groupKeys : List (List Int) → List (Finset Int))
    (dictionaryKeys : List (String × String)) (hk : dictionaryKeys.Nodup)
    :
    let state := cnfPreludeEmptyState used
    let afterPrelude := mixedPreludeCallerRun state operations
    let initial := mixedPreludeIncomingState base state vm operations cnfNussleinEmptyStore
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
    let rawTerminal := result.2.map (List.map cnfNussleinSignedLiteral)
    let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
    let normalizeGroup := fun group => cnfNormalizeWithKeys (groupKeys group) enumerate
    let groups := cnfNussleinFinderGroups terminalRows normalizeGroup
    let names := cnfCommonTraceNames result.1.2.1 0 (groups.map List.length).sum
    let returned := cnfNussleinReturnedState
      (cnfNussleinSourceFinal variableKeys result.1 terminalRows normalizeGroup dictionaryKeys)
    normalKeys.Perm (cnfNormalizationKeys rawTerminal) →
    (∀ g∈cnfCommonFilteredFind terminalRows (fun _ => false),(groupKeys g.2).Perm (cnfNormalizationKeys g.2)) →
    (∀ key,result.1.2.2.1 key≠none ↔ key∈variableKeys) →
    (∀ key,key∈dictionaryKeys ↔ (cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1
      (fun _ => none) terminalRows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key≠none) →
    ∀ original : String → Bool,
      ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
          pesNamedFiniteEnergy names returned.2.2.2 x=0) ↔
        (∀ map∈maps,MixedSourceSatisfied original map) ∧
          (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) ∧
      (((∀ map∈maps,MixedSourceSatisfied original map) ∧
          (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) →
        ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
          pesNamedFiniteEnergy names returned.2.2.2 x=0 ∧
          cnfPreludeTaggedConsistent (cnfMixedMetadata afterPrelude.dictionary.values returned.2.2.1) x) ∧
      (∀ x : String → Bool,(∀ name∈used,x name=original name) →
        0≤pesNamedFiniteEnergy names returned.2.2.2 x) := by
  intro state afterPrelude initial result rawTerminal terminalRows normalizeGroup groups names returned
    hnormal hgroup hdomain hdict original
  have hw := current_mixed_source_empty_incoming_well_formed base used vm limit maps operations he hinputs hproviders hb hvm
  have hv := current_mixed_prelude_incoming_rows_valid base state vm operations cnfNussleinEmptyStore _ hrows
  have hcover : ∀ name∈afterPrelude.used,∃ i,names i=name :=
    current_cnf_prelude_phase_inventory_covers base initial _ hw hv _ _
  have hpre : ∀ x : String → Bool,0≤pesNamedFiniteEnergy names initial.2.2.2.2 x := by
    intro x
    have hl := current_mixed_source_lower names limit state used maps operations he
      (current_cnf_prelude_empty_ready used) hinputs hproviders hcover cnfNussleinEmptyStore x
    simpa [initial,mixedPreludeIncomingState,cnfNussleinEmptyStore,pesNamedFiniteEnergy] using hl
  have hcost := current_cnf_prelude_clause_cost_nonnegative rows (fun key => original ((vm key).getD ""))
  have hbound := current_mixed_source_cnf_source_energy_bound base used vm limit maps operations he hinputs hproviders hb hvm
    rows hrows hs hi hn variableKeys hda normalKeys enumerate hr hd groupKeys dictionaryKeys hk
    hnormal hgroup hdomain hdict original
  change ∀ x : String → Bool,(∀ name∈used,x name=original name) →
    pesNamedFiniteEnergy names initial.2.2.2.2 x+
      cnfSignedViolationCost rows (fun key => original ((vm key).getD ""))≤
        pesNamedFiniteEnergy names returned.2.2.2 x at hbound
  have hreverse : ∀ x : String → Bool,(∀ name∈used,x name=original name) →
      pesNamedFiniteEnergy names returned.2.2.2 x=0 →
      (∀ map∈maps,MixedSourceSatisfied original map) ∧
        (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true) := by
    intro x hx hz
    have hl := hbound x hx
    have hp := hpre x
    have hp0 : pesNamedFiniteEnergy names initial.2.2.2.2 x=0 := by omega
    have hc0 : cnfSignedViolationCost rows (fun key => original ((vm key).getD ""))=0 := by omega
    have hzpre : pesNamedFiniteEnergy names (mixedPreludeSparseRun state operations cnfNussleinEmptyStore) x=
        pesNamedFiniteEnergy names cnfNussleinEmptyStore x := by
      simpa [initial,mixedPreludeIncomingState,cnfNussleinEmptyStore,pesNamedFiniteEnergy] using hp0
    have hsound := current_mixed_source_zero_sound names limit state used maps operations he
      (current_cnf_prelude_empty_ready used) hinputs hproviders hcover cnfNussleinEmptyStore x hzpre
    refine ⟨?_,(current_cnf_prelude_clause_cost_zero rows _).mp hc0⟩
    intro map hm
    exact (current_mixed_source_satisfied_frame map x original (fun name hn => hx name (hinputs map hm name hn))).mp (hsound map hm)

  have hforward : ((∀ map∈maps,MixedSourceSatisfied original map) ∧
      (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) →
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        pesNamedFiniteEnergy names returned.2.2.2 x=0 ∧
        cnfPreludeTaggedConsistent (cnfMixedMetadata afterPrelude.dictionary.values returned.2.2.1) x := by
    intro ho
    have hc0 := (current_cnf_prelude_clause_cost_zero rows _).mpr ho.2
    obtain ⟨middle,final,_,_,_,hfix,henergy,hmixed,_,_⟩ :=
      current_mixed_source_cnf_source_attainment base used vm limit maps operations he hinputs hproviders hb hvm
        rows hrows hs hi hn variableKeys hda normalKeys enumerate hr hd groupKeys dictionaryKeys hk
        original ho.1 hnormal hgroup hdomain hdict
    exact ⟨final,hfix,henergy.trans hc0,hmixed⟩
  refine ⟨⟨?_,?_⟩,hforward,?_⟩
  · rintro ⟨x,hx,hz⟩
    exact hreverse x hx hz
  · intro ho
    obtain ⟨x,hx,hz,_⟩ := hforward ho
    exact ⟨x,hx,hz⟩
  · intro x hx
    have hl := hbound x hx
    have hp := hpre x
    omega

end CryptoQUBO
