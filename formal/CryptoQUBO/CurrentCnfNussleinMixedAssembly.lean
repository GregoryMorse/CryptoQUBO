module
public import CryptoQUBO.CurrentCnfFunctionMetadataInvariant
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_mixed_source_assembly
    (base : Nat) (initial : CnfNussleinLongState) (rows : List (List Int))
    (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial (rows.map (List.map cnfNussleinNumericLiteral)))
    (hc : cnfSparseCanonical initial.2.2.2.2.entries)
    (hfn : cnfOnlyFunctionMetadata initial.2.2.2.1)
    (hs : (rows.map List.toFinset).Nodup) (hi : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (initialKeys variableKeys : List Nat)
    (hkeys : ∀ key,initial.2.2.1 key≠none ↔ key∈initialKeys)
    (hdi : initialKeys.Nodup) (hda : variableKeys.Nodup)
    (normalKeys : List (Finset Int)) (enumerate : Finset Int → List Int)
    (hr : ∀ key,(enumerate key).toFinset=key) (hd : ∀ key,(enumerate key).Nodup)
    (groupKeys : List (List Int) → List (Finset Int))
    (dictionaryKeys : List (String × String)) (hk : dictionaryKeys.Nodup)
    (oldTagged : String → Option PesTaggedMetadata)
    (ht : cnfPreludeTaggedReserved initial.2.1 oldTagged)
    (hz : ∀ name value,oldTagged name=some value → initial.2.2.2.1 name=none) (original : String → Bool)
    (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original)
    (hmT : cnfPreludeTaggedConsistent oldTagged original) :
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
    let rawTerminal := result.2.map (List.map cnfNussleinSignedLiteral)
    let terminalRows := cnfNormalizeWithKeys normalKeys enumerate
    let normalizeGroup := fun group => cnfNormalizeWithKeys (groupKeys group) enumerate
    let groups := cnfNussleinFinderGroups terminalRows normalizeGroup
    let names := cnfCommonTraceNames result.1.2.1 0 (groups.map List.length).sum
    let accumulated := cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1 result.1.2.2.2.1
      terminalRows normalizeGroup result.1.2.2.2.2
    let returned := cnfNussleinReturnedState
      (cnfNussleinSourceFinal variableKeys result.1 terminalRows normalizeGroup dictionaryKeys)
    let minimum := pesNamedFiniteEnergy names initial.2.2.2.2 original+
      cnfSignedViolationCost rows (fun key => original ((initial.2.2.1 key).getD ""))
    normalKeys.Perm (cnfNormalizationKeys rawTerminal) →
    (∀ g∈cnfCommonFilteredFind terminalRows (fun _ => false),(groupKeys g.2).Perm (cnfNormalizationKeys g.2)) →
    (∀ key,result.1.2.2.1 key≠none ↔ key∈variableKeys) →
    (∀ key,key∈dictionaryKeys ↔ (cnfNussleinFilteredCaller variableKeys result.1.2.1 result.1.2.2.1
      (fun _ => none) terminalRows normalizeGroup cnfNussleinEmptyStore).2.2.2.2.entries key≠none) →
    returned=cnfNussleinReturnedState accumulated ∧
    variableKeys.Perm (cnfNussleinFinalNumericDomain base initial.1 result.1.1 initialKeys) ∧
    (∀ key,result.1.2.2.1 key≠none → key≤cnfCallerSourceBase terminalRows variableKeys) ∧
    (∀ name value,oldTagged name=some value → cnfMixedMetadata oldTagged returned.2.2.1 name=some value) ∧
    (∀ x : String → Bool,(∀ name∈initial.2.1,x name=original name) →
      minimum≤pesNamedFiniteEnergy names returned.2.2.2 x) ∧
    (∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names returned.2.2.2 x=minimum ∧
      cnfPreludeTaggedConsistent (cnfMixedMetadata oldTagged returned.2.2.1) x) := by
  intro result rawTerminal terminalRows normalizeGroup groups names accumulated returned minimum
    hnormal hgroup hdomain hdict
  have h := current_cnf_nusslein_incoming_source_assembly base initial rows hw hv hc hs hi hn
    initialKeys variableKeys hkeys hdi hda normalKeys enumerate hr hd groupKeys dictionaryKeys hk
    oldTagged ht original hm hmT hnormal hgroup hdomain hdict
  obtain ⟨he,hperm,hbound,hlower,x,hx,hE,hmNew,hmOld⟩ := h
  have hfun : cnfOnlyFunctionMetadata returned.2.2.1 :=
    current_cnf_only_function_source_final variableKeys result.1 terminalRows normalizeGroup dictionaryKeys
      (current_cnf_only_function_long_phase base (rows.map (List.map cnfNussleinNumericLiteral)) initial hfn)
  have hphase := current_cnf_nusslein_long_phase_invariants base
    (rows.map (List.map cnfNussleinNumericLiteral)) initial hw hv
  have hold : ∀ name value,oldTagged name=some value → cnfMixedMetadata oldTagged returned.2.2.1 name=some value := by
    intro name value hvOld
    have hn := (ht name value hvOld).1
    have hnF := hphase.2.1 name hn
    have hmF := hphase.2.2.2.2.1 name hn
    have hfinal := current_cnf_function_source_final_reserved_frame variableKeys result.1
      terminalRows normalizeGroup dictionaryKeys name hnF
    have hnone : returned.2.2.1 name=none := hfinal.trans (hmF.trans (hz name value hvOld))
    exact (current_cnf_mixed_metadata_frame oldTagged returned.2.2.1 name hnone).trans hvOld
  exact ⟨he,hperm,hbound,hold,hlower,x,hx,hE,
    current_cnf_mixed_metadata_consistent oldTagged returned.2.2.1 hfun x hmOld hmNew⟩

end CryptoQUBO
