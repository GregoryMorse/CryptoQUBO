module
public import CryptoQUBO.CurrentCnfPreludeNumericMap
public import CryptoQUBO.CurrentCnfPreludeTaggedFrame
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_incoming_source_assembly
    (base : Nat) (initial : CnfNussleinLongState) (rows : List (List Int))
    (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial (rows.map (List.map cnfNussleinNumericLiteral)))
    (hc : cnfSparseCanonical initial.2.2.2.2.entries)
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
    (ht : cnfPreludeTaggedReserved initial.2.1 oldTagged) (original : String → Bool)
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
    (∀ x : String → Bool,(∀ name∈initial.2.1,x name=original name) →
      minimum≤pesNamedFiniteEnergy names returned.2.2.2 x) ∧
    (∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names returned.2.2.2 x=minimum ∧
      cnfNussleinLongMetadataConsistent returned.2.2.1 x ∧ cnfPreludeTaggedConsistent oldTagged x) := by
  intro result rawTerminal terminalRows normalizeGroup groups names accumulated returned minimum
    hnormal hgroup hdomain hdict
  have hcanonical := current_cnf_nusslein_long_phase_canonical base (rows.map (List.map cnfNussleinNumericLiteral)) initial hc
  have he : returned=cnfNussleinReturnedState accumulated :=
    current_cnf_nusslein_source_final_returned variableKeys result.1 hcanonical terminalRows normalizeGroup dictionaryKeys hk hdict
  have hperm := current_cnf_nusslein_phase_actual_domain_perm base (rows.map (List.map cnfNussleinNumericLiteral)) initial initialKeys variableKeys hw hkeys hdi hda hdomain
  have hbound := current_cnf_nusslein_final_source_base_bounds base (rows.map (List.map cnfNussleinNumericLiteral)) terminalRows initial initialKeys variableKeys hkeys hperm
  have hmin := current_cnf_nusslein_double_normalized_same_enumerator_minimum base variableKeys rows initial hw hv hs hi hn
    normalKeys enumerate groupKeys original hm hnormal (fun key _ => hr key) (fun key _ => hd key) hgroup
  refine ⟨he,hperm,hbound,?_,?_⟩
  · simpa only [he,cnfNussleinReturnedState] using hmin.1
  · obtain ⟨x,hx,hE,hmX⟩ := hmin.2
    refine ⟨x,hx,?_,?_,current_cnf_prelude_tagged_consistency_frame initial.2.1 oldTagged ht x original hx hmT⟩
    · simpa only [he,cnfNussleinReturnedState] using hE
    · simpa only [he,cnfNussleinReturnedState] using hmX

end CryptoQUBO
