module
public import CryptoQUBO.CurrentAffineMixedPrelude
public import CryptoQUBO.CurrentCnfResidualReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def CurrentAffineCnfOriginalRelation (hidden protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation) (before : List (Finset String × Bool))
    (vm : Nat → Option String) (rows : List (List Int)) (value : String → Bool) : Prop :=
  ∃ original : String → Bool,
    (∀ name,name∉hidden → original name=value name) ∧
    (∀ name,name∈protectedNames → original name=value name) ∧
    currentAffineRetainedTruth relations original ∧ currentAffineSystemTruth before original ∧
    ∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true

theorem current_affine_protected_mixed_cnf_truth {α β : Type} [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (groups : List (List String)) (referenced protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation) (before : List (Finset String × Bool))
    (retainedMaps : List MixedSourceMap)
    (hretained : ∀ value,(∀ map∈retainedMaps,MixedSourceSatisfied value map) ↔
      currentAffineRetainedTruth relations value)
    (vm : Nat → Option String) (rows : List (List Int))
    (hprotected : ∀ row∈rows,∀ lit∈row,(vm lit.natAbs).getD ""∈protectedNames)
    (value : String → Bool) :
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    let result := currentAffineSparseRun variableScore pivotScore hidden.toFinset (currentAffineSparseInit before)
    let maps := retainedMaps++currentAffineOpcodeMaps (currentAffineProjectedReturn order preferences result.2)
    ((∀ map∈maps,MixedSourceSatisfied value map) ∧
      (∀ row∈rows,cnfSignedTruth row (fun key => value ((vm key).getD ""))=true)) ↔
      CurrentAffineCnfOriginalRelation hidden protectedNames relations before vm rows value := by
  dsimp only
  rw [List.forall_mem_append,hretained value,(current_affine_opcode_maps_complete _ value).2]
  have projection := current_affine_protected_projector_complete variableScore pivotScore order
    preferences groups referenced protectedNames relations before value
  constructor
  · rintro ⟨⟨retained,projected⟩,cnf⟩
    obtain ⟨original,frame,protectedFrame,retainedOriginal,affine⟩ := projection.mp ⟨retained,projected⟩
    refine ⟨original,frame,protectedFrame,retainedOriginal,affine,?_⟩
    intro row member
    rw [current_cnf_signed_truth_frame (fun key => (vm key).getD "") row protectedNames
      original value (hprotected row member) protectedFrame]
    exact cnf row member
  · rintro ⟨original,frame,protectedFrame,retainedOriginal,affine,cnf⟩
    obtain ⟨retained,projected⟩ := projection.mpr ⟨original,frame,protectedFrame,retainedOriginal,affine⟩
    refine ⟨⟨retained,projected⟩,?_⟩
    intro row member
    rw [←current_cnf_signed_truth_frame (fun key => (vm key).getD "") row protectedNames
      original value (hprotected row member) protectedFrame]
    exact cnf row member

-- This transports all three caller conclusions, including its tagged witness.
theorem current_affine_cnf_original_full_return {N : Nat} (names : Fin N ↪o String)
    (used : List String) (vm : Nat → Option String) (maps : List MixedSourceMap)
    (rows : List (List Int)) (hidden protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation) (before : List (Finset String × Bool))
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata))
    (caller : CnfSourceResidualReturnCorrect names used vm maps rows result)
    (source : ∀ value,((∀ map∈maps,MixedSourceSatisfied value map) ∧
      (∀ row∈rows,cnfSignedTruth row (fun key => value ((vm key).getD ""))=true)) ↔
      CurrentAffineCnfOriginalRelation hidden protectedNames relations before vm rows value) :
    ∀ value : String → Bool,
      ((∃ x : String → Bool,(∀ name∈used,x name=value name) ∧
        pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0) ↔
        CurrentAffineCnfOriginalRelation hidden protectedNames relations before vm rows value) ∧
      (∀ x : String → Bool,0≤pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x) ∧
      (CurrentAffineCnfOriginalRelation hidden protectedNames relations before vm rows value →
        ∃ x : String → Bool,(∀ name∈used,x name=value name) ∧
          cnfPreludeTaggedConsistent result.2.2.2 x ∧
          pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0) := by
  intro value
  obtain ⟨zero,nonnegative,witness⟩ := caller value
  exact ⟨zero.trans (source value),nonnegative,fun original => witness ((source value).mpr original)⟩

theorem current_affine_protected_cnf_original_full_return {α β : Type}
    [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (groups : List (List String)) (referenced protectedNames : List String)
    (relations : List CurrentAffineRetainedRelation) (before : List (Finset String × Bool))
    (retainedMaps : List MixedSourceMap)
    (hretained : ∀ value,(∀ map∈retainedMaps,MixedSourceSatisfied value map) ↔
      currentAffineRetainedTruth relations value)
    {N : Nat} (names : Fin N ↪o String) (used : List String)
    (vm : Nat → Option String) (rows : List (List Int))
    (hprotected : ∀ row∈rows,∀ lit∈row,(vm lit.natAbs).getD ""∈protectedNames)
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata))
    (caller : CnfSourceResidualReturnCorrect names used vm
      (retainedMaps++currentAffineOpcodeMaps (currentAffineProjectedReturn order preferences
        (currentAffineSparseRun variableScore pivotScore
          (currentAffineRetainedHidden groups referenced protectedNames relations).toFinset
          (currentAffineSparseInit before)).2)) rows result) :
    let hidden := currentAffineRetainedHidden groups referenced protectedNames relations
    ∀ value : String → Bool,
      ((∃ x : String → Bool,(∀ name∈used,x name=value name) ∧
        pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0) ↔
        CurrentAffineCnfOriginalRelation hidden protectedNames relations before vm rows value) ∧
      (∀ x : String → Bool,0≤pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x) ∧
      (CurrentAffineCnfOriginalRelation hidden protectedNames relations before vm rows value →
        ∃ x : String → Bool,(∀ name∈used,x name=value name) ∧
          cnfPreludeTaggedConsistent result.2.2.2 x ∧
          pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0) := by
  exact current_affine_cnf_original_full_return names used vm _ rows _ protectedNames relations before
    result caller (current_affine_protected_mixed_cnf_truth variableScore pivotScore order preferences
      groups referenced protectedNames relations before retainedMaps hretained vm rows hprotected)

def CurrentAffineCnfOriginalReturnCorrect {N : Nat} (names : Fin N ↪o String)
    (used : List String) (vm : Nat → Option String) (rows : List (List Int))
    (hidden protectedNames : List String) (relations : List CurrentAffineRetainedRelation)
    (before : List (Finset String × Bool))
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata)) : Prop :=
  ∀ value : String → Bool,
    ((∃ x : String → Bool,(∀ name∈used,x name=value name) ∧
      pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0) ↔
      CurrentAffineCnfOriginalRelation hidden protectedNames relations before vm rows value) ∧
    (∀ x : String → Bool,0≤pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x) ∧
    (CurrentAffineCnfOriginalRelation hidden protectedNames relations before vm rows value →
      ∃ x : String → Bool,(∀ name∈used,x name=value name) ∧
        cnfPreludeTaggedConsistent result.2.2.2 x ∧
        pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0)

theorem current_affine_protected_cnf_derived_retained_full_return {α β : Type}
    [LinearOrder α] [LinearOrder β]
    (variableScore : List (Nat × (Finset String × Bool)) → String → α)
    (pivotScore : List (Nat × (Finset String × Bool)) → String →
      (Nat × (Finset String × Bool)) → β)
    (order : LinearOrder String) (preferences : Nat → Option String)
    (groups : List (List String)) (referenced protectedNames : List String)
    (retainedMaps : List MixedSourceMap) (before : List (Finset String × Bool))
    {N : Nat} (names : Fin N ↪o String) (used : List String)
    (vm : Nat → Option String) (rows : List (List Int))
    (hprotected : ∀ row∈rows,∀ lit∈row,(vm lit.natAbs).getD ""∈protectedNames)
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata))
    (caller : CnfSourceResidualReturnCorrect names used vm
      (retainedMaps++currentAffineOpcodeMaps (currentAffineProjectedReturn order preferences
        (currentAffineSparseRun variableScore pivotScore
          (currentAffineRetainedHidden groups referenced protectedNames
            (currentAffineMixedRetainedRelations retainedMaps)).toFinset
          (currentAffineSparseInit before)).2)) rows result) :
    CurrentAffineCnfOriginalReturnCorrect names used vm rows
      (currentAffineRetainedHidden groups referenced protectedNames
        (currentAffineMixedRetainedRelations retainedMaps)) protectedNames
      (currentAffineMixedRetainedRelations retainedMaps) before result := by
  exact current_affine_protected_cnf_original_full_return variableScore pivotScore order preferences
    groups referenced protectedNames (currentAffineMixedRetainedRelations retainedMaps) before
    retainedMaps (current_affine_mixed_retained_relations_truth retainedMaps) names used vm rows
    hprotected result caller

end CryptoQUBO
