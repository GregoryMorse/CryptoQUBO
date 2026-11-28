module
public import CryptoQUBO.CurrentCnfPythonBucketScanProgram
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Both normalization calls and the fallback's nested break/else and kept loops
-- execute their typed source programs. No resulting group/provider is supplied.
def currentCnfPythonFinderSourceGroups (orders : Nat → LinearOrder Int)
    (first second : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int)) :
    Option (List (List (List Int))) := do
  let callerRows ← currentCnfPythonNormExprEval orders first (.integerClauses raw)
    currentCnfPythonNormalizerSourceProgram
  match callerRows with
  | .frozenList objects => do
      let finderRows ← currentCnfPythonNormExprEval orders second (.frozenList objects)
        currentCnfPythonNormalizerSourceProgram
      match finderRows with
      | .frozenList normalized =>
          pure ((currentCnfPythonFinderProgram formmaps
            (currentCnfPythonBucketBuildProgram normalized [])).1.map (List.map CnfPythonFrozenClause.iteration))
      | _ => none
  | _ => none


theorem current_cnf_python_finder_source_groups (orders : Nat → LinearOrder Int)
    (first second : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int)) :
    currentCnfPythonFinderSourceGroups orders first second formmaps raw =
      cnfPythonProgramFallbackGroups orders first second formmaps raw := by
  unfold currentCnfPythonFinderSourceGroups cnfPythonProgramFallbackGroups
  simp only [current_cnf_python_finder_program, current_cnf_python_bucket_build_program]
  rfl

theorem current_cnf_python_finder_source_raw_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (incoming : List String) (bindings : List (Nat × String))
    (preMaps : List MixedSourceMap)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (orders : Nat → LinearOrder Int) (first second : LinearOrder Nat)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (offer : (group : List (List Int)) →
      Option (CnfCheckedCachePacket (cnfFormmapGroupOrder group).length))
    (results : List CnfCheckedCacheGroupResult) (last : CnfCheckedCacheHeap)
    (hcache : (currentCnfPythonFinderSourceGroups orders first second formmaps raw).bind
      (cnfCheckedCacheRun offer cnfCheckedCacheEmpty) = some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration
    let groups := (currentCnfPythonFinderSourceGroups orders first second formmaps raw).getD []
    let maps := preMaps++results.map (cnfCheckedCacheResultMap vm)
    let residual := cnfFormmapRemoveGroup rows groups.flatten
    let base := cnfCallerSourceBase residual oldKeys
    let longRows := cnfSourceResidualLongRows residual
    let shortRows := cnfSourceResidualShortRows residual
    ∃ operations : List MixedPreludeOperation,
      mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∃ variableKeys : List Nat,variableKeys.Nodup ∧
        (∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none ↔ key∈variableKeys) ∧
        ∃ (N : Nat) (names : Fin N ↪o String),
          (∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
            ∃ i,names i=name) ∧
          CnfSourceResidualReturnCorrect names used vm preMaps raw
            (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  have interpreted := current_cnf_python_finder_source_groups orders first second formmaps raw
  have cache : (cnfPythonProgramFallbackGroups orders first second formmaps raw).bind
      (cnfCheckedCacheRun offer cnfCheckedCacheEmpty) = some (results,last) := by
    simpa only [interpreted] using hcache
  simpa only [interpreted] using
    current_cnf_python_program_group_raw_return_total limit hl incoming bindings preMaps
      hpreProviders orders first second formmaps raw hn hbound offer results last cache

end CryptoQUBO
