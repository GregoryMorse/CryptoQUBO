module
public import CryptoQUBO.CurrentCnfPythonNormalizerProgram
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The caller executes normalize_cnf on raw rows. The finder executes the SAME
-- program on those existing frozen objects, then runs the fallback bucket loop.
def cnfPythonProgramFallbackGroups (orders : Nat → LinearOrder Int)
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
          pure ((cnfPythonFrozenBucketFind formmaps
            (cnfPythonFrozenBucketBuild normalized [])).1.map (List.map CnfPythonFrozenClause.iteration))
      | _ => none
  | _ => none

theorem current_cnf_python_program_fallback_groups (orders : Nat → LinearOrder Int)
    (first second : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int)) :
    cnfPythonProgramFallbackGroups orders first second formmaps raw =
      some (cnfPythonFrozenFallbackGroups orders first formmaps raw) := by
  unfold cnfPythonProgramFallbackGroups
  rw [current_cnf_python_normalizer_program_integer_input]
  dsimp only [Bind.bind, Option.bind]
  rw [current_cnf_python_normalizer_program_repeated]
  rfl

-- The default below is unreachable by the preceding execution theorem.
-- Actual checked-cache success remains the original explicit premise.
theorem current_cnf_python_program_group_raw_return_total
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
    (hcache : (cnfPythonProgramFallbackGroups orders first second formmaps raw).bind
      (cnfCheckedCacheRun offer cnfCheckedCacheEmpty) = some (results,last)) :
    let used := cnfSourceBindingUsed incoming bindings preMaps
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := (cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration
    let groups := (cnfPythonProgramFallbackGroups orders first second formmaps raw).getD []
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
  have computed := current_cnf_python_program_fallback_groups orders first second formmaps raw
  have cache : cnfCheckedCacheRun offer cnfCheckedCacheEmpty
      (cnfPythonFrozenFallbackGroups orders first formmaps raw) = some (results,last) := by
    simpa only [computed, Option.bind_some] using hcache
  simpa only [computed, Option.getD_some] using
    current_cnf_python_fallback_group_raw_return_total limit hl incoming bindings preMaps
      hpreProviders orders first formmaps raw hn hbound offer results last cache

end CryptoQUBO
