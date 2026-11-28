module
public import CryptoQUBO.CurrentCnfPythonTrieProgram
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentCnfPythonTrieSourceGroups (orders : Nat → LinearOrder Int)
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
          pure ((currentCnfPythonTrieFind formmaps
            (currentCnfPythonBucketBuildProgram normalized [])).1.map
              (List.map CnfPythonFrozenClause.iteration))
      | _ => none
  | _ => none

theorem current_cnf_python_trie_source_groups (orders : Nat → LinearOrder Int)
    (first second : LinearOrder Nat) (formmaps : List (Finset Nat)) (raw : List (List Int)) :
    currentCnfPythonTrieSourceGroups orders first second formmaps raw =
      some ((cnfFormmapFindRows (cnfSourceBucketOrder true) cnfSourceClauseSort formmaps
        ((cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration)).1) := by
  unfold currentCnfPythonTrieSourceGroups
  rw [current_cnf_python_normalizer_program_integer_input]
  dsimp only [Bind.bind,Option.bind]
  rw [current_cnf_python_normalizer_program_repeated]
  dsimp only [Bind.bind,Option.bind,Pure.pure]
  rw [current_cnf_python_bucket_build_program]
  have result := congrArg Prod.fst (current_cnf_python_trie_find_decode formmaps
    (cnfPythonFrozenBucketBuild (cnfPythonNormalizeIntegers orders first raw) []))
  rw [current_cnf_python_normalized_bucket_build] at result
  exact congrArg some result

-- The optional import selects the source's two branches. False is precisely
-- the already accepted fallback; true executes snapshot/sort/remove/append.
def currentCnfPythonOptionalSourceGroups (trie : Bool) (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat))
    (raw : List (List Int)) : Option (List (List (List Int))) :=
  if trie then currentCnfPythonTrieSourceGroups orders first second formmaps raw
  else currentCnfPythonPhysicalSourceGroups orders first second setOrder formmaps raw

theorem current_cnf_python_optional_source_groups (trie : Bool) (orders : Nat → LinearOrder Int)
    (first second setOrder : LinearOrder Nat) (formmaps : List (Finset Nat))
    (raw : List (List Int)) :
    currentCnfPythonOptionalSourceGroups trie orders first second setOrder formmaps raw =
      some ((cnfFormmapFindRows (cnfSourceBucketOrder trie) cnfSourceClauseSort formmaps
        ((cnfPythonNormalizeIntegers orders first raw).map CnfPythonFrozenClause.iteration)).1) := by
  cases trie
  · simp only [currentCnfPythonOptionalSourceGroups,Bool.false_eq_true,ite_false,
      current_cnf_python_physical_source_groups,current_cnf_python_finder_source_groups,
      current_cnf_python_program_fallback_groups,current_cnf_python_fallback_groups_decode]
  · exact current_cnf_python_trie_source_groups orders first second formmaps raw

end CryptoQUBO
