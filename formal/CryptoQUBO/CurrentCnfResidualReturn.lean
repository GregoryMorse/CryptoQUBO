module
public import CryptoQUBO.CurrentCnfResidualPartition
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def CnfSourceResidualReturnCorrect {N : Nat} (names : Fin N ↪o String)
    (used : List String) (vm : Nat → Option String) (maps : List MixedSourceMap)
    (rows : List (List Int))
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata)) : Prop :=
  ∀ original : String → Bool,
    ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0) ↔
      (∀ map∈maps,MixedSourceSatisfied original map) ∧
      (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) ∧
    (∀ x : String → Bool,0≤pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x) ∧
    (((∀ map∈maps,MixedSourceSatisfied original map) ∧
      (∀ row∈rows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) →
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        cnfPreludeTaggedConsistent result.2.2.2 x ∧
        pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0)

theorem current_cnf_source_residual_partition_correct {N : Nat} (names : Fin N ↪o String)
    (used : List String) (vm : Nat → Option String) (maps : List MixedSourceMap)
    (rows : List (List Int))
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata))
    (h : CnfSourceFullReturnCorrect names used vm maps
      (cnfSourceResidualLongRows rows) (cnfSourceResidualShortRows rows) result) :
    CnfSourceResidualReturnCorrect names used vm maps rows result := by
  intro original
  simpa only [current_cnf_source_residual_partition_truth] using h original

theorem current_cnf_source_residual_return_correct {N : Nat} (names : Fin N ↪o String)
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (vm : Nat → Option String) (oldKeys : List Nat)
    (hk : ∀ key,vm key≠none → key∈oldKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hp : ∀ map∈maps,MixedSourceProvider map)
    (rows : List (List Int)) (hd : rows.Nodup) (hr : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (hi : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used)
    (variableKeys : List Nat)
    (hkeys : ∀ key,(mixedSourceCnfNumericRun (cnfCallerSourceBase rows oldKeys) limit hl used vm operations
      (cnfSourceResidualLongRows rows)).2 key≠none ↔ key∈variableKeys)
    (hcover : ∀ name∈mixedSourceCnfFullUsed (cnfCallerSourceBase rows oldKeys) limit hl used vm operations
      (cnfSourceResidualLongRows rows) (cnfSourceResidualShortRows rows) variableKeys,∃ i,names i=name) :
    CnfSourceResidualReturnCorrect names used vm maps rows
      (mixedSourceCnfFullReturn (cnfCallerSourceBase rows oldKeys) limit hl used vm operations
        (cnfSourceResidualLongRows rows) (cnfSourceResidualShortRows rows) variableKeys) := by
  have hg := current_cnf_source_residual_partition_guards rows hd hr hn
  have hlong : ∀ row∈cnfSourceResidualLongRows rows,row∈rows := fun row hm =>
    ((current_cnf_source_residual_partition_members rows row).2.mp hm).1
  have hshort : ∀ row∈cnfSourceResidualShortRows rows,row∈rows := fun row hm =>
    ((current_cnf_source_residual_partition_members rows row).1.mp hm).1
  have hvm : ∀ key name,vm key=some name → key≤cnfCallerSourceBase rows oldKeys ∧ name∈used := by
    intro key name he
    refine ⟨current_cnf_caller_source_base_variable rows oldKeys vm hk key ?_,hv key name he⟩
    rw [he]
    exact Option.some_ne_none name
  apply current_cnf_source_residual_partition_correct names used vm maps rows _
  exact current_mixed_source_cnf_full_return_correct names (cnfCallerSourceBase rows oldKeys) limit hl used vm maps
    operations he hinputs hp _ _ hg.2.2.2.2
    (fun row hm lit ht => current_cnf_caller_source_base_literal rows oldKeys row (hlong row hm) lit ht)
    (fun row hm lit ht => ⟨hn row (hlong row hm) lit ht,hi row (hlong row hm) lit ht⟩)
    hvm variableKeys hkeys hg.1 hg.2.1 hg.2.2.1 hg.2.2.2.1
    (fun row hm lit ht => hi row (hshort row hm) lit ht) hcover

theorem current_cnf_source_residual_return_complete_correct
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (vm : Nat → Option String) (oldKeys : List Nat)
    (hk : ∀ key,vm key≠none → key∈oldKeys)
    (hv : ∀ key name,vm key=some name → name∈used)
    (maps : List MixedSourceMap) (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hp : ∀ map∈maps,MixedSourceProvider map)
    (rows : List (List Int)) (hd : rows.Nodup) (hr : ∀ row∈rows,row.Nodup)
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (hi : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used) :
    let base := cnfCallerSourceBase rows oldKeys
    let longRows := cnfSourceResidualLongRows rows
    let shortRows := cnfSourceResidualShortRows rows
    let long := mixedSourceCnfNumericRun base limit hl used vm operations longRows
    ∃ variableKeys : List Nat,variableKeys.Nodup ∧ (∀ key,long.2 key≠none ↔ key∈variableKeys) ∧
      (∀ key,long.2 key≠none →
        (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys).2.2.1 key=long.2 key) ∧
      (∀ name∈long.1.1.used,
        (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys).2.2.2 name=
          long.1.1.dictionary.values name) ∧
      ∀ (N : Nat) (names : Fin N ↪o String),
        (∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
          ∃ i,names i=name) →
        CnfSourceResidualReturnCorrect names used vm maps rows
          (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  intro base longRows shortRows long
  have hb : ∀ row∈longRows,∀ lit∈row,lit.natAbs≤base := by
    intro row hm lit ht
    exact current_cnf_caller_source_base_literal rows oldKeys row
      ((current_cnf_source_residual_partition_members rows row).2.mp hm).1 lit ht
  have hvm : ∀ key name,vm key=some name → key≤base := by
    intro key name he
    exact current_cnf_caller_source_base_variable rows oldKeys vm hk key (by rw [he];exact Option.some_ne_none name)
  obtain ⟨keys,hdomain,hexact,hframe,htag⟩ := current_mixed_source_cnf_return_complete_frames base limit hl used vm
    operations longRows shortRows hb hvm
  exact ⟨keys,hdomain,hexact,hframe,htag,fun _ names hc =>
    current_cnf_source_residual_return_correct names limit hl used vm oldKeys hk hv maps operations he hinputs hp
      rows hd hr hn hi keys hexact hc⟩

end CryptoQUBO
