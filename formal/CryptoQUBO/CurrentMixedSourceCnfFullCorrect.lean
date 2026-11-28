module
public import CryptoQUBO.CurrentMixedSourceCnfShortBoundary
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Correctness of the exact four returned objects, projected only to logical inputs.
def CnfSourceFullReturnCorrect {N : Nat} (names : Fin N ↪o String)
    (used : List String) (vm : Nat → Option String) (maps : List MixedSourceMap)
    (longRows shortRows : List (List Int))
    (result : ((String × String) → Option Int) × Int ×
      (Nat → Option String) × (String → Option PesTaggedMetadata)) : Prop :=
  ∀ original : String → Bool,
    ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0) ↔
      (∀ map∈maps,MixedSourceSatisfied original map) ∧
      (∀ row∈longRows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true) ∧
      (∀ row∈shortRows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) ∧
    (∀ x : String → Bool,0≤pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x) ∧
    (((∀ map∈maps,MixedSourceSatisfied original map) ∧
      (∀ row∈longRows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true) ∧
      (∀ row∈shortRows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) →
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        cnfPreludeTaggedConsistent result.2.2.2 x ∧
        pesNamedFiniteEnergy names (cnfSourceReturnedStore result) x=0)

theorem current_mixed_source_cnf_full_return_correct {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (vm : Nat → Option String) (maps : List MixedSourceMap)
    (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (longRows shortRows : List (List Int))
    (hnLong : ∀ row∈longRows,2≤row.length)
    (hb : ∀ row∈longRows,∀ lit∈row,lit.natAbs≤base)
    (hiLong : ∀ row∈longRows,∀ lit∈row,lit≠0 ∧ ∃ name,vm lit.natAbs=some name ∧ name∈used)
    (hvm : ∀ key name,vm key=some name → key≤base ∧ name∈used)
    (variableKeys : List Nat)
    (hkeys : ∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations longRows).2 key≠none ↔ key∈variableKeys)
    (hd : shortRows.Nodup) (hrow : ∀ row∈shortRows,row.Nodup)
    (hn : ∀ row∈shortRows,∀ lit∈row,lit≠0) (hlen : ∀ row∈shortRows,row.length≤3)
    (hiShort : ∀ row∈shortRows,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used)
    (hcover : ∀ name∈mixedSourceCnfFullUsed base limit hl used vm operations longRows shortRows variableKeys,
      ∃ i,names i=name) :
    CnfSourceFullReturnCorrect names used vm maps longRows shortRows
      (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  let long := mixedSourceCnfNumericRun base limit hl used vm operations longRows
  have hcoverShort : ∀ name∈cnfShortSourceFinalUsed variableKeys long.1.1.used long.2 shortRows,
      ∃ i,names i=name := hcover
  have hcoverLong : ∀ name∈long.1.1.used,∃ i,names i=name := fun name hm =>
    hcoverShort name (current_cnf_short_source_used_mono variableKeys long.1.1.used long.2 shortRows name hm)
  have hlogical : ∀ name∈used,name∈long.1.1.used := by
    intro name hm
    change name∈(mixedSourceCnfNumericRun base limit hl used vm operations longRows).1.1.used
    rw [current_mixed_source_cnf_numeric_refines base limit hl used vm operations longRows hb]
    exact current_cnf_family_used_mono _ _ _ _ _ _ name
      (current_mixed_prelude_run_used_mono (cnfPreludeEmptyState used) operations name hm)
  have hboundary := current_mixed_source_cnf_short_input_boundary base limit hl used vm operations
    longRows shortRows hb hvm hiShort
  have hreserved := current_mixed_source_cnf_numeric_store_reserved base limit hl used vm maps operations he
    hinputs hproviders longRows hb (fun row hr lit ht => (hiLong row hr lit ht).2)
  have htagged := current_mixed_source_cnf_numeric_tagged_reserved base limit hl used vm maps operations he
    hinputs hproviders longRows hb (fun row hr lit ht => (hiLong row hr lit ht).2)
  intro original
  have hlongRaw := current_mixed_source_cnf_numeric_zero_set names base limit hl used vm maps operations he
    hinputs hproviders longRows hnLong hb hiLong hcoverLong original
  have hlong :
      ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧ pesNamedFiniteEnergy names long.1.2 x=0) ↔
        (∀ map∈maps,MixedSourceSatisfied original map) ∧
        (∀ row∈longRows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) ∧
      (∀ x : String → Bool,0≤pesNamedFiniteEnergy names long.1.2 x) ∧
      (((∀ map∈maps,MixedSourceSatisfied original map) ∧
        (∀ row∈longRows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) →
        ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
          cnfPreludeTaggedConsistent long.1.1.dictionary.values x ∧ pesNamedFiniteEnergy names long.1.2 x=0) := by
    simpa only [List.forall_mem_map,current_cnf_numeric_physical_truth] using hlongRaw
  have hs := current_cnf_short_source_return_sound names variableKeys long.1.1.used long.2 hkeys hboundary.1
    long.1.1.dictionary.values long.1.2 shortRows hd hrow hn hlen hboundary.2.1 hcoverShort hlong.2.1
  have hjoint :
      ((∀ map∈maps,MixedSourceSatisfied original map) ∧
        (∀ row∈longRows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true) ∧
        (∀ row∈shortRows,cnfSignedTruth row (fun key => original ((vm key).getD ""))=true)) →
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        cnfPreludeTaggedConsistent
          (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys).2.2.2 x ∧
        pesNamedFiniteEnergy names (cnfSourceReturnedStore
          (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys)) x=0 := by
    rintro ⟨hm,hlongTruth,hshortTruth⟩
    obtain ⟨middle,hmid,hmeta,hzero⟩ := hlong.2.2 ⟨hm,hlongTruth⟩
    have ht : ∀ row∈shortRows,cnfSignedTruth row (fun key => middle ((long.2 key).getD ""))=true := by
      intro row hr
      rw [hboundary.2.2 middle original hmid row hr]
      exact hshortTruth row hr
    obtain ⟨x,hx,hmeta',hz⟩ := current_cnf_short_source_return_joint_witness names variableKeys long.1.1.used long.2
      hkeys hboundary.1 long.1.1.dictionary.values htagged long.1.2 hreserved shortRows hd hrow hn hlen
      hboundary.2.1 hcoverShort middle hmeta hzero ht
    exact ⟨x,fun name hm => (hx name (hlogical name hm)).trans (hmid name hm),hmeta',hz⟩
  refine ⟨⟨?_,?_⟩,hs.1,hjoint⟩
  · rintro ⟨x,hx,hz⟩
    obtain ⟨hzero,htruth⟩ := hs.2 x hz
    obtain ⟨hm,hlongTruth⟩ := hlong.1.mp ⟨x,hx,hzero⟩
    refine ⟨hm,hlongTruth,?_⟩
    intro row hr
    rw [←hboundary.2.2 x original hx row hr]
    exact htruth row hr
  · intro hc
    obtain ⟨x,hx,_,hz⟩ := hjoint hc
    exact ⟨x,hx,hz⟩

-- The required complete numeric key inventory exists even when NF leaves gaps.
theorem current_mixed_source_cnf_full_return_complete_correct
    (base : Nat) (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (vm : Nat → Option String) (maps : List MixedSourceMap)
    (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (longRows shortRows : List (List Int))
    (hnLong : ∀ row∈longRows,2≤row.length)
    (hb : ∀ row∈longRows,∀ lit∈row,lit.natAbs≤base)
    (hiLong : ∀ row∈longRows,∀ lit∈row,lit≠0 ∧ ∃ name,vm lit.natAbs=some name ∧ name∈used)
    (hvm : ∀ key name,vm key=some name → key≤base ∧ name∈used)
    (hd : shortRows.Nodup) (hrow : ∀ row∈shortRows,row.Nodup)
    (hn : ∀ row∈shortRows,∀ lit∈row,lit≠0) (hlen : ∀ row∈shortRows,row.length≤3)
    (hiShort : ∀ row∈shortRows,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used) :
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
        CnfSourceFullReturnCorrect names used vm maps longRows shortRows
          (mixedSourceCnfFullReturn base limit hl used vm operations longRows shortRows variableKeys) := by
  intro long
  obtain ⟨keys,hkeys,hexact,hframe,htag⟩ := current_mixed_source_cnf_return_complete_frames base limit hl used vm
    operations longRows shortRows hb (fun key name he => (hvm key name he).1)
  exact ⟨keys,hkeys,hexact,hframe,htag,fun _ names hcover =>
    current_mixed_source_cnf_full_return_correct names base limit hl used vm maps operations he hinputs hproviders
      longRows shortRows hnLong hb hiLong hvm keys hexact hd hrow hn hlen hiShort hcover⟩

end CryptoQUBO
