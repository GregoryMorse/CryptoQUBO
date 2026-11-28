module
public import CryptoQUBO.CurrentCnfNumericFamilyRun
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def mixedSourceCnfNumericRun (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (rows : List (List Int)) :
    (PesTaggedCallerState × PesNamedSparseState String) × (Nat → Option String) :=
  cnfNumericSourceOptionalFamilyRun base limit hl
    (mixedPreludeCallerRun (cnfPreludeEmptyState used) operations,
      mixedPreludeSparseRun (cnfPreludeEmptyState used) operations cnfNussleinEmptyStore)
    (mixedPreludeNumericMapRun base (cnfPreludeEmptyState used) vm operations) rows

theorem current_mixed_prelude_numeric_physical_rows (base : Nat) (used : List String)
    (vm : Nat → Option String) (operations : List MixedPreludeOperation) (rows : List (List Int))
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base) :
    rows.map (cnfNumericPhysicalRow (mixedPreludeNumericMapRun base (cnfPreludeEmptyState used) vm operations))=
      rows.map (cnfNumericPhysicalRow vm) := by
  apply List.map_congr_left
  intro C hC
  exact current_cnf_numeric_physical_frame vm _ C
    (fun lit hlit => current_mixed_prelude_map_run_below base (cnfPreludeEmptyState used) vm operations lit.natAbs (hb C hC lit hlit))

theorem current_mixed_source_cnf_numeric_refines (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (rows : List (List Int))
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base) :
    mixedSourceCnfNumericRun base limit hl used vm operations rows=
      (mixedSourceCnfOptionalFamilyRun limit hl used operations (rows.map (cnfNumericPhysicalRow vm)),
       cnfFamilyOptionalNumericMapRun base limit hl
         (mixedPreludeCallerRun (cnfPreludeEmptyState used) operations,
           mixedPreludeSparseRun (cnfPreludeEmptyState used) operations cnfNussleinEmptyStore)
         (mixedPreludeNumericMapRun base (cnfPreludeEmptyState used) vm operations)
         (rows.map (cnfNumericPhysicalRow vm))) := by
  have hc := current_mixed_prelude_run_counter_nonnegative (cnfPreludeEmptyState used) operations (by rfl)
  unfold mixedSourceCnfNumericRun
  rw [current_cnf_numeric_source_optional_family_refines _ _ _ _ _ _ hc]
  · rw [current_mixed_prelude_numeric_physical_rows base used vm operations rows hb]
    rfl
  · intro C hC lit hlit
    have hh := hb C hC lit hlit
    omega

theorem current_cnf_numeric_physical_truth (vm : Nat → Option String) (C : List Int)
    (x : String → Bool) :
    CnfSourceClause (cnfNumericPhysicalRow vm C) x ↔
      cnfSignedTruth C (fun key => x ((vm key).getD ""))=true := by
  exact current_cnf_signed_physical_truth (fun key => (vm key).getD "") C x

theorem current_mixed_source_cnf_numeric_zero_set {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    (used : List String) (vm : Nat → Option String) (maps : List MixedSourceMap)
    (operations : List MixedPreludeOperation)
    (he : mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations)
    (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (rows : List (List Int)) (hn : ∀ C∈rows,2≤C.length)
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base)
    (hi : ∀ C∈rows,∀ lit∈C,lit≠0 ∧ ∃ name,vm lit.natAbs=some name ∧ name∈used)
    (hcover : ∀ name∈(mixedSourceCnfNumericRun base limit hl used vm operations rows).1.1.used,∃ i,names i=name) :
    MixedSourceCnfOptionalFamilyCorrect names used maps (rows.map (cnfNumericPhysicalRow vm))
      (mixedSourceCnfNumericRun base limit hl used vm operations rows).1 := by
  have href := congrArg Prod.fst (current_mixed_source_cnf_numeric_refines base limit hl used vm operations rows hb)
  rw [href] at hcover ⊢
  apply current_mixed_source_cnf_optional_family_zero_set names limit hl used maps operations he hinputs hproviders
  · intro C hC
    obtain ⟨raw,hm,rfl⟩ := List.mem_map.mp hC
    simpa only [current_cnf_numeric_physical_length] using hn raw hm
  · intro C hC p hp
    obtain ⟨raw,hm,rfl⟩ := List.mem_map.mp hC
    obtain ⟨lit,hlit,rfl⟩ := List.mem_map.mp hp
    obtain ⟨_,name,hvm,hused⟩ := hi raw hm lit hlit
    simpa [cnfNumericPhysicalLiteral,hvm] using hused
  · exact hcover

theorem current_mixed_source_cnf_numeric_total (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (maps : List MixedSourceMap) (hinputs : ∀ map∈maps,∀ name∈mixedSourceWires map,name∈used)
    (hproviders : ∀ map∈maps,MixedSourceProvider map)
    (rows : List (List Int)) (hn : ∀ C∈rows,2≤C.length)
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base)
    (hi : ∀ C∈rows,∀ lit∈C,lit≠0 ∧ ∃ name,vm lit.natAbs=some name ∧ name∈used) :
    ∃ operations,mixedSourceOperations limit (cnfPreludeEmptyState used) maps=some operations ∧
      ∀ (N : Nat) (names : Fin N ↪o String),
        (∀ name∈(mixedSourceCnfNumericRun base limit hl used vm operations rows).1.1.used,∃ i,names i=name) →
        MixedSourceCnfOptionalFamilyCorrect names used maps (rows.map (cnfNumericPhysicalRow vm))
          (mixedSourceCnfNumericRun base limit hl used vm operations rows).1 := by
  obtain ⟨operations,he⟩ := current_mixed_source_total limit hl (cnfPreludeEmptyState used) maps
  exact ⟨operations,he,fun _ names hc => current_mixed_source_cnf_numeric_zero_set names
    base limit hl used vm maps operations he hinputs hproviders rows hn hb hi hc⟩

theorem current_mixed_source_cnf_numeric_map_invariants (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (rows : List (List Int))
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base)
    (hvm : ∀ key name,vm key=some name → key≤base ∧ name∈used) :
    (∀ key name,(mixedSourceCnfNumericRun base limit hl used vm operations rows).2 key=some name →
      key≤base+(mixedSourceCnfNumericRun base limit hl used vm operations rows).1.1.counter.toNat ∧
      name∈(mixedSourceCnfNumericRun base limit hl used vm operations rows).1.1.used) ∧
    (∀ key,key≤base → (mixedSourceCnfNumericRun base limit hl used vm operations rows).2 key=vm key) := by
  let state := cnfPreludeEmptyState used
  let cursor := (mixedPreludeCallerRun state operations,mixedPreludeSparseRun state operations cnfNussleinEmptyStore)
  let vmp := mixedPreludeNumericMapRun base state vm operations
  let physical := rows.map (cnfNumericPhysicalRow vm)
  have hc : 0≤cursor.1.counter := current_mixed_prelude_run_counter_nonnegative state operations (by rfl)
  have hpb : ∀ key name,vmp key=some name → key≤base+cursor.1.counter.toNat :=
    current_mixed_prelude_map_run_bound base state vm operations (by rfl)
      (by intro key name he;simpa [state,cnfPreludeEmptyState] using (hvm key name he).1)
  have hpr : ∀ key name,vmp key=some name → name∈cursor.1.used :=
    current_mixed_prelude_map_run_reserved base state vm operations (fun key name he => (hvm key name he).2)
  rw [current_mixed_source_cnf_numeric_refines base limit hl used vm operations rows hb]
  constructor
  · intro key name he
    exact ⟨current_cnf_family_optional_numeric_map_bound base limit hl cursor vmp physical hc hpb key name he,
      current_cnf_family_optional_numeric_map_reserved base limit hl cursor vmp physical hc hpr key name he⟩
  · intro key hk
    exact (current_cnf_family_optional_numeric_map_frame base limit hl cursor vmp physical hc key (by omega)).trans
      (current_mixed_prelude_map_run_below base state vm operations key hk)

theorem current_mixed_source_cnf_numeric_complete_domain (base : Nat) (limit : Option Nat)
    (hl : ∀ bound,limit=some bound → 3≤bound) (used : List String) (vm : Nat → Option String)
    (operations : List MixedPreludeOperation) (rows : List (List Int))
    (hb : ∀ C∈rows,∀ lit∈C,lit.natAbs≤base)
    (hvm : ∀ key name,vm key=some name → key≤base) :
    let state := cnfPreludeEmptyState used
    let cursor := (mixedPreludeCallerRun state operations,mixedPreludeSparseRun state operations cnfNussleinEmptyStore)
    let vmp := mixedPreludeNumericMapRun base state vm operations
    let physical := rows.map (cnfNumericPhysicalRow vm)
    ∃ preludeKeys : List Nat,preludeKeys.Nodup ∧ (∀ key,vmp key≠none ↔ key∈preludeKeys) ∧
      (cnfFamilyOptionalFinalNumericDomain base limit hl cursor physical preludeKeys).Nodup ∧
      ∀ key,(mixedSourceCnfNumericRun base limit hl used vm operations rows).2 key≠none ↔
        key∈cnfFamilyOptionalFinalNumericDomain base limit hl cursor physical preludeKeys := by
  intro state cursor vmp physical
  have hc : 0≤cursor.1.counter := current_mixed_prelude_run_counter_nonnegative state operations (by rfl)
  have hpb : ∀ key name,vmp key=some name → key≤base+cursor.1.counter.toNat :=
    current_mixed_prelude_map_run_bound base state vm operations (by rfl)
      (by intro key name he;simpa [state,cnfPreludeEmptyState] using hvm key name he)
  obtain ⟨keys,hd,hi⟩ := current_mixed_prelude_incoming_exact_map_domain base state vm operations
    cnfNussleinEmptyStore (by rfl) (by intro key name he;simpa [state,cnfPreludeEmptyState] using hvm key name he)
  have hkeys : ∀ key∈keys,key≤base+cursor.1.counter.toNat := by
    intro key hk
    have hn := (hi key).mpr hk
    change vmp key≠none at hn
    cases he : vmp key with
    | none => exact False.elim (hn he)
    | some name => exact hpb key name he
  refine ⟨keys,hd,hi,current_cnf_family_optional_final_numeric_domain_nodup base limit hl cursor physical keys hc hd hkeys,?_⟩
  intro key
  rw [current_mixed_source_cnf_numeric_refines base limit hl used vm operations rows hb]
  exact current_cnf_family_optional_final_numeric_domain base limit hl cursor vmp physical keys hi key

end CryptoQUBO
