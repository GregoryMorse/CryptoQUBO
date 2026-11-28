module
public import CryptoQUBO.CurrentCnfWholeNormalizedEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFirstDictionaryRun {p : Nat} (vm : Nat → Option String)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  order.foldl (fun store j => pesNamedEmissionEventRun store (cnfGroupPacketEvents (coeff j)
    ((vm (ids j 0)).getD "") ((vm (ids j 1)).getD "") ((vm (ids j 2)).getD ""))) initial

def cnfWholeDictionaryRun {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (originalRows : List (List Int)) (excluded : List Int → Bool)
    (initial : PesNamedSparseState String) : CnfCommonCoupledState :=
  let common := cnfCommonDictionaryRun base start used vm metadata
    (cnfFirstDictionaryRun vm ids coeff order initial) groups
  (common.1,common.2.1,common.2.2.1,common.2.2.2.1,
    cnfShortFamilyRun (cnfSignedPhysicalRows (fun v => (vm v).getD "") originalRows excluded) common.2.2.2.2)

theorem current_cnf_first_dictionary_physical {N p : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (vm : Nat → Option String)
    (hmap : ∀ v,names (varmap v)=(vm v).getD "")
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (initial : PesNamedSparseState String) :
    cnfFirstDictionaryRun vm ids coeff order initial=cnfFirstFamilyRun names varmap ids coeff order initial := by
  simp only [cnfFirstDictionaryRun,cnfFirstFamilyRun,hmap]

theorem current_cnf_whole_dictionary_store_physical {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (originalRows : List (List Int)) (excluded : List Int → Bool)
    (initial : PesNamedSparseState String) :
    let names := cnfCommonTraceNames used start groups.length
    let varmap := cnfCommonInventoryVarMap used start groups.length vm
    (cnfWholeDictionaryRun base start used vm metadata ids coeff order groups originalRows excluded initial).2.2.2.2=
      cnfWholeFamilyRun names varmap ids coeff order (cnfCommonIndexedPhysicalRows groups varmap)
        (cnfCommonIndexedColumn groups) (fun j => varmap (groups.get j).1.1)
        (fun j => varmap (groups.get j).1.2) (cnfCommonInventoryAux used start groups.length)
        (List.finRange groups.length) originalRows excluded initial := by
  intro names varmap
  have he : ∀ v,names (varmap v)=(vm v).getD "" :=
    current_cnf_common_trace_index_varmap used start groups.length vm hv
  unfold cnfWholeDictionaryRun cnfWholeFamilyRun
  dsimp only
  rw [current_cnf_common_dictionary_store_physical base start used vm hv,
    current_cnf_first_dictionary_physical names varmap vm he]
  simp only [cnfCommonFinderFamilyRun,cnfSignedPhysicalRows,he]
  rfl

theorem current_cnf_whole_dictionary_counter {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (originalRows : List (List Int)) (excluded : List Int → Bool)
    (initial : PesNamedSparseState String) :
    (cnfWholeDictionaryRun base start used vm metadata ids coeff order groups originalRows excluded initial).1=
      start+groups.length := by
  simpa only [cnfWholeDictionaryRun,cnfCommonDictionaryRun,List.length_ofFn] using
    current_cnf_common_coupled_run_counter base
      (start,used,vm,metadata,cnfFirstDictionaryRun vm ids coeff order initial)
      (List.ofFn (cnfCommonDictionaryEvent vm groups))

theorem current_cnf_whole_dictionary_used {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (originalRows : List (List Int)) (excluded : List Int → Bool)
    (initial : PesNamedSparseState String) :
    (cnfWholeDictionaryRun base start used vm metadata ids coeff order groups originalRows excluded initial).2.1=
      (cnfCommonAllocationLabels used start groups.length).reverse++used := by
  simpa only [cnfWholeDictionaryRun,cnfCommonDictionaryRun,List.length_ofFn] using
    current_cnf_common_coupled_run_used_exact base
      (start,used,vm,metadata,cnfFirstDictionaryRun vm ids coeff order initial)
      (List.ofFn (cnfCommonDictionaryEvent vm groups))

theorem current_cnf_whole_dictionary_varmap {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (originalRows : List (List Int)) (excluded : List Int → Bool)
    (initial : PesNamedSparseState String) :
    (cnfWholeDictionaryRun base start used vm metadata ids coeff order groups originalRows excluded initial).2.2.1=
      cnfCommonAllocationVarMap base start vm (cnfCommonAllocationLabels used start groups.length) := by
  simpa only [cnfWholeDictionaryRun,cnfCommonDictionaryRun,List.length_ofFn] using
    current_cnf_common_coupled_run_varmap_exact base
      (start,used,vm,metadata,cnfFirstDictionaryRun vm ids coeff order initial)
      (List.ofFn (cnfCommonDictionaryEvent vm groups))

theorem current_cnf_whole_dictionary_metadata {p : Nat} (base start : Nat) (used : List String)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (metadata : String → Option ((String × String) × Nat))
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (order : List (Fin p))
    (groups : List ((Nat × Nat) × List (List Int)))
    (originalRows : List (List Int)) (excluded : List Int → Bool)
    (initial : PesNamedSparseState String) :
    (cnfWholeDictionaryRun base start used vm metadata ids coeff order groups originalRows excluded initial).2.2.2.1=
      cnfCommonMetadataFamily
        (pesFreshAuxLabels used (fun j : Fin groups.length => "s" ++ toString (start+j.val)))
        (fun j => (vm (groups.get j).1.1).getD "") (fun j => (vm (groups.get j).1.2).getD "")
        (cnfCommonIndexedColumn groups) (List.finRange groups.length) metadata := by
  exact current_cnf_common_dictionary_metadata_physical base start used vm hv metadata
    (cnfFirstDictionaryRun vm ids coeff order initial) groups

end CryptoQUBO
