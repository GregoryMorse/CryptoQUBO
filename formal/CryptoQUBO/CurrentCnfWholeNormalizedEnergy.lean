module
public import CryptoQUBO.CurrentCnfWholeResidualEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfWholeFamilyRun {N p m : Nat} (names : Fin N → String) (varmap : Nat → Fin N)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (firstOrder : List (Fin p))
    (commonRows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (a b s : Fin m → Fin N) (commonOrder : List (Fin m))
    (originalRows : List (List Int)) (excluded : List Int → Bool)
    (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  cnfShortFamilyRun (cnfSignedPhysicalRows (fun v => names (varmap v)) originalRows excluded)
    (cnfCommonFamilyRun names commonRows columns a b s commonOrder
      (cnfFirstFamilyRun names varmap ids coeff firstOrder initial))

def cnfWholeFamilyPenalty {N p m : Nat} (names : Fin N → String) (varmap : Nat → Fin N)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int) (firstOrder : List (Fin p))
    (commonRows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (a b s : Fin m → Fin N) (commonOrder : List (Fin m))
    (originalRows : List (List Int)) (excluded : List Int → Bool) (x : String → Bool) : Int :=
  cnfFirstFamilyPenalty names varmap ids coeff firstOrder x+
    cnfCommonFamilyPenalty names commonRows columns a b s commonOrder x+
      cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => names (varmap v)) originalRows excluded) x

theorem current_cnf_whole_family_energy {N p m : Nat} (names : Fin N ↪o String)
    (varmap : Nat → Fin N) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (firstOrder : List (Fin p)) (commonRows : Fin m → List (Fin 8 × Fin N))
    (columns : Fin m → Fin 10) (a b s : Fin m → Fin N) (commonOrder : List (Fin m))
    (originalRows : List (List Int)) (excluded : List Int → Bool)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfWholeFamilyRun names varmap ids coeff firstOrder
      commonRows columns a b s commonOrder originalRows excluded initial) x=
      pesNamedFiniteEnergy names initial x+cnfWholeFamilyPenalty names varmap ids coeff firstOrder
        commonRows columns a b s commonOrder originalRows excluded x := by
  unfold cnfWholeFamilyRun cnfWholeFamilyPenalty
  rw [current_cnf_residual_energy,current_cnf_common_family_energy,current_cnf_first_family_energy]
  omega

theorem current_cnf_whole_family_nonnegative {N p m : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (firstRows : Fin p → List (List Int))
    (hf : ∀ j,cnfGroupPacketFeasible (coeff j) (cnfGroupMask ((firstRows j).map (cnfGroupIncidenceRow (ids j)))))
    (firstOrder : List (Fin p)) (commonRows : Fin m → List (Fin 8 × Fin N))
    (columns : Fin m → Fin 10)
    (hc : ∀ j,cnfCommonAuxChoice ((commonRows j).map Prod.fst)=some (columns j))
    (a b s : Fin m → Fin N) (commonOrder : List (Fin m))
    (originalRows : List (List Int)) (excluded : List Int → Bool) (x : String → Bool) :
    0≤cnfWholeFamilyPenalty names varmap ids coeff firstOrder commonRows columns a b s
      commonOrder originalRows excluded x := by
  have h1 := current_cnf_first_family_nonnegative names varmap ids coeff firstRows hf firstOrder x
  have h2 := current_cnf_common_family_nonnegative names commonRows columns hc a b s commonOrder x
  have h3 := current_cnf_short_family_nonnegative
    (cnfSignedPhysicalRows (fun v => names (varmap v)) originalRows excluded) x
  unfold cnfWholeFamilyPenalty
  omega

theorem current_cnf_whole_family_zero_components {N p m : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (firstRows : Fin p → List (List Int))
    (hf : ∀ j,cnfGroupPacketFeasible (coeff j) (cnfGroupMask ((firstRows j).map (cnfGroupIncidenceRow (ids j)))))
    (firstOrder : List (Fin p)) (commonRows : Fin m → List (Fin 8 × Fin N))
    (columns : Fin m → Fin 10)
    (hc : ∀ j,cnfCommonAuxChoice ((commonRows j).map Prod.fst)=some (columns j))
    (a b s : Fin m → Fin N) (commonOrder : List (Fin m))
    (originalRows : List (List Int)) (excluded : List Int → Bool) (x : String → Bool) :
    cnfWholeFamilyPenalty names varmap ids coeff firstOrder commonRows columns a b s
      commonOrder originalRows excluded x=0 ↔
      cnfFirstFamilyPenalty names varmap ids coeff firstOrder x=0 ∧
      cnfCommonFamilyPenalty names commonRows columns a b s commonOrder x=0 ∧
      cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => names (varmap v)) originalRows excluded) x=0 := by
  have h1 := current_cnf_first_family_nonnegative names varmap ids coeff firstRows hf firstOrder x
  have h2 := current_cnf_common_family_nonnegative names commonRows columns hc a b s commonOrder x
  have h3 := current_cnf_short_family_nonnegative
    (cnfSignedPhysicalRows (fun v => names (varmap v)) originalRows excluded) x
  unfold cnfWholeFamilyPenalty
  omega

-- Every excluded short row must be enforced by a first-finder packet. Overlap is allowed.
theorem current_cnf_normalized_guard_accounting {p : Nat} (varmap : Nat → String)
    (originalRows : List (List Int)) (firstRows : Fin p → List (List Int))
    (order : List (Fin p)) (excluded : List Int → Bool)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (hsub : ∀ j∈order,∀ row∈firstRows j,row∈originalRows)
    (hex : ∀ row∈originalRows,excluded row=true → ∃ j∈order,row∈firstRows j)
    (x : String → Bool) :
    ((∀ j∈order,∀ row∈firstRows j,cnfSignedTruth row (fun v => x (varmap v))=true) ∧
      (∀ row∈originalRows,row.length=3 → cnfSignedTruth row (fun v => x (varmap v))=true) ∧
      cnfShortFamilyPenalty (cnfSignedPhysicalRows varmap originalRows excluded) x=0) ↔
      ∀ row∈originalRows,cnfSignedTruth row (fun v => x (varmap v))=true := by
  rw [current_cnf_residual_zero]
  constructor
  · rintro ⟨hfirst,hcommon,hres⟩ row hm
    rcases hres row hm with he|he|he
    · obtain ⟨j,hj,hr⟩ := hex row hm he
      exact hfirst j hj row hr
    · exact hcommon row hm (by have := hlen row hm; omega)
    · exact he
  · intro h
    exact ⟨fun j hj row hr => h row (hsub j hj row hr),fun row hm _ => h row hm,
      fun row hm => Or.inr (Or.inr (h row hm))⟩

-- One shared fresh assignment checks the complete normalized original CNF energy.
theorem current_cnf_whole_finder_fresh_zero_set {N p : Nat} (names : Fin N ↪o String)
    (varmap : Nat → Fin N) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (firstRows : Fin p → List (List Int))
    (hf : ∀ j,cnfGroupPacketFeasible (coeff j) (cnfGroupMask ((firstRows j).map (cnfGroupIncidenceRow (ids j)))))
    (hs : ∀ j,∀ row∈firstRows j,∀ lit∈row,∃ i,lit.natAbs=ids j i)
    (firstOrder : List (Fin p)) (originalRows : List (List Int)) (excluded : List Int → Bool)
    (hd : originalRows.Nodup) (hl : ∀ row∈originalRows,row.Nodup)
    (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (hsub : ∀ j∈firstOrder,∀ row∈firstRows j,row∈originalRows)
    (hex : ∀ row∈originalRows,excluded row=true → ∃ j∈firstOrder,row∈firstRows j)
    (initial : PesNamedSparseState String) (used : List String)
    (hi : cnfCommonStoreReserved used initial)
    (hr : ∀ row∈originalRows,∀ lit∈row,names (varmap lit.natAbs)∈used)
    (hcoords : ∀ j∈firstOrder,∀ i,names (varmap (ids j i))∈used)
    (original : String → Bool) :
    let priorGroups := firstOrder.map firstRows
    let groups := cnfCommonFilteredFind originalRows (cnfCommonTaggedExcluded priorGroups)
    ∀ (s : Fin groups.length → Fin N) (candidates : Fin groups.length → String),
      (∀ j,names (s j)=pesFreshAuxLabels used candidates j) →
      ((∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
        pesNamedFiniteEnergy names (cnfWholeFamilyRun names varmap ids coeff firstOrder
          (cnfCommonIndexedPhysicalRows groups varmap) (cnfCommonIndexedColumn groups)
          (fun j => varmap (groups.get j).1.1) (fun j => varmap (groups.get j).1.2)
          s (List.finRange groups.length) originalRows excluded initial) x=
          pesNamedFiniteEnergy names initial original) ↔
        ∀ row∈originalRows,cnfSignedTruth row (fun v => original (names (varmap v)))=true) := by
  intro priorGroups groups s candidates halloc
  let firstStore := cnfFirstFamilyRun names varmap ids coeff firstOrder initial
  let common := cnfCommonFinderFamilyRun names varmap groups s firstStore
  let residual := cnfSignedPhysicalRows (fun v => names (varmap v)) originalRows excluded
  have hp := current_cnf_first_family_reserved names varmap ids coeff firstOrder used initial hi hcoords
  have hpSupport : ∀ u v,(firstStore.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used := by
    intro u v h
    cases he : firstStore.entries (u,v) with
    | none => simp [he] at h
    | some value => exact hp u v value he
  have hzero := current_cnf_common_finder_family_zero_set names varmap originalRows priorGroups
    hd hl hn firstStore used hr hpSupport original s candidates halloc
  have hprefix := current_cnf_first_family_energy names varmap ids coeff firstOrder initial original
  have hnfirst := current_cnf_first_family_nonnegative names varmap ids coeff firstRows hf firstOrder original
  have hfirst := current_cnf_first_family_zero names varmap ids coeff firstRows hf hs firstOrder original
  have haccount := current_cnf_normalized_guard_accounting (fun v => names (varmap v))
    originalRows firstRows firstOrder excluded hlen hsub hex original
  change (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
    pesNamedFiniteEnergy names (cnfShortFamilyRun residual common) x=
      pesNamedFiniteEnergy names initial original) ↔ _
  constructor
  · rintro ⟨x,hx,hfinal⟩
    have hc := current_cnf_common_finder_family_nonnegative names varmap groups s firstStore
      used hpSupport x original hx
    have hres := current_cnf_short_family_nonnegative residual x
    have he := current_cnf_residual_energy names varmap originalRows excluded common x
    have hcommon : pesNamedFiniteEnergy names common x=pesNamedFiniteEnergy names firstStore original := by
      change pesNamedFiniteEnergy names firstStore original=_ at hprefix
      change pesNamedFiniteEnergy names (cnfShortFamilyRun residual common) x=
        pesNamedFiniteEnergy names common x+cnfShortFamilyPenalty residual x at he
      change 0≤pesNamedFiniteEnergy names common x-pesNamedFiniteEnergy names firstStore original at hc
      omega
    have hfirstzero : cnfFirstFamilyPenalty names varmap ids coeff firstOrder original=0 := by
      change pesNamedFiniteEnergy names firstStore original=_ at hprefix
      change pesNamedFiniteEnergy names (cnfShortFamilyRun residual common) x=
        pesNamedFiniteEnergy names common x+cnfShortFamilyPenalty residual x at he
      omega
    have hreszero : cnfShortFamilyPenalty residual x=0 := by
      change pesNamedFiniteEnergy names firstStore original=_ at hprefix
      change pesNamedFiniteEnergy names (cnfShortFamilyRun residual common) x=
        pesNamedFiniteEnergy names common x+cnfShortFamilyPenalty residual x at he
      omega
    have hframe := current_cnf_residual_penalty_frame (fun v => names (varmap v)) originalRows excluded
      used x original hr hx
    exact haccount.mp ⟨hfirst.mp hfirstzero,hzero.mp ⟨x,hx,hcommon⟩,by
      change cnfShortFamilyPenalty residual x=cnfShortFamilyPenalty residual original at hframe
      exact hframe ▸ hreszero⟩
  · intro hall
    have ha := haccount.mpr hall
    have hzfirst := hfirst.mpr ha.1
    obtain ⟨x,hx,hcommon⟩ := hzero.mpr ha.2.1
    refine ⟨x,hx,?_⟩
    have hframe := current_cnf_residual_penalty_frame (fun v => names (varmap v)) originalRows excluded
      used x original hr hx
    have he := current_cnf_residual_energy names varmap originalRows excluded common x
    change pesNamedFiniteEnergy names firstStore original=_ at hprefix
    change pesNamedFiniteEnergy names common x=pesNamedFiniteEnergy names firstStore original at hcommon
    change cnfShortFamilyPenalty residual x=cnfShortFamilyPenalty residual original at hframe
    have har : cnfShortFamilyPenalty residual original=0 := ha.2.2
    change pesNamedFiniteEnergy names (cnfShortFamilyRun residual common) x=
      pesNamedFiniteEnergy names common x+cnfShortFamilyPenalty residual x at he
    omega

-- The accepted inventory constructs all physical indices and fresh equations.
theorem current_cnf_whole_inventory_fresh_zero_set {p : Nat} (used : List String) (start : Nat)
    (vm : Nat → Option String) (hv : ∀ key name,vm key=some name → name∈used)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (firstRows : Fin p → List (List Int))
    (hf : ∀ j,cnfGroupPacketFeasible (coeff j) (cnfGroupMask ((firstRows j).map (cnfGroupIncidenceRow (ids j)))))
    (hs : ∀ j,∀ row∈firstRows j,∀ lit∈row,∃ i,lit.natAbs=ids j i)
    (firstOrder : List (Fin p)) (originalRows : List (List Int)) (excluded : List Int → Bool)
    (hd : originalRows.Nodup) (hl : ∀ row∈originalRows,row.Nodup)
    (hn : ∀ row∈originalRows,∀ lit∈row,lit≠0)
    (hlen : ∀ row∈originalRows,row.length≤3)
    (hsub : ∀ j∈firstOrder,∀ row∈firstRows j,row∈originalRows)
    (hex : ∀ row∈originalRows,excluded row=true → ∃ j∈firstOrder,row∈firstRows j)
    (initial : PesNamedSparseState String) (hi : cnfCommonStoreReserved used initial)
    (hinputs : ∀ row∈originalRows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (hfirstinputs : ∀ j∈firstOrder,∀ i,∃ name,vm (ids j i)=some name)
    (original : String → Bool) :
    let priorGroups := firstOrder.map firstRows
    let groups := cnfCommonFilteredFind originalRows (cnfCommonTaggedExcluded priorGroups)
    let names := cnfCommonTraceNames used start groups.length
    let varmap := cnfCommonInventoryVarMap used start groups.length vm
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfWholeFamilyRun names varmap ids coeff firstOrder
        (cnfCommonIndexedPhysicalRows groups varmap) (cnfCommonIndexedColumn groups)
        (fun j => varmap (groups.get j).1.1) (fun j => varmap (groups.get j).1.2)
        (cnfCommonInventoryAux used start groups.length) (List.finRange groups.length)
        originalRows excluded initial) x=pesNamedFiniteEnergy names initial original) ↔
      ∀ row∈originalRows,cnfSignedTruth row (fun v => original ((vm v).getD ""))=true := by
  intro priorGroups groups names varmap
  have hr : ∀ row∈originalRows,∀ lit∈row,names (varmap lit.natAbs)∈used := by
    intro row hm lit hlit
    dsimp only [names,varmap]
    rw [cnfCommonInventoryVarMap,current_cnf_common_trace_index_varmap used start groups.length vm hv]
    obtain ⟨name,he⟩ := hinputs row hm lit hlit
    simpa only [he,Option.getD_some] using hv lit.natAbs name he
  have hc : ∀ j∈firstOrder,∀ i,names (varmap (ids j i))∈used := by
    intro j hj i
    dsimp only [names,varmap]
    rw [cnfCommonInventoryVarMap,current_cnf_common_trace_index_varmap used start groups.length vm hv]
    obtain ⟨name,he⟩ := hfirstinputs j hj i
    simpa only [he,Option.getD_some] using hv (ids j i) name he
  have h := current_cnf_whole_finder_fresh_zero_set names varmap ids coeff firstRows hf hs firstOrder
    originalRows excluded hd hl hn hlen hsub hex initial used hi hr hc original
    (cnfCommonInventoryAux used start groups.length)
    (fun j : Fin groups.length => "s" ++ toString (start+j.val))
    (current_cnf_common_trace_index_aux used start groups.length)
  simpa only [names,varmap,cnfCommonInventoryVarMap,
    current_cnf_common_trace_index_varmap used start groups.length vm hv] using h

end CryptoQUBO
