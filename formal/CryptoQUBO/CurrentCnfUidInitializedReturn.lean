module
public import CryptoQUBO.CurrentPesReservationIdentityCodec
public import CryptoQUBO.CurrentPesGlobalReservation
public import CryptoQUBO.CurrentCnfFormmapRawEntry
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesReservationUidSingle {H : Nat} (graph : Fin H → PesReservationObject H)
    (uid : Fin H ↪ Nat) (heap : Nat → PesReservationUidObject) (root : Fin H)
    (initial : Finset String) : Finset String :=
  (pesReservationUidRun heap (pesReservationPotential graph ⟨[root],∅,initial⟩)
    ([uid root],∅,initial)).2.2

theorem current_pes_reservation_uid_single {H : Nat} (graph : Fin H → PesReservationObject H)
    (uid : Fin H ↪ Nat) (heap : Nat → PesReservationUidObject)
    (hp : ∀ node,heap (uid node)=pesReservationUidObject uid (graph node))
    (root : Fin H) (initial : Finset String) :
    pesReservationUidSingle graph uid heap root initial=pesCallerReserveMany graph [root] initial := by
  have h := current_pes_reservation_uid_run graph uid heap hp
    (pesReservationPotential graph ⟨[root],∅,initial⟩) ⟨[root],∅,initial⟩
  exact congrArg (fun s : PesReservationUidState => s.2.2) h

theorem current_cnf_uid_initial_guards
    {H0 H1 H2 : Nat}
    (g0 : Fin H0 → PesReservationObject H0) (u0 : Fin H0 ↪ Nat)
    (p0 : Nat → PesReservationUidObject)
    (hp0 : ∀ node,p0 (u0 node)=pesReservationUidObject u0 (g0 node)) (r0 : Fin H0)
    (g1 : Fin H1 → PesReservationObject H1) (u1 : Fin H1 ↪ Nat)
    (p1 : Nat → PesReservationUidObject)
    (hp1 : ∀ node,p1 (u1 node)=pesReservationUidObject u1 (g1 node)) (r1 : Fin H1)
    (g2 : Fin H2 → PesReservationObject H2) (u2 : Fin H2 ↪ Nat)
    (p2 : Nat → PesReservationUidObject)
    (hp2 : ∀ node,p2 (u2 node)=pesReservationUidObject u2 (g2 node)) (r2 : Fin H2)
    (initial : Finset String)
    (bindings : List (Nat × String)) (preMaps : List MixedSourceMap)
    (preRows : List (List String × List String))
    (hvar : PesCallerVarmapGraph g0 r0 (bindings.map Prod.snd))
    (hrows : PesCallerQuboRowsGraph g2 r2 preRows)
    (hwires : ∀ map∈preMaps,∀ name∈mixedSourceWires map,
      ∃ row∈preRows,name∈row.1++row.2)
 :
    let used0 := pesReservationUidSingle g0 u0 p0 r0 initial
    let used1 := pesReservationUidSingle g1 u1 p1 r1 used0
    let usedSet := pesReservationUidSingle g2 u2 p2 r2 used1
    let used := usedSet.toList
    (∀ key,cnfSourceBindingMap bindings key≠none ↔ key∈bindings.map Prod.fst) ∧
    (∀ key name,cnfSourceBindingMap bindings key=some name → name∈used) ∧
    (∀ map∈preMaps,∀ name∈mixedSourceWires map,name∈used) ∧
    initial⊆usedSet := by
  intro used0 used1 usedSet used
  have h0 := current_pes_reservation_uid_single g0 u0 p0 hp0 r0 initial
  have h1 := current_pes_reservation_uid_single g1 u1 p1 hp1 r1 used0
  have h2 := current_pes_reservation_uid_single g2 u2 p2 hp2 r2 used1
  have hm0 : initial⊆used0 := by rw [show used0=_ from h0];exact current_pes_caller_reserve_many_mono g0 [r0] initial
  have hm1 : used0⊆used1 := by rw [show used1=_ from h1];exact current_pes_caller_reserve_many_mono g1 [r1] used0
  have hm2 : used1⊆usedSet := by rw [show usedSet=_ from h2];exact current_pes_caller_reserve_many_mono g2 [r2] used1
  have hv : ∀ name∈bindings.map Prod.snd,name∈used := by
    intro name hn
    apply Finset.mem_toList.mpr
    apply hm2
    apply hm1
    rw [show used0=_ from h0]
    exact current_pes_global_varmap_reserved g0 [r0] initial r0 _ (by simp) hvar name hn
  refine ⟨?_,?_,?_,fun name hn => hm2 (hm1 (hm0 hn))⟩
  · intro key
    simpa only [cnfSourceBindingMap,ne_eq,not_true_eq_false,false_or] using
      current_cnf_numeric_entries_run_domain (fun _ => none) bindings key
  · apply current_cnf_numeric_entries_run_reserved (fun _ => none) bindings
    · intro key name h
      cases h
    · intro entry he
      exact hv entry.2 (List.mem_map.mpr ⟨entry,he,rfl⟩)
  · intro map hm name hn
    obtain ⟨row,hr,hw⟩ := hwires map hm name hn
    apply Finset.mem_toList.mpr
    rw [show usedSet=_ from h2]
    exact current_pes_global_rows_reserved g2 [r2] used1 r2 preRows (by simp) hrows row hr name hw

theorem current_cnf_formmap_uid_initialized_return_total
    (limit : Option Nat) (hl : ∀ bound,limit=some bound → 3≤bound)
    {H0 H1 H2 : Nat}
    (g0 : Fin H0 → PesReservationObject H0) (u0 : Fin H0 ↪ Nat)
    (p0 : Nat → PesReservationUidObject)
    (hp0 : ∀ node,p0 (u0 node)=pesReservationUidObject u0 (g0 node)) (r0 : Fin H0)
    (g1 : Fin H1 → PesReservationObject H1) (u1 : Fin H1 ↪ Nat)
    (p1 : Nat → PesReservationUidObject)
    (hp1 : ∀ node,p1 (u1 node)=pesReservationUidObject u1 (g1 node)) (r1 : Fin H1)
    (g2 : Fin H2 → PesReservationObject H2) (u2 : Fin H2 ↪ Nat)
    (p2 : Nat → PesReservationUidObject)
    (hp2 : ∀ node,p2 (u2 node)=pesReservationUidObject u2 (g2 node)) (r2 : Fin H2)
    (initial : Finset String)
    (bindings : List (Nat × String)) (preMaps : List MixedSourceMap)
    (preRows : List (List String × List String))
    (hvar : PesCallerVarmapGraph g0 r0 (bindings.map Prod.snd))
    (hrows : PesCallerQuboRowsGraph g2 r2 preRows)
    (hwires : ∀ map∈preMaps,∀ name∈mixedSourceWires map,
      ∃ row∈preRows,name∈row.1++row.2)
    (hpreProviders : ∀ map∈preMaps,MixedSourceProvider map)
    (order : Finset Nat → List CnfFormmapBucket → List CnfFormmapBucket)
    (ho : ∀ fm bs,(order fm bs).Perm bs)
    (sortRows : List (List Int) → List (List Int)) (hs : ∀ rs,(sortRows rs).Perm rs)
    (formmaps : List (Finset Nat)) (raw : List (List Int))
    (hn : ∀ row∈raw,∀ lit∈row,lit≠0)
    (hbound : ∀ row∈raw,∀ lit∈row,lit.natAbs∈bindings.map Prod.fst)
    (keys : List (Finset Int)) (hkeys : keys.Perm (cnfNormalizationKeys raw))
    (enumerate : Finset Int → List Int)
    (herepr : ∀ key∈keys,(enumerate key).toFinset=key)
    (henodup : ∀ key∈keys,(enumerate key).Nodup)
    (vectors : (group : List (List Int)) → CnfFormmapVectorEncoding group)
    (cached : (group : List (List Int)) → Assignment (cnfFormmapGroupOrder group).length → Bool)
    (hk : ∀ group∈(cnfFormmapFindRows order sortRows formmaps (cnfNormalizeWithKeys keys enumerate)).1,
      (cnfNaryTruthMask _ (cached group),(cnfFormmapGroupOrder group).length)=
      (cnfNaryTruthMask _ (cnfFormmapSortedFunction group),(cnfFormmapGroupOrder group).length))
    (hcert : ∀ group∈(cnfFormmapFindRows order sortRows formmaps (cnfNormalizeWithKeys keys enumerate)).1,
      ilpFixedReturnCheck (vectors group).2.2 (vectors group).2.1 (cached group)=true) :
    let used0 := pesReservationUidSingle g0 u0 p0 r0 initial
    let used1 := pesReservationUidSingle g1 u1 p1 r1 used0
    let usedSet := pesReservationUidSingle g2 u2 p2 r2 used1
    let used := usedSet.toList
    let vm := cnfSourceBindingMap bindings
    let oldKeys := bindings.map Prod.fst
    let rows := cnfNormalizeWithKeys keys enumerate
    let groups := (cnfFormmapFindRows order sortRows formmaps rows).1
    let encoding := fun group => cnfFormmapVectorAsEncoding group (cnfFormmapNormalizedVector group (vectors group))
    let maps := preMaps++groups.map (cnfFormmapEncodedMap vm encoding)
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
  intro used0 used1 usedSet used vm oldKeys rows groups encoding maps residual base longRows shortRows
  have hg := current_cnf_uid_initial_guards g0 u0 p0 hp0 r0 g1 u1 p1 hp1 r1
    g2 u2 p2 hp2 r2 initial bindings preMaps preRows hvar hrows hwires
  have hi : ∀ row∈raw,∀ lit∈row,∃ name,vm lit.natAbs=some name ∧ name∈used := by
    intro row hr lit ht
    have hd := (hg.1 lit.natAbs).mpr (hbound row hr lit ht)
    cases he : vm lit.natAbs with
    | none => exact False.elim (hd he)
    | some name => exact ⟨name,rfl,hg.2.1 _ _ he⟩
  have hnrm := current_cnf_normalized_residual_input_guards used vm raw keys hkeys enumerate
    herepr henodup hn hi
  obtain ⟨operations,he,variableKeys,hnd,hd,N,names,hcover,hcorrect⟩ :=
    current_cnf_formmap_fixed_checked_return_total limit hl used vm oldKeys
      (fun key h => (hg.1 key).mp h) hg.2.1 preMaps hg.2.2.1 hpreProviders
      order ho sortRows hs formmaps rows hnrm.1 hnrm.2.1 hnrm.2.2.1 hnrm.2.2.2
      vectors cached hk hcert
  refine ⟨operations,he,variableKeys,hnd,hd,N,names,hcover,?_⟩
  intro original
  have h := hcorrect original
  simpa only [rows,current_cnf_normalize_with_keys_truth raw keys hkeys enumerate herepr] using h

end CryptoQUBO
