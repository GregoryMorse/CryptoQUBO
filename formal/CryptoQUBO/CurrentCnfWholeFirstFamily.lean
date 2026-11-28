module
public import CryptoQUBO.CurrentCnfCommonDictionaryTrace
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_first_incidence_truth {N : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (ids : Fin 3 → Nat) (row : List Int)
    (hs : ∀ lit∈row,∃ i,lit.natAbs=ids i) (x : String → Bool) :
    CnfSourceClause ((cnfGroupIncidenceRow ids row).map
      (fun p => (p.1,names (varmap (ids p.2))))) x ↔
      cnfSignedTruth row (fun v => x (names (varmap v)))=true := by
  rw [current_cnf_source_clause_exists]
  change (∃ p∈(cnfGroupIncidenceRow ids row).map
    (fun p => (p.1,names (varmap (ids p.2)))),Bool.xor (x p.2) p.1=true) ↔ _
  rw [cnfSignedTruth,List.any_eq_true]
  constructor
  · rintro ⟨_,hm,hv⟩
    obtain ⟨p,hp,rfl⟩ := List.mem_map.mp hm
    obtain ⟨lit,hl,i,he,rfl⟩ := (current_cnf_group_incidence_mem ids row p).mp hp
    exact ⟨lit,hl,by simpa only [he] using hv⟩
  · rintro ⟨lit,hl,hv⟩
    obtain ⟨i,he⟩ := hs lit hl
    exact ⟨(decide (lit<0),names (varmap (ids i))),List.mem_map.mpr
      ⟨(decide (lit<0),i),(current_cnf_group_incidence_mem ids row _).mpr
        ⟨lit,hl,i,he,rfl⟩,rfl⟩,by simpa only [he] using hv⟩

def cnfFirstFamilyRun {N p : Nat} (names : Fin N → String) (varmap : Nat → Fin N)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (order : List (Fin p)) (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  order.foldl (fun store j => pesNamedEmissionEventRun store
    (cnfGroupPacketEvents (coeff j) (names (varmap (ids j 0)))
      (names (varmap (ids j 1))) (names (varmap (ids j 2))))) initial

def cnfFirstFamilyPenalty {N p : Nat} (names : Fin N → String) (varmap : Nat → Fin N)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (order : List (Fin p)) (x : String → Bool) : Int :=
  (order.map (fun j => cnfGroupPacketEnergy (coeff j) (x (names (varmap (ids j 0))))
    (x (names (varmap (ids j 1)))) (x (names (varmap (ids j 2)))))).sum

theorem current_cnf_first_family_energy {N p : Nat} (names : Fin N ↪o String)
    (varmap : Nat → Fin N) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (order : List (Fin p)) (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfFirstFamilyRun names varmap ids coeff order initial) x=
      pesNamedFiniteEnergy names initial x+cnfFirstFamilyPenalty names varmap ids coeff order x := by
  induction order generalizing initial with
  | nil => simp [cnfFirstFamilyRun,cnfFirstFamilyPenalty]
  | cons j rest ih =>
    change pesNamedFiniteEnergy names (cnfFirstFamilyRun names varmap ids coeff rest
      (pesNamedEmissionEventRun initial (cnfGroupPacketEvents (coeff j)
        (names (varmap (ids j 0))) (names (varmap (ids j 1))) (names (varmap (ids j 2)))))) x=_
    rw [ih,current_cnf_group_packet_sparse]
    simp only [cnfFirstFamilyPenalty,List.map_cons,List.sum_cons]
    omega

theorem current_cnf_first_family_nonnegative {N p : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (rows : Fin p → List (List Int))
    (hf : ∀ j,cnfGroupPacketFeasible (coeff j) (cnfGroupMask ((rows j).map (cnfGroupIncidenceRow (ids j)))))
    (order : List (Fin p)) (x : String → Bool) :
    0≤cnfFirstFamilyPenalty names varmap ids coeff order x := by
  apply List.sum_nonneg
  intro value hv
  obtain ⟨j,_,rfl⟩ := List.mem_map.mp hv
  exact (current_cnf_group_feasible_energy _ _ (hf j) _ _ _).1

theorem current_cnf_first_family_zero {N p : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (rows : Fin p → List (List Int))
    (hf : ∀ j,cnfGroupPacketFeasible (coeff j) (cnfGroupMask ((rows j).map (cnfGroupIncidenceRow (ids j)))))
    (hs : ∀ j,∀ row∈rows j,∀ lit∈row,∃ i,lit.natAbs=ids j i)
    (order : List (Fin p)) (x : String → Bool) :
    cnfFirstFamilyPenalty names varmap ids coeff order x=0 ↔
      ∀ j∈order,∀ row∈rows j,cnfSignedTruth row (fun v => x (names (varmap v)))=true := by
  induction order with
  | nil => simp [cnfFirstFamilyPenalty]
  | cons j rest ih =>
    have hc := current_cnf_group_feasible_clauses (coeff j)
      ((rows j).map (cnfGroupIncidenceRow (ids j))) (hf j) (fun i => names (varmap (ids j i))) x
    have hz : cnfGroupPacketEnergy (coeff j) (x (names (varmap (ids j 0))))
        (x (names (varmap (ids j 1)))) (x (names (varmap (ids j 2))))=0 ↔
        ∀ row∈rows j,cnfSignedTruth row (fun v => x (names (varmap v)))=true := by
      rw [hc.2]
      simp only [List.forall_mem_map]
      constructor
      · intro h row hm
        exact (current_cnf_first_incidence_truth names varmap (ids j) row (hs j row hm) x).mp (h row hm)
      · intro h row hm
        exact (current_cnf_first_incidence_truth names varmap (ids j) row (hs j row hm) x).mpr (h row hm)
    have hn := current_cnf_first_family_nonnegative names varmap ids coeff rows hf rest x
    change cnfGroupPacketEnergy (coeff j) (x (names (varmap (ids j 0))))
      (x (names (varmap (ids j 1)))) (x (names (varmap (ids j 2))))+
        cnfFirstFamilyPenalty names varmap ids coeff rest x=0 ↔ _
    have he : cnfGroupPacketEnergy (coeff j) (x (names (varmap (ids j 0))))
        (x (names (varmap (ids j 1)))) (x (names (varmap (ids j 2))))+
          cnfFirstFamilyPenalty names varmap ids coeff rest x=0 ↔
        cnfGroupPacketEnergy (coeff j) (x (names (varmap (ids j 0))))
          (x (names (varmap (ids j 1)))) (x (names (varmap (ids j 2))))=0 ∧
          cnfFirstFamilyPenalty names varmap ids coeff rest x=0 := by omega
    rw [he,hz,ih]
    simp only [List.forall_mem_cons]

theorem current_cnf_first_family_reserved {N p : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (order : List (Fin p)) (used : List String) (initial : PesNamedSparseState String)
    (hi : cnfCommonStoreReserved used initial)
    (hr : ∀ j∈order,∀ i,names (varmap (ids j i))∈used) :
    cnfCommonStoreReserved used (cnfFirstFamilyRun names varmap ids coeff order initial) := by
  induction order generalizing initial with
  | nil => exact hi
  | cons j rest ih =>
    apply ih
    · apply current_cnf_common_named_run_reserved used initial hi
      intro event hm
      have ha := hr j (by simp) 0
      have hb := hr j (by simp) 1
      have hc := hr j (by simp) 2
      unfold cnfGroupPacketEvents at hm
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨ha,ha⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨hb,hb⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨hc,hc⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨ha,hb⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨ha,hc⟩
      rcases List.mem_cons.mp hm with rfl|hm
      · exact ⟨hb,hc⟩
      have he := List.mem_singleton.mp hm
      subst event
      exact trivial
    · intro k hk i
      exact hr k (List.mem_cons_of_mem j hk) i

theorem current_cnf_first_family_penalty_frame {N p : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (order : List (Fin p)) (used : List String) (x original : String → Bool)
    (hr : ∀ j∈order,∀ i,names (varmap (ids j i))∈used)
    (hx : ∀ name∈used,x name=original name) :
    cnfFirstFamilyPenalty names varmap ids coeff order x=
      cnfFirstFamilyPenalty names varmap ids coeff order original := by
  unfold cnfFirstFamilyPenalty
  congr 1
  apply List.map_congr_left
  intro j hj
  rw [hx _ (hr j hj 0),hx _ (hr j hj 1),hx _ (hr j hj 2)]

end CryptoQUBO
