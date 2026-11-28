module
public import CryptoQUBO.CurrentCnfShortNamedEnergy
public import CryptoQUBO.CurrentCnfFull30JointWitness
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfFirstNamedPenalty {p : Nat} (vm : Nat → Option String)
    (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (order : List (Fin p)) (x : String → Bool) : Int :=
  (order.map (fun j => cnfGroupPacketEnergy (coeff j) (x ((vm (ids j 0)).getD ""))
    (x ((vm (ids j 1)).getD "")) (x ((vm (ids j 2)).getD "")))).sum

theorem current_cnf_first_named_packet_energy {N : Nat} (names : Fin N ↪o String)
    (coeff : Fin 7 → Int) (a b c : String)
    (ha : ∃ i,names i=a) (hb : ∃ i,names i=b) (hc : ∃ i,names i=c)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial (cnfGroupPacketEvents coeff a b c)) x=
      pesNamedFiniteEnergy names initial x+cnfGroupPacketEnergy coeff (x a) (x b) (x c) := by
  obtain ⟨ia,rfl⟩ := ha
  obtain ⟨ib,rfl⟩ := hb
  obtain ⟨ic,rfl⟩ := hc
  exact current_cnf_group_packet_sparse names coeff ia ib ic initial x

theorem current_cnf_first_named_energy {N p : Nat} (names : Fin N ↪o String)
    (vm : Nat → Option String) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (order : List (Fin p)) (hcover : ∀ j∈order,∀ k,∃ i,names i=(vm (ids j k)).getD "")
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfFirstDictionaryRun vm ids coeff order initial) x=
      pesNamedFiniteEnergy names initial x+cnfFirstNamedPenalty vm ids coeff order x := by
  induction order generalizing initial with
  | nil => simp [cnfFirstDictionaryRun,cnfFirstNamedPenalty]
  | cons j rest ih =>
    change pesNamedFiniteEnergy names (cnfFirstDictionaryRun vm ids coeff rest
      (pesNamedEmissionEventRun initial (cnfGroupPacketEvents (coeff j) _ _ _))) x=_
    rw [ih (fun k hk => hcover k (List.mem_cons_of_mem j hk)),
      current_cnf_first_named_packet_energy names _ _ _ _ (hcover j List.mem_cons_self 0)
        (hcover j List.mem_cons_self 1) (hcover j List.mem_cons_self 2)]
    simp only [cnfFirstNamedPenalty,List.map_cons,List.sum_cons]
    omega

theorem current_cnf_first_named_incidence_truth (vm : Nat → String) (ids : Fin 3 → Nat)
    (row : List Int) (hs : ∀ lit∈row,∃ i,lit.natAbs=ids i) (x : String → Bool) :
    CnfSourceClause ((cnfGroupIncidenceRow ids row).map (fun p => (p.1,vm (ids p.2)))) x ↔
      cnfSignedTruth row (fun v => x (vm v))=true := by
  rw [current_cnf_source_clause_exists]
  change (∃ p∈(cnfGroupIncidenceRow ids row).map (fun p => (p.1,vm (ids p.2))),
    Bool.xor (x p.2) p.1=true) ↔ _
  rw [cnfSignedTruth,List.any_eq_true]
  constructor
  · rintro ⟨_,hm,hv⟩
    obtain ⟨p,hp,rfl⟩ := List.mem_map.mp hm
    obtain ⟨lit,hl,i,he,rfl⟩ := (current_cnf_group_incidence_mem ids row p).mp hp
    exact ⟨lit,hl,by simpa only [he] using hv⟩
  · rintro ⟨lit,hl,hv⟩
    obtain ⟨i,he⟩ := hs lit hl
    exact ⟨(decide (lit<0),vm (ids i)),List.mem_map.mpr
      ⟨(decide (lit<0),i),(current_cnf_group_incidence_mem ids row _).mpr
        ⟨lit,hl,i,he,rfl⟩,rfl⟩,by simpa only [he] using hv⟩

theorem current_cnf_first_named_penalty_correct {p : Nat}
    (vm : Nat → Option String) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (rows : Fin p → List (List Int))
    (hf : ∀ j,cnfGroupPacketFeasible (coeff j) (cnfGroupMask ((rows j).map (cnfGroupIncidenceRow (ids j)))))
    (hs : ∀ j,∀ row∈rows j,∀ lit∈row,∃ i,lit.natAbs=ids j i)
    (order : List (Fin p)) (x : String → Bool) :
    0≤cnfFirstNamedPenalty vm ids coeff order x ∧
      (cnfFirstNamedPenalty vm ids coeff order x=0 ↔
        ∀ j∈order,∀ row∈rows j,cnfSignedTruth row (fun v => x ((vm v).getD ""))=true) := by
  have hc : ∀ j,0≤cnfGroupPacketEnergy (coeff j) (x ((vm (ids j 0)).getD ""))
      (x ((vm (ids j 1)).getD "")) (x ((vm (ids j 2)).getD "")) ∧
      (cnfGroupPacketEnergy (coeff j) (x ((vm (ids j 0)).getD ""))
        (x ((vm (ids j 1)).getD "")) (x ((vm (ids j 2)).getD ""))=0 ↔
        ∀ row∈rows j,cnfSignedTruth row (fun v => x ((vm v).getD ""))=true) := by
    intro j
    have h := current_cnf_group_feasible_clauses (coeff j) _ (hf j)
      (fun i => (vm (ids j i)).getD "") x
    refine ⟨h.1,?_⟩
    rw [h.2]
    simp only [List.forall_mem_map]
    exact forall_congr' (fun row => forall_congr' (fun hr =>
      current_cnf_first_named_incidence_truth (fun v => (vm v).getD "") (ids j) row (hs j row hr) x))
  induction order with
  | nil => simp [cnfFirstNamedPenalty]
  | cons j rest ih =>
    change 0≤cnfGroupPacketEnergy (coeff j) _ _ _+cnfFirstNamedPenalty vm ids coeff rest x ∧ _
    refine ⟨add_nonneg (hc j).1 ih.1,?_⟩
    have hz : cnfGroupPacketEnergy (coeff j) (x ((vm (ids j 0)).getD ""))
        (x ((vm (ids j 1)).getD "")) (x ((vm (ids j 2)).getD ""))+
        cnfFirstNamedPenalty vm ids coeff rest x=0 ↔
        cnfGroupPacketEnergy (coeff j) (x ((vm (ids j 0)).getD ""))
          (x ((vm (ids j 1)).getD "")) (x ((vm (ids j 2)).getD ""))=0 ∧
          cnfFirstNamedPenalty vm ids coeff rest x=0 := by have := (hc j).1;omega
    change (_+cnfFirstNamedPenalty vm ids coeff rest x=0) ↔ _
    rw [hz,(hc j).2,ih.2]
    simp only [List.forall_mem_cons]

theorem current_cnf_first_named_reserved {p : Nat} (used : List String)
    (vm : Nat → Option String) (ids : Fin p → Fin 3 → Nat) (coeff : Fin p → Fin 7 → Int)
    (order : List (Fin p)) (hr : ∀ j∈order,∀ i,(vm (ids j i)).getD ""∈used)
    (initial : PesNamedSparseState String) (hi : cnfCommonStoreReserved used initial) :
    cnfCommonStoreReserved used (cnfFirstDictionaryRun vm ids coeff order initial) := by
  induction order generalizing initial with
  | nil => exact hi
  | cons j rest ih =>
    apply ih (fun k hk => hr k (List.mem_cons_of_mem j hk))
    apply current_cnf_common_named_run_reserved used initial hi
    change ∀ event∈cnfGroupPacketEvents (coeff j) ((vm (ids j 0)).getD "")
      ((vm (ids j 1)).getD "") ((vm (ids j 2)).getD ""),
      (match event with | .inl _ => True | .inr (_,a,b) => a∈used ∧ b∈used)
    intro event hm
    have ha := hr j List.mem_cons_self 0
    have hb := hr j List.mem_cons_self 1
    have hc := hr j List.mem_cons_self 2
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
    trivial

end CryptoQUBO
