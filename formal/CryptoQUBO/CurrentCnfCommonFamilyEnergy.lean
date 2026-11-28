module
public import CryptoQUBO.CurrentCnfCommonInitializedEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonFamilyRun {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (a b s : Fin m → Fin N) (order : List (Fin m)) (initial : PesNamedSparseState String) :
    PesNamedSparseState String :=
  order.foldl (fun store j => cnfCommonGroupSparseRun names (rows j)
    (fun kind => cnfCommonAuxPacketAt kind (columns j)) (a j) (b j) (s j) store) initial

def cnfCommonFamilyPenalty {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (a b s : Fin m → Fin N) (order : List (Fin m)) (x : String → Bool) : Int :=
  (order.map (fun j => cnfCommonAuxGroupEnergy (cnfCommonGroupBitRows names (rows j) x)
    (fun kind => cnfCommonAuxPacketAt kind (columns j))
    (x (names (a j))) (x (names (b j))) (x (names (s j))))).sum

def cnfCommonFamilyTruth {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (a b : Fin m → Fin N)
    (order : List (Fin m)) (x : String → Bool) : Prop :=
  ∀ j∈order,∀ row∈rows j,
    cnfCommonAuxTruth row.1 (x (names (a j))) (x (names (b j))) (x (names row.2))=true

theorem current_cnf_common_family_energy {N m : Nat} (names : Fin N ↪o String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (a b s : Fin m → Fin N) (order : List (Fin m)) (initial : PesNamedSparseState String)
    (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfCommonFamilyRun names rows columns a b s order initial) x=
      pesNamedFiniteEnergy names initial x+cnfCommonFamilyPenalty names rows columns a b s order x := by
  induction order generalizing initial with
  | nil => simp [cnfCommonFamilyRun,cnfCommonFamilyPenalty]
  | cons j rest ih =>
    change pesNamedFiniteEnergy names (cnfCommonFamilyRun names rows columns a b s rest
      (cnfCommonGroupSparseRun names (rows j) (fun kind => cnfCommonAuxPacketAt kind (columns j))
        (a j) (b j) (s j) initial)) x=_
    rw [ih,current_cnf_common_group_sparse_energy]
    simp only [cnfCommonFamilyPenalty,List.map_cons,List.sum_cons]
    omega

theorem current_cnf_common_family_nonnegative {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (hc : ∀ j,cnfCommonAuxChoice ((rows j).map Prod.fst)=some (columns j))
    (a b s : Fin m → Fin N) (order : List (Fin m)) (x : String → Bool) :
    0≤cnfCommonFamilyPenalty names rows columns a b s order x := by
  apply List.sum_nonneg
  intro e he
  obtain ⟨j,_,rfl⟩ := List.mem_map.mp he
  have hchoice : cnfCommonAuxChoice ((cnfCommonGroupBitRows names (rows j) x).map Prod.fst)=some (columns j) := by
    simpa only [current_cnf_common_group_bit_kinds] using hc j
  exact (current_cnf_common_choice_group_energy _ (columns j) hchoice _ _).1 (x (names (s j)))

theorem current_cnf_common_family_zero_truth {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (hc : ∀ j,cnfCommonAuxChoice ((rows j).map Prod.fst)=some (columns j))
    (a b s : Fin m → Fin N) (order : List (Fin m)) (x : String → Bool)
    (hz : cnfCommonFamilyPenalty names rows columns a b s order x=0) :
    cnfCommonFamilyTruth names rows a b order x := by
  induction order with
  | nil => simp [cnfCommonFamilyTruth]
  | cons j rest ih =>
    have hchoice : cnfCommonAuxChoice ((cnfCommonGroupBitRows names (rows j) x).map Prod.fst)=some (columns j) := by
      simpa only [current_cnf_common_group_bit_kinds] using hc j
    have hn := (current_cnf_common_choice_group_energy _ (columns j) hchoice
      (x (names (a j))) (x (names (b j)))).1 (x (names (s j)))
    have ht := current_cnf_common_family_nonnegative names rows columns hc a b s rest x
    have hadd : cnfCommonAuxGroupEnergy (cnfCommonGroupBitRows names (rows j) x)
        (fun kind => cnfCommonAuxPacketAt kind (columns j))
        (x (names (a j))) (x (names (b j))) (x (names (s j)))+
          cnfCommonFamilyPenalty names rows columns a b s rest x=0 := by
      simpa only [cnfCommonFamilyPenalty,List.map_cons,List.sum_cons] using hz
    have hj : cnfCommonAuxGroupEnergy (cnfCommonGroupBitRows names (rows j) x)
        (fun kind => cnfCommonAuxPacketAt kind (columns j))
        (x (names (a j))) (x (names (b j))) (x (names (s j)))=0 := by omega
    have hrest := ih (by omega)
    have htruth := (current_cnf_common_choice_group_energy _ (columns j) hchoice
      (x (names (a j))) (x (names (b j)))).2.mp ⟨x (names (s j)),hj⟩
    intro k hk row hr
    rcases List.mem_cons.mp hk with rfl|hk
    · exact htruth (row.1,x (names row.2)) (List.mem_map.mpr ⟨row,hr,rfl⟩)
    · exact hrest k hk row hr

theorem current_cnf_common_family_prescribed_zero {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (hc : ∀ j,cnfCommonAuxChoice ((rows j).map Prod.fst)=some (columns j))
    (a b s : Fin m → Fin N) (order : List (Fin m)) (x : String → Bool)
    (hw : ∀ j,x (names (s j))=cnfCommonAuxSub (columns j) (x (names (a j))) (x (names (b j))))
    (ht : cnfCommonFamilyTruth names rows a b order x) :
    cnfCommonFamilyPenalty names rows columns a b s order x=0 := by
  apply List.sum_eq_zero
  intro e he
  obtain ⟨j,hj,rfl⟩ := List.mem_map.mp he
  have hchoice : cnfCommonAuxChoice ((cnfCommonGroupBitRows names (rows j) x).map Prod.fst)=some (columns j) := by
    simpa only [current_cnf_common_group_bit_kinds] using hc j
  rw [hw j]
  apply current_cnf_common_choice_prescribed_zero _ (columns j) hchoice
  intro row hr
  obtain ⟨original,ho,rfl⟩ := List.mem_map.mp hr
  exact ht j hj original ho

end CryptoQUBO
