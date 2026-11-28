module
public import CryptoQUBO.CurrentCnfCommonTraceFoldBridge
public import CryptoQUBO.CurrentCnfCommonFreshZeroSet
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_named_group_energy {N : Nat} (names : Fin N ↪o String)
    (a b aux : String) (rows : List (Fin 8 × String)) (column : Fin 10)
    (initial : PesNamedSparseState String) (x : String → Bool)
    (ha : ∃ i,names i=a) (hb : ∃ i,names i=b) (hs : ∃ i,names i=aux)
    (hr : ∀ row∈rows,∃ i,names i=row.2) :
    pesNamedFiniteEnergy names (cnfCommonNamedGroupRun a b aux rows column initial) x=
      pesNamedFiniteEnergy names initial x+
        cnfCommonAuxGroupEnergy (rows.map (fun row => (row.1,x row.2)))
          (fun kind => cnfCommonAuxPacketAt kind column) (x a) (x b) (x aux) := by
  obtain ⟨ia,rfl⟩ := ha
  obtain ⟨ib,rfl⟩ := hb
  obtain ⟨is,rfl⟩ := hs
  induction rows generalizing initial with
  | nil => simp [cnfCommonNamedGroupRun,cnfCommonAuxGroupEnergy]
  | cons row rest ih =>
    obtain ⟨ic,hic⟩ := hr row (by simp)
    change pesNamedFiniteEnergy names (cnfCommonNamedGroupRun _ _ _ rest column
      (pesNamedEmissionEventRun initial (cnfCommonAuxEvents (cnfCommonAuxPacketAt row.1 column)
        (names ia) (names ib) row.2 (names is)))) x=_
    rw [ih _ (fun r hm => hr r (List.mem_cons_of_mem row hm)),←hic,
      current_cnf_common_aux_sparse_energy]
    simp only [List.map_cons,cnfCommonAuxGroupEnergy,List.sum_cons]
    rw [hic]
    omega

theorem current_cnf_common_named_group_selected {N : Nat} (names : Fin N ↪o String)
    (a b aux : String) (rows : List (Fin 8 × String)) (column : Fin 10)
    (initial : PesNamedSparseState String) (x : String → Bool)
    (ha : ∃ i,names i=a) (hb : ∃ i,names i=b) (hs : ∃ i,names i=aux)
    (hr : ∀ row∈rows,∃ i,names i=row.2)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column) :
    0≤pesNamedFiniteEnergy names (cnfCommonNamedGroupRun a b aux rows column initial) x-
      pesNamedFiniteEnergy names initial x ∧
    (pesNamedFiniteEnergy names (cnfCommonNamedGroupRun a b aux rows column initial) x=
      pesNamedFiniteEnergy names initial x →
      ∀ row∈rows,cnfCommonAuxTruth row.1 (x a) (x b) (x row.2)=true) := by
  have hc' : cnfCommonAuxChoice ((rows.map (fun row => (row.1,x row.2))).map Prod.fst)=some column := by
    simpa only [List.map_map,Function.comp_def] using hc
  have he := current_cnf_common_choice_group_energy _ column hc' (x a) (x b)
  rw [current_cnf_common_named_group_energy names a b aux rows column initial x ha hb hs hr]
  constructor
  · have hn := he.1 (x aux)
    omega
  · intro hz row hm
    have hg : cnfCommonAuxGroupEnergy (rows.map (fun row => (row.1,x row.2)))
        (fun kind => cnfCommonAuxPacketAt kind column) (x a) (x b) (x aux)=0 := by omega
    exact (he.2.mp ⟨x aux,hg⟩) (row.1,x row.2) (List.mem_map.mpr ⟨row,hm,rfl⟩)

theorem current_cnf_common_named_group_prescribed_zero {N : Nat} (names : Fin N ↪o String)
    (a b aux : String) (rows : List (Fin 8 × String)) (column : Fin 10)
    (initial : PesNamedSparseState String) (x : String → Bool)
    (ha : ∃ i,names i=a) (hb : ∃ i,names i=b) (hs : ∃ i,names i=aux)
    (hr : ∀ row∈rows,∃ i,names i=row.2)
    (hc : cnfCommonAuxChoice (rows.map Prod.fst)=some column)
    (hw : x aux=cnfCommonAuxSub column (x a) (x b))
    (ht : ∀ row∈rows,cnfCommonAuxTruth row.1 (x a) (x b) (x row.2)=true) :
    pesNamedFiniteEnergy names (cnfCommonNamedGroupRun a b aux rows column initial) x=
      pesNamedFiniteEnergy names initial x := by
  have hc' : cnfCommonAuxChoice ((rows.map (fun row => (row.1,x row.2))).map Prod.fst)=some column := by
    simpa only [List.map_map,Function.comp_def] using hc
  have ht' : ∀ row∈rows.map (fun row => (row.1,x row.2)),
      cnfCommonAuxTruth row.1 (x a) (x b) row.2=true := by
    intro row hm
    obtain ⟨r,hr,rfl⟩ := List.mem_map.mp hm
    exact ht r hr
  have hz := current_cnf_common_choice_prescribed_zero _ column hc' (x a) (x b) ht'
  rw [current_cnf_common_named_group_energy names a b aux rows column initial x ha hb hs hr,hw,hz,add_zero]

end CryptoQUBO
