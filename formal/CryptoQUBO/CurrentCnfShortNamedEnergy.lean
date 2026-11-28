module
public import CryptoQUBO.CurrentCnfCommonJointStep
public import CryptoQUBO.CurrentCnfWholeResidualEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_named_clause_preimage {N : Nat} (names : Fin N → String)
    (clause : List (Bool × String)) (hcover : ∀ p∈clause,∃ i,names i=p.2) :
    ∃ physical : List (Bool × Fin N),physical.map (fun p => (p.1,names p.2))=clause := by
  induction clause with
  | nil => exact ⟨[],rfl⟩
  | cons p rest ih =>
    obtain ⟨i,hi⟩ := hcover p List.mem_cons_self
    obtain ⟨physical,hp⟩ := ih (fun q hq => hcover q (List.mem_cons_of_mem p hq))
    exact ⟨(p.1,i)::physical,by simp only [List.map_cons,hi,hp]⟩

theorem current_cnf_short_named_sparse_energy {N : Nat} (names : Fin N ↪o String)
    (excluded : Bool) (clause : List (Bool × String))
    (hcover : ∀ p∈clause,∃ i,names i=p.2)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial (cnfShortEvents excluded clause)) x=
      pesNamedFiniteEnergy names initial x+cnfShortPenalty excluded clause x := by
  obtain ⟨physical,hp⟩ := current_cnf_named_clause_preimage names clause hcover
  rw [←hp]
  exact current_cnf_short_sparse_energy names excluded physical initial x

theorem current_cnf_short_named_family_energy {N : Nat} (names : Fin N ↪o String)
    (rows : List (Bool × List (Bool × String)))
    (hcover : ∀ row∈rows,∀ p∈row.2,∃ i,names i=p.2)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfShortFamilyRun rows initial) x=
      pesNamedFiniteEnergy names initial x+cnfShortFamilyPenalty rows x := by
  induction rows generalizing initial with
  | nil => simp [cnfShortFamilyRun,cnfShortFamilyPenalty]
  | cons row rest ih =>
    change pesNamedFiniteEnergy names (cnfShortFamilyRun rest
      (pesNamedEmissionEventRun initial (cnfShortEvents row.1 row.2))) x=_
    rw [ih (fun r hr => hcover r (List.mem_cons_of_mem row hr)),
      current_cnf_short_named_sparse_energy names row.1 row.2 (hcover row List.mem_cons_self)]
    simp only [cnfShortFamilyPenalty,List.map_cons,List.sum_cons]
    omega

theorem current_cnf_named_residual_energy {N : Nat} (names : Fin N ↪o String)
    (vm : Nat → String) (rows : List (List Int)) (excluded : List Int → Bool)
    (hcover : ∀ row∈rows,∀ lit∈row,∃ i,names i=vm lit.natAbs)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfShortFamilyRun (cnfSignedPhysicalRows vm rows excluded) initial) x=
      pesNamedFiniteEnergy names initial x+
        cnfShortFamilyPenalty (cnfSignedPhysicalRows vm rows excluded) x := by
  apply current_cnf_short_named_family_energy
  intro row hr p hp
  change row∈rows.map (fun r => (excluded r,r.map (fun lit => (decide (lit<0),vm lit.natAbs)))) at hr
  obtain ⟨r,hrow,rfl⟩ := List.mem_map.mp hr
  obtain ⟨lit,hl,rfl⟩ := List.mem_map.mp hp
  exact hcover r hrow lit hl

end CryptoQUBO
