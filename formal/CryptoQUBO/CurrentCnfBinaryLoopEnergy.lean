module
public import CryptoQUBO.CurrentCnfLiteralExecution
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfBinaryLoop (eqname : String) (front : List (Bool × String))
    (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  front.foldl (fun store p =>
    pesNamedEmissionEventRun store (cnfSourceImplicationEvents eqname p.2 p.1)) initial

def cnfBinaryPenalty (eqname : String) (front : List (Bool × String)) (x : String → Bool) : Int :=
  (front.map (fun p => cnfSourceImplicationPenalty (x eqname) (x p.2) p.1)).sum

theorem current_cnf_binary_penalty_nonnegative (eqname : String)
    (front : List (Bool × String)) (x : String → Bool) : 0≤cnfBinaryPenalty eqname front x := by
  apply List.sum_nonneg
  intro v hv
  obtain ⟨p,hp,rfl⟩ := List.mem_map.mp hv
  exact current_cnf_source_implication_nonnegative _ _ _

theorem current_cnf_binary_penalty_zero (eqname : String)
    (front : List (Bool × String)) (x : String → Bool) :
    cnfBinaryPenalty eqname front x=0 ↔
      ∀ p∈front,CnfSourceClause (cnfSourceImplicationRow eqname p) x := by
  induction front with
  | nil => simp [cnfBinaryPenalty]
  | cons p rest ih =>
    have hp := current_cnf_source_implication_nonnegative (x eqname) (x p.2) p.1
    have hr := current_cnf_binary_penalty_nonnegative eqname rest x
    have he : cnfBinaryPenalty eqname (p::rest) x=
        cnfSourceImplicationPenalty (x eqname) (x p.2) p.1+cnfBinaryPenalty eqname rest x := rfl
    rw [he]
    have hz : cnfSourceImplicationPenalty (x eqname) (x p.2) p.1+cnfBinaryPenalty eqname rest x=0 ↔
        cnfSourceImplicationPenalty (x eqname) (x p.2) p.1=0 ∧ cnfBinaryPenalty eqname rest x=0 := by omega
    rw [hz,current_cnf_source_implication_penalty_clause,ih]
    simp only [List.forall_mem_cons]

theorem current_cnf_binary_penalty_frame (eqname : String)
    (front : List (Bool × String)) (x y : String → Bool)
    (he : x eqname=y eqname) (hi : ∀ p∈front,x p.2=y p.2) :
    cnfBinaryPenalty eqname front x=cnfBinaryPenalty eqname front y := by
  unfold cnfBinaryPenalty
  congr 1
  apply List.map_congr_left
  intro p hp
  rw [he,hi p hp]

theorem current_cnf_binary_loop_energy {N : Nat} (names : Fin N ↪o String)
    (eqname : String) (front : List (Bool × String)) (initial : PesNamedSparseState String)
    (x : String → Bool) (he : ∃ i,names i=eqname)
    (hi : ∀ p∈front,∃ i,names i=p.2) :
    pesNamedFiniteEnergy names (cnfBinaryLoop eqname front initial) x=
      pesNamedFiniteEnergy names initial x+cnfBinaryPenalty eqname front x := by
  induction front generalizing initial with
  | nil => simp [cnfBinaryLoop,cnfBinaryPenalty]
  | cons p rest ih =>
    obtain ⟨e,he⟩ := he
    obtain ⟨i,hi⟩ := hi p (List.mem_cons_self)
    have hr := ih (pesNamedEmissionEventRun initial (cnfSourceImplicationEvents eqname p.2 p.1))
      (fun q hq => by exact (show ∀ q∈p::rest,∃ i,names i=q.2 from ‹_›) q (List.mem_cons_of_mem _ hq))
    change pesNamedFiniteEnergy names (cnfBinaryLoop eqname rest
      (pesNamedEmissionEventRun initial (cnfSourceImplicationEvents eqname p.2 p.1))) x=_
    have hs := current_cnf_source_implication_sparse_energy names e i p.1 initial x
    rw [he,hi] at hs
    rw [hr,hs]
    simp only [cnfBinaryPenalty,List.map_cons,List.sum_cons]
    omega

end CryptoQUBO
