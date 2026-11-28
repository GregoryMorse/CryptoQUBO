module
public import CryptoQUBO.CurrentCnfGroupTruth
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Expand every matching coordinate; duplicated absolute source ids are retained.
def cnfGroupIncidenceRow (ids : Fin 3 → Nat) (C : List Int) : List (Bool × Fin 3) :=
  C.flatMap (fun lit => (List.finRange 3).filterMap
    (fun i => if lit.natAbs=ids i then some (decide (lit<0),i) else none))

theorem current_cnf_group_incidence_mem (ids : Fin 3 → Nat) (C : List Int) (p : Bool × Fin 3) :
    p∈cnfGroupIncidenceRow ids C ↔
      ∃ lit∈C,∃ i : Fin 3,lit.natAbs=ids i ∧ (decide (lit<0),i)=p := by
  simp only [cnfGroupIncidenceRow,List.mem_flatMap,List.mem_filterMap,List.mem_finRange,true_and]
  constructor
  · rintro ⟨lit,hl,i,he⟩
    split at he <;> rename_i h
    · cases he; exact ⟨lit,hl,i,h,rfl⟩
    · cases he
  · rintro ⟨lit,hl,i,hi,rfl⟩
    exact ⟨lit,hl,i,by simp [hi]⟩

theorem current_cnf_group_literal_hit (id : Nat) (lit : Int) (v : Bool) (hid : 0<id) :
    lit=(if v then (id:Int) else -(id:Int)) ↔
      lit.natAbs=id ∧ Bool.xor v (decide (lit<0))=true := by
  have ha : (lit.natAbs:Int)=if lit<0 then -lit else lit := by
    by_cases h : lit<0
    · simpa [h] using Int.ofNat_natAbs_of_nonpos (by omega : lit≤0)
    · simp [h,Int.natAbs_of_nonneg (by omega : 0≤lit)]
  cases v <;> by_cases hn : lit<0 <;> simp [hn] at ha ⊢ <;> omega

theorem current_cnf_group_incidence_truth (ids : Fin 3 → Nat) (C : List Int)
    (a b c : Bool) (hi : ∀ i,0<ids i) :
    (∃ lit∈C,∃ i : Fin 3,lit=(if ternaryAssignment a b c i then (ids i:Int) else -(ids i:Int))) ↔
      ∃ p∈cnfGroupIncidenceRow ids C,Bool.xor (ternaryAssignment a b c p.2) p.1=true := by
  constructor
  · rintro ⟨lit,hl,i,he⟩
    obtain ⟨ha,hv⟩ := (current_cnf_group_literal_hit (ids i) lit _ (hi i)).mp he
    exact ⟨(decide (lit<0),i),(current_cnf_group_incidence_mem ids C _).mpr ⟨lit,hl,i,ha,rfl⟩,hv⟩
  · rintro ⟨p,hp,hv⟩
    obtain ⟨lit,hl,i,ha,rfl⟩ := (current_cnf_group_incidence_mem ids C p).mp hp
    exact ⟨lit,hl,i,(current_cnf_group_literal_hit (ids i) lit _ (hi i)).mpr ⟨ha,hv⟩⟩

theorem current_cnf_group_incidence_mask (ids : Fin 3 → Nat) (rows : List (List Int))
    (a b c : Bool) (hi : ∀ i,0<ids i) :
    ternaryTruth (cnfGroupMask (rows.map (cnfGroupIncidenceRow ids))) a b c=true ↔
      ∀ C∈rows,∃ lit∈C,∃ i : Fin 3,
        lit=(if ternaryAssignment a b c i then (ids i:Int) else -(ids i:Int)) := by
  rw [current_cnf_group_mask_truth,current_cnf_group_truth_clauses]
  simp only [List.forall_mem_map]
  exact forall_congr' (fun C => imp_congr_right (fun _ =>
    (current_cnf_group_incidence_truth ids C a b c hi).symm))

end CryptoQUBO
