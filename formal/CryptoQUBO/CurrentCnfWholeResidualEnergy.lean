module
public import CryptoQUBO.CurrentCnfWholeFirstFamily
public import CryptoQUBO.CurrentCnfShortSparseFamily
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfSignedPhysicalRows {α : Type} (varmap : Nat → α)
    (originalRows : List (List Int)) (excluded : List Int → Bool) : List (Bool × List (Bool × α)) :=
  originalRows.map (fun row => (excluded row,row.map (fun lit => (decide (lit<0),varmap lit.natAbs))))

theorem current_cnf_signed_physical_truth (varmap : Nat → String) (row : List Int)
    (x : String → Bool) :
    CnfSourceClause (row.map (fun lit => (decide (lit<0),varmap lit.natAbs))) x ↔
      cnfSignedTruth row (fun v => x (varmap v))=true := by
  rw [current_cnf_source_clause_exists,cnfSignedTruth,List.any_eq_true]
  constructor
  · rintro ⟨p,hp,h⟩
    obtain ⟨lit,hl,rfl⟩ := List.mem_map.mp hp
    exact ⟨lit,hl,h⟩
  · rintro ⟨lit,hl,h⟩
    exact ⟨_,List.mem_map.mpr ⟨lit,hl,rfl⟩,h⟩

theorem current_cnf_signed_physical_map {N : Nat} (names : Fin N → String)
    (varmap : Nat → Fin N) (rows : List (List Int)) (excluded : List Int → Bool) :
    (cnfSignedPhysicalRows varmap rows excluded).map
      (fun row => (row.1,row.2.map (fun p => (p.1,names p.2))))=
      cnfSignedPhysicalRows (fun v => names (varmap v)) rows excluded := by
  simp only [cnfSignedPhysicalRows,List.map_map,Function.comp_def]

theorem current_cnf_residual_energy {N : Nat} (names : Fin N ↪o String)
    (varmap : Nat → Fin N) (rows : List (List Int)) (excluded : List Int → Bool)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (cnfShortFamilyRun
      (cnfSignedPhysicalRows (fun v => names (varmap v)) rows excluded) initial) x=
      pesNamedFiniteEnergy names initial x+
        cnfShortFamilyPenalty (cnfSignedPhysicalRows (fun v => names (varmap v)) rows excluded) x := by
  simpa only [current_cnf_signed_physical_map] using
    current_cnf_short_family_energy names (cnfSignedPhysicalRows varmap rows excluded) initial x

theorem current_cnf_residual_zero (varmap : Nat → String) (rows : List (List Int))
    (excluded : List Int → Bool) (x : String → Bool) :
    cnfShortFamilyPenalty (cnfSignedPhysicalRows varmap rows excluded) x=0 ↔
      ∀ row∈rows,excluded row=true ∨ 2<row.length ∨ cnfSignedTruth row (fun v => x (varmap v))=true := by
  rw [current_cnf_short_family_zero]
  simp only [cnfSignedPhysicalRows,List.forall_mem_map,List.length_map,current_cnf_signed_physical_truth]

theorem current_cnf_signed_truth_frame (varmap : Nat → String) (row : List Int)
    (used : List String) (x original : String → Bool)
    (hr : ∀ lit∈row,varmap lit.natAbs∈used)
    (hx : ∀ name∈used,x name=original name) :
    cnfSignedTruth row (fun v => x (varmap v))=
      cnfSignedTruth row (fun v => original (varmap v)) := by
  unfold cnfSignedTruth
  induction row with
  | nil => rfl
  | cons lit rest ih =>
    simp only [List.any_cons]
    rw [hx _ (hr lit (by simp)),ih (fun k hk => hr k (List.mem_cons_of_mem lit hk))]

theorem current_cnf_residual_penalty_frame (varmap : Nat → String) (rows : List (List Int))
    (excluded : List Int → Bool) (used : List String) (x original : String → Bool)
    (hr : ∀ row∈rows,∀ lit∈row,varmap lit.natAbs∈used)
    (hx : ∀ name∈used,x name=original name) :
    cnfShortFamilyPenalty (cnfSignedPhysicalRows varmap rows excluded) x=
      cnfShortFamilyPenalty (cnfSignedPhysicalRows varmap rows excluded) original := by
  unfold cnfShortFamilyPenalty cnfSignedPhysicalRows
  simp only [List.map_map,Function.comp_def]
  congr 1
  apply List.map_congr_left
  intro row hm
  have he : (row.map (fun lit => (decide (lit<0),varmap lit.natAbs))).any
      (fun p => Bool.xor (x p.2) p.1)=
      (row.map (fun lit => (decide (lit<0),varmap lit.natAbs))).any
      (fun p => Bool.xor (original p.2) p.1) := by
    simpa only [List.any_map,Function.comp_def,cnfSignedTruth] using
      current_cnf_signed_truth_frame varmap row used x original (hr row hm) hx
  simp only [cnfShortPenalty,he]

end CryptoQUBO
