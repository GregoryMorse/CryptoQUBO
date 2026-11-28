module
public import CryptoQUBO.CurrentCnfNussleinLongPhaseMinimum
public import CryptoQUBO.CurrentCnfSignedCostAccounting
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinNumericLiteral (lit : Int) : Bool × Nat := (decide (lit<0),lit.natAbs)
def cnfNussleinSignedLiteral (lit : Bool × Nat) : Int := if lit.1 then -(lit.2 : Int) else (lit.2 : Int)

theorem current_cnf_nusslein_long_decode_encode (lit : Bool × Nat) (hk : 0<lit.2) :
    cnfNussleinNumericLiteral (cnfNussleinSignedLiteral lit)=lit := by
  rcases lit with ⟨flag,key⟩
  have hnat : 0<key := hk
  cases flag <;> simp [cnfNussleinNumericLiteral,cnfNussleinSignedLiteral,hnat]

theorem current_cnf_nusslein_long_encode_decode (lit : Int) :
    cnfNussleinSignedLiteral (cnfNussleinNumericLiteral lit)=lit := by
  by_cases h : lit<0
  · simp [cnfNussleinNumericLiteral,cnfNussleinSignedLiteral,h,abs_of_neg h]
  · simp [cnfNussleinNumericLiteral,cnfNussleinSignedLiteral,h,abs_of_nonneg (by omega : 0≤lit)]

theorem current_cnf_nusslein_long_decoded_cost (row : List Int) (state : CnfNussleinLongState)
    (x : String → Bool) :
    cnfNussleinLongTerminalCost (row.map cnfNussleinNumericLiteral) state x=
      if cnfSignedTruth row (fun key => x ((state.2.2.1 key).getD "")) then 0 else 1 := by
  simp only [cnfNussleinLongTerminalCost,cnfSignedTruth,List.any_map,Function.comp_def,cnfNussleinNumericLiteral]
  rfl

theorem current_cnf_nusslein_long_decoded_rows_cost (rows : List (List Int))
    (state : CnfNussleinLongState) (x : String → Bool) :
    cnfNussleinLongRowsCost (rows.map (List.map cnfNussleinNumericLiteral)) state x=
      cnfSignedViolationCost rows (fun key => x ((state.2.2.1 key).getD "")) := by
  simp only [cnfNussleinLongRowsCost,cnfSignedViolationCost,List.map_map,Function.comp_def,current_cnf_nusslein_long_decoded_cost]

theorem current_cnf_nusslein_long_encoded_cost (row : List (Bool × Nat))
    (hp : ∀ lit∈row,0<lit.2) (state : CnfNussleinLongState) (x : String → Bool) :
    (if cnfSignedTruth (row.map cnfNussleinSignedLiteral) (fun key => x ((state.2.2.1 key).getD "")) then 0 else 1 : Int)=
      cnfNussleinLongTerminalCost row state x := by
  rw [←current_cnf_nusslein_long_decoded_cost]
  have h : (row.map cnfNussleinSignedLiteral).map cnfNussleinNumericLiteral=row := by
    rw [List.map_map]
    have hm : row.map (cnfNussleinNumericLiteral ∘ cnfNussleinSignedLiteral)=row.map id :=
      List.map_congr_left (fun lit hl => current_cnf_nusslein_long_decode_encode lit (hp lit hl))
    simpa only [List.map_id] using hm
  rw [h]

theorem current_cnf_nusslein_long_encoded_rows_cost (rows : List (List (Bool × Nat)))
    (hp : ∀ row∈rows,∀ lit∈row,0<lit.2) (state : CnfNussleinLongState) (x : String → Bool) :
    cnfSignedViolationCost (rows.map (List.map cnfNussleinSignedLiteral))
      (fun key => x ((state.2.2.1 key).getD ""))=cnfNussleinLongRowsCost rows state x := by
  unfold cnfSignedViolationCost cnfNussleinLongRowsCost
  rw [List.map_map]
  congr 1
  exact List.map_congr_left (fun row hr => current_cnf_nusslein_long_encoded_cost row (hp row hr) state x)

theorem current_cnf_nusslein_long_recursive_positive (base fuel n : Nat)
    (flags : Assignment n) (keys : Fin n → Nat) (initial : CnfNussleinLongState)
    (hp : ∀ i,0<keys i) :
    ∀ lit∈(cnfNussleinLongRecursiveState base fuel n flags keys initial).2,0<lit.2 := by
  induction fuel generalizing n initial with
  | zero =>
    intro lit hl
    obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hl
    exact hp i
  | succ fuel ih =>
    by_cases h : n≤3
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      intro lit hl
      obtain ⟨i,rfl⟩ := List.mem_ofFn.mp hl
      exact hp i
    · simp only [cnfNussleinLongRecursiveState,h,↓reduceIte]
      apply ih
      intro j
      unfold cnfNussleinLongReplacementKeys
      omega

theorem current_cnf_nusslein_long_family_positive (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (hp : ∀ row∈rows,∀ lit∈row,0<lit.2) :
    ∀ row∈(cnfNussleinLongFamily base rows initial).2,∀ lit∈row,0<lit.2 := by
  induction rows generalizing initial with
  | nil => simp [cnfNussleinLongFamily]
  | cons row rows ih =>
    intro result hr lit hl
    change result∈(cnfNussleinLongRowRun base row initial).2::
      (cnfNussleinLongFamily base rows (cnfNussleinLongRowRun base row initial).1).2 at hr
    rcases List.mem_cons.mp hr with he|hr
    · subst result
      exact current_cnf_nusslein_long_recursive_positive base row.length row.length _ _ initial
        (fun i => hp row (by simp) (row.get i) (List.get_mem row i)) lit hl
    · exact ih _ (fun r hm => hp r (List.mem_cons_of_mem row hm)) result hr lit hl

theorem current_cnf_nusslein_long_phase_positive (base : Nat) (rows : List (List (Bool × Nat)))
    (initial : CnfNussleinLongState) (hp : ∀ row∈rows,∀ lit∈row,0<lit.2) :
    ∀ row∈(cnfNussleinLongPhase base rows initial).2,∀ lit∈row,0<lit.2 := by
  intro row hr lit hl
  change row∈cnfNussleinShortRows rows++(cnfNussleinLongFamily base (cnfNussleinLongPopRows rows) initial).2 at hr
  rcases List.mem_append.mp hr with hr|hr
  · exact hp row ((current_cnf_nusslein_long_partition_members rows row).1.mp hr).1 lit hl
  · exact current_cnf_nusslein_long_family_positive base (cnfNussleinLongPopRows rows) initial
      (fun r hm => hp r ((current_cnf_nusslein_long_partition_members rows r).2.mp hm).1) row hr lit hl

theorem current_cnf_nusslein_long_decoded_positive (rows : List (List Int))
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0) :
    ∀ row∈rows.map (List.map cnfNussleinNumericLiteral),∀ lit∈row,0<lit.2 := by
  intro row hr lit hl
  obtain ⟨source,hs,rfl⟩ := List.mem_map.mp hr
  obtain ⟨value,hv,rfl⟩ := List.mem_map.mp hl
  exact Int.natAbs_pos.mpr (hn source hs value hv)

theorem current_cnf_nusslein_long_encoded_fields (lit : Bool × Nat) (hp : 0<lit.2) :
    (cnfNussleinSignedLiteral lit).natAbs=lit.2 ∧ cnfNussleinSignedLiteral lit≠0 := by
  have ha : (cnfNussleinSignedLiteral lit).natAbs=lit.2 :=
    congrArg Prod.snd (current_cnf_nusslein_long_decode_encode lit hp)
  refine ⟨ha,?_⟩
  intro hz
  rw [hz] at ha
  simp only [Int.natAbs_zero] at ha
  omega

theorem current_cnf_nusslein_long_signed_phase_minimum {N : Nat} (names : Fin N ↪o String)
    (base : Nat) (rows : List (List Int)) (initial : CnfNussleinLongState)
    (hw : cnfNussleinLongWellFormed base initial)
    (hv : cnfNussleinLongRowsValid base initial (rows.map (List.map cnfNussleinNumericLiteral)))
    (hn : ∀ row∈rows,∀ lit∈row,lit≠0)
    (hc : ∀ name∈(cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial).1.2.1,∃ k,names k=name)
    (original : String → Bool) (hm : cnfNussleinLongMetadataConsistent initial.2.2.2.1 original) :
    let result := cnfNussleinLongPhase base (rows.map (List.map cnfNussleinNumericLiteral)) initial
    let terminalRows := result.2.map (List.map cnfNussleinSignedLiteral)
    let minimum := pesNamedFiniteEnergy names initial.2.2.2.2 original+
      cnfSignedViolationCost rows (fun key => original ((initial.2.2.1 key).getD ""))
    (∀ x : String → Bool,(∀ name∈initial.2.1,x name=original name) → minimum≤
      pesNamedFiniteEnergy names result.1.2.2.2.2 x+
        cnfSignedViolationCost terminalRows (fun key => x ((result.1.2.2.1 key).getD ""))) ∧
    (∃ x : String → Bool,(∀ name∈initial.2.1,x name=original name) ∧
      pesNamedFiniteEnergy names result.1.2.2.2.2 x+
        cnfSignedViolationCost terminalRows (fun key => x ((result.1.2.2.1 key).getD ""))=minimum ∧
      cnfNussleinLongMetadataConsistent result.1.2.2.2.1 x) := by
  intro result terminalRows minimum
  have hp := current_cnf_nusslein_long_phase_positive base _ initial (current_cnf_nusslein_long_decoded_positive rows hn)
  constructor
  · intro x hx
    have h := current_cnf_nusslein_long_phase_lower names base _ initial hw hv hc original x hx
    rw [current_cnf_nusslein_long_decoded_rows_cost] at h
    rw [current_cnf_nusslein_long_encoded_rows_cost _ hp]
    exact h
  · obtain ⟨x,hx,he,hM⟩ := current_cnf_nusslein_long_phase_witness names base _ initial hw hv hc original hm
    rw [current_cnf_nusslein_long_decoded_rows_cost] at he
    refine ⟨x,hx,?_,hM⟩
    rw [current_cnf_nusslein_long_encoded_rows_cost _ hp]
    exact he

end CryptoQUBO
