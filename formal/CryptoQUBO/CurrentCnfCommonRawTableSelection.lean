module
public import CryptoQUBO.CurrentCnfCommonTablePrefix
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonRawCandidates (kinds : List (Fin 8))
    (table : Fin 8 → List (Option (List Int))) : List (Fin 10) :=
  (List.finRange 10).filter (fun column => kinds.all
    (fun kind => (cnfCommonRawColumn (table kind) column).isSome))

def cnfCommonRawSum (kinds : List (Fin 8)) (table : Fin 8 → List (Option (List Int)))
    (column : Fin 10) (i : Fin 11) : Int :=
  (kinds.map (fun kind => ((cnfCommonRawColumn (table kind) column).getD [])[i.val]?.getD 0)).sum

def cnfCommonRawScore (kinds : List (Fin 8)) (table : Fin 8 → List (Option (List Int)))
    (column : Fin 10) : Nat :=
  ((List.finRange 10).filter (fun i => cnfCommonRawSum kinds table column (Fin.castSucc i)=0)).length

def cnfCommonRawChoice (kinds : List (Fin 8)) (table : Fin 8 → List (Option (List Int))) :
    Option (Fin 10) := cnfCommonStableBest (cnfCommonRawScore kinds table) (cnfCommonRawCandidates kinds table)

theorem current_cnf_common_raw_candidates_eq (kinds : List (Fin 8))
    (table : Fin 8 → List (Option (List Int)))
    (hp : ∀ kind column,cnfCommonRawColumn (table kind) column=
      (cnfCommonAuxSourcePacket kind column).map List.ofFn) :
    cnfCommonRawCandidates kinds table=cnfCommonAuxCandidates kinds := by
  simp only [cnfCommonRawCandidates,cnfCommonAuxCandidates,hp,Option.isSome_map]

theorem current_cnf_common_raw_sum_eq (kinds : List (Fin 8))
    (table : Fin 8 → List (Option (List Int)))
    (hp : ∀ kind column,cnfCommonRawColumn (table kind) column=
      (cnfCommonAuxSourcePacket kind column).map List.ofFn) (column : Fin 10) (i : Fin 11) :
    cnfCommonRawSum kinds table column i=cnfCommonAuxSum kinds column i := by
  unfold cnfCommonRawSum cnfCommonAuxSum
  congr 1
  apply List.map_congr_left
  intro kind _
  rw [hp]
  cases hq : cnfCommonAuxSourcePacket kind column with
  | none => simp [cnfCommonAuxPacketAt,hq]
  | some q => fin_cases i <;> simp [cnfCommonAuxPacketAt,hq]

theorem current_cnf_common_raw_score_eq (kinds : List (Fin 8))
    (table : Fin 8 → List (Option (List Int)))
    (hp : ∀ kind column,cnfCommonRawColumn (table kind) column=
      (cnfCommonAuxSourcePacket kind column).map List.ofFn) (column : Fin 10) :
    cnfCommonRawScore kinds table column=cnfCommonAuxScore kinds column := by
  simp only [cnfCommonRawScore,cnfCommonAuxScore,current_cnf_common_raw_sum_eq kinds table hp]

theorem current_cnf_common_raw_choice_eq (kinds : List (Fin 8))
    (table : Fin 8 → List (Option (List Int)))
    (hp : ∀ kind column,cnfCommonRawColumn (table kind) column=
      (cnfCommonAuxSourcePacket kind column).map List.ofFn) :
    cnfCommonRawChoice kinds table=cnfCommonAuxChoice kinds := by
  simp only [cnfCommonRawChoice,cnfCommonAuxChoice,current_cnf_common_raw_candidates_eq kinds table hp,
    funext (current_cnf_common_raw_score_eq kinds table hp)]

theorem current_cnf_common_prefixed_raw_choice (kinds : List (Fin 8))
    (tails : Fin 8 → List (Option (List Int))) :
    cnfCommonRawChoice kinds (fun kind => cnfCommonTableRow none (cnfCommonRecordedPrefix kind++tails kind))=
      cnfCommonAuxChoice kinds := by
  exact current_cnf_common_raw_choice_eq kinds _ (fun kind column =>
    current_cnf_common_table_raw_column kind (tails kind) column)

end CryptoQUBO
