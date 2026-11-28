module
public import CryptoQUBO.CurrentXorFirstBestScan
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorMaskBankEncode (names : List String) (row : Finset String × Bool) : Nat × Bool :=
  (currentXorNameSetMask names row.1,row.2)

theorem current_xor_name_mask_overlap (names : List String) (inputs pivot : Finset String)
    (covered : ∀ name∈inputs∪pivot,name∈names) :
    (currentXorMaskSourceSupport (currentXorNameSetMask names inputs)∩
      currentXorMaskSourceSupport (currentXorNameSetMask names pivot)).Nonempty ↔
      (inputs∩pivot).Nonempty := by
  have count := current_xor_name_mask_and_weight names inputs pivot covered
  rw [current_xor_mask_source_weight_card,current_xor_mask_source_support_and] at count
  rw [← Finset.card_pos,← Finset.card_pos,count]

theorem current_xor_indexed_filter_payload (bank : List (Nat × Bool))
    (keep : (Nat × Bool) → Bool) :
    (((List.range bank.length).filter (fun index => keep bank[index]!)).map
      (fun index => bank[index]!))=bank.filter keep := by
  have rebuild : (List.range bank.length).map (fun index => bank[index]!)=bank := by
    induction bank with
    | nil => rfl
    | cons head rest ih =>
      simpa [List.range_succ_eq_map,List.map_map,Function.comp_def] using congrArg (fun tail => head::tail) ih
  calc
    _=((List.range bank.length).map (fun index => bank[index]!)).filter keep :=
      (List.filter_map (f:=fun index => bank[index]!) (p:=keep)).symm
    _=bank.filter keep := by rw [rebuild]

/-- Source sorted candidate indices are followed by the actual bank payload reads. -/
def currentXorMaskCandidateValues (pending : Nat) (bank : List (Nat × Bool)) : List (Nat × Bool) :=
  ((currentXorSourceCandidates (bank.map Prod.fst) pending).sort (· ≤ ·)).map
    (fun index => bank[index]!)

theorem current_xor_mask_candidate_values_filter (pending : Nat) (bank : List (Nat × Bool)) :
    currentXorMaskCandidateValues pending bank=
      bank.filter (fun pivot => decide
        ((currentXorMaskSourceSupport pending∩currentXorMaskSourceSupport pivot.1).Nonempty)) := by
  rw [currentXorMaskCandidateValues,current_xor_source_candidates_sorted,List.length_map]
  have predicates :
      (List.range bank.length).filter (fun index => decide
        ((currentXorMaskSourceSupport pending∩currentXorMaskSourceSupport ((bank.map Prod.fst)[index]!)).Nonempty))=
      (List.range bank.length).filter (fun index => decide
        ((currentXorMaskSourceSupport pending∩currentXorMaskSourceSupport (bank[index]!).1).Nonempty)) := by
    apply List.filter_congr
    intro index member
    have bound := List.mem_range.mp member
    simp only [getElem!_pos (bank.map Prod.fst) index (by simpa using bound),List.getElem_map,
      getElem!_pos bank index bound]
  rw [predicates]
  exact current_xor_indexed_filter_payload bank (fun pivot => decide
    ((currentXorMaskSourceSupport pending∩currentXorMaskSourceSupport pivot.1).Nonempty))

theorem current_xor_mask_candidate_values_encode (names : List String) (inputs : Finset String)
    (bank : List (Finset String × Bool))
    (inputCovered : ∀ name∈inputs,name∈names)
    (bankCovered : ∀ pivot∈bank,∀ name∈pivot.1,name∈names) :
    currentXorMaskCandidateValues (currentXorNameSetMask names inputs)
      (bank.map (currentXorMaskBankEncode names))=
      (bank.filter (fun pivot => decide ((inputs∩pivot.1).Nonempty))).map
        (currentXorMaskBankEncode names) := by
  rw [current_xor_mask_candidate_values_filter,List.filter_map]
  congr 1
  apply List.filter_congr
  intro pivot member
  dsimp only [Function.comp_def,currentXorMaskBankEncode]
  have same := current_xor_name_mask_overlap names inputs pivot.1 (fun name inside => by
    rcases Finset.mem_union.mp inside with left | right
    · exact inputCovered name left
    · exact bankCovered pivot member name right)
  simp only [same]

/-- Literal strict comparison and BOTH mutable selection fields, initially None and zero. -/
def currentXorMaskSourceScan (pending : Nat) :
    List (Nat × Bool) → Option (Nat × Bool) → Int → Option (Nat × Bool) × Int
  | [],best,bestScore => (best,bestScore)
  | pivot::rest,best,bestScore =>
    let score := currentXorSourceMaskScore pending pivot.1
    if bestScore<score then currentXorMaskSourceScan pending rest (some pivot) score
    else currentXorMaskSourceScan pending rest best bestScore

def currentXorIncumbentScore (inputs : Finset String) : Option (Finset String × Bool) → Int
  | none => 0
  | some pivot => currentXorGreedyScore inputs pivot

theorem current_xor_mask_source_scan_encode (names : List String) (inputs : Finset String)
    (bank : List (Finset String × Bool)) (incumbent : Option (Finset String × Bool))
    (inputCovered : ∀ name∈inputs,name∈names)
    (bankCovered : ∀ pivot∈bank,∀ name∈pivot.1,name∈names)
    (incumbentCovered : ∀ pivot∈incumbent,∀ name∈pivot.1,name∈names) :
    currentXorMaskSourceScan (currentXorNameSetMask names inputs)
      (bank.map (currentXorMaskBankEncode names)) (incumbent.map (currentXorMaskBankEncode names))
      (currentXorIncumbentScore inputs incumbent)=
      let chosen := currentXorSourceGreedyScan inputs bank incumbent
      (chosen.map (currentXorMaskBankEncode names),currentXorIncumbentScore inputs chosen) := by
  induction bank generalizing incumbent with
  | nil => rfl
  | cons pivot rest ih =>
    have headCovered : ∀ name∈pivot.1,name∈names := bankCovered pivot (by simp)
    have tailCovered : ∀ candidate∈rest,∀ name∈candidate.1,name∈names :=
      fun candidate member => bankCovered candidate (List.mem_cons_of_mem _ member)
    have score := current_xor_name_mask_score names inputs pivot.1 pivot.2 (fun name member => by
      rcases Finset.mem_union.mp member with first | second
      · exact inputCovered name first
      · exact headCovered name second)
    cases incumbent with
    | none =>
      simp only [List.map_cons,Option.map_none,currentXorIncumbentScore,currentXorMaskSourceScan,
        currentXorMaskBankEncode,score,currentXorSourceGreedyScan]
      split
      · next positive =>
        exact ih (some pivot) tailCovered (fun candidate member => by
          have same : candidate=pivot := (Option.mem_some_iff.mp member).symm
          subst candidate;exact headCovered)
      · exact ih none tailCovered (by simp)
    | some prior =>
      simp only [List.map_cons,Option.map_some,currentXorIncumbentScore,currentXorMaskSourceScan,
        currentXorMaskBankEncode,score,currentXorSourceGreedyScan]
      split
      · next improves =>
        exact ih (some pivot) tailCovered (fun candidate member => by
          have same : candidate=pivot := (Option.mem_some_iff.mp member).symm
          subst candidate;exact headCovered)
      · exact ih (some prior) tailCovered incumbentCovered

/-- Entire incidence-filtered, sorted-index, stored-score selection derives the accepted first best. -/
theorem current_xor_mask_source_selection_complete (names : List String) (inputs : Finset String)
    (bank : List (Finset String × Bool))
    (inputCovered : ∀ name∈inputs,name∈names)
    (bankCovered : ∀ pivot∈bank,∀ name∈pivot.1,name∈names) :
    currentXorMaskSourceScan (currentXorNameSetMask names inputs)
      (currentXorMaskCandidateValues (currentXorNameSetMask names inputs)
        (bank.map (currentXorMaskBankEncode names))) none 0=
      let chosen := currentXorGreedyBest inputs bank
      (chosen.map (currentXorMaskBankEncode names),currentXorIncumbentScore inputs chosen) := by
  rw [current_xor_mask_candidate_values_encode names inputs bank inputCovered bankCovered]
  have filteredCovered : ∀ pivot∈bank.filter
      (fun candidate => decide ((inputs∩candidate.1).Nonempty)),∀ name∈pivot.1,name∈names :=
    fun pivot member => bankCovered pivot (List.mem_filter.mp member).1
  have translated := current_xor_mask_source_scan_encode names inputs _ none inputCovered
    filteredCovered (by simp)
  simpa only [Option.map_none,currentXorIncumbentScore,current_xor_source_scan_overlap_filter]
    using translated

end CryptoQUBO
