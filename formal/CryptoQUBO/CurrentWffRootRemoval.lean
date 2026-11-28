module
public import CryptoQUBO.CurrentWffPrivateRoot
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Python remove_clause scans left to right, compares frozensets, removes ONE
-- match and raises if none exists. Option none models that failure explicitly.
def currentWffRemoveFirst {Item Key : Type} [DecidableEq Key]
    (key : Item → Key) (target : Key) : List Item → Option (List Item)
  | [] => none
  | item::rest => if key item = target then some rest
    else (currentWffRemoveFirst key target rest).map (List.cons item)

def currentWffRemoveMany {Item Key : Type} [DecidableEq Key]
    (key : Item → Key) : List Key → List Item → Option (List Item)
  | [],items => some items
  | target::targets,items => (currentWffRemoveFirst key target items).bind
      (currentWffRemoveMany key targets)

theorem current_wff_remove_first_after_prefix {Item Key : Type} [DecidableEq Key]
    (key : Item → Key) (front : List Item) (item : Item) (suffix : List Item)
    (apart : ∀ earlier ∈ front, key earlier ≠ key item) :
    currentWffRemoveFirst key (key item) (front ++ item::suffix) = some (front++suffix) := by
  induction front with
  | nil => simp [currentWffRemoveFirst]
  | cons head front ih =>
    have hh := apart head (by simp)
    have ht : ∀ earlier ∈ front, key earlier ≠ key item := fun earlier hm => apart earlier (by simp [hm])
    simp [currentWffRemoveFirst,hh,ih ht]

theorem current_wff_remove_own_chunk {Item Key : Type} [DecidableEq Key]
    (key : Item → Key) (front owned suffix : List Item)
    (apart : ∀ earlier ∈ front, ∀ item ∈ owned, key earlier ≠ key item) :
    currentWffRemoveMany key (owned.map key) (front ++ owned ++ suffix) = some (front++suffix) := by
  induction owned generalizing front with
  | nil => simp [currentWffRemoveMany]
  | cons item owned ih =>
    have hh : ∀ earlier ∈ front, key earlier ≠ key item := fun earlier hm => apart earlier hm item (by simp)
    have ht : ∀ earlier ∈ front, ∀ other ∈ owned, key earlier ≠ key other :=
      fun earlier hm other ho => apart earlier hm other (by simp [ho])
    simp only [List.map_cons,List.cons_append,List.append_assoc,currentWffRemoveMany]
    rw [current_wff_remove_first_after_prefix key front item (owned++suffix) hh]
    simpa only [Option.bind_some,List.append_assoc] using ih front ht

def currentWffRootFootprint (root : Int) (inputs : List Int) : List (List Int) :=
  inputs.map (fun input => [input,-root]) ++ [inputs.map Neg.neg ++ [root]]

theorem current_wff_root_footprint_contains (root : Int) (inputs : List Int)
    (row : List Int) (hm : row ∈ currentWffRootFootprint root inputs) :
    root ∈ row ∨ -root ∈ row := by
  simp only [currentWffRootFootprint,List.mem_append,List.mem_map,List.mem_singleton] at hm
  rcases hm with ⟨input,_,rfl⟩ | rfl
  · exact Or.inr (by simp)
  · exact Or.inl (by simp)

theorem current_wff_root_footprint_away_from_unit (root : Int) (inputs : List Int)
    (positive : 0 < root) (nonempty : inputs ≠ []) (ipos : ∀ input ∈ inputs, 0 < input)
    (row : List Int) (hm : row ∈ currentWffRootFootprint root inputs) :
    row.toFinset ≠ ([root] : List Int).toFinset := by
  intro he
  simp only [currentWffRootFootprint,List.mem_append,List.mem_map,List.mem_singleton] at hm
  rcases hm with ⟨input,_,rfl⟩ | rfl
  · have hn : -root ∈ ([input,-root] : List Int).toFinset := by simp
    rw [he] at hn
    simp only [List.mem_toFinset,List.mem_singleton] at hn
    omega
  · cases inputs with
    | nil => exact nonempty rfl
    | cons input rest =>
      have hn : -input ∈ ((input::rest).map Neg.neg ++ [root]).toFinset := by simp
      rw [he] at hn
      simp only [List.mem_toFinset,List.mem_singleton] at hn
      have hp := ipos input (by simp)
      omega

theorem current_wff_root_prior_clause_distinct (root : Int) (inputs : List Int)
    (prior row : List Int) (absent : root ∉ prior ∧ -root ∉ prior)
    (hm : row ∈ currentWffRootFootprint root inputs) : prior.toFinset ≠ row.toFinset := by
  intro he
  rcases current_wff_root_footprint_contains root inputs row hm with hp | hn
  · apply absent.1
    apply List.mem_toFinset.mp
    rw [he]
    exact List.mem_toFinset.mpr hp
  · apply absent.2
    apply List.mem_toFinset.mp
    rw [he]
    exact List.mem_toFinset.mpr hn

-- This is the exact source order: own implication clauses, own long clause,
-- asserted root unit LAST in removal order; unit FIRST in emitted CNF order.
-- No Nodup assumption on target clauses: the empty root has TWO equal units.
theorem current_wff_root_counted_removal (root : Int) (inputs : List Int)
    (prior : List (List Int)) (positive : 0 < root)
    (ipos : ∀ input ∈ inputs, 0 < input)
    (absent : ∀ row ∈ prior, root ∉ row ∧ -root ∉ row) :
    currentWffRemoveMany List.toFinset
      ((currentWffRootFootprint root inputs).map List.toFinset ++ [([root] : List Int).toFinset])
      ([root] :: prior ++ currentWffRootFootprint root inputs) = some prior := by
  by_cases hz : inputs = []
  · subst inputs
    simp only [currentWffRootFootprint,List.map_nil,List.nil_append,List.map_cons]
    simp only [currentWffRemoveMany,currentWffRemoveFirst,ite_true,Option.bind_some, List.nil_append, List.cons_append]
    have ha : ∀ row ∈ prior, row.toFinset ≠ ([root] : List Int).toFinset := by
      intro row hm he
      apply (absent row hm).1
      apply List.mem_toFinset.mp
      rw [he]
      simp
    rw [current_wff_remove_first_after_prefix List.toFinset prior [root] [] ha]
    simp
  · have ha : ∀ earlier ∈ ([root]::prior), ∀ row ∈ currentWffRootFootprint root inputs,
        earlier.toFinset ≠ row.toFinset := by
      intro earlier he row hr
      rcases List.mem_cons.mp he with rfl | he
      · exact (current_wff_root_footprint_away_from_unit root inputs positive hz ipos row hr).symm
      · exact current_wff_root_prior_clause_distinct root inputs earlier row (absent earlier he) hr
    have hremove := current_wff_remove_own_chunk List.toFinset ([root]::prior)
      (currentWffRootFootprint root inputs) [] ha
    have hseq : ∀ (targets rest : List (Finset Int)) (clauses : List (List Int)),
        currentWffRemoveMany List.toFinset (targets++rest) clauses =
          (currentWffRemoveMany List.toFinset targets clauses).bind
            (currentWffRemoveMany List.toFinset rest) := by
      intro targets
      induction targets with
      | nil => intro rest clauses; rfl
      | cons target targets ih =>
        intro rest clauses
        simp only [List.cons_append,currentWffRemoveMany]
        cases hh : currentWffRemoveFirst List.toFinset target clauses with
        | none => rfl
        | some remaining => exact ih rest remaining
    rw [hseq]
    have he : currentWffRemoveMany List.toFinset
        ((currentWffRootFootprint root inputs).map List.toFinset)
        ([root]::prior ++ currentWffRootFootprint root inputs) = some ([root]::prior) := by
      simpa only [List.append_nil,List.cons_append] using hremove
    rw [he]
    simp [currentWffRemoveMany,currentWffRemoveFirst]

-- Insertion gives the actual last numeric index, and every earlier registered
-- literal stays unchanged and cannot mention either sign of that fresh index.
theorem current_wff_root_varmap_literal_frame (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (root : String) (fresh : root ∉ state.1)
    (literal : Bool × String) (covered : literal.2 ∈ state.1) :
    (currentWffVarmapInsert state root).1 = state.1 ++ [root] ∧
    (currentWffVarmapInsert state root).2 root = some (state.1.length+1) ∧
    currentWffNumericLiteral (currentWffVarmapInsert state root).2 literal =
      currentWffNumericLiteral state.2 literal ∧
    currentWffNumericLiteral (currentWffVarmapInsert state root).2 literal ≠ (state.1.length+1 : Nat) ∧
    currentWffNumericLiteral (currentWffVarmapInsert state root).2 literal ≠ -((state.1.length+1 : Nat) : Int) := by
  have hinsert := current_wff_varmap_insert_equation state hi root
  have he : state.2 literal.2 = some (state.1.idxOf literal.2+1) := by
    rw [hi.2]
    simp [currentWffVarmapLookup,covered]
  have hb := current_wff_varmap_lookup_bounds state.1 literal.2 _ (by rw [← hi.2]; exact he)
  have hp : (0 : Int) < (state.1.idxOf literal.2+1 : Nat) := by exact_mod_cast hb.2.1
  have hl : ((state.1.idxOf literal.2+1 : Nat) : Int) < (state.1.length+1 : Nat) := by
    exact_mod_cast Nat.lt_succ_of_le hb.2.2.1
  have hf := current_wff_varmap_insert_frame state hi root literal.2 covered
  refine ⟨?_,?_,?_,?_,?_⟩
  · simp [hinsert,fresh]
  · simp [hinsert,fresh,Function.update]
  · simp [currentWffNumericLiteral,hf]
  · rw [show currentWffNumericLiteral (currentWffVarmapInsert state root).2 literal =
        currentWffNumericLiteral state.2 literal by simp [currentWffNumericLiteral,hf]]
    simp only [currentWffNumericLiteral,he,Option.getD_some]
    split <;> omega
  · rw [show currentWffNumericLiteral (currentWffVarmapInsert state root).2 literal =
        currentWffNumericLiteral state.2 literal by simp [currentWffNumericLiteral,hf]]
    simp only [currentWffNumericLiteral,he,Option.getD_some]
    split <;> omega

theorem current_wff_root_prior_numeric_absent (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (root : String) (fresh : root ∉ state.1)
    (rows : List (List (Bool × String)))
    (covered : ∀ row ∈ rows, ∀ literal ∈ row, literal.2 ∈ state.1) :
    ∀ row ∈ rows.map (List.map (currentWffNumericLiteral (currentWffVarmapInsert state root).2)),
      ((state.1.length+1 : Nat) : Int) ∉ row ∧ -((state.1.length+1 : Nat) : Int) ∉ row := by
  intro row hr
  obtain ⟨named,hn,rfl⟩ := List.mem_map.mp hr
  constructor
  · intro hm
    obtain ⟨literal,hl,he⟩ := List.mem_map.mp hm
    exact (current_wff_root_varmap_literal_frame state hi root fresh literal (covered named hn literal hl)).2.2.2.1 he
  · intro hm
    obtain ⟨literal,hl,he⟩ := List.mem_map.mp hm
    exact (current_wff_root_varmap_literal_frame state hi root fresh literal (covered named hn literal hl)).2.2.2.2 he

-- Compose actual insertion-derived bounds with the counted deletion theorem.
-- The caller still must show its old named clauses are registered; no clause
-- absence, numeric injectivity or cache-truth provider is supplied here.
theorem current_wff_registered_root_counted_removal (state : CurrentWffVarmapState)
    (hi : CurrentWffVarmapInvariant state) (root : String) (fresh : root ∉ state.1)
    (inputs : List String) (inputCovered : ∀ input ∈ inputs, input ∈ state.1)
    (rows : List (List (Bool × String)))
    (covered : ∀ row ∈ rows, ∀ literal ∈ row, literal.2 ∈ state.1) :
    let next := currentWffVarmapInsert state root
    let numericRows := rows.map (List.map (currentWffNumericLiteral next.2))
    let numericInputs := inputs.map (fun input => ((next.2 input).getD 0 : Int))
    let rootIndex := ((state.1.length+1 : Nat) : Int)
    currentWffRemoveMany List.toFinset
      ((currentWffRootFootprint rootIndex numericInputs).map List.toFinset ++ [[rootIndex].toFinset])
      ([rootIndex] :: numericRows ++ currentWffRootFootprint rootIndex numericInputs) = some numericRows := by
  dsimp only
  apply current_wff_root_counted_removal
  · positivity
  · intro index hm
    obtain ⟨input,hin,rfl⟩ := List.mem_map.mp hm
    rw [current_wff_varmap_insert_frame state hi root input (inputCovered input hin)]
    have he : state.2 input = some (state.1.idxOf input+1) := by
      rw [hi.2]
      simp [currentWffVarmapLookup,inputCovered input hin]
    simp only [he,Option.getD_some]
    positivity
  · exact current_wff_root_prior_numeric_absent state hi root fresh rows covered

end CryptoQUBO
