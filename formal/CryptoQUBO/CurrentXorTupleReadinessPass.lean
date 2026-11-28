module
public import CryptoQUBO.CurrentAffineXorMixedComposition
public import CryptoQUBO.CurrentXorReadyWaveSort
public import CryptoQUBO.CurrentXorIncidenceKahn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorTupleMixedInputs {α : Type} (otherInputs : α → Finset String) :
    Sum (String × (List String × Bool)) α → Finset String
  | .inl row => row.2.1.toFinset
  | .inr other => otherInputs other

def currentXorTupleMixedOutputs {α : Type} (otherOutputs : α → Finset String) :
    Sum (String × (List String × Bool)) α → Finset String
  | .inl row => {row.1}
  | .inr other => otherOutputs other

def currentXorTupleMixedIsXor {α : Type} : Sum (String × (List String × Bool)) α → Bool
  | .inl _ => true
  | .inr _ => false

/-- Same source UNION(input sets) minus UNION(output sets). -/
def currentXorTupleInitialProcessed {α : Type} (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α)) : Finset String :=
  rows.foldr (fun row seen => currentXorTupleMixedInputs otherInputs row∪seen) ∅ \
    rows.foldr (fun row seen => currentXorTupleMixedOutputs otherOutputs row∪seen) ∅

theorem current_xor_tuple_initial_processed_exact {α : Type}
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α)) (name : String) :
    name∈currentXorTupleInitialProcessed otherInputs otherOutputs rows ↔
      (∃ row∈rows,name∈currentXorTupleMixedInputs otherInputs row) ∧
      (∀ row∈rows,name∉currentXorTupleMixedOutputs otherOutputs row) := by
  have collect (read : Sum (String × (List String × Bool)) α → Finset String)
      (entries : List (Sum (String × (List String × Bool)) α)) :
      name∈entries.foldr (fun row seen => read row∪seen) ∅ ↔ ∃ row∈entries,name∈read row := by
    induction entries with
    | nil => simp
    | cons row rest ih => simp [ih]
  simp only [currentXorTupleInitialProcessed,Finset.mem_sdiff,collect,not_exists,not_and]

/-- Actual empty guard, wave selection and source non-XOR/reversed-Kahn sort.
    Source graph/key/mutable-loop equivalence is accepted in CurrentXorIncidenceKahn. -/
def currentXorTupleReadiness {α : Type} (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    List (Sum (String × (List String × Bool)) α) :=
  if rows.isEmpty then rows else
    currentXorReadinessRun (currentXorTupleMixedInputs otherInputs) (currentXorTupleMixedOutputs otherOutputs)
      (currentXorSourceWaveSort (currentXorTupleMixedInputs otherInputs) currentXorTupleMixedIsXor)
      (currentXorTupleInitialProcessed otherInputs otherOutputs rows) rows

theorem current_xor_tuple_readiness_perm {α : Type}
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    (currentXorTupleReadiness otherInputs otherOutputs rows).Perm rows := by
  rw [currentXorTupleReadiness]
  split
  · exact List.Perm.refl _
  · exact current_xor_readiness_run_perm _ _ _ (current_xor_source_wave_sort_perm _ _) _ _

theorem current_xor_tuple_readiness_normalized {α : Type}
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α))
    (normalized : currentXorTupleMixedNormalized rows) :
    currentXorTupleMixedNormalized (currentXorTupleReadiness otherInputs otherOutputs rows) := by
  have selected := List.Perm.filterMap
    (fun row : Sum (String × (List String × Bool)) α => match row with | .inl item => some item | .inr _ => none)
    (current_xor_tuple_readiness_perm otherInputs otherOutputs rows)
  intro row member
  exact normalized row (selected.mem_iff.mp member)

theorem current_xor_tuple_readiness_truth {α : Type}
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α))
    (otherTruth : α → (String → Bool) → Prop) (value : String → Bool) :
    currentXorTupleMixedTruth otherTruth (currentXorTupleReadiness otherInputs otherOutputs rows) value ↔
      currentXorTupleMixedTruth otherTruth rows value := by
  rw [current_xor_tuple_mixed_truth_forall,current_xor_tuple_mixed_truth_forall]
  have perm := current_xor_tuple_readiness_perm otherInputs otherOutputs rows
  constructor
  · intro all row member
    exact all row (perm.mem_iff.mpr member)
  · intro all row member
    exact all row (perm.mem_iff.mp member)

/-- ENTIRE preprocessing pass, including the actual readiness prefix. -/
def currentXorTupleCompletePass {α : Type} (key : String → String × String)
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    List (Sum (String × (List String × Bool)) α) :=
  currentXorCanonicalMixedPass key (currentXorTupleReadiness otherInputs otherOutputs rows)

theorem current_xor_tuple_complete_pass_truth {α : Type} (key : String → String × String)
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α))
    (normalized : currentXorTupleMixedNormalized rows)
    (otherTruth : α → (String → Bool) → Prop) (value : String → Bool) :
    currentXorTupleMixedTruth otherTruth (currentXorTupleCompletePass key otherInputs otherOutputs rows) value ↔
      currentXorTupleMixedTruth otherTruth rows value := by
  rw [currentXorTupleCompletePass,current_xor_canonical_mixed_preserves key _
    (current_xor_tuple_readiness_normalized otherInputs otherOutputs rows normalized)]
  exact current_xor_tuple_readiness_truth otherInputs otherOutputs rows otherTruth value

theorem current_xor_tuple_complete_pass_normalized {α : Type} (key : String → String × String)
    (otherInputs otherOutputs : α → Finset String)
    (rows : List (Sum (String × (List String × Bool)) α)) :
    currentXorTupleMixedNormalized (currentXorTupleCompletePass key otherInputs otherOutputs rows) := by
  exact current_xor_canonical_mixed_normalized key _

end CryptoQUBO
