module
public import CryptoQUBO.CurrentXorSupportNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Keys name runtime OBJECT identities, not expression structure. Different keys
-- may have equal denotations; no converse from equal Boolean values is assumed.
def currentWffIdentityToggle (keys : List String) (key : String) : List String :=
  if key ∈ keys then keys.erase key else keys ++ [key]

theorem current_wff_identity_toggle_nodup (keys : List String) (key : String)
    (h : keys.Nodup) : (currentWffIdentityToggle keys key).Nodup := by
  by_cases hk : key ∈ keys
  · simpa [currentWffIdentityToggle,hk] using h.erase key
  · simp [currentWffIdentityToggle,hk,List.nodup_append,h]
    intro a ha he
    exact hk (he ▸ ha)

theorem current_wff_identity_parity_append (xs ys : List String) (value : String → Bool) :
    currentXorListParity (xs++ys) value =
      Bool.xor (currentXorListParity xs value) (currentXorListParity ys value) := by
  induction xs with
  | nil => simp [currentXorListParity]
  | cons x xs ih =>
    simp only [List.cons_append,currentXorListParity,List.foldr_cons] at ih ⊢
    rw [ih,Bool.xor_assoc]

theorem current_wff_identity_toggle_parity (keys : List String) (key : String)
    (value : String → Bool) :
    currentXorListParity (currentWffIdentityToggle keys key) value =
      Bool.xor (value key) (currentXorListParity keys value) := by
  by_cases hk : key ∈ keys
  · have he := current_xor_erase_one_parity keys key hk value
    simp only [currentWffIdentityToggle,hk,↓reduceIte]
    rw [← he]
    cases value key <;> cases currentXorListParity (keys.erase key) value <;> rfl
  · simp only [currentWffIdentityToggle,hk,↓reduceIte,current_wff_identity_parity_append]
    simp [currentXorListParity,Bool.xor_comm]

inductive CurrentWffParityNode where
  | leaf : String → CurrentWffParityNode
  | negative : String → CurrentWffParityNode
  | constant : Bool → CurrentWffParityNode
  | binary : Bool → CurrentWffParityNode → CurrentWffParityNode → CurrentWffParityNode

def currentWffParityValue (value : String → Bool) : CurrentWffParityNode → Bool
  | .leaf key => value key
  | .negative childKey => !(value childKey)
  | .constant b => b
  | .binary inverted a b => xor inverted
      (xor (currentWffParityValue value a) (currentWffParityValue value b))

def currentWffParityKeys (trueKey falseKey : String) : CurrentWffParityNode → List String
  | .leaf key => [key]
  | .negative childKey => [trueKey,childKey]
  | .constant b => [if b then trueKey else falseKey]
  | .binary inverted a b =>
      (if inverted then [trueKey] else []) ++
        currentWffParityKeys trueKey falseKey a ++ currentWffParityKeys trueKey falseKey b

theorem current_wff_parity_keys_value (trueKey falseKey : String) (value : String → Bool)
    (ht : value trueKey = true) (hf : value falseKey = false) (node : CurrentWffParityNode) :
    currentXorListParity (currentWffParityKeys trueKey falseKey node) value =
      currentWffParityValue value node := by
  induction node with
  | leaf key => simp [currentWffParityKeys,currentXorListParity,currentWffParityValue]
  | negative key => simp [currentWffParityKeys,currentXorListParity,currentWffParityValue,ht]
  | constant b => cases b <;> simp [currentWffParityKeys,currentXorListParity,currentWffParityValue,ht,hf]
  | binary inverted a b ha hb =>
    have one : currentXorListParity [trueKey] value = true := by
      simp [currentXorListParity,ht]
    cases inverted with
    | false =>
      change currentXorListParity ([] ++ currentWffParityKeys trueKey falseKey a ++
        currentWffParityKeys trueKey falseKey b) value =
        xor false (xor (currentWffParityValue value a) (currentWffParityValue value b))
      rw [List.nil_append,current_wff_identity_parity_append,ha,hb]
      simp
    | true =>
      change currentXorListParity ([trueKey] ++ currentWffParityKeys trueKey falseKey a ++
        currentWffParityKeys trueKey falseKey b) value =
        xor true (xor (currentWffParityValue value a) (currentWffParityValue value b))
      rw [current_wff_identity_parity_append,current_wff_identity_parity_append,ha,hb,one]
      exact Bool.xor_assoc _ _ _

-- Exact ordered delete/reinsert behavior: a hit deletes; a miss appends at end.
def currentWffParityAccumulate (trueKey falseKey : String) (node : CurrentWffParityNode)
    (keys : List String) : List String :=
  (currentWffParityKeys trueKey falseKey node).foldl currentWffIdentityToggle keys

theorem current_wff_identity_fold_nodup (events keys : List String) (h : keys.Nodup) :
    (events.foldl currentWffIdentityToggle keys).Nodup := by
  induction events generalizing keys with
  | nil => exact h
  | cons key events ih => exact ih _ (current_wff_identity_toggle_nodup keys key h)

theorem current_wff_identity_fold_parity (events keys : List String) (value : String → Bool) :
    currentXorListParity (events.foldl currentWffIdentityToggle keys) value =
      xor (currentXorListParity keys value) (currentXorListParity events value) := by
  induction events generalizing keys with
  | nil => simp [currentXorListParity]
  | cons key events ih =>
    change currentXorListParity (events.foldl currentWffIdentityToggle
      (currentWffIdentityToggle keys key)) value =
      xor (currentXorListParity keys value) (xor (value key) (currentXorListParity events value))
    rw [ih,current_wff_identity_toggle_parity]
    cases value key <;> cases currentXorListParity keys value <;>
      cases currentXorListParity events value <;> rfl

theorem current_wff_parity_accumulate_complete (trueKey falseKey : String)
    (value : String → Bool) (ht : value trueKey = true) (hf : value falseKey = false)
    (node : CurrentWffParityNode) (keys : List String) (hk : keys.Nodup) :
    (currentWffParityAccumulate trueKey falseKey node keys).Nodup ∧
    currentXorListParity (currentWffParityAccumulate trueKey falseKey node keys) value =
      xor (currentXorListParity keys value) (currentWffParityValue value node) := by
  constructor
  · exact current_wff_identity_fold_nodup _ keys hk
  · rw [currentWffParityAccumulate,current_wff_identity_fold_parity,
      current_wff_parity_keys_value trueKey falseKey value ht hf]

-- The source removes True and selects MULTIXNOR. No assertion that all other
-- values are distinct by structure is needed: the runtime dictionary is keyed by id.
def currentWffParityFinish (trueKey : String) (keys : List String) (value : String → Bool) : Bool :=
  if trueKey ∈ keys then !(currentXorListParity (keys.erase trueKey) value)
  else currentXorListParity keys value

theorem current_wff_parity_finish (trueKey : String) (keys : List String)
    (value : String → Bool) (ht : value trueKey = true) :
    currentWffParityFinish trueKey keys value = currentXorListParity keys value := by
  by_cases hk : trueKey ∈ keys
  · have he := current_xor_erase_one_parity keys trueKey hk value
    simpa [currentWffParityFinish,hk,ht] using he
  · simp [currentWffParityFinish,hk]

theorem current_wff_parity_complete_from_empty (trueKey falseKey : String)
    (value : String → Bool) (ht : value trueKey = true) (hf : value falseKey = false)
    (node : CurrentWffParityNode) :
    let result := currentWffParityAccumulate trueKey falseKey node []
    result.Nodup ∧ currentWffParityFinish trueKey result value = currentWffParityValue value node := by
  have h := current_wff_parity_accumulate_complete trueKey falseKey value ht hf node [] (by simp)
  refine ⟨h.1,?_⟩
  rw [current_wff_parity_finish trueKey _ value ht,h.2]
  simp [currentXorListParity]

-- Explicit source stack, top at the head; dictionary order is a list of IDs.
def currentWffParityPendingKeys (trueKey falseKey : String) (pending : List CurrentWffParityNode) : List String :=
  pending.flatMap (currentWffParityKeys trueKey falseKey)

def currentWffParityLoopStep (trueKey falseKey : String)
    (state : List CurrentWffParityNode × List String) : List CurrentWffParityNode × List String :=
  match state.1 with
  | [] => state
  | .leaf key :: rest => (rest,currentWffIdentityToggle state.2 key)
  | .negative key :: rest => (rest,currentWffIdentityToggle (currentWffIdentityToggle state.2 trueKey) key)
  | .constant b :: rest => (rest,currentWffIdentityToggle state.2 (if b then trueKey else falseKey))
  | .binary inverted a b :: rest =>
      ((if inverted then [.constant true,a,b] else [a,b]) ++ rest,state.2)

theorem current_wff_parity_loop_step_exact (trueKey falseKey : String)
    (state : List CurrentWffParityNode × List String) :
    (currentWffParityPendingKeys trueKey falseKey state.1).foldl currentWffIdentityToggle state.2 =
      (currentWffParityPendingKeys trueKey falseKey
        (currentWffParityLoopStep trueKey falseKey state).1).foldl currentWffIdentityToggle
        (currentWffParityLoopStep trueKey falseKey state).2 := by
  rcases state with ⟨pending,keys⟩
  cases pending with
  | nil => rfl
  | cons node rest =>
    cases node with
    | binary inverted a b =>
      cases inverted <;> simp [currentWffParityLoopStep,currentWffParityPendingKeys,
        currentWffParityKeys,List.foldl_append,List.append_assoc]
    | constant b => cases b <;> rfl
    | _ => simp [currentWffParityLoopStep,currentWffParityPendingKeys,
        currentWffParityKeys]

def currentWffParityWeight : CurrentWffParityNode → Nat
  | .binary _ a b => currentWffParityWeight a + currentWffParityWeight b + 2
  | _ => 1

def currentWffParityPendingWeight (pending : List CurrentWffParityNode) : Nat :=
  (pending.map currentWffParityWeight).sum

theorem current_wff_parity_weight_positive (node : CurrentWffParityNode) :
    0 < currentWffParityWeight node := by
  cases node <;> simp [currentWffParityWeight]

theorem current_wff_parity_loop_step_decreases (trueKey falseKey : String)
    (state : List CurrentWffParityNode × List String) (h : state.1 ≠ []) :
    currentWffParityPendingWeight (currentWffParityLoopStep trueKey falseKey state).1 <
      currentWffParityPendingWeight state.1 := by
  rcases state with ⟨pending,keys⟩
  cases pending with
  | nil => exact False.elim (h rfl)
  | cons node rest =>
    have hp := current_wff_parity_weight_positive node
    cases node with
    | binary inverted a b =>
      cases inverted <;> simp [currentWffParityLoopStep,currentWffParityPendingWeight,
        currentWffParityWeight] <;> omega
    | _ => simp [currentWffParityLoopStep,currentWffParityPendingWeight,
        currentWffParityWeight]

-- This recursive definition terminates on the source stack measure, without fuel.
def currentWffParityLoop (trueKey falseKey : String)
    (state : List CurrentWffParityNode × List String) : List String :=
  if _h : state.1 = [] then state.2
  else currentWffParityLoop trueKey falseKey (currentWffParityLoopStep trueKey falseKey state)
termination_by currentWffParityPendingWeight state.1
decreasing_by exact current_wff_parity_loop_step_decreases trueKey falseKey state _h

theorem current_wff_parity_loop_exact (trueKey falseKey : String)
    (state : List CurrentWffParityNode × List String) :
    currentWffParityLoop trueKey falseKey state =
      (currentWffParityPendingKeys trueKey falseKey state.1).foldl currentWffIdentityToggle state.2 := by
  suffices h : ∀ n, ∀ s : List CurrentWffParityNode × List String,
      currentWffParityPendingWeight s.1 = n →
      currentWffParityLoop trueKey falseKey s =
        (currentWffParityPendingKeys trueKey falseKey s.1).foldl currentWffIdentityToggle s.2 from h _ state rfl
  intro n
  refine Nat.strongRecOn n ?_
  intro n ih s hn
  rw [currentWffParityLoop]
  split
  · rename_i hs
    simp [currentWffParityPendingKeys,hs]
  · rename_i hs
    have hw := current_wff_parity_loop_step_decreases trueKey falseKey s hs
    rw [hn] at hw
    rw [ih _ hw _ rfl]
    exact (current_wff_parity_loop_step_exact trueKey falseKey s).symm

theorem current_wff_parity_source_stack_complete (trueKey falseKey : String)
    (value : String → Bool) (ht : value trueKey = true) (hf : value falseKey = false)
    (node : CurrentWffParityNode) :
    let result := currentWffParityLoop trueKey falseKey ([node],[])
    result.Nodup ∧ currentWffParityFinish trueKey result value = currentWffParityValue value node := by
  have hexact : currentWffParityLoop trueKey falseKey ([node],[]) =
      currentWffParityAccumulate trueKey falseKey node [] := by
    rw [current_wff_parity_loop_exact]
    simp [currentWffParityPendingKeys,currentWffParityAccumulate]
  rw [hexact]
  exact current_wff_parity_complete_from_empty trueKey falseKey value ht hf node

end CryptoQUBO
