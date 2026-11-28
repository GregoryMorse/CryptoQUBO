module
public import CryptoQUBO.CurrentWffSmartExecution
public import CryptoQUBO.CurrentWffParityDictionary
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

inductive CurrentWffReturnGate where
  | conjunction : CurrentWffReturnGate
  | disjunction : CurrentWffReturnGate
  | parity : CurrentWffReturnGate
  | xnor : CurrentWffReturnGate
  deriving DecidableEq

def currentWffReturnBase : CurrentWffReturnGate → CurrentWffGate
  | .conjunction => .conjunction
  | .disjunction => .disjunction
  | _ => .parity

def currentWffReturnMode : CurrentWffGate → CurrentWffReturnGate
  | .conjunction => .conjunction
  | .disjunction => .disjunction
  | .parity => .parity

def currentWffReturnFold (gate : CurrentWffReturnGate) (assignment : Nat → Bool)
    (xs : List CurrentWffTree) : Bool :=
  let value := currentWffStackValue (currentWffReturnBase gate) assignment xs
  if gate = .xnor then !value else value

-- A return view records the source's actual branch/operands. 'same' retains the
-- chosen operand, 'normalizedNot' uses source not_, and 'smart' executes the
-- proved recursive constructor. A multi return is [gate,0,(),inputs].
inductive CurrentWffReturnView where
  | constant : Bool → CurrentWffReturnView
  | same : CurrentWffTree → CurrentWffReturnView
  | normalizedNot : CurrentWffTree → CurrentWffReturnView
  | smart : CurrentWffBinary → CurrentWffTree → CurrentWffTree → CurrentWffReturnView
  | multi : CurrentWffReturnGate → List CurrentWffTree → CurrentWffReturnView

def currentWffReturnValue (assignment : Nat → Bool) : CurrentWffReturnView → Bool
  | .constant b => b
  | .same e => currentWffTreeValue assignment e
  | .normalizedNot e => currentWffTreeValue assignment (currentWffNegate e)
  | .smart tag a b => currentWffTreeValue assignment (currentWffSmartExecute (.make tag a b))
  | .multi gate xs => currentWffReturnFold gate assignment xs

def currentWffBuildReturn (gate : CurrentWffReturnGate) : List CurrentWffTree → CurrentWffReturnView
  | [one] => if gate = .xnor then .normalizedNot one else .same one
  | [a,b] => match gate with
    | .conjunction => .smart .conjunction a b
    | .disjunction => .smart .disjunction a b
    | _ => .multi gate [a,b]
  | xs => .multi gate xs

def currentWffReducerReturn (gate : CurrentWffGate) (xs : List CurrentWffTree) : CurrentWffReturnView :=
  if xs = [] then .constant (currentWffUnit gate)
  else if .constant true ∈ xs then currentWffBuildReturn .xnor (xs.erase (.constant true))
  else currentWffBuildReturn (currentWffReturnMode gate) xs

theorem current_wff_build_return_value (gate : CurrentWffReturnGate) (assignment : Nat → Bool)
    (xs : List CurrentWffTree) :
    currentWffReturnValue assignment (currentWffBuildReturn gate xs) =
      currentWffReturnFold gate assignment xs := by
  cases xs with
  | nil => rfl
  | cons a tail =>
    cases tail with
    | nil =>
      cases gate <;> simp [currentWffBuildReturn,currentWffReturnValue,currentWffReturnFold,
        currentWffReturnBase,currentWffStackValue,currentWffCombine,currentWffUnit,current_wff_negate_value]
    | cons b rest =>
      cases rest with
      | nil =>
        cases gate <;> simp [currentWffBuildReturn,currentWffReturnValue,currentWffReturnFold,
          currentWffReturnBase,currentWffStackValue,currentWffCombine,currentWffUnit,
          current_wff_smart_execution_value,currentWffRequestValue,currentWffBinaryValue]
      | cons _ _ => rfl

theorem current_wff_return_mode_fold (gate : CurrentWffGate) (assignment : Nat → Bool)
    (xs : List CurrentWffTree) :
    currentWffReturnFold (currentWffReturnMode gate) assignment xs =
      currentWffStackValue gate assignment xs := by
  cases gate <;> rfl

theorem current_wff_true_erase_parity (assignment : Nat → Bool) (xs : List CurrentWffTree)
    (h : .constant true ∈ xs) :
    Bool.not (currentWffStackValue .parity assignment (xs.erase (.constant true))) =
      currentWffStackValue .parity assignment xs := by
  induction xs with
  | nil => simp at h
  | cons e tail ih =>
    by_cases he : e = .constant true
    · subst e
      simp [currentWffStackValue,currentWffTreeValue,currentWffCombine]
    · have ht := (List.mem_cons.mp h).resolve_left (Ne.symm he)
      simp only [List.erase_cons,beq_iff_eq,he,↓reduceIte]
      change Bool.not (xor (currentWffTreeValue assignment e)
        (currentWffStackValue .parity assignment (tail.erase (.constant true)))) =
        xor (currentWffTreeValue assignment e) (currentWffStackValue .parity assignment tail)
      rw [← ih ht]
      cases currentWffTreeValue assignment e <;>
        cases currentWffStackValue .parity assignment (tail.erase (.constant true)) <;> rfl

-- The condition is an accumulator invariant, not an input-domain restriction:
-- the v2 AND/OR loop skips neutral constants and exits on annihilators.
theorem current_wff_reducer_return_value (gate : CurrentWffGate) (assignment : Nat → Bool)
    (xs : List CurrentWffTree) (hgate : gate = .parity ∨ .constant true ∉ xs) :
    currentWffReturnValue assignment (currentWffReducerReturn gate xs) =
      currentWffStackValue gate assignment xs := by
  unfold currentWffReducerReturn
  by_cases hz : xs = []
  · subst xs
    cases gate <;> rfl
  · simp only [hz,↓reduceIte]
    by_cases ht : .constant true ∈ xs
    · have hg : gate = .parity := hgate.resolve_right (not_not_intro ht)
      subst gate
      simp only [ht,↓reduceIte,current_wff_build_return_value,currentWffReturnFold,
        currentWffReturnBase]
      exact current_wff_true_erase_parity assignment xs ht
    · simp only [ht,↓reduceIte,current_wff_build_return_value,current_wff_return_mode_fold]

-- Source's nonempty [True] accumulator is not the empty-accumulator branch:
-- removing True yields an EMPTY MULTIXNOR marker, whose value is true.
theorem current_wff_single_true_return_shape :
    currentWffReducerReturn .parity [.constant true] = .multi .xnor [] := by
  rfl

theorem current_wff_single_true_return_value (assignment : Nat → Bool) :
    currentWffReturnValue assignment (currentWffReducerReturn .parity [.constant true]) = true := by
  rfl

-- Runtime identities remain keys until the actual return branch. Only the True
-- singleton needs reflection; distinct objects may have equal tree encodings.
def currentWffParityReturn (heap : String → CurrentWffTree) (trueKey : String)
    (keys : List String) : CurrentWffReturnView :=
  if keys = [] then .constant false
  else if trueKey ∈ keys then currentWffBuildReturn .xnor ((keys.erase trueKey).map heap)
  else currentWffBuildReturn .parity (keys.map heap)

theorem current_wff_true_heap_codec (heap : String → CurrentWffTree) (trueKey : String)
    (hreflect : ∀ key, heap key = .constant true ↔ key = trueKey) (keys : List String) :
    (.constant true ∈ keys.map heap ↔ trueKey ∈ keys) ∧
      (keys.map heap).erase (.constant true) = (keys.erase trueKey).map heap := by
  induction keys with
  | nil => simp
  | cons key tail ih =>
    have ht : heap trueKey = .constant true := (hreflect trueKey).mpr rfl
    by_cases hk : key = trueKey
    · subst key
      simp [ht]
    · have he : heap key ≠ .constant true := fun h => hk ((hreflect key).mp h)
      constructor
      · simp only [List.map_cons,List.mem_cons]
        simpa only [he,Ne.symm he,hk,Ne.symm hk,false_or] using ih.1
      · simp only [List.map_cons,List.erase_cons,beq_iff_eq,he,hk,↓reduceIte]
        rw [ih.2]

theorem current_wff_parity_return_exact (heap : String → CurrentWffTree) (trueKey : String)
    (hreflect : ∀ key, heap key = .constant true ↔ key = trueKey) (keys : List String) :
    currentWffParityReturn heap trueKey keys = currentWffReducerReturn .parity (keys.map heap) := by
  have hc := current_wff_true_heap_codec heap trueKey hreflect keys
  simp only [currentWffParityReturn,currentWffReducerReturn,List.map_eq_nil_iff,hc.1,hc.2]
  rfl

theorem current_wff_heap_parity_fold (heap : String → CurrentWffTree) (assignment : Nat → Bool)
    (keys : List String) :
    currentWffStackValue .parity assignment (keys.map heap) =
      currentXorListParity keys (fun key => currentWffTreeValue assignment (heap key)) := by
  induction keys with
  | nil => rfl
  | cons key tail ih =>
    change xor (currentWffTreeValue assignment (heap key))
      (currentWffStackValue .parity assignment (tail.map heap)) = _
    rw [ih]
    rfl

-- Complete source-selected stack and identity dictionary, followed by the
-- actual zero/one/multi return. No supplied trace, parity fold or result oracle.
theorem current_wff_parity_return_complete (heap : String → CurrentWffTree)
    (trueKey falseKey : String) (assignment : Nat → Bool)
    (hreflect : ∀ key, heap key = .constant true ↔ key = trueKey)
    (hfalse : heap falseKey = .constant false) (node : CurrentWffParityNode) :
    let result := currentWffParityLoop trueKey falseKey ([node],[])
    result.Nodup ∧ currentWffReturnValue assignment (currentWffParityReturn heap trueKey result) =
      currentWffParityValue (fun key => currentWffTreeValue assignment (heap key)) node := by
  have ht : currentWffTreeValue assignment (heap trueKey) = true := by
    rw [(hreflect trueKey).mpr rfl]; rfl
  have hf : currentWffTreeValue assignment (heap falseKey) = false := by rw [hfalse]; rfl
  have hs := current_wff_parity_source_stack_complete trueKey falseKey
    (fun key => currentWffTreeValue assignment (heap key)) ht hf node
  refine ⟨hs.1,?_⟩
  rw [current_wff_parity_return_exact heap trueKey hreflect,
    current_wff_reducer_return_value .parity assignment _ (Or.inl rfl),current_wff_heap_parity_fold]
  have hv := hs.2
  rw [current_wff_parity_finish trueKey _ _ ht] at hv
  exact hv

end CryptoQUBO
