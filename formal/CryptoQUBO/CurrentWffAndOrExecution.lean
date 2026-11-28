module
public import CryptoQUBO.CurrentWffReducerReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Source-selected branches, with pending top at head. This selector is used only
-- for AND/OR; parity retains its separate live-object identity dictionary.
def currentWffStoreOrExit (g : CurrentWffGate) (e : CurrentWffTree)
    (tail seen : List CurrentWffTree) : Sum CurrentWffReturnView CurrentWffStackState :=
  if currentWffNegate e ∈ seen then .inl (.constant (!(currentWffUnit g)))
  else if e ∈ seen then .inr ⟨tail,seen⟩
  else .inr ⟨tail,seen++[e]⟩

def currentWffAndOrSelect (g : CurrentWffGate) (s : CurrentWffStackState) :
    Sum CurrentWffReturnView CurrentWffStackState :=
  match s.1 with
  | [] => .inl (currentWffReducerReturn g s.2)
  | e::tail =>
    match currentWffExpand g e with
    | some children => .inr ⟨children++tail,s.2⟩
    | none => match e with
      | .constant b =>
        if b = currentWffUnit g then .inr ⟨tail,s.2⟩ else .inl (.constant b)
      | _ => currentWffStoreOrExit g e tail s.2

theorem current_wff_store_step (g : CurrentWffGate) (e : CurrentWffTree)
    (tail seen : List CurrentWffTree) (t : CurrentWffStackState)
    (h : currentWffStoreOrExit g e tail seen = .inr t) :
    CurrentWffIdempotentStep g ⟨e::tail,seen⟩ t := by
  unfold currentWffStoreOrExit at h
  split at h
  · contradiction
  · split at h
    · cases h
      exact .repeated e tail seen (by assumption)
    · cases h
      exact .fresh e tail seen (by assumption)

theorem current_wff_selected_step (g : CurrentWffGate) (s t : CurrentWffStackState)
    (h : currentWffAndOrSelect g s = .inr t) : CurrentWffIdempotentStep g s t := by
  rcases s with ⟨pending,seen⟩
  cases pending with
  | nil => simp [currentWffAndOrSelect] at h
  | cons e tail =>
    cases he : currentWffExpand g e with
    | some children =>
      simp only [currentWffAndOrSelect,he] at h
      cases h
      exact .expand e tail seen children he
    | none =>
      cases e with
      | constant b =>
        simp only [currentWffAndOrSelect,currentWffExpand] at h
        split at h
        · rename_i hb
          cases h
          subst b
          exact .neutral tail seen
        · contradiction
      | atom a => exact current_wff_store_step g _ tail seen t (by simpa [currentWffAndOrSelect,he] using h)
      | negate a => exact current_wff_store_step g _ tail seen t (by simpa [currentWffAndOrSelect,he] using h)
      | binary tag a b => exact current_wff_store_step g _ tail seen t (by simpa [currentWffAndOrSelect,he] using h)

theorem current_wff_pending_complement (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (e : CurrentWffTree) (tail seen : List CurrentWffTree)
    (hn : currentWffNegate e ∈ seen) :
    currentWffStateValue g assignment ⟨e::tail,seen⟩ = !(currentWffUnit g) := by
  have hb := current_wff_idempotent_seen g hg assignment (currentWffNegate e) seen hn
  rw [current_wff_negate_value] at hb
  cases hv : currentWffTreeValue assignment e <;>
    cases hs : currentWffStackValue g assignment seen <;>
    cases hp : currentWffStackValue g assignment tail <;> cases g <;>
    simp_all [currentWffStateValue,currentWffStackValue,currentWffUnit,currentWffCombine]

-- Constants are never stored by this loop. This derived invariant justifies the
-- shared reducer's unconditional True-removal branch without narrowing inputs.
def CurrentWffConstantFree (seen : List CurrentWffTree) : Prop :=
  ∀ b, .constant b ∉ seen

theorem current_wff_store_contract (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (e : CurrentWffTree) (tail seen : List CurrentWffTree)
    (hseen : CurrentWffConstantFree seen) (he : ∀ b, e ≠ .constant b) :
    match currentWffStoreOrExit g e tail seen with
    | .inl result => currentWffReturnValue assignment result = currentWffStateValue g assignment ⟨e::tail,seen⟩
    | .inr t => CurrentWffConstantFree t.2 := by
  unfold currentWffStoreOrExit
  by_cases hn : currentWffNegate e ∈ seen
  · simp only [hn,↓reduceIte]
    exact (current_wff_pending_complement g hg assignment e tail seen hn).symm
  · simp only [hn,↓reduceIte]
    by_cases hm : e ∈ seen
    · simpa only [hm,↓reduceIte] using hseen
    · simp only [hm,↓reduceIte]
      intro b
      simp only [List.mem_append,List.mem_singleton,not_or]
      exact ⟨hseen b,Ne.symm (he b)⟩

theorem current_wff_selected_contract (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (s : CurrentWffStackState) (hseen : CurrentWffConstantFree s.2) :
    match currentWffAndOrSelect g s with
    | .inl result => currentWffReturnValue assignment result = currentWffStateValue g assignment s
    | .inr t => CurrentWffConstantFree t.2 := by
  rcases s with ⟨pending,seen⟩
  cases pending with
  | nil =>
    simp only [currentWffAndOrSelect]
    rw [current_wff_reducer_return_value g assignment seen (Or.inr (hseen true))]
    cases g <;> simp [currentWffStateValue,currentWffStackValue,currentWffUnit,currentWffCombine]
  | cons e tail =>
    cases hx : currentWffExpand g e with
    | some children => simpa [currentWffAndOrSelect,hx] using hseen
    | none =>
      cases e with
      | constant b =>
        simp only [currentWffAndOrSelect,currentWffExpand]
        by_cases hb : b = currentWffUnit g
        · simpa only [hb,↓reduceIte] using hseen
        · simp only [hb,↓reduceIte]
          have heq : b = !(currentWffUnit g) := by
            cases b <;> cases hu : currentWffUnit g <;> simp_all
          subst b
          exact (current_wff_constant_early_return g hg assignment tail seen).symm
      | atom a =>
        simpa [currentWffAndOrSelect,hx] using
          current_wff_store_contract g hg assignment (.atom a) tail seen hseen (by intro b; simp)
      | negate a =>
        simpa [currentWffAndOrSelect,hx] using
          current_wff_store_contract g hg assignment (.negate a) tail seen hseen (by intro b; simp)
      | binary tag a b =>
        simpa [currentWffAndOrSelect,hx] using
          current_wff_store_contract g hg assignment (.binary tag a b) tail seen hseen (by intro c; simp)

def currentWffAndOrExecute (g : CurrentWffGate) (s : CurrentWffStackState) : CurrentWffReturnView :=
  match _h : currentWffAndOrSelect g s with
  | .inl result => result
  | .inr t => currentWffAndOrExecute g t
termination_by currentWffPendingWeight s.1
decreasing_by
  exact current_wff_idempotent_step_decreases g s t (current_wff_selected_step g s t _h)

theorem current_wff_and_or_execute_value (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (s : CurrentWffStackState) (hseen : CurrentWffConstantFree s.2) :
    currentWffReturnValue assignment (currentWffAndOrExecute g s) = currentWffStateValue g assignment s := by
  suffices h : ∀ n, ∀ state : CurrentWffStackState, currentWffPendingWeight state.1 = n →
      CurrentWffConstantFree state.2 →
      currentWffReturnValue assignment (currentWffAndOrExecute g state) = currentWffStateValue g assignment state
      from h _ s rfl hseen
  intro n
  refine Nat.strongRecOn n ?_
  intro n ih state hn hfree
  have hc := current_wff_selected_contract g hg assignment state hfree
  rw [currentWffAndOrExecute]
  split
  · rename_i result he
    simpa only [he] using hc
  · rename_i t he
    have step := current_wff_selected_step g state t he
    have hw := current_wff_idempotent_step_decreases g state t step
    rw [hn] at hw
    have ht : CurrentWffConstantFree t.2 := by simpa only [he] using hc
    rw [ih _ hw t rfl ht]
    exact (current_wff_idempotent_step_preserves g hg assignment state t step).symm

theorem current_wff_and_or_source_return_complete (g : CurrentWffGate) (hg : g ≠ .parity)
    (assignment : Nat → Bool) (input : CurrentWffTree) :
    currentWffReturnValue assignment (currentWffAndOrExecute g ⟨[input],[]⟩) =
      currentWffTreeValue assignment input := by
  have h := current_wff_and_or_execute_value g hg assignment ⟨[input],[]⟩ (by intro b; simp)
  cases g <;> simpa [currentWffStateValue,currentWffStackValue,currentWffUnit,currentWffCombine] using h

end CryptoQUBO
