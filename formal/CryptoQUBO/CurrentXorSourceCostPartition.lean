module
public import CryptoQUBO.CurrentXorSearchCandidateSampling
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option backward.isDefEq.respectTransparency false
namespace CryptoQUBO

/-- Exact helper branch and signed integer result; bit_count inputs are Nat,
    while the source's subsequent cost deltas use Python signed integers. -/
def currentXorSourceDirectAuxiliaries (weight : Int) : Int :=
  if weight≤1 then 0 else (((weight-1).toNat.size : Int)-1)

/-- Literal source proxy, including its linear terms. Int division by the
    positive constant two has the same floor convention as Python //. -/
def currentXorSourceDirectProxy (weight : Int) : Int :=
  let auxiliaries := currentXorSourceDirectAuxiliaries weight
  weight*(weight+1)/2 + weight*auxiliaries + auxiliaries*(auxiliaries+1)/2

/-- Finite execution relation for exact xor_partition_widths integer loop.
    It includes every option, without silently imposing limit>=3. Diverging
    loops have no finite derivation; this is not a new Python error branch. -/
inductive CurrentXorSourcePartitionExec : Int → Option Int → List Int → Prop where
  | direct : (weight : Int) → CurrentXorSourcePartitionExec weight none [weight]
  | stopped : (weight limit : Int) → (guard : weight≤limit) →
      CurrentXorSourcePartitionExec weight (some limit) [weight]
  | step : (weight limit : Int) → (guard : limit<weight) → (rest : List Int) →
      (tail : CurrentXorSourcePartitionExec (weight-limit+2) (some limit) rest) →
      CurrentXorSourcePartitionExec weight (some limit) (limit::rest)

/-- Exact auxiliary helper result from its source-computed partition widths. -/
def currentXorSourceAuxiliariesFromWidths (widths : List Int) : Int :=
  (widths.map currentXorSourceDirectAuxiliaries).sum + (widths.length : Int)-1

def currentXorSourceProxyFromWidths (widths : List Int) : Int :=
  (widths.map currentXorSourceDirectProxy).sum

/-- The no-partition path returns precisely the original singleton width. -/
theorem current_xor_source_partition_direct (weight : Int) (widths : List Int) :
    CurrentXorSourcePartitionExec weight none widths ↔ widths=[weight] := by
  constructor
  · intro run
    cases run
    rfl
  · rintro rfl
    exact .direct weight

/-- The source finite execution retains its exact first-branch boundary. -/
theorem current_xor_source_partition_stopped (weight limit : Int)
    (stopped : weight≤limit) (widths : List Int) :
    CurrentXorSourcePartitionExec weight (some limit) widths ↔ widths=[weight] := by
  constructor
  · intro run
    cases run with
    | stopped => rfl
    | step _ _ active => omega
  · rintro rfl
    exact .stopped weight limit stopped

/-- An entered loop cannot return for any limit<=2: its weight does not
    decrease. This identifies an actual source totality boundary, not a
    restriction introduced into the original source API. -/
theorem current_xor_source_partition_nonprogress (weight limit : Int)
    (active : limit<weight) (nonprogress : limit≤2) (widths : List Int) :
    ¬CurrentXorSourcePartitionExec weight (some limit) widths := by
  have noRun : ∀ returned : List Int,∀ value : Int,limit<value →
      ¬CurrentXorSourcePartitionExec value (some limit) returned := by
    intro returned
    induction returned with
    | nil => intro value above run; cases run
    | cons head rest ih =>
      intro value above run
      cases run with
      | stopped _ _ guard => omega
      | step _ _ _ _ tail => exact ih _ (by omega) tail
  exact noRun widths weight active

/-- Finite source widths are never empty, so len(widths)-1 is exact and
    does not create a fictitious negative auxiliary count at the API boundary. -/
theorem current_xor_source_partition_nonempty (weight : Int) (limit : Option Int)
    (widths : List Int) (run : CurrentXorSourcePartitionExec weight limit widths) :
    widths≠[] := by
  cases run <;> simp


/-- Exact deterministic helper return; source order of partition widths is
    retained, rather than replaced by a bag or a supplied cost witness. -/
theorem current_xor_source_partition_unique (weight : Int) (limit : Option Int)
    (left right : List Int)
    (first : CurrentXorSourcePartitionExec weight limit left)
    (second : CurrentXorSourcePartitionExec weight limit right) : left=right := by
  induction first generalizing right with
  | direct weight =>
    cases second
    rfl
  | stopped weight limit guard =>
    cases second with
    | stopped => rfl
    | step _ _ active => omega
  | step weight limit active rest tail ih =>
    cases second with
    | stopped _ _ guard => omega
    | step _ _ _ remaining run => exact congrArg (List.cons limit) (ih remaining run)

/-- The direct source path computes both complete cost helpers with their
    singleton width, preserving the source's len(widths)-1 correction. -/
theorem current_xor_source_direct_costs (weight : Int) :
    currentXorSourceAuxiliariesFromWidths [weight]=currentXorSourceDirectAuxiliaries weight ∧
      currentXorSourceProxyFromWidths [weight]=currentXorSourceDirectProxy weight := by
  simp [currentXorSourceAuxiliariesFromWidths,currentXorSourceProxyFromWidths]


/-- Exact ordered widths of any source run with this many loop iterations.
    The tail width is in the source stopping region and greater than two. -/
theorem current_xor_source_partition_replicate (limit tail : Int)
    (progress : 2<limit) (tailLower : 2<tail) (tailUpper : tail≤limit) (count : Nat) :
    CurrentXorSourcePartitionExec (tail+(count : Int)*(limit-2)) (some limit)
      (List.replicate count limit++[tail]) := by
  induction count with
  | zero => simpa using CurrentXorSourcePartitionExec.stopped tail limit tailUpper
  | succ count ih =>
    have active : limit<tail+((count+1 : Nat) : Int)*(limit-2) := by
      have nonnegative : (0 : Int)≤count := Int.natCast_nonneg count
      push_cast
      nlinarith
    have next : tail+((count+1 : Nat) : Int)*(limit-2)-limit+2=
        tail+(count : Int)*(limit-2) := by push_cast; ring
    simpa only [List.replicate_succ,List.cons_append] using
      CurrentXorSourcePartitionExec.step _ limit active _ (next.symm ▸ ih)

/-- Source loop counts and ordered return widths are derived arithmetically
    for every Nat bit_count and every terminating positive partition limit.
    The invalid options remain covered separately by nonprogress, not hidden. -/
theorem current_xor_source_partition_closed_form (weight limit : Nat)
    (progress : 3≤limit) :
    let count := (weight-3)/(limit-2)
    let tail := if weight<3 then weight else (weight-3)%(limit-2)+3
    CurrentXorSourcePartitionExec weight (some limit)
      ((List.replicate count limit).map Int.ofNat++[(tail : Int)]) := by
  dsimp only
  by_cases small : weight<3
  · have countZero : (weight-3)/(limit-2)=0 := by simp [Nat.sub_eq_zero_of_le (by omega : weight≤3)]
    simp only [countZero,List.replicate_zero,List.map_nil,List.nil_append,ite_eq_left small]
    exact .stopped _ _ (by omega)
  · rw [ite_eq_right small]
    have positive : 0<limit-2 := by omega
    have remainder := Nat.mod_lt (weight-3) positive
    have division := Nat.mod_add_div (weight-3) (limit-2)
    rw [Nat.mul_comm (limit-2)] at division
    have exactWeight : ((weight-3)%(limit-2)+3 : Nat)+
        ((weight-3)/(limit-2))*(limit-2)=weight := by omega
    have castWeight : (((weight-3)%(limit-2)+3 : Nat) : Int)+
        (((weight-3)/(limit-2) : Nat) : Int)*((limit : Int)-2)=(weight : Int) := by
      have castLimit : ((limit-2 : Nat) : Int)=(limit : Int)-2 := by omega
      have castEquation := congrArg (fun value : Nat => (value : Int)) exactWeight
      simp only [Nat.cast_add,Nat.cast_mul,Nat.cast_ofNat,castLimit] at castEquation
      exact castEquation
    have run := current_xor_source_partition_replicate (limit : Int)
      (((weight-3)%(limit-2)+3 : Nat) : Int) (by omega) (by omega) (by omega)
      ((weight-3)/(limit-2))
    rw [castWeight] at run
    simpa only [List.map_replicate,Int.ofNat_eq_natCast] using run


/-- Derived finite evaluator for the exact source loop. None means there is
    no finite source return, not a newly added Python error or fallback. -/
def currentXorSourcePartitionWidths (weight : Int) (limit : Option Int) : Option (List Int) :=
  match limit with
  | none => some [weight]
  | some bound =>
    if weight≤bound then some [weight]
    else if 2<bound then
      let count := (weight.toNat-3)/(bound.toNat-2)
      let tail : Int := ((weight.toNat-3)%(bound.toNat-2)+3 : Nat)
      some (List.replicate count bound++[tail])
    else none

/-- Every evaluator return is exactly the source's finite ordered execution,
    and every finite source execution returns that same result. -/
theorem current_xor_source_partition_evaluator_correct (weight : Int) (limit : Option Int)
    (widths : List Int) :
    currentXorSourcePartitionWidths weight limit=some widths ↔
      CurrentXorSourcePartitionExec weight limit widths := by
  cases limit with
  | none =>
    rw [current_xor_source_partition_direct]
    simp [currentXorSourcePartitionWidths,eq_comm]
  | some bound =>
    by_cases stopped : weight≤bound
    · rw [current_xor_source_partition_stopped weight bound stopped]
      simp [currentXorSourcePartitionWidths,stopped,eq_comm]
    · by_cases progress : 2<bound
      · have positiveWeight : 0≤weight := by omega
        have positiveBound : 0≤bound := by omega
        have weightCast := Int.toNat_of_nonneg positiveWeight
        have boundCast := Int.toNat_of_nonneg positiveBound
        have natProgress : 3≤bound.toNat := by omega
        have notSmall : ¬weight.toNat<3 := by omega
        have run := current_xor_source_partition_closed_form weight.toNat bound.toNat natProgress
        simp only [ite_eq_right notSmall,List.map_replicate,Int.ofNat_eq_natCast,
          weightCast,boundCast] at run
        simp only [currentXorSourcePartitionWidths,ite_eq_right stopped,ite_eq_left progress,
          Option.some.injEq]
        constructor
        · intro equal
          exact equal ▸ run
        · intro actual
          exact current_xor_source_partition_unique weight (some bound) _ _ run actual
      · have impossible := current_xor_source_partition_nonprogress weight bound
          (by omega) (by omega) widths
        simp [currentXorSourcePartitionWidths,stopped,progress,impossible]

/-- Full source totality classification, including entered invalid loops.
    No partition option is silently removed from the theorem domain. -/
theorem current_xor_source_partition_totality (weight : Int) (limit : Option Int) :
    (∃ widths,CurrentXorSourcePartitionExec weight limit widths) ↔
      limit=none ∨ ∃ bound,limit=some bound ∧ (weight≤bound ∨ 2<bound) := by
  cases limit with
  | none => exact ⟨fun _ => Or.inl rfl,fun _ => ⟨[weight],.direct weight⟩⟩
  | some bound =>
    constructor
    · rintro ⟨widths,run⟩
      refine Or.inr ⟨bound,rfl,?_⟩
      by_cases stopped : weight≤bound
      · exact Or.inl stopped
      · by_cases progress : 2<bound
        · exact Or.inr progress
        · exact False.elim (current_xor_source_partition_nonprogress weight bound
            (by omega) (by omega) widths run)
    · intro permitted
      have condition : weight≤bound ∨ 2<bound := by simpa using permitted
      rcases condition with stopped | progress
      · exact ⟨[weight],.stopped weight bound stopped⟩
      · cases computed : currentXorSourcePartitionWidths weight (some bound) with
        | none =>
          by_cases stopped : weight≤bound <;>
            simp [currentXorSourcePartitionWidths,progress,stopped] at computed
        | some widths => exact ⟨widths,(current_xor_source_partition_evaluator_correct _ _ _).mp computed⟩

/-- Literal two cost helpers from the SAME source-derived ordered widths. -/
def currentXorSourceAuxiliaries (weight : Int) (limit : Option Int) : Option Int :=
  (currentXorSourcePartitionWidths weight limit).map currentXorSourceAuxiliariesFromWidths

def currentXorSourceProxy (weight : Int) (limit : Option Int) : Option Int :=
  (currentXorSourcePartitionWidths weight limit).map currentXorSourceProxyFromWidths

/-- A finite actual width run determines BOTH complete integer helper returns;
    costs are computed by source definitions rather than a score callback. -/
theorem current_xor_source_cost_helpers_from_run (weight : Int) (limit : Option Int)
    (widths : List Int) (run : CurrentXorSourcePartitionExec weight limit widths) :
    currentXorSourceAuxiliaries weight limit=some (currentXorSourceAuxiliariesFromWidths widths) ∧
      currentXorSourceProxy weight limit=some (currentXorSourceProxyFromWidths widths) := by
  have exactWidths := (current_xor_source_partition_evaluator_correct weight limit widths).mpr run
  simp only [currentXorSourceAuxiliaries,currentXorSourceProxy,exactWidths,Option.map_some,and_self]

/-- Exact no-partition cost API, at every signed width including boundaries. -/
theorem current_xor_source_cost_helpers_direct (weight : Int) :
    currentXorSourceAuxiliaries weight none=some (currentXorSourceDirectAuxiliaries weight) ∧
      currentXorSourceProxy weight none=some (currentXorSourceDirectProxy weight) := by
  have run := current_xor_source_cost_helpers_from_run weight none [weight] (.direct weight)
  simpa only [(current_xor_source_direct_costs weight).1,
    (current_xor_source_direct_costs weight).2] using run

end CryptoQUBO
