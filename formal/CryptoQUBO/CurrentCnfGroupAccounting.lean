module
public import CryptoQUBO.CurrentCnfGroupEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Group overlap is retained: consumed rows form a union, not a disjoint partition.
def cnfGroupConsumed {α : Type} (groups : List (List α)) (row : α) : Prop :=
  ∃ group∈groups,row∈group

theorem current_cnf_group_consumed_append {α : Type} (groups more : List (List α)) (row : α) :
    cnfGroupConsumed (groups++more) row ↔ cnfGroupConsumed groups row ∨ cnfGroupConsumed more row := by
  simp only [cnfGroupConsumed,List.mem_append,or_and_right,exists_or]

theorem current_cnf_group_exclusion_accounting {α : Type} (original : List α)
    (groups : List (List α)) (sat : α → Prop)
    (hs : ∀ group∈groups,∀ row∈group,row∈original) :
    ((∀ group∈groups,∀ row∈group,sat row) ∧
      (∀ row∈original,¬cnfGroupConsumed groups row → sat row)) ↔
      ∀ row∈original,sat row := by
  constructor
  · rintro ⟨hg,hr⟩ row hrow
    by_cases hc : cnfGroupConsumed groups row
    · obtain ⟨group,hgroup,hin⟩ := hc
      exact hg group hgroup row hin
    · exact hr row hrow hc
  · intro h
    exact ⟨fun group hg row hr => h row (hs group hg row hr),fun row hr _ => h row hr⟩

theorem current_cnf_group_two_stage_accounting {α : Type} (original : List α)
    (groups more : List (List α)) (sat : α → Prop)
    (hs : ∀ group∈groups++more,∀ row∈group,row∈original) :
    ((∀ group∈groups,∀ row∈group,sat row) ∧
      (∀ group∈more,∀ row∈group,sat row) ∧
      (∀ row∈original,¬cnfGroupConsumed groups row → ¬cnfGroupConsumed more row → sat row)) ↔
      ∀ row∈original,sat row := by
  have h := current_cnf_group_exclusion_accounting original (groups++more) sat hs
  simpa only [List.forall_mem_append,current_cnf_group_consumed_append,not_or,
    and_imp,and_assoc] using h

theorem current_cnf_group_residual_guard_accounting
    (original : List (List (Bool × String)))
    (groups more : List (List (List (Bool × String)))) (x : String → Bool)
    (hs : ∀ group∈groups++more,∀ row∈group,row∈original)
    (hcover : ∀ row∈original,2<row.length →
      cnfGroupConsumed groups row ∨ cnfGroupConsumed more row)
    (hmore : ∀ group∈more,∀ row∈group,2<row.length) :
    ((∀ group∈groups,∀ row∈group,CnfSourceClause row x) ∧
      (∀ group∈more,∀ row∈group,CnfSourceClause row x) ∧
      (∀ row∈original,¬cnfGroupConsumed groups row → row.length≤2 → CnfSourceClause row x)) ↔
      ∀ row∈original,CnfSourceClause row x := by
  rw [←current_cnf_group_two_stage_accounting original groups more (fun row => CnfSourceClause row x) hs]
  constructor
  · rintro ⟨hg,hm,hr⟩
    refine ⟨hg,hm,?_⟩
    intro row hrow hng hnm
    have hl : row.length≤2 := by
      by_contra h
      exact (hcover row hrow (by omega)).elim hng hnm
    exact hr row hrow hng hl
  · rintro ⟨hg,hm,hr⟩
    refine ⟨hg,hm,?_⟩
    intro row hrow hng hl
    apply hr row hrow hng
    rintro ⟨group,hgroup,hin⟩
    have := hmore group hgroup row hin
    omega

-- The exact source LP dot product for n=3 and no substitution variables.
def cnfGroupSourceFeatures (a b c : Bool) : Fin 7 → Int :=
  ![bit a,bit b,bit c,bit a*bit b,bit a*bit c,bit b*bit c,1]

def cnfGroupSourceDot (coeff : Fin 7 → Int) (a b c : Bool) : Int :=
  (List.ofFn (fun i : Fin 7 => coeff i*cnfGroupSourceFeatures a b c i)).sum

theorem current_cnf_group_source_dot (coeff : Fin 7 → Int) (a b c : Bool) :
    cnfGroupSourceDot coeff a b c=cnfGroupPacketEnergy coeff a b c := by
  simp [cnfGroupSourceDot,cnfGroupSourceFeatures,List.ofFn_succ,List.ofFn_zero,
    cnfGroupPacketEnergy,mul_assoc]
  omega

theorem current_cnf_group_source_rows (coeff : Fin 7 → Int) (mask : TernaryMask) :
    (∀ a b c,if ternaryTruth mask a b c then cnfGroupSourceDot coeff a b c=0
      else -cnfGroupSourceDot coeff a b c≤(-1:Int)) ↔ cnfGroupPacketFeasible coeff mask := by
  simp only [current_cnf_group_source_dot,cnfGroupPacketFeasible]
  constructor <;> intro h a b c <;> have hh := h a b c <;>
    cases hv : ternaryTruth mask a b c <;>
    simp [hv] at hh ⊢ <;> omega

end CryptoQUBO
