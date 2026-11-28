module
public import CryptoQUBO.CurrentCnfPacketGuard
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Source order: a,b,c,ab,ac,bc,as,bs,cs,s,constant.
def cnfCommonAuxEnergy (q : Fin 11 → Int) (a b c s : Bool) : Int :=
  let A : Int := if a then 1 else 0
  let B : Int := if b then 1 else 0
  let C : Int := if c then 1 else 0
  let S : Int := if s then 1 else 0
  q 0*A+q 1*B+q 2*C+q 3*A*B+q 4*A*C+q 5*B*C+
    q 6*A*S+q 7*B*S+q 8*C*S+q 9*S+q 10

def cnfCommonAuxFeasible (q : Fin 11 → Int) (truth : Bool → Bool → Bool → Bool)
    (sub : Bool → Bool → Bool) : Prop :=
  (∀ a b c, truth a b c=true → cnfCommonAuxEnergy q a b c (sub a b)=0) ∧
  ∀ a b c s, (if truth a b c then 0 else 1) ≤ cnfCommonAuxEnergy q a b c s

def cnfCommonAuxGuard (q : Fin 11 → Int) (truth : Bool → Bool → Bool → Bool)
    (sub : Bool → Bool → Bool) : Bool :=
  [false,true].all (fun a => [false,true].all (fun b => [false,true].all (fun c =>
    decide (truth a b c=true → cnfCommonAuxEnergy q a b c (sub a b)=0) &&
    [false,true].all (fun s => decide ((if truth a b c then 0 else 1) ≤
      cnfCommonAuxEnergy q a b c s)))))

theorem current_cnf_common_aux_guard_exact (q : Fin 11 → Int)
    (truth : Bool → Bool → Bool → Bool) (sub : Bool → Bool → Bool) :
    cnfCommonAuxGuard q truth sub=true ↔ cnfCommonAuxFeasible q truth sub := by
  simp only [cnfCommonAuxGuard,List.all_eq_true,Bool.and_eq_true,decide_eq_true_eq]
  constructor
  · intro h
    constructor
    · intro a b c; exact (h a (by cases a <;> simp) b (by cases b <;> simp)
        c (by cases c <;> simp)).1
    · intro a b c s; exact (h a (by cases a <;> simp) b (by cases b <;> simp)
        c (by cases c <;> simp)).2 s (by cases s <;> simp)
  · intro h a _ b _ c _; exact ⟨h.1 a b c,fun s _ => h.2 a b c s⟩

theorem current_cnf_common_aux_nonnegative (q : Fin 11 → Int)
    (truth : Bool → Bool → Bool → Bool) (sub : Bool → Bool → Bool)
    (h : cnfCommonAuxFeasible q truth sub) (a b c s : Bool) :
    0 ≤ cnfCommonAuxEnergy q a b c s := by
  have hb := h.2 a b c s
  cases ht : truth a b c <;> simp [ht] at hb <;> omega

theorem current_cnf_common_aux_zero_truth (q : Fin 11 → Int)
    (truth : Bool → Bool → Bool → Bool) (sub : Bool → Bool → Bool)
    (h : cnfCommonAuxFeasible q truth sub) (a b c s : Bool)
    (hz : cnfCommonAuxEnergy q a b c s=0) : truth a b c=true := by
  have hb := h.2 a b c s
  cases ht : truth a b c <;> simp [ht,hz] at hb ⊢

theorem current_cnf_common_aux_exists_zero (q : Fin 11 → Int)
    (truth : Bool → Bool → Bool → Bool) (sub : Bool → Bool → Bool)
    (h : cnfCommonAuxFeasible q truth sub) (a b c : Bool) :
    (∃ s,cnfCommonAuxEnergy q a b c s=0) ↔ truth a b c=true := by
  constructor
  · rintro ⟨s,hs⟩; exact current_cnf_common_aux_zero_truth q truth sub h a b c s hs
  · intro ht; exact ⟨sub a b,h.1 a b c ht⟩

end CryptoQUBO
