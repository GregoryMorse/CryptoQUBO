module
public import CryptoQUBO.Basic
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def currentSelectionEnergy (a b c z s : Bool) : Int :=
  -2*bit a-2*bit b-bit c+5*bit z+3*bit a*bit b+bit a*bit c-
    2*bit a*bit z+2*bit b*bit c-4*bit b*bit z-2*bit c*bit z+
    4*bit s*bit a+6*bit s*bit b+2*bit s*bit c-4*bit s*bit z-2*bit s+2

def currentSelectionWitness (a b c z : Bool) : Bool :=
  decide (bit a+bit b+bit c+1-bit z=1)

def currentSelectionAssignment (a b c z s : Bool) : Assignment 5 :=
  fun i => match i.val with | 0 => a | 1 => b | 2 => c | 3 => z | _ => s

def currentSelectionQubo : Quadratic 5 where
  constant := 2
  linear := fun i => match i.val with | 0 => -2 | 1 => -2 | 2 => -1 | 3 => 5 | _ => -2
  pair := fun i j => match i.val,j.val with
    | 0,1 => 3 | 0,2 => 1 | 0,3 => -2 | 0,4 => 4
    | 1,2 => 2 | 1,3 => -4 | 1,4 => 6
    | 2,3 => -2 | 2,4 => 2 | 3,4 => -4 | _,_ => 0

theorem current_selection_eq42_qubo_eval (a b c z s : Bool) :
    currentSelectionQubo.eval (currentSelectionAssignment a b c z s)=
      currentSelectionEnergy a b c z s := by
  have h : ∀ a b c z s : Bool,
      currentSelectionQubo.eval (currentSelectionAssignment a b c z s)=
        currentSelectionEnergy a b c z s := by decide +kernel
  exact h a b c z s

theorem current_selection_eq42_zero_witness (a b c z s : Bool) :
    0≤currentSelectionEnergy a b c z s ∧
      (currentSelectionEnergy a b c z s=0 ↔
        z=((a && b) || (!a && c)) ∧ s=currentSelectionWitness a b c z) := by
  have h : ∀ a b c z s : Bool,
      0≤currentSelectionEnergy a b c z s ∧
        (currentSelectionEnergy a b c z s=0 ↔
          z=((a && b) || (!a && c)) ∧ s=currentSelectionWitness a b c z) := by decide +kernel
  exact h a b c z s

theorem current_selection_eq42_qubo_encodes :
    Encodes
      (fun (x : Bool × Bool × Bool × Bool) (s : Bool) =>
        currentSelectionQubo.eval (currentSelectionAssignment x.1 x.2.1 x.2.2.1 x.2.2.2 s))
      (fun x => x.2.2.2=((x.1 && x.2.1) || (!x.1 && x.2.2.1))) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0≤currentSelectionQubo.eval (currentSelectionAssignment x.1 x.2.1 x.2.2.1 x.2.2.2 s)
    rw [current_selection_eq42_qubo_eval]
    exact (current_selection_eq42_zero_witness _ _ _ _ _).1
  · intro x
    simp only [current_selection_eq42_qubo_eval]
    constructor
    · rintro ⟨s,hs⟩
      exact ((current_selection_eq42_zero_witness _ _ _ _ s).2.mp hs).1
    · intro h
      refine ⟨currentSelectionWitness x.1 x.2.1 x.2.2.1 x.2.2.2,?_⟩
      exact (current_selection_eq42_zero_witness _ _ _ _ _).2.mpr ⟨h,rfl⟩

theorem current_selection_eq42_witness_condition_minimizes (a b c z : Bool)
    (hz : z=((a && b) || (!a && c)))
    (hw : currentSelectionWitness a b c z=true) (s : Bool) :
    currentSelectionEnergy a b c z true=0 ∧
      currentSelectionEnergy a b c z true≤currentSelectionEnergy a b c z s := by
  have h : ∀ a b c z s : Bool,
      z=((a && b) || (!a && c)) → currentSelectionWitness a b c z=true →
        currentSelectionEnergy a b c z true=0 ∧
          currentSelectionEnergy a b c z true≤currentSelectionEnergy a b c z s := by decide +kernel
  exact h a b c z s hz hw

def currentMajorityEnergy (a b c z : Bool) : Int :=
  3*bit z+bit a*bit b+bit a*bit c-2*bit a*bit z+
    bit b*bit c-2*bit b*bit z-2*bit c*bit z

def currentMajorityAssignment (a b c z : Bool) : Assignment 4 :=
  fun i => match i.val with | 0 => a | 1 => b | 2 => c | _ => z

def currentMajorityQubo : Quadratic 4 where
  constant := 0
  linear := fun i => if i.val=3 then 3 else 0
  pair := fun i j => match i.val,j.val with
    | 0,1 => 1 | 0,2 => 1 | 0,3 => -2
    | 1,2 => 1 | 1,3 => -2 | 2,3 => -2 | _,_ => 0

theorem current_majority_eq43_qubo_eval (a b c z : Bool) :
    currentMajorityQubo.eval (currentMajorityAssignment a b c z)=
      currentMajorityEnergy a b c z := by
  have h : ∀ a b c z : Bool,
      currentMajorityQubo.eval (currentMajorityAssignment a b c z)=
        currentMajorityEnergy a b c z := by decide +kernel
  exact h a b c z

theorem current_majority_eq43_correct (a b c z : Bool) :
    0≤currentMajorityEnergy a b c z ∧
      (currentMajorityEnergy a b c z=0 ↔
        z=((a && b) || (a && c) || (b && c))) := by
  have h : ∀ a b c z : Bool,
      0≤currentMajorityEnergy a b c z ∧
        (currentMajorityEnergy a b c z=0 ↔
          z=((a && b) || (a && c) || (b && c))) := by decide +kernel
  exact h a b c z

theorem current_majority_eq43_no_aux_qubo_encodes :
    Encodes
      (fun (x : Bool × Bool × Bool × Bool) (_ : Unit) =>
        currentMajorityQubo.eval (currentMajorityAssignment x.1 x.2.1 x.2.2.1 x.2.2.2))
      (fun x => x.2.2.2=((x.1 && x.2.1) || (x.1 && x.2.2.1) || (x.2.1 && x.2.2.1))) := by
  refine ⟨?_,?_⟩
  · intro x _
    change 0≤currentMajorityQubo.eval (currentMajorityAssignment x.1 x.2.1 x.2.2.1 x.2.2.2)
    rw [current_majority_eq43_qubo_eval]
    exact (current_majority_eq43_correct _ _ _ _).1
  · intro x
    simp only [current_majority_eq43_qubo_eval]
    constructor
    · rintro ⟨_,hs⟩
      exact (current_majority_eq43_correct _ _ _ _).2.mp hs
    · intro h
      exact ⟨(),(current_majority_eq43_correct _ _ _ _).2.mpr h⟩

end CryptoQUBO
