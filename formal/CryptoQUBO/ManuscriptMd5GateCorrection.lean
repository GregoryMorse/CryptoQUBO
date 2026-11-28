module
public import CryptoQUBO.IndexedFamily
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def currentMd5GateEnergy (a b c z s : Bool) : Int :=
  -7*bit a-8*bit b-5*bit c-7*bit z+4*bit a*bit b+2*bit a*bit c+
    4*bit a*bit z+3*bit b*bit c+4*bit b*bit z+2*bit c*bit z+
    6*bit s*bit a+8*bit s*bit b+4*bit s*bit c+6*bit s*bit z-10*bit s+11

def correctedMd5GateWitness (a b c z : Bool) : Bool :=
  (!b) && decide (bit a+bit c+bit z=1)

def currentMd5GateAssignment (a b c z s : Bool) : Assignment 5 :=
  fun i => match i.val with | 0 => a | 1 => b | 2 => c | 3 => z | _ => s

def currentMd5GateQubo : Quadratic 5 where
  constant := 11
  linear := fun i => match i.val with | 0 => -7 | 1 => -8 | 2 => -5 | 3 => -7 | _ => -10
  pair := fun i j => match i.val,j.val with
    | 0,1 => 4 | 0,2 => 2 | 0,3 => 4 | 0,4 => 6
    | 1,2 => 3 | 1,3 => 4 | 1,4 => 8
    | 2,3 => 2 | 2,4 => 4 | 3,4 => 6 | _,_ => 0

theorem current_md5_eq44_qubo_eval (a b c z s : Bool) :
    currentMd5GateQubo.eval (currentMd5GateAssignment a b c z s)=
      currentMd5GateEnergy a b c z s := by
  have h : ∀ a b c z s : Bool,
      currentMd5GateQubo.eval (currentMd5GateAssignment a b c z s)=
        currentMd5GateEnergy a b c z s := by decide +kernel
  exact h a b c z s

theorem corrected_md5_eq44_zero_witness (a b c z s : Bool) :
    0≤currentMd5GateEnergy a b c z s ∧
      (currentMd5GateEnergy a b c z s=0 ↔
        z=Bool.xor a (b || !c) ∧ s=correctedMd5GateWitness a b c z) := by
  have h : ∀ a b c z s : Bool,
      0≤currentMd5GateEnergy a b c z s ∧
        (currentMd5GateEnergy a b c z s=0 ↔
          z=Bool.xor a (b || !c) ∧ s=correctedMd5GateWitness a b c z) := by decide +kernel
  exact h a b c z s

theorem corrected_md5_eq44_qubo_encodes :
    Encodes
      (fun (x : Bool × Bool × Bool × Bool) (s : Bool) =>
        currentMd5GateQubo.eval (currentMd5GateAssignment x.1 x.2.1 x.2.2.1 x.2.2.2 s))
      (fun x => x.2.2.2=Bool.xor x.1 (x.2.1 || !x.2.2.1)) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0≤currentMd5GateQubo.eval (currentMd5GateAssignment x.1 x.2.1 x.2.2.1 x.2.2.2 s)
    rw [current_md5_eq44_qubo_eval]
    exact (corrected_md5_eq44_zero_witness _ _ _ _ _).1
  · intro x
    simp only [current_md5_eq44_qubo_eval]
    constructor
    · rintro ⟨s,hs⟩
      exact ((corrected_md5_eq44_zero_witness _ _ _ _ s).2.mp hs).1
    · intro h
      refine ⟨correctedMd5GateWitness x.1 x.2.1 x.2.2.1 x.2.2.2,?_⟩
      exact (corrected_md5_eq44_zero_witness _ _ _ _ _).2.mpr ⟨h,rfl⟩

theorem corrected_md5_eq44_witness_condition_minimizes (a b c z : Bool)
    (hw : correctedMd5GateWitness a b c z=true) (s : Bool) :
    currentMd5GateEnergy a b c z true=0 ∧
      currentMd5GateEnergy a b c z true≤currentMd5GateEnergy a b c z s := by
  have h : ∀ a b c z s : Bool,
      correctedMd5GateWitness a b c z=true →
        currentMd5GateEnergy a b c z true=0 ∧
          currentMd5GateEnergy a b c z true≤currentMd5GateEnergy a b c z s := by decide +kernel
  exact h a b c z s hw

end CryptoQUBO
