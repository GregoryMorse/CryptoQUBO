module
public import Std
/-! O-P051/standalone erratum section20: actual all-arity conjunction QUBO.
Offset n, linear -1, pair0, no auxiliaries, and empty arity are retained.
This refutes universally necessary exponential coefficient growth; it asserts
neither worst-case bounds nor the paper's conjectural small-variable optimum.
Ordinary complete proofs; no project imports, holes or new axioms. -/
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def bit (b : Bool) : Int := if b then 1 else 0

abbrev Assignment (n : Nat) := Fin n → Bool

structure Quadratic (n : Nat) where
  constant : Int
  linear : Fin n → Int
  pair : Fin n → Fin n → Int

def Quadratic.eval {n : Nat} (q : Quadratic n) (x : Assignment n) : Int :=
  q.constant + (List.ofFn fun i => q.linear i * bit (x i)).sum +
    (List.ofFn fun i => (List.ofFn fun j =>
      if i.val < j.val then q.pair i j * bit (x i) * bit (x j) else 0).sum).sum

def Nonnegative {X A : Type} (energy : X → A → Int) : Prop :=
  ∀ x a, 0 ≤ energy x a

structure Encodes {X A : Type} (energy : X → A → Int) (relation : X → Prop) : Prop where
  nonnegative : Nonnegative energy
  zero_iff : ∀ x, (∃ a, energy x a = 0) ↔ relation x

def sumFn (n : Nat) (f : Fin n → Int) : Int := (List.ofFn f).sum

theorem sumFn_zero (n : Nat) : sumFn n (fun _ => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumFn, List.ofFn_succ, sumFn] at ih ⊢; exact ih

def natBit (b : Bool) : Nat := if b then 1 else 0

def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)

def conjunction : (arity : Nat) → Assignment arity → Bool
  | 0, _ => true
  | arity + 1, x => x 0 && conjunction arity (fun i => x i.succ)

theorem natBit_cast (b : Bool) : (natBit b : Int) = bit b := by
  cases b <;> rfl

theorem population_bound (arity : Nat) (x : Assignment arity) : population arity x ≤ arity := by
  induction arity with
  | zero => simp [population]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp [population, natBit, hb] <;> omega

theorem population_full_iff (arity : Nat) (x : Assignment arity) :
    population arity x = arity ↔ conjunction arity x = true := by
  induction arity with
  | zero => simp [population, conjunction]
  | succ arity ih =>
    have ht := ih (fun i => x i.succ)
    have hbound := population_bound arity (fun i => x i.succ)
    cases hb : x 0 <;> cases hp : conjunction arity (fun i => x i.succ) <;>
      simp [population, conjunction, natBit, hb, hp] at ht ⊢ <;> omega

def olderLinearConjunctionQubo (n : Nat) : Quadratic n :=
  ⟨(n : Int),fun _ => -1,fun _ _ => 0⟩

theorem older_linear_conjunction_eval (n : Nat) (x : Assignment n) :
    (olderLinearConjunctionQubo n).eval x=(n : Int)-(population n x : Int) := by
  have hs (n : Nat) (x : Assignment n) :
      sumFn n (fun i => (-1 : Int)*bit (x i))=-(population n x : Int) := by
    induction n with
    | zero => rfl
    | succ n ih =>
      have ht := ih (fun i => x i.succ)
      simp only [sumFn,List.ofFn_succ,List.sum_cons,population] at ht ⊢
      rw [ht,Int.natCast_add,natBit_cast]
      omega
  change (n : Int)+sumFn n (fun i => (-1 : Int)*bit (x i))+
    sumFn n (fun i => sumFn n (fun j => if i.val<j.val then 0*bit (x i)*bit (x j) else 0))=_
  simp only [Int.zero_mul,ite_self,sumFn_zero,Int.add_zero,hs]
  omega

theorem older_linear_conjunction_encodes (n : Nat) :
    Encodes (fun (x : Assignment n) (_ : Assignment 0) =>
      (olderLinearConjunctionQubo n).eval x)
      (fun x => conjunction n x=true) := by
  constructor
  · intro x s
    change 0≤(olderLinearConjunctionQubo n).eval x
    rw [older_linear_conjunction_eval]
    have h := population_bound n x
    omega
  · intro x
    constructor
    · rintro ⟨s,hs⟩
      rw [older_linear_conjunction_eval] at hs
      exact (population_full_iff n x).mp (by omega)
    · intro hx
      refine ⟨Fin.elim0,?_⟩
      rw [older_linear_conjunction_eval,(population_full_iff n x).mpr hx]
      omega

theorem older_linear_conjunction_coefficients (n : Nat) :
    (olderLinearConjunctionQubo n).constant=(n : Int) ∧
    (∀ i, (olderLinearConjunctionQubo n).linear i=(-1 : Int)) ∧
    (∀ i j, (olderLinearConjunctionQubo n).pair i j=0) :=
  ⟨rfl,fun _ => rfl,fun _ _ => rfl⟩

theorem older_all_arity_bounded_coefficient_family (n : Nat) :
    ∃ q : Quadratic n,
      Encodes (fun (x : Assignment n) (_ : Assignment 0) => q.eval x)
        (fun x => conjunction n x=true) ∧
      q.constant=(n : Int) ∧
      (∀ i, (q.linear i).natAbs≤1) ∧
      (∀ i j, (q.pair i j).natAbs≤1) :=
  ⟨olderLinearConjunctionQubo n,older_linear_conjunction_encodes n,rfl,
    fun _ => by change ((-1 : Int).natAbs≤1); decide,
    fun _ _ => by change ((0 : Int).natAbs≤1); decide⟩

end CryptoQUBO
