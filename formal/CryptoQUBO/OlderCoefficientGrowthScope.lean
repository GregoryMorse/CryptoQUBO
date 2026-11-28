module
public import CryptoQUBO.QuboPopulation
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/-- One penalty for each false input; the offset is retained. -/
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

/-- A family of predicates involving all n inputs with zero auxiliaries and
unit nonconstant magnitudes. There is no universal necessary exponential
coefficient growth law for all Boolean functions. -/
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
