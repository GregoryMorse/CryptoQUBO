module
public import CryptoQUBO.QuadraticCompiler
@[expose] public section
namespace CryptoQUBO

abbrev ManuscriptEq29Input := Bool × (Bool × Bool)

def manuscriptEq29Clauses (v : ManuscriptEq29Input) : Bool :=
  (v.1 || v.2.1 || v.2.2) &&
  (v.1 || !v.2.1 || v.2.2) &&
  (!v.1 || v.2.1 || v.2.2)

def manuscriptEq29Energy (v : ManuscriptEq29Input) : Int :=
  2-bit v.1-bit v.2.1-2*bit v.2.2+
    bit v.1*bit v.2.2+bit v.2.1*bit v.2.2

def manuscriptEq29Assignment (v : ManuscriptEq29Input) : Assignment 3 := fun i =>
  match i.val with
  | 0 => v.1 | 1 => v.2.1 | _ => v.2.2

def manuscriptEq29Terms : List (QTerm 3) :=
  [.constant 2,.linear (-1) 0,.linear (-1) 1,.linear (-2) 2,
   .product 1 0 2,.product 1 1 2]

def manuscriptEq29Qubo : Quadratic 3 := termsCompile manuscriptEq29Terms

theorem manuscript_eq29_literal_boolean_grouping (v : ManuscriptEq29Input) :
    manuscriptEq29Clauses v=(v.2.2 || (v.1 && v.2.1)) := by
  rcases v with ⟨x,y,z⟩
  cases x <;> cases y <;> cases z <;> decide

theorem manuscript_eq29_quadratic_factor (v : ManuscriptEq29Input) :
    manuscriptEq29Energy v=(1-bit v.2.2)*(2-bit v.1-bit v.2.1) := by
  rcases v with ⟨x,y,z⟩
  cases x <;> cases y <;> cases z <;> decide

theorem manuscript_eq29_energy_nonnegative (v : ManuscriptEq29Input) :
    0≤manuscriptEq29Energy v := by
  rcases v with ⟨x,y,z⟩
  cases x <;> cases y <;> cases z <;> decide

theorem manuscript_eq29_energy_exact_zero (v : ManuscriptEq29Input) :
    manuscriptEq29Energy v=0 ↔ manuscriptEq29Clauses v=true := by
  rcases v with ⟨x,y,z⟩
  cases x <;> cases y <;> cases z <;> decide

theorem manuscript_eq29_compiled_quadratic (v : ManuscriptEq29Input) :
    manuscriptEq29Qubo.eval (manuscriptEq29Assignment v)=manuscriptEq29Energy v := by
  rw [manuscriptEq29Qubo,termsCompile_correct]
  rcases v with ⟨x,y,z⟩
  cases x <;> cases y <;> cases z <;> decide

theorem manuscript_eq29_zero_auxiliary_encoding :
    Encodes (fun (v : ManuscriptEq29Input) (_ : Assignment 0) =>
      manuscriptEq29Qubo.eval (manuscriptEq29Assignment v))
      (fun v => manuscriptEq29Clauses v=true) := by
  constructor
  · intro v _
    change 0≤manuscriptEq29Qubo.eval (manuscriptEq29Assignment v)
    rw [manuscript_eq29_compiled_quadratic]
    exact manuscript_eq29_energy_nonnegative v
  · intro v
    constructor
    · rintro ⟨_,h⟩
      rw [manuscript_eq29_compiled_quadratic] at h
      exact (manuscript_eq29_energy_exact_zero v).mp h
    · intro h
      refine ⟨Fin.elim0,?_⟩
      rw [manuscript_eq29_compiled_quadratic]
      exact (manuscript_eq29_energy_exact_zero v).mpr h

end CryptoQUBO
