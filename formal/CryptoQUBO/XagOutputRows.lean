module
public import CryptoQUBO.QuboPopulation
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def xagOutputWidth (arity : Nat) : Nat := registerWidth ((arity-1)/2)

theorem xag_population_pivot_bounds (arity : Nat) (x : Assignment arity)
    (pivot : Fin arity) :
    natBit (x pivot) ≤ population arity x ∧
      population arity x ≤ arity-1+natBit (x pivot) := by
  induction arity with
  | zero => exact Fin.elim0 pivot
  | succ arity ih =>
    refine Fin.cases ?_ (fun j => ?_) pivot
    · have hb := population_bound arity (fun i => x i.succ)
      cases hx : x 0 <;> simp [population,natBit,hx] <;> omega
    · have ht := ih (fun i => x i.succ) j
      have hj := j.isLt
      cases hx : x 0 <;> simp [population,natBit,hx] at ht ⊢ <;> omega

def xagOddOutputResidual (arity : Nat) (x : Assignment arity)
    (s : Assignment (xagOutputWidth arity)) : Int :=
  1-(population arity x : Int)+2*(binaryValue (xagOutputWidth arity) s : Int)

def xagEvenOutputResidual (arity : Nat) (pivot : Fin arity)
    (x : Assignment arity) (s : Assignment (xagOutputWidth arity)) : Int :=
  (population arity x : Int)-2*bit (x pivot)-
    2*(binaryValue (xagOutputWidth arity) s : Int)

theorem xag_odd_output_residual_sound (arity : Nat) (x : Assignment arity)
    (s : Assignment (xagOutputWidth arity))
    (hz : xagOddOutputResidual arity x s=0) :
    population arity x % 2=1 := by
  unfold xagOddOutputResidual at hz
  omega

theorem xag_even_output_residual_sound (arity : Nat) (pivot : Fin arity)
    (x : Assignment arity) (s : Assignment (xagOutputWidth arity))
    (hz : xagEvenOutputResidual arity pivot x s=0) :
    population arity x % 2=0 := by
  unfold xagEvenOutputResidual at hz
  cases hx : x pivot <;> simp [bit,hx] at hz <;> omega

theorem xag_odd_output_quotient_witness (arity : Nat) (x : Assignment arity)
    (hodd : population arity x % 2=1) :
    ∃ s : Assignment (xagOutputWidth arity),
      xagOddOutputResidual arity x s=0 := by
  let value := (population arity x-1)/2
  have hb := population_bound arity x
  have hv : value ≤ (arity-1)/2 := by dsimp [value]; omega
  have hc := registerWidth_capacity ((arity-1)/2)
  obtain ⟨s,hs⟩ := binaryValue_covers (xagOutputWidth arity) value
    (by unfold xagOutputWidth; omega)
  refine ⟨s,?_⟩
  unfold xagOddOutputResidual
  rw [hs]
  dsimp [value]
  omega

theorem xag_even_output_quotient_witness (arity : Nat) (pivot : Fin arity)
    (x : Assignment arity) (heven : population arity x % 2=0) :
    ∃ s : Assignment (xagOutputWidth arity),
      xagEvenOutputResidual arity pivot x s=0 := by
  let value := population arity x/2-natBit (x pivot)
  have hb := xag_population_pivot_bounds arity x pivot
  have hv : value ≤ (arity-1)/2 := by
    dsimp [value]
    cases hx : x pivot <;> simp [natBit,hx] at hb ⊢ <;> omega
  have hc := registerWidth_capacity ((arity-1)/2)
  obtain ⟨s,hs⟩ := binaryValue_covers (xagOutputWidth arity) value
    (by unfold xagOutputWidth; omega)
  refine ⟨s,?_⟩
  unfold xagEvenOutputResidual
  rw [hs]
  dsimp [value]
  cases hx : x pivot <;> simp [natBit,bit,hx] at hb ⊢ <;> omega

theorem xag_odd_output_residual_zero_iff (arity : Nat) (x : Assignment arity) :
    (∃ s : Assignment (xagOutputWidth arity),
      xagOddOutputResidual arity x s=0) ↔ population arity x % 2=1 := by
  constructor
  · rintro ⟨s,hs⟩
    exact xag_odd_output_residual_sound arity x s hs
  · exact xag_odd_output_quotient_witness arity x

theorem xag_even_output_residual_zero_iff (arity : Nat) (pivot : Fin arity)
    (x : Assignment arity) :
    (∃ s : Assignment (xagOutputWidth arity),
      xagEvenOutputResidual arity pivot x s=0) ↔ population arity x % 2=0 := by
  constructor
  · rintro ⟨s,hs⟩
    exact xag_even_output_residual_sound arity pivot x s hs
  · exact xag_even_output_quotient_witness arity pivot x

theorem xag_odd_output_quotient_unique (arity : Nat) (x : Assignment arity)
    (s t : Assignment (xagOutputWidth arity))
    (hs : xagOddOutputResidual arity x s=0)
    (ht : xagOddOutputResidual arity x t=0) : s=t := by
  apply binaryValue_injective
  unfold xagOddOutputResidual at hs ht
  omega

theorem xag_even_output_quotient_unique (arity : Nat) (pivot : Fin arity)
    (x : Assignment arity) (s t : Assignment (xagOutputWidth arity))
    (hs : xagEvenOutputResidual arity pivot x s=0)
    (ht : xagEvenOutputResidual arity pivot x t=0) : s=t := by
  apply binaryValue_injective
  unfold xagEvenOutputResidual at hs ht
  omega

def xagOddOutputAffine (arity : Nat) : Affine (arity+xagOutputWidth arity) :=
  [.constant 1] ++
    affineScale (-1) (populationAffine arity (inputIndex arity (xagOutputWidth arity))) ++
    affineScale 2 (binaryAffine (xagOutputWidth arity)
      (auxIndex arity (xagOutputWidth arity)))

def xagEvenOutputAffine (arity : Nat) (pivot : Fin arity) :
    Affine (arity+xagOutputWidth arity) :=
  populationAffine arity (inputIndex arity (xagOutputWidth arity)) ++
    [.linear (-2) (inputIndex arity (xagOutputWidth arity) pivot)] ++
    affineScale (-2) (binaryAffine (xagOutputWidth arity)
      (auxIndex arity (xagOutputWidth arity)))

theorem xag_odd_output_affine_correct (arity : Nat) (x : Assignment arity)
    (s : Assignment (xagOutputWidth arity)) :
    affineEval (xagOddOutputAffine arity) (joinAssignment x s)=
      xagOddOutputResidual arity x s := by
  unfold xagOddOutputAffine xagOddOutputResidual
  simp only [affineEval_append,affineEval_cons,affineEval_nil,linearTermEval,
    affineScale_eval,populationAffine_correct,binaryAffine_correct,
    joinAssignment_input,joinAssignment_aux]
  have hx : (fun i : Fin arity => x i)=x := by funext i; rfl
  have hs : (fun i : Fin (xagOutputWidth arity) => s i)=s := by funext i; rfl
  rw [hx,hs]
  omega

theorem xag_even_output_affine_correct (arity : Nat) (pivot : Fin arity)
    (x : Assignment arity) (s : Assignment (xagOutputWidth arity)) :
    affineEval (xagEvenOutputAffine arity pivot) (joinAssignment x s)=
      xagEvenOutputResidual arity pivot x s := by
  unfold xagEvenOutputAffine xagEvenOutputResidual
  simp only [affineEval_append,affineEval_cons,affineEval_nil,linearTermEval,
    affineScale_eval,populationAffine_correct,binaryAffine_correct,
    joinAssignment_input,joinAssignment_aux]
  have hx : (fun i : Fin arity => x i)=x := by funext i; rfl
  have hs : (fun i : Fin (xagOutputWidth arity) => s i)=s := by funext i; rfl
  rw [hx,hs]
  omega

def xagOddOutputQubo (arity : Nat) : Quadratic (arity+xagOutputWidth arity) :=
  affineProductQubo (xagOddOutputAffine arity) (xagOddOutputAffine arity)

def xagEvenOutputQubo (arity : Nat) (pivot : Fin arity) :
    Quadratic (arity+xagOutputWidth arity) :=
  affineProductQubo (xagEvenOutputAffine arity pivot) (xagEvenOutputAffine arity pivot)

theorem xag_odd_output_qubo_eval (arity : Nat) (x : Assignment arity)
    (s : Assignment (xagOutputWidth arity)) :
    (xagOddOutputQubo arity).eval (joinAssignment x s)=
      (xagOddOutputResidual arity x s)^2 := by
  rw [xagOddOutputQubo,affineProductQubo_correct,xag_odd_output_affine_correct]
  simp only [Int.pow_succ,Int.pow_zero,Int.one_mul]

theorem xag_even_output_qubo_eval (arity : Nat) (pivot : Fin arity)
    (x : Assignment arity) (s : Assignment (xagOutputWidth arity)) :
    (xagEvenOutputQubo arity pivot).eval (joinAssignment x s)=
      (xagEvenOutputResidual arity pivot x s)^2 := by
  rw [xagEvenOutputQubo,affineProductQubo_correct,xag_even_output_affine_correct]
  simp only [Int.pow_succ,Int.pow_zero,Int.one_mul]

theorem xag_odd_output_qubo_encodes (arity : Nat) :
    Encodes (fun x s => (xagOddOutputQubo arity).eval (joinAssignment x s))
      (fun x => population arity x % 2=1) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (xagOddOutputQubo arity).eval (joinAssignment x s)
    rw [xag_odd_output_qubo_eval]
    exact Int.sq_nonneg _
  · intro x
    simp only [xag_odd_output_qubo_eval,Int.pow_succ,Int.pow_zero,
      Int.one_mul,Int.mul_eq_zero,or_self]
    exact xag_odd_output_residual_zero_iff arity x

theorem xag_even_output_qubo_encodes (arity : Nat) (pivot : Fin arity) :
    Encodes (fun x s => (xagEvenOutputQubo arity pivot).eval (joinAssignment x s))
      (fun x => population arity x % 2=0) := by
  refine ⟨?_,?_⟩
  · intro x s
    change 0 ≤ (xagEvenOutputQubo arity pivot).eval (joinAssignment x s)
    rw [xag_even_output_qubo_eval]
    exact Int.sq_nonneg _
  · intro x
    simp only [xag_even_output_qubo_eval,Int.pow_succ,Int.pow_zero,
      Int.one_mul,Int.mul_eq_zero,or_self]
    exact xag_even_output_residual_zero_iff arity pivot x

theorem xag_odd_empty_output_one (x : Assignment 0)
    (s : Assignment (xagOutputWidth 0)) :
    (xagOddOutputQubo 0).eval (joinAssignment x s)=1 := by
  rw [xag_odd_output_qubo_eval]
  rfl

theorem xag_output_small_width_zero :
    xagOutputWidth 0=0 ∧ xagOutputWidth 1=0 ∧ xagOutputWidth 2=0 := by
  decide

theorem xag_output_four_width_one : xagOutputWidth 4=1 := by decide

end CryptoQUBO
