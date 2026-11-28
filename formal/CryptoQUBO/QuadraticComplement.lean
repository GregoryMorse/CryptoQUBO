module
public import CryptoQUBO.QuadraticTransport
public import CryptoQUBO.OlderTableCore
@[expose] public section
namespace CryptoQUBO

def complementTerm {n : Nat} (flip : Fin n → Bool) : QTerm n → List (QTerm n)
  | .constant v => [.constant v]
  | .linear v i =>
    if flip i then [.constant v,.linear (-v) i] else [.linear v i]
  | .product v i j =>
    if flip i then
      if flip j then [.constant v,.linear (-v) i,.linear (-v) j,.product v i j]
      else [.linear v j,.product (-v) i j]
    else
      if flip j then [.linear v i,.product (-v) i j]
      else [.product v i j]

def complementTerms {n : Nat} (flip : Fin n → Bool) (ts : List (QTerm n)) : List (QTerm n) :=
  ts.flatMap (complementTerm flip)

theorem xor_complement_involution (x flag : Bool) :
    Bool.xor (Bool.xor x flag) flag = x := by
  cases x <;> cases flag <;> decide

theorem complement_term_eval {n : Nat} (flip : Fin n → Bool)
    (t : QTerm n) (x : Assignment n) :
    termsEval (complementTerm flip t) x =
      termEval (fun i => Bool.xor (x i) (flip i)) t := by
  cases t with
  | constant v => simp [complementTerm,termsEval,termEval]
  | linear v i =>
    cases hf : flip i <;> cases hx : x i <;>
      simp [complementTerm,termsEval,termEval,hf,hx,bit] <;> omega
  | product v i j =>
    cases hi : flip i <;> cases hj : flip j <;>
      cases hx : x i <;> cases hy : x j <;>
      simp [complementTerm,termsEval,termEval,hi,hj,hx,hy,bit] <;> omega

theorem complement_terms_eval {n : Nat} (flip : Fin n → Bool)
    (ts : List (QTerm n)) (x : Assignment n) :
    termsEval (complementTerms flip ts) x =
      termsEval ts (fun i => Bool.xor (x i) (flip i)) := by
  unfold complementTerms
  rw [flatmap_terms_eval]
  simp only [complement_term_eval]
  rfl

def ternaryQuboTerms (q : Quadratic 4) : List (QTerm 4) :=
  [.constant q.constant,
   .linear (q.linear 0) 0,.linear (q.linear 1) 1,
   .linear (q.linear 2) 2,.linear (q.linear 3) 3,
   .product (q.pair 0 1) 0 1,.product (q.pair 0 2) 0 2,
   .product (q.pair 0 3) 0 3,.product (q.pair 1 2) 1 2,
   .product (q.pair 1 3) 1 3,.product (q.pair 2 3) 2 3]

theorem ternary_qubo_terms_correct (q : Quadratic 4) (a b c s : Bool) :
    termsEval (ternaryQuboTerms q) (ternaryAuxiliaryAssignment a b c s) =
      q.eval (ternaryAuxiliaryAssignment a b c s) := by
  have h0 : ternaryAuxiliaryAssignment a b c s 0 = a := rfl
  have h1 : ternaryAuxiliaryAssignment a b c s 1 = b := rfl
  have h2 : ternaryAuxiliaryAssignment a b c s 2 = c := rfl
  have h3 : ternaryAuxiliaryAssignment a b c s 3 = s := rfl
  simp only [termsEval,ternaryQuboTerms,List.map_cons,List.map_nil,List.sum_cons,
    List.sum_nil,termEval,h0,h1,h2,h3]
  cases a <;> cases b <;> cases c <;> cases s <;>
    simp [Quadratic.eval,List.ofFn_succ,List.ofFn_zero,ternaryAuxiliaryAssignment,bit] <;> omega

def ternaryFlipCoordinates (fa fb fs : Bool) : Fin 4 → Bool :=
  fun i => if i.val = 0 then fa else if i.val = 1 then fb else if i.val = 2 then false else fs

theorem ternary_complement_assignment (fa fb fs a b c s : Bool) :
    (fun i => Bool.xor (ternaryAuxiliaryAssignment a b c s i) (ternaryFlipCoordinates fa fb fs i)) =
      ternaryAuxiliaryAssignment (Bool.xor a fa) (Bool.xor b fb) c (Bool.xor s fs) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 := by omega
  rcases hi with h | h | h | h <;>
    simp [ternaryAuxiliaryAssignment,ternaryFlipCoordinates,h]

theorem ternary_mask_represents_function (f : Bool → Bool → Bool → Bool) :
    ternaryTruth (ternaryMaskFromFunction f) = f := by
  funext a b c
  have h := ternary_mask_bits_inverse
    (f false false false) (f false false true) (f false true false) (f false true true)
    (f true false false) (f true false true) (f true true false) (f true true true) a b c
  cases a <;> cases b <;> cases c <;> exact h

theorem unit_cost_encodes {X A : Type} (energy : X → A → Int) (predicate : X → Bool)
    (h : RealizesCost energy (fun x => if predicate x then 0 else 1)) :
    Encodes energy (fun x => predicate x = true) := by
  refine ⟨?_,?_⟩
  · intro x a
    have hl := h.lower_bound x a
    cases hp : predicate x <;> simp [hp] at hl <;> omega
  · intro x
    constructor
    · rintro ⟨a,ha⟩
      have hl := h.lower_bound x a
      cases hp : predicate x <;> simp [hp] at hl ⊢ <;> omega
    · intro hp
      obtain ⟨a,ha⟩ := h.attained x
      exact ⟨a,by simpa [hp] using ha⟩

end CryptoQUBO
