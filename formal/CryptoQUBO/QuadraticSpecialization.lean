module
public import CryptoQUBO.QuadraticComplement
@[expose] public section
namespace CryptoQUBO

inductive QWire (n : Nat) where
  | constant (value : Bool)
  | variable (index : Fin n)

def wireEval {n : Nat} (x : Assignment n) : QWire n → Bool
  | .constant b => b
  | .variable i => x i

def specializeTerm {n m : Nat} (wire : Fin n → QWire m) : QTerm n → QTerm m
  | .constant v => .constant v
  | .linear v i =>
    match wire i with
    | .constant b => .constant (v * bit b)
    | .variable j => .linear v j
  | .product v i j =>
    match wire i, wire j with
    | .constant a,.constant b => .constant (v * bit a * bit b)
    | .constant a,.variable k => .linear (v * bit a) k
    | .variable k,.constant b => .linear (v * bit b) k
    | .variable k,.variable l => .product v k l

def specializeTerms {n m : Nat} (wire : Fin n → QWire m)
    (ts : List (QTerm n)) : List (QTerm m) := ts.map (specializeTerm wire)

theorem specialize_term_eval {n m : Nat} (wire : Fin n → QWire m)
    (t : QTerm n) (x : Assignment m) :
    termEval x (specializeTerm wire t) = termEval (fun i => wireEval x (wire i)) t := by
  cases t with
  | constant v => rfl
  | linear v i => cases hi : wire i <;> simp [specializeTerm,termEval,wireEval,hi]
  | product v i j =>
    cases hi : wire i <;> cases hj : wire j <;>
      simp [specializeTerm,termEval,wireEval,hi,hj,Int.mul_comm,Int.mul_left_comm]

theorem specialize_terms_eval {n m : Nat} (wire : Fin n → QWire m)
    (ts : List (QTerm n)) (x : Assignment m) :
    termsEval (specializeTerms wire ts) x = termsEval ts (fun i => wireEval x (wire i)) := by
  unfold termsEval specializeTerms
  rw [List.map_map]
  congr 1
  apply List.map_congr_left
  intro t _
  exact specialize_term_eval wire t x

def fourRestrictionWires : Fin 4 → QWire 3 :=
  fun i => if i.val = 0 then .variable 0 else if i.val = 1 then .variable 1
    else if i.val = 2 then .variable 2 else .constant false

def fourFlipCoordinates (fa fb fc fd : Bool) : Fin 4 → Bool :=
  fun i => if i.val = 0 then fa else if i.val = 1 then fb else if i.val = 2 then fc else fd

theorem four_restriction_assignment (a b c : Bool) :
    (fun i => wireEval (ternaryAssignment a b c) (fourRestrictionWires i)) =
      ternaryAuxiliaryAssignment a b c false := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 := by omega
  rcases hi with h | h | h | h
  · have he : i = (0 : Fin 4) := Fin.ext h
    subst i
    rfl
  · have he : i = (1 : Fin 4) := Fin.ext h
    subst i
    rfl
  · have he : i = (2 : Fin 4) := Fin.ext h
    subst i
    rfl
  · have he : i = (3 : Fin 4) := Fin.ext h
    subst i
    rfl

theorem four_complement_assignment (fa fb fc fd a b c d : Bool) :
    (fun i => Bool.xor (ternaryAuxiliaryAssignment a b c d i) (fourFlipCoordinates fa fb fc fd i)) =
      ternaryAuxiliaryAssignment (Bool.xor a fa) (Bool.xor b fb) (Bool.xor c fc) (Bool.xor d fd) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 ∨ i.val = 3 := by omega
  rcases hi with h | h | h | h <;>
    simp [fourFlipCoordinates,ternaryAuxiliaryAssignment,h]

def signedFourRestriction (q : Quadratic 4) (fa fb fc fd : Bool) : Quadratic 3 :=
  termsCompile (specializeTerms fourRestrictionWires
    (complementTerms (fourFlipCoordinates fa fb fc fd) (ternaryQuboTerms q)))

theorem signed_four_restriction_eval (q : Quadratic 4) (fa fb fc fd a b c : Bool) :
    (signedFourRestriction q fa fb fc fd).eval (ternaryAssignment a b c) =
      q.eval (ternaryAuxiliaryAssignment (Bool.xor a fa) (Bool.xor b fb) (Bool.xor c fc) fd) := by
  unfold signedFourRestriction
  rw [termsCompile_correct,specialize_terms_eval,four_restriction_assignment,
    complement_terms_eval,four_complement_assignment,ternary_qubo_terms_correct]
  cases fd <;> rfl

end CryptoQUBO
