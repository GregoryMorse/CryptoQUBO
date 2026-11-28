module
public import CryptoQUBO.OlderClauseSharing
public import CryptoQUBO.QuadraticComplement
public import Mathlib.Data.Fin.VecNotation
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Tactic.FinCases
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO
open scoped BigOperators

/-- Complement the same two shared inputs and the one shared auxiliary in all
    eight printed NIMPLY clause gadgets. No solver or saved output is used. -/
def olderSparsityOrbitTerms (tag : Fin 8) (fa fb fs : Bool) : List (QTerm 4) :=
  complementTerms (ternaryFlipCoordinates fa fb fs) (olderSharedSelectedTerms tag)

def olderSparsityOrbitQubo (tag : Fin 8) (fa fb fs : Bool) : Quadratic 4 :=
  termsCompile (olderSparsityOrbitTerms tag fa fb fs)

def olderSparsityOrbitWitness (fa fb fs a b : Bool) : Bool :=
  Bool.xor ((Bool.xor a fa) && !(Bool.xor b fb)) fs

def olderSparsityOrbitPredicate (tag : Fin 8) (fa fb a b c : Bool) : Bool :=
  olderSharedSelectedPredicate tag (Bool.xor a fa) (Bool.xor b fb) c

theorem older_sparsity_orbit_eval (tag : Fin 8) (fa fb fs a b c s : Bool) :
    (olderSparsityOrbitQubo tag fa fb fs).eval (ternaryAuxiliaryAssignment a b c s) =
      (olderSharedSelectedQubo tag).eval
        (ternaryAuxiliaryAssignment (Bool.xor a fa) (Bool.xor b fb) c (Bool.xor s fs)) := by
  simp only [olderSparsityOrbitQubo, olderSparsityOrbitTerms, termsCompile_correct,
    complement_terms_eval, ternary_complement_assignment, olderSharedSelectedQubo]

theorem older_sparsity_orbit_cost (tag : Fin 8) (fa fb fs a b c s : Bool) :
    (if olderSparsityOrbitPredicate tag fa fb a b c then 0 else 1) ≤
      (olderSparsityOrbitQubo tag fa fb fs).eval (ternaryAuxiliaryAssignment a b c s) ∧
    (olderSparsityOrbitQubo tag fa fb fs).eval
      (ternaryAuxiliaryAssignment a b c (olderSparsityOrbitWitness fa fb fs a b)) =
        (if olderSparsityOrbitPredicate tag fa fb a b c then 0 else 1) := by
  constructor
  · rw [older_sparsity_orbit_eval]
    exact (older_shared_selected_cost tag (Bool.xor a fa) (Bool.xor b fb) c (Bool.xor s fs)).1
  · rw [older_sparsity_orbit_eval]
    simp only [olderSparsityOrbitWitness, xor_complement_involution]
    exact (older_shared_selected_cost tag (Bool.xor a fa) (Bool.xor b fb) c false).2

/-- The source's clause-row order is 000,001,010,100,011,101,110,111. -/
def olderSparsityFlipTag (fa fb : Bool) (tag : Fin 8) : Fin 8 :=
  let ta := if fa then (![3,5,6,0,7,1,2,4] : Fin 8 → Fin 8) tag else tag
  if fb then (![2,4,0,6,1,7,3,5] : Fin 8 → Fin 8) ta else ta

theorem older_sparsity_orbit_clause_permutation (fa fb : Bool) (tag : Fin 8) :
    olderSparsityFlipTag fa fb (olderSparsityFlipTag fa fb tag) = tag ∧
    ∀ a b c, olderSparsityOrbitPredicate tag fa fb a b c =
      olderSharedSelectedPredicate (olderSparsityFlipTag fa fb tag) a b c := by
  have h : ∀ fa fb tag, olderSparsityFlipTag fa fb (olderSparsityFlipTag fa fb tag) = tag ∧
      ∀ a b c, olderSparsityOrbitPredicate tag fa fb a b c =
        olderSharedSelectedPredicate (olderSparsityFlipTag fa fb tag) a b c := by decide
  exact h fa fb tag

/-- AND,NAND,OR,NOR,NIMPLY,IMPLY,CNIMPLY,CIMPLY, exactly the paper order. -/
def olderSparsityOperatorFlags : Fin 8 → Bool × Bool × Bool :=
  ![(false,true,false), (false,true,true), (true,false,true), (true,false,false),
    (false,false,false), (false,false,true), (true,true,false), (true,true,true)]

theorem older_sparsity_eight_operators (a b : Bool) :
    (let f := olderSparsityOperatorFlags 0; olderSparsityOrbitWitness f.1 f.2.1 f.2.2 a b) = (a && b) ∧
    (let f := olderSparsityOperatorFlags 1; olderSparsityOrbitWitness f.1 f.2.1 f.2.2 a b) = !(a && b) ∧
    (let f := olderSparsityOperatorFlags 2; olderSparsityOrbitWitness f.1 f.2.1 f.2.2 a b) = (a || b) ∧
    (let f := olderSparsityOperatorFlags 3; olderSparsityOrbitWitness f.1 f.2.1 f.2.2 a b) = !(a || b) ∧
    (let f := olderSparsityOperatorFlags 4; olderSparsityOrbitWitness f.1 f.2.1 f.2.2 a b) = (a && !b) ∧
    (let f := olderSparsityOperatorFlags 5; olderSparsityOrbitWitness f.1 f.2.1 f.2.2 a b) = ((!a) || b) ∧
    (let f := olderSparsityOperatorFlags 6; olderSparsityOrbitWitness f.1 f.2.1 f.2.2 a b) = (b && !a) ∧
    (let f := olderSparsityOperatorFlags 7; olderSparsityOrbitWitness f.1 f.2.1 f.2.2 a b) = ((!b) || a) := by
  cases a <;> cases b <;> decide

/-- Ten canonical nonconstant slots: four biases and six unordered pairs.
    The constant offset is preserved in the construction, but not counted. -/
def olderSparsityZeroTotal (op : Fin 8) : Nat :=
  let f := olderSparsityOperatorFlags op
  ∑ tag : Fin 8, (10 - quboSupportSize (olderSparsityOrbitQubo tag f.1 f.2.1 f.2.2))

set_option maxRecDepth 8000 in
set_option maxHeartbeats 4000000 in
theorem older_sparsity_eight_zero_totals (op : Fin 8) :
    olderSparsityZeroTotal op = (![30,14,30,26,32,23,32,23] : Fin 8 → Nat) op := by
  fin_cases op <;> decide

theorem older_sparsity_nimply_converse_maximum (op : Fin 8) :
    olderSparsityZeroTotal op ≤ olderSparsityZeroTotal 4 ∧
    olderSparsityZeroTotal 4 = olderSparsityZeroTotal 6 := by
  simp only [older_sparsity_eight_zero_totals]
  fin_cases op <;> decide

def olderSparsityFamilyTerms {n : Nat} (fa fb fs : Bool) (a b : Fin n)
    (cs : List (SharedTernaryClause n)) : List (QTerm (n+1)) :=
  cs.flatMap (fun c => scaleTerms c.weight (reindexTerms (sharedClauseIndex a b c.third)
    (olderSparsityOrbitTerms c.tag fa fb fs)))

theorem older_sparsity_family_eval {n : Nat} (fa fb fs : Bool) (a b : Fin n)
    (cs : List (SharedTernaryClause n)) (x : Assignment n) (s : Bool) :
    (termsCompile (olderSparsityFamilyTerms fa fb fs a b cs)).eval (extendSharedAssignment x s) =
      sharedWeightedEnergy SharedTernaryClause.weight
        (fun x c s => (olderSparsityOrbitQubo c.tag fa fb fs).eval
          (ternaryAuxiliaryAssignment (x a) (x b) (x c.third) s)) cs x s := by
  simp only [olderSparsityFamilyTerms, termsCompile_correct, flatmap_terms_eval,
    scale_terms_eval, reindex_terms_eval, shared_clause_assignment,
    olderSparsityOrbitQubo, sharedWeightedEnergy]

set_option maxHeartbeats 1000000 in
theorem older_sparsity_shared_weighted_maxsat {n : Nat} (fa fb fs : Bool) (a b : Fin n)
    (cs : List (SharedTernaryClause n)) (hw : ∀ c ∈ cs, 0 ≤ c.weight) :
    RealizesCost
      (fun x s => (termsCompile (olderSparsityFamilyTerms fa fb fs a b cs)).eval
        (extendSharedAssignment x s))
      (sharedWeightedCost SharedTernaryClause.weight
        (fun x c => if olderSparsityOrbitPredicate c.tag fa fb (x a) (x b) (x c.third)
          then 0 else 1) cs) := by
  have h := @shared_weighted_realizes_cost (Assignment n) Bool (SharedTernaryClause n) SharedTernaryClause.weight
    (fun x c s => (olderSparsityOrbitQubo c.tag fa fb fs).eval
      (ternaryAuxiliaryAssignment (x a) (x b) (x c.third) s))
    (fun x c => if olderSparsityOrbitPredicate c.tag fa fb (x a) (x b) (x c.third) then 0 else 1)
    (fun x => olderSparsityOrbitWitness fa fb fs (x a) (x b)) cs hw
    (fun c _ x s => (older_sparsity_orbit_cost c.tag fa fb fs (x a) (x b) (x c.third) s).1)
    (fun c _ x => (older_sparsity_orbit_cost c.tag fa fb fs (x a) (x b) (x c.third) false).2)
  constructor
  · intro x s
    rw [older_sparsity_family_eval]
    exact h.lower_bound x s
  · intro x
    obtain ⟨s, hs⟩ := h.attained x
    exact ⟨s, by rw [older_sparsity_family_eval]; exact hs⟩

end CryptoQUBO
