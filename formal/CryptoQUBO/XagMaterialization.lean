module
public import CryptoQUBO.XagDominance
public import CryptoQUBO.QuboPopulation
public import CryptoQUBO.XagSupport
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def xagSupportPopulation {n : Nat} (support : List (Fin n)) (z : Assignment n) : Nat :=
  (support.map (fun i => natBit (z i))).sum

theorem xag_support_population_bound {n : Nat} (support : List (Fin n))
    (z : Assignment n) : xagSupportPopulation support z ≤ support.length := by
  induction support with
  | nil => exact Nat.le_refl 0
  | cons i support ih =>
    cases hz : z i <;> simp [xagSupportPopulation,natBit,hz] at ih ⊢ <;> omega

theorem xag_support_population_parity {n : Nat} (support : List (Fin n))
    (z : Assignment n) :
    xagSupportPopulation support z % 2=natBit (xagSupportParity support z) := by
  induction support with
  | nil => rfl
  | cons i support ih =>
    cases hz : z i <;> cases hp : xagSupportParity support z <;>
      simp [xagSupportPopulation,xagSupportParity,natBit,hz,hp] at ih ⊢ <;> omega

theorem xag_support_integer_parity {n : Nat} (support : List (Fin n))
    (z : Assignment n) :
    decide ((xagSupportPopulation support z : Int)%2=1)=xagSupportParity support z := by
  have hp := xag_support_population_parity support z
  cases hz : xagSupportParity support z <;> simp [hz,natBit] at hp ⊢
  · have hi : (xagSupportPopulation support z : Int)%2=0 := by omega
    simp [hi]
  · have hi : (xagSupportPopulation support z : Int)%2=1 := by omega
    simp [hi]

def xagSupportAffine {n : Nat} (support : List (Fin n)) : Affine n :=
  support.map (fun i => LTerm.linear 1 i)

theorem xag_support_affine_eval {n : Nat} (support : List (Fin n))
    (z : Assignment n) :
    affineEval (xagSupportAffine support) z=(xagSupportPopulation support z : Int) := by
  induction support with
  | nil => rfl
  | cons i support ih =>
    change 1*bit (z i)+affineEval (xagSupportAffine support) z=
      (natBit (z i)+xagSupportPopulation support z : Nat)
    rw [Int.one_mul,ih,Int.natCast_add,natBit_cast]

structure XagMaterializedFactor (n : Nat) where
  support : List (Fin n)
  constant : Bool
  quotient : Fin (registerWidth (support.length/2)) → Fin n

def xagFactorQuotient {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) : Nat :=
  binaryValue (registerWidth (f.support.length/2)) (fun i => z (f.quotient i))

def xagFactorValue {n : Nat} (f : XagMaterializedFactor n) (z : Assignment n) : Int :=
  xagMaterializedValue (xagSupportPopulation f.support z) (xagFactorQuotient f z) f.constant

def xagFactorAffine {n : Nat} (f : XagMaterializedFactor n) : Affine n :=
  if f.constant then
    [.constant 1] ++ affineScale (-1) (xagSupportAffine f.support) ++
      affineScale 2 (binaryAffine (registerWidth (f.support.length/2)) f.quotient)
  else
    xagSupportAffine f.support ++
      affineScale (-2) (binaryAffine (registerWidth (f.support.length/2)) f.quotient)

theorem xag_factor_affine_eval {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) : affineEval (xagFactorAffine f) z=xagFactorValue f z := by
  cases hc : f.constant <;>
    simp only [xagFactorAffine,Bool.false_eq_true,↓reduceIte,
      affineEval_append,affineEval_cons,affineEval_nil,linearTermEval,
      affineScale_eval,xag_support_affine_eval,binaryAffine_correct,
      xagFactorValue,xagFactorQuotient,xagMaterializedValue,hc,
      Int.add_zero] <;> omega

def xagFactorParity {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) : Bool :=
  Bool.xor (xagSupportParity f.support z) f.constant

theorem xag_factor_guard_decodes {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) (hz : adjacentPenalty (affineEval (xagFactorAffine f) z) 0=0) :
    xagIntegerBit (affineEval (xagFactorAffine f) z)=xagFactorParity f z := by
  rw [xag_factor_affine_eval] at hz ⊢
  rw [xagFactorValue,xag_materialized_parity_correct _ _ _ hz,
    xag_support_integer_parity]
  rfl

theorem xag_small_factor_quotient_zero {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) (hsmall : f.support.length ≤ 1) :
    xagFactorQuotient f z=0 := by
  have hw : registerWidth (f.support.length/2)=0 := by
    have hd : f.support.length/2=0 := by omega
    rw [hd]
    rfl
  have hz : ∀ width : Nat, ∀ s : Assignment width,
      width=0 → binaryValue width s=0 := by
    intro width s hzero
    subst width
    rfl
  exact hz (registerWidth (f.support.length/2))
    (fun i => z (f.quotient i)) hw

theorem xag_small_factor_boolean {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) (hsmall : f.support.length ≤ 1) :
    affineEval (xagFactorAffine f) z=0 ∨ affineEval (xagFactorAffine f) z=1 := by
  rw [xag_factor_affine_eval,xagFactorValue,xag_small_factor_quotient_zero f z hsmall]
  have hb := xag_support_population_bound f.support z
  cases f.constant <;> simp [xagMaterializedValue] <;> omega

theorem xag_small_factor_guard_zero {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) (hsmall : f.support.length ≤ 1) :
    adjacentPenalty (affineEval (xagFactorAffine f) z) 0=0 := by
  exact (adjacentPenalty_zero_iff _ 0).mpr
    (by simpa only [Int.zero_add] using xag_small_factor_boolean f z hsmall)

theorem xag_small_factor_decodes {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) (hsmall : f.support.length ≤ 1) :
    xagIntegerBit (affineEval (xagFactorAffine f) z)=xagFactorParity f z := by
  exact xag_factor_guard_decodes f z (xag_small_factor_guard_zero f z hsmall)

theorem xag_guarded_factor_quotient_unique {n : Nat} (f : XagMaterializedFactor n)
    (z : Assignment n) (hz : adjacentPenalty (affineEval (xagFactorAffine f) z) 0=0) :
    (xagFactorQuotient f z : Int)=(xagSupportPopulation f.support z : Int)/2 := by
  rw [xag_factor_affine_eval] at hz
  exact xag_materialized_quotient_unique _ _ _ hz

end CryptoQUBO
