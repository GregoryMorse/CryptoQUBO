module
public import CryptoQUBO.TernaryClassification
public import CryptoQUBO.QuadraticCompiler
public import CryptoQUBO.Composition
@[expose] public section
namespace CryptoQUBO

abbrev TernaryInput := Bool × Bool × Bool

def ternaryAuxiliaryAssignment (a b c s : Bool) : Assignment 4 :=
  fun i => if i.val = 0 then a else if i.val = 1 then b else if i.val = 2 then c else s

def ternaryTableEnergy (q : Quadratic 4) (x : TernaryInput) (s : Bool) : Int :=
  q.eval (ternaryAuxiliaryAssignment x.1 x.2.1 x.2.2 s)

def ternaryTablePredicate (p : Bool → Bool → Bool → Bool) (x : TernaryInput) : Prop :=
  p x.1 x.2.1 x.2.2 = true

def TernaryTableCertificate
    (energy : Bool → Bool → Bool → Bool → Int)
    (predicate : Bool → Bool → Bool → Bool)
    (witness : Bool → Bool → Bool → Bool) : Prop :=
  (∀ a b c s, 0 ≤ energy a b c s) ∧
  (∀ a b c, (∃ s, energy a b c s = 0) ↔ predicate a b c = true) ∧
  (∀ a b c, predicate a b c = true → energy a b c (witness a b c) = 0)

instance (e : Bool → Bool → Bool → Bool → Int)
    (p w : Bool → Bool → Bool → Bool) : Decidable (TernaryTableCertificate e p w) := by
  unfold TernaryTableCertificate
  infer_instance

def ternaryOneAuxiliary (mask : TernaryMask) : Prop :=
  ∃ q : Quadratic 4,
    (∀ a b c s, 0 ≤ q.eval (ternaryAuxiliaryAssignment a b c s)) ∧
    (∀ a b c, (∃ s, q.eval (ternaryAuxiliaryAssignment a b c s) = 0) ↔
      ternaryTruth mask a b c = true)

def ternaryMinimumOneAuxiliary (mask : TernaryMask) : Prop :=
  ternaryOneAuxiliary mask ∧ ¬ ternaryNoAuxiliary mask

theorem ternary_table_encodes {q : Quadratic 4}
    {e : Bool → Bool → Bool → Bool → Int}
    {p w : Bool → Bool → Bool → Bool}
    (heval : ∀ a b c s, q.eval (ternaryAuxiliaryAssignment a b c s) = e a b c s)
    (h : TernaryTableCertificate e p w) :
    Encodes (ternaryTableEnergy q) (ternaryTablePredicate p) := by
  refine ⟨?_,?_⟩
  · intro x s
    unfold ternaryTableEnergy
    rw [heval]
    exact h.1 _ _ _ _
  · intro x
    simp only [ternaryTableEnergy,heval,ternaryTablePredicate]
    exact h.2.1 _ _ _

theorem ternary_table_witness {q : Quadratic 4}
    {e : Bool → Bool → Bool → Bool → Int}
    {p w : Bool → Bool → Bool → Bool}
    (heval : ∀ a b c s, q.eval (ternaryAuxiliaryAssignment a b c s) = e a b c s)
    (h : TernaryTableCertificate e p w) (a b c : Bool)
    (hp : p a b c = true) :
    q.eval (ternaryAuxiliaryAssignment a b c (w a b c)) = 0 := by
  rw [heval]
  exact h.2.2 a b c hp

theorem ternary_table_one_auxiliary {q : Quadratic 4} {mask : TernaryMask}
    {p : Bool → Bool → Bool → Bool}
    (h : Encodes (ternaryTableEnergy q) (ternaryTablePredicate p))
    (hmask : ∀ a b c, p a b c = ternaryTruth mask a b c) :
    ternaryOneAuxiliary mask := by
  refine ⟨q,?_,?_⟩
  · intro a b c s
    exact h.nonnegative (a,b,c) s
  · intro a b c
    have hz := h.zero_iff (a,b,c)
    simpa only [ternaryTableEnergy,ternaryTablePredicate,hmask] using hz

def TernaryUnitCostCertificate
    (e : Bool → Bool → Bool → Bool → Int)
    (p w : Bool → Bool → Bool → Bool) : Prop :=
  ∀ a b c s, (if p a b c then 0 else 1) ≤ e a b c s ∧
    e a b c (w a b c) = (if p a b c then 0 else 1)

instance (e : Bool → Bool → Bool → Bool → Int)
    (p w : Bool → Bool → Bool → Bool) : Decidable (TernaryUnitCostCertificate e p w) := by
  unfold TernaryUnitCostCertificate
  infer_instance

theorem ternary_table_realizes_cost {q : Quadratic 4}
    {e : Bool → Bool → Bool → Bool → Int}
    {p w : Bool → Bool → Bool → Bool}
    (heval : ∀ a b c s, q.eval (ternaryAuxiliaryAssignment a b c s) = e a b c s)
    (h : TernaryUnitCostCertificate e p w) :
    RealizesCost (ternaryTableEnergy q)
      (fun x => if p x.1 x.2.1 x.2.2 then 0 else 1) := by
  refine ⟨?_,?_⟩
  · intro x s
    unfold ternaryTableEnergy
    rw [heval]
    exact (h x.1 x.2.1 x.2.2 s).1
  · intro x
    refine ⟨w x.1 x.2.1 x.2.2,?_⟩
    unfold ternaryTableEnergy
    rw [heval]
    exact (h x.1 x.2.1 x.2.2 false).2

/-- Upper triangle coefficients only; constant offsets are excluded from support. -/
def quboNonconstantCoefficients {n : Nat} (q : Quadratic n) : List Int :=
  List.ofFn q.linear ++
    (List.ofFn (fun i : Fin n =>
      (List.ofFn (fun j : Fin n => if i.val < j.val then [q.pair i j] else [])).flatten)).flatten

def quboSupportSize {n : Nat} (q : Quadratic n) : Nat :=
  (quboNonconstantCoefficients q).filter (fun v => v != 0) |>.length

def quboCoefficientBound {n : Nat} (q : Quadratic n) : Nat :=
  (quboNonconstantCoefficients q).foldl (fun bound v => max bound v.natAbs) 0

theorem qubo_four_coefficient_slots (q : Quadratic 4) :
    (quboNonconstantCoefficients q).length = 10 := by
  simp [quboNonconstantCoefficients,List.ofFn_succ,List.ofFn_zero]

end CryptoQUBO
