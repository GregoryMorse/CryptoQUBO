module
public import CryptoQUBO.AesInverse34CoefficientLayout
public import Mathlib.Tactic.Ring
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO

/-- Boolean mixed difference; linear and constant terms cancel. -/
def coefficientPairDifference {n : Nat} (f : Assignment n → Int) (i j : Fin n) : Int :=
  f (coefficientTwoAssignment i j)-f (coefficientOneAssignment i)-
    f (coefficientOneAssignment j)+f (coefficientZeroAssignment n)

theorem coefficient_pair_difference_add {n : Nat} (f g : Assignment n → Int) (i j : Fin n) :
    coefficientPairDifference (fun z => f z+g z) i j=
      coefficientPairDifference f i j+coefficientPairDifference g i j := by
  unfold coefficientPairDifference
  ring

theorem coefficient_pair_difference_scale {n : Nat} (c : Int) (f : Assignment n → Int) (i j : Fin n) :
    coefficientPairDifference (fun z => c*f z) i j=c*coefficientPairDifference f i j := by
  unfold coefficientPairDifference
  ring

theorem coefficient_pair_difference_sum {n : Nat} {α : Type} (xs : List α)
    (f : α → Assignment n → Int) (i j : Fin n) :
    coefficientPairDifference (fun z => (xs.map (fun x => f x z)).sum) i j=
      (xs.map (fun x => coefficientPairDifference (f x) i j)).sum := by
  induction xs with
  | nil => simp [coefficientPairDifference]
  | cons x xs ih =>
    simp only [List.map_cons,List.sum_cons,coefficient_pair_difference_add,ih]

theorem coefficient_pair_difference_product {n : Nat} (a b : Affine n) (i j : Fin n) (hne : i≠j) :
    coefficientPairDifference (fun z => affineEval a z*affineEval b z) i j=
      affineWireCoefficient a i*affineWireCoefficient b j+
      affineWireCoefficient a j*affineWireCoefficient b i := by
  unfold coefficientPairDifference
  dsimp only
  rw [affine_coefficient_two_eval _ _ _ hne,affine_coefficient_two_eval _ _ _ hne]
  simp only [affine_coefficient_one_eval,affine_coefficient_zero_eval]
  ring

theorem coefficient_pair_difference_square {n : Nat} (a : Affine n) (i j : Fin n) (hne : i≠j) :
    coefficientPairDifference (fun z => (affineEval a z)^2) i j=
      2*affineWireCoefficient a i*affineWireCoefficient a j := by
  simp only [pow_two,coefficient_pair_difference_product a a i j hne]
  ring

theorem coefficient_pair_difference_range {n : Nat} (a : Affine n) (i j : Fin n) (hne : i≠j) :
    coefficientPairDifference (fun z => adjacentPenalty (affineEval a z) 0) i j=
      2*affineWireCoefficient a i*affineWireCoefficient a j := by
  unfold coefficientPairDifference
  dsimp only
  rw [affine_coefficient_two_eval _ _ _ hne]
  simp only [affine_coefficient_one_eval,affine_coefficient_zero_eval,adjacentPenalty]
  ring

theorem integer_product_square_envelope (a b : Int) :
    (a*b).natAbs≤a.natAbs^2+b.natAbs^2 := by
  have h := two_mul_le_add_sq a.natAbs b.natAbs
  rw [Nat.mul_assoc] at h
  rw [Int.natAbs_mul]
  omega

theorem integer_cross_square_envelope (a b c d : Int) :
    (a*d+b*c).natAbs≤a.natAbs^2+b.natAbs^2+c.natAbs^2+d.natAbs^2 := by
  have h := (Int.natAbs_add_le (a*d) (b*c)).trans
    (Nat.add_le_add (integer_product_square_envelope a d) (integer_product_square_envelope b c))
  omega

theorem integer_square_pair_envelope (a b : Int) :
    (2*a*b).natAbs≤a.natAbs^2+b.natAbs^2 := by
  simpa only [Int.natAbs_mul,show (2 : Int).natAbs=2 from rfl] using
    (two_mul_le_add_sq a.natAbs b.natAbs)

theorem integer_gate_pair_envelope (li lj ri rj oi oj : Int) :
    ((li*rj+lj*ri)-2*(li*oj+lj*oi)-2*(ri*oj+rj*oi)).natAbs≤
      3*li.natAbs^2+3*ri.natAbs^2+4*oi.natAbs^2+
      (3*lj.natAbs^2+3*rj.natAbs^2+4*oj.natAbs^2) := by
  have h1 := integer_cross_square_envelope li lj ri rj
  have h2 := integer_cross_square_envelope li lj oi oj
  have h3 := integer_cross_square_envelope ri rj oi oj
  have hs := (Int.natAbs_sub_le ((li*rj+lj*ri)-2*(li*oj+lj*oi)) (2*(ri*oj+rj*oi))).trans
    (Nat.add_le_add (Int.natAbs_sub_le (li*rj+lj*ri) (2*(li*oj+lj*oi))) (Nat.le_refl _))
  simp only [Int.natAbs_mul,show (2 : Int).natAbs=2 from rfl] at hs
  omega

/-- Exact mixed difference of one factored AND, with arbitrary affine offsets. -/
theorem factored_gate_pair_difference {n : Nat} (g : XagFactoredGate n)
    (i j : Fin n) (hne : i≠j) :
    coefficientPairDifference (fun z => xagIntegerAndPenalty
      (affineEval (xagFactorAffine g.left) z) (affineEval (xagFactorAffine g.right) z) (z g.output)) i j=
      (affineWireCoefficient (xagFactorAffine g.left) i*affineWireCoefficient (xagFactorAffine g.right) j+
        affineWireCoefficient (xagFactorAffine g.left) j*affineWireCoefficient (xagFactorAffine g.right) i)-
      2*(affineWireCoefficient (xagFactorAffine g.left) i*(if g.output=j then 1 else 0)+
        affineWireCoefficient (xagFactorAffine g.left) j*(if g.output=i then 1 else 0))-
      2*(affineWireCoefficient (xagFactorAffine g.right) i*(if g.output=j then 1 else 0)+
        affineWireCoefficient (xagFactorAffine g.right) j*(if g.output=i then 1 else 0)) := by
  unfold coefficientPairDifference
  dsimp only
  rw [affine_coefficient_two_eval _ _ _ hne,affine_coefficient_two_eval _ _ _ hne]
  simp only [affine_coefficient_one_eval,affine_coefficient_zero_eval]
  by_cases hi : g.output=i <;> by_cases hj : g.output=j
  all_goals try (exact False.elim (hne (hi.symm.trans hj)))
  all_goals
    simp [xagIntegerAndPenalty,coefficientOneAssignment,coefficientTwoAssignment,
      coefficientZeroAssignment,bit,hi,hj,hne,Ne.symm hne]; ring

/-- The conservative incidence envelope is valid even when a gate aliases wires. -/
theorem factored_gate_pair_load_bound {n : Nat} (g : XagFactoredGate n)
    (i j : Fin n) (hne : i≠j) :
    (coefficientPairDifference (fun z => xagIntegerAndPenalty
      (affineEval (xagFactorAffine g.left) z) (affineEval (xagFactorAffine g.right) z) (z g.output)) i j).natAbs≤
      (3*(affineWireCoefficient (xagFactorAffine g.left) i).natAbs^2+
        3*(affineWireCoefficient (xagFactorAffine g.right) i).natAbs^2+if g.output=i then 4 else 0)+
      (3*(affineWireCoefficient (xagFactorAffine g.left) j).natAbs^2+
        3*(affineWireCoefficient (xagFactorAffine g.right) j).natAbs^2+if g.output=j then 4 else 0) := by
  rw [factored_gate_pair_difference g i j hne]
  have h := integer_gate_pair_envelope
    (affineWireCoefficient (xagFactorAffine g.left) i) (affineWireCoefficient (xagFactorAffine g.left) j)
    (affineWireCoefficient (xagFactorAffine g.right) i) (affineWireCoefficient (xagFactorAffine g.right) j)
    (if g.output=i then 1 else 0) (if g.output=j then 1 else 0)
  split_ifs at h ⊢ <;> simpa using h

/-- Sum two endpoint incidence budgets without requiring disjoint rows. -/
theorem list_pair_incidence_budget {α : Type} (xs : List α) (f : α → Int)
    (a b : α → Nat) (h : ∀ x∈xs, (f x).natAbs≤a x+b x) :
    (xs.map f).sum.natAbs≤(xs.map a).sum+(xs.map b).sum := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx := h x (by simp)
    have ht := ih (fun y hy => h y (by simp [hy]))
    have hs := Int.natAbs_add_le (f x) (xs.map f).sum
    simp only [List.map_cons,List.sum_cons]
    omega

theorem integer_three_sum_budget (a b c : Int) (A B C : Nat)
    (ha : a.natAbs≤A) (hb : b.natAbs≤B) (hc : c.natAbs≤C) :
    (a+b+c).natAbs≤A+B+C := by
  exact (Int.natAbs_add_le (a+b) c).trans
    (Nat.add_le_add ((Int.natAbs_add_le a b).trans (Nat.add_le_add ha hb)) hc)

/-- Structural merged pair bound for every factored layout, including aliases,
shared cache wires, affine offsets and arbitrary range-guard weights. -/
theorem factored_layout_pair_load_bound {n : Nat} (gates : List (XagFactoredGate n))
    (cache : List (XagMaterializedFactor n)) (outputs : List (Affine n))
    (bound : Nat) (i j : Fin n) (hne : i≠j) :
    (coefficientPairDifference (factoredLayoutCoefficientEnergy gates cache outputs bound) i j).natAbs≤
      factoredLayoutPairLoad gates cache outputs bound i+
      factoredLayoutPairLoad gates cache outputs bound j := by
  have hg := list_pair_incidence_budget gates
    (fun g => coefficientPairDifference (fun z => xagIntegerAndPenalty
      (affineEval (xagFactorAffine g.left) z) (affineEval (xagFactorAffine g.right) z) (z g.output)) i j)
    (fun g => 3*(affineWireCoefficient (xagFactorAffine g.left) i).natAbs^2+
      3*(affineWireCoefficient (xagFactorAffine g.right) i).natAbs^2+if g.output=i then 4 else 0)
    (fun g => 3*(affineWireCoefficient (xagFactorAffine g.left) j).natAbs^2+
      3*(affineWireCoefficient (xagFactorAffine g.right) j).natAbs^2+if g.output=j then 4 else 0)
    (fun g _ => factored_gate_pair_load_bound g i j hne)
  have ho := list_pair_incidence_budget outputs
    (fun a => coefficientPairDifference (fun z => (affineEval a z)^2) i j)
    (fun a => (affineWireCoefficient a i).natAbs^2)
    (fun a => (affineWireCoefficient a j).natAbs^2)
    (fun a _ => by
      rw [coefficient_pair_difference_square a i j hne]
      exact integer_square_pair_envelope _ _)
  have hc := list_pair_incidence_budget cache
    (fun a => coefficientPairDifference (fun z => adjacentPenalty (affineEval (xagFactorAffine a) z) 0) i j)
    (fun a => (affineWireCoefficient (xagFactorAffine a) i).natAbs^2)
    (fun a => (affineWireCoefficient (xagFactorAffine a) j).natAbs^2)
    (fun a _ => by
      rw [coefficient_pair_difference_range _ i j hne]
      exact integer_square_pair_envelope _ _)
  have he : coefficientPairDifference (factoredLayoutCoefficientEnergy gates cache outputs bound) i j=
      (gates.map (fun g => coefficientPairDifference (fun z => xagIntegerAndPenalty
        (affineEval (xagFactorAffine g.left) z) (affineEval (xagFactorAffine g.right) z) (z g.output)) i j)).sum+
      (outputs.map (fun a => coefficientPairDifference (fun z => (affineEval a z)^2) i j)).sum+
      xagDominanceWeight bound*(cache.map (fun a => coefficientPairDifference
        (fun z => adjacentPenalty (affineEval (xagFactorAffine a) z) 0) i j)).sum := by
    unfold factoredLayoutCoefficientEnergy xagIntegerGateAtom xagRangeGuard
    simp only [List.map_map,Function.comp_def,xagFactoredGateRecord,
      coefficient_pair_difference_add,coefficient_pair_difference_scale,coefficient_pair_difference_sum]
  rw [he]
  have hw := Nat.mul_le_mul_left (xagDominanceWeight bound).natAbs hc
  have hw' := (Int.natAbs_mul (xagDominanceWeight bound)
    (cache.map (fun a => coefficientPairDifference
      (fun z => adjacentPenalty (affineEval (xagFactorAffine a) z) 0) i j)).sum).le.trans hw
  calc
    _ ≤ _ := integer_three_sum_budget _ _ _ _ _ _ hg ho hw' 
    _ = _ := by
      unfold factoredLayoutPairLoad
      rw [Nat.mul_add]
      omega

theorem inverse34_layout_pair_bound (i j : Fin 141) (hne : i≠j) :
    (inverse34LayoutPair i j).natAbs≤418176 := by
  have h := factored_layout_pair_load_bound optimizedInverse34LayoutGates
    optimizedInverse34LayoutCache optimizedInverse34SourceOutputs 6520 i j hne
  change (inverse34LayoutPair i j).natAbs≤inverse34LayoutPairLoad i+inverse34LayoutPairLoad j at h
  have hi := inverse34_layout_pair_load_bound i
  have hj := inverse34_layout_pair_load_bound j
  omega

attribute [local irreducible] optimizedInverse34SourceQubo

theorem inverse34_source_pair_bound (i j : Fin 141) (hij : i.val<j.val) :
    (optimizedInverse34SourceQubo.pair i j).natAbs≤418176 := by
  have hne : i≠j := fun h => by subst j; omega
  exact (congrArg Int.natAbs (inverse34_source_pair_layout i j hij)).trans_le
    (inverse34_layout_pair_bound i j hne)

/-- Twice-symmetric convention: diagonals are doubled, off-diagonal pairs
are not. The sharp symmetric maximum is 234808, attained at private wire91. -/
theorem inverse34_source_symmetric_maximum :
    (∀ i j : Fin 141, (if i=j then 2*optimizedInverse34SourceQubo.linear i
      else if i.val<j.val then optimizedInverse34SourceQubo.pair i j
      else optimizedInverse34SourceQubo.pair j i).natAbs≤469616) ∧
      2*optimizedInverse34SourceQubo.linear 91=469616 := by
  apply coefficient_twice_symmetric_bound_attained 141 234808 optimizedInverse34SourceQubo
    inverse34_source_diagonal_bound
    (fun i j hij => (inverse34_source_pair_bound i j hij).trans (by decide))
    91 inverse34_source_private_diagonal_attained

end CryptoQUBO
