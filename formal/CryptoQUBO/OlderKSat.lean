module
public import CryptoQUBO.QuboPopulation
public import CryptoQUBO.QuadraticTransport
public import CryptoQUBO.QuadraticComplement
@[expose] public section
namespace CryptoQUBO

def populationPairs (n : Nat) (x : Assignment n) : Int :=
  sumFn n (fun i => sumFn n (fun j =>
    if i.val < j.val then bit (x i) * bit (x j) else 0))

theorem sumFn_left_mul (n : Nat) (v : Int) (f : Fin n → Int) :
    sumFn n (fun i => v * f i) = v * sumFn n f := by
  induction n with
  | zero => simp [sumFn]
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons]
    have ht := ih (fun i => f i.succ)
    unfold sumFn at ht
    rw [ht,Int.mul_add]

theorem population_int_sum (n : Nat) (x : Assignment n) :
    sumFn n (fun i => bit (x i)) = (population n x : Int) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumFn,List.ofFn_succ,List.sum_cons,population,Int.natCast_add]
    have ht := ih (fun i => x i.succ)
    unfold sumFn at ht
    rw [ht,natBit_cast]

theorem population_pairs_succ (n : Nat) (x : Assignment (n+1)) :
    populationPairs (n+1) x =
      bit (x 0) * (population n (fun i => x i.succ) : Int) +
        populationPairs n (fun i => x i.succ) := by
  simp only [populationPairs,sumFn,List.ofFn_succ,List.sum_cons]
  simp only [Fin.val_zero,Fin.val_succ,Nat.lt_irrefl,Nat.not_lt_zero,
    Nat.zero_lt_succ,Nat.add_lt_add_iff_right,ite_true,ite_false,
    Int.zero_add]
  have hmul := sumFn_left_mul n (bit (x 0)) (fun i => bit (x i.succ))
  have hpop := population_int_sum n (fun i => x i.succ)
  unfold sumFn at hmul hpop
  rw [hmul,hpop]

theorem population_pairs_twice (n : Nat) (x : Assignment n) :
    2 * populationPairs n x =
      (population n x : Int) * ((population n x : Int)-1) := by
  induction n with
  | zero => simp [populationPairs,sumFn,population]
  | succ n ih =>
    have ht := ih (fun i => x i.succ)
    rw [population_pairs_succ]
    cases hb : x 0 <;>
      simp [population,natBit,bit,hb,Int.mul_add,Int.add_mul,Int.mul_sub] at ht ⊢ <;> omega

def populationPairTerms {total : Nat} :
    (n : Nat) → (Fin n → Fin total) → List (QTerm total)
  | 0,_ => []
  | n+1,embed =>
    affineProduct [.linear 1 (embed 0)]
      (populationAffine n (fun i => embed i.succ)) ++
        populationPairTerms n (fun i => embed i.succ)

theorem population_pair_terms_eval {total : Nat} (n : Nat)
    (embed : Fin n → Fin total) (x : Assignment total) :
    termsEval (populationPairTerms n embed) x =
      populationPairs n (fun i => x (embed i)) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [populationPairTerms,termsEval_append,affineProduct_eval,
      populationAffine_correct,ih,population_pairs_succ]
    simp [affineEval,linearTermEval]

def populationPairQubo (n : Nat) : Quadratic n :=
  termsCompile (populationPairTerms n id)

theorem population_pair_qubo_correct (n : Nat) (x : Assignment n) :
    (populationPairQubo n).eval x = populationPairs n x := by
  rw [populationPairQubo,termsCompile_correct,population_pair_terms_eval]
  rfl

theorem population_pair_qubo_twice (n : Nat) (x : Assignment n) :
    2*(populationPairQubo n).eval x =
      (population n x : Int)*((population n x : Int)-1) := by
  rw [population_pair_qubo_correct,population_pairs_twice]

theorem population_pairs_choose_two (n : Nat) (x : Assignment n) :
    populationPairs n x = (population n x : Int)*((population n x : Int)-1)/2 := by
  have h := population_pairs_twice n x
  omega

def weightedAffine {total : Nat} :
    (m : Nat) → (Fin m → Int) → (Fin m → Fin total) → Affine total
  | 0,_,_ => []
  | m+1,w,embed => .linear (w 0) (embed 0) ::
      weightedAffine m (fun i => w i.succ) (fun i => embed i.succ)

theorem weighted_affine_eval {total : Nat} (m : Nat) (w : Fin m → Int)
    (embed : Fin m → Fin total) (x : Assignment total) :
    affineEval (weightedAffine m w embed) x =
      sumFn m (fun i => w i * bit (x (embed i))) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [weightedAffine,affineEval_cons,linearTermEval,
      sumFn,List.ofFn_succ,List.sum_cons]
    have ht := ih (fun i => w i.succ) (fun i => embed i.succ)
    unfold sumFn at ht
    rw [ht]

def olderKSatTerms (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset : Int) : List (QTerm (n+m)) :=
  affineProduct
    ([.constant (1-(n : Int))] ++ weightedAffine m w (auxIndex n m))
    (populationAffine n (inputIndex n m)) ++
  populationPairTerms n (inputIndex n m) ++
  reindexTerms (auxIndex n m) auxiliary ++ [.constant offset]

def olderKSatQubo (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset : Int) : Quadratic (n+m) :=
  termsCompile (olderKSatTerms n m w auxiliary offset)

def olderKSatPopulationEnergy (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset p : Int) (s : Assignment m) : Int :=
  (1-(n : Int)+sumFn m (fun i => w i * bit (s i))) * p +
    p*(p-1)/2 + termsEval auxiliary s + offset

theorem older_k_sat_qubo_population (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset : Int)
    (x : Assignment n) (s : Assignment m) :
    (olderKSatQubo n m w auxiliary offset).eval (joinAssignment x s) =
      olderKSatPopulationEnergy n m w auxiliary offset (population n x : Int) s := by
  simp only [olderKSatQubo,termsCompile_correct,olderKSatTerms,termsEval_append,
    affineProduct_eval,affineEval_append,weighted_affine_eval,populationAffine_correct,
    population_pair_terms_eval,reindex_terms_eval,
    joinAssignment_input,joinAssignment_aux]
  simp only [affineEval,linearTermEval,termsEval,List.map_cons,List.map_nil,
    List.sum_cons,List.sum_nil,Int.add_zero]
  rw [population_pairs_choose_two]
  rfl

theorem older_k_sat_realizes_cost (n m : Nat) (w : Fin m → Int)
    (auxiliary : List (QTerm m)) (offset : Int)
    (h : ∀ p : Fin (n+1),
      (∀ s : Assignment m, (if p.val = 0 then 1 else 0) ≤
        olderKSatPopulationEnergy n m w auxiliary offset (p.val : Int) s) ∧
      (∃ s : Assignment m, olderKSatPopulationEnergy n m w auxiliary offset
        (p.val : Int) s = (if p.val = 0 then 1 else 0))) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment m) =>
        (olderKSatQubo n m w auxiliary offset).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  have hc : ∀ x : Assignment n,
      (if (populationFin n x).val = 0 then (1 : Int) else 0) =
        (if disjunction n x then 0 else 1) := by
    intro x
    have hp := population_positive_iff n x
    cases ho : disjunction n x <;> simp [populationFin,ho] at * <;> omega
  refine ⟨?_,?_⟩
  · intro x s
    rw [older_k_sat_qubo_population]
    have hl := (h (populationFin n x)).1 s
    rw [hc] at hl
    exact hl
  · intro x
    obtain ⟨s,hs⟩ := (h (populationFin n x)).2
    refine ⟨s,?_⟩
    rw [older_k_sat_qubo_population]
    rw [hc] at hs
    exact hs


def olderKSat04Weights : Fin 1 → Int := fun _ => 2
def olderKSat04AuxiliaryTerms : List (QTerm 1) := [.linear (-5) 0]
def olderKSat04AuxiliaryAssignment (s0 s1 s2 : Bool) : Assignment 1 :=
  fun i => if i.val = 0 then s0 else if i.val = 1 then s1 else s2
def olderKSat04PublishedWitness (p : Fin 5) : Assignment 1 := fun _ => decide (p.val ∈ [1, 2])
def olderKSat04CostWitness (p : Fin 5) : Assignment 1 :=
  if p.val = 0 then (fun _ => true) else olderKSat04PublishedWitness p
def olderKSat04Qubo : Quadratic 5 := olderKSatQubo 4 1 olderKSat04Weights olderKSat04AuxiliaryTerms 6

theorem olderKSat04_auxiliary_assignment (s : Assignment 1) :
    s = olderKSat04AuxiliaryAssignment (s 0) (s 1) (s 2) := by
  funext i
  have hi : i.val = 0 := by omega
  have he : i = 0 := Fin.ext hi
  subst i
  rfl

set_option maxRecDepth 8000 in
set_option maxHeartbeats 8000000 in
theorem olderKSat04_population_certificate :
    ∀ p : Fin 5, ∀ s0 s1 s2 : Bool,
      (if p.val = 0 then (1 : Int) else 0) ≤
        olderKSatPopulationEnergy 4 1 olderKSat04Weights olderKSat04AuxiliaryTerms 6 (p.val : Int)
          (olderKSat04AuxiliaryAssignment s0 s1 s2) ∧
      olderKSatPopulationEnergy 4 1 olderKSat04Weights olderKSat04AuxiliaryTerms 6 (p.val : Int) (olderKSat04CostWitness p) =
        (if p.val = 0 then (1 : Int) else 0) := by
  decide

theorem olderKSat04_realizes_cost :
    RealizesCost
      (fun (x : Assignment 4) (s : Assignment 1) =>
        olderKSat04Qubo.eval (joinAssignment x s))
      (fun x => if disjunction 4 x then 0 else 1) := by
  apply older_k_sat_realizes_cost
  intro p
  refine ⟨?_,?_⟩
  · intro s
    rw [olderKSat04_auxiliary_assignment s]
    exact (olderKSat04_population_certificate p (s 0) (s 1) (s 2)).1
  · exact ⟨olderKSat04CostWitness p,(olderKSat04_population_certificate p false false false).2⟩

theorem olderKSat04_encodes :
    Encodes
      (fun (x : Assignment 4) (s : Assignment 1) =>
        olderKSat04Qubo.eval (joinAssignment x s))
      (fun x => disjunction 4 x = true) := by
  exact unit_cost_encodes _ _ olderKSat04_realizes_cost

theorem olderKSat04_published_witness (x : Assignment 4)
    (hx : disjunction 4 x = true) :
    olderKSat04Qubo.eval (joinAssignment x (olderKSat04PublishedWitness (populationFin 4 x))) = 0 := by
  have hp : (populationFin 4 x).val ≠ 0 := by
    have hi := (population_positive_iff 4 x).mpr hx
    simp [populationFin]
    omega
  have he := (olderKSat04_population_certificate (populationFin 4 x) false false false).2
  simp only [olderKSat04CostWitness,hp,ite_false] at he
  change (olderKSatQubo 4 1 olderKSat04Weights olderKSat04AuxiliaryTerms 6).eval
    (joinAssignment x (olderKSat04PublishedWitness (populationFin 4 x))) = 0
  rw [older_k_sat_qubo_population]
  exact he

set_option maxRecDepth 8000 in
set_option maxHeartbeats 25000000 in
theorem olderKSat04_coefficient_metrics :
    quboSupportSize olderKSat04Qubo = 15 ∧
    quboCoefficientBound olderKSat04Qubo = 5 ∧
    olderKSat04Qubo.constant = 6 := by
  decide

theorem olderKSat04_auxiliary_count : 1 = (4-1 : Nat).log2 := by
  decide

def olderKSat05Weights : Fin 2 → Int := fun i => if i.val = 0 then 2 else 1
def olderKSat05AuxiliaryTerms : List (QTerm 2) := [.linear (-7) 0,.linear (-4) 1,.product 2 0 1]
def olderKSat05AuxiliaryAssignment (s0 s1 s2 : Bool) : Assignment 2 :=
  fun i => if i.val = 0 then s0 else if i.val = 1 then s1 else s2
def olderKSat05PublishedWitness (p : Fin 6) : Assignment 2 := fun i => if i.val = 0 then decide (p.val ∈ [1, 2, 3]) else decide (p.val ∈ [1])
def olderKSat05CostWitness (p : Fin 6) : Assignment 2 :=
  if p.val = 0 then (fun _ => true) else olderKSat05PublishedWitness p
def olderKSat05Qubo : Quadratic 7 := olderKSatQubo 5 2 olderKSat05Weights olderKSat05AuxiliaryTerms 10

theorem olderKSat05_auxiliary_assignment (s : Assignment 2) :
    s = olderKSat05AuxiliaryAssignment (s 0) (s 1) (s 2) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 := by omega
  rcases hi with h0 | h1
  · have he : i = 0 := Fin.ext h0
    subst i
    rfl
  · have he : i = 1 := Fin.ext h1
    subst i
    rfl

set_option maxRecDepth 8000 in
set_option maxHeartbeats 8000000 in
theorem olderKSat05_population_certificate :
    ∀ p : Fin 6, ∀ s0 s1 s2 : Bool,
      (if p.val = 0 then (1 : Int) else 0) ≤
        olderKSatPopulationEnergy 5 2 olderKSat05Weights olderKSat05AuxiliaryTerms 10 (p.val : Int)
          (olderKSat05AuxiliaryAssignment s0 s1 s2) ∧
      olderKSatPopulationEnergy 5 2 olderKSat05Weights olderKSat05AuxiliaryTerms 10 (p.val : Int) (olderKSat05CostWitness p) =
        (if p.val = 0 then (1 : Int) else 0) := by
  decide

theorem olderKSat05_realizes_cost :
    RealizesCost
      (fun (x : Assignment 5) (s : Assignment 2) =>
        olderKSat05Qubo.eval (joinAssignment x s))
      (fun x => if disjunction 5 x then 0 else 1) := by
  apply older_k_sat_realizes_cost
  intro p
  refine ⟨?_,?_⟩
  · intro s
    rw [olderKSat05_auxiliary_assignment s]
    exact (olderKSat05_population_certificate p (s 0) (s 1) (s 2)).1
  · exact ⟨olderKSat05CostWitness p,(olderKSat05_population_certificate p false false false).2⟩

theorem olderKSat05_encodes :
    Encodes
      (fun (x : Assignment 5) (s : Assignment 2) =>
        olderKSat05Qubo.eval (joinAssignment x s))
      (fun x => disjunction 5 x = true) := by
  exact unit_cost_encodes _ _ olderKSat05_realizes_cost

theorem olderKSat05_published_witness (x : Assignment 5)
    (hx : disjunction 5 x = true) :
    olderKSat05Qubo.eval (joinAssignment x (olderKSat05PublishedWitness (populationFin 5 x))) = 0 := by
  have hp : (populationFin 5 x).val ≠ 0 := by
    have hi := (population_positive_iff 5 x).mpr hx
    simp [populationFin]
    omega
  have he := (olderKSat05_population_certificate (populationFin 5 x) false false false).2
  simp only [olderKSat05CostWitness,hp,ite_false] at he
  change (olderKSatQubo 5 2 olderKSat05Weights olderKSat05AuxiliaryTerms 10).eval
    (joinAssignment x (olderKSat05PublishedWitness (populationFin 5 x))) = 0
  rw [older_k_sat_qubo_population]
  exact he

set_option maxRecDepth 8000 in
set_option maxHeartbeats 25000000 in
theorem olderKSat05_coefficient_metrics :
    quboSupportSize olderKSat05Qubo = 28 ∧
    quboCoefficientBound olderKSat05Qubo = 7 ∧
    olderKSat05Qubo.constant = 10 := by
  decide

theorem olderKSat05_auxiliary_count : 2 = (5-1 : Nat).log2 := by
  decide

def olderKSat06Weights : Fin 2 → Int := fun i => if i.val = 0 then 2 else 2
def olderKSat06AuxiliaryTerms : List (QTerm 2) := [.linear (-9) 0,.linear (-9) 1,.product 4 0 1]
def olderKSat06AuxiliaryAssignment (s0 s1 s2 : Bool) : Assignment 2 :=
  fun i => if i.val = 0 then s0 else if i.val = 1 then s1 else s2
def olderKSat06PublishedWitness (p : Fin 7) : Assignment 2 := fun i => if i.val = 0 then decide (p.val ∈ [1, 2, 3, 4]) else decide (p.val ∈ [1, 2])
def olderKSat06CostWitness (p : Fin 7) : Assignment 2 :=
  if p.val = 0 then (fun _ => true) else olderKSat06PublishedWitness p
def olderKSat06Qubo : Quadratic 8 := olderKSatQubo 6 2 olderKSat06Weights olderKSat06AuxiliaryTerms 15

theorem olderKSat06_auxiliary_assignment (s : Assignment 2) :
    s = olderKSat06AuxiliaryAssignment (s 0) (s 1) (s 2) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 := by omega
  rcases hi with h0 | h1
  · have he : i = 0 := Fin.ext h0
    subst i
    rfl
  · have he : i = 1 := Fin.ext h1
    subst i
    rfl

set_option maxRecDepth 8000 in
set_option maxHeartbeats 8000000 in
theorem olderKSat06_population_certificate :
    ∀ p : Fin 7, ∀ s0 s1 s2 : Bool,
      (if p.val = 0 then (1 : Int) else 0) ≤
        olderKSatPopulationEnergy 6 2 olderKSat06Weights olderKSat06AuxiliaryTerms 15 (p.val : Int)
          (olderKSat06AuxiliaryAssignment s0 s1 s2) ∧
      olderKSatPopulationEnergy 6 2 olderKSat06Weights olderKSat06AuxiliaryTerms 15 (p.val : Int) (olderKSat06CostWitness p) =
        (if p.val = 0 then (1 : Int) else 0) := by
  decide

theorem olderKSat06_realizes_cost :
    RealizesCost
      (fun (x : Assignment 6) (s : Assignment 2) =>
        olderKSat06Qubo.eval (joinAssignment x s))
      (fun x => if disjunction 6 x then 0 else 1) := by
  apply older_k_sat_realizes_cost
  intro p
  refine ⟨?_,?_⟩
  · intro s
    rw [olderKSat06_auxiliary_assignment s]
    exact (olderKSat06_population_certificate p (s 0) (s 1) (s 2)).1
  · exact ⟨olderKSat06CostWitness p,(olderKSat06_population_certificate p false false false).2⟩

theorem olderKSat06_encodes :
    Encodes
      (fun (x : Assignment 6) (s : Assignment 2) =>
        olderKSat06Qubo.eval (joinAssignment x s))
      (fun x => disjunction 6 x = true) := by
  exact unit_cost_encodes _ _ olderKSat06_realizes_cost

theorem olderKSat06_published_witness (x : Assignment 6)
    (hx : disjunction 6 x = true) :
    olderKSat06Qubo.eval (joinAssignment x (olderKSat06PublishedWitness (populationFin 6 x))) = 0 := by
  have hp : (populationFin 6 x).val ≠ 0 := by
    have hi := (population_positive_iff 6 x).mpr hx
    simp [populationFin]
    omega
  have he := (olderKSat06_population_certificate (populationFin 6 x) false false false).2
  simp only [olderKSat06CostWitness,hp,ite_false] at he
  change (olderKSatQubo 6 2 olderKSat06Weights olderKSat06AuxiliaryTerms 15).eval
    (joinAssignment x (olderKSat06PublishedWitness (populationFin 6 x))) = 0
  rw [older_k_sat_qubo_population]
  exact he

set_option maxRecDepth 8000 in
set_option maxHeartbeats 25000000 in
theorem olderKSat06_coefficient_metrics :
    quboSupportSize olderKSat06Qubo = 36 ∧
    quboCoefficientBound olderKSat06Qubo = 9 ∧
    olderKSat06Qubo.constant = 15 := by
  decide

theorem olderKSat06_auxiliary_count : 2 = (6-1 : Nat).log2 := by
  decide

def olderKSat07Weights : Fin 2 → Int := fun i => if i.val = 0 then 3 else 2
def olderKSat07AuxiliaryTerms : List (QTerm 2) := [.linear (-15) 0,.linear (-11) 1,.product 6 0 1]
def olderKSat07AuxiliaryAssignment (s0 s1 s2 : Bool) : Assignment 2 :=
  fun i => if i.val = 0 then s0 else if i.val = 1 then s1 else s2
def olderKSat07PublishedWitness (p : Fin 8) : Assignment 2 := fun i => if i.val = 0 then decide (p.val ∈ [1, 2, 3, 4]) else decide (p.val ∈ [1, 2, 5])
def olderKSat07CostWitness (p : Fin 8) : Assignment 2 :=
  if p.val = 0 then (fun _ => true) else olderKSat07PublishedWitness p
def olderKSat07Qubo : Quadratic 9 := olderKSatQubo 7 2 olderKSat07Weights olderKSat07AuxiliaryTerms 21

theorem olderKSat07_auxiliary_assignment (s : Assignment 2) :
    s = olderKSat07AuxiliaryAssignment (s 0) (s 1) (s 2) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 := by omega
  rcases hi with h0 | h1
  · have he : i = 0 := Fin.ext h0
    subst i
    rfl
  · have he : i = 1 := Fin.ext h1
    subst i
    rfl

set_option maxRecDepth 8000 in
set_option maxHeartbeats 8000000 in
theorem olderKSat07_population_certificate :
    ∀ p : Fin 8, ∀ s0 s1 s2 : Bool,
      (if p.val = 0 then (1 : Int) else 0) ≤
        olderKSatPopulationEnergy 7 2 olderKSat07Weights olderKSat07AuxiliaryTerms 21 (p.val : Int)
          (olderKSat07AuxiliaryAssignment s0 s1 s2) ∧
      olderKSatPopulationEnergy 7 2 olderKSat07Weights olderKSat07AuxiliaryTerms 21 (p.val : Int) (olderKSat07CostWitness p) =
        (if p.val = 0 then (1 : Int) else 0) := by
  decide

theorem olderKSat07_realizes_cost :
    RealizesCost
      (fun (x : Assignment 7) (s : Assignment 2) =>
        olderKSat07Qubo.eval (joinAssignment x s))
      (fun x => if disjunction 7 x then 0 else 1) := by
  apply older_k_sat_realizes_cost
  intro p
  refine ⟨?_,?_⟩
  · intro s
    rw [olderKSat07_auxiliary_assignment s]
    exact (olderKSat07_population_certificate p (s 0) (s 1) (s 2)).1
  · exact ⟨olderKSat07CostWitness p,(olderKSat07_population_certificate p false false false).2⟩

theorem olderKSat07_encodes :
    Encodes
      (fun (x : Assignment 7) (s : Assignment 2) =>
        olderKSat07Qubo.eval (joinAssignment x s))
      (fun x => disjunction 7 x = true) := by
  exact unit_cost_encodes _ _ olderKSat07_realizes_cost

theorem olderKSat07_published_witness (x : Assignment 7)
    (hx : disjunction 7 x = true) :
    olderKSat07Qubo.eval (joinAssignment x (olderKSat07PublishedWitness (populationFin 7 x))) = 0 := by
  have hp : (populationFin 7 x).val ≠ 0 := by
    have hi := (population_positive_iff 7 x).mpr hx
    simp [populationFin]
    omega
  have he := (olderKSat07_population_certificate (populationFin 7 x) false false false).2
  simp only [olderKSat07CostWitness,hp,ite_false] at he
  change (olderKSatQubo 7 2 olderKSat07Weights olderKSat07AuxiliaryTerms 21).eval
    (joinAssignment x (olderKSat07PublishedWitness (populationFin 7 x))) = 0
  rw [older_k_sat_qubo_population]
  exact he

set_option maxRecDepth 8000 in
set_option maxHeartbeats 25000000 in
theorem olderKSat07_coefficient_metrics :
    quboSupportSize olderKSat07Qubo = 45 ∧
    quboCoefficientBound olderKSat07Qubo = 15 ∧
    olderKSat07Qubo.constant = 21 := by
  decide

theorem olderKSat07_auxiliary_count : 2 = (7-1 : Nat).log2 := by
  decide

def olderKSat08Weights : Fin 2 → Int := fun i => if i.val = 0 then 4 else 2
def olderKSat08AuxiliaryTerms : List (QTerm 2) := [.linear (-22) 0,.linear (-13) 1,.product 8 0 1]
def olderKSat08AuxiliaryAssignment (s0 s1 s2 : Bool) : Assignment 2 :=
  fun i => if i.val = 0 then s0 else if i.val = 1 then s1 else s2
def olderKSat08PublishedWitness (p : Fin 9) : Assignment 2 := fun i => if i.val = 0 then decide (p.val ∈ [1, 2, 3, 4]) else decide (p.val ∈ [1, 2, 5, 6])
def olderKSat08CostWitness (p : Fin 9) : Assignment 2 :=
  if p.val = 0 then (fun _ => true) else olderKSat08PublishedWitness p
def olderKSat08Qubo : Quadratic 10 := olderKSatQubo 8 2 olderKSat08Weights olderKSat08AuxiliaryTerms 28

theorem olderKSat08_auxiliary_assignment (s : Assignment 2) :
    s = olderKSat08AuxiliaryAssignment (s 0) (s 1) (s 2) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 := by omega
  rcases hi with h0 | h1
  · have he : i = 0 := Fin.ext h0
    subst i
    rfl
  · have he : i = 1 := Fin.ext h1
    subst i
    rfl

set_option maxRecDepth 8000 in
set_option maxHeartbeats 8000000 in
theorem olderKSat08_population_certificate :
    ∀ p : Fin 9, ∀ s0 s1 s2 : Bool,
      (if p.val = 0 then (1 : Int) else 0) ≤
        olderKSatPopulationEnergy 8 2 olderKSat08Weights olderKSat08AuxiliaryTerms 28 (p.val : Int)
          (olderKSat08AuxiliaryAssignment s0 s1 s2) ∧
      olderKSatPopulationEnergy 8 2 olderKSat08Weights olderKSat08AuxiliaryTerms 28 (p.val : Int) (olderKSat08CostWitness p) =
        (if p.val = 0 then (1 : Int) else 0) := by
  decide

theorem olderKSat08_realizes_cost :
    RealizesCost
      (fun (x : Assignment 8) (s : Assignment 2) =>
        olderKSat08Qubo.eval (joinAssignment x s))
      (fun x => if disjunction 8 x then 0 else 1) := by
  apply older_k_sat_realizes_cost
  intro p
  refine ⟨?_,?_⟩
  · intro s
    rw [olderKSat08_auxiliary_assignment s]
    exact (olderKSat08_population_certificate p (s 0) (s 1) (s 2)).1
  · exact ⟨olderKSat08CostWitness p,(olderKSat08_population_certificate p false false false).2⟩

theorem olderKSat08_encodes :
    Encodes
      (fun (x : Assignment 8) (s : Assignment 2) =>
        olderKSat08Qubo.eval (joinAssignment x s))
      (fun x => disjunction 8 x = true) := by
  exact unit_cost_encodes _ _ olderKSat08_realizes_cost

theorem olderKSat08_published_witness (x : Assignment 8)
    (hx : disjunction 8 x = true) :
    olderKSat08Qubo.eval (joinAssignment x (olderKSat08PublishedWitness (populationFin 8 x))) = 0 := by
  have hp : (populationFin 8 x).val ≠ 0 := by
    have hi := (population_positive_iff 8 x).mpr hx
    simp [populationFin]
    omega
  have he := (olderKSat08_population_certificate (populationFin 8 x) false false false).2
  simp only [olderKSat08CostWitness,hp,ite_false] at he
  change (olderKSatQubo 8 2 olderKSat08Weights olderKSat08AuxiliaryTerms 28).eval
    (joinAssignment x (olderKSat08PublishedWitness (populationFin 8 x))) = 0
  rw [older_k_sat_qubo_population]
  exact he

set_option maxRecDepth 8000 in
set_option maxHeartbeats 25000000 in
theorem olderKSat08_coefficient_metrics :
    quboSupportSize olderKSat08Qubo = 55 ∧
    quboCoefficientBound olderKSat08Qubo = 22 ∧
    olderKSat08Qubo.constant = 28 := by
  decide

theorem olderKSat08_auxiliary_count : 2 = (8-1 : Nat).log2 := by
  decide

def olderKSat09Weights : Fin 3 → Int := fun i => if i.val = 0 then 4 else if i.val = 1 then 2 else 1
def olderKSat09AuxiliaryTerms : List (QTerm 3) := [.linear (-26) 0,.linear (-15) 1,.linear (-8) 2,.product 8 0 1,.product 4 0 2,.product 2 1 2]
def olderKSat09AuxiliaryAssignment (s0 s1 s2 : Bool) : Assignment 3 :=
  fun i => if i.val = 0 then s0 else if i.val = 1 then s1 else s2
def olderKSat09PublishedWitness (p : Fin 10) : Assignment 3 := fun i => if i.val = 0 then decide (p.val ∈ [1, 2, 3, 4, 5]) else if i.val = 1 then decide (p.val ∈ [1, 2, 3, 6, 7]) else decide (p.val ∈ [1])
def olderKSat09CostWitness (p : Fin 10) : Assignment 3 :=
  if p.val = 0 then (fun _ => true) else olderKSat09PublishedWitness p
def olderKSat09Qubo : Quadratic 12 := olderKSatQubo 9 3 olderKSat09Weights olderKSat09AuxiliaryTerms 36

theorem olderKSat09_auxiliary_assignment (s : Assignment 3) :
    s = olderKSat09AuxiliaryAssignment (s 0) (s 1) (s 2) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 := by omega
  rcases hi with h0 | h1 | h2
  · have he : i = 0 := Fin.ext h0
    subst i
    rfl
  · have he : i = 1 := Fin.ext h1
    subst i
    rfl
  · have he : i = 2 := Fin.ext h2
    subst i
    rfl

set_option maxRecDepth 8000 in
set_option maxHeartbeats 8000000 in
theorem olderKSat09_population_certificate :
    ∀ p : Fin 10, ∀ s0 s1 s2 : Bool,
      (if p.val = 0 then (1 : Int) else 0) ≤
        olderKSatPopulationEnergy 9 3 olderKSat09Weights olderKSat09AuxiliaryTerms 36 (p.val : Int)
          (olderKSat09AuxiliaryAssignment s0 s1 s2) ∧
      olderKSatPopulationEnergy 9 3 olderKSat09Weights olderKSat09AuxiliaryTerms 36 (p.val : Int) (olderKSat09CostWitness p) =
        (if p.val = 0 then (1 : Int) else 0) := by
  decide

theorem olderKSat09_realizes_cost :
    RealizesCost
      (fun (x : Assignment 9) (s : Assignment 3) =>
        olderKSat09Qubo.eval (joinAssignment x s))
      (fun x => if disjunction 9 x then 0 else 1) := by
  apply older_k_sat_realizes_cost
  intro p
  refine ⟨?_,?_⟩
  · intro s
    rw [olderKSat09_auxiliary_assignment s]
    exact (olderKSat09_population_certificate p (s 0) (s 1) (s 2)).1
  · exact ⟨olderKSat09CostWitness p,(olderKSat09_population_certificate p false false false).2⟩

theorem olderKSat09_encodes :
    Encodes
      (fun (x : Assignment 9) (s : Assignment 3) =>
        olderKSat09Qubo.eval (joinAssignment x s))
      (fun x => disjunction 9 x = true) := by
  exact unit_cost_encodes _ _ olderKSat09_realizes_cost

theorem olderKSat09_published_witness (x : Assignment 9)
    (hx : disjunction 9 x = true) :
    olderKSat09Qubo.eval (joinAssignment x (olderKSat09PublishedWitness (populationFin 9 x))) = 0 := by
  have hp : (populationFin 9 x).val ≠ 0 := by
    have hi := (population_positive_iff 9 x).mpr hx
    simp [populationFin]
    omega
  have he := (olderKSat09_population_certificate (populationFin 9 x) false false false).2
  simp only [olderKSat09CostWitness,hp,ite_false] at he
  change (olderKSatQubo 9 3 olderKSat09Weights olderKSat09AuxiliaryTerms 36).eval
    (joinAssignment x (olderKSat09PublishedWitness (populationFin 9 x))) = 0
  rw [older_k_sat_qubo_population]
  exact he

set_option maxRecDepth 8000 in
set_option maxHeartbeats 25000000 in
theorem olderKSat09_coefficient_metrics :
    quboSupportSize olderKSat09Qubo = 78 ∧
    quboCoefficientBound olderKSat09Qubo = 26 ∧
    olderKSat09Qubo.constant = 36 := by
  decide

theorem olderKSat09_auxiliary_count : 3 = (9-1 : Nat).log2 := by
  decide

def olderKSat10Weights : Fin 3 → Int := fun i => if i.val = 0 then 4 else if i.val = 1 then 2 else 2
def olderKSat10AuxiliaryTerms : List (QTerm 3) := [.linear (-30) 0,.linear (-17) 1,.linear (-17) 2,.product 8 0 1,.product 8 0 2,.product 4 1 2]
def olderKSat10AuxiliaryAssignment (s0 s1 s2 : Bool) : Assignment 3 :=
  fun i => if i.val = 0 then s0 else if i.val = 1 then s1 else s2
def olderKSat10PublishedWitness (p : Fin 11) : Assignment 3 := fun i => if i.val = 0 then decide (p.val ∈ [1, 2, 3, 4, 5, 6]) else if i.val = 1 then decide (p.val ∈ [1, 2, 3, 4, 7, 8]) else decide (p.val ∈ [1, 2])
def olderKSat10CostWitness (p : Fin 11) : Assignment 3 :=
  if p.val = 0 then (fun _ => true) else olderKSat10PublishedWitness p
def olderKSat10Qubo : Quadratic 13 := olderKSatQubo 10 3 olderKSat10Weights olderKSat10AuxiliaryTerms 45

theorem olderKSat10_auxiliary_assignment (s : Assignment 3) :
    s = olderKSat10AuxiliaryAssignment (s 0) (s 1) (s 2) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 := by omega
  rcases hi with h0 | h1 | h2
  · have he : i = 0 := Fin.ext h0
    subst i
    rfl
  · have he : i = 1 := Fin.ext h1
    subst i
    rfl
  · have he : i = 2 := Fin.ext h2
    subst i
    rfl

set_option maxRecDepth 8000 in
set_option maxHeartbeats 8000000 in
theorem olderKSat10_population_certificate :
    ∀ p : Fin 11, ∀ s0 s1 s2 : Bool,
      (if p.val = 0 then (1 : Int) else 0) ≤
        olderKSatPopulationEnergy 10 3 olderKSat10Weights olderKSat10AuxiliaryTerms 45 (p.val : Int)
          (olderKSat10AuxiliaryAssignment s0 s1 s2) ∧
      olderKSatPopulationEnergy 10 3 olderKSat10Weights olderKSat10AuxiliaryTerms 45 (p.val : Int) (olderKSat10CostWitness p) =
        (if p.val = 0 then (1 : Int) else 0) := by
  decide

theorem olderKSat10_realizes_cost :
    RealizesCost
      (fun (x : Assignment 10) (s : Assignment 3) =>
        olderKSat10Qubo.eval (joinAssignment x s))
      (fun x => if disjunction 10 x then 0 else 1) := by
  apply older_k_sat_realizes_cost
  intro p
  refine ⟨?_,?_⟩
  · intro s
    rw [olderKSat10_auxiliary_assignment s]
    exact (olderKSat10_population_certificate p (s 0) (s 1) (s 2)).1
  · exact ⟨olderKSat10CostWitness p,(olderKSat10_population_certificate p false false false).2⟩

theorem olderKSat10_encodes :
    Encodes
      (fun (x : Assignment 10) (s : Assignment 3) =>
        olderKSat10Qubo.eval (joinAssignment x s))
      (fun x => disjunction 10 x = true) := by
  exact unit_cost_encodes _ _ olderKSat10_realizes_cost

theorem olderKSat10_published_witness (x : Assignment 10)
    (hx : disjunction 10 x = true) :
    olderKSat10Qubo.eval (joinAssignment x (olderKSat10PublishedWitness (populationFin 10 x))) = 0 := by
  have hp : (populationFin 10 x).val ≠ 0 := by
    have hi := (population_positive_iff 10 x).mpr hx
    simp [populationFin]
    omega
  have he := (olderKSat10_population_certificate (populationFin 10 x) false false false).2
  simp only [olderKSat10CostWitness,hp,ite_false] at he
  change (olderKSatQubo 10 3 olderKSat10Weights olderKSat10AuxiliaryTerms 45).eval
    (joinAssignment x (olderKSat10PublishedWitness (populationFin 10 x))) = 0
  rw [older_k_sat_qubo_population]
  exact he

set_option maxRecDepth 8000 in
set_option maxHeartbeats 25000000 in
theorem olderKSat10_coefficient_metrics :
    quboSupportSize olderKSat10Qubo = 91 ∧
    quboCoefficientBound olderKSat10Qubo = 30 ∧
    olderKSat10Qubo.constant = 45 := by
  decide

theorem olderKSat10_auxiliary_count : 3 = (10-1 : Nat).log2 := by
  decide

def olderKSat15Weights : Fin 3 → Int := fun i => if i.val = 0 then 7 else if i.val = 1 then 4 else 2
def olderKSat15AuxiliaryTerms : List (QTerm 3) := [.linear (-77) 0,.linear (-50) 1,.linear (-27) 2,.product 28 0 1,.product 14 0 2,.product 8 1 2]
def olderKSat15AuxiliaryAssignment (s0 s1 s2 : Bool) : Assignment 3 :=
  fun i => if i.val = 0 then s0 else if i.val = 1 then s1 else s2
def olderKSat15PublishedWitness (p : Fin 16) : Assignment 3 := fun i => if i.val = 0 then decide (p.val ∈ [1, 2, 3, 4, 5, 6, 7, 8]) else if i.val = 1 then decide (p.val ∈ [1, 2, 3, 4, 9, 10, 11]) else decide (p.val ∈ [1, 2, 5, 6, 9, 12, 13])
def olderKSat15CostWitness (p : Fin 16) : Assignment 3 :=
  if p.val = 0 then (fun _ => true) else olderKSat15PublishedWitness p
def olderKSat15Qubo : Quadratic 18 := olderKSatQubo 15 3 olderKSat15Weights olderKSat15AuxiliaryTerms 105

theorem olderKSat15_auxiliary_assignment (s : Assignment 3) :
    s = olderKSat15AuxiliaryAssignment (s 0) (s 1) (s 2) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 := by omega
  rcases hi with h0 | h1 | h2
  · have he : i = 0 := Fin.ext h0
    subst i
    rfl
  · have he : i = 1 := Fin.ext h1
    subst i
    rfl
  · have he : i = 2 := Fin.ext h2
    subst i
    rfl

set_option maxRecDepth 8000 in
set_option maxHeartbeats 8000000 in
theorem olderKSat15_population_certificate :
    ∀ p : Fin 16, ∀ s0 s1 s2 : Bool,
      (if p.val = 0 then (1 : Int) else 0) ≤
        olderKSatPopulationEnergy 15 3 olderKSat15Weights olderKSat15AuxiliaryTerms 105 (p.val : Int)
          (olderKSat15AuxiliaryAssignment s0 s1 s2) ∧
      olderKSatPopulationEnergy 15 3 olderKSat15Weights olderKSat15AuxiliaryTerms 105 (p.val : Int) (olderKSat15CostWitness p) =
        (if p.val = 0 then (1 : Int) else 0) := by
  decide

theorem olderKSat15_realizes_cost :
    RealizesCost
      (fun (x : Assignment 15) (s : Assignment 3) =>
        olderKSat15Qubo.eval (joinAssignment x s))
      (fun x => if disjunction 15 x then 0 else 1) := by
  apply older_k_sat_realizes_cost
  intro p
  refine ⟨?_,?_⟩
  · intro s
    rw [olderKSat15_auxiliary_assignment s]
    exact (olderKSat15_population_certificate p (s 0) (s 1) (s 2)).1
  · exact ⟨olderKSat15CostWitness p,(olderKSat15_population_certificate p false false false).2⟩

theorem olderKSat15_encodes :
    Encodes
      (fun (x : Assignment 15) (s : Assignment 3) =>
        olderKSat15Qubo.eval (joinAssignment x s))
      (fun x => disjunction 15 x = true) := by
  exact unit_cost_encodes _ _ olderKSat15_realizes_cost

theorem olderKSat15_published_witness (x : Assignment 15)
    (hx : disjunction 15 x = true) :
    olderKSat15Qubo.eval (joinAssignment x (olderKSat15PublishedWitness (populationFin 15 x))) = 0 := by
  have hp : (populationFin 15 x).val ≠ 0 := by
    have hi := (population_positive_iff 15 x).mpr hx
    simp [populationFin]
    omega
  have he := (olderKSat15_population_certificate (populationFin 15 x) false false false).2
  simp only [olderKSat15CostWitness,hp,ite_false] at he
  change (olderKSatQubo 15 3 olderKSat15Weights olderKSat15AuxiliaryTerms 105).eval
    (joinAssignment x (olderKSat15PublishedWitness (populationFin 15 x))) = 0
  rw [older_k_sat_qubo_population]
  exact he

set_option maxRecDepth 8000 in
set_option maxHeartbeats 25000000 in
theorem olderKSat15_coefficient_metrics :
    quboSupportSize olderKSat15Qubo = 171 ∧
    quboCoefficientBound olderKSat15Qubo = 77 ∧
    olderKSat15Qubo.constant = 105 := by
  decide

theorem olderKSat15_auxiliary_count : 3 = (15-1 : Nat).log2 := by
  decide

def olderKSat16Weights : Fin 3 → Int := fun i => if i.val = 0 then 8 else if i.val = 1 then 4 else 2
def olderKSat16AuxiliaryTerms : List (QTerm 3) := [.linear (-92) 0,.linear (-54) 1,.linear (-29) 2,.product 32 0 1,.product 16 0 2,.product 8 1 2]
def olderKSat16AuxiliaryAssignment (s0 s1 s2 : Bool) : Assignment 3 :=
  fun i => if i.val = 0 then s0 else if i.val = 1 then s1 else s2
def olderKSat16PublishedWitness (p : Fin 17) : Assignment 3 := fun i => if i.val = 0 then decide (p.val ∈ [1, 2, 3, 4, 5, 6, 7, 8]) else if i.val = 1 then decide (p.val ∈ [1, 2, 3, 4, 9, 10, 11, 12]) else decide (p.val ∈ [1, 2, 5, 6, 9, 10, 13, 14])
def olderKSat16CostWitness (p : Fin 17) : Assignment 3 :=
  if p.val = 0 then (fun _ => true) else olderKSat16PublishedWitness p
def olderKSat16Qubo : Quadratic 19 := olderKSatQubo 16 3 olderKSat16Weights olderKSat16AuxiliaryTerms 120

theorem olderKSat16_auxiliary_assignment (s : Assignment 3) :
    s = olderKSat16AuxiliaryAssignment (s 0) (s 1) (s 2) := by
  funext i
  have hi : i.val = 0 ∨ i.val = 1 ∨ i.val = 2 := by omega
  rcases hi with h0 | h1 | h2
  · have he : i = 0 := Fin.ext h0
    subst i
    rfl
  · have he : i = 1 := Fin.ext h1
    subst i
    rfl
  · have he : i = 2 := Fin.ext h2
    subst i
    rfl

set_option maxRecDepth 8000 in
set_option maxHeartbeats 8000000 in
theorem olderKSat16_population_certificate :
    ∀ p : Fin 17, ∀ s0 s1 s2 : Bool,
      (if p.val = 0 then (1 : Int) else 0) ≤
        olderKSatPopulationEnergy 16 3 olderKSat16Weights olderKSat16AuxiliaryTerms 120 (p.val : Int)
          (olderKSat16AuxiliaryAssignment s0 s1 s2) ∧
      olderKSatPopulationEnergy 16 3 olderKSat16Weights olderKSat16AuxiliaryTerms 120 (p.val : Int) (olderKSat16CostWitness p) =
        (if p.val = 0 then (1 : Int) else 0) := by
  decide

theorem olderKSat16_realizes_cost :
    RealizesCost
      (fun (x : Assignment 16) (s : Assignment 3) =>
        olderKSat16Qubo.eval (joinAssignment x s))
      (fun x => if disjunction 16 x then 0 else 1) := by
  apply older_k_sat_realizes_cost
  intro p
  refine ⟨?_,?_⟩
  · intro s
    rw [olderKSat16_auxiliary_assignment s]
    exact (olderKSat16_population_certificate p (s 0) (s 1) (s 2)).1
  · exact ⟨olderKSat16CostWitness p,(olderKSat16_population_certificate p false false false).2⟩

theorem olderKSat16_encodes :
    Encodes
      (fun (x : Assignment 16) (s : Assignment 3) =>
        olderKSat16Qubo.eval (joinAssignment x s))
      (fun x => disjunction 16 x = true) := by
  exact unit_cost_encodes _ _ olderKSat16_realizes_cost

theorem olderKSat16_published_witness (x : Assignment 16)
    (hx : disjunction 16 x = true) :
    olderKSat16Qubo.eval (joinAssignment x (olderKSat16PublishedWitness (populationFin 16 x))) = 0 := by
  have hp : (populationFin 16 x).val ≠ 0 := by
    have hi := (population_positive_iff 16 x).mpr hx
    simp [populationFin]
    omega
  have he := (olderKSat16_population_certificate (populationFin 16 x) false false false).2
  simp only [olderKSat16CostWitness,hp,ite_false] at he
  change (olderKSatQubo 16 3 olderKSat16Weights olderKSat16AuxiliaryTerms 120).eval
    (joinAssignment x (olderKSat16PublishedWitness (populationFin 16 x))) = 0
  rw [older_k_sat_qubo_population]
  exact he

set_option maxRecDepth 8000 in
set_option maxHeartbeats 25000000 in
theorem olderKSat16_coefficient_metrics :
    quboSupportSize olderKSat16Qubo = 190 ∧
    quboCoefficientBound olderKSat16Qubo = 92 ∧
    olderKSat16Qubo.constant = 120 := by
  decide

theorem olderKSat16_auxiliary_count : 3 = (16-1 : Nat).log2 := by
  decide

end CryptoQUBO
