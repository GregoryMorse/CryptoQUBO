module
public import CryptoQUBO.OlderCoveringSourceLoop
public import CryptoQUBO.SignedGeneralClause
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/- Actual descending-index/prepend count loop, not a definition by its model. -/
def olderCoveringSourceCountLoop (ws : List Nat) : Nat → List Int → List Int
  | 0, acc => acc
  | fuel+1, acc => olderCoveringSourceCountLoop ws fuel
      ((acc.headD 0 - (max 1 (ws.getD fuel 0 - ws.getD (fuel+1) 0) : Nat)) :: acc)

def olderCoveringSourceCounts (n : Nat) (ws : List Nat) : List Int :=
  if ws.length = 0 then [] else
    olderCoveringSourceCountLoop ws (ws.length-1) [(n : Int)-2]

def olderCoveringSourceB (n : Nat) : List Int :=
  [1-(n : Int), 1, (n : Int)*((n : Int)-1)/2]

def olderCoveringSourceSs (n : Nat) (ws : List Nat) : List Int :=
  List.zipWith (fun (w : Nat) (p : Int) =>
    -((olderCoveringSourceB n).getD 0 0*p +
      (olderCoveringSourceB n).getD 1 0*p*(p-1)/2 +
      (olderCoveringSourceB n).getD 2 0 + p*(w : Int)))
    ws (olderCoveringSourceCounts n ws)

def olderCoveringSourcePairs (m : Nat) : List (Fin m × Fin m) :=
  (List.finRange m).flatMap (fun j =>
    ((List.finRange m).filter (fun k => j.val < k.val)).map (fun k => (j,k)))

def olderCoveringSourceSm (ws : List Nat) : List Int :=
  (olderCoveringSourcePairs ws.length).map
    (fun ij => (ws.get ij.1 : Int)*(ws.get ij.2 : Int))

def olderCoveringSourcePairTerms (m : Nat) (coeffs : List Int) : List (QTerm m) :=
  List.zipWith (fun (ij : Fin m × Fin m) (c : Int) => QTerm.product c ij.1 ij.2)
    (olderCoveringSourcePairs m) coeffs

def olderCoveringSourceLinearTerms (m : Nat) (coeffs : List Int) : List (QTerm m) :=
  List.ofFn (fun i => QTerm.linear (coeffs.getD i.val 0) i)

def olderCoveringSourceAux (n : Nat) (ws : List Nat) : List (QTerm ws.length) :=
  olderCoveringSourceLinearTerms ws.length (olderCoveringSourceSs n ws) ++
    olderCoveringSourcePairTerms ws.length (olderCoveringSourceSm ws)

def olderCoveringSourceQubo (n : Nat) : Quadratic (n+(olderCoveringSourceWeights n).length) :=
  olderKSatQubo n (olderCoveringSourceWeights n).length
    (fun i => ((olderCoveringSourceWeights n).get i : Int))
    (olderCoveringSourceAux n (olderCoveringSourceWeights n))
    ((olderCoveringSourceB n).getD 2 0)

def olderCoveringSourceDiagnostic (n p j : Nat) : Int :=
  let ws := olderCoveringSourceWeights n
  let s := coveringSourceBits ws.length j;
  -((olderCoveringSourceB n).getD 0 0*(p : Int) +
    (olderCoveringSourceB n).getD 1 0*(p : Int)*((p : Int)-1)/2 +
    (olderCoveringSourceB n).getD 2 0 +
    (p : Int)*weightedSum ws.length (fun i => (ws.get i : Int)) s +
    termsEval (olderCoveringSourceAux n ws) s)

def olderCoveringSourceRow (n p : Nat) : List Int :=
  (List.range (2^(olderCoveringSourceWeights n).length)).map
    (olderCoveringSourceDiagnostic n p)

def olderCoveringSourceSc (n : Nat) : List (List Int) :=
  (List.range n).map (fun i => olderCoveringSourceRow n (i+1))

def OlderCoveringSourceSelector (n : Nat) (choose : Fin n → Nat) : Prop :=
  ∀ i, choose i < 2^(olderCoveringSourceWeights n).length ∧
    olderCoveringSourceDiagnostic n (i.val+1) (choose i) = 0

def olderCoveringSourceSet (n : Nat) (choose : Fin n → Nat)
    (k : Fin (olderCoveringSourceWeights n).length) : Finset Nat :=
  ((Finset.univ : Finset (Fin n)).filter
    (fun i => (choose i &&& 2^k.val) ≠ 0)).image (fun i => i.val+1)

def olderCoveringSourceAssignment (n : Nat) (choose : Fin n → Nat)
    (p : Nat) : Assignment (olderCoveringSourceWeights n).length :=
  fun k => decide (p ∈ olderCoveringSourceSet n choose k)

theorem older_covering_source_count_loop_model (pending : List Nat)
    (previous : Nat) (saved : List Nat) (p : Int) (tail : List Int) :
    olderCoveringSourceCountLoop (pending.reverse ++ previous::saved)
      pending.length (p::tail) =
      (coveringNextCounts previous p pending).reverse ++ p::tail := by
  induction pending generalizing previous saved p tail with
  | nil => rfl
  | cons w ws ih =>
    simp only [List.reverse_cons, List.append_assoc, List.singleton_append,
      List.length_cons, olderCoveringSourceCountLoop, List.headD_cons,
      coveringNextCounts, List.reverse_cons]
    have h0 := older_covering_source_get_current ws.reverse (previous::saved) w
    have h1 : (ws.reverse ++ w::previous::saved).getD (ws.length+1) 0 = previous := by
      simp
    simp only [List.length_reverse] at h0
    rw [h0, h1, ih]

theorem older_covering_source_counts_reverse (n : Nat) (ws : List Nat) :
    olderCoveringSourceCounts n ws.reverse = (coveringPrintedCounts (n : Int) ws).reverse := by
  cases ws with
  | nil => simp [olderCoveringSourceCounts, coveringPrintedCounts]
  | cons w ws =>
    simpa [olderCoveringSourceCounts, coveringPrintedCounts] using
      older_covering_source_count_loop_model ws w [] ((n : Int)-2) []

theorem older_covering_source_count_read_bounds (ws : List Nat) (fuel i : Nat)
    (hf : fuel < ws.length) (hi : i < fuel) :
    i < ws.length ∧ i+1 < ws.length := by omega

theorem covering_count_roots_append (n : Int) (ws vs : List Nat) (ps qs : List Int)
    (h : CoveringCountRoots n ws ps) (k : CoveringCountRoots n vs qs) :
    CoveringCountRoots n (ws++vs) (ps++qs) := by
  induction ws generalizing ps with
  | nil => cases ps <;> simp_all [CoveringCountRoots]
  | cons w ws ih =>
    cases ps with
    | nil => simp [CoveringCountRoots] at h
    | cons p ps => exact ⟨h.1, ih ps h.2⟩

theorem covering_count_roots_reverse (n : Int) (ws : List Nat) (ps : List Int)
    (h : CoveringCountRoots n ws ps) : CoveringCountRoots n ws.reverse ps.reverse := by
  induction ws generalizing ps with
  | nil => cases ps <;> simp_all [CoveringCountRoots]
  | cons w ws ih =>
    cases ps with
    | nil => simp [CoveringCountRoots] at h
    | cons p ps =>
      simp only [List.reverse_cons]
      exact covering_count_roots_append n _ _ _ _ (ih ps h.2) ⟨h.1, trivial⟩

theorem older_covering_source_count_roots (n : Nat) (hn : 3 ≤ n) :
    CoveringCountRoots (n : Int) (olderCoveringSourceWeights n)
      (olderCoveringSourceCounts n (olderCoveringSourceWeights n)) := by
  rw [(older_covering_source_loop_contract n hn).2.2.1,
    older_covering_source_counts_reverse]
  exact covering_count_roots_reverse _ _ _ (older_corrected_covering_count_roots n hn)

theorem older_covering_source_ss_contract (n : Nat) (hn : 3 ≤ n) :
    olderCoveringSourceSs n (olderCoveringSourceWeights n) =
      coveringIdealLinears n (olderCoveringSourceWeights n) := by
  simpa [olderCoveringSourceSs, olderCoveringSourceB, coveringComputedLinears] using
    covering_computed_linears_eq_ideal n _ _ (older_covering_source_count_roots n hn)

theorem older_covering_source_pairs_mem (m : Nat) (ij : Fin m × Fin m) :
    ij ∈ olderCoveringSourcePairs m ↔ ij.1.val < ij.2.val := by
  simp only [olderCoveringSourcePairs, List.mem_flatMap, List.mem_map,
    List.mem_filter, List.mem_finRange, true_and, decide_eq_true_eq]
  constructor
  · rintro ⟨a, b, hab, he⟩
    cases he
    exact hab
  · intro h
    exact ⟨ij.1, ij.2, h, Prod.eta ij⟩

theorem older_covering_source_pairs_eval (m : Nat) (w : Fin m → Int) (s : Assignment m) :
    termsEval (olderCoveringSourcePairTerms m
      ((olderCoveringSourcePairs m).map (fun ij => w ij.1*w ij.2))) s =
      weightedPairs m w s := by
  simp only [olderCoveringSourcePairTerms, List.zipWith_map_right,
    List.zipWith_self, termsEval, List.map_map, Function.comp_def, termEval]
  have hfilter : ∀ (i : Fin m) (xs : List (Fin m)),
      ((xs.filter (fun j => i.val < j.val)).map
        (fun j => (w i*w j)*bit (s i)*bit (s j))).sum =
      (xs.map (fun j => if i.val < j.val then w i*w j*bit (s i)*bit (s j) else 0)).sum := by
    intro i xs
    induction xs with
    | nil => rfl
    | cons x xs ih => by_cases h : i.val < x.val <;> simp [h, ih, -Fin.val_fin_lt]
  have hflat : ∀ xs : List (Fin m),
      ((xs.flatMap (fun i => ((List.finRange m).filter
        (fun j => i.val < j.val)).map (fun j => (i,j)))).map
        (fun ij => w ij.1*w ij.2*bit (s ij.1)*bit (s ij.2))).sum =
      (xs.map (fun i => sumFn m (fun j =>
        if i.val < j.val then w i*w j*bit (s i)*bit (s j) else 0))).sum := by
    intro xs
    induction xs with
    | nil => rfl
    | cons i xs ih =>
      simp only [List.flatMap_cons, List.map_append, List.sum_append,
        List.map_cons, List.sum_cons, List.map_map, Function.comp_def]
      rw [hfilter, ih]
      simp only [List.finRange, List.map_ofFn, Function.comp_def, sumFn]
  simpa only [olderCoveringSourcePairs, weightedPairs, sumFn, List.finRange,
    List.map_ofFn, Function.comp_def] using hflat (List.finRange m)

theorem older_covering_source_linear_eval (m : Nat) (coeffs : List Int) (s : Assignment m) :
    termsEval (olderCoveringSourceLinearTerms m coeffs) s =
      sumFn m (fun i => coeffs.getD i.val 0*bit (s i)) := by
  simp [olderCoveringSourceLinearTerms, termsEval, sumFn, List.map_ofFn, Function.comp_def, termEval]

theorem older_covering_source_aux_eval (n : Nat) (hn : 3 ≤ n)
    (s : Assignment (olderCoveringSourceWeights n).length) :
    termsEval (olderCoveringSourceAux n (olderCoveringSourceWeights n)) s =
      termsEval (olderAuxiliaryTerms n (olderCoveringSourceWeights n).length
        (fun i => ((olderCoveringSourceWeights n).get i : Int))) s := by
  rw [olderCoveringSourceAux, termsEval_append, older_covering_source_linear_eval,
    older_covering_source_ss_contract n hn]
  unfold olderCoveringSourceSm
  rw [older_covering_source_pairs_eval _ (fun i => ((olderCoveringSourceWeights n).get i : Int)), olderAuxiliaryTerms, termsEval_append,
    older_auxiliary_linear_eval, weighted_pair_terms_eval]
  congr 1
  apply sumFn_congr
  intro i
  simp [coveringIdealLinears, i.isLt]

theorem older_covering_source_qubo_eval (n : Nat) (hn : 3 ≤ n)
    (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) :
    (olderCoveringSourceQubo n).eval (joinAssignment x s) =
      (coveringListQubo n (olderCoveringSourceWeights n)).eval (joinAssignment x s) := by
  simp only [olderCoveringSourceQubo, coveringListQubo, older_k_sat_qubo_population,
    olderKSatPopulationEnergy, olderCoveringSourceB]
  rw [older_covering_source_aux_eval n hn]
  rfl

theorem older_covering_source_coverage (n v : Nat) (hn : 3 ≤ n) (hv : v ≤ n-1) :
    ∃ t, CoveringSelection (olderCoveringSourceWeights n) t ∧ (v=t ∨ v=t+1) := by
  obtain ⟨t, ht, he⟩ := older_corrected_covering_selection n v hn hv
  refine ⟨t, ?_, he⟩
  rw [(older_covering_source_loop_contract n hn).2.2.1]
  exact (covering_selection_permutation _ _ (List.reverse_perm _) t).mpr ht

theorem older_covering_source_realizes_cost (n : Nat) (hn : 3 ≤ n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
        (olderCoveringSourceQubo n).eval (joinAssignment x s))
      (fun x => if disjunction n x then 0 else 1) := by
  have he := covering_list_realizes_cost n (by omega) (olderCoveringSourceWeights n)
    (older_covering_source_loop_contract n hn).2.2.2.2
    (fun v hv => older_covering_source_coverage n v hn hv)
  simpa only [older_covering_source_qubo_eval n hn] using he

theorem older_covering_source_diagnostic_eq (n p j : Nat) (hn : 3 ≤ n) :
    olderCoveringSourceDiagnostic n p j =
      correctedCoveringDiagnosticEnergy n (olderCoveringSourceWeights n) p j := by
  simp only [olderCoveringSourceDiagnostic, correctedCoveringDiagnosticEnergy,
    olderKSatPopulationEnergy, olderCoveringSourceB, List.getD_cons_zero,
    List.getD_cons_succ, Int.one_mul]
  rw [older_covering_source_aux_eval n hn]
  congr 1
  simp only [weightedSum, Int.mul_add, Int.add_assoc, Int.add_left_comm,
    Int.add_comm, Int.mul_comm]

theorem older_covering_source_sc_order (n : Nat) (i : Fin n) :
    (olderCoveringSourceSc n).length = n ∧
    (olderCoveringSourceSc n).getD i.val [] = olderCoveringSourceRow n (i.val+1) ∧
    (olderCoveringSourceRow n (i.val+1)).length = 2^(olderCoveringSourceWeights n).length := by
  simp [olderCoveringSourceSc, olderCoveringSourceRow, i.isLt]

theorem older_covering_source_row_zero (n p : Nat) (hn : 3 ≤ n) (hp : 0 < p) (hpn : p ≤ n) :
    0 ∈ olderCoveringSourceRow n p := by
  obtain ⟨t, ht, he⟩ := older_covering_source_coverage n (n-p) hn (by omega)
  obtain ⟨s, hs⟩ := (covering_selection_assignment (olderCoveringSourceWeights n) t).mp ht
  have hw : weightedSum (olderCoveringSourceWeights n).length
      (fun i => ((olderCoveringSourceWeights n).get i : Int)) s = (t : Int) := by
    rw [list_weighted_sum_eq_selected, hs]
  have hz := older_population_energy_twice n (olderCoveringSourceWeights n).length
    (fun i => ((olderCoveringSourceWeights n).get i : Int)) (p : Int) s
  rw [hw] at hz
  have hr : adjacentPenalty (p : Int) ((n : Int)-1-(t : Int)) = 0 := by
    apply (adjacentPenalty_zero_iff _ _).mpr
    rcases he with he | he
    · exact Or.inr (by omega)
    · exact Or.inl (by omega)
  rw [hr] at hz
  apply List.mem_map.mpr
  refine ⟨binaryValue (olderCoveringSourceWeights n).length s,
    List.mem_range.mpr (binaryValue_bound _ s), ?_⟩
  rw [older_covering_source_diagnostic_eq n p _ hn]
  simp only [correctedCoveringDiagnosticEnergy, covering_source_bits_binary_value]
  omega

theorem older_covering_source_selector_exists (n : Nat) (hn : 3 ≤ n) :
    ∃ choose : Fin n → Nat, OlderCoveringSourceSelector n choose := by
  have rows : ∀ i : Fin n, ∃ j, j < 2^(olderCoveringSourceWeights n).length ∧
      olderCoveringSourceDiagnostic n (i.val+1) j = 0 := by
    intro i
    have hz := older_covering_source_row_zero n (i.val+1) hn (by omega)
      (by have h := i.isLt; omega)
    obtain ⟨j, hj, he⟩ := List.mem_map.mp hz
    exact ⟨j, List.mem_range.mp hj, he⟩
  classical
  exact ⟨fun i => Classical.choose (rows i), fun i => Classical.choose_spec (rows i)⟩

theorem older_covering_source_width_eq (n : Nat) (hn : 3 ≤ n) :
    (olderCoveringSourceWeights n).length = (olderComputedCoveringWeights n).length := by
  rw [(older_covering_source_loop_contract n hn).2.2.1, List.length_reverse]

theorem older_covering_source_set_model (n : Nat) (hn : 3 ≤ n) (choose : Fin n → Nat)
    (k : Fin (olderCoveringSourceWeights n).length) :
    olderCoveringSourceSet n choose k =
      olderCoveringReturnedSet n choose (Fin.cast (older_covering_source_width_eq n hn) k) := by
  rfl

theorem older_covering_source_set_mem (n : Nat) (hn : 3 ≤ n) (choose : Fin n → Nat)
    (k : Fin (olderCoveringSourceWeights n).length) (p : Nat) :
    (p ∈ olderCoveringSourceSet n choose k ↔
      ∃ i : Fin n, p = i.val+1 ∧ (choose i &&& 2^k.val) ≠ 0) ∧
    (p ∈ olderCoveringSourceSet n choose k → 1 ≤ p ∧ p ≤ n) := by
  rw [older_covering_source_set_model n hn]
  exact ⟨older_covering_returned_set_mem n choose _ p,
    older_covering_returned_set_bounds n choose _ p⟩

theorem older_covering_source_assignment_at (n : Nat) (hn : 3 ≤ n)
    (choose : Fin n → Nat) (i : Fin n) :
    olderCoveringSourceAssignment n choose (i.val+1) =
      coveringSourceBits (olderCoveringSourceWeights n).length (choose i) := by
  funext k
  have h := congrFun (older_covering_returned_assignment_at n choose i)
    (Fin.cast (older_covering_source_width_eq n hn) k)
  exact h

theorem older_covering_source_chosen_zero_iff (n : Nat) (hn : 3 ≤ n)
    (choose : Fin n → Nat) (hc : OlderCoveringSourceSelector n choose) (x : Assignment n) :
    (olderCoveringSourceQubo n).eval
      (joinAssignment x (olderCoveringSourceAssignment n choose (population n x))) = 0 ↔
      disjunction n x = true := by
  have he := older_covering_source_realizes_cost n hn
  constructor
  · intro hz
    have henc := unit_cost_encodes _ _ he
    exact (henc.zero_iff x).mp ⟨_, hz⟩
  · intro hx
    have hp := (population_positive_iff n x).mpr hx
    have hb := population_bound n x
    let i : Fin n := ⟨population n x-1, by omega⟩
    have hi : i.val+1 = population n x := by dsimp [i]; omega
    have hz := (hc i).2
    rw [older_covering_source_diagnostic_eq n _ _ hn] at hz
    unfold correctedCoveringDiagnosticEnergy at hz
    rw [olderCoveringSourceQubo, older_k_sat_qubo_population,
      ← hi, older_covering_source_assignment_at n hn,
      olderKSatPopulationEnergy, older_covering_source_aux_eval n hn]
    have hz0 : olderKSatPopulationEnergy n (olderCoveringSourceWeights n).length
        (fun k => ((olderCoveringSourceWeights n).get k : Int))
        (olderAuxiliaryTerms n (olderCoveringSourceWeights n).length
          (fun k => ((olderCoveringSourceWeights n).get k : Int)))
        ((n : Int)*((n : Int)-1)/2) (i.val+1 : Nat)
        (coveringSourceBits (olderCoveringSourceWeights n).length (choose i)) = 0 := by omega
    simpa [olderCoveringSourceB, olderKSatPopulationEnergy] using hz0

theorem older_covering_source_signed_contract (n : Nat) (hn : 3 ≤ n) (flags : Assignment n) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
        (flipInputQubo n (olderCoveringSourceWeights n).length flags
          (olderCoveringSourceQubo n)).eval (joinAssignment x s))
      (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) ∧
    (∀ m (q : Quadratic (n+m)),
      Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
        (fun x => disjunction n (clauseLiteralAssignment flags x) = true) →
      (olderCoveringSourceWeights n).length ≤ m) ∧
    (∀ choose : Fin n → Nat, OlderCoveringSourceSelector n choose → ∀ x : Assignment n,
      (flipInputQubo n (olderCoveringSourceWeights n).length flags
        (olderCoveringSourceQubo n)).eval
        (joinAssignment x (olderCoveringSourceAssignment n choose
          (population n (clauseLiteralAssignment flags x)))) = 0 ↔
      disjunction n (clauseLiteralAssignment flags x) = true) := by
  refine ⟨flip_input_realizes_cost n _ flags _ _ (older_covering_source_realizes_cost n hn), ?_, ?_⟩
  · intro m q he
    rw [(older_covering_source_loop_contract n hn).2.2.2.1]
    exact signed_disjunction_auxiliary_log_lower_bound n m flags (by omega) q he
  · intro choose hc x
    rw [flip_input_qubo_eval]
    exact older_covering_source_chosen_zero_iff n hn choose hc _

theorem older_covering_source_full_parent (n : Nat) (hn : 3 ≤ n) :
    OlderCoveringSourceSafe (n-1).log2 (olderCoveringSourceInitial n) ∧
    (olderCoveringSourceRun (n-1).log2 (olderCoveringSourceInitial n)).2.2 = 0 ∧
    (olderCoveringSourceWeights n).length = (n-1).log2 ∧
    (olderCoveringSourceWeights n).sum = n-2 ∧
    olderCoveringSourceB n = [1-(n : Int),1,(n : Int)*((n : Int)-1)/2] ∧
    CoveringCountRoots (n : Int) (olderCoveringSourceWeights n)
      (olderCoveringSourceCounts n (olderCoveringSourceWeights n)) ∧
    (olderCoveringSourceCounts n (olderCoveringSourceWeights n)).length = (n-1).log2 ∧
    olderCoveringSourceSs n (olderCoveringSourceWeights n) =
      coveringIdealLinears n (olderCoveringSourceWeights n) ∧
    (∀ i : Fin n, (olderCoveringSourceSc n).length = n ∧
      (olderCoveringSourceSc n).getD i.val [] = olderCoveringSourceRow n (i.val+1) ∧
      (olderCoveringSourceRow n (i.val+1)).length = 2^(n-1).log2 ∧
      0 ∈ olderCoveringSourceRow n (i.val+1)) ∧
    (∃ choose : Fin n → Nat, OlderCoveringSourceSelector n choose) ∧
    (∀ choose : Fin n → Nat, ∀ k : Fin (olderCoveringSourceWeights n).length, ∀ p,
      (p ∈ olderCoveringSourceSet n choose k ↔
        ∃ i : Fin n, p = i.val+1 ∧ (choose i &&& 2^k.val) ≠ 0) ∧
      (p ∈ olderCoveringSourceSet n choose k → 1 ≤ p ∧ p ≤ n)) ∧
    (∀ flags : Assignment n,
      RealizesCost
        (fun (x : Assignment n) (s : Assignment (olderCoveringSourceWeights n).length) =>
          (flipInputQubo n (olderCoveringSourceWeights n).length flags
            (olderCoveringSourceQubo n)).eval (joinAssignment x s))
        (fun x => if disjunction n (clauseLiteralAssignment flags x) then 0 else 1) ∧
      (∀ m (q : Quadratic (n+m)),
        Encodes (fun (x : Assignment n) (s : Assignment m) => q.eval (joinAssignment x s))
          (fun x => disjunction n (clauseLiteralAssignment flags x) = true) →
        (olderCoveringSourceWeights n).length ≤ m) ∧
      (∀ choose : Fin n → Nat, OlderCoveringSourceSelector n choose → ∀ x : Assignment n,
        (flipInputQubo n (olderCoveringSourceWeights n).length flags
          (olderCoveringSourceQubo n)).eval
          (joinAssignment x (olderCoveringSourceAssignment n choose
            (population n (clauseLiteralAssignment flags x)))) = 0 ↔
        disjunction n (clauseLiteralAssignment flags x) = true)) := by
  have hw := older_covering_source_loop_contract n hn
  have hr := older_covering_source_count_roots n hn
  refine ⟨hw.1, hw.2.1, hw.2.2.2.1, hw.2.2.2.2, rfl, hr, ?_,
    older_covering_source_ss_contract n hn, ?_, older_covering_source_selector_exists n hn,
    fun choose k p => older_covering_source_set_mem n hn choose k p,
    fun flags => older_covering_source_signed_contract n hn flags⟩
  · rw [covering_count_roots_length _ _ _ hr, hw.2.2.2.1]
  · intro i
    have ho := older_covering_source_sc_order n i
    refine ⟨ho.1, ho.2.1, ?_, older_covering_source_row_zero n (i.val+1) hn
      (by omega) (by have h := i.isLt; omega)⟩
    rw [ho.2.2, hw.2.2.2.1]

end CryptoQUBO
