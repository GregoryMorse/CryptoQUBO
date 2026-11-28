module
public import CryptoQUBO.OlderCoveringScalarCost
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

/- A conservative unit-cost indexed-array implementation of the corrected
covering algorithm. Lists specify array contents and iteration order; `range`
and `finRange` in loop domains denote counter loops, not separately materialized
arrays. Array reads/writes, scalar arithmetic, comparisons and bit operations
cost one. Literal/register names and proof-only Fin/Int coercions cost zero.
Each generic loop iteration reserves twelve administrative operations for
all tests, branches, input reads, output writes and counter/address advances.
Four operations cover initialization and final tests. Flat-map copying charges
six further operations per element, including both its read and write. The fixed
charges below are upper counts, including padding on shorter branches. They do
not assert costs for Lean's linked-list implementation or arbitrary-precision
bit complexity. Every nontrivial loop and all scalar expressions are charged.
-/

def coveringRamMap {α β : Type} (f : α → β × Nat) : List α → List β × Nat
  | [] => ([],4)
  | x::xs =>
      let a := f x
      let rest := coveringRamMap f xs
      (a.1::rest.1,a.2+rest.2+12)

def coveringRamZip {α β γ : Type} (f : α → β → γ × Nat) :
    List α → List β → List γ × Nat
  | x::xs,y::ys =>
      let a := f x y
      let rest := coveringRamZip f xs ys
      (a.1::rest.1,a.2+rest.2+12)
  | _,_ => ([],4)

def coveringRamFilter {α : Type} (f : α → Bool × Nat) : List α → List α × Nat
  | [] => ([],4)
  | x::xs =>
      let a := f x
      let rest := coveringRamFilter f xs
      (if a.1 then x::rest.1 else rest.1,a.2+rest.2+12)

def coveringRamFlatMap {α β : Type} (f : α → List β × Nat) :
    List α → List β × Nat
  | [] => ([],4)
  | x::xs =>
      let a := f x
      let rest := coveringRamFlatMap f xs
      (a.1++rest.1,a.2+rest.2+6*a.1.length+12)

def coveringRamSum : List Int → Int × Nat
  | [] => (0,4)
  | x::xs =>
      let rest := coveringRamSum xs
      (x+rest.1,rest.2+8)

theorem covering_ram_map_spec {α β : Type} (f : α → β × Nat) (xs : List α) :
    (coveringRamMap f xs).1 = xs.map (fun x => (f x).1) ∧
    (coveringRamMap f xs).2 = (xs.map (fun x => (f x).2+12)).sum+4 := by
  induction xs with
  | nil => simp [coveringRamMap]
  | cons x xs ih => simp [coveringRamMap,ih.1,ih.2,Nat.add_assoc,Nat.add_comm,Nat.add_left_comm]

theorem covering_ram_map_bound {α β : Type} (f : α → β × Nat) (xs : List α)
    (c : Nat) (h : ∀ x ∈ xs, (f x).2 ≤ c) :
    (coveringRamMap f xs).2 ≤ (c+12)*xs.length+4 := by
  induction xs with
  | nil => simp [coveringRamMap]
  | cons x xs ih =>
      have a := h x (by simp)
      have b := ih (fun y hy => h y (by simp [hy]))
      simp only [coveringRamMap,List.length_cons]
      nlinarith

theorem covering_ram_zip_spec {α β γ : Type} (f : α → β → γ × Nat)
    (xs : List α) (ys : List β) (c : Nat) (h : ∀ x y, (f x y).2 ≤ c) :
    (coveringRamZip f xs ys).1 = List.zipWith (fun x y => (f x y).1) xs ys ∧
    (coveringRamZip f xs ys).2 ≤ (c+12)*xs.length+4 := by
  induction xs generalizing ys with
  | nil => simp [coveringRamZip]
  | cons x xs ih =>
      cases ys with
      | nil => simp [coveringRamZip]
      | cons y ys =>
          have b := ih ys
          constructor
          · simp [coveringRamZip,b.1]
          · have a := h x y
            simp only [coveringRamZip,List.length_cons]
            nlinarith [b.2]

theorem covering_ram_filter_spec {α : Type} (f : α → Bool × Nat)
    (xs : List α) (c : Nat) (h : ∀ x, (f x).2 ≤ c) :
    (coveringRamFilter f xs).1 = xs.filter (fun x => (f x).1) ∧
    (coveringRamFilter f xs).2 ≤ (c+12)*xs.length+4 := by
  induction xs with
  | nil => simp [coveringRamFilter]
  | cons x xs ih =>
      constructor
      · simp only [coveringRamFilter,List.filter_cons]
        split <;> simp_all
      · have a := h x
        simp only [coveringRamFilter,List.length_cons]
        nlinarith [ih.2]

theorem covering_ram_flat_map_spec {α β : Type} (f : α → List β × Nat)
    (xs : List α) (c l : Nat) (hc : ∀ x, (f x).2 ≤ c)
    (hl : ∀ x, (f x).1.length ≤ l) :
    (coveringRamFlatMap f xs).1 = xs.flatMap (fun x => (f x).1) ∧
    (coveringRamFlatMap f xs).2 ≤ (c+6*l+12)*xs.length+4 := by
  induction xs with
  | nil => simp [coveringRamFlatMap]
  | cons x xs ih =>
      constructor
      · simp [coveringRamFlatMap,ih.1]
      · have a := hc x
        have b := hl x
        simp only [coveringRamFlatMap,List.length_cons]
        nlinarith [ih.2]

theorem covering_ram_sum_spec (xs : List Int) :
    coveringRamSum xs = (xs.sum,8*xs.length+4) := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [coveringRamSum,ih]; omega

-- Width by repeated halving, rather than a free logarithm instruction.
def coveringRamWidth (n : Nat) : Nat × Nat :=
  if h : 2 ≤ n then
    let rest := coveringRamWidth (n/2)
    (rest.1+1,rest.2+6)
  else (0,1)
termination_by n
decreasing_by exact Nat.log2_terminates n h

theorem covering_ram_width_spec (n : Nat) :
    coveringRamWidth n = (n.log2,6*n.log2+1) := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
      rw [coveringRamWidth,Nat.log2_def]
      split
      · rename_i hn
        rw [ih (n/2) (Nat.log2_terminates n hn)]
        simp; omega
      · rfl

-- Descending powers and the next power share a single doubling pass.
def coveringRamPowers : Nat → (List Nat × Nat) × Nat
  | 0 => (([],1),1)
  | s+1 =>
      let rest := coveringRamPowers s
      ((rest.1.2::rest.1.1,2*rest.1.2),rest.2+6)

theorem covering_ram_powers_spec (s : Nat) :
    coveringRamPowers s =
      (((List.range s).reverse.map (fun i => 2^i),2^s),6*s+1) := by
  induction s with
  | zero => rfl
  | succ s ih =>
      simp [coveringRamPowers,ih,List.range_succ,List.reverse_append,Nat.pow_succ,
        Nat.mul_comm]
      omega

def coveringRamWeightRun : Nat → OlderCoveringSourceState → OlderCoveringSourceState × Nat
  | 0,st => (st,1)
  | fuel+1,st =>
      if st.2.2 = 0 then (st,2) else
        let w := st.1.getD st.2.1 0
        let next := if w < st.2.2 then
          (st.1.set st.2.1 (2*w),st.2.1-1,st.2.2-w)
        else (st.1.set st.2.1 (w+st.2.2),st.2.1,0)
        let rest := coveringRamWeightRun fuel next
        (rest.1,rest.2+12)

theorem covering_ram_weight_run_spec (fuel : Nat) (st : OlderCoveringSourceState) :
    (coveringRamWeightRun fuel st).1 = olderCoveringSourceRun fuel st ∧
    (coveringRamWeightRun fuel st).2 ≤ 12*fuel+2 := by
  induction fuel generalizing st with
  | zero => simp [coveringRamWeightRun,olderCoveringSourceRun]
  | succ fuel ih =>
      by_cases h : st.2.2 = 0
      · simp [coveringRamWeightRun,olderCoveringSourceRun,h]
      · have b := ih (olderCoveringSourceStep st)
        have step : olderCoveringSourceStep st =
            (if st.1.getD st.2.1 0 < st.2.2 then
              (st.1.set st.2.1 (2*st.1.getD st.2.1 0),st.2.1-1,st.2.2-st.1.getD st.2.1 0)
            else (st.1.set st.2.1 (st.1.getD st.2.1 0+st.2.2),st.2.1,0)) := by
          simp only [olderCoveringSourceStep,ite_eq_right h]
          split
          · exact ite_eq_left ‹_›
          · exact ite_eq_right ‹_›
        simp only [coveringRamWeightRun,olderCoveringSourceRun,ite_eq_right h,← step]
        exact ⟨b.1,by omega⟩

def coveringRamWeights (n : Nat) : List Nat × Nat :=
  let width := coveringRamWidth (n-1)
  let powers := coveringRamPowers width.1
  let run := coveringRamWeightRun width.1
    (powers.1.1,width.1-1,n-1-powers.1.2)
  (run.1.1,width.2+powers.2+run.2+6)

theorem covering_ram_weights_spec (n : Nat) :
    (coveringRamWeights n).1 = olderCoveringSourceWeights n ∧
    (coveringRamWeights n).2 ≤ 24*(n-1).log2+10 := by
  have h := covering_ram_weight_run_spec (n-1).log2 (olderCoveringSourceInitial n)
  constructor
  · simpa [coveringRamWeights,covering_ram_width_spec,covering_ram_powers_spec,
      olderCoveringSourceInitial,olderCoveringSourceWeights] using congrArg Prod.fst h.1
  · simpa only [coveringRamWeights,covering_ram_width_spec,covering_ram_powers_spec,
      olderCoveringSourceInitial] using (by omega :
      6*(n-1).log2+1+(6*(n-1).log2+1)+
        (coveringRamWeightRun (n-1).log2 (olderCoveringSourceInitial n)).2+6 ≤
          24*(n-1).log2+10)

def coveringRamCountLoop (ws : List Nat) : Nat → List Int → List Int × Nat
  | 0,acc => (acc,1)
  | fuel+1,acc =>
      let rest := coveringRamCountLoop ws fuel
        ((acc.headD 0-(max 1 (ws.getD fuel 0-ws.getD (fuel+1) 0) : Nat))::acc)
      (rest.1,rest.2+12)

theorem covering_ram_count_loop_spec (ws : List Nat) (fuel : Nat) (acc : List Int) :
    coveringRamCountLoop ws fuel acc =
      (olderCoveringSourceCountLoop ws fuel acc,12*fuel+1) := by
  induction fuel generalizing acc with
  | zero => rfl
  | succ fuel ih => simp [coveringRamCountLoop,olderCoveringSourceCountLoop,ih]; omega

def coveringRamCounts (n : Nat) (ws : List Nat) : List Int × Nat :=
  if ws.length = 0 then ([],2) else
    let run := coveringRamCountLoop ws (ws.length-1) [(n : Int)-2]
    (run.1,run.2+5)

theorem covering_ram_counts_spec (n : Nat) (ws : List Nat) :
    (coveringRamCounts n ws).1 = olderCoveringSourceCounts n ws ∧
    (coveringRamCounts n ws).2 ≤ 12*ws.length+6 := by
  unfold coveringRamCounts olderCoveringSourceCounts
  split <;> simp [covering_ram_count_loop_spec]

theorem covering_ram_flat_map_length {α β : Type} (f : α → List β × Nat)
    (xs : List α) (l : Nat) (h : ∀ x, (f x).1.length ≤ l) :
    (coveringRamFlatMap f xs).1.length ≤ l*xs.length := by
  induction xs with
  | nil => simp [coveringRamFlatMap]
  | cons x xs ih =>
      have a := h x
      simp only [coveringRamFlatMap,List.length_append,List.length_cons]
      nlinarith

def coveringRamPairRow (m : Nat) (j : Fin m) : List (Fin m × Fin m) × Nat :=
  let selected := coveringRamFilter (fun k : Fin m => (decide (j.val < k.val),1))
    (List.finRange m)
  let pairs := coveringRamMap (fun k => ((j,k),1)) selected.1
  (pairs.1,selected.2+pairs.2)

theorem covering_ram_pair_row_spec (m : Nat) (j : Fin m) :
    (coveringRamPairRow m j).1 =
      ((List.finRange m).filter (fun k => j.val < k.val)).map (fun k => (j,k)) ∧
    (coveringRamPairRow m j).2 ≤ 26*m+8 ∧
    (coveringRamPairRow m j).1.length ≤ m := by
  have f := covering_ram_filter_spec
    (fun k : Fin m => (decide (j.val < k.val),1)) (List.finRange m) 1 (by intros; rfl)
  have a := covering_ram_map_bound (fun k : Fin m => ((j,k),1))
    (coveringRamFilter (fun k : Fin m => (decide (j.val < k.val),1))
      (List.finRange m)).1 1 (by intros; rfl)
  have l : (coveringRamFilter (fun k : Fin m => (decide (j.val < k.val),1))
      (List.finRange m)).1.length ≤ m := by
    rw [f.1]
    simpa using List.length_filter_le
      (fun k : Fin m => decide (j.val < k.val)) (List.finRange m)
  refine ⟨?_,?_,?_⟩
  · simp only [coveringRamPairRow,(covering_ram_map_spec _ _).1,f.1]
  · simp only [coveringRamPairRow]
    simp only [List.length_finRange] at f
    omega
  · simpa only [coveringRamPairRow,(covering_ram_map_spec _ _).1,List.length_map] using l

def coveringRamPairs (m : Nat) : List (Fin m × Fin m) × Nat :=
  coveringRamFlatMap (coveringRamPairRow m) (List.finRange m)

theorem covering_ram_pairs_spec (m : Nat) :
    (coveringRamPairs m).1 = olderCoveringSourcePairs m ∧
    (coveringRamPairs m).2 ≤ 40*(m+1)^2 ∧
    (coveringRamPairs m).1.length ≤ m*m := by
  have a := covering_ram_flat_map_spec (coveringRamPairRow m) (List.finRange m)
    (26*m+8) m (fun j => (covering_ram_pair_row_spec m j).2.1)
    (fun j => (covering_ram_pair_row_spec m j).2.2)
  refine ⟨?_,?_,?_⟩
  · simpa only [coveringRamPairs,olderCoveringSourcePairs,
      (covering_ram_pair_row_spec m _).1] using a.1
  · simp only [List.length_finRange] at a
    unfold coveringRamPairs
    nlinarith [a.2]
  · simpa [coveringRamPairs] using covering_ram_flat_map_length
      (coveringRamPairRow m) (List.finRange m) m
      (fun j => (covering_ram_pair_row_spec m j).2.2)

def coveringRamB (n : Nat) : List Int × Nat :=
  coveringRamMap (fun e => coveringScalarRun e (fun _ => (n : Int)))
    coveringScalarBProgram

theorem covering_ram_b_spec (n : Nat) :
    coveringRamB n = (olderCoveringSourceB n,47) := by
  rfl

def coveringRamSs (b : List Int) (ws : List Nat) (cs : List Int) : List Int × Nat :=
  coveringRamZip (fun (w : Nat) p => coveringScalarRun coveringScalarLinearProgram
    (coveringScalarLinearEnv b p (w : Int))) ws cs

theorem covering_ram_ss_spec (n : Nat) (ws : List Nat) :
    (coveringRamSs (olderCoveringSourceB n) ws (olderCoveringSourceCounts n ws)).1 =
      olderCoveringSourceSs n ws ∧
    ∀ b cs, (coveringRamSs b ws cs).2 ≤ 30*ws.length+4 := by
  constructor
  · exact (covering_ram_zip_spec
      (fun (w : Nat) p => coveringScalarRun coveringScalarLinearProgram
        (coveringScalarLinearEnv (olderCoveringSourceB n) p (w : Int)))
      ws (olderCoveringSourceCounts n ws) 18 (by intros; rfl)).1
  · intro b cs
    exact (covering_ram_zip_spec
      (fun (w : Nat) p => coveringScalarRun coveringScalarLinearProgram
        (coveringScalarLinearEnv b p (w : Int))) ws cs 18 (by intros; rfl)).2

def coveringRamSm (ws : List Nat) (pairs : List (Fin ws.length × Fin ws.length)) :
    List Int × Nat :=
  coveringRamMap (fun ij => coveringScalarRun coveringScalarPairProgram
    (fun k => if k = 0 then (ws.get ij.1 : Int) else (ws.get ij.2 : Int))) pairs

theorem covering_ram_sm_spec (ws : List Nat) :
    (coveringRamSm ws (olderCoveringSourcePairs ws.length)).1 =
      olderCoveringSourceSm ws ∧
    ∀ pairs, (coveringRamSm ws pairs).2 ≤ 15*pairs.length+4 := by
  constructor
  · exact (covering_ram_map_spec _ _).1
  · intro pairs
    exact covering_ram_map_bound _ pairs 3 (by intros; rfl)

-- The b,C,Ss,Sm arrays and both sparse auxiliary term arrays are built once.
def coveringRamCoefficients (n : Nat) (ws : List Nat) :
    (List Int × List Int × List Int × List Int × List (QTerm ws.length)) × Nat :=
  let b := coveringRamB n
  let cs := coveringRamCounts n ws
  let pairs := coveringRamPairs ws.length
  let ss := coveringRamSs b.1 ws cs.1
  let sm := coveringRamSm ws pairs.1
  let linear := coveringRamMap
    (fun i : Fin ws.length => (QTerm.linear (ss.1.getD i.val 0) i,3))
    (List.finRange ws.length)
  let products := coveringRamZip
    (fun ij c => (QTerm.product c ij.1 ij.2,3)) pairs.1 sm.1
  ((b.1,cs.1,ss.1,sm.1,linear.1++products.1),
    b.2+cs.2+pairs.2+ss.2+sm.2+linear.2+products.2+linear.1.length+1)

theorem covering_ram_coefficients_value (n : Nat) (ws : List Nat) :
    (coveringRamCoefficients n ws).1 =
      (olderCoveringSourceB n,olderCoveringSourceCounts n ws,
        olderCoveringSourceSs n ws,olderCoveringSourceSm ws,olderCoveringSourceAux n ws) := by
  simp only [coveringRamCoefficients,covering_ram_b_spec,
    (covering_ram_counts_spec n ws).1,(covering_ram_pairs_spec ws.length).1,
    (covering_ram_ss_spec n ws).1,(covering_ram_sm_spec ws).1,
    (covering_ram_map_spec _ _).1,
    (covering_ram_zip_spec (fun ij c => (QTerm.product c ij.1 ij.2,3))
      (olderCoveringSourcePairs ws.length) (olderCoveringSourceSm ws) 3 (by intros; rfl)).1]
  simp only [olderCoveringSourceAux,olderCoveringSourceLinearTerms,
    olderCoveringSourcePairTerms,List.finRange,List.map_ofFn,Function.comp_def]

theorem covering_ram_coefficients_bound (n : Nat) (ws : List Nat) :
    (coveringRamCoefficients n ws).2 ≤ 256*(ws.length+1)^2 := by
  have c := (covering_ram_counts_spec n ws).2
  have p := covering_ram_pairs_spec ws.length
  have s := (covering_ram_ss_spec n ws).2 (coveringRamB n).1 (coveringRamCounts n ws).1
  have v := (covering_ram_sm_spec ws).2 (coveringRamPairs ws.length).1
  have l := covering_ram_map_bound
    (fun i : Fin ws.length => (QTerm.linear
      ((coveringRamSs (coveringRamB n).1 ws (coveringRamCounts n ws).1).1.getD i.val 0) i,3))
    (List.finRange ws.length) 3 (by intros; rfl)
  have t := (covering_ram_zip_spec
    (fun ij c => (QTerm.product c ij.1 ij.2,3))
    (coveringRamPairs ws.length).1
    (coveringRamSm ws (coveringRamPairs ws.length).1).1 3 (by intros; rfl)).2
  have ll : (coveringRamMap
    (fun i : Fin ws.length => (QTerm.linear
      ((coveringRamSs (coveringRamB n).1 ws (coveringRamCounts n ws).1).1.getD i.val 0) i,3))
    (List.finRange ws.length)).1.length = ws.length := by
    simp only [(covering_ram_map_spec _ _).1,List.length_map,List.length_finRange]
  simp only [List.length_finRange] at l
  simp only [coveringRamCoefficients,covering_ram_b_spec]
  simp only [covering_ram_b_spec] at s l ll
  rw [ll]
  nlinarith [p.2.1,p.2.2]

theorem covering_ram_source_aux_length (n : Nat) (ws : List Nat) :
    (olderCoveringSourceAux n ws).length ≤ ws.length+ws.length*ws.length := by
  have p := (covering_ram_pairs_spec ws.length).2.2
  rw [(covering_ram_pairs_spec ws.length).1] at p
  simpa [olderCoveringSourceAux,olderCoveringSourceLinearTerms,
    olderCoveringSourcePairTerms,olderCoveringSourceSm] using Nat.add_le_add_left p ws.length

-- Indexed bit extraction is a shift and an AND (two unit operations).
def coveringRamBits (m j : Nat) : Assignment m × Nat :=
  let bits := coveringRamMap (fun i : Fin m => (Nat.testBit j i.val,2)) (List.finRange m)
  ((fun i => bits.1.getD i.val false),bits.2)

theorem covering_ram_bits_spec (m j : Nat) :
    (coveringRamBits m j).1 = coveringSourceBits m j ∧
    (coveringRamBits m j).2 ≤ 14*m+4 := by
  constructor
  · funext i
    simp [coveringRamBits,(covering_ram_map_spec _ _).1,List.finRange,List.map_ofFn,
      List.getD_eq_getElem?_getD,coveringSourceBits]
  · simpa only [coveringRamBits,List.length_finRange] using covering_ram_map_bound (fun i : Fin m => (Nat.testBit j i.val,2))
      (List.finRange m) 2 (by intros; rfl)

def coveringRamWeighted (ws : List Nat) (bits : Assignment ws.length) : Int × Nat :=
  let terms := coveringRamMap
    (fun i : Fin ws.length => ((ws.get i : Int)*bit (bits i),4))
    (List.finRange ws.length)
  let total := coveringRamSum terms.1
  (total.1,terms.2+total.2)

theorem covering_ram_weighted_spec (ws : List Nat) (bits : Assignment ws.length) :
    (coveringRamWeighted ws bits).1 = weightedSum ws.length (fun i => (ws.get i : Int)) bits ∧
    (coveringRamWeighted ws bits).2 ≤ 24*ws.length+8 := by
  have m := covering_ram_map_spec
    (fun i : Fin ws.length => ((ws.get i : Int)*bit (bits i),4)) (List.finRange ws.length)
  have c := covering_ram_map_bound
    (fun i : Fin ws.length => ((ws.get i : Int)*bit (bits i),4))
    (List.finRange ws.length) 4 (by intros; rfl)
  constructor
  · simp only [coveringRamWeighted,covering_ram_sum_spec,m.1]
    simp only [weightedSum,sumFn,List.finRange,List.map_ofFn,Function.comp_def]
  · simp only [coveringRamWeighted,covering_ram_sum_spec,m.1,List.length_map,
      List.length_finRange]
    simp only [List.length_finRange] at c
    omega

def coveringRamTerm {m : Nat} (bits : Assignment m) : QTerm m → Int × Nat
  | .constant c => (c,2)
  | .linear c i => (c*bit (bits i),5)
  | .product c i j => (c*bit (bits i)*bit (bits j),8)

theorem covering_ram_term_spec {m : Nat} (bits : Assignment m) (t : QTerm m) :
    (coveringRamTerm bits t).1 = termEval bits t ∧
    (coveringRamTerm bits t).2 ≤ 8 := by
  cases t <;> simp [coveringRamTerm,termEval]

def coveringRamTerms {m : Nat} (ts : List (QTerm m)) (bits : Assignment m) : Int × Nat :=
  let values := coveringRamMap (coveringRamTerm bits) ts
  let total := coveringRamSum values.1
  (total.1,values.2+total.2)

theorem covering_ram_terms_spec {m : Nat} (ts : List (QTerm m)) (bits : Assignment m) :
    (coveringRamTerms ts bits).1 = termsEval ts bits ∧
    (coveringRamTerms ts bits).2 ≤ 28*ts.length+8 := by
  have a := covering_ram_map_spec (coveringRamTerm bits) ts
  have b := covering_ram_map_bound (coveringRamTerm bits) ts 8
    (fun t _ => (covering_ram_term_spec bits t).2)
  constructor
  · simp [coveringRamTerms,covering_ram_sum_spec,a.1,
      (covering_ram_term_spec bits _).1,termsEval]
  · simp only [coveringRamTerms,covering_ram_sum_spec,a.1,List.length_map]
    omega

def coveringRamMask (ws : List Nat) (aux : List (QTerm ws.length)) (j : Nat) :
    (Int × Int) × Nat :=
  let bits := coveringRamBits ws.length j
  let weighted := coveringRamWeighted ws bits.1
  let auxiliary := coveringRamTerms aux bits.1
  ((weighted.1,auxiliary.1),bits.2+weighted.2+auxiliary.2+3)

theorem covering_ram_mask_spec (n : Nat) (ws : List Nat) (j : Nat) :
    (coveringRamMask ws (olderCoveringSourceAux n ws) j).1 =
      (weightedSum ws.length (fun i => (ws.get i : Int)) (coveringSourceBits ws.length j),
        termsEval (olderCoveringSourceAux n ws) (coveringSourceBits ws.length j)) ∧
    (coveringRamMask ws (olderCoveringSourceAux n ws) j).2 ≤ 128*(ws.length+1)^2 := by
  have b := covering_ram_bits_spec ws.length j
  have w := covering_ram_weighted_spec ws (coveringRamBits ws.length j).1
  have a := covering_ram_terms_spec (olderCoveringSourceAux n ws) (coveringRamBits ws.length j).1
  constructor
  · change ((coveringRamWeighted ws (coveringRamBits ws.length j).1).1,
      (coveringRamTerms (olderCoveringSourceAux n ws) (coveringRamBits ws.length j).1).1) = _
    rw [w.1,a.1,b.1]
  · unfold coveringRamMask
    nlinarith [b.2,w.2,a.2,covering_ram_source_aux_length n ws]

def coveringRamMaskCache (ws : List Nat) (aux : List (QTerm ws.length)) :
    List (Int × Int) × Nat :=
  coveringRamMap (coveringRamMask ws aux) (List.range (2^ws.length))

theorem covering_ram_cache_spec (n : Nat) (ws : List Nat) :
    (coveringRamMaskCache ws (olderCoveringSourceAux n ws)).1 =
      (List.range (2^ws.length)).map (fun j =>
        (weightedSum ws.length (fun i => (ws.get i : Int)) (coveringSourceBits ws.length j),
          termsEval (olderCoveringSourceAux n ws) (coveringSourceBits ws.length j))) ∧
    (coveringRamMaskCache ws (olderCoveringSourceAux n ws)).2 ≤
      144*2^ws.length*(ws.length+1)^2+4 := by
  constructor
  · simp only [coveringRamMaskCache,(covering_ram_map_spec _ _).1,
      (covering_ram_mask_spec n ws _).1]
  · have h := covering_ram_map_bound (coveringRamMask ws (olderCoveringSourceAux n ws))
      (List.range (2^ws.length)) (128*(ws.length+1)^2)
      (fun j _ => (covering_ram_mask_spec n ws j).2)
    simp only [List.length_range] at h
    unfold coveringRamMaskCache
    have pos : 1 ≤ (ws.length+1)^2 := by
      have h : 0 < (ws.length+1)^2 := by positivity
      omega
    nlinarith [Nat.mul_le_mul_left (2^ws.length) pos]

def coveringRamTable (n : Nat) (b : List Int) (cache : List (Int × Int)) :
    List (List Int) × Nat :=
  coveringRamMap (fun i : Nat =>
    let row := coveringRamMap (fun stats =>
      coveringScalarRun coveringScalarCellProgram (coveringScalarCellEnv b (i+1) stats)) cache
    (row.1,row.2+1)) (List.range n)

theorem covering_ram_table_spec (n : Nat) (b : List Int) (cache : List (Int × Int)) :
    (coveringRamTable n b cache).1 =
      (List.range n).map (fun i => cache.map (olderCoveringCachedCell b (i+1))) ∧
    (coveringRamTable n b cache).2 ≤ 32*n*cache.length+17*n+4 := by
  constructor
  · simp only [coveringRamTable,(covering_ram_map_spec _ _).1,
      covering_scalar_cell_source_and_ops]
  · have row (i : Nat) := covering_ram_map_bound
      (fun stats => coveringScalarRun coveringScalarCellProgram
        (coveringScalarCellEnv b (i+1) stats)) cache 20
      (by intros; rw [covering_scalar_cell_source_and_ops])
    have a := covering_ram_map_bound (fun i : Nat =>
      let r := coveringRamMap (fun stats => coveringScalarRun coveringScalarCellProgram
        (coveringScalarCellEnv b (i+1) stats)) cache
      (r.1,r.2+1)) (List.range n) (32*cache.length+5) (by
        intro i _; dsimp; have h := row i; omega)
    simp only [List.length_range] at a
    unfold coveringRamTable
    nlinarith

-- This scanner counts guards, reads, option handling and index arithmetic as
-- well as comparisons. Failure is explicit and cannot manufacture a zero.
def coveringRamZero : List Int → Option Nat × Nat
  | [] => (none,1)
  | x::xs => if x = 0 then (some 0,4) else
      let rest := coveringRamZero xs
      (rest.1.map Nat.succ,rest.2+10)

theorem covering_ram_zero_spec (xs : List Int) :
    (coveringRamZero xs).1 = (olderCoveringFirstZero xs).1 ∧
    (coveringRamZero xs).2 ≤ 10*xs.length+2 := by
  induction xs with
  | nil => simp [coveringRamZero,olderCoveringFirstZero]
  | cons x xs ih =>
      by_cases h : x = 0
      · simp only [coveringRamZero,olderCoveringFirstZero,ite_eq_left h,List.length_cons]
        exact ⟨trivial,by omega⟩
      · constructor
        · simp [coveringRamZero,olderCoveringFirstZero,h,ih.1]
        · simp only [coveringRamZero,ite_eq_right h,List.length_cons]
          omega

def coveringRamChoices (table : List (List Int)) : List Nat × Nat :=
  coveringRamMap (fun row =>
    let z := coveringRamZero row
    (z.1.getD 0,z.2+1)) table

theorem covering_ram_choices_spec (table : List (List Int)) (m : Nat)
    (h : ∀ row ∈ table, row.length ≤ m) :
    (coveringRamChoices table).1 =
      table.map (fun row => (olderCoveringFirstZero row).1.getD 0) ∧
    (coveringRamChoices table).2 ≤ (10*m+15)*table.length+4 := by
  constructor
  · simp only [coveringRamChoices,(covering_ram_map_spec _ _).1,
      (covering_ram_zero_spec _).1]
  · apply covering_ram_map_bound _ _ (10*m+3)
    intro row hr
    have a := (covering_ram_zero_spec row).2
    have b := h row hr
    dsimp
    omega

def coveringRamSet (n k : Nat) (choices : List Nat) : List Nat × Nat :=
  let selected := coveringRamFilter
    (fun i : Fin n => (Nat.testBit (choices.getD i.val 0) k,3)) (List.finRange n)
  let result := coveringRamMap (fun i : Fin n => (i.val+1,1)) selected.1
  (result.1,selected.2+result.2)

theorem covering_ram_set_spec (n k : Nat) (choices : List Nat) :
    (coveringRamSet n k choices).1 =
      ((List.finRange n).filter (fun i =>
        (choices.getD i.val 0 &&& 2^k) ≠ 0)).map (fun i => i.val+1) ∧
    (coveringRamSet n k choices).2 ≤ 28*n+8 := by
  have a := covering_ram_filter_spec
    (fun i : Fin n => (Nat.testBit (choices.getD i.val 0) k,3)) (List.finRange n) 3
    (by intros; rfl)
  have l : (coveringRamFilter
    (fun i : Fin n => (Nat.testBit (choices.getD i.val 0) k,3)) (List.finRange n)).1.length ≤ n := by
    rw [a.1]
    simpa using List.length_filter_le
      (fun i : Fin n => Nat.testBit (choices.getD i.val 0) k) (List.finRange n)
  have b := covering_ram_map_bound (fun i : Fin n => (i.val+1,1))
    (coveringRamFilter (fun i : Fin n => (Nat.testBit (choices.getD i.val 0) k,3))
      (List.finRange n)).1 1 (by intros; rfl)
  constructor
  · simp only [coveringRamSet,(covering_ram_map_spec _ _).1,a.1]
    congr 1
    apply List.filter_congr
    intro i _
    apply Bool.eq_iff_iff.mpr
    simp only [decide_eq_true_eq]
    exact (covering_source_bitmask_iff _ _).symm
  · simp only [coveringRamSet]
    simp only [List.length_finRange] at a
    omega

def coveringRamSets (n s : Nat) (choices : List Nat) : List (List Nat) × Nat :=
  coveringRamMap (fun k => coveringRamSet n k choices) (List.range s)

theorem covering_ram_sets_spec (n s : Nat) (choices : List Nat) :
    (coveringRamSets n s choices).1 = (List.range s).map (fun k =>
      ((List.finRange n).filter (fun i =>
        (choices.getD i.val 0 &&& 2^k) ≠ 0)).map (fun i => i.val+1)) ∧
    (coveringRamSets n s choices).2 ≤ (28*n+20)*s+4 := by
  constructor
  · simp only [coveringRamSets,(covering_ram_map_spec _ _).1,
      (covering_ram_set_spec n _ choices).1]
  · simpa [coveringRamSets] using covering_ram_map_bound
      (fun k => coveringRamSet n k choices) (List.range s) (28*n+8)
      (fun k _ => (covering_ram_set_spec n k choices).2)

-- Result: Sv,b,C,Ss,Sm,Sc,zero indices,covering sets. The internal auxiliary
-- coefficient arrays and both sums are constructed once and then shared.
def coveringRamProgram (n : Nat) :
    (List Nat × List Int × List Int × List Int × List Int ×
      List (List Int) × List Nat × List (List Nat)) × Nat :=
  let ws := coveringRamWeights n
  let coeff := coveringRamCoefficients n ws.1
  let cache := coveringRamMaskCache ws.1 coeff.1.2.2.2.2
  let table := coveringRamTable n coeff.1.1 cache.1
  let choices := coveringRamChoices table.1
  let sets := coveringRamSets n ws.1.length choices.1
  ((ws.1,coeff.1.1,coeff.1.2.1,coeff.1.2.2.1,coeff.1.2.2.2.1,
      table.1,choices.1,sets.1),
    ws.2+coeff.2+cache.2+table.2+choices.2+sets.2+8)

def coveringRamSourceChoices (n : Nat) : List Nat :=
  (olderCoveringSourceCachedSc n).map (fun row => (olderCoveringFirstZero row).1.getD 0)

theorem covering_ram_source_choice_read (n : Nat) (i : Fin n) :
    (coveringRamSourceChoices n).getD i.val 0 = olderCoveringCachedScanChoice n i := by
  unfold coveringRamSourceChoices olderCoveringCachedScanChoice
  simp only [List.getD_eq_getElem?_getD,List.getElem?_map]
  cases (olderCoveringSourceCachedSc n)[i.val]? <;> rfl

theorem covering_ram_program_value (n : Nat) :
    (coveringRamProgram n).1 =
      (olderCoveringSourceWeights n,olderCoveringSourceB n,
        olderCoveringSourceCounts n (olderCoveringSourceWeights n),
        olderCoveringSourceSs n (olderCoveringSourceWeights n),
        olderCoveringSourceSm (olderCoveringSourceWeights n),olderCoveringSourceSc n,
        coveringRamSourceChoices n,
        (List.range (olderCoveringSourceWeights n).length).map (fun k =>
          ((List.finRange n).filter (fun i =>
            (olderCoveringCachedScanChoice n i &&& 2^k) ≠ 0)).map (fun i => i.val+1))) := by
  have cache := (covering_ram_cache_spec n (olderCoveringSourceWeights n)).1
  change (coveringRamMaskCache (olderCoveringSourceWeights n)
    (olderCoveringSourceAux n (olderCoveringSourceWeights n))).1 =
      olderCoveringSourceMaskCache n at cache
  have table := (covering_ram_table_spec n (olderCoveringSourceB n)
    (olderCoveringSourceMaskCache n)).1
  change (coveringRamTable n (olderCoveringSourceB n)
    (olderCoveringSourceMaskCache n)).1 = olderCoveringSourceCachedSc n at table
  unfold coveringRamProgram
  generalize hw : coveringRamWeights n = wr
  rcases wr with ⟨ws,cost⟩
  have weights : ws = olderCoveringSourceWeights n := by
    simpa only [hw] using (covering_ram_weights_spec n).1
  subst ws
  dsimp only
  simp only [covering_ram_coefficients_value,cache,table,
    coveringRamChoices,(covering_ram_map_spec _ _).1,
    (covering_ram_zero_spec _).1]
  change (_,_,_,_,_,olderCoveringSourceCachedSc n,coveringRamSourceChoices n,
    (coveringRamSets n (olderCoveringSourceWeights n).length (coveringRamSourceChoices n)).1) = _
  rw [(covering_ram_sets_spec _ _ _).1,older_covering_cached_entire_table_eq]
  simp only [covering_ram_source_choice_read]

theorem covering_ram_program_total_budget (n : Nat) (hn : 3 ≤ n) :
    (coveringRamProgram n).2 ≤
      16*olderCoveringCachedArithmeticBudget n (olderCoveringSourceWeights n).length := by
  let ws := olderCoveringSourceWeights n
  let s := ws.length
  let cache := coveringRamMaskCache ws (olderCoveringSourceAux n ws)
  let table := coveringRamTable n (olderCoveringSourceB n) cache.1
  let choices := coveringRamChoices table.1
  have width : (n-1).log2 = s := (older_covering_cached_actual_width n hn).1.symm
  have w := (covering_ram_weights_spec n).2
  rw [width] at w
  have c := covering_ram_coefficients_bound n ws
  have ca := (covering_ram_cache_spec n ws).2
  have cl : cache.1.length = 2^s := by
    simp only [cache,(covering_ram_cache_spec n ws).1,List.length_map,List.length_range,s]
  have t := (covering_ram_table_spec n (olderCoveringSourceB n) cache.1).2
  rw [cl] at t
  have tl : table.1.length = n := by
    simp only [table,(covering_ram_table_spec _ _ _).1,List.length_map,List.length_range]
  have rows (row : List Int) (h : row ∈ table.1) : row.length ≤ 2^s := by
    rw [show table.1 = (List.range n).map
      (fun i => cache.1.map (olderCoveringCachedCell (olderCoveringSourceB n) (i+1))) from
        (covering_ram_table_spec _ _ _).1] at h
    obtain ⟨i,_,rfl⟩ := List.mem_map.mp h
    simp only [List.length_map,cl,Nat.le_refl]
  have ch := (covering_ram_choices_spec table.1 (2^s) rows).2
  rw [tl] at ch
  have se := (covering_ram_sets_spec n s choices.1).2
  have cost : (coveringRamProgram n).2 =
      (coveringRamWeights n).2+(coveringRamCoefficients n ws).2+
        cache.2+table.2+choices.2+(coveringRamSets n s choices.1).2+8 := by
    unfold coveringRamProgram
    generalize hw : coveringRamWeights n = wr
    rcases wr with ⟨ww,cost⟩
    have weights : ww = olderCoveringSourceWeights n := by
      simpa only [hw] using (covering_ram_weights_spec n).1
    subst ww
    simp only [covering_ram_coefficients_value,cache,table,choices,s,ws]
  rw [cost]
  change _ ≤ 16*olderCoveringCachedArithmeticBudget n s
  unfold olderCoveringCachedArithmeticBudget
  change (coveringRamCoefficients n ws).2 ≤ 256*(s+1)^2 at c
  change cache.2 ≤ 144*2^s*(s+1)^2+4 at ca
  change table.2 ≤ 32*n*2^s+17*n+4 at t
  change choices.2 ≤ (10*2^s+15)*n+4 at ch
  nlinarith [Nat.zero_le (2^s*s*s),Nat.zero_le (n*2^s),Nat.zero_le (n*s)]

theorem covering_ram_program_runtime (n : Nat) (hn : 3 ≤ n) :
    (coveringRamProgram n).2 ≤ 4608*n*2^(n-1).log2 := by
  have a := covering_ram_program_total_budget n hn
  have b := Nat.mul_le_mul_left 16 (older_covering_cached_actual_budget n hn)
  have width := (older_covering_cached_actual_width n hn).1
  rw [width] at a b
  nlinarith

theorem covering_ram_program_returned_sets (n : Nat)
    (k : Fin (olderCoveringSourceWeights n).length) :
    let sets := (coveringRamProgram n).1.2.2.2.2.2.2.2
    (sets.getD k.val []).Nodup ∧
    (sets.getD k.val []).toFinset =
      olderCoveringSourceSet n (olderCoveringCachedScanChoice n) k := by
  have value := covering_ram_program_value n
  dsimp
  rw [value]
  have read : ((List.range (olderCoveringSourceWeights n).length).map (fun j =>
      ((List.finRange n).filter (fun i =>
        (olderCoveringCachedScanChoice n i &&& 2^j) ≠ 0)).map (fun i => i.val+1))).getD k.val [] =
      olderCoveringSelectedList n (olderCoveringCachedScanChoice n) k := by
    simp [List.getD_eq_getElem?_getD,k.isLt,olderCoveringSelectedList]
  simp only [read]
  exact ⟨older_covering_selected_list_nodup n _ k,older_covering_selected_list_set n _ k⟩

end CryptoQUBO
