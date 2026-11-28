module
public import Mathlib.Algebra.BigOperators.Fin
public import Mathlib.Data.Finset.Image
public import Mathlib.Data.Finset.Range
public import Mathlib.Data.Finset.Sort
public import Mathlib.Data.String.Basic
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.NormNum

@[expose] public section
noncomputable section
set_option Elab.async false
set_option autoImplicit false
set_option maxRecDepth 4096
namespace CryptoQUBO

open scoped BigOperators

def bit (b : Bool) : Int := if b then 1 else 0

abbrev Assignment (n : Nat) := Fin n → Bool

def natBit (b : Bool) : Nat := if b then 1 else 0

def population : (arity : Nat) → Assignment arity → Nat
  | 0, _ => 0
  | arity + 1, x => natBit (x 0) + population arity (fun i => x i.succ)

def binaryValue : (width : Nat) → Assignment width → Nat
  | 0, _ => 0
  | width + 1, x => natBit (x 0) + 2 * binaryValue width (fun i => x i.succ)

theorem power_two_positive (width : Nat) : 0 < 2 ^ width := Nat.two_pow_pos width

theorem binaryValue_bound (width : Nat) (x : Assignment width) :
    binaryValue width x < 2 ^ width := by
  induction width with
  | zero => simp [binaryValue]
  | succ width ih =>
    have ht := ih (fun i => x i.succ)
    cases hb : x 0 <;> simp only [binaryValue, hb, natBit, Bool.false_eq_true,
      ↓reduceIte, Nat.pow_succ] <;> omega

theorem binaryValue_covers (width value : Nat) (hv : value < 2 ^ width) :
    ∃ x : Assignment width, binaryValue width x = value := by
  induction width generalizing value with
  | zero =>
    have h : value = 0 := by simpa using hv
    exact ⟨Fin.elim0, by simp [binaryValue, h]⟩
  | succ width ih =>
    have hq : value / 2 < 2 ^ width := by
      simp only [Nat.pow_succ] at hv
      omega
    obtain ⟨tail, ht⟩ := ih (value / 2) hq
    by_cases hr : value % 2 = 0
    · refine ⟨Fin.cases false tail, ?_⟩
      simp [binaryValue, natBit, ht]
      omega
    · refine ⟨Fin.cases true tail, ?_⟩
      simp [binaryValue, natBit, ht]
      omega

theorem log2_power_bracket (value : Nat) (hv : 0 < value) :
    2 ^ value.log2 ≤ value ∧ value < 2 ^ (value.log2 + 1) :=
  ⟨Nat.log2_self_le (Nat.ne_of_gt hv), Nat.lt_log2_self⟩

theorem power_two_monotone (a b : Nat) (h : a ≤ b) : 2 ^ a ≤ 2 ^ b :=
  Nat.pow_le_pow_right (by decide) h

abbrev registerWidth (cap : Nat) : Nat := if cap = 0 then 0 else cap.log2 + 1

theorem odd_register_minimum_width (n : Nat) (hn : 2 ≤ n) :
    registerWidth ((n-1)/2) = (n-1).log2 := by
  by_cases hc : (n-1)/2 = 0
  · have he : n = 2 := by omega
    subst n
    decide
  · have htwo : 2 ≤ n-1 := by omega
    rw [registerWidth,ite_eq_right hc]
    rw [Nat.log2_def (n-1),ite_eq_left htwo]

theorem manuscript_binary_value_weighted_sum (width : Nat) (s : Assignment width) :
    binaryValue width s=∑ i : Fin width, 2^i.val*natBit (s i) := by
  induction width with
  | zero => simp [binaryValue]
  | succ width ih =>
    simp only [binaryValue,Fin.sum_univ_succ,Fin.val_zero,Fin.val_succ,
      Nat.pow_zero,one_mul]
    rw [ih]
    rw [Finset.mul_sum]
    congr 1
    apply Finset.sum_congr rfl
    intro i _
    simp only [Nat.pow_succ]
    ring

def manuscriptSplitHighest (width : Nat) (s : Assignment (width+1)) :
    Bool × Assignment width :=
  (s ⟨width,by omega⟩,fun i => s ⟨i.val,by omega⟩)

theorem current_pattern_printed_XOR_width (n : Nat) :
    registerWidth ((n-1)/2)=(n-1).log2 := by
  by_cases hn : 2≤n
  · exact odd_register_minimum_width n hn
  · have hh : n=0 ∨ n=1 := by omega
    rcases hh with hh|hh <;> subst n <;> decide

structure PesEmissionCoefficients (n m : Nat) where
  constant : Int
  inputLinear : Int
  inputPair : Int
  inputAuxiliary : Fin m → Int
  auxiliaryLinear : Fin m → Int
  auxiliaryPair : Fin m → Fin m → Int

def pesProducerWidth (n : Nat) : Nat := if n=1 then 0 else (n-1).log2

def pesProducerCap (n : Nat) : Nat := (n-1)/2

theorem current_pes_producer_width_floor_log (n : Nat) :
    pesProducerWidth n=(n-1).log2 := by
  by_cases h : n=1 <;> simp [pesProducerWidth,h]

theorem current_pes_producer_width_register (n : Nat) :
    pesProducerWidth n=registerWidth (pesProducerCap n) := by
  rw [current_pes_producer_width_floor_log,pesProducerCap]
  exact (current_pattern_printed_XOR_width n).symm

theorem current_pes_producer_width_zero (n : Nat) :
    pesProducerWidth n=0 ↔ n≤2 := by
  rw [current_pes_producer_width_register,pesProducerCap]
  by_cases h : (n-1)/2=0
  · simp [registerWidth,h]; omega
  · simp [registerWidth,h]; omega

def coveringSourceBits (m j : Nat) : Assignment m := fun i => Nat.testBit j i.val

theorem covering_source_bits_binary_value (m : Nat) (s : Assignment m) :
    coveringSourceBits m (binaryValue m s) = s := by
  induction m with
  | zero => funext i; exact Fin.elim0 i
  | succ m ih =>
    funext i
    refine Fin.cases ?_ (fun k => ?_) i
    · change Nat.testBit (natBit (s 0)+2*binaryValue m (fun j => s j.succ)) 0 = s 0
      cases s 0 <;> simp [Nat.testBit_zero,natBit]
    · change Nat.testBit (natBit (s 0)+2*binaryValue m (fun j => s j.succ)) (k.val+1) =
        s k.succ
      rw [Nat.testBit_add_one]
      have hquot : (natBit (s 0)+2*binaryValue m (fun j => s j.succ))/2 =
          binaryValue m (fun j => s j.succ) := by
        cases s 0 <;> simp [natBit]
        omega
      rw [hquot]
      exact congrFun (ih (fun j => s j.succ)) k

theorem covering_binary_value_source_bits (m j : Nat) (hj : j < 2^m) :
    binaryValue m (coveringSourceBits m j) = j := by
  obtain ⟨s,hs⟩ := binaryValue_covers m j hj
  rw [← hs,covering_source_bits_binary_value]

def pesCoverPairings (n width : Nat) : Nat := 2*2^width-n

def pesCoverFirstLength (n width : Nat) : Nat := (n-pesCoverPairings n width)/2

def pesCoverCountRows (n width : Nat) : List (List Nat) :=
  (List.range (pesCoverFirstLength n width)).map (fun i=>[i/2]) ++
  (List.range' (pesCoverFirstLength n width) (pesCoverPairings n width)).map
    (fun i=>[i/2,(i+pesCoverPairings n width)/2]) ++
  (List.range' (2*2^width-pesCoverFirstLength n width)
    (2*2^width-(2*2^width-pesCoverFirstLength n width))).map (fun i=>[i/2])

def pesCoverFirstStream (n width : Nat) : List Nat :=
  (List.range (2^width)).map (fun i=>i/2) ++
  (List.range' (2*2^width-(n-2^width)) (n-2^width)).map (fun i=>i/2)

def pesCoverClosedSeed (n width p : Nat) : Nat :=
  if p≤n-2^width then (2*2^width-p)/2 else (n-p)/2

def pesCoverReversedSeed (n width p : Nat) : Nat :=
  ((pesCoverCountRows n width).reverse[p-1]?.getD []).headD 0

def pesCoverSeedSet (n width : Nat) (j : Fin width) : Finset Nat :=
  ((Finset.range (pesCoverCountRows n width).length).filter
    (fun i=>Nat.testBit (((pesCoverCountRows n width).reverse[i]?.getD []).headD 0) j.val)).image (fun i=>i+1)

theorem current_pes_cover_first_length (n width : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    pesCoverFirstLength n width=n-2^width := by
  unfold pesCoverFirstLength pesCoverPairings; omega

theorem current_pes_cover_block_lengths (n width : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    pesCoverFirstLength n width+pesCoverPairings n width=2^width ∧
    2*2^width-(2*2^width-pesCoverFirstLength n width)=pesCoverFirstLength n width := by
  rw [current_pes_cover_first_length n width hlo hhi]
  unfold pesCoverPairings; omega

theorem current_pes_cover_count_rows_length (n width : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    (pesCoverCountRows n width).length=n := by
  obtain ⟨h₁,h₂⟩:=current_pes_cover_block_lengths n width hlo hhi
  have hfirst:=current_pes_cover_first_length n width hlo hhi
  simp only [pesCoverCountRows,List.length_append,List.length_map,List.length_range,List.length_range']
  rw [h₂]; omega

theorem current_pes_cover_first_coordinate_stream (n width : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    (pesCoverCountRows n width).map (fun row=>row.headD 0)=pesCoverFirstStream n width := by
  obtain ⟨h₁,h₂⟩:=current_pes_cover_block_lengths n width hlo hhi
  have hfirst:=current_pes_cover_first_length n width hlo hhi
  simp only [pesCoverCountRows,List.map_append,List.map_map,Function.comp_def,List.headD_cons]
  change (List.range (pesCoverFirstLength n width)).map (fun i=>i/2) ++
    (List.range' (pesCoverFirstLength n width) (pesCoverPairings n width)).map (fun i=>i/2) ++
    (List.range' (2*2^width-pesCoverFirstLength n width)
      (2*2^width-(2*2^width-pesCoverFirstLength n width))).map (fun i=>i/2) = _
  rw [← List.map_append,List.range_eq_range']
  have hjoin : List.range' 0 (pesCoverFirstLength n width) ++
      List.range' (pesCoverFirstLength n width) (pesCoverPairings n width)=
      List.range' 0 (pesCoverFirstLength n width+pesCoverPairings n width) := by
    simpa using (List.range'_append_1 (s:=0) (m:=pesCoverFirstLength n width) (n:=pesCoverPairings n width))
  rw [hjoin,h₁,h₂,hfirst]
  simp [pesCoverFirstStream,List.range_eq_range']

theorem current_pes_cover_first_stream_length (n width : Nat) (hlo : 2^width≤n) :
    (pesCoverFirstStream n width).length=n := by
  simp only [pesCoverFirstStream,List.length_append,List.length_map,List.length_range,List.length_range']
  omega

theorem current_pes_cover_first_stream_lookup (n width i : Nat)
    (hlo : 2^width≤n) (hi : i<n) :
    (pesCoverFirstStream n width)[i]?.getD 0 =
      if i<2^width then i/2 else (2*2^width-(n-2^width)+(i-2^width))/2 := by
  unfold pesCoverFirstStream
  simp only [List.getElem?_append,List.length_map,List.length_range]
  by_cases h : i<2^width
  · simp [h]
  · have htail : i-2^width<n-2^width := by omega
    simp only [h,↓reduceIte,List.getElem?_map]
    rw [List.getElem?_range' (by simpa using htail)]
    simp only [Option.map_some,Option.getD_some]
    simp only [one_mul]

theorem current_pes_cover_map_head_lookup (rows : List (List Nat)) (i : Nat) :
    (rows[i]?.getD []).headD 0=((rows.map (fun row=>row.headD 0))[i]?).getD 0 := by
  rw [List.getElem?_map]
  cases h : rows[i]? <;> simp

theorem current_pes_cover_reversed_seed_exact (n width p : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) (hp : 1≤p) (hpn : p≤n) :
    pesCoverReversedSeed n width p=pesCoverClosedSeed n width p := by
  unfold pesCoverReversedSeed
  rw [current_pes_cover_map_head_lookup,List.map_reverse,current_pes_cover_first_coordinate_stream n width hlo hhi]
  have hlen:=current_pes_cover_first_stream_length n width hlo
  have hi : p-1<(pesCoverFirstStream n width).length := by omega
  rw [List.getElem?_reverse hi]
  have he : (pesCoverFirstStream n width).length-1-(p-1)=n-p := by omega
  rw [he,current_pes_cover_first_stream_lookup n width (n-p) hlo (by omega)]
  unfold pesCoverClosedSeed
  by_cases h : p≤n-2^width
  · have hh : ¬n-p<2^width := by omega
    simp only [h,hh,↓reduceIte]
    congr 1; omega
  · have hh : n-p<2^width := by omega
    simp [h,hh]

theorem current_pes_cover_seed_membership (n width : Nat) (j : Fin width) (p : Nat)
    (hlo : 2^width≤n) (hhi : n≤2*2^width) :
    p∈pesCoverSeedSet n width j ↔
      1≤p ∧ p≤n ∧ Nat.testBit (pesCoverClosedSeed n width p) j.val=true := by
  have hlen:=current_pes_cover_count_rows_length n width hlo hhi
  simp only [pesCoverSeedSet,Finset.mem_image,Finset.mem_filter,Finset.mem_range]
  constructor
  · rintro ⟨i,⟨hi,hbit⟩,he⟩
    have hp : 1≤p := by omega
    have hpn : p≤n := by omega
    refine ⟨hp,hpn,?_⟩
    have hs:=current_pes_cover_reversed_seed_exact n width p hlo hhi hp hpn
    unfold pesCoverReversedSeed at hs
    have heq : p-1=i := by omega
    rw [heq] at hs; rwa [← hs]
  · rintro ⟨hp,hpn,hbit⟩
    refine ⟨p-1,⟨by omega,?_⟩,by omega⟩
    have hs:=current_pes_cover_reversed_seed_exact n width p hlo hhi hp hpn
    unfold pesCoverReversedSeed at hs
    rwa [hs]

theorem current_pes_cover_source_dimension_brackets (n : Nat) (hn : 2≤n) :
    2^(pesProducerWidth n)≤n ∧ n≤2*2^(pesProducerWidth n) := by
  obtain ⟨hl,hu⟩:=log2_power_bracket (n-1) (by omega)
  rw [current_pes_producer_width_floor_log]
  simp only [Nat.pow_succ] at hu
  omega

theorem current_pes_seed_binary_highest_last (k : Nat) (s : Assignment (k+1)) :
    binaryValue (k+1) s =
      binaryValue k (manuscriptSplitHighest k s).2 + 2^k*natBit (s (Fin.last k)) := by
  rw [manuscript_binary_value_weighted_sum,Fin.sum_univ_castSucc]
  rw [manuscript_binary_value_weighted_sum]
  rfl

theorem current_pes_seed_decode_split (k z : Nat) (hz : z<2^(k+1)) :
    binaryValue k (manuscriptSplitHighest k (coveringSourceBits (k+1) z)).2=z%2^k ∧
      (coveringSourceBits (k+1) z (Fin.last k)=true ↔ 2^k≤z) := by
  have he:=current_pes_seed_binary_highest_last k (coveringSourceBits (k+1) z)
  rw [covering_binary_value_source_bits _ _ hz] at he
  have hl:=binaryValue_bound k (manuscriptSplitHighest k (coveringSourceBits (k+1) z)).2
  have hp:=power_two_positive k
  cases hbit : coveringSourceBits (k+1) z (Fin.last k)
  · simp [hbit,natBit] at he
    refine ⟨?_,?_⟩
    · conv_rhs => rw [he,Nat.mod_eq_of_lt hl]
    · simp only [Bool.false_eq_true,false_iff]; omega
  · simp [hbit,natBit] at he
    refine ⟨?_,?_⟩
    · conv_rhs => rw [he,Nat.add_mod_right,Nat.mod_eq_of_lt hl]
    · simp only [true_iff]; omega

def pesCallerAuxName (offset : Int) (i : Nat) : String := "a" ++ toString (offset+(i : Int))

structure PesCallerCountMetadata where
  literals : List (Bool × String)
  tag : Nat
  counts : Finset Nat

def pesNameLengthBound (used : List String) : Nat :=
  used.foldr (fun s n => max s.length n) 0

def pesFreshNameFuel (used : List String) (candidate : String) : Nat → String
  | 0 => candidate
  | fuel+1 => if candidate ∈ used then
      pesFreshNameFuel used (candidate.push '_') fuel else candidate

def pesFreshName (used : List String) (candidate : String) : String :=
  pesFreshNameFuel used candidate (pesNameLengthBound used + 1)

def pesFreshNameBlock (used : List String) : List String → List String
  | [] => []
  | candidate :: rest =>
      let name := pesFreshName used candidate
      name :: pesFreshNameBlock (name :: used) rest

theorem current_pes_fresh_block_length (used candidates : List String) :
    (pesFreshNameBlock used candidates).length = candidates.length := by
  induction candidates generalizing used with
  | nil => rfl
  | cons c cs ih => simp [pesFreshNameBlock, ih]

def pesFreshAuxLabels {m : Nat} (used : List String) (candidates : Fin m → String)
    (j : Fin m) : String :=
  (pesFreshNameBlock used (List.ofFn candidates)).get
    ⟨j.val, by rw [current_pes_fresh_block_length, List.length_ofFn]; exact j.isLt⟩

noncomputable def pesFreshNamedExtend {m : Nat} (used : List String)
    (candidates : Fin m → String) (original : String → Bool) (bits : Assignment m)
    (name : String) : Bool :=
  if h : ∃ j, pesFreshAuxLabels used candidates j = name then bits (Classical.choose h)
  else original name

def pesNamedSparseKey {α : Type} [LinearOrder α] (a b : α) : α × α :=
  if a ≤ b then (a,b) else (b,a)

def pesNamedSparseAdd {α : Type} [LinearOrder α] (store : (α × α) → Option Int)
    (a b : α) (value : Int) : (α × α) → Option Int :=
  let key := pesNamedSparseKey a b
  let total := (store key).getD 0 + value
  Function.update store key (if total = 0 then none else some total)

structure PesNamedSparseState (α : Type) where
  offset : Int
  entries : (α × α) → Option Int

def pesNamedFiniteEnergy {α : Type} {N : Nat} (names : Fin N → α)
    (state : PesNamedSparseState α) (x : α → Bool) : Int :=
  state.offset + ∑ key : Fin N × Fin N,
    (state.entries (names key.1, names key.2)).getD 0 * bit (x (names key.1)) * bit (x (names key.2))

noncomputable def pesSortedPhysicalNames {α : Type} [LinearOrder α] (labels : Finset α) :
    Fin labels.card ↪o α := labels.orderEmbOfFin rfl

noncomputable def pesPhysicalNameIndex {α : Type} [LinearOrder α] (labels : Finset α)
    (name : α) (h : name ∈ labels) : Fin labels.card :=
  (labels.orderIsoOfFin rfl).symm ⟨name,h⟩

def PesNamedEmissionEvent (α : Type) : Type := Sum Int (Int × α × α)

def pesNamedEmissionEventStep {α : Type} [LinearOrder α]
    (state : PesNamedSparseState α) : PesNamedEmissionEvent α → PesNamedSparseState α
  | .inl v => ⟨state.offset+v,state.entries⟩
  | .inr (v,a,b) => ⟨state.offset,pesNamedSparseAdd state.entries a b v⟩

def pesNamedEmissionEventRun {α : Type} [LinearOrder α] (state : PesNamedSparseState α)
    (events : List (PesNamedEmissionEvent α)) : PesNamedSparseState α :=
  events.foldl pesNamedEmissionEventStep state

def pesNamedPositiveInputEvents {α : Type} {n m : Nat} (c : PesEmissionCoefficients n m)
    (inputs : Fin n → α) (aux : Fin m → α) (i : Fin n) : List (PesNamedEmissionEvent α) :=
  [.inr (c.inputLinear,inputs i,inputs i)] ++
  (List.ofFn fun j : Fin n => if i<j then [.inr (c.inputPair,inputs i,inputs j)] else []).flatten ++
  List.ofFn (fun j : Fin m => .inr (c.inputAuxiliary j,inputs i,aux j))

def pesNamedAuxiliaryEvents {α : Type} {n m : Nat} (c : PesEmissionCoefficients n m)
    (aux : Fin m → α) (i : Fin m) : List (PesNamedEmissionEvent α) :=
  [.inr (c.auxiliaryLinear i,aux i,aux i)] ++
  (List.ofFn fun j : Fin m => if i<j then [.inr (c.auxiliaryPair i j,aux i,aux j)] else []).flatten

def pesNamedNegativePairEvents {α : Type} {n m : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → α) (i j : Fin n) : List (PesNamedEmissionEvent α) :=
  if i=j then [] else
    if flags j then
      if i<j then [.inr (-c.inputPair,inputs i,inputs i),.inr (-c.inputPair,inputs j,inputs j),.inl c.inputPair]
      else []
    else [.inr (-2*c.inputPair,inputs i,inputs j),.inr (c.inputPair,inputs j,inputs j)]

def pesNamedNegativeInputEvents {α : Type} {n m : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → α) (aux : Fin m → α)
    (i : Fin n) : List (PesNamedEmissionEvent α) :=
  if flags i then
    [.inr (-2*c.inputLinear,inputs i,inputs i),.inl c.inputLinear] ++
    (List.ofFn (pesNamedNegativePairEvents c flags inputs i)).flatten ++
    (List.ofFn fun j : Fin m =>
      [.inr (-2*c.inputAuxiliary j,inputs i,aux j),.inr (c.inputAuxiliary j,aux j,aux j)]).flatten
  else []

def pesNamedEmissionEvents {α : Type} {n m : Nat} (c : PesEmissionCoefficients n m)
    (flags : Assignment n) (inputs : Fin n → α) (aux : Fin m → α) : List (PesNamedEmissionEvent α) :=
  [.inl c.constant] ++
  (List.ofFn (pesNamedPositiveInputEvents c inputs aux)).flatten ++
  (List.ofFn (pesNamedAuxiliaryEvents c aux)).flatten ++
  (List.ofFn (pesNamedNegativeInputEvents c flags inputs aux)).flatten

def cnfSourceAuxWidth (n : Nat) : Nat := (n-1).log2

theorem current_cnf_producer_width (n : Nat) :
    cnfSourceAuxWidth n=pesProducerWidth n := by
  rw [current_pes_producer_width_floor_log]; rfl

theorem current_cnf_producer_dimension (n : Nat) (hn : 2≤n) :
    2^(cnfSourceAuxWidth n)≤n ∧ n≤2*2^(cnfSourceAuxWidth n) := by
  rw [current_cnf_producer_width]
  exact current_pes_cover_source_dimension_brackets n hn

theorem current_cnf_producer_seed_bound (n width p : Nat)
    (_hl : 2^width≤n) (hu : n≤2*2^width) (hp : 1≤p) (hpn : p≤n) :
    pesCoverClosedSeed n width p<2^width := by
  have hpow:=power_two_positive width
  unfold pesCoverClosedSeed
  split_ifs <;> omega

theorem current_cnf_producer_strict_dimension (n : Nat) (hn : 2≤n) :
    2^(cnfSourceAuxWidth n)<n := by
  have h:= (log2_power_bracket (n-1) (by omega)).1
  change 2^((n-1).log2)<n
  omega

def cnfSeedMaximumCandidate (n width : Nat) (j : Fin width) : Nat :=
  if j.val+1<width then n-2^(j.val+1) else n-2^width

theorem current_cnf_seed_low_candidate (n k : Nat) (j : Fin k)
    (hl : 2^(k+1)<n) :
    let x:=n-2^(j.val+1)
    1≤x ∧ x≤n ∧ pesCoverClosedSeed n (k+1) x=2^j.val := by
  dsimp
  have hm:=power_two_monotone (j.val+1) k (by have h:=j.isLt; omega)
  have hp:=power_two_positive j.val
  simp only [Nat.pow_succ] at hl hm ⊢
  refine ⟨by omega,by omega,?_⟩
  unfold pesCoverClosedSeed
  simp only [Nat.pow_succ]
  have hb : ¬n-2^j.val*2≤n-2^k*2 := by omega
  simp only [hb,↓reduceIte]
  omega

theorem current_cnf_seed_low_singleton (n k : Nat) (j : Fin k)
    (hl : 2^(k+1)<n) (i : Fin (k+1)) :
    coveringSourceBits (k+1) (pesCoverClosedSeed n (k+1) (n-2^(j.val+1))) i=
      if i=j.castSucc then true else false := by
  rw [(current_cnf_seed_low_candidate n k j hl).2.2]
  simp [coveringSourceBits,Nat.testBit_two_pow,Fin.ext_iff,eq_comm]

theorem current_cnf_seed_low_member (n k : Nat) (j : Fin k)
    (hl : 2^(k+1)<n) (hu : n≤2*2^(k+1)) :
    n-2^(j.val+1)∈pesCoverSeedSet n (k+1) j.castSucc := by
  rw [current_pes_cover_seed_membership n (k+1) _ _ (by omega) hu]
  obtain ⟨hx,hxn,_⟩:=current_cnf_seed_low_candidate n k j hl
  exact ⟨hx,hxn,by simpa [coveringSourceBits] using
    current_cnf_seed_low_singleton n k j hl j.castSucc⟩

theorem current_cnf_seed_last_member (n k : Nat)
    (hl : 2^(k+1)<n) (hu : n≤2*2^(k+1)) :
    n-2^(k+1)∈pesCoverSeedSet n (k+1) (Fin.last k) := by
  have hx : 1≤n-2^(k+1) := by omega
  have hxn : n-2^(k+1)≤n := by omega
  rw [current_pes_cover_seed_membership n (k+1) _ _ (by omega) hu]
  refine ⟨hx,hxn,?_⟩
  change coveringSourceBits (k+1) (pesCoverClosedSeed n (k+1) (n-2^(k+1))) (Fin.last k)=true
  rw [(current_pes_seed_decode_split k _
    (current_cnf_producer_seed_bound n (k+1) _ (by omega) hu hx hxn)).2]
  unfold pesCoverClosedSeed
  simp only [le_refl,↓reduceIte,Nat.pow_succ]
  omega

theorem current_cnf_seed_candidate_member (n : Nat) (hn : 2≤n)
    (j : Fin (cnfSourceAuxWidth n)) :
    cnfSeedMaximumCandidate n (cnfSourceAuxWidth n) j∈
      pesCoverSeedSet n (cnfSourceAuxWidth n) j := by
  obtain ⟨_,hu⟩:=current_cnf_producer_dimension n hn
  have hl:=current_cnf_producer_strict_dimension n hn
  generalize hw : cnfSourceAuxWidth n=w at j ⊢
  rw [hw] at hl hu
  cases w with
  | zero => exact Fin.elim0 j
  | succ k =>
    refine Fin.lastCases ?_ (fun i=>?_) j
    · simpa [cnfSeedMaximumCandidate] using current_cnf_seed_last_member n k hl hu
    · have hi : i.val+1<k+1 := by have h:=i.isLt; omega
      simpa [cnfSeedMaximumCandidate,hi] using current_cnf_seed_low_member n k i hl hu

theorem current_cnf_seed_nonempty (n : Nat) (hn : 2≤n)
    (j : Fin (cnfSourceAuxWidth n)) :
    (pesCoverSeedSet n (cnfSourceAuxWidth n) j).Nonempty :=
  ⟨_,current_cnf_seed_candidate_member n hn j⟩

def cnfProducerSelection (n p : Nat) : Assignment (cnfSourceAuxWidth n) :=
  fun i=>decide (p∈pesCoverSeedSet n (cnfSourceAuxWidth n) i)

def cnfProducerRawInputCoefficients (n : Nat) : Int × Int × Int :=
  (-(n : Int)+1,1,(n : Int)*((n : Int)-1)/2)

def cnfProducerRawSubvars (n : Nat) : List Int :=
  (List.range (cnfSourceAuxWidth n-1)).map (fun i=>(2 : Int)*(2^i : Nat)) ++
    if cnfSourceAuxWidth n=0 then [] else [(n : Int)-(2^cnfSourceAuxWidth n : Nat)]

def cnfProducerSubvarAt (n : Nat) (i : Fin (cnfSourceAuxWidth n)) : Int :=
  (cnfProducerRawSubvars n)[i.val]?.getD 0

def cnfProducerBaseAt (n : Nat) (p : Int) : Int :=
  let b:=cnfProducerRawInputCoefficients n
  b.1*p+b.2.1*p*(p-1)/2+b.2.2

def cnfProducerMixedAt (n p : Nat) : Int :=
  ∑ i, ∑ j, if i<j ∧ p∈pesCoverSeedSet n (cnfSourceAuxWidth n) i ∧
    p∈pesCoverSeedSet n (cnfSourceAuxWidth n) j then
      cnfProducerSubvarAt n i*cnfProducerSubvarAt n j else 0

theorem current_cnf_append_positive_width (n : Nat) (i : Fin (cnfSourceAuxWidth n)) :
    3≤n := by
  have hi:=i.isLt
  have hz : cnfSourceAuxWidth n=0 ↔ n≤2 := by
    rw [current_cnf_producer_width,current_pes_producer_width_zero]
  omega

def cnfProducerMaximum (n : Nat) (i : Fin (cnfSourceAuxWidth n)) : Nat :=
  (pesCoverSeedSet n (cnfSourceAuxWidth n) i).max'
    (current_cnf_seed_nonempty n (by have h:=current_cnf_append_positive_width n i; omega) i)

def cnfProducerAppendValue (n : Nat) (state : List Int) (i : Fin (cnfSourceAuxWidth n)) : Int :=
  let x:=cnfProducerMaximum n i;
  -(cnfProducerBaseAt n x+
    (x : Int)*(∑ j, if x∈pesCoverSeedSet n (cnfSourceAuxWidth n) j then cnfProducerSubvarAt n j else 0)+
    (∑ j, if j.val<i.val ∧ x∈pesCoverSeedSet n (cnfSourceAuxWidth n) j then state[j.val]?.getD 0 else 0)+
    cnfProducerMixedAt n x)

def cnfProducerAppendStep (n : Nat) (state : List Int) (i : Nat) : List Int :=
  if hi : i<cnfSourceAuxWidth n then state++[cnfProducerAppendValue n state ⟨i,hi⟩] else state

def cnfProducerRawIsolates (n : Nat) : List Int :=
  (List.range (cnfSourceAuxWidth n)).foldl (cnfProducerAppendStep n) []

def cnfProducerActualCoefficients (n : Nat) : PesEmissionCoefficients n (cnfSourceAuxWidth n) :=
  {constant:=(cnfProducerRawInputCoefficients n).2.2
   inputLinear:=(cnfProducerRawInputCoefficients n).1
   inputPair:=(cnfProducerRawInputCoefficients n).2.1
   inputAuxiliary:=cnfProducerSubvarAt n
   auxiliaryLinear:=fun i=>(cnfProducerRawIsolates n)[i.val]?.getD 0
   auxiliaryPair:=fun i j=>cnfProducerSubvarAt n i*cnfProducerSubvarAt n j}

def cnfMaxSatExactCover (n : Nat) (j : Fin (cnfSourceAuxWidth n)) : Finset Nat :=
  if 1 ∈ pesCoverSeedSet n (cnfSourceAuxWidth n) j then
    insert 0 (pesCoverSeedSet n (cnfSourceAuxWidth n) j)
  else pesCoverSeedSet n (cnfSourceAuxWidth n) j

def cnfMaxSatWeightedEntries (initial emitted : (String × String) → Option Int)
    (weight : Int) (keys : List (String × String)) : (String × String) → Option Int :=
  keys.foldl (fun store key =>
    pesNamedSparseAdd store key.1 key.2 (weight * (emitted key).getD 0)) initial

def cnfMaxSatWeightedMerge (initial emitted : PesNamedSparseState String)
    (weight : Int) (keys : List (String × String)) : PesNamedSparseState String :=
  ⟨initial.offset + weight * emitted.offset,
    cnfMaxSatWeightedEntries initial.entries emitted.entries weight keys⟩

def cnfMaxSatEmptyStore : PesNamedSparseState String := ⟨0,fun _ => none⟩

def cnfMaxSatLocalStore {n : Nat} (flags : Assignment n) (wires : Fin n → String)
    (aux : Fin (cnfSourceAuxWidth n) → String) : PesNamedSparseState String :=
  pesNamedEmissionEventRun cnfMaxSatEmptyStore
    (pesNamedEmissionEvents (cnfProducerActualCoefficients n) flags wires aux)

def cnfMaxSatUnaryEvents (negative : Bool) (wire : String) (weight : Int) :
    List (PesNamedEmissionEvent String) :=
  [.inl (if negative then 0 else weight),
    .inr ((if negative then weight else -weight),wire,wire)]

def cnfMaxSatLongReconstruction {n : Nat} (used : List String)
    (candidates : Fin (cnfSourceAuxWidth n) → String) (flags : Assignment n)
    (wires : Fin n → String) (original : String → Bool) : String → Bool :=
  pesFreshNamedExtend used candidates original
    (cnfProducerSelection n (max 1 (population n (fun i => Bool.xor (original (wires i)) (flags i)))))

def CnfMaxSatPreparedClause (N : Nat) :=
  Σ n : Nat, Assignment n × (Fin n → Fin N) ×
    (Fin (cnfSourceAuxWidth n) → Fin N) × Int × List (String × String)

def cnfMaxSatPreparedKeys {N : Nat} (names : Fin N → String)
    (row : CnfMaxSatPreparedClause N) : Prop :=
  let ⟨n,flags,inputs,aux,_,keys⟩ := row
  2 ≤ n → keys.Nodup ∧
    (∀ key ∈ keys,pesNamedSparseKey key.1 key.2 = key) ∧
    (∀ key,key ∉ keys →
      ((cnfMaxSatLocalStore flags (fun i => names (inputs i))
        (fun j => names (aux j))).entries key).getD 0 = 0)

set_option linter.auxLemma false in
theorem cnfMaxSatPreparedEnergy._proof_2 (n : Nat) (h : n = 1) : 0 < n := by omega

set_option linter.auxLemma false in
def cnfMaxSatPreparedStep {N : Nat} (names : Fin N → String)
    (initial : PesNamedSparseState String) (row : CnfMaxSatPreparedClause N) :
    PesNamedSparseState String :=
  let ⟨n,flags,inputs,aux,weight,keys⟩ := row
  if n = 0 then pesNamedEmissionEventRun initial [.inl weight]
  else if h : n = 1 then
    pesNamedEmissionEventRun initial
      (cnfMaxSatUnaryEvents (flags ⟨0, cnfMaxSatPreparedEnergy._proof_2 n h⟩) (names (inputs ⟨0, cnfMaxSatPreparedEnergy._proof_2 n h⟩)) weight)
  else cnfMaxSatWeightedMerge initial
    (cnfMaxSatLocalStore flags (fun i => names (inputs i)) (fun j => names (aux j))) weight keys

def cnfMaxSatPreparedRun {N : Nat} (names : Fin N → String)
    (rows : List (CnfMaxSatPreparedClause N)) (initial : PesNamedSparseState String) :
    PesNamedSparseState String := rows.foldl (cnfMaxSatPreparedStep names) initial

def pesNamedDictionaryAddKeys (entries : (String × String) → Option Int)
    (keys : List (String × String)) (a b : String) (value : Int) :
    List (String × String) :=
  let key := pesNamedSparseKey a b
  let total := (entries key).getD 0 + value
  if total = 0 then keys.filter (fun other => decide (other ≠ key))
  else if key ∈ keys then keys else keys ++ [key]

def pesNamedDictionaryStep
    (state : PesNamedSparseState String × List (String × String))
    (event : PesNamedEmissionEvent String) :
    PesNamedSparseState String × List (String × String) :=
  (pesNamedEmissionEventStep state.1 event,
    match event with
    | .inl _ => state.2
    | .inr (value,a,b) => pesNamedDictionaryAddKeys state.1.entries state.2 a b value)

def pesNamedDictionaryRun
    (state : PesNamedSparseState String × List (String × String))
    (events : List (PesNamedEmissionEvent String)) :
    PesNamedSparseState String × List (String × String) :=
  events.foldl pesNamedDictionaryStep state

def cnfMaxSatLocalDictionaryKeys {n : Nat} (flags : Assignment n)
    (inputs : Fin n → String) (aux : Fin (cnfSourceAuxWidth n) → String) :
    List (String × String) :=
  (pesNamedDictionaryRun (cnfMaxSatEmptyStore,[])
    (pesNamedEmissionEvents (cnfProducerActualCoefficients n) flags inputs aux)).2

def cnfMaxSatDictionaryPreparedRow {N : Nat} (names : Fin N → String)
    (n : Nat) (flags : Assignment n) (inputs : Fin n → Fin N)
    (aux : Fin (cnfSourceAuxWidth n) → Fin N) (weight : Int) : CnfMaxSatPreparedClause N :=
  ⟨n,flags,inputs,aux,weight,
    cnfMaxSatLocalDictionaryKeys flags (fun i => names (inputs i)) (fun j => names (aux j))⟩

def cnfSignedTruth (row : List Int) (x : Nat → Bool) : Bool :=
  row.any (fun lit => Bool.xor (x lit.natAbs) (decide (lit<0)))

def cnfWeightedViolationCost (rows : List (List Int × Int)) (x : Nat → Bool) : Int :=
  (rows.map (fun row => row.2 * if cnfSignedTruth row.1 x then 0 else 1)).sum

def cnfMaxSatMergeWeight (row : List Int) (weight : Int) :
    List (List Int × Int) → List (List Int × Int)
  | [] => [(row,weight)]
  | (previous,value)::rest =>
    if previous.toFinset=row.toFinset then (previous,value+weight)::rest
    else (previous,value)::cnfMaxSatMergeWeight row weight rest

def cnfMaxSatNormalizeWeighted (rows : List (List Int × Int)) : List (List Int × Int) :=
  rows.foldl (fun accumulated row => cnfMaxSatMergeWeight row.1 row.2 accumulated) []

def cnfMaxSatRawFlags (row : List Int) : Assignment row.length :=
  fun i => decide (row.get i < 0)

def CnfMaxSatFreshRow := Σ n : Nat, Assignment n × (Fin n → String) × Int

def cnfMaxSatFreshCandidates (counter : Int) (n : Nat)
    (j : Fin (cnfSourceAuxWidth n)) : String := pesCallerAuxName counter j.val

def cnfMaxSatFreshAux (cursor : List String × Int) (row : CnfMaxSatFreshRow) :
    Fin (cnfSourceAuxWidth row.1) → String :=
  pesFreshAuxLabels cursor.1 (cnfMaxSatFreshCandidates cursor.2 row.1)

def cnfMaxSatFreshNext (cursor : List String × Int) (row : CnfMaxSatFreshRow) :
    List String × Int :=
  (cursor.1 ++ List.ofFn (cnfMaxSatFreshAux cursor row),
    cursor.2 + (cnfSourceAuxWidth row.1 : Int))

def cnfMaxSatFreshAllocated (cursor : List String × Int) :
    List CnfMaxSatFreshRow → List ((List String × Int) × CnfMaxSatFreshRow)
  | [] => []
  | row :: rest => (cursor,row) :: cnfMaxSatFreshAllocated (cnfMaxSatFreshNext cursor row) rest

def cnfMaxSatFreshWitness (cursor : List String × Int) :
    List CnfMaxSatFreshRow → (String → Bool) → (String → Bool)
  | [], original => original
  | row :: rest, original =>
      cnfMaxSatFreshWitness (cnfMaxSatFreshNext cursor row) rest
        (cnfMaxSatLongReconstruction cursor.1 (cnfMaxSatFreshCandidates cursor.2 row.1)
          row.2.1 row.2.2.1 original)

def cnfMaxSatFreshMetadata (cursor : List String × Int) :
    List CnfMaxSatFreshRow → List (String × PesCallerCountMetadata)
  | [] => []
  | row :: rest =>
      List.ofFn (fun j => (cnfMaxSatFreshAux cursor row j,
        (⟨List.ofFn (fun i => (row.2.1 i,row.2.2.1 i)),1,
          cnfMaxSatExactCover row.1 j⟩ : PesCallerCountMetadata))) ++
      cnfMaxSatFreshMetadata (cnfMaxSatFreshNext cursor row) rest

theorem current_cnf_maxsat_fresh_recorded_rows (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) :
    (cnfMaxSatFreshAllocated cursor rows).map Prod.snd = rows := by
  induction rows generalizing cursor with
  | nil => rfl
  | cons row rest ih => simp [cnfMaxSatFreshAllocated,ih]

def cnfMaxSatPrimaryLookup : List (Nat × String) → Nat → Option String
  | [],_ => none
  | entry::rest,index => if index=entry.1 then some entry.2 else cnfMaxSatPrimaryLookup rest index

theorem current_cnf_maxsat_primary_lookup_values (primary : List (Nat × String))
    (index : Nat) (name : String) (found : cnfMaxSatPrimaryLookup primary index=some name) :
    name ∈ primary.map Prod.snd := by
  induction primary with
  | nil => simp [cnfMaxSatPrimaryLookup] at found
  | cons entry rest ih =>
    by_cases h : index=entry.1
    · simp [cnfMaxSatPrimaryLookup,h] at found
      simp [←found]
    · exact List.mem_cons_of_mem _ (ih (by simpa [cnfMaxSatPrimaryLookup,h] using found))

def cnfMaxSatSourceCursor (primary reserved : List String) (counter : Int) : List String × Int :=
  (reserved++primary,counter)

def CnfMaxSatSourceInputs (primary : List String) (rows : List CnfMaxSatFreshRow) : Prop :=
  ∀ row ∈ rows,∀ i,row.2.2.1 i ∈ primary

theorem current_cnf_maxsat_source_recorded_metadata (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows)
    (j : Fin (cnfSourceAuxWidth record.2.1)) :
    (cnfMaxSatFreshAux record.1 record.2 j,
      (⟨List.ofFn (fun i => (record.2.2.1 i,record.2.2.2.1 i)),1,
        cnfMaxSatExactCover record.2.1 j⟩ : PesCallerCountMetadata)) ∈
      cnfMaxSatFreshMetadata cursor rows := by
  induction rows generalizing cursor with
  | nil => simp [cnfMaxSatFreshAllocated] at member
  | cons row rest ih =>
    rcases List.mem_cons.mp member with rfl | tail
    · exact List.mem_append_left _ (List.mem_ofFn.mpr ⟨j,rfl⟩)
    · exact List.mem_append_right _ (ih (cnfMaxSatFreshNext cursor row) tail)

def cnfMaxSatSourceInventory (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) : Finset String :=
  (primary++((cnfMaxSatFreshMetadata cursor rows).map Prod.fst)).toFinset

def cnfMaxSatSourceNames (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) : Fin (cnfMaxSatSourceInventory primary cursor rows).card ↪o String :=
  pesSortedPhysicalNames (cnfMaxSatSourceInventory primary cursor rows)

theorem current_cnf_maxsat_source_inventory_bounds (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows) :
    (∀ i,record.2.2.2.1 i∈cnfMaxSatSourceInventory primary cursor rows) ∧
    (∀ j,cnfMaxSatFreshAux record.1 record.2 j∈cnfMaxSatSourceInventory primary cursor rows) := by
  have inrows : record.2∈rows := by
    rw [←current_cnf_maxsat_fresh_recorded_rows cursor rows]
    exact List.mem_map.mpr ⟨record,member,rfl⟩
  constructor
  · intro i
    exact List.mem_toFinset.mpr (List.mem_append_left _ (ready record.2 inrows i))
  · intro j
    exact List.mem_toFinset.mpr (List.mem_append_right _ (List.mem_map.mpr
      ⟨_,current_cnf_maxsat_source_recorded_metadata cursor rows record member j,rfl⟩))

def cnfMaxSatSourceInputIndex (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows) (i : Fin record.2.1) :
    Fin (cnfMaxSatSourceInventory primary cursor rows).card :=
  pesPhysicalNameIndex _ (record.2.2.2.1 i)
    ((current_cnf_maxsat_source_inventory_bounds primary cursor rows ready record member).1 i)

def cnfMaxSatSourceAuxIndex (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows) (j : Fin (cnfSourceAuxWidth record.2.1)) :
    Fin (cnfMaxSatSourceInventory primary cursor rows).card :=
  pesPhysicalNameIndex _ (cnfMaxSatFreshAux record.1 record.2 j)
    ((current_cnf_maxsat_source_inventory_bounds primary cursor rows ready record member).2 j)

def cnfMaxSatSourcePacket (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows)
    (record : (List String × Int) × CnfMaxSatFreshRow)
    (member : record∈cnfMaxSatFreshAllocated cursor rows) :
    CnfMaxSatPreparedClause (cnfMaxSatSourceInventory primary cursor rows).card :=
  cnfMaxSatDictionaryPreparedRow (cnfMaxSatSourceNames primary cursor rows) record.2.1 record.2.2.1
    (cnfMaxSatSourceInputIndex primary cursor rows ready record member)
    (cnfMaxSatSourceAuxIndex primary cursor rows ready record member) record.2.2.2.2

def cnfMaxSatSourcePackets (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows) :
    List (CnfMaxSatPreparedClause (cnfMaxSatSourceInventory primary cursor rows).card) :=
  (cnfMaxSatFreshAllocated cursor rows).attach.map
    (fun record => cnfMaxSatSourcePacket primary cursor rows ready record.val record.property)

def cnfMaxSatSourceStore (primary : List String) (cursor : List String × Int)
    (rows : List CnfMaxSatFreshRow) (ready : CnfMaxSatSourceInputs primary rows) :
    PesNamedSparseState String :=
  cnfMaxSatPreparedRun (cnfMaxSatSourceNames primary cursor rows)
    (cnfMaxSatSourcePackets primary cursor rows ready) cnfMaxSatEmptyStore

def CnfMaxSatPrimaryAvailable (primary : List (Nat × String)) (clause : List Int) : Prop :=
  ∀ literal ∈ clause,(cnfMaxSatPrimaryLookup primary literal.natAbs).isSome

def cnfMaxSatLabeledRow (primary : List (Nat × String)) (row : List Int × Int) : CnfMaxSatFreshRow :=
  ⟨row.1.length,cnfMaxSatRawFlags row.1,
    (fun i => (cnfMaxSatPrimaryLookup primary (row.1.get i).natAbs).getD ""),row.2⟩

def cnfMaxSatLabeledRows (primary : List (Nat × String)) (rows : List (List Int × Int)) :
    List CnfMaxSatFreshRow := rows.map (cnfMaxSatLabeledRow primary)

def cnfMaxSatPrimaryValues (primary : List (Nat × String)) (assignment : String → Bool) : Nat → Bool :=
  fun index => assignment ((cnfMaxSatPrimaryLookup primary index).getD "")

theorem current_cnf_maxsat_labeled_inputs (primary : List (Nat × String)) (rows : List (List Int × Int))
    (available : ∀ row ∈ rows,CnfMaxSatPrimaryAvailable primary row.1) :
    CnfMaxSatSourceInputs (primary.map Prod.snd) (cnfMaxSatLabeledRows primary rows) := by
  intro row member i
  obtain ⟨entry,he,rfl⟩ := List.mem_map.mp member
  have found := available entry he (entry.1.get i) (List.get_mem entry.1 i)
  cases hl : cnfMaxSatPrimaryLookup primary (entry.1.get i).natAbs with
  | none => simp [hl] at found
  | some name =>
    change (cnfMaxSatPrimaryLookup primary (entry.1.get i).natAbs).getD "" ∈ _
    rw [hl]
    exact current_cnf_maxsat_primary_lookup_values primary _ name hl

def cnfMaxSatSourceFrozen (clause : List Int) : Finset Int :=
  clause.foldl (fun key literal => insert literal key) ∅

def cnfMaxSatSourceScan (key : Finset Int) :
    List (List Int × Int) → Option (Nat × (List Int × Int))
  | [] => none
  | previous::rest =>
      if cnfMaxSatSourceFrozen previous.1 = key then some (0,previous)
      else (cnfMaxSatSourceScan key rest).map (fun found => (found.1+1,found.2))

def cnfMaxSatSourceMerge (clause : List Int) (weight : Int)
    (result : List (List Int × Int)) : List (List Int × Int) :=
  match cnfMaxSatSourceScan (cnfMaxSatSourceFrozen clause) result with
  | none => result ++ [(clause,weight)]
  | some (index,previous) => result.set index (previous.1,previous.2+weight)

def cnfMaxSatSourceNormalizeLoop :
    List (List Int × Int) → List (List Int × Int) → List (List Int × Int)
  | [],result => result
  | (clause,weight)::rest,result =>
      cnfMaxSatSourceNormalizeLoop rest (cnfMaxSatSourceMerge clause weight result)

def cnfMaxSatSourceNormalize (rows : List (List Int × Int)) : List (List Int × Int) :=
  cnfMaxSatSourceNormalizeLoop rows []

def cnfMaxSatOrderedWeightedEvents (emitted : PesNamedSparseState String)
    (weight : Int) (keys : List (String × String)) : List (PesNamedEmissionEvent String) :=
  keys.map (fun key => .inr (weight * (emitted.entries key).getD 0,key.1,key.2)) ++
    [.inl (weight * emitted.offset)]

set_option linter.auxLemma false in
/-- The canonical singleton-row guard is shared by both recorded indices. -/
theorem cnfMaxSatOrderedRowEvents._proof_2 (n : Nat) (h : n = 1) : 0 < n := by
  omega

set_option linter.auxLemma false in
def cnfMaxSatOrderedRecordedEvents (record : (List String × Int) × CnfMaxSatFreshRow) :
    List (PesNamedEmissionEvent String) :=
  let ⟨n,flags,wires,weight⟩ := record.2
  if n = 0 then [.inl weight]
  else if h : n = 1 then
    cnfMaxSatUnaryEvents (flags ⟨0, cnfMaxSatOrderedRowEvents._proof_2 n h⟩)
      (wires ⟨0, cnfMaxSatOrderedRowEvents._proof_2 n h⟩) weight
  else cnfMaxSatOrderedWeightedEvents
    (cnfMaxSatLocalStore flags wires (cnfMaxSatFreshAux record.1 ⟨n,flags,wires,weight⟩)) weight
    (cnfMaxSatLocalDictionaryKeys flags wires (cnfMaxSatFreshAux record.1 ⟨n,flags,wires,weight⟩))

def cnfMaxSatOrderedCaller : (List String × Int) → List CnfMaxSatFreshRow →
    (PesNamedSparseState String × List (String × String)) →
    List (String × PesCallerCountMetadata) →
    (List String × Int) × (PesNamedSparseState String × List (String × String)) ×
      List (String × PesCallerCountMetadata)
  | cursor,[],initial,metadata => (cursor,initial,metadata)
  | cursor,row::rest,initial,metadata =>
      cnfMaxSatOrderedCaller (cnfMaxSatFreshNext cursor row) rest
        (pesNamedDictionaryRun initial (cnfMaxSatOrderedRecordedEvents (cursor,row)))
        (metadata ++ cnfMaxSatFreshMetadata cursor [row])

def CnfMaxSatOrderedOutput : Type :=
  (((String × String) → Option Int) × List (String × String)) × Int ×
    List (Nat × String) × List (String × PesCallerCountMetadata)

def cnfMaxSatOrderedReturn (primary : List (Nat × String)) (rows : List (List Int × Int))
    (reserved : List String) : CnfMaxSatOrderedOutput :=
  let normalized := cnfMaxSatSourceNormalize rows
  let labeled := cnfMaxSatLabeledRows primary normalized
  let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
  let returned := cnfMaxSatOrderedCaller cursor labeled (cnfMaxSatEmptyStore,[]) []
  ((returned.2.1.1.entries,returned.2.1.2),returned.2.1.1.offset,primary,returned.2.2)

abbrev P01WeightedRowReadiness (primary : List (Nat × String)) (rows : List (List Int × Int)) :=
  ∀ row ∈ rows, 0 ≤ row.2 ∧ CnfMaxSatPrimaryAvailable primary row.1

def P01OrderedNormalizedReady : Prop :=
  ∀ (primary : List (Nat × String)) (rows : List (List Int × Int)) (_ready : P01WeightedRowReadiness primary rows),
    P01WeightedRowReadiness primary (cnfMaxSatNormalizeWeighted rows)

abbrev p01NormalizedRows (primary : List (Nat × String)) (rows : List (List Int × Int)) :=
  cnfMaxSatLabeledRows primary (cnfMaxSatNormalizeWeighted rows)

abbrev p01NormalizedEnergy (primary : List (Nat × String)) (rows : List (List Int × Int))
    (cursor : List String × Int) (store : PesNamedSparseState String) (assignment : String → Bool) :=
  pesNamedFiniteEnergy (cnfMaxSatSourceNames (primary.map Prod.snd) cursor (p01NormalizedRows primary rows)) store assignment

abbrev p01PreparedSourceStore (normalizedReady : P01OrderedNormalizedReady) (primary : List (Nat × String))
    (rows : List (List Int × Int)) (cursor : List String × Int) (ready : P01WeightedRowReadiness primary rows) :=
  cnfMaxSatSourceStore (primary.map Prod.snd) cursor (p01NormalizedRows primary rows)
    (current_cnf_maxsat_labeled_inputs primary _ (fun row hm => (normalizedReady primary rows ready row hm).2))

abbrev p01OrderedReturnedStore (primary : List (Nat × String)) (rows : List (List Int × Int))
    (reserved : List String) : PesNamedSparseState String :=
  let returned := cnfMaxSatOrderedReturn primary rows reserved
  ⟨returned.2.1, returned.1.1⟩

def P01OrderedStoreEquality (normalizedReady : P01OrderedNormalizedReady) : Prop :=
  ∀ primary rows reserved (ready : P01WeightedRowReadiness primary rows),
    p01OrderedReturnedStore primary rows reserved =
      p01PreparedSourceStore normalizedReady primary rows (cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0) ready

def P01RawSourceAttains (normalizedReady : P01OrderedNormalizedReady) : Prop :=
  ∀ primary rows reserved counter (ready : P01WeightedRowReadiness primary rows) assignment,
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved counter
    p01NormalizedEnergy primary rows cursor (p01PreparedSourceStore normalizedReady primary rows cursor ready)
      (cnfMaxSatFreshWitness cursor (p01NormalizedRows primary rows) assignment) =
        cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment)

def P01RawSourceLowerBound (normalizedReady : P01OrderedNormalizedReady) : Prop :=
  ∀ primary rows cursor (ready : P01WeightedRowReadiness primary rows) assignment,
    cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) ≤
      p01NormalizedEnergy primary rows cursor (p01PreparedSourceStore normalizedReady primary rows cursor ready) assignment

theorem current_cnf_maxsat_ordered_return_attains_with (normalizedReady : P01OrderedNormalizedReady)
    (store : P01OrderedStoreEquality normalizedReady) (attains : P01RawSourceAttains normalizedReady)
    (primary : List (Nat × String)) (rows : List (List Int × Int)) (reserved : List String)
    (ready : P01WeightedRowReadiness primary rows) (assignment : String → Bool) :
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    p01NormalizedEnergy primary rows cursor (p01OrderedReturnedStore primary rows reserved)
      (cnfMaxSatFreshWitness cursor (p01NormalizedRows primary rows) assignment) =
        cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) := by
  dsimp only
  rw [store primary rows reserved ready]
  exact attains primary rows reserved 0 ready assignment

theorem current_cnf_maxsat_ordered_return_lower_bound_with (normalizedReady : P01OrderedNormalizedReady)
    (store : P01OrderedStoreEquality normalizedReady) (lower : P01RawSourceLowerBound normalizedReady)
    (primary : List (Nat × String)) (rows : List (List Int × Int)) (reserved : List String)
    (ready : P01WeightedRowReadiness primary rows) (assignment : String → Bool) :
    let cursor := cnfMaxSatSourceCursor (primary.map Prod.snd) reserved 0
    cnfWeightedViolationCost rows (cnfMaxSatPrimaryValues primary assignment) ≤
      p01NormalizedEnergy primary rows cursor (p01OrderedReturnedStore primary rows reserved) assignment := by
  dsimp only
  rw [store primary rows reserved ready]
  exact lower primary rows _ ready assignment

end CryptoQUBO
end
