module
public import CryptoQUBO.OlderPackedSourceOrder
public import Mathlib.Tactic.Linarith
public import Mathlib.Data.List.ProdSigma
public import Mathlib.Tactic.FinCases
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

def olderSourceSumRows {α β : Type} (a : List α) (b : List β) : List (α ⊕ β) :=
  a.map Sum.inl ++ b.map Sum.inr

theorem older_source_sum_rows_complete {α β : Type} (a : List α) (b : List β)
    (ha : ∀ x,x∈a) (hb : ∀ x,x∈b) (s : α ⊕ β) : s∈olderSourceSumRows a b := by
  cases s <;> simp [olderSourceSumRows,ha,hb]

theorem older_source_sum_rows_nodup {α β : Type} (a : List α) (b : List β)
    (ha : a.Nodup) (hb : b.Nodup) : (olderSourceSumRows a b).Nodup := by
  rw [olderSourceSumRows,List.nodup_append]
  refine ⟨ha.map Sum.inl_injective,hb.map Sum.inr_injective,?_⟩
  intro x hx y hy he
  obtain ⟨u,_,hu⟩ := List.mem_map.mp hx
  obtain ⟨v,_,hv⟩ := List.mem_map.mp hy
  have h := hu.trans (he.trans hv.symm)
  cases h

theorem older_source_sum_rows_length {α β : Type} (a : List α) (b : List β) :
    (olderSourceSumRows a b).length=a.length+b.length := by simp [olderSourceSumRows]

abbrev OlderPackedCoefficientSlot (n m : Nat) :=
  Fin n ⊕ (OlderJointPair n ⊕ ((Fin m × Fin n) ⊕ (Fin m ⊕ (OlderJointPair m ⊕ Unit))))

def olderPackedCoefficientSlots (n m : Nat) : List (OlderPackedCoefficientSlot n m) :=
  olderSourceSumRows (List.finRange n)
    (olderSourceSumRows (olderSourcePairRows n)
      (olderSourceSumRows ((List.finRange m).product (List.finRange n))
        (olderSourceSumRows (List.finRange m)
          (olderSourceSumRows (olderSourcePairRows m) [()]))))

theorem older_packed_coefficient_slots_complete (n m : Nat) (s : OlderPackedCoefficientSlot n m) :
    s∈olderPackedCoefficientSlots n m := by
  apply older_source_sum_rows_complete _ _ (by intro i;simp)
  apply older_source_sum_rows_complete _ _ (older_source_pair_rows_complete n)
  apply older_source_sum_rows_complete _ _ (by intro p;exact List.mem_product.mpr ⟨by simp,by simp⟩)
  apply older_source_sum_rows_complete _ _ (by intro i;simp)
  apply older_source_sum_rows_complete _ _ (older_source_pair_rows_complete m)
  intro u
  cases u
  simp

theorem older_packed_coefficient_slots_nodup (n m : Nat) :
    (olderPackedCoefficientSlots n m).Nodup := by
  apply older_source_sum_rows_nodup _ _ (List.nodup_finRange n)
  apply older_source_sum_rows_nodup _ _ (older_source_pair_rows_nodup n)
  apply older_source_sum_rows_nodup _ _ ((List.nodup_finRange m).product (List.nodup_finRange n))
  apply older_source_sum_rows_nodup _ _ (List.nodup_finRange m)
  apply older_source_sum_rows_nodup _ _ (older_source_pair_rows_nodup m)
  simp

theorem older_packed_coefficient_split_dimension (n m : Nat) :
    n+n.choose 2+m*n+m+m.choose 2+1=olderSynthesisSlotCount (n+m)+1 := by
  have hn := older_synthesis_twice_slot_count n
  have hm := older_synthesis_twice_slot_count m
  have hnm := older_synthesis_twice_slot_count (n+m)
  simp only [olderSynthesisSlotCount] at hn hm hnm ⊢
  nlinarith

theorem older_packed_coefficient_slots_length (n m : Nat) :
    (olderPackedCoefficientSlots n m).length=olderSynthesisSlotCount (n+m)+1 := by
  have hp : ((List.finRange m).product (List.finRange n)).length=m*n := by
    simpa only [SProd.sprod,List.instSProd,List.length_finRange] using List.length_product (List.finRange m) (List.finRange n)
  simp only [olderPackedCoefficientSlots,older_source_sum_rows_length,List.length_finRange,
    older_source_pair_rows_length,hp,List.length_singleton]
  have h := older_packed_coefficient_split_dimension n m
  omega

noncomputable def olderPackedCoefficientEquiv (n m : Nat) :
    Fin (olderPackedCoefficientSlots n m).length ≃ OlderPackedCoefficientSlot n m := by
  classical
  exact olderSourceListEquiv _ (older_packed_coefficient_slots_nodup n m)
    (older_packed_coefficient_slots_complete n m)

def olderPackedCoefficientValue {n m : Nat} (q : Quadratic (n+m)) :
    OlderPackedCoefficientSlot n m → Int
  | .inl i => q.linear (i.castAdd m)
  | .inr (.inl p) => q.pair (p.1.1.castAdd m) (p.1.2.castAdd m)
  | .inr (.inr (.inl ji)) => q.pair (ji.2.castAdd m) (ji.1.natAdd n)
  | .inr (.inr (.inr (.inl j))) => q.linear (j.natAdd n)
  | .inr (.inr (.inr (.inr (.inl p)))) => q.pair (p.1.1.natAdd n) (p.1.2.natAdd n)
  | .inr (.inr (.inr (.inr (.inr _)))) => q.constant

def olderPackedCoefficientList {n m : Nat} (q : Quadratic (n+m)) : List Int :=
  (olderPackedCoefficientSlots n m).map (olderPackedCoefficientValue q)

theorem older_packed_coefficient_literal_list {n m : Nat} (q : Quadratic (n+m)) :
    olderPackedCoefficientList q=
      (List.finRange n).map (fun i=>q.linear (i.castAdd m)) ++
      (olderSourcePairRows n).map (fun p=>q.pair (p.1.1.castAdd m) (p.1.2.castAdd m)) ++
      ((List.finRange m).product (List.finRange n)).map (fun ji=>q.pair (ji.2.castAdd m) (ji.1.natAdd n)) ++
      (List.finRange m).map (fun j=>q.linear (j.natAdd n)) ++
      (olderSourcePairRows m).map (fun p=>q.pair (p.1.1.natAdd n) (p.1.2.natAdd n)) ++
      [q.constant] := by
  simp [olderPackedCoefficientList,olderPackedCoefficientSlots,olderSourceSumRows,
    olderPackedCoefficientValue,Function.comp_def,List.map_append,List.map_map,List.append_assoc]

theorem older_packed_coefficient_list_length {n m : Nat} (q : Quadratic (n+m)) :
    (olderPackedCoefficientList q).length=olderSynthesisSlotCount (n+m)+1 := by
  simp [olderPackedCoefficientList,older_packed_coefficient_slots_length]

noncomputable def olderPackedCoefficientArray {n m : Nat} (q : Quadratic (n+m)) :
    Fin (olderPackedCoefficientSlots n m).length → Int :=
  fun i=>olderPackedCoefficientValue q (olderPackedCoefficientEquiv n m i)

theorem older_packed_coefficient_array_coordinate {n m : Nat} (q : Quadratic (n+m))
    (s : OlderPackedCoefficientSlot n m) :
    olderPackedCoefficientArray q ((olderPackedCoefficientEquiv n m).symm s)=
      olderPackedCoefficientValue q s := by simp [olderPackedCoefficientArray]

theorem older_packed_coefficient_array_get {n m : Nat} (q : Quadratic (n+m))
    (i : Fin (olderPackedCoefficientSlots n m).length) :
    (olderPackedCoefficientList q).get (i.cast (List.length_map _).symm)=
      olderPackedCoefficientArray q i := by
  simp [olderPackedCoefficientList,olderPackedCoefficientArray,olderPackedCoefficientEquiv,
    olderSourceListEquiv]

noncomputable def olderPackedCoefficientDecode {n m : Nat} (v : Fin (olderPackedCoefficientSlots n m).length → Int) :
    OlderPackedCoefficientSlot n m → Int := fun s=>v ((olderPackedCoefficientEquiv n m).symm s)

theorem older_packed_coefficient_decode_encode {n m : Nat} (q : Quadratic (n+m)) :
    olderPackedCoefficientDecode (olderPackedCoefficientArray q)=olderPackedCoefficientValue q := by
  funext s
  exact older_packed_coefficient_array_coordinate q s

theorem older_packed_coefficient_encode_decode {n m : Nat}
    (v : Fin (olderPackedCoefficientSlots n m).length → Int) :
    (fun i=>olderPackedCoefficientDecode v (olderPackedCoefficientEquiv n m i))=v := by
  funext i
  simp [olderPackedCoefficientDecode]

def olderPackedListDot (a b : List Int) : Int := (List.zipWith (·*·) a b).sum

theorem older_packed_list_dot_maps {α : Type} (l : List α) (a b : α → Int) :
    olderPackedListDot (l.map a) (l.map b)=(l.map (fun x=>a x*b x)).sum := by
  induction l with
  | nil => rfl
  | cons x l ih => simp_all [olderPackedListDot]

theorem older_source_sum_map_univ {α : Type} [Fintype α] [DecidableEq α]
    (l : List α) (hl : l.Nodup) (ha : ∀ a,a∈l) (f : α → Int) :
    (l.map f).sum=∑ a,f a := by
  have he := (olderSourceListEquiv l hl ha).sum_comp f
  have hg : l=List.ofFn l.get := (List.ofFn_get l).symm
  rw [hg,List.map_ofFn,List.sum_ofFn]
  exact he

noncomputable def olderPackedQuadraticDecode {n m : Nat}
    (v : Fin (olderPackedCoefficientSlots n m).length → Int) : Quadratic (n+m) where
  constant := olderPackedCoefficientDecode v (.inr (.inr (.inr (.inr (.inr ())))))
  linear := Fin.addCases
    (fun i=>olderPackedCoefficientDecode v (.inl i))
    (fun j=>olderPackedCoefficientDecode v (.inr (.inr (.inr (.inl j)))))
  pair := Fin.addCases
    (fun i=>Fin.addCases
      (fun j=>if h : i<j then olderPackedCoefficientDecode v (.inr (.inl ⟨(i,j),h⟩)) else 0)
      (fun j=>olderPackedCoefficientDecode v (.inr (.inr (.inl (j,i))))))
    (fun i=>Fin.addCases (fun _=>0)
      (fun j=>if h : i<j then olderPackedCoefficientDecode v (.inr (.inr (.inr (.inr (.inl ⟨(i,j),h⟩))))) else 0))

theorem older_packed_decoded_coefficient {n m : Nat}
    (v : Fin (olderPackedCoefficientSlots n m).length → Int) (s : OlderPackedCoefficientSlot n m) :
    olderPackedCoefficientValue (olderPackedQuadraticDecode v) s=olderPackedCoefficientDecode v s := by
  rcases s with i|p|ji|j|p|u
  · simp [olderPackedCoefficientValue,olderPackedQuadraticDecode]
  · simp [olderPackedCoefficientValue,olderPackedQuadraticDecode,p.2]
  · simp [olderPackedCoefficientValue,olderPackedQuadraticDecode]
  · simp [olderPackedCoefficientValue,olderPackedQuadraticDecode]
  · simp [olderPackedCoefficientValue,olderPackedQuadraticDecode,p.2]
  · rfl

theorem older_packed_decoded_array_inverse {n m : Nat}
    (v : Fin (olderPackedCoefficientSlots n m).length → Int) :
    olderPackedCoefficientArray (olderPackedQuadraticDecode v)=v := by
  funext i
  simp [olderPackedCoefficientArray,older_packed_decoded_coefficient,olderPackedCoefficientDecode]

theorem older_packed_decoded_primary_linear {n m : Nat} (q : Quadratic (n+m)) (i : Fin n) :
    (olderPackedQuadraticDecode (olderPackedCoefficientArray q)).linear (i.castAdd m)=q.linear (i.castAdd m) := by
  simp [olderPackedQuadraticDecode,older_packed_coefficient_array_coordinate,olderPackedCoefficientDecode,
    olderPackedCoefficientValue]

theorem older_packed_decoded_auxiliary_linear {n m : Nat} (q : Quadratic (n+m)) (j : Fin m) :
    (olderPackedQuadraticDecode (olderPackedCoefficientArray q)).linear (j.natAdd n)=q.linear (j.natAdd n) := by
  simp [olderPackedQuadraticDecode,older_packed_coefficient_array_coordinate,olderPackedCoefficientDecode,
    olderPackedCoefficientValue]

theorem older_packed_decoded_primary_pair {n m : Nat} (q : Quadratic (n+m)) (i j : Fin n) (h : i<j) :
    (olderPackedQuadraticDecode (olderPackedCoefficientArray q)).pair (i.castAdd m) (j.castAdd m)=
      q.pair (i.castAdd m) (j.castAdd m) := by
  simp [olderPackedQuadraticDecode,h,older_packed_coefficient_array_coordinate,
    olderPackedCoefficientDecode,olderPackedCoefficientValue]

theorem older_packed_decoded_cross_pair {n m : Nat} (q : Quadratic (n+m)) (i : Fin n) (j : Fin m) :
    (olderPackedQuadraticDecode (olderPackedCoefficientArray q)).pair (i.castAdd m) (j.natAdd n)=
      q.pair (i.castAdd m) (j.natAdd n) := by
  simp [olderPackedQuadraticDecode,older_packed_coefficient_array_coordinate,
    olderPackedCoefficientDecode,olderPackedCoefficientValue]

theorem older_packed_decoded_auxiliary_pair {n m : Nat} (q : Quadratic (n+m)) (i j : Fin m) (h : i<j) :
    (olderPackedQuadraticDecode (olderPackedCoefficientArray q)).pair (i.natAdd n) (j.natAdd n)=
      q.pair (i.natAdd n) (j.natAdd n) := by
  simp [olderPackedQuadraticDecode,h,older_packed_coefficient_array_coordinate,
    olderPackedCoefficientDecode,olderPackedCoefficientValue]

theorem older_packed_decoded_constant {n m : Nat} (q : Quadratic (n+m)) :
    (olderPackedQuadraticDecode (olderPackedCoefficientArray q)).constant=q.constant := by
  simp [olderPackedQuadraticDecode,older_packed_coefficient_array_coordinate,
    olderPackedCoefficientDecode,olderPackedCoefficientValue]

theorem older_packed_decoded_energy_inverse {n m : Nat} (q : Quadratic (n+m))
    (x : Assignment n) (s : Assignment m) :
    (olderPackedQuadraticDecode (olderPackedCoefficientArray q)).eval (olderSynthesisJoin x s)=
      q.eval (olderSynthesisJoin x s) := by
  rw [← older_synthesis_feature_dot_eval,← older_synthesis_feature_dot_eval]
  unfold olderSynthesisFeatureDot
  simp only [older_packed_decoded_primary_linear,older_packed_decoded_auxiliary_linear,
    older_packed_decoded_cross_pair,older_packed_decoded_constant]
  have hp : ∀ i j : Fin n,
      (if i<j then (olderPackedQuadraticDecode (olderPackedCoefficientArray q)).pair
        (i.castAdd m) (j.castAdd m)*bit (x i)*bit (x j) else 0)=
      (if i<j then q.pair (i.castAdd m) (j.castAdd m)*bit (x i)*bit (x j) else 0) := by
    intro i j
    by_cases h : i<j <;> simp [h,older_packed_decoded_primary_pair]
  have ha : ∀ i j : Fin m,
      (if i<j then (olderPackedQuadraticDecode (olderPackedCoefficientArray q)).pair
        (i.natAdd n) (j.natAdd n)*bit (s i)*bit (s j) else 0)=
      (if i<j then q.pair (i.natAdd n) (j.natAdd n)*bit (s i)*bit (s j) else 0) := by
    intro i j
    by_cases h : i<j <;> simp [h,older_packed_decoded_auxiliary_pair]
  simp only [hp,ha]

def olderPackedCoefficientFeature {n m : Nat} (x : Assignment n) (s : Assignment m) :
    OlderPackedCoefficientSlot n m → Int
  | .inl i => bit (x i)
  | .inr (.inl p) => bit (x p.1.1)*bit (x p.1.2)
  | .inr (.inr (.inl ji)) => bit (x ji.2)*bit (s ji.1)
  | .inr (.inr (.inr (.inl j))) => bit (s j)
  | .inr (.inr (.inr (.inr (.inl p)))) => bit (s p.1.1)*bit (s p.1.2)
  | .inr (.inr (.inr (.inr (.inr _)))) => 1

theorem older_packed_pair_sum_upper (m : Nat) (f : Fin m → Fin m → Int) :
    (∑ p : OlderJointPair m,f p.1.1 p.1.2)=∑ i : Fin m,∑ j : Fin m,if i<j then f i j else 0 := by
  rw [← Finset.sum_subtype (Finset.univ.filter (fun p : Fin m × Fin m=>p.1<p.2)) (by simp)
    (fun p : Fin m × Fin m=>f p.1 p.2)]
  simp [Finset.sum_filter,Fintype.sum_prod_type]

theorem older_packed_coefficient_feature_dot {n m : Nat} (q : Quadratic (n+m))
    (x : Assignment n) (s : Assignment m) :
    olderPackedListDot (olderPackedCoefficientList q)
      ((olderPackedCoefficientSlots n m).map (olderPackedCoefficientFeature x s))=
      q.eval (olderSynthesisJoin x s) := by
  classical
  rw [olderPackedCoefficientList,older_packed_list_dot_maps,
    older_source_sum_map_univ _ (older_packed_coefficient_slots_nodup n m) (older_packed_coefficient_slots_complete n m)]
  simp only [Fintype.sum_sum_type,olderPackedCoefficientValue,olderPackedCoefficientFeature,
    Fintype.sum_prod_type,Fintype.sum_unique,mul_one]
  rw [older_packed_pair_sum_upper n (fun i j=>q.pair (i.castAdd m) (j.castAdd m)*(bit (x i)*bit (x j))),
    older_packed_pair_sum_upper m (fun i j=>q.pair (i.natAdd n) (j.natAdd n)*(bit (s i)*bit (s j)))]
  simp only [← mul_assoc]
  rw [Finset.sum_comm (f:=fun j : Fin m=>fun i : Fin n=>q.pair (i.castAdd m) (j.natAdd n)*bit (x i)*bit (s j))]
  rw [← older_synthesis_feature_dot_eval]
  unfold olderSynthesisFeatureDot
  ring

def olderPackedArrayDot {N : Nat} (r v : Fin N → Int) : Int := ∑ i,r i*v i

def olderPackedBasis {N : Nat} (k : Fin N) : Fin N → Int := fun i=>if i=k then 1 else 0

theorem older_packed_array_dot_basis {N : Nat} (k : Fin N) (v : Fin N → Int) :
    olderPackedArrayDot (olderPackedBasis k) v=v k := by
  simp [olderPackedArrayDot,olderPackedBasis]

theorem older_packed_array_dot_add {N : Nat} (a b v : Fin N → Int) :
    olderPackedArrayDot (fun i=>a i+b i) v=olderPackedArrayDot a v+olderPackedArrayDot b v := by
  simp [olderPackedArrayDot,add_mul,Finset.sum_add_distrib]

theorem older_packed_array_dot_scale {N : Nat} (c : Int) (a v : Fin N → Int) :
    olderPackedArrayDot (fun i=>c*a i) v=c*olderPackedArrayDot a v := by
  simp only [olderPackedArrayDot,mul_assoc,Finset.mul_sum]

theorem older_packed_array_dot_list {N : Nat} (r v : Fin N → Int) :
    olderPackedListDot (List.ofFn r) (List.ofFn v)=olderPackedArrayDot r v := by
  rw [List.ofFn_eq_map,List.ofFn_eq_map,older_packed_list_dot_maps,← List.ofFn_eq_map,List.sum_ofFn]
  rfl

def olderPackedFortetRow {N : Nat} (x y z : Fin N) : Fin 3 → Fin N → Int
  | 0 => fun i=> -olderPackedBasis x i+olderPackedBasis z i
  | 1 => fun i=> -olderPackedBasis y i+olderPackedBasis z i
  | 2 => fun i=> olderPackedBasis x i+olderPackedBasis y i-olderPackedBasis z i

def olderPackedMcCormickRow {N : Nat} (C : Int) (c s z : Fin N) : Fin 4 → Fin N → Int
  | 0 => fun i=> -C*olderPackedBasis s i-olderPackedBasis z i
  | 1 => fun i=> olderPackedBasis c i+C*olderPackedBasis s i-olderPackedBasis z i
  | 2 => fun i=> -C*olderPackedBasis s i+olderPackedBasis z i
  | 3 => fun i=> -olderPackedBasis c i+C*olderPackedBasis s i+olderPackedBasis z i

theorem older_packed_fortet_row_dot {N : Nat} (x y z : Fin N) (v : Fin N → Int) (r : Fin 3) :
    olderPackedArrayDot (olderPackedFortetRow x y z r) v=
      (![v z-v x,v z-v y,v x+v y-v z] : Fin 3 → Int) r := by
  fin_cases r <;> simp [olderPackedFortetRow,olderPackedArrayDot,sub_mul,add_mul,
    Finset.sum_add_distrib,Finset.sum_sub_distrib,olderPackedBasis]
  all_goals ring

theorem older_packed_mccormick_row_dot {N : Nat} (C : Int) (c s z : Fin N)
    (v : Fin N → Int) (r : Fin 4) :
    olderPackedArrayDot (olderPackedMcCormickRow C c s z r) v=
      (![-v z-C*v s,-v z+C*v s+v c,v z-C*v s,v z+C*v s-v c] : Fin 4 → Int) r := by
  fin_cases r <;> simp [olderPackedMcCormickRow,olderPackedArrayDot,sub_mul,add_mul,
    Finset.sum_add_distrib,Finset.sum_sub_distrib,olderPackedBasis]
  all_goals ring

theorem older_packed_fortet_rows_relation {N : Nat} (x y z : Fin N) (v : Fin N → Int) :
    (∀ r : Fin 3,olderPackedArrayDot (olderPackedFortetRow x y z r) v≤(![0,0,1] : Fin 3 → Int) r) ↔
      (v z≤v x ∧ v z≤v y ∧ v x+v y-1≤v z) := by
  simp only [older_packed_fortet_row_dot,Fin.forall_fin_succ,Fin.forall_fin_zero]
  simp
  omega

theorem older_packed_mccormick_rows_relation {N : Nat} (C : Int) (c s z : Fin N)
    (v : Fin N → Int) (b : Bool) (hb : v s=bit b) :
    (∀ r : Fin 4,olderPackedArrayDot (olderPackedMcCormickRow C c s z r) v≤(![0,C,0,C] : Fin 4 → Int) r) ↔
      OlderJointMcCormick C (v c) (v z) b := by
  simp only [older_packed_mccormick_row_dot,hb,Fin.forall_fin_succ,Fin.forall_fin_zero]
  simp [OlderJointMcCormick]

theorem older_packed_list_dot_append (a b c d : List Int) (h : a.length=c.length) :
    olderPackedListDot (a++b) (c++d)=olderPackedListDot a c+olderPackedListDot b d := by
  simp only [olderPackedListDot,List.zipWith_append h,List.sum_append]

theorem older_packed_zero_list_dot (N : Nat) (v : Fin N → Int) :
    olderPackedListDot (List.replicate N 0) (List.ofFn v)=0 := by
  have h : List.replicate N (0 : Int)=List.ofFn (fun _ : Fin N=>0) := (List.ofFn_const N (0 : Int)).symm
  rw [h,older_packed_array_dot_list]
  simp [olderPackedArrayDot]

def olderPackedFortetLiteral {a b c : Nat} (x y : Fin b) (z : Fin c) : Fin 3 → List Int
  | 0 => List.replicate a 0 ++ List.ofFn (fun i=> -olderPackedBasis x i) ++ List.ofFn (olderPackedBasis z)
  | 1 => List.replicate a 0 ++ List.ofFn (fun i=> -olderPackedBasis y i) ++ List.ofFn (olderPackedBasis z)
  | 2 => List.replicate a 0 ++ List.ofFn (fun i=>olderPackedBasis x i+olderPackedBasis y i) ++
    List.ofFn (fun i=> -olderPackedBasis z i)

def olderPackedMcCormickLiteral {a b c : Nat} (C : Int) (k : Fin a) (s : Fin b) (z : Fin c) : Fin 4 → List Int
  | 0 => List.replicate a 0 ++ List.ofFn (fun i=> -C*olderPackedBasis s i) ++ List.ofFn (fun i=> -olderPackedBasis z i)
  | 1 => List.ofFn (olderPackedBasis k) ++ List.ofFn (fun i=>C*olderPackedBasis s i) ++ List.ofFn (fun i=> -olderPackedBasis z i)
  | 2 => List.replicate a 0 ++ List.ofFn (fun i=> -C*olderPackedBasis s i) ++ List.ofFn (olderPackedBasis z)
  | 3 => List.ofFn (fun i=> -olderPackedBasis k i) ++ List.ofFn (fun i=>C*olderPackedBasis s i) ++ List.ofFn (olderPackedBasis z)

theorem older_packed_fortet_literal_length {a b c : Nat} (x y : Fin b) (z : Fin c) (r : Fin 3) :
    (olderPackedFortetLiteral (a:=a) x y z r).length=a+b+c := by
  fin_cases r <;> simp [olderPackedFortetLiteral,Nat.add_assoc]

theorem older_packed_mccormick_literal_length {a b c : Nat} (C : Int) (k : Fin a) (s : Fin b)
    (z : Fin c) (r : Fin 4) : (olderPackedMcCormickLiteral C k s z r).length=a+b+c := by
  fin_cases r <;> simp [olderPackedMcCormickLiteral,Nat.add_assoc]

theorem older_packed_fortet_literal_dot {a b c : Nat} (x y : Fin b) (z : Fin c)
    (u : Fin a → Int) (v : Fin b → Int) (w : Fin c → Int) (r : Fin 3) :
    olderPackedListDot (olderPackedFortetLiteral (a:=a) x y z r)
      (List.ofFn u++List.ofFn v++List.ofFn w)=
      (![w z-v x,w z-v y,v x+v y-w z] : Fin 3 → Int) r := by
  fin_cases r <;> simp only [olderPackedFortetLiteral,List.append_assoc]
  all_goals rw [older_packed_list_dot_append _ _ _ _ (by simp),
    older_packed_list_dot_append _ _ _ _ (by simp),older_packed_zero_list_dot,
    older_packed_array_dot_list,older_packed_array_dot_list]
  all_goals simp [olderPackedArrayDot,olderPackedBasis,add_mul,Finset.sum_add_distrib]
  all_goals ring

theorem older_packed_mccormick_literal_dot {a b c : Nat} (C : Int) (k : Fin a) (s : Fin b) (z : Fin c)
    (u : Fin a → Int) (v : Fin b → Int) (w : Fin c → Int) (r : Fin 4) :
    olderPackedListDot (olderPackedMcCormickLiteral C k s z r)
      (List.ofFn u++List.ofFn v++List.ofFn w)=
      (![-w z-C*v s,-w z+C*v s+u k,w z-C*v s,w z+C*v s-u k] : Fin 4 → Int) r := by
  fin_cases r <;> simp only [olderPackedMcCormickLiteral,List.append_assoc]
  all_goals rw [older_packed_list_dot_append _ _ _ _ (by simp),
    older_packed_list_dot_append _ _ _ _ (by simp)]
  all_goals simp only [older_packed_zero_list_dot,older_packed_array_dot_list]
  all_goals simp [olderPackedArrayDot,olderPackedBasis]
  all_goals ring

end CryptoQUBO
