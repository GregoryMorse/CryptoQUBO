module
public import CryptoQUBO.OlderPackedSemanticRows
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO
open scoped BigOperators

abbrev OlderPackedRawSlot (n m : Nat) := OlderPackedCoefficientSlot n m ⊕
  ((Assignment n × Fin m) ⊕ ((Assignment n × OlderJointPair m) ⊕
  ((OlderPackedActive n × Fin m) ⊕ ((Assignment n × Fin m) ⊕
  ((Assignment n × OlderJointPair m) ⊕ (((Assignment n × OlderJointPair m) × Fin 2) ⊕ Fin 0))))))

def olderPackedRawSlots (n m : Nat) : List (OlderPackedRawSlot n m) :=
  olderSourceSumRows (olderPackedCoefficientSlots n m)
    (olderSourceSumRows (olderSourceTableRows n m)
      (olderSourceSumRows (olderSourcePairTableRows n m)
        (olderSourceSumRows (olderSourceCrossRows n m)
          (olderSourceSumRows (olderSourceTableRows n m)
            (olderSourceSumRows (olderSourcePairTableRows n m)
              (olderSourceSumRows (olderSourceExtraRows n m) []))))))

theorem older_packed_source_product_complete {α β : Type} (a : List α) (b : List β)
    (ha : ∀ x,x∈a) (hb : ∀ y,y∈b) (p : α × β) : p∈a.product b :=
  List.mem_product.mpr ⟨ha p.1,hb p.2⟩

theorem older_packed_table_rows_complete (n m : Nat) (p : Assignment n × Fin m) :
    p∈olderSourceTableRows n m := by
  exact older_packed_source_product_complete _ _ (older_source_assignments_complete n) (by simp) p

theorem older_packed_table_rows_nodup (n m : Nat) : (olderSourceTableRows n m).Nodup :=
  (older_source_assignments_nodup n).product (List.nodup_finRange m)

theorem older_packed_pair_table_rows_complete (n m : Nat) (p : Assignment n × OlderJointPair m) :
    p∈olderSourcePairTableRows n m :=
  older_packed_source_product_complete _ _ (older_source_assignments_complete n) (older_source_pair_rows_complete m) p

theorem older_packed_pair_table_rows_nodup (n m : Nat) : (olderSourcePairTableRows n m).Nodup :=
  (older_source_assignments_nodup n).product (older_source_pair_rows_nodup m)

theorem older_packed_cross_rows_complete (n m : Nat) (p : OlderPackedActive n × Fin m) :
    p∈olderSourceCrossRows n m :=
  older_packed_source_product_complete _ _ (older_source_active_rows_complete n) (by simp) p

theorem older_packed_cross_rows_nodup (n m : Nat) : (olderSourceCrossRows n m).Nodup :=
  (older_source_active_rows_nodup n).product (List.nodup_finRange m)

theorem older_packed_extra_rows_complete (n m : Nat) (p : (Assignment n × OlderJointPair m) × Fin 2) :
    p∈olderSourceExtraRows n m :=
  older_packed_source_product_complete _ _ (older_packed_pair_table_rows_complete n m) (by simp) p

theorem older_packed_extra_rows_nodup (n m : Nat) : (olderSourceExtraRows n m).Nodup :=
  (older_packed_pair_table_rows_nodup n m).product (List.nodup_finRange 2)

theorem older_packed_raw_slots_complete (n m : Nat) (s : OlderPackedRawSlot n m) :
    s∈olderPackedRawSlots n m := by
  apply older_source_sum_rows_complete _ _ (older_packed_coefficient_slots_complete n m)
  apply older_source_sum_rows_complete _ _ (older_packed_table_rows_complete n m)
  apply older_source_sum_rows_complete _ _ (older_packed_pair_table_rows_complete n m)
  apply older_source_sum_rows_complete _ _ (older_packed_cross_rows_complete n m)
  apply older_source_sum_rows_complete _ _ (older_packed_table_rows_complete n m)
  apply older_source_sum_rows_complete _ _ (older_packed_pair_table_rows_complete n m)
  apply older_source_sum_rows_complete _ _ (older_packed_extra_rows_complete n m)
  intro i
  exact Fin.elim0 i

theorem older_packed_raw_slots_nodup (n m : Nat) : (olderPackedRawSlots n m).Nodup := by
  apply older_source_sum_rows_nodup _ _ (older_packed_coefficient_slots_nodup n m)
  apply older_source_sum_rows_nodup _ _ (older_packed_table_rows_nodup n m)
  apply older_source_sum_rows_nodup _ _ (older_packed_pair_table_rows_nodup n m)
  apply older_source_sum_rows_nodup _ _ (older_packed_cross_rows_nodup n m)
  apply older_source_sum_rows_nodup _ _ (older_packed_table_rows_nodup n m)
  apply older_source_sum_rows_nodup _ _ (older_packed_pair_table_rows_nodup n m)
  apply older_source_sum_rows_nodup _ _ (older_packed_extra_rows_nodup n m)
  simp

theorem older_packed_raw_slots_length (n m : Nat) :
    (olderPackedRawSlots n m).length=(olderPackedPhysicalWidths n m).sum := by
  have len {α β : Type} (a : List α) (b : List β) : (a.product b).length=a.length*b.length := by
    simpa only [SProd.sprod,List.instSProd] using List.length_product a b
  simp only [olderPackedRawSlots,older_source_sum_rows_length,olderSourceTableRows,
    olderSourcePairTableRows,olderSourceCrossRows,olderSourceExtraRows,len,
    older_packed_coefficient_slots_length,older_source_assignments_length,
    List.length_finRange,older_source_pair_rows_length,older_source_active_rows_length,
    List.length_nil,olderPackedPhysicalWidths,List.sum_cons,List.sum_nil]

noncomputable def olderPackedRawEquiv (n m : Nat) :
    Fin (olderPackedPhysicalWidths n m).sum ≃ OlderPackedRawSlot n m := by
  classical
  exact (finCongr (older_packed_raw_slots_length n m).symm).trans
    (olderSourceListEquiv _ (older_packed_raw_slots_nodup n m) (older_packed_raw_slots_complete n m))

noncomputable def olderPackedRawUnpack {n m : Nat}
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) : OlderPackedRawSlot n m → Int :=
  fun s=>v ((olderPackedRawEquiv n m).symm s)

noncomputable def olderPackedRawPack {n m : Nat} (r : OlderPackedRawSlot n m → Int) :
    Fin (olderPackedPhysicalWidths n m).sum → Int := fun i=>r (olderPackedRawEquiv n m i)

theorem older_packed_raw_unpack_pack {n m : Nat} (r : OlderPackedRawSlot n m → Int) :
    olderPackedRawUnpack (olderPackedRawPack r)=r := by
  funext s
  simp [olderPackedRawUnpack,olderPackedRawPack]

theorem older_packed_raw_pack_unpack {n m : Nat} (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedRawPack (olderPackedRawUnpack v)=v := by
  funext i
  simp [olderPackedRawUnpack,olderPackedRawPack]

theorem older_packed_raw_pack_list {n m : Nat} (r : OlderPackedRawSlot n m → Int) :
    List.ofFn (olderPackedRawPack r)=(olderPackedRawSlots n m).map r := by
  classical
  have h := List.ofFn_get (olderPackedRawSlots n m)
  have hm := congrArg (List.map r) h
  rw [List.map_ofFn] at hm
  rw [← hm]
  apply List.ext_get
  · simpa using (older_packed_raw_slots_length n m).symm
  · intro i hi hj
    simp [olderPackedRawPack,olderPackedRawEquiv,olderSourceListEquiv]

def olderPackedRawValue {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) : OlderPackedRawSlot n m → Int
  | .inl c => olderPackedCoefficientValue q c
  | .inr (.inl t) => bit (g t.2 t.1)
  | .inr (.inr (.inl p)) => bit (v.conjunction p.1 p.2)
  | .inr (.inr (.inr (.inl c))) => v.cross c.1 c.2
  | .inr (.inr (.inr (.inr (.inl t)))) => v.linear t.1 t.2
  | .inr (.inr (.inr (.inr (.inr (.inl p))))) => v.pair p.1 p.2
  | .inr (.inr (.inr (.inr (.inr (.inr (.inl e)))))) => if e.2.val=0 then v.left e.1.1 e.1.2 else v.right e.1.1 e.1.2
  | .inr (.inr (.inr (.inr (.inr (.inr (.inr z)))))) => Fin.elim0 z

theorem older_packed_raw_value_list {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    (olderPackedRawSlots n m).map (olderPackedRawValue q g v)=olderPackedSemanticValues q g v := by
  simp [olderPackedRawSlots,olderSourceSumRows,List.map_append,List.map_map,
    olderPackedRawValue,olderPackedSemanticValues,olderPackedCoefficientList,
    Function.comp_def,List.append_assoc]

def olderPackedRawBinary {n m : Nat} (r : OlderPackedRawSlot n m → Int) : Prop :=
  (∀ x j,0≤r (.inr (.inl (x,j))) ∧ r (.inr (.inl (x,j)))≤1) ∧
  (∀ x p,0≤r (.inr (.inr (.inl (x,p)))) ∧ r (.inr (.inr (.inl (x,p))))≤1)

def olderPackedRawBool (z : Int) : Bool := decide (z=1)

theorem older_packed_raw_bool_inverse (z : Int) (hl : 0≤z) (hu : z≤1) :
    bit (olderPackedRawBool z)=z := by
  by_cases hz : z=1
  · simp [olderPackedRawBool,hz,bit]
  · have h : z=0 := by omega
    simp [h,olderPackedRawBool,bit]

theorem older_packed_raw_bool_bit (b : Bool) : olderPackedRawBool (bit b)=b := by
  cases b <;> rfl

def olderPackedRawG {n m : Nat} (r : OlderPackedRawSlot n m → Int) : Fin m → Assignment n → Bool :=
  fun j x=>olderPackedRawBool (r (.inr (.inl (x,j))))

def olderPackedRawProducts {n m : Nat} (r : OlderPackedRawSlot n m → Int) : OlderPackedProducts n m where
  conjunction x p := olderPackedRawBool (r (.inr (.inr (.inl (x,p)))))
  cross p j := r (.inr (.inr (.inr (.inl (p,j)))))
  linear x j := r (.inr (.inr (.inr (.inr (.inl (x,j))))))
  pair x p := r (.inr (.inr (.inr (.inr (.inr (.inl (x,p)))))))
  left x p := r (.inr (.inr (.inr (.inr (.inr (.inr (.inl ((x,p),0))))))))
  right x p := r (.inr (.inr (.inr (.inr (.inr (.inr (.inl ((x,p),1))))))))

noncomputable def olderPackedRawQ {n m : Nat} (r : OlderPackedRawSlot n m → Int) : Quadratic (n+m) :=
  olderPackedQuadraticDecode (fun i=>r (.inl (olderPackedCoefficientEquiv n m i)))

theorem older_packed_raw_decoded_coefficient {n m : Nat} (r : OlderPackedRawSlot n m → Int)
    (c : OlderPackedCoefficientSlot n m) : olderPackedCoefficientValue (olderPackedRawQ r) c=r (.inl c) := by
  simp [olderPackedRawQ,older_packed_decoded_coefficient,olderPackedCoefficientDecode]

theorem older_packed_raw_binary_value {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    olderPackedRawBinary (olderPackedRawValue q g v) := by
  constructor
  · intro x j
    change 0≤bit (g j x) ∧ bit (g j x)≤1
    cases g j x <;> simp [bit]
  · intro x p
    change 0≤bit (v.conjunction x p) ∧ bit (v.conjunction x p)≤1
    cases v.conjunction x p <;> simp [bit]

theorem older_packed_raw_value_decode {n m : Nat} (r : OlderPackedRawSlot n m → Int)
    (hr : olderPackedRawBinary r) :
    olderPackedRawValue (olderPackedRawQ r) (olderPackedRawG r) (olderPackedRawProducts r)=r := by
  funext s
  rcases s with c|t|p|c|t|p|e|z
  · exact older_packed_raw_decoded_coefficient r c
  · exact older_packed_raw_bool_inverse _ (hr.1 t.1 t.2).1 (hr.1 t.1 t.2).2
  · exact older_packed_raw_bool_inverse _ (hr.2 p.1 p.2).1 (hr.2 p.1 p.2).2
  · rfl
  · rfl
  · rfl
  · rcases e with ⟨⟨x,p⟩,side⟩
    fin_cases side <;> rfl
  · exact Fin.elim0 z

theorem older_packed_raw_g_value {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    olderPackedRawG (olderPackedRawValue q g v)=g := by
  funext j x
  exact older_packed_raw_bool_bit (g j x)

theorem older_packed_raw_products_value {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    olderPackedRawProducts (olderPackedRawValue q g v)=v := by
  cases v
  simp only [olderPackedRawProducts,olderPackedRawValue,older_packed_raw_bool_bit]
  rfl

theorem older_packed_raw_q_value_coefficients {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m) :
    olderPackedCoefficientValue (olderPackedRawQ (olderPackedRawValue q g v))=olderPackedCoefficientValue q := by
  funext c
  exact older_packed_raw_decoded_coefficient _ c

theorem older_packed_raw_q_value_energy {n m : Nat} (q : Quadratic (n+m))
    (g : Fin m → Assignment n → Bool) (v : OlderPackedProducts n m)
    (x : Assignment n) (s : Assignment m) :
    (olderPackedRawQ (olderPackedRawValue q g v)).eval (olderSynthesisJoin x s)=q.eval (olderSynthesisJoin x s) := by
  exact older_packed_decoded_energy_inverse q x s

theorem older_packed_raw_vector_reconstruction {n m : Nat}
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int)
    (hv : olderPackedRawBinary (olderPackedRawUnpack v)) :
    List.ofFn v=olderPackedSemanticValues (olderPackedRawQ (olderPackedRawUnpack v))
      (olderPackedRawG (olderPackedRawUnpack v)) (olderPackedRawProducts (olderPackedRawUnpack v)) := by
  have h := older_packed_raw_pack_list (olderPackedRawUnpack v)
  rw [older_packed_raw_pack_unpack] at h
  calc
    List.ofFn v=(olderPackedRawSlots n m).map (olderPackedRawUnpack v) := h
    _=(olderPackedRawSlots n m).map (olderPackedRawValue (olderPackedRawQ (olderPackedRawUnpack v))
        (olderPackedRawG (olderPackedRawUnpack v)) (olderPackedRawProducts (olderPackedRawUnpack v))) :=
      congrArg (List.map · (olderPackedRawSlots n m)) (older_packed_raw_value_decode _ hv).symm
    _=_ := older_packed_raw_value_list _ _ _

theorem older_packed_raw_vector_representation {n m : Nat}
    (v : Fin (olderPackedPhysicalWidths n m).sum → Int) :
    olderPackedRawBinary (olderPackedRawUnpack v) ↔
      ∃ q : Quadratic (n+m),∃ g : Fin m → Assignment n → Bool,∃ p : OlderPackedProducts n m,
        olderPackedRawPack (olderPackedRawValue q g p)=v := by
  constructor
  · intro hv
    refine ⟨olderPackedRawQ (olderPackedRawUnpack v),olderPackedRawG (olderPackedRawUnpack v),
      olderPackedRawProducts (olderPackedRawUnpack v),?_⟩
    rw [older_packed_raw_value_decode _ hv,older_packed_raw_pack_unpack]
  · rintro ⟨q,g,p,rfl⟩
    rw [older_packed_raw_unpack_pack]
    exact older_packed_raw_binary_value q g p

end CryptoQUBO
