module
public import CryptoQUBO.AesMixInverseCoefficientBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile aesMixInverseColumnQubo optimizedInverse34SourceQubo

/-- Disjoint primary blocks remain disjoint after the actual private allocation. -/
theorem qubo_block_full_wires_joint_injective {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (hw : ∀ b c i j, wire b i=wire c j → b=c ∧ i=j)
    (b c : Fin m) (i j : Fin (k+a))
    (h : quboBlockWires wire b i=quboBlockWires wire c j) : b=c ∧ i=j := by
  have hi := i.isLt
  have hj := j.isLt
  by_cases hik : i.val<k
  · by_cases hjk : j.val<k
    · have hv := congrArg Fin.val h
      simp only [quboBlockWires,dite_eq_left hik,dite_eq_left hjk,inputIndex] at hv
      obtain ⟨hbc,hij⟩ := hw b c ⟨i.val,hik⟩ ⟨j.val,hjk⟩ (Fin.ext hv)
      exact ⟨hbc,Fin.ext (congrArg (fun u : Fin k => u.val) hij)⟩
    · have hv := congrArg Fin.val h
      simp only [quboBlockWires,dite_eq_left hik,dite_eq_right hjk,inputIndex,auxIndex] at hv
      have hl := (wire b ⟨i.val,hik⟩).isLt
      omega
  · by_cases hjk : j.val<k
    · have hv := congrArg Fin.val h
      simp only [quboBlockWires,dite_eq_right hik,dite_eq_left hjk,inputIndex,auxIndex] at hv
      have hl := (wire c ⟨j.val,hjk⟩).isLt
      omega
    · have hv := congrArg Fin.val h
      simp only [quboBlockWires,dite_eq_right hik,dite_eq_right hjk,auxIndex] at hv
      have he : quboBlockAuxIndex b (⟨i.val-k,by omega⟩ : Fin a)=
          quboBlockAuxIndex c (⟨j.val-k,by omega⟩ : Fin a) := Fin.ext (by omega)
      obtain ⟨hbc,hij⟩ := qubo_block_aux_index_injective b c _ _ he
      refine ⟨hbc,Fin.ext ?_⟩
      have he := congrArg (fun u : Fin a => u.val) hij
      change i.val-k=j.val-k at he
      omega

theorem qubo_block_linear_sum {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) (i : Fin (n+a*m)) :
    (quboBlockQubo wire q).linear i=((List.finRange m).map (fun b =>
      (termsCompile (reindexTerms (quboBlockWires wire b) (quadraticTermList (q b)))).linear i)).sum :=
  terms_compile_linear_flatMap _ _ _

theorem qubo_block_pair_sum {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) (i j : Fin (n+a*m)) :
    (quboBlockQubo wire q).pair i j=((List.finRange m).map (fun b =>
      (termsCompile (reindexTerms (quboBlockWires wire b) (quadraticTermList (q b)))).pair i j)).sum :=
  terms_compile_pair_flatMap _ _ _ _

/-- Every diagonal is copied from one owner, with no block-count multiplier. -/
theorem qubo_disjoint_block_linear_at {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (hw : ∀ b c i j, quboBlockWires (a:=a) wire b i=quboBlockWires wire c j → b=c ∧ i=j)
    (q : Fin m → Quadratic (k+a)) (b : Fin m) (i : Fin (k+a)) :
    (quboBlockQubo wire q).linear (quboBlockWires wire b i)=(q b).linear i := by
  rw [qubo_block_linear_sum]
  have ht (t : Fin m) :
      (termsCompile (reindexTerms (quboBlockWires wire t) (quadraticTermList (q t)))).linear
        (quboBlockWires wire b i)=if t=b then (q b).linear i else 0 := by
    by_cases h : t=b
    · subst t
      rw [reindexed_quadratic_linear_at _ (fun u v h => (hw b b u v h).2)]
      simp only [↓reduceIte]
    · rw [reindexed_quadratic_linear_outside _ _ _ (by
        rintro ⟨j,hj⟩; exact h (hw t b j i hj).1)]
      simp only [h,↓reduceIte]
  simp only [List.map_congr_left (fun t _ => ht t)]
  simpa only [sumFn,List.ofFn_eq_map] using sumFn_single m b ((q b).linear i)

/-- Pair extraction preserves local orientation through arbitrary disjoint layouts. -/
theorem qubo_disjoint_block_pair_at {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (hw : ∀ b c i j, quboBlockWires (a:=a) wire b i=quboBlockWires wire c j → b=c ∧ i=j)
    (q : Fin m → Quadratic (k+a)) (b : Fin m) (i j : Fin (k+a))
    (hij : (quboBlockWires wire b i).val<(quboBlockWires wire b j).val) :
    (quboBlockQubo wire q).pair (quboBlockWires wire b i) (quboBlockWires wire b j)=
      quadraticCrossCoefficient (q b) i j := by
  rw [qubo_block_pair_sum]
  have ht (t : Fin m) :
      (termsCompile (reindexTerms (quboBlockWires wire t) (quadraticTermList (q t)))).pair
        (quboBlockWires wire b i) (quboBlockWires wire b j)=
      if t=b then quadraticCrossCoefficient (q b) i j else 0 := by
    by_cases h : t=b
    · subst t
      rw [reindexed_quadratic_pair_at _ (fun u v h => (hw b b u v h).2) _ _ _ hij]
      simp only [↓reduceIte]
    · rw [reindexed_quadratic_pair_outside_left _ _ _ _ hij (by
        rintro ⟨u,hu⟩; exact h (hw t b u i hu).1)]
      simp only [h,↓reduceIte]
  simp only [List.map_congr_left (fun t _ => ht t)]
  simpa only [sumFn,List.ofFn_eq_map] using sumFn_single m b (quadraticCrossCoefficient (q b) i j)

theorem qubo_disjoint_block_linear_bound {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (hw : ∀ b c i j, quboBlockWires (a:=a) wire b i=quboBlockWires wire c j → b=c ∧ i=j)
    (q : Fin m → Quadratic (k+a)) (B : Nat)
    (hb : ∀ b i, ((q b).linear i).natAbs≤B) (i : Fin (n+a*m)) :
    ((quboBlockQubo wire q).linear i).natAbs≤B := by
  by_cases h : ∃ b u, quboBlockWires wire b u=i
  · obtain ⟨b,u,rfl⟩ := h
    rw [qubo_disjoint_block_linear_at wire hw]
    exact hb b u
  · rw [qubo_block_linear_sum]
    have hz (b : Fin m) :
        (termsCompile (reindexTerms (quboBlockWires wire b) (quadraticTermList (q b)))).linear i=0 :=
      reindexed_quadratic_linear_outside _ _ _ (by rintro ⟨u,hu⟩; exact h ⟨b,u,hu⟩)
    simp only [List.map_congr_left (fun b _ => hz b)]
    simp

/-- A pair absent from every common block has exactly zero coefficient. -/
theorem qubo_block_pair_without_common_owner {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (q : Fin m → Quadratic (k+a)) (i j : Fin (n+a*m)) (hij : i.val<j.val)
    (h : ¬∃ b u v, quboBlockWires wire b u=i ∧ quboBlockWires wire b v=j) :
    (quboBlockQubo wire q).pair i j=0 := by
  rw [qubo_block_pair_sum]
  have hz (b : Fin m) :
      (termsCompile (reindexTerms (quboBlockWires wire b) (quadraticTermList (q b)))).pair i j=0 := by
    by_cases hi : ∃ u, quboBlockWires wire b u=i
    · obtain ⟨u,hu⟩ := hi
      exact reindexed_quadratic_pair_outside_right _ _ _ _ hij (by
        rintro ⟨v,hv⟩; exact h ⟨b,u,v,hu,hv⟩)
    · exact reindexed_quadratic_pair_outside_left _ _ _ _ hij hi
  simp only [List.map_congr_left (fun b _ => hz b)]
  simp

theorem qubo_disjoint_block_cross_pair_zero {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (hw : ∀ b c i j, quboBlockWires (a:=a) wire b i=quboBlockWires wire c j → b=c ∧ i=j)
    (q : Fin m → Quadratic (k+a)) (b c : Fin m) (hbc : b≠c) (i j : Fin (k+a))
    (hij : (quboBlockWires wire b i).val<(quboBlockWires wire c j).val) :
    (quboBlockQubo wire q).pair (quboBlockWires wire b i) (quboBlockWires wire c j)=0 := by
  apply qubo_block_pair_without_common_owner wire q _ _ hij
  rintro ⟨t,u,v,hu,hv⟩
  exact hbc ((hw t b u i hu).1.symm.trans (hw t c v j hv).1)

theorem qubo_disjoint_block_pair_bound {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (hw : ∀ b c i j, quboBlockWires (a:=a) wire b i=quboBlockWires wire c j → b=c ∧ i=j)
    (q : Fin m → Quadratic (k+a)) (B : Nat)
    (hb : ∀ b i j, i.val<j.val → ((q b).pair i j).natAbs≤B)
    (i j : Fin (n+a*m)) (hij : i.val<j.val) :
    ((quboBlockQubo wire q).pair i j).natAbs≤B := by
  by_cases h : ∃ b u v, quboBlockWires wire b u=i ∧ quboBlockWires wire b v=j
  · obtain ⟨b,u,v,rfl,rfl⟩ := h
    rw [qubo_disjoint_block_pair_at wire hw _ _ _ _ hij]
    unfold quadraticCrossCoefficient
    by_cases huv : u.val<v.val
    · rw [ite_eq_left huv]; exact hb b u v huv
    · have hne : u≠v := by intro h; subst v; omega
      have hvu : v.val<u.val := by have hv := Fin.val_ne_of_ne hne; omega
      rw [ite_eq_right huv]; exact hb b v u hvu
  · rw [qubo_block_pair_without_common_owner wire q i j hij h]
    simp

/-- Contiguous column coordinates, before the two register offsets. -/
theorem aes_mix_layer_bit_index_value (c : Fin 4) (i : Fin 32) :
    (aesMixLayerBitIndex c i).val=32*c.val+i.val := by
  simp only [aesMixLayerBitIndex,aesRectBitIndex,aesColumnRow,aesColumnBit]
  omega

theorem aes_mix_layer_wire_value (c : Fin 4) (i : Fin 64) :
    (aesMixLayerWires c i).val=
      if i.val<32 then 32*c.val+i.val else 128+32*c.val+(i.val-32) := by
  unfold aesMixLayerWires
  split
  · simp only [inputIndex,aes_mix_layer_bit_index_value]
  · simp only [auxIndex,aes_mix_layer_bit_index_value]
    omega

theorem aes_mix_layer_wires_joint_injective (b c : Fin 4) (i j : Fin 64)
    (h : aesMixLayerWires b i=aesMixLayerWires c j) : b=c ∧ i=j := by
  have hv := congrArg Fin.val h
  rw [aes_mix_layer_wire_value,aes_mix_layer_wire_value] at hv
  have hb := b.isLt
  have hc := c.isLt
  have hi := i.isLt
  have hj := j.isLt
  split_ifs at hv <;> constructor <;> apply Fin.ext <;> omega

theorem aes_mix_layer_full_wires_joint_injective (a : Nat) (b c : Fin 4)
    (i j : Fin (64+a))
    (h : quboBlockWires (a:=a) aesMixLayerWires b i=quboBlockWires aesMixLayerWires c j) : b=c ∧ i=j :=
  qubo_block_full_wires_joint_injective aesMixLayerWires aes_mix_layer_wires_joint_injective b c i j h

/-- The actual four-column layer retains the column budget, without a factor four. -/
theorem aes_mix_inverse_layer_linear_bound (i : Fin 768) :
    ((aesMixLayerQubo (a:=128) aesMixInverseColumnQubo).linear i).natAbs≤11552 :=
  qubo_disjoint_block_linear_bound aesMixLayerWires (aes_mix_layer_full_wires_joint_injective 128)
    (fun _ => aesMixInverseColumnQubo) 11552 (fun _ => aes_mix_inverse_column_linear_bound) i

theorem aes_mix_inverse_layer_pair_bound (i j : Fin 768) (hij : i.val<j.val) :
    ((aesMixLayerQubo (a:=128) aesMixInverseColumnQubo).pair i j).natAbs≤23104 :=
  qubo_disjoint_block_pair_bound aesMixLayerWires (aes_mix_layer_full_wires_joint_injective 128)
    (fun _ => aesMixInverseColumnQubo) 23104 (fun _ => aes_mix_inverse_column_pair_bound) i j hij

/-- Logical-port bounds are independent of the larger private coefficients. -/
theorem qubo_disjoint_block_primary_linear_bound {n m k a : Nat} (wire : Fin m → Fin k → Fin n)
    (hw : ∀ b c i j, quboBlockWires (a:=a) wire b i=quboBlockWires wire c j → b=c ∧ i=j)
    (q : Fin m → Quadratic (k+a)) (B : Nat)
    (hb : ∀ b u, ((q b).linear (inputIndex k a u)).natAbs≤B) (i : Fin n) :
    ((quboBlockQubo wire q).linear (inputIndex n (a*m) i)).natAbs≤B := by
  by_cases h : ∃ b u, wire b u=i
  · obtain ⟨b,u,rfl⟩ := h
    have he : quboBlockWires (a:=a) wire b (inputIndex k a u)=inputIndex n (a*m) (wire b u) := by
      simp [quboBlockWires,inputIndex,u.isLt]
    rw [←he,qubo_disjoint_block_linear_at wire hw]
    exact hb b u
  · rw [qubo_block_linear_sum]
    have hz (b : Fin m) :
        (termsCompile (reindexTerms (quboBlockWires (a:=a) wire b) (quadraticTermList (q b)))).linear
          (inputIndex n (a*m) i)=0 := by
      apply reindexed_quadratic_linear_outside
      rintro ⟨u,hu⟩
      have hv := congrArg Fin.val hu
      by_cases huk : u.val<k
      · simp only [quboBlockWires,dite_eq_left huk,inputIndex] at hv
        exact h ⟨b,⟨u.val,huk⟩,Fin.ext hv⟩
      · simp only [quboBlockWires,dite_eq_right huk,inputIndex,auxIndex] at hv
        have hi := i.isLt
        omega
    simp only [List.map_congr_left (fun b _ => hz b)]
    simp

theorem aes_sbox_layer_wire_value (b : Fin 16) (i : Fin 16) :
    (aesSboxLayerWires b i).val=
      if i.val<8 then 8*b.val+(7-i.val) else 128+8*b.val+(15-i.val) := by
  unfold aesSboxLayerWires
  split <;> simp only [inputIndex,auxIndex,aesRectBitIndex,aesSboxLayerColumn,aesSboxLayerRow]
  all_goals omega

theorem aes_sbox_layer_wires_joint_injective (b c : Fin 16) (i j : Fin 16)
    (h : aesSboxLayerWires b i=aesSboxLayerWires c j) : b=c ∧ i=j := by
  have hv := congrArg Fin.val h
  rw [aes_sbox_layer_wire_value,aes_sbox_layer_wire_value] at hv
  have hb := b.isLt
  have hc := c.isLt
  have hi := i.isLt
  have hj := j.isLt
  split_ifs at hv <;> constructor <;> apply Fin.ext <;> omega

theorem aes_sbox_layer_full_wires_joint_injective (a : Nat) (b c : Fin 16)
    (i j : Fin (16+a))
    (h : quboBlockWires (a:=a) aesSboxLayerWires b i=quboBlockWires aesSboxLayerWires c j) : b=c ∧ i=j :=
  qubo_block_full_wires_joint_injective aesSboxLayerWires aes_sbox_layer_wires_joint_injective b c i j h

theorem inverse34_source_port_diagonal_bound (i : Fin 16) :
    (optimizedInverse34SourceQubo.linear (inputIndex 16 125 i)).natAbs≤6 := by
  by_cases hi : i.val<8
  · have h := inverse34_source_input_diagonal_interval ⟨i.val,hi⟩
    change -6≤optimizedInverse34SourceQubo.linear (inputIndex 16 125 i) ∧
      optimizedInverse34SourceQubo.linear (inputIndex 16 125 i)≤1 at h
    omega
  · let u : Fin 8 := ⟨i.val-8,by have h := i.isLt; omega⟩
    have h := inverse34_source_output_diagonal_interval u
    have he : (inputIndex 16 125 i : Fin 141)=⟨8+u.val,by have h:=u.isLt; omega⟩ := by
      apply Fin.ext
      simp only [inputIndex,u]
      omega
    rw [he]
    omega

/-- Actual selected sixteen-byte layer: the private maximum remains local. -/
theorem inverse34_sbox_layer_linear_bound (i : Fin 2256) :
    ((aesSboxLayerQubo optimizedInverse34SourceQubo).linear i).natAbs≤234808 :=
  qubo_disjoint_block_linear_bound aesSboxLayerWires (aes_sbox_layer_full_wires_joint_injective 125)
    (fun _ => optimizedInverse34SourceQubo) 234808 (fun _ => inverse34_source_diagonal_bound) i

theorem inverse34_sbox_layer_pair_bound (i j : Fin 2256) (hij : i.val<j.val) :
    ((aesSboxLayerQubo optimizedInverse34SourceQubo).pair i j).natAbs≤418176 :=
  qubo_disjoint_block_pair_bound aesSboxLayerWires (aes_sbox_layer_full_wires_joint_injective 125)
    (fun _ => optimizedInverse34SourceQubo) 418176 (fun _ => inverse34_source_pair_bound) i j hij

/-- Generic layer port transport keeps the large byte definition opaque. -/
theorem aes_sbox_layer_primary_linear_bound {a : Nat} (q : Quadratic (16+a)) (B : Nat)
    (h : ∀ u, (q.linear (inputIndex 16 a u)).natAbs≤B) (i : Fin 256) :
    ((aesSboxLayerQubo q).linear (inputIndex 256 (a*16) i)).natAbs≤B :=
  qubo_disjoint_block_primary_linear_bound aesSboxLayerWires (aes_sbox_layer_full_wires_joint_injective a)
    (fun _ => q) B (fun _ => h) i

/-- All actual logical input/output ports have small diagonals despite the
large range-guard coefficients on private wires. -/
theorem inverse34_sbox_layer_primary_linear_bound (i : Fin 256) :
    ((aesSboxLayerQubo optimizedInverse34SourceQubo).linear (inputIndex 256 (125*16) i)).natAbs≤6 :=
  aes_sbox_layer_primary_linear_bound (a:=125) optimizedInverse34SourceQubo 6 inverse34_source_port_diagonal_bound i

end CryptoQUBO
