module
public import CryptoQUBO.AesSelectedKeyScheduleMetrics
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option Elab.async false
set_option maxErrors 1
namespace CryptoQUBO

/-- Exact source byte-order permutation inside each round's128-bit key block. -/
theorem aes_cipher_round_key_wire_value (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) (b : Fin 128) :
    (aesKeyScheduleRoundWires size r b).val=
      128*r.val+32*(b.val/32)+8*(3-(b.val%32)/8)+b.val%8 := by
  simp only [aesKeyScheduleRoundWires,aesKeyTraceIndex,aesRectColumn,aesRectRow,aesRectBit,
    aesSourceStoredIndex,aesSourceByteReverse]
  omega

theorem aes_cipher_round_key_wire_block (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) (b : Fin 128) :
    128*r.val≤(aesKeyScheduleRoundWires size r b).val ∧
      (aesKeyScheduleRoundWires size r b).val<128*(r.val+1) := by
  rw [aes_cipher_round_key_wire_value]
  have h:=b.isLt
  omega

theorem aes_cipher_round_key_wires_injective (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) : Function.Injective (aesKeyScheduleRoundWires size r) := by
  intro a b hab
  have hv:=congrArg Fin.val hab
  rw [aes_cipher_round_key_wire_value,aes_cipher_round_key_wire_value] at hv
  have ha:=a.isLt
  have hb:=b.isLt
  apply Fin.ext
  omega

theorem aes_cipher_round_wire_value (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) (b : Fin 384) :
    (aesCipherRoundWires size r b).val=
      if b.val<128 then aesExpandedWordCount size*32+r.val*128+b.val
      else if h256 : b.val<256 then (aesKeyScheduleRoundWires size r ⟨b.val-128,by omega⟩).val
      else aesExpandedWordCount size*32+(r.val+1)*128+(b.val-256) := by
  by_cases h128 : b.val<128
  · simp [aesCipherRoundWires,h128,auxIndex,aesCipherStateIndex,aesCipherRoundInputSlot,Nat.add_assoc]
  · by_cases h256 : b.val<256
    · simp [aesCipherRoundWires,h128,h256,inputIndex]
    · simp [aesCipherRoundWires,h128,h256,auxIndex,aesCipherStateIndex,aesCipherRoundOutputSlot,Nat.add_assoc]

/-- A key bit belongs to at most one cipher round, with no boundary ambiguity. -/
theorem aes_cipher_round_key_wire_owner (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) (b : Fin 384)
    (k : Fin (aesExpandedWordCount size*32))
    (h : aesCipherRoundWires size r b=inputIndex _ (aesCipherStateCount size*128) k) :
    128≤b.val ∧ b.val<256 ∧ r.val=k.val/128 := by
  have hv:=congrArg Fin.val h
  have hb:=b.isLt
  change (aesCipherRoundWires size r b).val=k.val at hv
  rw [aes_cipher_round_wire_value] at hv
  split_ifs at hv with h128 h256
  · omega
  · have hr:=aes_cipher_round_key_wire_block size r ⟨b.val-128,by omega⟩
    change (aesKeyScheduleRoundWires size r ⟨b.val-128,by omega⟩).val=k.val at hv
    omega
  · omega

/-- All384 logical ports of one round map injectively into the actual cipher layout. -/
theorem aes_cipher_round_wires_injective (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) : Function.Injective (aesCipherRoundWires size r) := by
  intro a b hab
  have hv:=congrArg Fin.val hab
  have ha:=a.isLt
  have hb:=b.isLt
  rw [aes_cipher_round_wire_value,aes_cipher_round_wire_value] at hv
  split_ifs at hv <;> try (apply Fin.ext; omega)
  · have he : aesKeyScheduleRoundWires size r ⟨a.val-128,by omega⟩=
        aesKeyScheduleRoundWires size r ⟨b.val-128,by omega⟩ := Fin.ext hv
    have he' := congrArg Fin.val (aes_cipher_round_key_wires_injective size r he)
    change a.val-128=b.val-128 at he'
    apply Fin.ext
    omega

/-- An actual state wire can occur only as its slot's input or the preceding output. -/
theorem aes_cipher_round_state_wire_owner (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) (b : Fin 384)
    (s : Fin (aesCipherStateCount size*128))
    (h : aesCipherRoundWires size r b=auxIndex (aesExpandedWordCount size*32) _ s) :
    (b.val<128 ∧ s.val/128=r.val) ∨ (256≤b.val ∧ s.val/128=r.val+1) := by
  have hv:=congrArg Fin.val h
  have hb:=b.isLt
  have hk (u : Fin 128) := (aesKeyScheduleRoundWires size r u).isLt
  change (aesCipherRoundWires size r b).val=aesExpandedWordCount size*32+s.val at hv
  rw [aes_cipher_round_wire_value] at hv
  split_ifs at hv with h128 h256
  · left; omega
  · have hkey:=hk ⟨b.val-128,by omega⟩
    omega
  · right; omega

/-- Distinct round images intersect only at a shared state boundary of adjacent rounds. -/
theorem aes_cipher_distinct_round_overlap (size : AesKeySize)
    (r t : Fin (aesRoundCount size+1)) (hrt : r≠t) (a b : Fin 384)
    (h : aesCipherRoundWires size r a=aesCipherRoundWires size t b) :
    (r.val+1=t.val ∧ 256≤a.val ∧ b.val<128) ∨
      (t.val+1=r.val ∧ 256≤b.val ∧ a.val<128) := by
  let v:=aesCipherRoundWires size r a
  have hv : aesCipherRoundWires size t b=v := h.symm
  have hne : r.val≠t.val := fun hh => hrt (Fin.ext hh)
  by_cases hk : v.val<aesExpandedWordCount size*32
  · let k : Fin (aesExpandedWordCount size*32) := ⟨v.val,hk⟩
    have he : v=inputIndex _ (aesCipherStateCount size*128) k := rfl
    have hr:=aes_cipher_round_key_wire_owner size r a k he
    have ht:=aes_cipher_round_key_wire_owner size t b k (hv.trans he)
    omega
  · let s : Fin (aesCipherStateCount size*128) := ⟨v.val-aesExpandedWordCount size*32,by
      have hvlt:=v.isLt
      change v.val<aesExpandedWordCount size*32+aesCipherStateCount size*128 at hvlt
      omega⟩
    have he : v=auxIndex (aesExpandedWordCount size*32) _ s := by
      apply Fin.ext
      simp only [auxIndex,s]
      omega
    have hr:=aes_cipher_round_state_wire_owner size r a s he
    have ht:=aes_cipher_round_state_wire_owner size t b s (hv.trans he)
    rcases hr with hr | hr <;> rcases ht with ht | ht <;> omega

/-- Every private family coefficient is the exact coefficient of a real owning member. -/
theorem constraint_family_private_coefficient_has_owner {n : Nat}
    (cs : List (CompiledConstraint n)) (i : Fin (constraintFamilyAuxiliaryCount cs)) :
    ∃ c∈cs, ∃ j : Fin c.auxiliaryCount,
      (constraintFamilyQubo cs).linear (auxIndex n _ i)=c.qubo.linear (auxIndex n _ j) := by
  induction cs with
  | nil => exact Fin.elim0 i
  | cons c cs ih =>
    by_cases hi : i.val<c.auxiliaryCount
    · let u : Fin c.auxiliaryCount := ⟨i.val,hi⟩
      have he : i=inputIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := rfl
      exact ⟨c,by simp,u,by rw [he,constraint_family_auxiliary_linear_head]⟩
    · let u : Fin (constraintFamilyAuxiliaryCount cs) := ⟨i.val-c.auxiliaryCount,by
        have h:=i.isLt
        change i.val<c.auxiliaryCount+constraintFamilyAuxiliaryCount cs at h
        omega⟩
      have he : i=auxIndex c.auxiliaryCount (constraintFamilyAuxiliaryCount cs) u := by
        apply Fin.ext; simp only [auxIndex,u]; omega
      obtain ⟨d,hd,j,hj⟩ := ih u
      exact ⟨d,by simp [hd],j,by rw [he,constraint_family_auxiliary_linear_tail]; exact hj⟩

/-- Reindexing a family and appending any other constraints preserves its private values. -/
theorem constraint_family_private_value_mapped_prefix {n k : Nat} (w : Fin k → Fin n)
    (cs : List (CompiledConstraint k)) (ds : List (CompiledConstraint n)) (v : Int)
    (h : ∃ i : Fin (constraintFamilyAuxiliaryCount cs),
      (constraintFamilyQubo cs).linear (auxIndex k _ i)=v) :
    ∃ i : Fin (constraintFamilyAuxiliaryCount (cs.map (pullbackCompiledConstraint w)++ds)),
      (constraintFamilyQubo (cs.map (pullbackCompiledConstraint w)++ds)).linear (auxIndex n _ i)=v := by
  obtain ⟨i,hi⟩ := h
  obtain ⟨c,hc,j,hj⟩ := constraint_family_private_coefficient_has_owner cs i
  have hm : pullbackCompiledConstraint w c∈cs.map (pullbackCompiledConstraint w)++ds :=
    List.mem_append_left _ (List.mem_map.mpr ⟨c,hc,rfl⟩)
  obtain ⟨t,ht⟩ := constraint_family_auxiliary_value_of_mem
    (cs.map (pullbackCompiledConstraint w)++ds) (pullbackCompiledConstraint w c) hm j
  have hp : (pullbackCompiledConstraint w c).qubo.linear (auxIndex n _ j)=
      c.qubo.linear (auxIndex k _ j) := pullback_primary_auxiliary_linear n k c.auxiliaryCount w c.qubo j
  exact ⟨t,ht.trans (hp.trans (hj.symm.trans hi))⟩

/-- The actual cipher compiler preserves every signed private value of its key schedule. -/
theorem aes_source_inverse_cipher_preserves_key_private_value {keyAux byteAux : Nat}
    (key : AesVariableAuxByteCertificate keyAux) (byte : AesVariableAuxInverseByteCertificate byteAux)
    (size : AesKeySize) (v : Int)
    (h : ∃ i : Fin (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints key.qubo key.encodes size)),
      (constraintFamilyQubo (aesKeyScheduleConstraints key.qubo key.encodes size)).linear (auxIndex _ _ i)=v) :
    ∃ i : Fin (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints key byte size)),
      (aesSourceInverseCipherQubo key byte size).linear (auxIndex _ _ i)=v := by
  exact constraint_family_private_value_mapped_prefix
    (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128))
    (aesKeyScheduleConstraints key.qubo key.encodes size)
    (aesSourceInverseCipherRoundConstraints byte size) v h

attribute [local irreducible] termsCompile aesLsbToMsbQubo towerForward4Qubo
attribute [local irreducible] aesKeyWordFlatQubo aesRotSubConstantQubo aesKeyWordCoreQubo

/-- Full existential private-value transport, including its dependent layout domain. -/
theorem aes_key_schedule_private_value_congr {a : Nat} (p q : Quadratic (16+a))
    (hp : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => p.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (hq : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (he : p=q) (size : AesKeySize) (v : Int)
    (h : ∃ i : Fin (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints p hp size)),
      (constraintFamilyQubo (aesKeyScheduleConstraints p hp size)).linear (auxIndex _ _ i)=v) :
    ∃ i : Fin (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints q hq size)),
      (constraintFamilyQubo (aesKeyScheduleConstraints q hq size)).linear (auxIndex _ _ i)=v := by
  subst q
  exact h

theorem aes_selected_key_schedule_private_diagonal_49 (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    ∃ i : Fin (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints (a:=94)
      (aesTowerDefaultInverseKeyByteCertificate size).qubo
      (aesTowerDefaultInverseKeyByteCertificate size).encodes size)),
      (constraintFamilyQubo (aesKeyScheduleConstraints (a:=94)
        (aesTowerDefaultInverseKeyByteCertificate size).qubo
        (aesTowerDefaultInverseKeyByteCertificate size).encodes size)).linear (auxIndex _ _ i)=49 := by
  have hq : aesLsbToMsbQubo (a:=94) towerForward4Qubo=
      (aesTowerDefaultInverseKeyByteCertificate size).qubo := by
    rcases hs with rfl | rfl <;> rfl
  exact aes_key_schedule_private_value_congr (a:=94)
    (aesLsbToMsbQubo (a:=94) towerForward4Qubo) (aesTowerDefaultInverseKeyByteCertificate size).qubo
    tower_forward4_msb_qubo_encodes_bytes (aesTowerDefaultInverseKeyByteCertificate size).encodes hq size 49
    (tower_forward4_key_schedule_merged_private_diagonal_attained tower_forward4_msb_qubo_encodes_bytes size)

theorem aes_selected_key_cipher_private_diagonal_49 {byteAux : Nat}
    (byte : AesVariableAuxInverseByteCertificate byteAux)
    (size : AesKeySize) (hs : size=.aes128 ∨ size=.aes192) :
    ∃ i : Fin (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints
      (aesTowerDefaultInverseKeyByteCertificate size) byte size)),
      (aesSourceInverseCipherQubo (aesTowerDefaultInverseKeyByteCertificate size) byte size).linear
        (auxIndex _ _ i)=49 := by
  exact aes_source_inverse_cipher_preserves_key_private_value
    (aesTowerDefaultInverseKeyByteCertificate size) byte size 49
    (aes_selected_key_schedule_private_diagonal_49 size hs)

/-- Logical renaming and flattening copy private diagonals without merging them. -/
theorem aes_source_inverse_cipher_flat_private_linear {keyAux byteAux : Nat}
    (key : AesVariableAuxByteCertificate keyAux) (byte : AesVariableAuxInverseByteCertificate byteAux)
    (size : AesKeySize)
    (i : Fin (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints key byte size))) :
    (aesSourceInverseCipherFlatQubo key byte size).linear
      (auxIndex (aesCipherExternalCount size) _ (auxIndex (aesCipherIntermediateCount size) _ i))=
      (aesSourceInverseCipherQubo key byte size).linear (auxIndex (aesCipherLogicalCount size) _ i) := by
  have h := (existential_primary_coefficient_transport (aesCipherExternalCount size)
    (aesCipherIntermediateCount size) (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints key byte size))
    (aesSourceInverseCipherReindexedQubo key byte size)).2.1
      (auxIndex (aesCipherExternalCount size+aesCipherIntermediateCount size) _ i)
  rw [reassociate_primary_aux_index] at h
  change (aesSourceInverseCipherFlatQubo key byte size).linear _=_ at h
  rw [h]
  exact pullback_primary_auxiliary_linear _ _ _ (aesCipherFlatLogicalWires size)
    (aesSourceInverseCipherQubo key byte size) i

/-- The selected complete flat cipher has an actual+49 diagonal, independently of round contributions. -/
theorem aes_selected_inverse34_flat_cipher_diagonal_49 (size : AesKeySize)
    (hs : size=.aes128 ∨ size=.aes192) :
    ∃ i : Fin (aesCipherExternalCount size+(aesCipherIntermediateCount size+constraintFamilyAuxiliaryCount
      (aesSourceInverseCipherConstraints (aesTowerDefaultInverseKeyByteCertificate size)
        optimizedInverse34SelectedByteCertificate size))),
      (optimizedInverse34SelectedCipherQubo size).linear i=49 := by
  obtain ⟨j,hj⟩ := aes_selected_key_cipher_private_diagonal_49 optimizedInverse34SelectedByteCertificate size hs
  refine ⟨auxIndex _ _ (auxIndex _ _ j),?_⟩
  exact (aes_source_inverse_cipher_flat_private_linear (aesTowerDefaultInverseKeyByteCertificate size)
    optimizedInverse34SelectedByteCertificate size j).trans hj

end CryptoQUBO
