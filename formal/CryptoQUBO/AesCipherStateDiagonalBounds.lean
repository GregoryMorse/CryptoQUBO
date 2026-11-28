module
public import CryptoQUBO.AesRoundPairBounds
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 4096
set_option maxHeartbeats 0
set_option Elab.async false
namespace CryptoQUBO
attribute [local irreducible] termsCompile optimizedInverse34SourceQubo

/-- Uniform external-port bound for the actual selected round, including round0. -/
theorem aes_inverse_cipher_local_primary_diagonal_bound {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a)
    (hn : ∀ i, ((aesSourceInverseNormalRoundQubo byte).linear (inputIndex 384 (256+((a*16+512)+128)) i)).natAbs≤11559)
    (hlast : ∀ i, ((aesSourceInverseLastRoundQubo byte).linear (inputIndex 384 (128+(a*16+128)) i)).natAbs≤7)
    (size : AesKeySize)
    (r : Fin (aesRoundCount size+1)) (i : Fin 384) :
    let c := aesSourceInverseCipherRoundLocalConstraint byte size r
    (c.qubo.linear (inputIndex 384 c.auxiliaryCount i)).natAbs≤11559 := by
  let P (c : CompiledConstraint 384) : Prop :=
    (c.qubo.linear (inputIndex 384 c.auxiliaryCount i)).natAbs≤11559
  change P (aesSourceInverseCipherRoundLocalConstraint byte size r)
  by_cases h0 : r.val=0
  · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=
        aesInitialAddRoundKeyConstraint := by simp only [aesSourceInverseCipherRoundLocalConstraint,ite_eq_left h0]
    apply (congrArg P hc).mpr
    change (aesAddRoundKeyQubo.linear (inputIndex 384 128 i)).natAbs≤11559
    rw [aes_add_round_key_logical_diagonal]; decide
  · by_cases hl : r.val=aesRoundCount size
    · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=
          aesSourceInverseLastRoundConstraint byte := by
        simp only [aesSourceInverseCipherRoundLocalConstraint,ite_eq_right h0,ite_eq_left hl]
      apply (congrArg P hc).mpr
      exact (hlast i).trans (by decide)
    · have hc : aesSourceInverseCipherRoundLocalConstraint byte size r=
          aesSourceInverseNormalRoundConstraint byte := by
        simp only [aesSourceInverseCipherRoundLocalConstraint,ite_eq_right h0,ite_eq_right hl]
      exact (congrArg P hc).mpr (hn i)

/-- A state diagonal gets an input budget in its own round and exactly the
unit output budget in its predecessor; no other round contributes. -/
theorem aes_inverse_cipher_state_diagonal_owner_budget {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) (size : AesKeySize)
    (hb : ∀ r i, let c := aesSourceInverseCipherRoundLocalConstraint byte size r
      ; (c.qubo.linear (inputIndex 384 c.auxiliaryCount i)).natAbs≤11559)
    (r : Fin (aesRoundCount size+1)) (s : Fin (aesCipherStateCount size*128)) :
    let c := aesSourceInverseCipherRoundConstraint byte size r
    (c.qubo.linear (inputIndex (aesCipherLogicalCount size) c.auxiliaryCount
      (auxIndex (aesExpandedWordCount size*32) _ s))).natAbs≤
        (if r.val=s.val/128 then 11559 else 0)+(if r.val+1=s.val/128 then 1 else 0) := by
  let c := aesSourceInverseCipherRoundLocalConstraint byte size r
  let V : Fin (aesCipherLogicalCount size) := auxIndex (aesExpandedWordCount size*32) _ s
  change ((pullbackPrimaryQubo _ 384 c.auxiliaryCount (aesCipherRoundWires size r) c.qubo).linear
    (inputIndex _ c.auxiliaryCount V)).natAbs≤_
  by_cases hv : ∃ i, aesCipherRoundWires size r i=V
  · obtain ⟨i,hi⟩ := hv
    have ho := aes_cipher_round_state_wire_owner size r i s hi
    have hl := pullback_primary_linear_at_injective _ _ c.auxiliaryCount
      (aesCipherRoundWires size r) (aes_cipher_round_wires_injective size r) c.qubo i
    rw [hi] at hl
    rw [hl]
    rcases ho with ho | ho
    · have hbound := hb r i
      change (c.qubo.linear (inputIndex 384 c.auxiliaryCount i)).natAbs≤11559 at hbound
      simp only [ho.2,↓reduceIte]
      omega
    · have hc := (aes_source_inverse_cipher_local_key_output_coefficients
        byte size r).1 i (by omega)
      change c.qubo.linear (inputIndex 384 c.auxiliaryCount i)=1 at hc
      rw [hc]
      simp only [ho.2,↓reduceIte,Int.natAbs_one]
      omega
  · rw [pullback_primary_linear_outside_image _ _ _ _ _ _ hv]
    exact Nat.zero_le _

theorem aes_inverse_cipher_round_family_state_diagonal_bound {a : Nat}
    (byte : AesVariableAuxInverseByteCertificate a) (size : AesKeySize)
    (hb : ∀ r i, let c := aesSourceInverseCipherRoundLocalConstraint byte size r
      ; (c.qubo.linear (inputIndex 384 c.auxiliaryCount i)).natAbs≤11559)
    (s : Fin (aesCipherStateCount size*128)) :
    ((constraintFamilyQubo (aesSourceInverseCipherRoundConstraints byte size)).linear
      (inputIndex (aesCipherLogicalCount size)
        (constraintFamilyAuxiliaryCount (aesSourceInverseCipherRoundConstraints byte size))
        (auxIndex (aesExpandedWordCount size*32) _ s))).natAbs≤11560 := by
  let V : Fin (aesCipherLogicalCount size) := auxIndex (aesExpandedWordCount size*32) _ s
  have heq := constraint_family_logical_linear_sum
    (aesSourceInverseCipherRoundConstraints byte size) V
  simp only [aesSourceInverseCipherRoundConstraints,List.map_ofFn,Function.comp_def] at heq
  let ls := List.finRange (aesRoundCount size+1)
  have h := list_diagonal_budget_sum ls
    (fun r => (aesSourceInverseCipherRoundConstraint byte size r).qubo.linear
      (inputIndex (aesCipherLogicalCount size)
        (aesSourceInverseCipherRoundConstraint byte size r).auxiliaryCount V))
    (fun r => (if r.val=s.val/128 then 11559 else 0)+(if r.val+1=s.val/128 then 1 else 0))
    (fun r _ => aes_inverse_cipher_state_diagonal_owner_budget byte size hb r s)
  have hn : (ls.map Fin.val).Nodup :=
    (List.nodup_finRange _).map (fun a b h => Fin.ext h)
  have hn' : (ls.map (fun r => r.val+1)).Nodup :=
    (List.nodup_finRange _).map (fun a b h => Fin.ext (by omega))
  have hb := nodup_index_budget_sum ls Fin.val hn (s.val/128) 11559
  have hb' := nodup_index_budget_sum ls (fun r => r.val+1) hn' (s.val/128) 1
  have hs : (ls.map (fun r => (if r.val=s.val/128 then 11559 else 0)+
      (if r.val+1=s.val/128 then 1 else 0))).sum≤11560 := by
    rw [List.sum_map_add]
    omega
  have ht := h.trans hs
  simp only [ls,←List.ofFn_eq_map] at ht
  exact (congrArg Int.natAbs heq).trans_le ht
theorem inverse34_cipher_round_family_state_diagonal_bound (size : AesKeySize)
    (s : Fin (aesCipherStateCount size*128)) :
    ((constraintFamilyQubo (aesSourceInverseCipherRoundConstraints optimizedInverse34SelectedByteCertificate size)).linear
      (inputIndex (aesCipherLogicalCount size)
        (constraintFamilyAuxiliaryCount (aesSourceInverseCipherRoundConstraints optimizedInverse34SelectedByteCertificate size))
        (auxIndex (aesExpandedWordCount size*32) _ s))).natAbs≤11560 :=
  aes_inverse_cipher_round_family_state_diagonal_bound optimizedInverse34SelectedByteCertificate size
    (aes_inverse_cipher_local_primary_diagonal_bound optimizedInverse34SelectedByteCertificate
      inverse34_selected_round_diagonal_bounds.1 inverse34_selected_round_diagonal_bounds.2.2.1 size) s
/-- Key-generation constraints have no state wires, irrespective of the
particular correct key-byte encoding or its auxiliary count. -/
theorem aes_cipher_key_family_state_diagonal_zero {a : Nat}
    (keyByte : AesVariableAuxByteCertificate a) (size : AesKeySize)
    (s : Fin (aesCipherStateCount size*128)) :
    ((constraintFamilyQubo (aesCipherKeyConstraints keyByte.qubo keyByte.encodes size)).linear
      (inputIndex (aesCipherLogicalCount size)
        (constraintFamilyAuxiliaryCount (aesCipherKeyConstraints keyByte.qubo keyByte.encodes size))
        (auxIndex (aesExpandedWordCount size*32) _ s)))=0 := by
  let V : Fin (aesCipherLogicalCount size) := auxIndex (aesExpandedWordCount size*32) _ s
  change (constraintFamilyQubo (aesCipherKeyConstraints keyByte.qubo keyByte.encodes size)).linear
    (inputIndex _ _ V)=0
  rw [constraint_family_logical_linear_sum]
  unfold aesCipherKeyConstraints
  simp only [List.map_map,Function.comp_def]
  have hz (c : CompiledConstraint (aesExpandedWordCount size*32)) :
      (pullbackCompiledConstraint (inputIndex (aesExpandedWordCount size*32)
        (aesCipherStateCount size*128)) c).qubo.linear
        (inputIndex (aesCipherLogicalCount size) c.auxiliaryCount
          (auxIndex (aesExpandedWordCount size*32) _ s))=0 := by
    apply pullback_primary_linear_outside_image
    rintro ⟨i,h⟩
    have hv := congrArg Fin.val h
    have hi := i.isLt
    simp only [inputIndex,auxIndex] at hv
    omega
  have he : ((aesKeyScheduleConstraints keyByte.qubo keyByte.encodes size).map
      (fun c => (pullbackCompiledConstraint
        (inputIndex (aesExpandedWordCount size*32) (aesCipherStateCount size*128)) c).qubo.linear
        (inputIndex (aesCipherLogicalCount size) c.auxiliaryCount
          (auxIndex (aesExpandedWordCount size*32) _ s))))=
      (aesKeyScheduleConstraints keyByte.qubo keyByte.encodes size).map (fun _ => (0 : Int)) := by
    apply List.map_congr_left
    intro c _
    exact hz c
  calc
    _ = ((aesKeyScheduleConstraints keyByte.qubo keyByte.encodes size).map (fun _ => (0 : Int))).sum :=
      congrArg List.sum he
    _ = 0 := by simp

/-- The complete cipher's state diagonals, after merging key generation and
all rounds, obey the two-owner bound, for every AES key size. -/
theorem inverse34_cipher_state_diagonal_bound {a : Nat}
    (keyByte : AesVariableAuxByteCertificate a) (size : AesKeySize)
    (s : Fin (aesCipherStateCount size*128)) :
    ((aesSourceInverseCipherQubo keyByte optimizedInverse34SelectedByteCertificate size).linear
      (inputIndex (aesCipherLogicalCount size)
        (constraintFamilyAuxiliaryCount (aesSourceInverseCipherConstraints keyByte optimizedInverse34SelectedByteCertificate size))
        (auxIndex (aesExpandedWordCount size*32) _ s))).natAbs≤11560 := by
  let V : Fin (aesCipherLogicalCount size) := auxIndex (aesExpandedWordCount size*32) _ s
  change ((constraintFamilyQubo (aesSourceInverseCipherConstraints keyByte optimizedInverse34SelectedByteCertificate size)).linear
    (inputIndex _ _ V)).natAbs≤11560
  unfold aesSourceInverseCipherConstraints
  rw [constraint_family_append_logical_linear]
  have hz := aes_cipher_key_family_state_diagonal_zero keyByte size s
  change (constraintFamilyQubo (aesCipherKeyConstraints keyByte.qubo keyByte.encodes size)).linear
    (inputIndex _ _ V)=0 at hz
  rw [hz,zero_add]
  exact inverse34_cipher_round_family_state_diagonal_bound size s
end CryptoQUBO
