module
public import CryptoQUBO.AesMixColumnsReference
public import CryptoQUBO.AesFieldBridge
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

abbrev AesState := Fin 4 → AesColumn

def aesSubBytesReference (state : AesState) : AesState :=
  fun c r => aesReferenceSbox (state c r)

def aesInverseSubBytesReference (state : AesState) : AesState :=
  fun c r => aesReferenceInverseSbox (state c r)

def aesShiftColumnIndex (c r : Fin 4) : Fin 4 :=
  ⟨(c.val+r.val)%4,Nat.mod_lt _ (by decide)⟩

def aesInverseShiftColumnIndex (c r : Fin 4) : Fin 4 :=
  ⟨(c.val+4-r.val)%4,Nat.mod_lt _ (by decide)⟩

theorem aes_shift_column_index_inverse :
    ∀ c r : Fin 4, aesShiftColumnIndex (aesInverseShiftColumnIndex c r) r=c := by
  decide

theorem aes_inverse_shift_column_index :
    ∀ c r : Fin 4, aesInverseShiftColumnIndex (aesShiftColumnIndex c r) r=c := by
  decide

def aesShiftRowsReference (state : AesState) : AesState :=
  fun c r => state (aesShiftColumnIndex c r) r

def aesInverseShiftRowsReference (state : AesState) : AesState :=
  fun c r => state (aesInverseShiftColumnIndex c r) r

def aesMixColumnsStateReference (state : AesState) : AesState :=
  fun c => aesMixColumnReference (state c)

def aesInverseMixColumnsStateReference (state : AesState) : AesState :=
  fun c => aesInverseMixColumnReference (state c)

def aesAddRoundKeyReference (state key : AesState) : AesState :=
  fun c r => aesByteXor (state c r) (key c r)

theorem aes_inverse_subbytes_reference (state : AesState) :
    aesInverseSubBytesReference (aesSubBytesReference state)=state := by
  funext c r
  exact aes_reference_sbox_inverse (state c r)

theorem aes_subbytes_inverse_reference (state : AesState) :
    aesSubBytesReference (aesInverseSubBytesReference state)=state := by
  funext c r
  exact aes_reference_sbox_inverse_other (state c r)

theorem aes_inverse_shiftrows_reference (state : AesState) :
    aesInverseShiftRowsReference (aesShiftRowsReference state)=state := by
  funext c r
  change state (aesShiftColumnIndex (aesInverseShiftColumnIndex c r) r) r=state c r
  rw [aes_shift_column_index_inverse]

theorem aes_shiftrows_inverse_reference (state : AesState) :
    aesShiftRowsReference (aesInverseShiftRowsReference state)=state := by
  funext c r
  change state (aesInverseShiftColumnIndex (aesShiftColumnIndex c r) r) r=state c r
  rw [aes_inverse_shift_column_index]

theorem aes_inverse_mixcolumns_state_reference (state : AesState) :
    aesInverseMixColumnsStateReference (aesMixColumnsStateReference state)=state := by
  funext c
  exact aes_inverse_mixcolumn_reference (state c)

theorem aes_mixcolumns_state_inverse_reference (state : AesState) :
    aesMixColumnsStateReference (aesInverseMixColumnsStateReference state)=state := by
  funext c
  exact aes_mixcolumn_inverse_reference (state c)

theorem aes_add_round_key_twice (state key : AesState) :
    aesAddRoundKeyReference (aesAddRoundKeyReference state key) key=state := by
  funext c r
  change aesByteXor (aesByteXor (state c r) (key c r)) (key c r)=state c r
  rw [aes_byte_add_assoc,aes_byte_add_self,aes_byte_add_zero]

def aesNormalRoundReference (state key : AesState) : AesState :=
  aesAddRoundKeyReference
    (aesMixColumnsStateReference (aesShiftRowsReference (aesSubBytesReference state))) key

def aesInverseNormalRoundReference (state key : AesState) : AesState :=
  aesInverseSubBytesReference
    (aesInverseShiftRowsReference (aesInverseMixColumnsStateReference
      (aesAddRoundKeyReference state key)))

def aesLastRoundReference (state key : AesState) : AesState :=
  aesAddRoundKeyReference (aesShiftRowsReference (aesSubBytesReference state)) key

def aesInverseLastRoundReference (state key : AesState) : AesState :=
  aesInverseSubBytesReference (aesInverseShiftRowsReference
    (aesAddRoundKeyReference state key))

theorem aes_inverse_normal_round_reference (state key : AesState) :
    aesInverseNormalRoundReference (aesNormalRoundReference state key) key=state := by
  rw [aesInverseNormalRoundReference,aesNormalRoundReference,aes_add_round_key_twice,
    aes_inverse_mixcolumns_state_reference,aes_inverse_shiftrows_reference,
    aes_inverse_subbytes_reference]

theorem aes_normal_round_inverse_reference (state key : AesState) :
    aesNormalRoundReference (aesInverseNormalRoundReference state key) key=state := by
  rw [aesNormalRoundReference,aesInverseNormalRoundReference,aes_subbytes_inverse_reference,
    aes_shiftrows_inverse_reference,aes_mixcolumns_state_inverse_reference,aes_add_round_key_twice]

theorem aes_inverse_last_round_reference (state key : AesState) :
    aesInverseLastRoundReference (aesLastRoundReference state key) key=state := by
  rw [aesInverseLastRoundReference,aesLastRoundReference,aes_add_round_key_twice,
    aes_inverse_shiftrows_reference,aes_inverse_subbytes_reference]

theorem aes_last_round_inverse_reference (state key : AesState) :
    aesLastRoundReference (aesInverseLastRoundReference state key) key=state := by
  rw [aesLastRoundReference,aesInverseLastRoundReference,aes_subbytes_inverse_reference,
    aes_shiftrows_inverse_reference,aes_add_round_key_twice]

def aesEncryptNormalRounds : List AesState → AesState → AesState
  | [],state => state
  | key::keys,state => aesEncryptNormalRounds keys (aesNormalRoundReference state key)

def aesDecryptNormalRounds : List AesState → AesState → AesState
  | [],state => state
  | key::keys,state => aesInverseNormalRoundReference (aesDecryptNormalRounds keys state) key

theorem aes_decrypt_encrypt_normal_rounds (keys : List AesState) (state : AesState) :
    aesDecryptNormalRounds keys (aesEncryptNormalRounds keys state)=state := by
  induction keys generalizing state with
  | nil => rfl
  | cons key keys ih =>
    rw [aesEncryptNormalRounds,aesDecryptNormalRounds,ih,aes_inverse_normal_round_reference]

theorem aes_encrypt_decrypt_normal_rounds (keys : List AesState) (state : AesState) :
    aesEncryptNormalRounds keys (aesDecryptNormalRounds keys state)=state := by
  induction keys generalizing state with
  | nil => rfl
  | cons key keys ih =>
    rw [aesDecryptNormalRounds,aesEncryptNormalRounds,aes_normal_round_inverse_reference,ih]

def aesCipherReference (first : AesState) (middle : List AesState) (last : AesState)
    (state : AesState) : AesState :=
  aesLastRoundReference (aesEncryptNormalRounds middle
    (aesAddRoundKeyReference state first)) last

def aesInverseCipherReference (first : AesState) (middle : List AesState) (last : AesState)
    (state : AesState) : AesState :=
  aesAddRoundKeyReference
    (aesDecryptNormalRounds middle (aesInverseLastRoundReference state last)) first

theorem aes_inverse_cipher_reference (first : AesState) (middle : List AesState)
    (last state : AesState) :
    aesInverseCipherReference first middle last
      (aesCipherReference first middle last state)=state := by
  rw [aesInverseCipherReference,aesCipherReference,aes_inverse_last_round_reference,
    aes_decrypt_encrypt_normal_rounds,aes_add_round_key_twice]

theorem aes_cipher_inverse_reference (first : AesState) (middle : List AesState)
    (last state : AesState) :
    aesCipherReference first middle last
      (aesInverseCipherReference first middle last state)=state := by
  rw [aesCipherReference,aesInverseCipherReference,aes_add_round_key_twice,
    aes_encrypt_decrypt_normal_rounds,aes_last_round_inverse_reference]

theorem aes_cipher_reference_injective (first : AesState) (middle : List AesState)
    (last : AesState) : Function.Injective (aesCipherReference first middle last) := by
  intro a b h
  have hd := congrArg (aesInverseCipherReference first middle last) h
  simpa only [aes_inverse_cipher_reference] using hd

theorem aes_cipher_reference_surjective (first : AesState) (middle : List AesState)
    (last : AesState) :
    ∀ output, ∃ input, aesCipherReference first middle last input=output :=
  fun output => ⟨aesInverseCipherReference first middle last output,
    aes_cipher_inverse_reference first middle last output⟩

end CryptoQUBO
