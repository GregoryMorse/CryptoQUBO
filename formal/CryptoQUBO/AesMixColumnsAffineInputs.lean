module
public import CryptoQUBO.AesMixColumnsAffinePending
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def AesAffineInputsState :=
  (List (Finset AesAffineFrozenKey) × List Bool) ×
    List (AesAffineFrozenKey × AesAffinePythonValue)

def aesAffinePythonInputs [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (state : AesAffineInputsState) : Option AesAffineInputsState :=
  match inputs with
  | [] => some state
  | value :: rest => do
    let result ← aesAffinePythonPendingRun [value] ((∅, false), state.2)
    aesAffinePythonInputs rest
      ((state.1.1 ++ [result.1.1], state.1.2 ++ [result.1.2]), result.2)

def aesAffineInputRowsValue (state : AesAffineInputsState)
    (value : AesAffineFrozenKey → Bool) : List Bool :=
  (state.1.1.zip state.1.2).map (fun row => Bool.xor row.2 (aesAffineFrozenParity row.1 value))

theorem aes_affine_empty_state_value (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (value : AesAffineFrozenKey → Bool) :
    aesAffineStateValue ((∅, false), atoms) value = false := by
  simp [aesAffineStateValue, aesAffineFrozenParity]

theorem aes_affine_pending_input_value [DecidableEq AesAffineFrozenKey]
    (input : AesAffinePythonValue) (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (result : AesAffinePendingState) (value : AesAffineFrozenKey → Bool)
    (success : aesAffinePythonPendingRun [input] ((∅, false), atoms) = some result) :
    aesAffinePythonPendingValue value [input] = some (aesAffineStateValue result value) := by
  have parity := aes_affine_pending_run_value [input] ((∅, false), atoms) value
  simpa [success, aes_affine_empty_state_value] using parity.symm

theorem aes_affine_input_rows_append (state : AesAffineInputsState)
    (result : AesAffinePendingState) (value : AesAffineFrozenKey → Bool)
    (aligned : state.1.1.length = state.1.2.length) :
    aesAffineInputRowsValue
      ((state.1.1 ++ [result.1.1], state.1.2 ++ [result.1.2]), result.2) value =
      aesAffineInputRowsValue state value ++ [aesAffineStateValue result value] := by
  unfold aesAffineInputRowsValue aesAffineStateValue
  rw [List.zip_append aligned, List.map_append]
  rfl

theorem aes_affine_inputs_lengths [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (success : aesAffinePythonInputs inputs initial = some final) :
    final.1.1.length = initial.1.1.length + inputs.length ∧
      final.1.2.length = initial.1.2.length + inputs.length := by
  induction inputs generalizing initial with
  | nil =>
    simp only [aesAffinePythonInputs, Option.some.injEq] at success
    subst final
    simp
  | cons input rest ih =>
    simp only [aesAffinePythonInputs] at success
    cases run : aesAffinePythonPendingRun [input] ((∅, false), initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run, bind, Option.bind] at success
      have next := ih _ success
      change final.1.1.length = (initial.1.1 ++ [result.1.1]).length + rest.length ∧
        final.1.2.length = (initial.1.2 ++ [result.1.2]).length + rest.length at next
      simp only [List.length_append, List.length_cons, List.length_nil] at next ⊢
      constructor <;> omega

theorem aes_affine_inputs_atoms [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (unique : (initial.2.map Prod.fst).Nodup)
    (success : aesAffinePythonInputs inputs initial = some final) :
    initial.2 <+: final.2 ∧ (final.2.map Prod.fst).Nodup := by
  induction inputs generalizing initial with
  | nil =>
    simp only [aesAffinePythonInputs, Option.some.injEq] at success
    subst final
    exact ⟨List.prefix_rfl, unique⟩
  | cons input rest ih =>
    simp only [aesAffinePythonInputs] at success
    cases run : aesAffinePythonPendingRun [input] ((∅, false), initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run, bind, Option.bind] at success
      have step := aes_affine_pending_run_atoms [input] ((∅, false), initial.2) result unique run
      have next := ih _ step.2 success
      exact ⟨step.1.trans next.1, next.2⟩

/-- Literal outer-loop soundness: both actual appended arrays and the shared
ordered atom dictionary are retained. No WFF value interpretation is assumed. -/
theorem aes_affine_inputs_values [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (initial final : AesAffineInputsState)
    (value : AesAffineFrozenKey → Bool) (aligned : initial.1.1.length = initial.1.2.length)
    (success : aesAffinePythonInputs inputs initial = some final) :
    ∃ bits : List Bool,
      inputs.mapM (fun input => aesAffinePythonPendingValue value [input]) = some bits ∧
      aesAffineInputRowsValue final value = aesAffineInputRowsValue initial value ++ bits := by
  induction inputs generalizing initial with
  | nil =>
    simp only [aesAffinePythonInputs, Option.some.injEq] at success
    subst final
    exact ⟨[], rfl, by simp⟩
  | cons input rest ih =>
    simp only [aesAffinePythonInputs] at success
    cases run : aesAffinePythonPendingRun [input] ((∅, false), initial.2) with
    | none => simp [run] at success
    | some result =>
      simp only [run, bind, Option.bind] at success
      have nextAligned : (initial.1.1 ++ [result.1.1]).length =
          (initial.1.2 ++ [result.1.2]).length := by simp only [List.length_append, List.length_singleton, aligned]
      obtain ⟨bits,computed,values⟩ := ih _ nextAligned success
      refine ⟨aesAffineStateValue result value :: bits, ?_, ?_⟩
      · rw [List.mapM_cons]
        simp only [aes_affine_pending_input_value input initial.2 result value run, computed,
          bind, Option.bind, pure]
      · rw [values, aes_affine_input_rows_append initial result value aligned]
        simp only [List.append_assoc, List.singleton_append]

theorem aes_affine_inputs_initial_values [DecidableEq AesAffineFrozenKey]
    (inputs : List AesAffinePythonValue) (atoms : List (AesAffineFrozenKey × AesAffinePythonValue))
    (final : AesAffineInputsState) (value : AesAffineFrozenKey → Bool)
    (success : aesAffinePythonInputs inputs (([], []), atoms) = some final) :
    inputs.mapM (fun input => aesAffinePythonPendingValue value [input]) =
      some (aesAffineInputRowsValue final value) ∧
    final.1.1.length = inputs.length ∧ final.1.2.length = inputs.length := by
  obtain ⟨bits,computed,values⟩ := aes_affine_inputs_values inputs (([], []), atoms) final value rfl success
  have lengths := aes_affine_inputs_lengths inputs (([], []), atoms) final success
  simp only [aesAffineInputRowsValue, List.zip_nil_left, List.map_nil, List.nil_append] at values
  change aesAffineInputRowsValue final value = bits at values
  rw [values]
  simpa only [List.length_nil, Nat.zero_add] using And.intro computed lengths

end CryptoQUBO
