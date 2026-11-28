module
public import CryptoQUBO.CurrentCnfPythonMutableSetTraversal
public import CryptoQUBO.CurrentIlpCheckedBackendProvider
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The backend boundary has already decoded Python integers and status names.
-- Negative solution counts and failed integer-vector decoding remain explicit.
inductive CurrentCnfPythonFixedReturn where
  | missing : CurrentCnfPythonFixedReturn
  | invalid : CurrentCnfPythonFixedReturn
  | integers : List Int → CurrentCnfPythonFixedReturn

def CurrentCnfPythonJointPacket := OlderPackedBackendStatus × Int × Option (List Int)

inductive CurrentCnfPythonCacheBackendEvent where
  | fixed : List Nat → CurrentCnfPythonCacheBackendEvent
  | jointOneAux : CurrentCnfPythonCacheBackendEvent

inductive CurrentCnfPythonCacheMissProgram where
  | fail : CurrentCnfPythonCacheMissProgram
  | checkFixed : CurrentCnfPythonCacheMissProgram
  | fixedNoAux : CurrentCnfPythonCacheMissProgram → CurrentCnfPythonCacheMissProgram
  | ifNoAux : CurrentCnfPythonCacheMissProgram → CurrentCnfPythonCacheMissProgram →
      CurrentCnfPythonCacheMissProgram
  | jointOneAux : CurrentCnfPythonCacheMissProgram → CurrentCnfPythonCacheMissProgram
  | checkJoint : CurrentCnfPythonCacheMissProgram → CurrentCnfPythonCacheMissProgram
  | fixedReplacement : CurrentCnfPythonCacheMissProgram → CurrentCnfPythonCacheMissProgram

def currentCnfPythonOneAuxBound (n : Nat) : Int :=
  Int.ofNat (2 * (n*(n+1)/2))

def currentCnfPythonCacheJointCheck (n : Nat) (f : Assignment n → Bool)
    (joint : Option CurrentCnfPythonJointPacket) : Option (List Int × List Int) :=
  match joint with
  | none => none
  | some (status, solutions, values) =>
      if solutions < 0 then none else
        olderPackedBackendCheckedReturn (m := 1) (currentCnfPythonOneAuxBound n)
          none [] [] none f status solutions.toNat values

-- Eval returns failure/success AND the actual callback-call prefix. The source
-- certificate retains the original joint metadata independently of replacement.
def currentCnfPythonCacheMissEval (n : Nat) (f : Assignment n → Bool)
    (fixed : List Nat → CurrentCnfPythonFixedReturn) (jointBackend : Option CurrentCnfPythonJointPacket) :
    CurrentCnfPythonCacheMissProgram → CurrentCnfPythonFixedReturn → List Nat →
    Option CurrentCnfPythonJointPacket → List CurrentCnfPythonCacheBackendEvent →
      Option (CnfCheckedCachePacket n × Option CurrentCnfPythonJointPacket) ×
        List CurrentCnfPythonCacheBackendEvent
  | .fail, _, _, _, events => (none, events)
  | .checkFixed, coefficients, codes, joint, events =>
      match coefficients with
      | .missing | .invalid => (none, events)
      | .integers raw =>
          if ilpFixedReturnCheck raw codes.get f then
            (some (⟨codes.length, codes.get, raw, f⟩, joint), events)
          else (none, events)
  | .fixedNoAux next, _, _, _, events =>
      currentCnfPythonCacheMissEval n f fixed jointBackend next (fixed []) [] none
        (events ++ [.fixed []])
  | .ifNoAux yes no, coefficients, codes, joint, events =>
      match coefficients with
      | .missing => currentCnfPythonCacheMissEval n f fixed jointBackend no coefficients codes joint events
      | .invalid | .integers _ =>
          currentCnfPythonCacheMissEval n f fixed jointBackend yes coefficients codes joint events
  | .jointOneAux next, coefficients, codes, _, events =>
      currentCnfPythonCacheMissEval n f fixed jointBackend next coefficients codes jointBackend
        (events ++ [.jointOneAux])
  | .checkJoint next, _, _, joint, events =>
      match currentCnfPythonCacheJointCheck n f joint with
      | none => (none, events)
      | some (_, codes) =>
          currentCnfPythonCacheMissEval n f fixed jointBackend next .missing
            (codes.map Int.toNat) joint events
  | .fixedReplacement next, _, codes, joint, events =>
      currentCnfPythonCacheMissEval n f fixed jointBackend next (fixed codes) codes joint
        (events ++ [.fixed codes])

-- Exact miss branch order: no auxiliary; otherwise joint one-auxiliary
-- validation, then INDEPENDENT fixed-code replacement validation.
def currentCnfPythonCacheMissSourceProgram : CurrentCnfPythonCacheMissProgram :=
  .fixedNoAux (.ifNoAux .checkFixed
    (.jointOneAux (.checkJoint (.fixedReplacement .checkFixed))))

theorem current_cnf_python_cache_miss_eval_checked (n : Nat) (f : Assignment n → Bool)
    (fixed : List Nat → CurrentCnfPythonFixedReturn) (jointBackend : Option CurrentCnfPythonJointPacket)
    (program : CurrentCnfPythonCacheMissProgram) (coefficients : CurrentCnfPythonFixedReturn)
    (codes : List Nat) (joint : Option CurrentCnfPythonJointPacket)
    (events : List CurrentCnfPythonCacheBackendEvent) (packet : CnfCheckedCachePacket n)
    (origin : Option CurrentCnfPythonJointPacket)
    (success : (currentCnfPythonCacheMissEval n f fixed jointBackend program coefficients codes joint events).1 =
      some (packet, origin)) :
    packet.2.2.2 = f ∧ cnfCheckedCachePacketCheck packet = true := by
  induction program generalizing coefficients codes joint events with
  | fail => cases success
  | checkFixed =>
      cases coefficients with
      | missing => cases success
      | invalid => cases success
      | integers raw =>
          by_cases valid : ilpFixedReturnCheck raw codes.get f = true
          · simp only [currentCnfPythonCacheMissEval, valid, ite_true, Option.some.injEq] at success
            obtain ⟨rfl, rfl⟩ := success
            exact ⟨rfl, valid⟩
          · simp only [currentCnfPythonCacheMissEval, valid] at success
            cases success
  | fixedNoAux next ih => exact ih _ _ _ _ success
  | ifNoAux yes no yesIH noIH =>
      cases coefficients with
      | missing => exact noIH _ _ _ _ success
      | invalid => exact yesIH _ _ _ _ success
      | integers raw => exact yesIH _ _ _ _ success
  | jointOneAux next ih => exact ih _ _ _ _ success
  | checkJoint next ih =>
      cases checked : currentCnfPythonCacheJointCheck n f joint with
      | none => simp only [currentCnfPythonCacheMissEval, checked] at success; cases success
      | some result =>
          simp only [currentCnfPythonCacheMissEval, checked] at success
          exact ih _ _ _ _ success
  | fixedReplacement next ih => exact ih _ _ _ _ success

def currentCnfPythonCacheMissOffer (n : Nat) (f : Assignment n → Bool)
    (fixed : List Nat → CurrentCnfPythonFixedReturn) (joint : Option CurrentCnfPythonJointPacket) :
    Option (CnfCheckedCachePacket n) :=
  (currentCnfPythonCacheMissEval n f fixed joint currentCnfPythonCacheMissSourceProgram
    .missing [] none []).1.map Prod.fst

theorem current_cnf_python_cache_miss_offer_checked (n : Nat) (f : Assignment n → Bool)
    (fixed : List Nat → CurrentCnfPythonFixedReturn) (joint : Option CurrentCnfPythonJointPacket)
    (packet : CnfCheckedCachePacket n)
    (success : currentCnfPythonCacheMissOffer n f fixed joint = some packet) :
    cnfCheckedCachePacketKey packet = cnfNaryTruthMask n f ∧
      cnfCheckedCachePacketCheck packet = true := by
  obtain ⟨pair, returned, equal⟩ := Option.map_eq_some_iff.mp success
  obtain ⟨p, origin⟩ := pair
  dsimp only at equal
  subst packet
  obtain ⟨target, checked⟩ := current_cnf_python_cache_miss_eval_checked n f fixed joint
    currentCnfPythonCacheMissSourceProgram .missing [] none [] p origin returned
  exact ⟨congrArg (cnfNaryTruthMask n) target, checked⟩

theorem current_cnf_python_cache_miss_no_aux_trace (n : Nat) (f : Assignment n → Bool)
    (fixed : List Nat → CurrentCnfPythonFixedReturn) (joint : Option CurrentCnfPythonJointPacket)
    (raw : List Int) (available : fixed [] = .integers raw) :
    currentCnfPythonCacheMissEval n f fixed joint currentCnfPythonCacheMissSourceProgram
      .missing [] none [] =
      (if ilpFixedReturnCheck raw (List.get ([] : List Nat)) f then
        some (⟨0, List.get ([] : List Nat), raw, f⟩, none) else none, [.fixed []]) := by
  simp only [currentCnfPythonCacheMissSourceProgram, currentCnfPythonCacheMissEval,
    available, List.nil_append]
  split <;> rfl

theorem current_cnf_python_cache_miss_invalid_no_aux_trace (n : Nat) (f : Assignment n → Bool)
    (fixed : List Nat → CurrentCnfPythonFixedReturn) (joint : Option CurrentCnfPythonJointPacket)
    (invalid : fixed [] = .invalid) :
    currentCnfPythonCacheMissEval n f fixed joint currentCnfPythonCacheMissSourceProgram
      .missing [] none [] = (none, [.fixed []]) := by
  simp only [currentCnfPythonCacheMissSourceProgram, currentCnfPythonCacheMissEval,
    invalid, List.nil_append]

theorem current_cnf_python_cache_miss_joint_failure_trace (n : Nat) (f : Assignment n → Bool)
    (fixed : List Nat → CurrentCnfPythonFixedReturn) (joint : Option CurrentCnfPythonJointPacket)
    (missing : fixed [] = .missing) (failed : currentCnfPythonCacheJointCheck n f joint = none) :
    currentCnfPythonCacheMissEval n f fixed joint currentCnfPythonCacheMissSourceProgram
      .missing [] none [] = (none, [.fixed [], .jointOneAux]) := by
  simp only [currentCnfPythonCacheMissSourceProgram, currentCnfPythonCacheMissEval,
    missing, failed, List.nil_append]
  rfl

theorem current_cnf_python_cache_miss_invalid_replacement_trace (n : Nat) (f : Assignment n → Bool)
    (fixed : List Nat → CurrentCnfPythonFixedReturn) (joint : Option CurrentCnfPythonJointPacket)
    (raw codes : List Int) (missing : fixed [] = .missing)
    (accepted : currentCnfPythonCacheJointCheck n f joint = some (raw, codes))
    (invalid : fixed (codes.map Int.toNat) = .invalid) :
    currentCnfPythonCacheMissEval n f fixed joint currentCnfPythonCacheMissSourceProgram
      .missing [] none [] = (none, [.fixed [], .jointOneAux, .fixed (codes.map Int.toNat)]) := by
  simp only [currentCnfPythonCacheMissSourceProgram, currentCnfPythonCacheMissEval,
    missing, accepted, invalid, List.nil_append]
  rfl

-- Int.toNat does not alter the original joint return codes: successful full
-- candidate validation already derives one nonnegative encoded Boolean word.
theorem current_cnf_python_cache_joint_code_codec (n : Nat) (f : Assignment n → Bool)
    (joint : Option CurrentCnfPythonJointPacket) (result : List Int × List Int)
    (success : currentCnfPythonCacheJointCheck n f joint = some result) :
    result.2.length = 1 ∧ ∀ code ∈ result.2, 0 ≤ code := by
  cases joint with
  | none => cases success
  | some metadata =>
      obtain ⟨status, solutions, values⟩ := metadata
      by_cases negative : solutions < 0
      · simp only [currentCnfPythonCacheJointCheck, negative, ite_true] at success
        cases success
      · have accepted : olderPackedBackendCheckedReturn (m := 1)
            (currentCnfPythonOneAuxBound n) none [] [] none f status solutions.toNat values =
              some result := by
          simpa only [currentCnfPythonCacheJointCheck, negative, ite_false] using success
        obtain ⟨q, g, _, exactResult⟩ := older_packed_backend_checked_return_contract
          (currentCnfPythonOneAuxBound n) none [] [] none f status solutions.toNat values result accepted
        rw [exactResult]
        constructor
        · simp only [List.length_map, List.length_finRange]
        · intro code member
          obtain ⟨j, _, equal⟩ := List.mem_map.mp member
          rw [←equal]
          exact Int.natCast_nonneg _

end CryptoQUBO
