module
public import CryptoQUBO.CurrentCnfPythonCacheMissProgram
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- State is threaded through every decoded backend call, including unsuccessful
-- replies. Callback invocation remains lazy and uses the accepted source program.
def currentCnfPythonStatefulMissEval {St : Type} (n : Nat) (f : Assignment n → Bool)
    (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (jointBackend : St → Option CurrentCnfPythonJointPacket × St) :
    CurrentCnfPythonCacheMissProgram → St → CurrentCnfPythonFixedReturn → List Nat →
    Option CurrentCnfPythonJointPacket → List CurrentCnfPythonCacheBackendEvent →
      Option (CnfCheckedCachePacket n × Option CurrentCnfPythonJointPacket) × St ×
        List CurrentCnfPythonCacheBackendEvent
  | .fail, state, _, _, _, events => (none, state, events)
  | .checkFixed, state, coefficients, codes, joint, events =>
      match coefficients with
      | .missing | .invalid => (none, state, events)
      | .integers raw =>
          if ilpFixedReturnCheck raw codes.get f then
            (some (⟨codes.length, codes.get, raw, f⟩, joint), state, events)
          else (none, state, events)
  | .fixedNoAux next, state, _, _, _, events =>
      let reply := fixed state []
      currentCnfPythonStatefulMissEval n f fixed jointBackend next reply.2 reply.1 [] none
        (events ++ [.fixed []])
  | .ifNoAux yes no, state, coefficients, codes, joint, events =>
      match coefficients with
      | .missing => currentCnfPythonStatefulMissEval n f fixed jointBackend no state coefficients codes joint events
      | .invalid | .integers _ =>
          currentCnfPythonStatefulMissEval n f fixed jointBackend yes state coefficients codes joint events
  | .jointOneAux next, state, coefficients, codes, _, events =>
      let reply := jointBackend state
      currentCnfPythonStatefulMissEval n f fixed jointBackend next reply.2 coefficients codes reply.1
        (events ++ [.jointOneAux])
  | .checkJoint next, state, _, _, joint, events =>
      match currentCnfPythonCacheJointCheck n f joint with
      | none => (none, state, events)
      | some (_, codes) =>
          currentCnfPythonStatefulMissEval n f fixed jointBackend next state .missing
            (codes.map Int.toNat) joint events
  | .fixedReplacement next, state, _, codes, joint, events =>
      let reply := fixed state codes
      currentCnfPythonStatefulMissEval n f fixed jointBackend next reply.2 reply.1 codes joint
        (events ++ [.fixed codes])

theorem current_cnf_python_stateful_miss_checked {St : Type}
    (n : Nat) (f : Assignment n → Bool)
    (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (jointBackend : St → Option CurrentCnfPythonJointPacket × St)
    (program : CurrentCnfPythonCacheMissProgram) (state : St)
    (coefficients : CurrentCnfPythonFixedReturn) (codes : List Nat)
    (joint : Option CurrentCnfPythonJointPacket) (events : List CurrentCnfPythonCacheBackendEvent)
    (packet : CnfCheckedCachePacket n) (origin : Option CurrentCnfPythonJointPacket)
    (success : (currentCnfPythonStatefulMissEval n f fixed jointBackend program state
      coefficients codes joint events).1 = some (packet, origin)) :
    packet.2.2.2 = f ∧ cnfCheckedCachePacketCheck packet = true := by
  induction program generalizing state coefficients codes joint events with
  | fail => cases success
  | checkFixed =>
      cases coefficients with
      | missing => cases success
      | invalid => cases success
      | integers raw =>
          by_cases valid : ilpFixedReturnCheck raw codes.get f = true
          · simp only [currentCnfPythonStatefulMissEval, valid, ite_true, Option.some.injEq] at success
            obtain ⟨rfl, rfl⟩ := success
            exact ⟨rfl, valid⟩
          · simp only [currentCnfPythonStatefulMissEval, valid] at success
            cases success
  | fixedNoAux next ih => exact ih _ _ _ _ _ success
  | ifNoAux yes no iy ino =>
      cases coefficients with
      | missing => exact ino _ _ _ _ _ success
      | invalid => exact iy _ _ _ _ _ success
      | integers raw => exact iy _ _ _ _ _ success
  | jointOneAux next ih => exact ih _ _ _ _ _ success
  | checkJoint next ih =>
      cases checked : currentCnfPythonCacheJointCheck n f joint with
      | none => simp only [currentCnfPythonStatefulMissEval, checked] at success; cases success
      | some result =>
          obtain ⟨raw, nextCodes⟩ := result
          simp only [currentCnfPythonStatefulMissEval, checked] at success
          exact ih _ _ _ _ _ success
  | fixedReplacement next ih => exact ih _ _ _ _ _ success

-- A malformed non-None no-aux reply takes checkFixed and never calls the joint
-- backend; its returned state still survives the resulting failure.
theorem current_cnf_python_stateful_invalid_noaux {St : Type}
    (n : Nat) (f : Assignment n → Bool)
    (fixed : St → List Nat → CurrentCnfPythonFixedReturn × St)
    (jointBackend : St → Option CurrentCnfPythonJointPacket × St)
    (state next : St) (reply : fixed state [] = (.invalid, next)) :
    currentCnfPythonStatefulMissEval n f fixed jointBackend currentCnfPythonCacheMissSourceProgram
      state .missing [] none [] = (none, next, [.fixed []]) := by
  simp only [currentCnfPythonCacheMissSourceProgram, currentCnfPythonStatefulMissEval, reply,
    List.nil_append]

end CryptoQUBO
