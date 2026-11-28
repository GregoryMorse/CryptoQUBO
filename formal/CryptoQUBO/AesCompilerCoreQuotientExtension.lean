module
public import CryptoQUBO.AesCompilerCoreInverseBridge
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
namespace CryptoQUBO

/-- Independent quotient blocks can be filled simultaneously without changing support bits. -/
theorem xag_joint_factor_extension {n m : Nat} (f : Fin m → XagMaterializedFactor n)
    (hinj : Function.Injective (fun s : (r : Fin m) × Fin (registerWidth ((f r).support.length/2)) =>
      (f s.1).quotient s.2))
    (hdis : ∀ r i, i ∈ (f r).support → ∀ s j, (f s).quotient j ≠ i)
    (z : Assignment n) :
    ∃ t : Assignment n,
      (∀ i, (∀ r j, (f r).quotient j ≠ i) → t i = z i) ∧
      (∀ r, affineEval (xagFactorAffine (f r)) t = bit (xagFactorParity (f r) z)) := by
  classical
  let Slot := (r : Fin m) × Fin (registerWidth ((f r).support.length/2))
  let port : Slot → Fin n := fun s => (f s.1).quotient s.2
  have hw (r : Fin m) := xag_materialized_register_witness (f r).support.length
    (xagSupportPopulation (f r).support z) (xag_support_population_bound _ z) (f r).constant
  let bits (s : Slot) : Bool := (hw s.1).choose s.2
  let t : Assignment n := fun i => if h : ∃ s : Slot, port s = i then bits h.choose else z i
  have ht (s : Slot) : t (port s) = bits s := by
    have h : ∃ u : Slot, port u = port s := ⟨s,rfl⟩
    have he : h.choose = s := hinj h.choose_spec
    simp only [t,dite_eq_left h,he]
  have hk (i : Fin n) (h : ∀ r j, (f r).quotient j ≠ i) : t i = z i := by
    have hn : ¬ ∃ s : Slot, port s = i := by
      rintro ⟨⟨r,j⟩,he⟩
      exact h r j he
    simp only [t,dite_eq_right hn]
  refine ⟨t,hk,?_⟩
  intro r
  have hp : xagSupportPopulation (f r).support t = xagSupportPopulation (f r).support z := by
    unfold xagSupportPopulation
    congr 1
    apply List.map_congr_left
    intro i hi
    rw [hk i (hdis r i hi)]
  have hq : (fun j => t ((f r).quotient j)) = (hw r).choose := by
    funext j
    exact ht ⟨r,j⟩
  have hz := (hw r).choose_spec
  have he : affineEval (xagFactorAffine (f r)) t =
      xagMaterializedValue (xagSupportPopulation (f r).support z)
        (binaryValue (registerWidth ((f r).support.length/2)) (hw r).choose) (f r).constant := by
    rw [xag_factor_affine_eval,xagFactorValue,hp,xagFactorQuotient,hq]
  have hb := (adjacentPenalty_zero_iff _ 0).mp hz.1
  have hr := xag_integer_bit_reconstruction _ (by simpa only [Int.zero_add] using hb)
  rw [hz.2] at hr
  rw [he,← hr]
  congr 1
  unfold xagFactorParity
  rw [xag_support_population_parity]
  cases xagSupportParity (f r).support z <;> rfl

def aesCoreAllFactor (r : Fin 18) : XagMaterializedFactor 79 :=
  (aesCorePlanCache ++ aesCorePlanOutputFactors).get ⟨r.val,by change r.val < 18;exact r.isLt⟩

theorem aes_core_quotient_distinct :
    ∀ r s : Fin 18, ∀ j : Fin (registerWidth ((aesCoreAllFactor r).support.length/2)),
      ∀ k : Fin (registerWidth ((aesCoreAllFactor s).support.length/2)),
      (aesCoreAllFactor r).quotient j = (aesCoreAllFactor s).quotient k →
        r = s ∧ j.val = k.val := by
  decide +kernel

theorem aes_core_quotient_injective :
    Function.Injective (fun s : (r : Fin 18) ×
      Fin (registerWidth ((aesCoreAllFactor r).support.length/2)) =>
      (aesCoreAllFactor s.1).quotient s.2) := by
  rintro ⟨r,j⟩ ⟨s,k⟩ h
  obtain ⟨hrs,hjk⟩ := aes_core_quotient_distinct r s j k h
  subst s
  have hj : j = k := Fin.ext hjk
  subst k
  rfl

theorem aes_core_quotient_support_disjoint :
    ∀ r : Fin 18, ∀ i ∈ (aesCoreAllFactor r).support,
      ∀ s : Fin 18, ∀ j, (aesCoreAllFactor s).quotient j ≠ i := by
  decide +kernel

theorem aes_core_quotient_exact_ports :
    ∀ i : Fin 79, (∀ r : Fin 18, ∀ j, (aesCoreAllFactor r).quotient j ≠ i) ↔
      i.val ∉ aesCorePlanQuotientPorts := by
  decide +kernel

/-- ONE common extension for all ten cached and eight output factors;all other bits fixed. -/
theorem aes_core_simultaneous_quotient_extension (z : Assignment 79) :
    ∃ t : Assignment 79,
      (∀ i, i.val ∉ aesCorePlanQuotientPorts → t i = z i) ∧
      (∀ r : Fin 18, affineEval (xagFactorAffine (aesCoreAllFactor r)) t =
        bit (xagFactorParity (aesCoreAllFactor r) z)) := by
  obtain ⟨t,hk,hf⟩ := xag_joint_factor_extension aesCoreAllFactor
    aes_core_quotient_injective aes_core_quotient_support_disjoint z
  exact ⟨t,fun i hi => hk i ((aes_core_quotient_exact_ports i).mpr hi),hf⟩

end CryptoQUBO
