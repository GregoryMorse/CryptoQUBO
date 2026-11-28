module
public import Mathlib.Data.Fintype.BigOperators
public import Mathlib.Data.Fintype.Prod
@[expose] public section
set_option autoImplicit false

namespace CryptoQUBO

abbrev Assignment (n : Nat) := Fin n → Bool

abbrev OlderSubstitutionTableIndex (n m : Nat) := Assignment n × Fin m

theorem older_substitution_table_variable_count (n m : Nat) :
    Fintype.card (OlderSubstitutionTableIndex n m) = 2 ^ n * m := by
  change Fintype.card ((Fin n → Bool) × Fin m) = 2 ^ n * m
  have assignments : Fintype.card (Fin n → Bool) = 2 ^ n := by
    rw [Fintype.card_fun, Fintype.card_bool, Fintype.card_fin]
  rw [Fintype.card_prod, assignments, Fintype.card_fin]

theorem older_substitution_table_assignment_count (n m : Nat) :
    Fintype.card (OlderSubstitutionTableIndex n m → Bool) = 2 ^ (2 ^ n * m) := by
  calc
    Fintype.card (OlderSubstitutionTableIndex n m → Bool) =
        Fintype.card Bool ^ Fintype.card (OlderSubstitutionTableIndex n m) :=
      Fintype.card_fun
    _ = 2 ^ (2 ^ n * m) := by
      rw [Fintype.card_bool, older_substitution_table_variable_count]

end CryptoQUBO
