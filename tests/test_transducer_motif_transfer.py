from scripts.test_transducer_motif_transfer import (
    instantiate_decoder,
    is_additive,
)


def test_instantiate_binary_machine():
    machine = {
        "transitions": (0, 0), "emissions": (0, 1),
        "terminal": (0,), "accepting_states": (0,),
    }
    table = instantiate_decoder(machine, 11, 4)
    assert table == tuple(value % 11 for value in range(16))
    assert is_additive(table, 11, 4)


def test_absorbing_state_machine_is_nonadditive():
    machine = {
        "transitions": (0, 1, 1, 1),
        "emissions": (0, -1, -2, 1),
        "terminal": (0, 1), "accepting_states": (0, 1),
    }
    table = instantiate_decoder(machine, 13, 4)
    assert not is_additive(table, 13, 4)
    assert set(range(1, 13)) <= set(table)
