import json

from scripts.polish_cached_modular_leaf import input_certificate_sources


def test_compact_square_envelope_exposes_only_verified_sat_sources(tmp_path):
    sat = {"status": "sat", "mode": "square", "modulus": 13,
           "left_basis": [1, 2, 4, 4, 8], "right_basis": [1, 3, 9],
           "coefficients": [1, 2, 3]}
    path = tmp_path / "square_probe.json"
    path.write_text(json.dumps({
        "format": "cryptoqubo.compact-square-probe.v1",
        "records": [{"status": "sat", "input_basis": [1]}],
        "certificates": [sat, {"status": "unknown"}],
    }))
    assert input_certificate_sources(path) == [sat]


def test_modular_chart_exchange_envelope_is_polishable(tmp_path):
    sat = {'status':'sat','mode':'product','modulus':43,'target':1}
    path = tmp_path / 'chart_exchange.json'
    path.write_text(json.dumps({'format':'cryptoqubo.chart-exchange-probe.v1',
                               'certificates':[sat,{'status':'unknown'}]}))
    assert input_certificate_sources(path) == [sat]
