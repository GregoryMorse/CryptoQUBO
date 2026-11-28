from scripts.generate_affine_dyadic_cache import payload, summary


def test_affine_dyadic_cache_frontier_metrics():
  data = payload(7, 10)
  observed = {
    row["modulus"]: (row["variables"], row["max_abs_coefficient"])
    for row in data["entries"]
  }
  assert observed == {
    128: (13, 3),
    256: (16, 2),
    512: (20, 3),
    1024: (24, 4),
  }
  rendered = summary(data)
  assert "n=512 k=1" in rendered
  assert "vars=20 aux=0 max|Q|=3" in rendered


def test_affine_dyadic_maxq2_alternative():
  data = payload(8, 11, maxq2=True)
  observed = {
    row["modulus"]: (
      row["variables"], row["auxiliary_bits"],
      row["max_abs_coefficient"],
    )
    for row in data["entries"]
  }
  assert observed == {
    256: (16, 0, 2),
    512: (20, 0, 2),
    1024: (24, 0, 2),
    2048: (29, 22, 2),
  }


def test_balanced_finite4096_cache_retains_offsets_and_zero_auxiliary_cost():
  row=payload(12,12)["entries"][0]
  assert (row["variables"],row["auxiliary_bits"],row["max_abs_coefficient"])==(35,0,3)
  assert (row["left_offset"],row["right_offset"])==(1,1)
  assert row["nonzero_coefficients"]==110
  assert len(row["zero_witnesses"])==2048
  assert "coefficient-balanced" in row["construction"]
