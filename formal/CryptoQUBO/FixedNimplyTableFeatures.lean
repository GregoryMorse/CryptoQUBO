module
public import CryptoQUBO.FixedTableSupportCore
public import Mathlib.Data.Fin.VecNotation
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 10000
set_option maxHeartbeats 0
namespace CryptoQUBO
def fixedNimplyFeatures : TableFeature := ![![0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], ![0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 1], ![0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1], ![0, 0, 1, 1, 0, 0, 0, 0, 0, 1, 1], ![0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1], ![0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 1], ![0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 1], ![0, 1, 1, 1, 0, 0, 0, 1, 1, 1, 1], ![1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1], ![1, 0, 0, 1, 0, 0, 1, 0, 0, 0, 1], ![1, 0, 1, 0, 0, 1, 0, 0, 0, 0, 1], ![1, 0, 1, 1, 0, 1, 1, 0, 0, 1, 1], ![1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 1], ![1, 1, 0, 1, 1, 0, 1, 0, 1, 0, 1], ![1, 1, 1, 0, 1, 1, 0, 1, 0, 0, 1], ![1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]]

end CryptoQUBO
