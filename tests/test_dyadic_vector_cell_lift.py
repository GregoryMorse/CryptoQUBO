from scripts.derive_dyadic_vector_cell_lift import xor_library,xor_table,remove_constant_zero_ports
from scripts.probe_dyadic_joint_orbit_lift import geometry,certificate,small_control


def test_finite_three_input_xor_output_universality_modulo_affine():
    library=xor_library()
    assert len(library)==254
    assert set(range(256))-set(library)=={105,150}
    assert all(xor_table(cell.code)==truth for truth,cell in library.items())


def test_constant_port_binding_preserves_complete_inverse_coverage():
    g=geometry(small_control(),1)
    # Extra correction digit s=0 is unnecessary but not a hidden auxiliary.
    leaf=certificate(g,(0,0),(0,1,0,0))
    reduced=remove_constant_zero_ports(leaf)
    assert reduced['variables']==2 and reduced['verification']['unit_pairs']==4
    assert reduced['metrics']['maxQ']==0
    assert reduced['exact_constant_zero_ports_removed']==[dict(physical_index_at_removal=1,fixed_value=0)]
