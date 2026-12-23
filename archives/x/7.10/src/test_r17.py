from r17_hardseam_vector_ritz import audit_symbolic, audit_finite
s=audit_symbolic(); f=audit_finite()
assert 0 < s['E_z_float'] < s['E_xy_float']
assert len(f['samples'])==6
print('R17 symbolic and independent finite penalty tests PASS')
