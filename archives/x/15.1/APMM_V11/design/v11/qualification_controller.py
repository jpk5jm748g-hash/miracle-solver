"""Pure logical release contract, not hardware firmware."""
from dataclasses import dataclass
@dataclass(frozen=True)
class Record:
    identity_ok: bool
    state_ok: bool
    qnd_qualified: bool
    transfer_qualified: bool
    storage_qualified: bool
    calibration_current: bool
    interlocks_ok: bool
    assay_destructive: bool
    readout_age_s: float
    age_limit_s: float

def release(r):
    return (r.interlocks_ok and r.identity_ok and r.state_ok and r.qnd_qualified
            and r.transfer_qualified and r.storage_qualified and r.calibration_current
            and not r.assay_destructive and 0 <= r.readout_age_s <= r.age_limit_s)
if __name__=='__main__':
    from itertools import product
    import math
    n=0; accept=0
    for b in product((False,True),repeat=8):
        for age in (-1.,0.,.1,.1001,float('inf'),float('nan')):
            r=Record(*b,age,.1); a=release(r);n+=1;accept+=a
            assert a== (all(b[:7]) and not b[7] and age in (0.,.1))
    print(f'PASS {n} exhaustive logic scenarios, {accept} valid releases; no hardware IO.')
