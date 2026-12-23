"""Non-hardware reference state logic. No IO, no control of real hardware."""
from enum import Enum,auto
class S(Enum): SAFE=auto(); HOLD=auto(); LOAD=auto(); REACT=auto(); ASSAY=auto(); TRANSFER=auto(); FAULT=auto()
def next_state(state,*,safe,rf_ok=False,arrival=False,gate_closed=False,elapsed=False,assay=False,qualified_qnd=False,qualified_transfer=False,product_good=False):
    if not safe: return S.FAULT
    if state is S.FAULT: return S.FAULT # explicit operator reset required
    if state is S.SAFE: return S.HOLD if rf_ok else S.SAFE
    if not rf_ok: return S.FAULT
    if state is S.HOLD: return S.LOAD
    if state is S.LOAD: return S.REACT if arrival and gate_closed else S.LOAD
    if state is S.REACT and elapsed:
        if assay: return S.ASSAY
        if qualified_qnd and qualified_transfer and product_good: return S.TRANSFER
    if state in (S.ASSAY,S.TRANSFER): return S.HOLD if elapsed else state
    return state
if __name__=='__main__':
    assert next_state(S.REACT,safe=True,rf_ok=True,elapsed=True,product_good=True)==S.REACT
    assert next_state(S.REACT,safe=True,rf_ok=True,elapsed=True,assay=True)==S.ASSAY
    assert next_state(S.REACT,safe=True,rf_ok=True,elapsed=True,qualified_qnd=True,qualified_transfer=True,product_good=True)==S.TRANSFER
    for s in S: assert next_state(s,safe=False)==S.FAULT
    print('PASS: logical product gate remains closed without QND and transfer qualification; all unsafe states fault.')
