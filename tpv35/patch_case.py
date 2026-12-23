"""Set element size and 18 s duration in the upstream TPV35 case.
argv: case_dir  n   (dx = 500/n m).  Off the 100 m grid the official mu_s and tau0 are
interpolated bilinearly, as the SCEC description prescribes.  Nothing else changes."""
import sys, re, pathlib
case, n = pathlib.Path(sys.argv[1]), int(sys.argv[2])
p = case/'user_defined_params.py'; s = p.read_text()
def sub(a, b):
    global s
    assert s.count(a) == 1, (a, s.count(a)); s = s.replace(a, b)
sub('par.term = 5.\n', 'par.term = 18.\n')
sub('par.dx = 500.\n', 'par.dx = 500./%d\n' % n)
if n > 1:
    sub('par.faultGeometrySourceDx = tools.SHIPPED_DX', 'par.faultGeometrySourceDx = None')
    sub('mu_s, tau0 = tools.faultGridForCase(par.dx, par.fx, par.fz)', '''def _bilinear(par):
    g = tools.loadInputGrid()
    def ax(v, grid):
        t = np.clip((v - grid[0])/tools.SHIPPED_DX, 0, len(grid) - 1)
        t = np.where(abs(t - np.round(t)) < 1e-7, np.round(t), t)
        i = np.minimum(np.floor(t).astype(int), len(grid) - 2); return i, t - i
    i, a = ax(par.fx, g['x']); j, b = ax(-par.fz, g['depth'])
    def f(A):
        J, I = np.meshgrid(j, i, indexing='ij'); B, A1 = np.meshgrid(b, a, indexing='ij')
        return (1-B)*((1-A1)*A[J, I] + A1*A[J, I+1]) + B*((1-A1)*A[J+1, I] + A1*A[J+1, I+1])
    return f(g['mu_s']), f(g['tau0'])
mu_s, tau0 = _bilinear(par)''')
p.write_text(s)
