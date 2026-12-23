"""Regression checks of delivered numerical tables, not a physical device validation."""
import json,csv
from fractions import Fraction
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'; r=json.loads((D/'r2_results.json').read_text()); c=json.loads((D/'r2_certificate.json').read_text()); i=json.loads((D/'r2_interfaces.json').read_text())
assert all(v['converged'] and v['res_V']<1e-10 and v['neutral_rel']<1e-14 for v in r['midIR_hartree']+[r['THz']['hartree']]);assert max(v['balance_relative_error'] for v in r['lo'])<1e-12;assert max(v['quadrature_relative_error'] for v in r['lo'])<1e-10
assert all(v['density_res']<1e-10 and v['min_rho_eig']>0 and abs(v['current_sum_A'])<1e-20 and v['probe_flux_max']<1e-12 and v['spectral_identity_max']<1e-10 for v in r['negf']);assert all(v['disp_res']<1e-10 for v in r['waveguide'].values());assert all(v['trace']<0 and v['det']>0 and max(v['eigs_real'])<0 for v in r['optothermal']);assert r['tolerances']['cases']==44
lo,hi=Fraction(c['lower_exact']),Fraction(c['upper_exact']);assert Fraction('0.52864816412915270')<=lo<=hi<=Fraction('0.52864816412915298');assert hi-lo<Fraction(1,10**15);assert r['poly_agreement_max']<1e-10
rows=list(csv.DictReader((D/'r2_integrated_grid.csv').open()));assert len(rows)==i['integrated']['accepted']==411;assert all(float(v['J'])<=5 and float(v['slope'])>0 and abs(float(v['heat'])+float(v['P'])-float(v['Pin']))<1e-10 and abs(float(v['res_K']))<1e-7 for v in rows);assert abs(max(float(v['WPE']) for v in rows)-i['integrated']['best']['WPE'])<1e-15
print('PASS: Hartree neutrality/residual, thermal LO reciprocity/quadrature, finite NEGF conservation/positivity, TM dispersion, reduced Jacobian, exact rational optimum enclosure, process scan, integrated thermal root/energy ledger.')
