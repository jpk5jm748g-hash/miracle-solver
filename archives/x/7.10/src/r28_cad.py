#!/usr/bin/env python3
"""Generate exact-surface STEP (floating CAD kernel tolerance), not a production drawing."""
from pathlib import Path
from math import atan,degrees,pi
import json, itertools
import cadquery as cq
root=Path(__file__).resolve().parents[1]; dest=root/'cad';dest.mkdir(exist_ok=True)
L=10.;R=2*L;a=.5*L;theta=degrees(atan(1/16))
wire=cq.Wire.makeCircle(a,(R,0,0),(0,0,1))
axis=(0,-1,0)
def sector(start,sweep):
    return cq.Solid.revolve(wire,[],sweep,(0,0,0),axis).rotate((0,0,0),axis,start)
parts={'upper_body':sector(theta,180-2*theta),'lower_body':sector(180+theta,180-2*theta),'connector_right':sector(-theta,2*theta),'connector_left':sector(180-theta,2*theta)}
ports={'upper_port_region':cq.Solid.makeBox(L/4,L/4,L/8,(L*15/8,-L/8,L/4)),'lower_port_region':cq.Solid.makeBox(L/4,L/4,L/8,(L*15/8,-L/8,-L*3/8))}
assert all(s.isValid() for s in [*parts.values(),*ports.values()])
volumes={k:v.Volume() for k,v in parts.items()}; ref=2*pi*pi*R*a*a
assert abs(sum(volumes.values())-ref)<1e-5
intersections={a+'__'+b:abs(parts[a].intersect(parts[b]).Volume()) for a,b in itertools.combinations(parts,2)}
assert max(intersections.values())<1e-6
port_error={p:abs(s.Volume()-s.intersect(parts[p.split('_')[0]+'_body']).Volume()) for p,s in ports.items()}; assert max(port_error.values())<1e-7
assembly=cq.Assembly(name='R28_embedded_torus'); colors=[cq.Color(.30,.55,.78),cq.Color(.42,.67,.83),cq.Color(.85,.53,.23),cq.Color(.85,.53,.23)]
for (name,s),color in zip(parts.items(),colors):assembly.add(s,name=name,color=color)
assembly.save(str(dest/'R28_embedded_assembly.step'))
for name,s in ports.items():cq.exporters.export(s,str(dest/(name+'.step')))
readback=cq.importers.importStep(str(dest/'R28_embedded_assembly.step'));solids=readback.solids().vals();assert len(solids)==4 and all(s.isValid() for s in solids)
assert abs(sum(s.Volume() for s in solids)-ref)<1e-5
report={'scope':'CAD kernel numerical validation only; analytic nonintersection proved separately; not production tolerances or attachment FEA','units':'mm','R':R,'a':a,'theta_degrees':theta,'volume_mm3':volumes,'volume_sum':sum(volumes.values()),'reference_volume':ref,'intersection_volume_mm3':intersections,'port_containment_error_mm3':port_error,'STEP_readback_solids':len(solids)}
(root/'results'/'r28_cad.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
