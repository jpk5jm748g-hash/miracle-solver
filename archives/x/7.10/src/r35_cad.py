"""Nominal CAD for external port torus, sleeve, frame, pads, masses and rods.
STEP validates geometry only; frame rigidity, pad/rod bond, guide and damper details not FEA-certified."""
import cadquery as cq
from pathlib import Path
import math,itertools,json
root=Path(__file__).resolve().parents[1];d=json.loads((root/'results/r35_fem.json').read_text())['rows'][-1]['design'];R=20.
def tor(a):return cq.Solid.makeTorus(R,a,(0,0,0),(0,1,0))
def point(r,p):return cq.Vector(R+r*math.cos(math.radians(p)),r*math.sin(math.radians(p)),0)
def sector(r1,r2,p,f,center):
    outer=cq.Edge.makeThreePointArc(point(r2,-p),point(r2,0),point(r2,p));inner=cq.Edge.makeThreePointArc(point(r1,p),point(r1,0),point(r1,-p));wire=cq.Wire.assembleEdges([outer,cq.Edge.makeLine(point(r2,p),point(r1,p)),inner,cq.Edge.makeLine(point(r1,-p),point(r2,-p))]);return cq.Solid.revolve(wire,[],2*f,(0,0,0),(0,-1,0)).rotate((0,0,0),(0,-1,0),center-f)
body=tor(5);sleeve=tor(5.5).cut(body);shell=tor(6).cut(tor(5.5))
for phi in [90,270]:shell=shell.cut(sector(5.5,6.0,60,30,phi))
parts={'body':body,'sleeve':sleeve};terminal_ends=[];anchor=[];mass_vol=[]
# CAD steel terminal density is a design target, not verified stock material.
for i,sign in enumerate([1,-1]):
    cap=sector(5.5,6.0,30,15,90 if sign>0 else 270);stem=cq.Solid.makeCylinder(1.5,4.45,(0,0,sign*25.55),(0,0,sign));base=cap.fuse(stem);target=d['mass_kg']/7800*1e9;h=(target-base.Volume())/100;assert h>0
    block=cq.Solid.makeBox(10,10,h,(-5,-5,30 if sign>0 else -30-h));term=base.fuse(block);assert term.isValid() and len(term.Solids())==1;print("term",i,"vol",term.Volume(),"target",target,"err",term.Volume()-target,flush=True);assert abs(term.Volume()-target)<1e-3;parts[f'terminal_{i+1}']=term;mass_vol.append(term.Volume())
    end=sign*(30+h);terminal_ends.append(end);ell=d['spring_length_m'][i]*1000;anchor.append(sign*(abs(end)+ell));rad=d['lead_radius_m']*1000;parts[f'lead_{i+1}']=cq.Solid.makeCylinder(rad,100,(0,0,end),(0,0,sign));
    for k,x in enumerate([-3.5,3.5]):parts[f'spring_{i+1}_{k+1}']=cq.Solid.makeCylinder(math.sqrt(1/math.pi),ell,(x,0,end),(0,0,sign))
# Rigid-frame nominal CAD: split pad windows, two support rails and slotted anchor crossbars.
zmin,zmax=min(anchor)-2,max(anchor)+2
frame=shell
for x in [-35,32]:
    rail=cq.Solid.makeBox(3,6,zmax-zmin,(x,-3,zmin));bridge=cq.Solid.makeBox(7.5,3,3,(-33 if x<0 else 25.5,-1.5,-1.5));frame=frame.fuse(rail,bridge)
for i,z in enumerate(anchor):
    lo=z if z>0 else z-2;bar=cq.Solid.makeBox(70,12,2,(-35,-6,lo));bar=bar.cut(cq.Solid.makeCylinder(2,2,(0,0,lo),(0,0,1)));frame=frame.fuse(bar)
parts['frame']=frame
assert all(s.isValid() for s in parts.values());counts={k:len(s.Solids()) for k,s in parts.items()};assert counts['frame']==1,counts
# Touching bonded boundaries are permitted. Numerical CAD interference threshold 1e-5 mm^3.
ints={a+'__'+b:abs(parts[a].intersect(parts[b]).Volume()) for a,b in itertools.combinations(parts,2)}
print('max overlap',max(ints.values()),sorted(ints.items(),key=lambda x:x[1],reverse=True)[:4],flush=True);assert max(ints.values())<1e-5
ass=cq.Assembly(name='R35_external_ports');cols={'body':cq.Color(.28,.53,.66),'sleeve':cq.Color(.83,.68,.38),'frame':cq.Color(.28,.32,.40)}
for k,s in parts.items():ass.add(s,name=k,color=cols.get(k,cq.Color(.7,.42,.19) if k.startswith('terminal') else cq.Color(.58,.65,.72)))
fn=root/'cad/R35_external_port_assembly.step';ass.save(str(fn));back=cq.importers.importStep(str(fn)).solids().vals();assert len(back)==sum(counts.values()) and all(s.isValid() for s in back);assert abs(sum(s.Volume() for s in back)-sum(s.Volume() for s in parts.values()))<1e-4
report={'scope':__doc__,'cadquery_version':cq.__version__,'solids':counts,'volumes_mm3':{k:s.Volume() for k,s in parts.items()},'terminal_mass_kg':[v*7800/1e9 for v in mass_vol],'maximum_interference_mm3':max(ints.values()),'readback_solids':len(back),'anchor_z_mm':anchor,'terminal_end_z_mm':terminal_ends,'design':d};(root/'results/r35_cad.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
