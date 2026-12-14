"""Public generic rectangular chamber: no private project data.
Steady Boussinesq RANS, independent fresh-air and distributed ceiling recirculation patches.
All geometry is an independently specified reproducible benchmark, not a site survey.
"""
from pathlib import Path
import math, json
def header(cls,name): return 'FoamFile\n{version 2.0; format ascii; class '+cls+'; object '+name+';}\n'
def write(p,cls,name,body):
    (p/name).write_text(header(cls,name)+body+'\n')
def field(p,name,dim,internal,bc,vec=False):
    write(p,'volVectorField' if vec else 'volScalarField',name,'dimensions '+dim+';\ninternalField uniform '+str(internal)+';\nboundaryField {\n'+''.join(k+' { '+v+' }\n' for k,v in bc.items())+'}\n')
def build(tag,h,opening,flow,Tin,source,Tr,Qr,side):
    root=Path('evidence')/tag
    for q in ['system','constant','0']: (root/q).mkdir(parents=True,exist_ok=True)
    sys,con,zero=[root/q for q in ['system','constant','0']]
    # Cartesian block boundaries resolve every ceiling face, not just its center.
    xs=[0,20]; ys=[0,10]
    inlet=[]; outlet=[]
    for x in [2.5,7.5,12.5,17.5]:
        for y,yr in [(2.5,.5),(7.5,9.5)]:
            inlet.append((x-opening/2,x+opening/2,y-opening/2,y+opening/2))
            outlet.append((x-.2,x+.2,yr-.2,yr+.2))
    recin=[(x-1.5,x+1.5,y-1.75,y+1.75) for x in [5,15] for y in [3.,7.]]
    recout=[(x-1.5,x+1.5,y-.4,y+.4) for x in [5,15] for y in [.65,9.35]]
    for a,b,c,d in inlet+outlet+recin+recout: xs.extend([a,b]);ys.extend([c,d])
    xs=sorted(set(xs));ys=sorted(set(ys));nx=len(xs);ny=len(ys)
    def ix(i,j,k):return k*nx*ny+j*nx+i
    def inside(x,y,rects):return any(a<x<b and c<y<d for a,b,c,d in rects)
    verts=[(x,y,z) for z in [0,3] for y in ys for x in xs]
    blocks=[]; bd={k:[] for k in ['inlet','outlet','recin','recout','walls']}
    for j in range(ny-1):
        for i in range(nx-1):
            a,b,c,d=[ix(i,j,0),ix(i+1,j,0),ix(i+1,j+1,0),ix(i,j+1,0)]
            e,f,g,k=[ix(i,j,1),ix(i+1,j,1),ix(i+1,j+1,1),ix(i,j+1,1)]
            blocks.append('hex (%d %d %d %d %d %d %d %d) (%d %d %d) simpleGrading (1 1 1)'%(a,b,c,d,e,f,g,k,max(1,math.ceil((xs[i+1]-xs[i])/h)),max(1,math.ceil((ys[j+1]-ys[j])/h)),math.ceil(3/h)))
            xc,yc=(xs[i]+xs[i+1])/2,(ys[j]+ys[j+1])/2
            bd['inlet' if inside(xc,yc,inlet) else 'outlet' if inside(xc,yc,outlet) else 'recin' if inside(xc,yc,recin) else 'recout' if inside(xc,yc,recout) else 'walls'].append((e,f,g,k))
            bd['walls'].append((a,d,c,b))
            if i==0:bd['walls'].append((a,e,k,d))
            if i==nx-2:bd['walls'].append((b,c,g,f))
            if j==0:bd['walls'].append((a,b,f,e))
            if j==ny-2:bd['walls'].append((d,k,g,c))
    def fmt(v):return '('+' '.join(str(x) for x in v)+')'
    body='convertToMeters 1;\nvertices (\n'+'\n'.join(map(fmt,verts))+'\n);\nblocks (\n'+'\n'.join(blocks)+'\n);\nedges ();\nboundary (\n'
    for name,faces in bd.items():body+=name+' { type '+('wall' if name=='walls' else 'patch')+'; faces (\n'+'\n'.join(map(fmt,faces))+'\n); }\n'
    write(sys,'dictionary','blockMeshDict',body+');\nmergePatchPairs ();')
    write(sys,'dictionary','controlDict','application buoyantBoussinesqSimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1200; deltaT 1; writeControl timeStep; writeInterval 600; purgeWrite 0; writeFormat ascii; writePrecision 10; writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;')
    write(sys,'dictionary','fvSchemes','ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; div(phi,U) bounded Gauss upwind; div(phi,T) bounded Gauss upwind; div(phi,k) bounded Gauss upwind; div(phi,epsilon) bounded Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; } laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; } wallDist { method meshWave; }')
    write(sys,'dictionary','fvSolution','solvers { p_rgh { solver GAMG; tolerance 1e-8; relTol 0.02; smoother GaussSeidel; } "(U|k|epsilon|T)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0.05; } } SIMPLE { nNonOrthogonalCorrectors 0; } relaxationFactors { fields { p_rgh 0.12; } equations { U 0.25; k 0.35; epsilon 0.35; T 0.5; } }')
    write(con,'dictionary','transportProperties','transportModel Newtonian; nu [0 2 -1 0 0 0 0] 1.5e-5; beta [0 0 0 -1 0 0 0] 0.00335; TRef [0 0 0 1 0 0 0] 298.15; Pr [0 0 0 0 0 0 0] 0.71; Prt [0 0 0 0 0 0 0] 0.85; rhoCpRef [1 -1 -2 -1 0 0 0] 1206;')
    write(con,'dictionary','turbulenceProperties','simulationType RAS; RAS { RASModel kEpsilon; turbulence on; printCoeffs on; }')
    Ur=Qr/(4*3*3.5);Vr=Qr/(4*3*.8);U=flow/(8*opening*opening);k=1.5*(.05*U)**2;eps=.09**.75*k**1.5/(.07*opening)
    field(zero,'U','[0 1 -1 0 0 0 0]','(0 0 0)',{'inlet':f'type fixedValue; value uniform (0 0 {-U});','outlet':'type pressureInletOutletVelocity; value uniform (0 0 0);','recin':f'type fixedValue; value uniform (0 0 {-Ur});','recout':f'type fixedValue; value uniform (0 0 {Vr});','walls':'type noSlip;'},True)
    field(zero,'p_rgh','[0 2 -2 0 0 0 0]',0,{'inlet':'type fixedFluxPressure; value uniform 0;','outlet':'type fixedValue; value uniform 0;','recin':'type fixedFluxPressure; value uniform 0;','recout':'type fixedFluxPressure; value uniform 0;','walls':'type fixedFluxPressure; value uniform 0;'})
    field(zero,'k','[0 2 -2 0 0 0 0]',k,{'inlet':f'type fixedValue; value uniform {k};','outlet':f'type inletOutlet; inletValue uniform {k}; value uniform {k};','recin':f'type fixedValue; value uniform {k};','recout':'type zeroGradient;','walls':f'type kqRWallFunction; value uniform {k};'})
    field(zero,'epsilon','[0 2 -3 0 0 0 0]',eps,{'inlet':f'type fixedValue; value uniform {eps};','outlet':f'type inletOutlet; inletValue uniform {eps}; value uniform {eps};','recin':f'type fixedValue; value uniform {eps};','recout':'type zeroGradient;','walls':f'type epsilonWallFunction; value uniform {eps};'})
    field(zero,'nut','[0 2 -1 0 0 0 0]',0,{'inlet':'type calculated; value uniform 0;','outlet':'type calculated; value uniform 0;','recin':'type calculated; value uniform 0;','recout':'type calculated; value uniform 0;','walls':'type nutkWallFunction; value uniform 0;'})
    (root/'inputs.json').write_text(json.dumps(dict(box_m=[20,10,3],inlet_rectangles=inlet,outlet_rectangles=outlet,flow_m3_s=flow,opening_m=opening,nu=1.5e-5,nominal_max_cell_m=h),indent=2))
    write(con,'uniformDimensionedVectorField','g','dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);')
    write(con,'dictionary','radiationProperties','radiationModel none; radiation off;')
    nz=math.ceil(3/h); nlayer=math.ceil(.2*nz); thickness=3*nlayer/nz
    zlo,zhi=(0.,thickness) if side=='lower' else (3-thickness,3.)
    write(sys,'dictionary','topoSetDict',f'actions ( {{ name thermalLayer; type cellSet; action new; source boxToCell; sourceInfo {{ box (0 0 {zlo}) (20 10 {zhi}); }} }} );')
    vsource=-source*3/thickness
    write(con,'dictionary','fvOptions','background { type scalarSemiImplicitSource; active true; scalarSemiImplicitSourceCoeffs { selectionMode all; volumeMode specific; injectionRateSuSp { T ('+str(source)+' 0); } } } emitter { type scalarSemiImplicitSource; active true; scalarSemiImplicitSourceCoeffs { selectionMode cellSet; cellSet thermalLayer; volumeMode specific; injectionRateSuSp { T ('+str(vsource)+' 0); } } }')
    field(zero,'T','[0 0 0 1 0 0 0]',296.15,{'inlet':f'type fixedValue; value uniform {Tin};','outlet':f'type inletOutlet; inletValue uniform {Tin}; value uniform {Tin};','recin':f'type fixedValue; value uniform {Tr};','recout':'type zeroGradient;','walls':'type zeroGradient;'})
    field(zero,'alphat','[0 2 -1 0 0 0 0]',0,{'inlet':'type calculated; value uniform 0;','outlet':'type calculated; value uniform 0;','recin':'type calculated; value uniform 0;','recout':'type calculated; value uniform 0;','walls':'type fixedValue; value uniform 0;'})
    d=json.loads((root/'inputs.json').read_text());d.update(inlet_T_K=Tin,uniform_T_source_K_s=source,recirc_T_K=Tr,recirc_flow_m3_s=Qr,recirc_in=recin,recirc_out=recout,layer_z_m=[zlo,zhi],layer_source_K_s=vsource,model='steady Boussinesq RANS; balanced background and lower or upper volumetric thermal forcing; ideal neutral air inlets; not actual terminal geometry');(root/'inputs.json').write_text(json.dumps(d,indent=2))
for label,source,side in [('low_heat',-.03,'lower'),('high_cool',.03,'upper')]:
    for grid,h in [('medium',.45),('fine',.30)]:
        build(f'room_{label}_{grid}',h,.8,.54,296.15,source,296.15,4.0,side)
