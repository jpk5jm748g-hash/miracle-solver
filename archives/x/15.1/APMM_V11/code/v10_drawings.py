from pathlib import Path
import ezdxf
P=Path(__file__).resolve().parents[1]
d=ezdxf.new('R2010'); d.units=4; m=d.modelspace()
for name,col in [('RF_A',5),('RF_B',30),('END_GATE',2),('GROUND',8),('CENTER',7),('DIM',7)]:d.layers.new(name,dxfattribs={'color':col})
def txt(p,s,h=.35):m.add_text(s,dxfattribs={'insert':p,'height':h,'layer':'DIM'})
def rect(x,y,w,h,lay):m.add_lwpolyline([(x,y),(x+w,y),(x+w,y+h),(x,y+h)],close=True,dxfattribs={'layer':lay})
rect(-6,-6,12,12,'GROUND')
for x,y,l in [(1.61,0,'RF_A'),(-1.61,0,'RF_A'),(0,1.61,'RF_B'),(0,-1.61,'RF_B')]:m.add_circle((x,y),.86,dxfattribs={'layer':l})
m.add_circle((0,0),.75,dxfattribs={'layer':'CENTER'});txt((-6,6.6),'A-A: RF cross section (mm)');txt((-6,-7),'r0=0.75; rods DIA1.72; centers +/-1.61; enclosure 12 x 12')
# Elevation z horizontally, x vertically, shifted +24 mm.
o=24;rect(o-10,-6,20,12,'GROUND')
for sg in [-1,1]:
 for a,b,l in [(-3.75,-2.125,'END_GATE'),(-1.875,1.875,'RF_A'),(2.125,3.75,'END_GATE')]:rect(o+a,sg*1.61-.86,b-a,1.72,l)
 for zp in [-4.5,4.5]:rect(o+zp-.25,(2.5 if sg==1 else -4.5),.5,2,'END_GATE')
m.add_line((o-10,0),(o+10,0),dxfattribs={'layer':'CENTER'});txt((o-10,6.6),'B-B: axial x-z section (mm)');txt((o-10,-7),'center 3.75; end 1.625; gap .25; ring OD9 ID5 t.5');txt((o-10,-7.65),'Concept only: supports, tolerances, ports and feedthroughs TBD.')
d.saveas(P/'design/trap_sections.dxf')
