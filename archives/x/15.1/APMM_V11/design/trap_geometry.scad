// APMM V10 conceptual electrode assembly, millimetres. Not a released machining drawing.
// All electrical conductors are separate parts. Ground enclosure is only a field-domain envelope.
$fn=100;
module rod(cx,cy,zlo,zhi) {translate([cx,cy,(zlo+zhi)/2]) cylinder(r=.86,h=zhi-zlo,center=true);}
module gate(z) {translate([0,0,z]) difference(){cylinder(r=4.5,h=.5,center=true);cylinder(r=2.5,h=.6,center=true);}}
for (a=[0,90,180,270]) {
  cx=1.61*cos(a);cy=1.61*sin(a);
  color((a==0||a==180)?"RoyalBlue":"DarkOrange") rod(cx,cy,-1.875,1.875);
  color("Gold") rod(cx,cy,-3.75,-2.125);
  color("Gold") rod(cx,cy,2.125,3.75);
}
color("Silver") gate(-4.5);
color("Silver") gate(4.5);
// Keep-out: grounded rectangular model boundary x,y=+-6, z=+-10 mm.
// Ceramic supports, feedthroughs, optical ports and assembly fasteners require detailed fit/field co-design.
