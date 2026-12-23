// Parametric optical reference cells, dimensions in nanometres.
// Visual/reference geometry only; no fabrication qualification.
$fn=96;
variant="B"; // A=6/4/20, C=6/4/15, B=9/4/15
p=(variant=="A")?20:15;
d=(variant=="B")?9:6;
color([0.8,0.8,0.8]) translate([-p/2,-p/2,-280]) cube([p,p,200]);
color([0.4,0.65,0.85]) translate([-p/2,-p/2,-80]) cube([p,p,80]);
color([0.85,0.6,0.1]) cylinder(h=4,r=d/2);
