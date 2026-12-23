// R8 nominal optical unit cell. Units: nanometres (not fabrication units).
// z=0: Au/TiO2 interface; glass omitted for legibility.
$fn=96;
color([0.8,0.8,0.8]) translate([-10,-10,-280]) cube([20,20,200]); // FTO
color([0.4,0.65,0.85]) translate([-10,-10,-80]) cube([20,20,80]); // TiO2
color([0.85,0.6,0.1]) cylinder(h=4,r=3); // Au disk
