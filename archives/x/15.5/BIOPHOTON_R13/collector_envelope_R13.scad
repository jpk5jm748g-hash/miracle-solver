// R13 dimensioned geometric clearance envelope, mm. Not an optical lens prescription.
// One movable receiver only. Set face to 0..5 for x-/x+/y-/y+/z-/z+.
$fn=120;
face=5;
size=[4,4,3];
wd=2;
r_clear=5.25;
r_outer=6.25;
thickness=1;
show_concept_support=true;
face_pos=[[-2,0,0],[2,0,0],[0,-2,0],[0,2,0],[0,0,-1.5],[0,0,1.5]];
face_rot=[[0,-90,0],[0,90,0],[90,0,0],[-90,0,0],[180,0,0],[0,0,0]];
module head(){
    translate([0,0,wd]) difference(){
        cylinder(h=thickness,r=r_outer);
        translate([0,0,-0.01]) cylinder(h=thickness+0.02,r=r_clear);
    }
    // Clear pupil reference disk; translucent only, not a physical material.
    color([0.30,0.65,0.90,0.20]) translate([0,0,wd-0.02]) cylinder(h=0.02,r=r_clear);
}
color([0.85,0.50,0.35,0.75]) cube(size,center=true);
color([0.30,0.35,0.40]) translate(face_pos[face]) rotate(face_rot[face]) head();
// Existing nominal toroidal support, not a release-ready mount. Motion hardware absent.
if(show_concept_support) color([0.60,0.65,0.70,0.25]) rotate_extrude() translate([35,0]) circle(r=8);
