// Generic 3D rectangular shell regression. No mission geometry or input data.
#include "G4RunManager.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserEventAction.hh"
#include "G4NistManager.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4SubtractionSolid.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4Proton.hh"
#include "G4SystemOfUnits.hh"
#include "G4Step.hh"
#include "G4Event.hh"
#include "G4Track.hh"
#include "FTFP_BERT.hh"
#include "Randomize.hh"
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <cstdlib>
#include <algorithm>
static double wall, bore, energy, angle, cut, ix=40,iy=60,iz=80;
static int cas, nev;
struct Score{ double e[3]={0,0,0};double sec[3]={0,0,0};int neut=0;int pri=0;};
static Score evtScore;static std::ofstream out;
class D:public G4VUserDetectorConstruction{
G4VPhysicalVolume* Construct() override{
auto n=G4NistManager::Instance();
auto w=new G4LogicalVolume(new G4Box("world",300*mm,300*mm,300*mm),n->FindOrBuildMaterial("G4_Galactic"),"world");
auto wp=new G4PVPlacement(nullptr,{},w,"world",nullptr,false,0,true);
if(wall>0){
auto outer=new G4Box("outer",(ix/2+wall)*mm,(iy/2+wall)*mm,(iz/2+wall)*mm);
auto inner=new G4Box("inner",ix/2*mm,iy/2*mm,iz/2*mm);
G4VSolid* al=new G4SubtractionSolid("shell0",outer,inner);
if(bore>0){auto hole=new G4Tubs("bore",0,bore*mm,(wall/2+1)*mm,0,360*deg);al=new G4SubtractionSolid("shell",al,hole,nullptr,G4ThreeVector(0,0,(iz/2+wall/2)*mm));}
auto lv=new G4LogicalVolume(al,n->FindOrBuildMaterial("G4_Al"),"shell");
new G4PVPlacement(nullptr,{},lv,"shell",w,false,0,true);
}
auto lv=new G4LogicalVolume(new G4Box("sensor",5*mm,5*mm,.5*mm),n->FindOrBuildMaterial("G4_Si"),"sensor");
for(int i=0;i<3;i++) new G4PVPlacement(nullptr,G4ThreeVector(0,0,(i-1)*iz/4*mm),lv,"sensor",w,false,i,true);
return wp;
}};
class Gun:public G4VUserPrimaryGeneratorAction {G4ParticleGun g{1}; public: Gun(){g.SetParticleDefinition(G4Proton::Definition());}void GeneratePrimaries(G4Event* e)override{G4ThreeVector dir(std::sin(angle*deg),0,-std::cos(angle*deg));G4ThreeVector p(0,0,0);g.SetParticlePosition(p-dir*200*mm);g.SetParticleMomentumDirection(dir);g.SetParticleEnergy(energy*MeV);g.GeneratePrimaryVertex(e);}};
class E:public G4UserEventAction{void BeginOfEventAction(const G4Event*)override{evtScore={};}void EndOfEventAction(const G4Event*e)override{out<<cas<<","<<e->GetEventID()<<","<<wall<<","<<bore<<","<<energy<<","<<angle<<","<<cut;for(int i=0;i<3;i++)out<<","<<evtScore.e[i]<<","<<evtScore.sec[i];out<<","<<evtScore.neut<<","<<evtScore.pri<<"\n";}};
class S:public G4UserSteppingAction{void UserSteppingAction(const G4Step*st)override{auto p=st->GetPreStepPoint()->GetPhysicalVolume();if(!p)return;if(p->GetName()=="sensor"){int i=p->GetCopyNo();double de=st->GetTotalEnergyDeposit()/MeV;evtScore.e[i]+=de;if(st->GetTrack()->GetParentID()>0)evtScore.sec[i]+=de;if(st->GetTrack()->GetTrackID()==1)evtScore.pri|=1<<i;}if(p->GetName()=="shell"){for(auto t:*st->GetSecondaryInCurrentStep())if(t->GetDefinition()->GetParticleName()=="neutron")evtScore.neut++;}}};
int main(int argc,char**v){if(argc!=8&&argc!=11)return 2;wall=std::stod(v[1]);bore=std::stod(v[2]);energy=std::stod(v[3]);angle=std::stod(v[4]);cut=std::stod(v[5]);cas=std::stoi(v[6]);nev=std::stoi(v[7]);if(argc==11){ix=std::stod(v[8]);iy=std::stod(v[9]);iz=std::stod(v[10]);}if(ix<12||iy<12||iz<12||wall<0||bore<0||bore>=std::min(ix,iy)/2||cut<=0||energy<=0||nev<1)return 3;
out.open("events_"+std::to_string(cas)+".csv");out<<std::setprecision(12)<<"case,event,wall_mm,bore_mm,E_MeV,angle_deg,cut_mm,e0,s0,e1,s1,e2,s2,neutrons,primary_mask\n";
G4Random::setTheSeed(84721+cas);auto r=new G4RunManager; r->SetUserInitialization(new D);auto p=new FTFP_BERT;p->SetVerboseLevel(0);p->SetDefaultCutValue(cut*mm);r->SetUserInitialization(p);r->SetUserAction(new Gun);r->SetUserAction(new E);r->SetUserAction(new S);r->Initialize();r->BeamOn(nev);delete r;out.close();return 0;}