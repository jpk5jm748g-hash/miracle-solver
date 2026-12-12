// Public generic slab benchmark; no mission data.
#include "G4RunManager.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserEventAction.hh"
#include "G4NistManager.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4Proton.hh"
#include "G4SystemOfUnits.hh"
#include "G4Step.hh"
#include "G4Event.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "FTFP_BERT.hh"
#include "Randomize.hh"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <string>
#include <cmath>
#include <map>
struct Stats { double ed=0, sec=0; int nsec=0,nneutron=0,hit=0; bool primary=false; };
static Stats evt; static std::ofstream out; static double thick,energy; static int runidx;
class Detector: public G4VUserDetectorConstruction {
 G4VPhysicalVolume* Construct() override {
 auto n=G4NistManager::Instance();
 auto w=new G4LogicalVolume(new G4Box("world",30*cm,30*cm,30*cm),n->FindOrBuildMaterial("G4_Galactic"),"world");
 auto pv=new G4PVPlacement(nullptr,{},w,"world",nullptr,false,0,true);
 if(thick>0){ auto al=new G4LogicalVolume(new G4Box("slab",5*cm,5*cm,thick*mm/2),n->FindOrBuildMaterial("G4_Al"),"slab"); new G4PVPlacement(nullptr,G4ThreeVector(0,0,-thick*mm/2),al,"slab",w,false,0,true); }
 auto si=new G4LogicalVolume(new G4Box("Si",5*cm,5*cm,0.5*mm),n->FindOrBuildMaterial("G4_Si"),"Si");
 new G4PVPlacement(nullptr,G4ThreeVector(0,0,1*mm),si,"Si",w,false,0,true);return pv;
 }};
class Gun:public G4VUserPrimaryGeneratorAction { G4ParticleGun g{1}; public: Gun(){g.SetParticleDefinition(G4Proton::Definition());g.SetParticleMomentumDirection({0,0,1});g.SetParticlePosition({0,0,-2*cm});} void GeneratePrimaries(G4Event* e)override{g.SetParticleEnergy(energy*MeV);g.GeneratePrimaryVertex(e);} };
class Event:public G4UserEventAction {void BeginOfEventAction(const G4Event*)override{evt={};} void EndOfEventAction(const G4Event* e)override{out<<runidx<<","<<thick<<","<<energy<<","<<e->GetEventID()<<","<<evt.ed<<","<<evt.sec<<","<<evt.nsec<<","<<evt.nneutron<<","<<evt.primary<<"\n";}};
class Step:public G4UserSteppingAction {void UserSteppingAction(const G4Step* s)override{
 auto pre=s->GetPreStepPoint()->GetPhysicalVolume();if(!pre)return;
 auto tr=s->GetTrack();
 if(pre->GetName()=="Si"){double x=s->GetTotalEnergyDeposit()/MeV;evt.ed+=x;if(tr->GetParentID()>0)evt.sec+=x;if(tr->GetTrackID()==1)evt.primary=true;}
 if(pre->GetName()=="slab"){for(auto child:*s->GetSecondaryInCurrentStep()){evt.nsec++;if(child->GetDefinition()->GetParticleName()=="neutron")evt.nneutron++;}}
 }};
int main(int argc,char** argv){
 if(argc!=5)return 2;thick=std::stod(argv[1]);energy=std::stod(argv[2]);runidx=std::stoi(argv[3]);int nev=std::stoi(argv[4]);
 out.open("events_"+std::to_string(runidx)+".csv");out<<std::setprecision(12)<<"case,al_mm,proton_MeV,event,Si_edep_MeV,secondary_track_edep_MeV,slab_secondaries,slab_neutrons,primary_enters_Si\n";
 G4Random::setTheSeed(27311+runidx);
 auto r=new G4RunManager; r->SetUserInitialization(new Detector); auto phys=new FTFP_BERT;phys->SetVerboseLevel(0);r->SetUserInitialization(phys);r->SetUserAction(new Gun);r->SetUserAction(new Event);r->SetUserAction(new Step);r->Initialize();r->BeamOn(nev);delete r;out.close();return 0;
}