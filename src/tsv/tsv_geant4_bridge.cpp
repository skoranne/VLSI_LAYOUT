/* TSV photon/phonon transport bridge for MAGPARSER.
 * Refs:
 *  - D. Brandt et al., "Semiconductor phonon and charge transport Monte Carlo simulation using Geant4",
 *    NIM A / arXiv:1403.4984v1 (2014). DOI:10.1016/j.nima.2014.03.049
 *  - G4CMP (Geant4 Condensed Matter Physics): https://github.com/G4CMP/G4CMP.git
 */
#include "tsv_geant4_bridge.hpp"
#include <cstdio>
#include <cstring>
#include <cmath>
#include <string>
#include <unistd.h>
#include <sys/wait.h>

static void set_err(char* err, int errlen, const std::string& m) {
  if (err && errlen > 0) { std::snprintf(err, errlen, "%s", m.c_str()); }
}

#if defined(USE_GEANT4)

#include "G4RunManager.hh"
#include "G4UImanager.hh"
#include "G4NistManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysListFactory.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VModularPhysicsList.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4Box.hh"
#include "G4Tubs.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4VisExecutive.hh"
#include "G4SDManager.hh"
#include "G4VSensitiveDetector.hh"
#include "G4Step.hh"
#include "G4Threading.hh"

#ifdef USE_G4CMP
#include "G4CMPPhysics.hh"
#include "G4CMPConfigManager.hh"
#include "G4PhononLong.hh"
#include "G4PhononTransFast.hh"
#include "G4PhononTransSlow.hh"
#include "G4LatticeManager.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticePhysical.hh"
#endif

namespace {

struct TSVSD : public G4VSensitiveDetector {
  tsv_result_t* r;
  TSVSD(const G4String& n, tsv_result_t* rr) : G4VSensitiveDetector(n), r(rr) {}
  G4bool ProcessHits(G4Step* step, G4TouchableHistory*) override {
    if (!step || !r) return false;
    const auto edep = step->GetTotalEnergyDeposit();
    r->edep_eV += edep / eV;
    const auto* pdef = step->GetTrack()->GetDefinition();
    const auto pname = pdef ? pdef->GetParticleName() : G4String("");
    const bool isPhonon = (pname.find("phonon") != std::string::npos);
    const bool isPhoton = (pname == "gamma" || pname == "opticalphoton");
    if (isPhonon) { r->phonon_edep_eV += edep / eV; r->n_phonons++; }
    if (isPhoton) { r->photon_edep_eV += edep / eV; r->n_photons++; }
    if (step->GetTrack()->GetTrackStatus() == fStopAndKill) r->n_secondaries++;
    const auto vol = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume();
    const auto vname = vol ? vol->GetName() : G4String("");
    if (vname.find("TSV") != std::string::npos) r->n_hits_tsv++;
    return true;
  }
};

class TSVDetector : public G4VUserDetectorConstruction {
public:
  explicit TSVDetector(const tsv_geom_t& geom, tsv_result_t* r) : g_(geom), r_(r) {}
  G4VPhysicalVolume* Construct() override {
    auto* nist = G4NistManager::Instance();
    auto* si = nist->FindOrBuildMaterial("G4_Si");
    auto* cu = nist->FindOrBuildMaterial("G4_Cu");
    auto* sio2 = nist->FindOrBuildMaterial("G4_SILICON_DIOXIDE");
    auto* w = nist->FindOrBuildMaterial("G4_W");
    auto* air = nist->FindOrBuildMaterial("G4_AIR");

    const double pitch = g_.tsv_pitch_um * um;
    const double depth = g_.tsv_depth_um * um;
    const double rTsv  = g_.tsv_radius_um * um;
    const double rOx   = rTsv + g_.liner_oxide_nm * nm;
    const double rBar  = rOx + g_.barrier_nm * nm;
    const double wx = std::max(1, g_.n_tsv_x) * pitch;
    const double wy = std::max(1, g_.n_tsv_y) * pitch;
    const double wz = std::max(g_.wafer_thickness_um * um, depth + 20*um);

    auto* worldS = new G4Box("WorldS", wx/2, wy/2, wz/2);
    auto* worldL = new G4LogicalVolume(worldS, air, "WorldL");
    auto* worldP = new G4PVPlacement(nullptr, {}, worldL, "WorldP", nullptr, false, 0, false);

    auto* waferS = new G4Box("WaferS", wx/2 - 1*um, wy/2 - 1*um, wz/2 - 1*um);
    auto* waferL = new G4LogicalVolume(waferS, si, "WaferL");
    auto* waferP = new G4PVPlacement(nullptr, {}, waferL, "WaferP", worldL, false, 0, false);

    for (int ix = 0; ix < std::max(1,g_.n_tsv_x); ++ix) {
      for (int iy = 0; iy < std::max(1,g_.n_tsv_y); ++iy) {
        const double x = -wx/2 + (ix + 0.5) * pitch;
        const double y = -wy/2 + (iy + 0.5) * pitch;
        auto* barS = new G4Tubs("TSVBarS", 0, rBar, depth/2, 0, 360*deg);
        auto* barL = new G4LogicalVolume(barS, w, "TSVBarrierL");
        new G4PVPlacement(nullptr, {x,y,0}, barL, "TSVBarrierP", waferL, false, ix*1000+iy, false);
        auto* oxS = new G4Tubs("TSVOxS", 0, rOx, depth/2, 0, 360*deg);
        auto* oxL = new G4LogicalVolume(oxS, sio2, "TSVOxideL");
        new G4PVPlacement(nullptr, {0,0,0}, oxL, "TSVOxideP", barL, false, ix*1000+iy, false);
        auto* cuS = new G4Tubs("TSVCuS", 0, rTsv, depth/2, 0, 360*deg);
        auto* cuL = new G4LogicalVolume(cuS, cu, "TSVCopperL");
        new G4PVPlacement(nullptr, {0,0,0}, cuL, "TSVCopperP", oxL, false, ix*1000+iy, false);
        (void)cuL;
      }
    }
#ifdef USE_G4CMP
    // Attach Si lattice for phonon transport (G4CMP). CrystalMaps/Si shipped with G4CMP.
    auto* lm = G4LatticeManager::GetLatticeManager();
    auto* lat = lm->LoadLattice(si, "Si");
    if (lat) {
      auto* latPhys = new G4LatticePhysical(lat);
      latPhys->SetMillerOrientation(1,0,0);
      lm->RegisterLattice(waferP, latPhys);
    }
#endif
    fWorldP_ = worldP;
    return worldP;
  }
  void ConstructSDandField() override {
    auto* sd = new TSVSD("TSVSD", r_);
    G4SDManager::GetSDMpointer()->AddNewDetector(sd);
    SetSensitiveDetector("WaferL", sd);
    SetSensitiveDetector("TSVBarrierL", sd);
    SetSensitiveDetector("TSVOxideL", sd);
    SetSensitiveDetector("TSVCopperL", sd);
  }
private:
  tsv_geom_t g_;
  tsv_result_t* r_ = nullptr;
public:
  G4VPhysicalVolume* fWorldP_ = nullptr;
};

class TSVPrimary : public G4VUserPrimaryGeneratorAction {
public:
  TSVPrimary(const tsv_beam_t& beam, tsv_result_t* res) : b_(beam), r_(res) {
    gun_ = new G4ParticleGun(1);
  }
  ~TSVPrimary() override { delete gun_; }
  void GeneratePrimaries(G4Event* ev) override {
    auto* pt = G4ParticleTable::GetParticleTable();
    G4ParticleDefinition* def = nullptr;
    if (b_.primary == 1) def = pt->FindParticle("gamma");
    else if (b_.primary == 2) def = pt->FindParticle("opticalphoton");
#ifdef USE_G4CMP
    else if (b_.primary == 0) def = G4PhononLong::Definition(); /* default to longitudinal phonon */
    else if (b_.primary == 3) def = pt->FindParticle("e-");
#else
    else if (b_.primary == 0) def = pt->FindParticle("geantino"); /* phonon needs G4CMP */
#endif
    else def = pt->FindParticle("gamma");
    if (!def) def = pt->FindParticle("geantino");
    gun_->SetParticleDefinition(def);
    gun_->SetParticleEnergy(b_.energy_eV * eV);
    gun_->SetParticlePosition({b_.x_um*um, b_.y_um*um, b_.z_um*um});
    G4ThreeVector dir(b_.dx, b_.dy, b_.dz);
    if (dir.mag2() == 0) dir = {0,0,-1};
    gun_->SetParticleMomentumDirection(dir);
    gun_->GeneratePrimaryVertex(ev);
    if (r_) r_->n_secondaries = 0;
  }
private:
  tsv_beam_t b_;
  tsv_result_t* r_;
  G4ParticleGun* gun_;
};

class TSVActionInit : public G4VUserActionInitialization {
public:
  TSVActionInit(const tsv_beam_t& b, tsv_result_t* r) : b_(b), r_(r) {}
  void Build() const override { SetUserAction(new TSVPrimary(b_, r_)); }
private:
  tsv_beam_t b_;
  tsv_result_t* r_;
};

} // namespace

extern "C" int tsv_g4_available(void) { return 1; }
extern "C" const char* tsv_g4_version(void) {
#ifdef USE_G4CMP
  return "GEANT4+G4CMP";
#else
  return "GEANT4(no-G4CMP)";
#endif
}

static int tsv_g4_run_once(const tsv_geom_t* geom, const tsv_beam_t* beam, tsv_result_t* out, char* err, int errlen) {
  if (!geom || !beam || !out) { set_err(err, errlen, "null argument"); return -1; }
  std::memset(out, 0, sizeof(*out));
  try {
    auto* runManager = new G4RunManager();
    runManager->SetUserInitialization(new TSVDetector(*geom, out));

    G4PhysListFactory factory;
    auto* phys = factory.GetReferencePhysList("FTFP_BERT_EMZ");
#ifdef USE_G4CMP
    // Register G4CMP phonon/charge physics on top of EM physics (arXiv:1403.4984v1).
    phys->RegisterPhysics(new G4CMPPhysics());
    G4CMPConfigManager::Instance()->SetVerboseLevel(0);
#endif
    phys->SetCuts();
    runManager->SetUserInitialization(phys);
    runManager->SetUserInitialization(new TSVActionInit(*beam, out));
    runManager->Initialize();
    runManager->BeamOn(std::max(1, beam->n_events));
    delete runManager;
    if (out->n_photons > 0 || out->n_phonons > 0)
      out->tsv_escape_fraction = (out->n_hits_tsv > 0) ? (double)out->n_hits_tsv / (double)(out->n_photons + out->n_phonons) : 0.0;
    return 0;
  } catch (const std::exception& e) {
    set_err(err, errlen, e.what());
    return -2;
  } catch (...) {
    set_err(err, errlen, "unknown GEANT4 exception");
    return -3;
  }
}

extern "C" int tsv_g4_run(const tsv_geom_t* geom, const tsv_beam_t* beam, tsv_result_t* out, char* err, int errlen) {
  // GEANT4/G4CMP singletons are not safely reusable in-process; isolate each run.
  int pipefd[2];
  if (pipe(pipefd) != 0) return tsv_g4_run_once(geom, beam, out, err, errlen);
  pid_t pid = fork();
  if (pid < 0) { close(pipefd[0]); close(pipefd[1]); return tsv_g4_run_once(geom, beam, out, err, errlen); }
  if (pid == 0) {
    close(pipefd[0]);
    tsv_result_t lr{}; char lerr[1024]{}; int rc = tsv_g4_run_once(geom, beam, &lr, lerr, sizeof(lerr));
    (void)write(pipefd[1], &rc, sizeof(rc));
    (void)write(pipefd[1], &lr, sizeof(lr));
    (void)write(pipefd[1], lerr, sizeof(lerr));
    close(pipefd[1]);
    _exit(0);
  }
  close(pipefd[1]);
  tsv_result_t lr{}; char lerr[1024]{}; int rc = -9;
  ssize_t n = 0;
  n += read(pipefd[0], &rc, sizeof(rc));
  n += read(pipefd[0], &lr, sizeof(lr));
  n += read(pipefd[0], lerr, sizeof(lerr));
  close(pipefd[0]);
  int st = 0; waitpid(pid, &st, 0);
  if (n < (ssize_t)(sizeof(rc)+sizeof(lr)+1)) { set_err(err, errlen, "tsv_g4_run child failed"); return -9; }
  if (out) *out = lr;
  set_err(err, errlen, lerr);
  return rc;
}

#else /* !USE_GEANT4 */

extern "C" int tsv_g4_available(void) { return 0; }
extern "C" const char* tsv_g4_version(void) { return "stub(no-GEANT4)"; }
extern "C" int tsv_g4_run(const tsv_geom_t* geom, const tsv_beam_t* beam, tsv_result_t* out, char* err, int errlen) {
  if (out) std::memset(out, 0, sizeof(*out));
  (void)geom; (void)beam;
  set_err(err, errlen, "MAGPARSER built without USE_GEANT4; source src/tsv/setup_geant4_g4cmp.sh and rebuild with USE_GEANT4=1");
  return -1;
}

#endif
