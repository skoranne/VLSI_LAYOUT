// g4_ebeam_psf.cc - GEANT4 reference for the EbeamWriter MC: radial energy deposit in the resist
// layer of a layered mask blank, backscatter coefficient and backscattered energy fraction.
//
//   g4_ebeam_psf STACK E0_keV N SEED OUT.tsv [physics=opt4|livermore|penelope]
// STACK: "euv" (CAR 100 / TaBN 60 / Ru 2.5 / 40 x (Si 4.1, Mo 2.8) / LTEM, as euv_stack()),
//        "euv50" (same with 50 nm resist), "cr" (CAR 100 / Cr 70 / fused silica), "cr50".
// Materials match mc.jl (same compositions and densities).  Electrons at normal incidence on the
// axis, top surface z = 0, blank toward -z, 1 mm lateral, 2 mm thick substrate.  Production cuts
// at the 100 eV floor (SetEnergyRange), step limit 2 nm in the resist.  Deposits are binned at the
// step's mid point by lateral radius with the same log bins as mc.jl (40/decade, 0.25 nm..300 um,
// first bin [0, 0.25)).  BSE: any electron leaving the top face upward with E > 50 eV (same as the
// Julia tally: primaries leaving with E > Ecut = 50 eV).
// Output TSV: "# key value" header lines, then  r_lo_nm r_hi_nm edep_keV_per_electron.
#include "G4RunManagerFactory.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VModularPhysicsList.hh"
#include "G4EmStandardPhysics_option4.hh"
#include "G4EmLivermorePhysics.hh"
#include "G4EmPenelopePhysics.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4UserLimits.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Box.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4Electron.hh"
#include "G4SystemOfUnits.hh"
#include "G4ProductionCutsTable.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "Randomize.hh"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

static const double R_MIN_NM = 0.25, R_MAX_NM = 3.0e5;
static const int RBIN_PER_DEC = 40;
static int nrbins() { return (int)std::ceil(RBIN_PER_DEC * std::log10(R_MAX_NM / R_MIN_NM)) + 1; }
static std::vector<double> redges() {
    std::vector<double> e{0.0};
    for (int k = 1; k <= nrbins(); ++k) e.push_back(R_MIN_NM * std::pow(10.0, (k - 1.0) / RBIN_PER_DEC));
    return e;
}

struct Tally {
    std::vector<double> edges, dep;
    double nbse = 0, ebse_keV = 0, eres_keV = 0;
    G4LogicalVolume* resist = nullptr;
    double resist_nm = 0;
};
static Tally T;

static G4Material* mat(const std::string& name) {
    auto* nist = G4NistManager::Instance();
    static std::map<std::string, G4Material*> cache;
    if (cache.count(name)) return cache[name];
    G4Material* m = nullptr;
    auto el = [&](const char* s) { return nist->FindOrBuildElement(s); };
    if (name == "CAR") {
        m = new G4Material("CAR", 1.18 * g / cm3, 3);
        m->AddElement(el("C"), 8); m->AddElement(el("H"), 8); m->AddElement(el("O"), 1);
    } else if (name == "TaBN") {
        m = new G4Material("TaBN", 13.0 * g / cm3, 3);
        m->AddElement(el("Ta"), 8); m->AddElement(el("B"), 1); m->AddElement(el("N"), 1);
    } else if (name == "Ru") { m = new G4Material("Ru", 44, 101.07 * g / mole, 12.37 * g / cm3);
    } else if (name == "Mo") { m = new G4Material("Mo", 42, 95.95 * g / mole, 10.22 * g / cm3);
    } else if (name == "Si") { m = new G4Material("Si", 14, 28.085 * g / mole, 2.33 * g / cm3);
    } else if (name == "Cr") { m = new G4Material("Cr", 24, 51.996 * g / mole, 7.19 * g / cm3);
    } else if (name == "LTEM") {
        // Si 0.925 Ti 0.075 O 2 (atoms), as mc.jl
        m = new G4Material("LTEM", 2.21 * g / cm3, 3);
        double aSi = 0.925 * 28.085, aTi = 0.075 * 47.867, aO = 2 * 15.999, s = aSi + aTi + aO;
        m->AddElement(el("Si"), aSi / s); m->AddElement(el("Ti"), aTi / s); m->AddElement(el("O"), aO / s);
    } else if (name == "quartz") {
        m = new G4Material("quartz", 2.20 * g / cm3, 2);
        m->AddElement(el("Si"), 1); m->AddElement(el("O"), 2);
    } else if (name == "vac") {
        m = nist->FindOrBuildMaterial("G4_Galactic");
    } else {
        std::fprintf(stderr, "unknown material %s\n", name.c_str()); std::exit(2);
    }
    cache[name] = m;
    return m;
}

class Det : public G4VUserDetectorConstruction {
  public:
    std::vector<std::pair<std::string, double>> spec;   // (material, thickness nm); last = substrate
    G4VPhysicalVolume* Construct() override {
        double L = 1.0 * mm, Tsub = 2.0 * mm;
        double tot = 0; for (size_t i = 0; i + 1 < spec.size(); ++i) tot += spec[i].second * nm;
        auto* wbox = new G4Box("world", L, L, tot + Tsub + 1 * mm);
        auto* wlog = new G4LogicalVolume(wbox, mat("vac"), "world");
        auto* wpv = new G4PVPlacement(nullptr, {}, wlog, "world", nullptr, false, 0);
        double z = 0;
        for (size_t i = 0; i < spec.size(); ++i) {
            double t = (i + 1 == spec.size()) ? Tsub : spec[i].second * nm;
            auto* b = new G4Box("l" + std::to_string(i), L / 2, L / 2, t / 2);
            auto* lv = new G4LogicalVolume(b, mat(spec[i].first), "l" + std::to_string(i));
            new G4PVPlacement(nullptr, G4ThreeVector(0, 0, -(z + t / 2)), lv, "l" + std::to_string(i), wlog, false, (int)i);
            if (i == 0) { T.resist = lv; T.resist_nm = spec[0].second; lv->SetUserLimits(new G4UserLimits(2 * nm)); }
            z += t;
        }
        return wpv;
    }
};

class Gun : public G4VUserPrimaryGeneratorAction {
  public:
    G4ParticleGun gun{1};
    explicit Gun(double E0) {
        gun.SetParticleDefinition(G4Electron::Definition());
        gun.SetParticleEnergy(E0 * keV);
        gun.SetParticlePosition(G4ThreeVector(0, 0, 1 * nm));
        gun.SetParticleMomentumDirection(G4ThreeVector(0, 0, -1));
    }
    void GeneratePrimaries(G4Event* ev) override { gun.GeneratePrimaryVertex(ev); }
};

class Step : public G4UserSteppingAction {
  public:
    void UserSteppingAction(const G4Step* s) override {
        auto* pre = s->GetPreStepPoint(); auto* post = s->GetPostStepPoint();
        double de = s->GetTotalEnergyDeposit();
        if (de > 0 && pre->GetTouchableHandle()->GetVolume() &&
            pre->GetTouchableHandle()->GetVolume()->GetLogicalVolume() == T.resist) {
            G4ThreeVector m = 0.5 * (pre->GetPosition() + post->GetPosition());
            double r = std::hypot(m.x(), m.y()) / nm;
            int k;
            if (r < R_MIN_NM) k = 0;
            else k = std::min((int)T.dep.size() - 1, 1 + (int)std::floor(RBIN_PER_DEC * std::log10(r / R_MIN_NM)));
            T.dep[k] += de / keV; T.eres_keV += de / keV;
        }
        // BSE: electron crossing z = 0 upward out of the resist into vacuum
        auto* tr = s->GetTrack();
        if (tr->GetDefinition() == G4Electron::Definition() && pre->GetPosition().z() <= 0 && post->GetPosition().z() > 0 &&
            tr->GetMomentumDirection().z() > 0) {
            double E = post->GetKineticEnergy();
            if (E > 50 * eV) { T.nbse += 1; T.ebse_keV += E / keV; }
            tr->SetTrackStatus(fStopAndKill);
        }
    }
};

int main(int argc, char** argv) {
    if (argc < 6) { std::fprintf(stderr, "usage: %s STACK E0_keV N SEED OUT.tsv [opt4|livermore|penelope]\n", argv[0]); return 1; }
    std::string st = argv[1]; double E0 = std::atof(argv[2]); long N = std::atol(argv[3]); long seed = std::atol(argv[4]);
    std::string out = argv[5]; std::string phys = argc > 6 ? argv[6] : "opt4";
    auto* det = new Det();
    double rn = (st == "euv50" || st == "cr50") ? 50.0 : 100.0;
    if (st.rfind("euv", 0) == 0) {
        det->spec = {{"CAR", rn}, {"TaBN", 60}, {"Ru", 2.5}};
        for (int i = 0; i < 40; ++i) { det->spec.push_back({"Si", 4.1}); det->spec.push_back({"Mo", 2.8}); }
        det->spec.push_back({"LTEM", 0});
    } else if (st.rfind("cr", 0) == 0) {
        det->spec = {{"CAR", rn}, {"Cr", 70}, {"quartz", 0}};
    } else { std::fprintf(stderr, "unknown stack\n"); return 1; }
    T.edges = redges(); T.dep.assign(T.edges.size() - 1, 0.0);
    G4Random::setTheSeed(seed);
    auto* rm = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);
    rm->SetUserInitialization(det);
    auto* pl = new G4VModularPhysicsList();
    if (phys == "livermore") pl->RegisterPhysics(new G4EmLivermorePhysics());
    else if (phys == "penelope") pl->RegisterPhysics(new G4EmPenelopePhysics());
    else pl->RegisterPhysics(new G4EmStandardPhysics_option4());
    pl->RegisterPhysics(new G4StepLimiterPhysics());
    pl->SetDefaultCutValue(1 * nm);
    rm->SetUserInitialization(pl);
    G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(100 * eV, 100 * GeV);
    rm->SetUserAction(new Gun(E0));
    rm->SetUserAction(new Step());
    rm->Initialize();
    rm->BeamOn((int)N);
    FILE* f = std::fopen(out.c_str(), "w");
    std::fprintf(f, "# stack %s\n# E0_keV %g\n# n %ld\n# physics %s\n# resist_nm %g\n# eta %.6f\n# etaE %.6f\n# eres_keV %.6f\n",
                 st.c_str(), E0, N, phys.c_str(), T.resist_nm, T.nbse / N, T.ebse_keV / (N * E0), T.eres_keV / N);
    for (size_t k = 0; k < T.dep.size(); ++k) std::fprintf(f, "%.6g %.6g %.6g\n", T.edges[k], T.edges[k + 1], T.dep[k] / N);
    std::fclose(f);
    delete rm;
    return 0;
}
