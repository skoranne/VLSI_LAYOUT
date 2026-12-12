#ifndef TSV_GEANT4_BRIDGE_HPP
#define TSV_GEANT4_BRIDGE_HPP
/* TSV photon/phonon transport bridge for MAGPARSER.
 * Refs:
 *  - D. Brandt et al., "Semiconductor phonon and charge transport Monte Carlo simulation using Geant4",
 *    NIM A / arXiv:1403.4984v1 (2014).
 *  - G4CMP: https://github.com/G4CMP/G4CMP.git
 */
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  double tsv_radius_um;
  double tsv_pitch_um;
  double tsv_depth_um;
  double liner_oxide_nm;
  double barrier_nm;
  double wafer_thickness_um;
  double temperature_K;
  int    n_tsv_x;
  int    n_tsv_y;
} tsv_geom_t;

typedef struct {
  int    primary;          /* 0=phonon, 1=photon, 2=optical_photon, 3=charge */
  double energy_eV;
  double x_um, y_um, z_um;
  double dx, dy, dz;
  int    n_events;
} tsv_beam_t;

typedef struct {
  double edep_eV;
  double phonon_edep_eV;
  double photon_edep_eV;
  long   n_secondaries;
  long   n_phonons;
  long   n_photons;
  long   n_hits_tsv;
  double tsv_escape_fraction;
} tsv_result_t;

/* Returns 0 on success. */
int tsv_g4_available(void);
int tsv_g4_run(const tsv_geom_t* geom, const tsv_beam_t* beam, tsv_result_t* out, char* err, int errlen);
const char* tsv_g4_version(void);

#ifdef __cplusplus
}
#endif
#endif
