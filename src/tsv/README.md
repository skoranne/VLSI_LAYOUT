# MAGPARSER TSV GEANT4/G4CMP integration

References:
- D. Brandt et al., "Semiconductor phonon and charge transport Monte Carlo simulation using Geant4", arXiv:1403.4984v1 (2014). https://arxiv.org/abs/1403.4984
- Kelsey et al., G4CMP (Geant4 Condensed Matter Physics). https://github.com/G4CMP/G4CMP.git

## Build
```bash
# install GEANT4 + G4CMP
bash src/tsv/setup_geant4_g4cmp.sh
source $HOME/opt/geant4-g4cmp/env.sh

# build MAGPARSER with GEANT4 bridge
cd src
make -f Makefile.nvf USE_GEANT4=1 USE_G4CMP=1 all
```

## CTR
```text
exec tsvsim phonon 0.001 1000 2.5 20 100 0.06 1 1
exec tsvsim photon 1000  1000 2.5 20 100 0.06 1 1
```
Args: `primary energy_eV n_events radius_um pitch_um depth_um temp_K nx ny`
Primary: `phonon|photon|optical|charge`.
