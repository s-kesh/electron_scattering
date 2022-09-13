#ifndef CONFIG_H_   /* Include guard */
#define CONFIG_H_

#include "constant.h"

#define ptab_n 200      // elements in potential lookup table
#define ptab_cutoff 4.0 // relative lookup cutoff
#define n_He 0.022      // He droplet density per cubic Angstroem
#define ntab 100        // number of steps in Theta grid (scattering angle)
#define d_gauss 1.28    // width of gaussian for regularized Coulomb potential
#define dt_min 0.001    // minimal timestep in fs
#define ion_offset 1

#define Etab_Emax 100
#define Etab_n 100
#define scatt_mode 1            // 0 iso / 1 full
#define energy_share_mode 0     // 0 minimal loss / 1: flat random
#define E_cut_off 0.0

#endif
