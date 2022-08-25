#include "rand_mt19937-64.h"
#include "constant.h"
#include "config.h"
#include "escatter.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

int main () {

    unsigned long long seed;
    int tot_enum = 1;
	double energy = 70;
	double Rdrop = 500;
    double ini_pos[3];
    double new_vel[3];
    double csec_eff = 0;
    int scatt_proc = 0;
    int iter = 0;

    int ionization = 0;
    int trip = 0;
    int sing = 0;
    int recomb = 0;

    double new_e_scale;

	int no_of_ions = 0;
	int no_of_ions_max = 5;

	struct p_ion *ions; // pointer to ions
	struct electron *p; // pointer to electrons

    // Flag for condition of ions and electron
    // 0: ion/electron do not exist
    // 1 : It exist in droplet
    // 2: it recombined
    // 3: it out of droplet

    int *ion_flags;
    int *electron_flags;

    seed = time (NULL);
    init_genrand64 (seed);
	
	make_csec_tables ();
	init_ptab ();

    ion_flags = malloc (sizeof (int) * no_of_ions_max);
    electron_flags = malloc (sizeof (int) * no_of_ions_max);
    for (int i = 0; i < no_of_ions_max; ++i) {
        ion_flags[i] = 0;
        electron_flags[i] = 0;
    }

    for (int eloop = 0; eloop < tot_enum; ++eloop) {
        printf ("Electron loop no %d\n", eloop);
        // printf ("Hello Brother\n");

        ions = malloc (sizeof (struct p_ion) * no_of_ions_max);
        p = malloc (sizeof (struct electron) * no_of_ions_max);

        // printf ("Hello Brother\n");

        init_random_position (ini_pos , Rdrop);
        init_random_ion (ions, ini_pos);
        no_of_ions = 1;
        init_random_electron (p, ions, energy, no_of_ions);

        ion_flags[no_of_ions - 1] = 1;
        electron_flags[no_of_ions - 1] = 1;

        /*
        for (int i = 0; i < no_of_ions; ++i) printf ("%f\t%f\t%f\n", ions[i].pos[0],ions[i].pos[1],ions[i].pos[2]);

        printf ("Adding an ion\n");
        no_of_ions = 2;
        for (int i = 0; i < 3; ++i) ini_pos[i] = ini_pos[i] + 20;
        init_ion (&ions[1], ini_pos);
        for (int i = 0; i < no_of_ions; ++i) printf ("%f\t%f\t%f\n", ions[i].pos[0],ions[i].pos[1],ions[i].pos[2]);
         */

        // printf ("%f\t%f\t%f\t%f\n", p->Efld[0], p->Efld[1], p-> Efld[2], norm (p->Efld));
        // printf ("%f\t%f\t%f\n", p->ek, p->phi, p->esp);

        iter = 0;
        while (p->rabs < Rdrop && p->esp > E_cut_off) {
            printf ("Inside %dth loop\n", iter);
            get_csec_eff (p->ek, &csec_eff, &scatt_proc);
            printf ("%f\t%d\n", csec_eff, scatt_proc);

            propagate_electron (p, ions, csec_eff, no_of_ions);

            printf ("%f\t%f\t%f\t%f\n", ions->pos[0], ions->pos[1], ions->pos[2], norm (ions->pos));
            printf ("%f\t%f\t%f\t%f\n", p->pos[0], p->pos[1], p-> pos[2], norm (p->pos));
            printf ("%f\t%f\t%f\t%f\n", p->vel[0], p->vel[1], p->vel[2], norm (p->vel));
            printf ("%f\t%f\t%f\t%f\n", p->Efld[0], p->Efld[1], p->Efld[2], norm (p->Efld));
            printf ("%f\t%f\t%f\t%d\n", p->ek, p->phi, p->esp, p->scatt_flag);

            if (p->scatt_flag == 1) {
                printf ("inside scattering\n");
                if (scatt_proc == 0) do_elastic_scattering (p);
                else {
                    printf ("Outside inelastic scattering %d\n", no_of_ions);
                    do_inelastic_scattering (p, ions, &no_of_ions, scatt_proc, &new_e_scale);
                    if (scatt_proc==1) {
                        printf ("Inside Ioniztion, no of ions %d\n", no_of_ions);
                        printf ("New electron KE %e \t Old electron KE %e\n", new_e_scale*new_e_scale * p->ek, p->ek);
                        ionization+=1;

                        // Initialise new ion
                        init_ion (&ions[no_of_ions - 1], p->pos);
//                        for (int i = 0; i < 3; ++i) new_vel[i] = -1 * new_e_scale * p->vel[i];
//                        init_electron (&p[no_of_ions - 1], ions, p->pos, new_vel, no_of_ions);
                        ion_flags[no_of_ions - 1] = 1;
//                        electron_flags[no_of_ions - 1] = 1;

                        update_force (p, ions, no_of_ions);
                    }
                    else if ((scatt_proc==2) || (scatt_proc==3)|| (scatt_proc==6)|| (scatt_proc==7)) sing++;
	                else if ((scatt_proc==4) || (scatt_proc==5)|| (scatt_proc==8)|| (scatt_proc==9)) trip++;
                }
            }

            ++iter;
        }

        if (p->esp < E_cut_off) {
            ++p->recomb;
            ++recomb;
            electron_flags[0] = 0;
        }

        printf ("Hello Brother\n");

        free (ions);
        free (p);

    }

    free (ion_flags);
    free (electron_flags);

	return 0;
}
