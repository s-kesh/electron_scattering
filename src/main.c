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
	double energy = 2;
	double Rdrop = 1700;

    double *ini_pos;
    double *new_vel;

    double *csec_eff;
    int *scatt_proc;

    int iter = 0;

    int *ionization;
    int *trip;
    int *sing;
    int *recomb;

    double *new_e_scale;

	struct p_ion *ions; // pointer to ions
	struct electron *p; // pointer to electrons
						//
	int totstatus=1;

	// Intialising system on Host

	ini_pos = (double *) malloc (sizeof (double) * 3 * tot_enum);
	new_vel = (double *) malloc (sizeof (double) * 3 * tot_enum);

    ions = (struct p_ion *) malloc (sizeof (struct p_ion) * tot_enum);
    p = (struct electron *) malloc (sizeof (struct electron) * tot_enum);

	csec_eff = (double *) malloc (sizeof (double) * tot_enum);
	scatt_proc = (int *) malloc (sizeof (int) * tot_enum);
	new_e_scale = (double *) malloc (sizeof (double) * tot_enum);
	
	ionization = (int *) malloc (sizeof (int) * tot_enum);
	trip = (int *) malloc (sizeof (int) * tot_enum);
	sing = (int *) malloc (sizeof (int) * tot_enum);
	recomb = (int *) malloc (sizeof (int) * tot_enum);


    seed = time (NULL);
    init_genrand64 (seed);
	
	make_csec_tables ();
	init_ptab ();

	//Intialising system
    init_random_position (ini_pos , Rdrop, tot_enum);
    init_ion (ions, ini_pos, tot_enum);
    init_random_electron (p, ions, energy, 1, tot_enum);

// 	for (int eloop = 0; eloop < tot_enum; ++eloop) {
// 		printf("Position of electron \n");
// 		for (int i = 0; i < 3; ++i) printf("%e\t", p[eloop].pos[i]);
// 		printf("%e\n", p[eloop].rabs);
// 		printf("Velocities of electron \n");
// 		for (int i = 0; i < 3; ++i) printf("%e\t", p[eloop].vel[i]);
// 		printf("%e\n", p[eloop].vabs);
// 	}

	while (1) {
 	for (int eloop = 0; eloop < tot_enum; ++eloop) {
 		for (int i = 0; i < 3; ++i) printf("%e\t", p[eloop].pos[i]);
 		printf("%e\n", p[eloop].rabs);
	}
	get_csec_eff(energy, csec_eff, scatt_proc, tot_enum);
	propagate_electron(p, ions, csec_eff, 1, tot_enum);
	do_elastic_scattering(p, tot_enum);

	for (int i = 0; i < tot_enum; ++i) totstatus *= p[i].status;
	if (totstatus == 1) break;
	for (int i = 0; i < tot_enum; ++i) totstatus *= p[i].recomb;
	++iter;
	}

//	for (int eloop = 0; eloop < tot_enum; ++eloop) {
//		printf("Position of electron \n");
//		for (int i = 0; i < 3; ++i) printf("%e\t", p[eloop].pos[i]);
//		printf("%e\n", p[eloop].rabs);
//		printf("Velocities of electron \n");
//		for (int i = 0; i < 3; ++i) printf("%e\t", p[eloop].vel[i]);
//		printf("%e\n", p[eloop].vabs);
//	}


	free(ini_pos);
	free(new_vel);
	free(ions);
	free(p);
	free(csec_eff);
	free(scatt_proc);
	free(new_e_scale);
	free(ionization);
	free(trip);
	free(sing);
	free(recomb);

	/*
    for (int eloop = 0; eloop < tot_enum; ++eloop) {

        no_of_electron = 1;
        eno = -1;

        while (no_of_electron > 0) {
            iter = 0;
            eno += 1;

            printf("eno %d\n", eno);
            for(int i =0; i < 3; ++i) printf("%f\t", p[eno].pos[i]);
            printf("\n");
            while (p[eno].rabs < Rdrop && p[eno].esp > E_cut_off) {
                printf ("Inside %dth loop of %dth electron from %dth electron \n", iter, no_of_electron, eloop);
                get_csec_eff (p[eno].ek, &csec_eff, &scatt_proc);
                propagate_electron (&p[eno], ions, csec_eff, no_of_ions);

                if (p[eno].scatt_flag == 1) {
                    printf("Scattering\n");
                    if (scatt_proc == 0) do_elastic_scattering (p);
                    else {
                        do_inelastic_scattering (&p[eno], ions, &no_of_ions, scatt_proc, &new_e_scale);
                        if (scatt_proc==1) {
                            printf("ionizing \n");
                            ionization+=1;
                            ++no_of_electron;

                            // Initialise new ion and electron
                            init_ion (&ions[no_of_ions - 1], p[eno].pos);
                            for (int i = 0; i < 3; ++i) new_vel[i] = -1 * new_e_scale * p[eno].vel[i];
                            init_electron (&p[eno + 1], ions, p[eno].pos, new_vel, no_of_ions);

                            // calculate new field for old electron
                            update_force (&p[eno], ions, no_of_ions);

                        }
                        else if ((scatt_proc==2) || (scatt_proc==3)|| (scatt_proc==6)|| (scatt_proc==7)) sing++;
	                    else if ((scatt_proc==4) || (scatt_proc==5)|| (scatt_proc==8)|| (scatt_proc==9)) trip++;
                    }
                }
                ++iter;
            }

            if (p[eno].esp < E_cut_off) {
                printf("Eno %d\n", eno);
                ++p[eno].recomb;
                ++recomb;
                // If recombine, one less ion
                --no_of_ions;
            }

            // one less electron
            --no_of_electron;

        }
        fprintf(resfile,"%d %e %d %d %d %e %e %d %d %d %d %d\n",
               recomb, p[0].rabs, ionization, trip, sing, p[0].ek, p[0].esp,
                p[0].Nscatt_el, p[0].Nscatt_inel, p[0].Nscatt_triplet, p[0].Nscatt_singlet, p[0].Nscatt_ioniz);

        ionization = 0;
        trip = 0;
        sing = 0;
        recomb = 0;

        free (ions);
        free (p);

    }
    fclose(resfile);
    }
*/

	return 0;
}
