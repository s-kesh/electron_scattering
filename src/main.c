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
    int tot_enum = 10000;
	double energy;
	double Rdrop = 1700;
    double ini_pos[3];
    double new_vel[3];
    double csec_eff = 0;
    int scatt_proc = 0;
    int iter = 0;

    int ionization = 0;
    int trip = 0;
    int sing = 0;
    int recomb = 0;

    double new_e_scale = 0;

	int no_of_ions = 0;
	int no_of_electron = 0;
    int eno = 0;

	int no_of_ions_max = 3;

    char results[100] = "/var/home/keshav/Phd/code_files_to_Keshav/new_implementation/results";
    char inname[200];
    FILE *resfile;

	struct p_ion *ions; // pointer to ions
	struct electron *p; // pointer to electrons

    seed = time (NULL);
    init_genrand64 (seed);
	
	make_csec_tables ();
	init_ptab ();

    for (energy = 19; energy < 40; energy += 0.2) {
    sprintf(inname,"%s/Finalvalues_%geV_%fAng.dat",results, energy, Rdrop);
    resfile=fopen(inname,"wt");
    fprintf(resfile,"recomb_ r/Ang  ioniz_ trip_ sing_ Ekin/eV Etot/eV N_el N_inel N_trip N_sing N_ioniz \n");

    for (int eloop = 0; eloop < tot_enum; ++eloop) {


        printf ("Electron loop no %d\n", eloop);
//        printf ("Hello Brother\n");

        ions = malloc (sizeof (struct p_ion) * no_of_ions_max);
        p = malloc (sizeof (struct electron) * no_of_ions_max);

//        printf ("Hello Brother\n");

        init_random_position (ini_pos , Rdrop);
        init_random_ion (ions, ini_pos);
        no_of_ions = 1;
        init_random_electron (p, ions, energy, no_of_ions);
        no_of_electron = 1;
        eno = -1;

//        printf ("Hello Brother\n");
        for(int i =0; i < 3; ++i) printf("%f\t", p[1].pos[i]);
        printf("\n");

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

//        printf("Hello Brother\n");

        free (ions);
        free (p);

    }
    fclose(resfile);
    }

	return 0;
}
