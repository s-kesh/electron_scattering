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
    int tot_enum = (int)1e6;
    double energy;
    double Rdrop = 4000;
    int status = 0;

    double *ini_pos;
    double *csec_eff;
    int *scatt_proc;

    int ionization = 0;
    int trip = 0;
    int sing = 0;
    int recomb = 0;

	int ph_index;
	double photo_energy = 44;
	double Etry, photo_cross;

	FILE *ph_crossfile;
	FILE  *resfilevel, *resfileivel, *resfileipos, *resfilepos;

	char phfilename[80];
	char innamevel[80];
	char innameivel[80];
	char innameipos[80];
	char innamepos[80];
    char cwd[3] = "./";


	printf("Reading photon cross sections\n");

	// Read Photon Energy
	sprintf(phfilename, "%s/datafiles/ph_inter.txt", cwd);
	ph_crossfile = fopen(phfilename, "r");
	ph_index = floor((photo_energy - 20) / 0.01);

	for (int i = 0; i <= ph_index; ++i) {
			fscanf(ph_crossfile, "%lg %lg", &Etry, &photo_cross);
	}

	energy = photo_energy - 24.6;

	fclose(ph_crossfile);


	sprintf(innamevel, "%s/results/vel.dat", cwd);
	resfilevel = fopen(innamevel, "wt");
	sprintf(innameivel, "%s/results/ivel.dat", cwd);
	resfileivel = fopen(innameivel, "wt");
	sprintf(innameipos, "%s/results/ipos.dat", cwd);
	resfileipos = fopen(innameipos, "wt");
	sprintf(innamepos, "%s/results/pos.dat", cwd);
	resfilepos = fopen(innamepos, "wt");




	printf("Generating Intisial electrons\n");

	struct p_ion *ions; // pointer to ions
	struct electron *p; // pointer to electrons

    seed = time (NULL);
    init_genrand64 (seed);

	make_csec_tables ();
	init_ptab ();

    ini_pos = malloc (sizeof (double) * 3 * tot_enum);
    csec_eff = malloc (sizeof (double) * tot_enum);
    scatt_proc = malloc (sizeof (int) * tot_enum);

    ions = malloc (sizeof (struct p_ion) * tot_enum);
    p = malloc (sizeof (struct electron) * tot_enum);

    init_random_position (ini_pos , Rdrop, 1 / (n_He * photo_cross), tot_enum);
    init_ion (ions, ini_pos, tot_enum);
    init_random_electron (p, ions, energy, tot_enum);

	printf("Saving Intisial electrons\n");
    for (int i = 0; i < tot_enum; ++i) {
//		printf("Writing %dth electron to initial file\n", i);
        fprintf(resfileivel, "%f %f %f %f %f\n", p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs, p[i].esp);
        fprintf(resfileipos, "%f %f %f %f\n", p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs);
//		printf("Done\n");
    }

	fclose(resfileivel);
	fclose(resfileipos);


	printf("Propogating electrons\n");
    while (1) {
        get_csec_eff (p, csec_eff, scatt_proc, tot_enum);
        propagate_electron (p, ions, csec_eff, tot_enum);
        scatter_electron(p, ions, scatt_proc, &status, Rdrop, tot_enum);
        if (status == 1) break;
    }

	final_step(p, ions, tot_enum);

	printf("Saving Final electrons\n");
    for (int i = 0; i < tot_enum; ++i) {
//		printf("Writing %dth electron to initial file\n", i);
        fprintf(resfilevel, "%f %f %f %f %f\n", p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs, p[i].esp);
        fprintf(resfilepos, "%f %f %f %f\n", p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs);
//		printf("Done\n");
    }

	fclose(resfilevel);
	fclose(resfilepos);


    free(ini_pos);
    free(csec_eff);
    free(scatt_proc);
    free (ions);
    free (p);

    return 0;
}
