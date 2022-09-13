#include "rand_mt19937-64.h"
#include "constant.h"
#include "config.h"
#include "escatter.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

int main(int argc, char *argv[])
{
	unsigned long long seed;
	int tot_enum = (int)1e6;
	double energy = 0.0;
	double Rdrop = 0.0;
	int status = 0;
	int recomb = 0;

	double *ini_pos = malloc(sizeof(double) * 3 * tot_enum);
	double *csec_eff = malloc(sizeof(double) * tot_enum);
	int *scatt_proc = malloc(sizeof(int) * tot_enum);

	struct p_ion *ions = malloc(sizeof(struct p_ion) * tot_enum);
	struct electron *p = malloc(sizeof(struct electron) * tot_enum);

	int ph_index = 0.0;
	double photon_energy = 0.0;
	double Etry = 0.0, photo_cross = 0.0;

	FILE *ph_crossfile;
	FILE  *resfilevel, *resfileivel, *resfileipos, *resfilepos;

	char pwd[3] = "./";
	char phfilename[80];
	char innamevel[80];
	char innameivel[80];
	char innameipos[80];
	char innamepos[80];

	sscanf(argv[1], "%lf", &Rdrop);
	sscanf(argv[2], "%d", &tot_enum);
	sscanf(argv[3], "%lf", &photon_energy);

	// Read Photon Energy
	sprintf(phfilename, "%s/datafiles/ph_inter.txt", pwd);
	ph_crossfile = fopen(phfilename, "r");
	ph_index = floor((photon_energy - 20) / 0.01);

	for (int i = 0; i <= ph_index; ++i) {
		fscanf(ph_crossfile, "%lg %lg", &Etry, &photo_cross);
	}

	energy = photon_energy - 24.6;

	fclose(ph_crossfile);
	seed = time(NULL);
	init_genrand64(seed);

	make_csec_tables();
	init_ptab();

	init_random_position(ini_pos, Rdrop, 1 / (n_He * photo_cross), tot_enum);
	init_ion(ions, ini_pos, tot_enum);
	init_random_electron(p, ions, energy, tot_enum);

	sprintf(innameivel, "%s/results/ivel_%02.2f_%05d.dat"
		, pwd, photon_energy, (int)Rdrop);
	resfileivel = fopen(innameivel, "wt");
	sprintf(innameipos, "%s/results/ipos_%02.2f_%05d.dat"
		, pwd, photon_energy, (int)Rdrop);
	resfileipos = fopen(innameipos, "wt");

	for (int i = 0; i < tot_enum; ++i) {
		fprintf(resfileivel, "%f %f %f %f %f\n"
			, p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs, p[i].esp);
		fprintf(resfileipos, "%f %f %f %f\n"
			, p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs);
	}

	fclose(resfileivel);
	fclose(resfileipos);

	while (1) {
		get_csec_eff(p, csec_eff, scatt_proc, tot_enum);
		propagate_electron(p, ions, csec_eff, tot_enum);
		scatter_electron(p, ions, scatt_proc, &status, Rdrop, tot_enum);
		if (status != 0)
			break;
	}

	final_step(p, ions, tot_enum);

	recomb = 0;
	for (int i = 0; i < tot_enum; ++i) {
		if (p[i].rabs < Rdrop)
			recomb += 1;
	}

	sprintf(innamevel, "%s/results/vel_%02.2f_%05d.dat"
		, pwd, photon_energy, (int)Rdrop);
	resfilevel = fopen(innamevel, "wt");
	sprintf(innamepos, "%s/results/pos_%02.2f_%05d.dat"
		, pwd, photon_energy, (int)Rdrop);
	resfilepos = fopen(innamepos, "wt");

	for (int i = 0; i < tot_enum; ++i) {
//		printf("%d %e %e %e %d %d\n",
//				(int)(p[i].rabs < Rdrop), p[i].rabs, p[i].ek
//               , p[i].esp, p[i].Nscatt_el, p[i].Nscatt_inel);
		fprintf(resfilevel, "%f %f %f %f %f\n"
			, p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs, p[i].esp);
		fprintf(resfilepos, "%f %f %f %f\n"
			, p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs);
	}

	printf("%f\t%d\t%f\n", Rdrop / 10, recomb, (1.0 * recomb) / tot_enum);

	fclose(resfilevel);
	fclose(resfilepos);

	free(ini_pos);
	free(csec_eff);
	free(scatt_proc);
	free(ions);
	free(p);

	return 0;
}
