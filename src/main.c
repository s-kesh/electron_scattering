#include "rand_mt19937-64.h"
#include "config.h"
#include "escatter.h"

// Include MPI
#include <mpi.h>

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

int main (int argc, char *argv[])
{
	unsigned long long seed;
	int tot_enum = (int)1e6;
	double energy = 0.0;
	double Rdrop = 0.0;

	double csec_eff = 0.0;
	int scatt_proc = 0.0;

	double *ini_pos = (double *)malloc(sizeof(double) * 3 * tot_enum);

	struct p_ion *ions = (struct p_ion *)malloc(sizeof(struct p_ion) * tot_enum);
	struct electron *p = (struct electron *)malloc(sizeof(struct electron) * tot_enum);

	int ph_index = 0.0;
	double photon_energy = 0.0;
	double Etry = 0.0, photo_cross = 0.0;

	FILE *ph_crossfile;

	/* Files for Output */
	FILE  *resfilevel, *resfileivel, *resfileipos, *resfilepos;

	char pwd[3] = "./";
	char phfilename[80];

	/* Filename Holder for output */
	char innamevel[80];
	char innameivel[80];
	char innameipos[80];
	char innamepos[80];

	// Reading Parameters from Command Line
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


	// Initialize Tables
	make_csec_tables();
	init_ptab();


	sprintf(innameivel, "%s/results/ivel_%02.2f_%05d.dat"
		, pwd, photon_energy, (int)Rdrop);
	resfileivel = fopen(innameivel, "wt");
	sprintf(innameipos, "%s/results/ipos_%02.2f_%05d.dat"
		, pwd, photon_energy, (int)Rdrop);
	resfileipos = fopen(innameipos, "wt");


	sprintf(innamevel, "%s/results/vel_%02.2f_%05d.dat"
		, pwd, photon_energy, (int)Rdrop);
	resfilevel = fopen(innamevel, "wt");
	sprintf(innamepos, "%s/results/pos_%02.2f_%05d.dat"
		, pwd, photon_energy, (int)Rdrop);
	resfilepos = fopen(innamepos, "wt");

	/* Paralization using openMPI
     */
	int np; // Number of Processes
	int pid; // Process Id
	MPI_Status status;

	MPI_Init(&argc, &argv);
	MPI_Comm_size(MPI_COMM_WORLD, &np);
	MPI_Comm_rank(MPI_COMM_WORLD, &pid);

	if (pid != 0) {
		// Initialize Random Number Generator
		seed = time(NULL);
		init_genrand64(seed - pid);
		int per_proc = floor(1.0 * tot_enum / np);

		struct electron *sp = (struct electron *)malloc (sizeof(struct electron) * per_proc);
		struct p_ion *sion = (struct p_ion *)malloc (sizeof(struct p_ion) * per_proc);

		// MPI RECEIVE electron position and momentums
		MPI_Recv(sp, sizeof(struct electron) * per_proc, MPI_BYTE, 0, 0, MPI_COMM_WORLD, &status);
		MPI_Recv(sion, sizeof(struct p_ion) * per_proc, MPI_BYTE, 0, 1, MPI_COMM_WORLD, &status);

		// Meat of Simulation
		for (int i = 0; i < per_proc; ++ i) {
			while (1) {
				get_csec_eff(sp + i, &csec_eff, &scatt_proc);
				propagate_electron(sp + i, sion + i, csec_eff);
				scatter_electron(sp + i, sion + i, scatt_proc, Rdrop);
				if (sp[i].status == 1) break;
			}
			final_step(sp + i, sion + i);
		}
		// MPI SEND electron position and momentums
		MPI_Send(sp, sizeof(struct electron) * per_proc, MPI_BYTE, 0, 0, MPI_COMM_WORLD);

		free(sp);
		free(sion);

	}
	else {
        int pid = 0;
		// Initialize Random Number Generator
		seed = time(NULL);
		init_genrand64(seed - pid);

		int per_proc = floor(1.0 * tot_enum / np);
		int mas_proc = tot_enum - ((np - 1) * per_proc);

		// Generate ions and electrons
		for (int i = 0; i < tot_enum; ++ i) {
			init_random_position(ini_pos + 3 * i, Rdrop, 1 / (n_He * photo_cross));
			init_ion(ions + i , ini_pos + 3 * i);
			init_random_electron(p + i, ions + i, energy);
            ions[i].id = i;
            p[i].id = i;
		}

		// Save in a file
		for (int i = 0; i < tot_enum; ++i) {
			fprintf(resfileivel, "%f %f %f %f %f\n"
				, p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs, p[i].esp);
			fprintf(resfileipos, "%f %f %f %f\n"
				, p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs);
		}


		// MPI SEND electron and ions to other processor
		for (int other = 1; other < np; ++other) {
			MPI_Send(p + other * per_proc, sizeof(struct electron) * per_proc, MPI_BYTE, other, 0, MPI_COMM_WORLD);
			MPI_Send(ions + other * per_proc, sizeof(struct p_ion) * per_proc, MPI_BYTE, other, 1, MPI_COMM_WORLD);
		}

		// Run its part of simulation
		// Meat of Simulation
		for (int i = 0; i < mas_proc; ++ i) {
			while (1) {
				get_csec_eff(p + i, &csec_eff, &scatt_proc);
				propagate_electron(p + i, ions + i, csec_eff);
				scatter_electron(p + i, ions + i, scatt_proc, Rdrop);
				if (p[i].status == 1) break;
			}
			final_step(p + i, ions + i);
		}

		for (int i = 0; i < mas_proc; ++i) 			{
			fprintf(resfilevel, "%f %f %f %f %f\n"
				, p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs, p[i].esp);
			fprintf(resfilepos, "%f %f %f %f\n"
				, p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs);
		}

		struct electron *mp = (struct electron *)malloc (sizeof(struct electron) * per_proc);

		// MPI RECEIVE electron position and momentums
		for (int other = 1; other < np; ++other) {
			MPI_Recv(mp, sizeof(struct electron) * per_proc, MPI_BYTE, other, 0, MPI_COMM_WORLD, &status);
			for (int i = 0; i < per_proc; ++i) {
				fprintf(resfilevel, "%d %f %f %f %f %f\n"
					, mp[i].id, mp[i].vel[0], mp[i].vel[1], mp[i].vel[2], mp[i].vabs, mp[i].esp);
				fprintf(resfilepos, "%d %f %f %f %f\n"
					, mp[i].id, mp[i].pos[0], mp[i].pos[1], mp[i].pos[2], mp[i].rabs);
			}
		}


		free(mp);
	}

	MPI_Finalize();

	fclose(resfileivel);
	fclose(resfileipos);
	fclose(resfilevel);
	fclose(resfilepos);

	free(ini_pos);
	free(ions);
	free(p);

	return 0;
}
