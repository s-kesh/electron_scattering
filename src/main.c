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
	double photon_energy = 0.0;
	double energy = 0.0;
	double Rdrop = 0.0;
    int mini = 0; // MidFile Flag

    // Read Input from CLI
    if (argc < 4) {
        printf("Please pass arguments \n");
        printf("<binary> <radius (ang)> <no of electrons> <photon energy (eV)> <flag>\n");
        return -1;
    }
    else {
        sscanf(argv[1], "%lf", &Rdrop);
        sscanf(argv[2], "%d", &tot_enum);
        sscanf(argv[3], "%lf", &photon_energy);
        sscanf(argv[4], "%d", &mini);
    }


	int ph_index = 0.0;
	double Etry = 0.0, photo_cross = 0.0;

	FILE *ph_crossfile;

	char pwd[3] = "./";
	char phfilename[80];

	// Read Photon Energy
	sprintf(phfilename, "%s/datafiles/ph_inter.txt", pwd);
	ph_crossfile = fopen(phfilename, "r");
	ph_index = floor((photon_energy - 20) / 0.01);

	for (int i = 0; i <= ph_index; ++i) {
		fscanf(ph_crossfile, "%lg %lg", &Etry, &photo_cross);
	}

	energy = photon_energy - 24.6;

	fclose(ph_crossfile);

     double rtry = 0.0, ntry = 0.0, density = 0.0;
    // Read Helium Density (1 / ang³)
    FILE *densityfile;
    char densityfilename[80];
    sprintf (densityfilename, "%s/datafiles/density.dat", pwd);
    densityfile = fopen (densityfilename, "r");
    while(1) {
      fscanf(densityfile, "%lg\t%lg\t%lg", &rtry, &ntry, &density);
      if (rtry >= Rdrop)
        break;
    }
    fclose (densityfile);

    printf("Radius %lg nm, Photon Energy %lg eV, Density %lg\n", Rdrop / 10, photon_energy,density);


	// Initialize Tables
	make_csec_tables();
	init_ptab();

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
        double csec_eff = 0.0;
        int scatt_proc = 0.0;

		struct electron *sp = (struct electron *)malloc (sizeof(struct electron) * per_proc);
		struct p_ion *sion = (struct p_ion *)malloc (sizeof(struct p_ion) * per_proc);

		// MPI RECEIVE electron position and momentums
		MPI_Recv(sp, sizeof(struct electron) * per_proc, MPI_BYTE, 0, 0, MPI_COMM_WORLD, &status);
		MPI_Recv(sion, sizeof(struct p_ion) * per_proc, MPI_BYTE, 0, 1, MPI_COMM_WORLD, &status);


        FILE  *resfileimi;
        char innameimi[100] = "";


		// Meat of Simulation
		for (int i = 0; i < per_proc; ++ i) {
            if (mini) {
                sprintf(innameimi, "%s/results/ime_%d_%02.2f_%05d.dat"
                    , pwd, sp[i].id, photon_energy, (int)Rdrop);
                resfileimi = fopen(innameimi, "wt");
                fprintf(resfileimi, "ID time ion_x ion_y ion_z ion_r x y z r vx vy vz v eKE ePE eE Nscatt_el Nscatt_inel Last_scat_proc\n");
            }
			while (1) {
                if (mini) { //&& sp[i].t >= j)
                    fprintf(resfileimi, "%d %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %d %d %d\n",
                            sp[i].id, sp[i].t,
                            sion[i].pos[0], sion[i].pos[1], sion[i].pos[2], sion[i].rabs,
                            sp[i].pos[0], sp[i].pos[1], sp[i].pos[2], sp[i].rabs,
                            sp[i].vel[0], sp[i].vel[1], sp[i].vel[2], sp[i].vabs,
                            sp[i].ek, sp[i].phi, sp[i].esp,
                            sp[i].Nscatt_el, sp[i].Nscatt_inel, sp[i].last_scat_proc);
//                    j = j + 10;
                }

				get_csec_eff(sp + i, &csec_eff, &scatt_proc);
				propagate_electron(sp + i, sion + i, csec_eff, density);
				scatter_electron(sp + i, sion + i, scatt_proc, Rdrop);

				if (sp[i].status == 1) break;
			}
            if (mini) {
                fprintf(resfileimi, "%d %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %d %d %d\n",
                        sp[i].id, sp[i].t,
                        sion[i].pos[0], sion[i].pos[1], sion[i].pos[2], sion[i].rabs,
                        sp[i].pos[0], sp[i].pos[1], sp[i].pos[2], sp[i].rabs,
                        sp[i].vel[0], sp[i].vel[1], sp[i].vel[2], sp[i].vabs,
                        sp[i].ek, sp[i].phi, sp[i].esp,
                        sp[i].Nscatt_el, sp[i].Nscatt_inel, sp[i].last_scat_proc);
                fclose(resfileimi);
            }
//			final_step(sp + i, sion + i);
		}

		// MPI SEND electron position and momentums
		MPI_Send(sp, sizeof(struct electron) * per_proc, MPI_BYTE, 0, 0, MPI_COMM_WORLD);
		MPI_Send(sion, sizeof(struct p_ion) * per_proc, MPI_BYTE, 0, 1, MPI_COMM_WORLD);

		free(sp);
		free(sion);

	}
	else {
        int pid = 0;
		// Initialize Random Number Generator
		seed = time(NULL);
		init_genrand64(seed - pid);

        /* Filename Holder for output */
        char innamefin[80];
        char innameini[80];
        /* Files for Output */
        FILE  *resfileini, *resfilefin;

        sprintf(innameini, "%s/results/ini_%02.2f_%05d.dat"
            , pwd, photon_energy, (int)Rdrop);
        sprintf(innamefin, "%s/results/fin_%02.2f_%05d.dat"
            , pwd, photon_energy, (int)Rdrop);

        double csec_eff = 0.0;
        int scatt_proc = 0.0;

        double *ini_pos = (double *)malloc(sizeof(double) * 3 * tot_enum);

        struct p_ion *ions = (struct p_ion *)malloc(sizeof(struct p_ion) * tot_enum);
        struct electron *p = (struct electron *)malloc(sizeof(struct electron) * tot_enum);

		int per_proc = floor(1.0 * tot_enum / np);

		// Generate ions and electrons
		for (int i = 0; i < tot_enum; ++ i) {
			init_random_position(ini_pos + 3 * i, Rdrop, 1 / (n_He * photo_cross));
			init_ion(ions + i , ini_pos + 3 * i);
			init_random_electron(p + i, ions + i, energy);
            ions[i].id = i;
            p[i].id = i;
		}
        free(ini_pos);

		// Save in a file
        resfileini = fopen(innameini, "wt");
        fprintf(resfileini, "ID time ion_x ion_y ion_z ion_r x y z r vx vy vz v eKE ePE eE Nscatt_el Nscatt_inel Last_scat_proc\n");
		for (int i = 0; i < tot_enum; ++i) {
            fprintf(resfileini, "%d %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %d %d %d\n",
                    p[i].id, p[i].t,
                    ions[i].pos[0], ions[i].pos[1], ions[i].pos[2], ions[i].rabs,
                    p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs,
                    p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs,
                    p[i].ek, p[i].phi, p[i].esp,
                    p[i].Nscatt_el, p[i].Nscatt_inel, p[i].last_scat_proc);
		}
        fclose(resfileini);


		// MPI SEND electron and ions to other processor
		for (int other = 1; other < np; ++other) {
			MPI_Send(p + (other - 1) * per_proc,
                    sizeof(struct electron) * per_proc,
                    MPI_BYTE, other, 0, MPI_COMM_WORLD);
			MPI_Send(ions + (other - 1) * per_proc,
                    sizeof(struct p_ion) * per_proc,
                    MPI_BYTE, other, 1, MPI_COMM_WORLD);
		}

        FILE  *resfileimi;
        char innameimi[100] = "";


		// Run its part of simulation
		// Meat of Simulation
		for (int i = (np - 1) * per_proc; i < tot_enum; ++ i) {

            if (mini) {
                sprintf(innameimi, "%s/results/ime_%d_%02.2f_%05d.dat"
                    , pwd, p[i].id, photon_energy, (int)Rdrop);
                resfileimi = fopen(innameimi, "wt");
                fprintf(resfileimi, "ID time ion_x ion_y ion_z ion_r x y z r vx vy vz v eKE ePE eE Nscatt_el Nscatt_inel Last_scat_proc\n");
            }
			while (1) {
                if (mini) {
                    fprintf(resfileimi, "%d %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %d %d %d\n",
                            p[i].id, p[i].t,
                            ions[i].pos[0], ions[i].pos[1], ions[i].pos[2], ions[i].rabs,
                            p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs,
                            p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs,
                            p[i].ek, p[i].phi, p[i].esp,
                            p[i].Nscatt_el, p[i].Nscatt_inel, p[i].last_scat_proc);
                }
                get_csec_eff(p + i, &csec_eff, &scatt_proc);
                propagate_electron(p + i, ions + i, csec_eff, density);
                scatter_electron(p + i, ions + i, scatt_proc, Rdrop);
                if (p[i].status == 1) break;
            }
            if (mini) {
                fprintf(resfileimi, "%d %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %d %d %d\n",
                        p[i].id, p[i].t,
                        ions[i].pos[0], ions[i].pos[1], ions[i].pos[2], ions[i].rabs,
                        p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs,
                        p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs,
                        p[i].ek, p[i].phi, p[i].esp,
                        p[i].Nscatt_el, p[i].Nscatt_inel, p[i].last_scat_proc);
                fclose(resfileimi);
            }
//            final_step(p + i, ions + i);
        }

        resfilefin = fopen(innamefin, "wt");
        fprintf(resfilefin, "ID time ion_x ion_y ion_z ion_r x y z r vx vy vz v eKE ePE eE Nscatt_el Nscatt_inel Last_scat_proc\n");

        struct electron *mp = (struct electron *)malloc (sizeof(struct electron) * per_proc);
        struct p_ion *mion = (struct p_ion *)malloc (sizeof(struct p_ion) * per_proc);

        // MPI RECEIVE electron position and momentums from its slaves
        // And write them to output file
        for (int other = 1; other < np; ++other) {
            MPI_Recv(mp, sizeof(struct electron) * per_proc, MPI_BYTE, other, 0, MPI_COMM_WORLD, &status);
            MPI_Recv(mion, sizeof(struct p_ion) * per_proc, MPI_BYTE, other, 1, MPI_COMM_WORLD, &status);
            for (int i = 0; i < per_proc; ++i) {
                fprintf(resfilefin, "%d %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %d %d %d\n",
                        mp[i].id, mp[i].t,
                        mion[i].pos[0], mion[i].pos[1], mion[i].pos[2], mion[i].rabs,
                        mp[i].pos[0], mp[i].pos[1], mp[i].pos[2], mp[i].rabs,
                        mp[i].vel[0], mp[i].vel[1], mp[i].vel[2], mp[i].vabs,
                        mp[i].ek, mp[i].phi, mp[i].esp,
                        mp[i].Nscatt_el, mp[i].Nscatt_inel, mp[i].last_scat_proc);
            }
        }

        // Write its own electrons to output files
        for (int i = (np - 1) * per_proc; i < tot_enum; ++i) 			{
            fprintf(resfilefin, "%d %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %d %d %d\n",
                    p[i].id, p[i].t,
                    ions[i].pos[0], ions[i].pos[1], ions[i].pos[2], ions[i].rabs,
                    p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs,
                    p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs,
                    p[i].ek, p[i].phi, p[i].esp,
                    p[i].Nscatt_el, p[i].Nscatt_inel, p[i].last_scat_proc);
        }

        fclose(resfilefin);

        free(mp);
        free(ions);
        free(p);
    }
    MPI_Finalize();
    return 0;
}
