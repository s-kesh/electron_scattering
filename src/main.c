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
	double energy = 2;
	double Rdrop = 1700;
    int status = 0;

    double *ini_pos;
    double *csec_eff;
    int *scatt_proc;

    int ionization = 0;
    int trip = 0;
    int sing = 0;
    int recomb = 0;
    
	FILE  *resfilevel, *resfileivel, *resfileipos, *resfilepos;

	char innamevel[80];
	char innameivel[80];
	char innameipos[80];
	char innamepos[80];
    char cwd[3] = "./";
 
    
	sprintf(innamevel, "%s/results/vel.dat", cwd);
	resfilevel = fopen(innamevel, "wt");
	sprintf(innameivel, "%s/results/ivel.dat", cwd);
	resfileivel = fopen(innameivel, "wt");
	sprintf(innameipos, "%s/results/ipos.dat", cwd);
	resfileipos = fopen(innameipos, "wt");
	sprintf(innamepos, "%s/results/pos.dat", cwd);
	resfilepos = fopen(innamepos, "wt");


    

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
    
    init_random_position (ini_pos , Rdrop, tot_enum);
    init_ion (ions, ini_pos, tot_enum);
    init_random_electron (p, ions, energy, tot_enum);
    
    for (int i = 0; i < tot_enum; ++i) {
        fprintf(resfileivel, "%f  %f  %f %f %f\n", p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs, p[i].esp);
        fprintf(resfileipos, "%f  %f  %f %f\n", p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs);
    }
 

    while (1) {
        get_csec_eff (p, csec_eff, scatt_proc, tot_enum);
        propagate_electron (p, ions, csec_eff, tot_enum);
        scatter_electron(p, ions, scatt_proc, &status, Rdrop, tot_enum);
        if (status == 1) break;
    }

    for (int i = 0; i < tot_enum; ++i) {
        fprintf(resfilevel, "%f  %f  %f %f %f\n", p[i].vel[0], p[i].vel[1], p[i].vel[2], p[i].vabs, p[i].esp);
        fprintf(resfilepos, "%f  %f  %f %f\n", p[i].pos[0], p[i].pos[1], p[i].pos[2], p[i].rabs);
    }

	fclose(resfilevel);
	fclose(resfileivel);
	fclose(resfileipos);
	fclose(resfilepos);


    free(ini_pos);
    free(csec_eff);
    free(scatt_proc);
    free (ions);
    free (p);

	return 0;
}