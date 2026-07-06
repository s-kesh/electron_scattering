#ifndef ESCATTER_H_
#define ESCATTER_H_

#include "config.h"

struct p_ion {
    int id; //id to remember
	double pos[3];
	double rabs;
};

struct electron {
  int id; //id to remember
	double t, dt;
	int q;
	double m;

	double pos[3];
	double vel[3];
	double rabs;
	double vabs;
	double rabs_max;
	double v_ini;

	double Efld[3];
	double ek;
	double phi;
	double esp;

	int scatt_flag;

    int last_scat_proc;
	int Nscatt_el;
	int Nscatt_inel;
	int Nscatt_ioniz;
	int Nscatt_singlet;
	int Nscatt_triplet;
	int recomb;

	int status; // 0/1: in/out simulation
};


struct Etab_csec_type {
	double csec[Etab_n];
	double dsigma[Etab_n * ntab];
	double ptheta[Etab_n * ntab];

	int proctype;           // 0 - elastic ;  1 - impact excitation
	double Eth;             // threshold energy
	char procinfo[20];      // process info string

	double E_act;
	double csec_act;
};


/* some important functions */

double sqvec(double *);
double norm(double *);
double distance(double *, double *);
double inv_vec(double *);
double int_erf(double);  // Simpson Integartion

/* other functions */
void make_csec_tables(void);
void init_ptab(void);
double sample_theta(double, struct Etab_csec_type *);
void get_random_vector(double *, double);
void get_scattered_vector(double *, double);

void init_random_position(double *, double, double);
void init_ion(struct p_ion *, double *);

void init_random_ion(struct p_ion *, double *, int);
void init_random_electron(struct electron *, struct p_ion *, double);

void update_force(struct electron *, struct p_ion *);
void init_electron(struct electron *, struct p_ion *, double *
		   , double *, int);
// void init_ion (struct p_ion *, double *);

void get_csec_eff(struct electron *, double *, int *);
void propagate_electron(struct electron *, struct p_ion *
			, double, double);

void scatter_electron(struct electron *, struct p_ion *, int
		      , double);
void do_elastic_scattering(struct electron *);
void do_inelastic_scattering(struct electron *, int);

void final_step(struct electron *, struct p_ion *);

#endif
