#ifndef ESCATTER_H_
#define ESCATTER_H_

#include "constant.h"
#include "config.h"

struct ion {
	double *pos;
	double rabs;
};

struct electron {
	double t, dt;
	int q;
	double m;

	double *pos;
	double *vel;
	double rabs;
	double vabs;
	double r_ini;
	double v_ini;

	double *Efld;
	double ek;
	double phi;
	double esp;

	int scatt_flag;
	int Nscatt_el;
	int Nscatt_inel;
	int Nscatt_ioniz;
	int Nscatt_singlet;
	int Nscatt_triplet;
};


struct Etab_csec_type	{
	double csec[Etab_n];
	double dsigma[Etab_n*ntab];
	double ptheta[Etab_n*ntab];

	int	proctype;	// 0 - elastic ;  1 - impact excitation
	double Eth;	// threshold energy
	char   procinfo[20];	// process info string

	double E_act;
	double csec_act;
};


/* some important functions */

double sqvec(double *);
double norm(double *);
double distance(double *, double *);
double inv_vec(double *);
double int_erf(double); // Simpson Integartion

/* other functions */
void make_csec_tables(void);
void init_ptab(void);
double sample_theta(double, struct Etab_csec_type *);
void get_random_vector(double *, double);
void get_scattered_vector(double *, double);

void init_random_position(double *, double);
void init_random_ion(struct ion *, double *);
void init_random_electron(struct electron *, struct ion *, double, int);

void update_force(struct electron *, struct ion *, int);
void init_electron(struct electron *, struct ion *, double *, double *, int);

void get_csec_eff(double, double *, int *);
void propagate_electron(struct electron *, struct ion *, double, int);

void do_elastic_scattering(struct electron *);
void do_inelastic_scattering(struct electron *, struct ion *, int *, int, double *);

#endif
