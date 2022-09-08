#include "rand_mt19937-64.h"
#include "constant.h"
#include "escatter.h"
#include "config.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

struct Etab_csec_type Etab_list[10];
int Etab_list_n = 0;
//
// energy step in the tables, which go from 0 to Emax in Etab_n steps
double Etab_step = (double)Etab_Emax/ (Etab_n-1);

// erf potential & force lookup tables
double ptab_V[ptab_n];
double ptab_F[ptab_n];
double ptab_rabs_max, ptab_step, ptab_step_inv;

double M = 4.0*amu;
double m = M_EL;

double dtab = PI/ (ntab-1);  /*  step in Theta tables in radiants */
double dsigma[ntab];

double ptheta_tab_step = 1.0/ (ntab-1);
double ptheta_tab_step_inv = ntab - 1;
double sigma_tot, sigma_iso;
double sigma_tot_tab[ntab];
char directory[80] = "/var/home/keshav/Phd/code_files_to_Keshav/new_implementation";

void    make_csec_tables()
/* ############################################################### */
/* make_csec_tables: Reads elastic scattering cross sections from file "scatt_mat.dat"  */
/* and calculates inelastic cross sections using formulae from paper Ralchenko et al. */
/* and saves them in Etab_list and writes them into file Etabs.dat */
/* ############################################################### */
{
        int    Eind,itheta,ti,ioff,ploop,ind;
        struct Etab_csec_type *pEtab;
        double A1,A2,A3,A4,A5,A6;
        double DeltaE,Ry,A0,gl;
        double Etmp,x,csec,Omega;
        double Ein,csin;
        char   inname[500];
        char   innname[500];
        double cum_sigma[ntab],sigma_tot,p,pl,pr,gain,theta;
        FILE *outdat,*indat;

/*  ######### elastic: Etab_list_n = 0 ########## */
        pEtab=&(Etab_list[Etab_list_n]);  Etab_list_n++;
        pEtab->proctype=0;
        pEtab->Eth     =0;
        sprintf(pEtab->procinfo,"elastic");
        /* load cross sections */
        sprintf(inname,"%s/datafiles/scatt_mat222.dat", directory);
        indat=fopen(inname,"rt");
        if (indat==NULL)
        {
                printf("scattering matrix file <%s> not foud !!!!",inname);
                getchar();
                exit(0);
        }
        for (Eind=0;Eind<Etab_n;Eind++)
                {
                        ioff=Eind*ntab;
                        fscanf(indat,"%lg %lg",&Ein,&csin);
                        pEtab->csec[Eind]=csin;
                        for (itheta=0;itheta<ntab;itheta++)
                        {
                                fscanf(indat,"%lg ",&csin);
                                pEtab->dsigma[ioff+itheta]=csin;
                        }
                        /*   now dsigma for this energy is available*/
                        /*   integrate => sigma_tot and sigma_iso */
                        /*   sig_tot= 2*pi \int_0^pi dsigma*sin(theta) dtheta  */
                        sigma_tot=0;
                        sigma_tot_tab[0]=0;
                        for (itheta=1;itheta<ntab;itheta++)
                                {
                                        theta=dtab*itheta;
                                        sigma_tot+=2.0*PI*0.5*dtab*(pEtab->dsigma[ioff+itheta-1]*sin(theta-dtab)+pEtab->dsigma[ioff+itheta]*sin(theta));
                                        cum_sigma[itheta]=sigma_tot; // cumulative sum; needed later for inversion
                                }

                        /* now do inversion to get theta(p), p=0..1 is signal fraction  */
                        ind=1;
                        for (ploop=0;ploop<ntab;ploop++)
                                {
                                        p=ptheta_tab_step*ploop;   /* target fraction p in table*/
                                        while ((cum_sigma[ind]/sigma_tot<p) && (ind<ntab-1)) ind++; /* increase ind until corresponding fraction (sigcum[ind]/sigtot) exceeds or is equal to p */
                                        pl=cum_sigma[ind-1]/sigma_tot;  pr=cum_sigma[ind]/sigma_tot;  /* left & right adjacent sample points*/
                                        gain=(p-pl)/(pr-pl);  /* gain is weight of right point */
                                        pEtab->ptheta[ioff+ploop]=dtab*((ind-1.0)*(1.0-gain)+gain*ind);
                                }
//			printf("E=%g   stot=%g / %g \n",Ein,pEtab->csec[Eind],sigma_tot);
            }

/* ########## inelastic impact ionization: Etab_list_n = 1  ########## */
        DeltaE=24.6; 	Ry=13.6; A0=0.51E-10;
        A1=5.857E-1; 	A2=-4.457E-1; 	A3=7.680E-1; 	A4=-2.521; 	A5=3.317; 	A6=0;
        pEtab=&(Etab_list[Etab_list_n]);  Etab_list_n++;
        pEtab->proctype=1;
        pEtab->Eth=DeltaE;
        sprintf(pEtab->procinfo,"impioni");

        for (Eind=0;Eind<Etab_n;Eind++)
                {
                        Etmp=(double)Eind*Etab_step;
                        x=Etmp/DeltaE;
                        if (x>1)
                                {
                                        csec=1E3/(DeltaE*Etmp)*
                                           (A1*log(x)+
                                            A2*(1.0-1.0/x)+
                                                A3*pow(1.0-1.0/x,2)+
                                                A4*pow(1.0-1.0/x,3)+
                                                A5*pow(1.0-1.0/x,4)+
                                                A6*pow(1.0-1.0/x,5));
                                }
                        else csec=0;
                        pEtab->csec[Eind]=csec;
                }

/* ########## inelastic impact excitation: dipole allowed 1S1=>2P1; Etab_list_n = 2 ########## */
        DeltaE=21.22; 	Ry=13.6; A0=0.51E-10;
        A1=7.087E-01; 	A2=-9.347E-2; 	A3=-1.598; 	A4=2.986; 	A5=-1.293; 	A6=3.086E-1; 	gl=1;

        pEtab=&(Etab_list[Etab_list_n]);  Etab_list_n++;
        pEtab->proctype=1;
        pEtab->Eth=DeltaE;
        sprintf(pEtab->procinfo,"impexc_2P1");

        for (Eind=0;Eind<Etab_n;Eind++)
                {
                        Etmp=(double)Eind*Etab_step;
                        x=Etmp/DeltaE;
                        if (x>1)
                                {
                                        Omega=(A1*log(x)+A2+A3/x+A4/(x*x)+A5/(x*x*x))*(x+1)/(x+A6);
                                        csec=PI*A0*A0*Ry/(gl*Etmp)*Omega;
                                }
                        else csec=0;
                        pEtab->csec[Eind]=csec/1E-20;
                }

/* ########## inelastic impact excitation: dipole forbidden 1S1=>2S1; Etab_list_n = 3 ########## */
        DeltaE=20.62; 	Ry=13.6;    A0=0.51E-10;
        A1=1.888E-01; A2=-5.754E-1; A3=3.439; A4=-2.088; A5=2.544E+1; gl=1;

        pEtab=&(Etab_list[Etab_list_n]);  Etab_list_n++;
        pEtab->proctype=1;
        pEtab->Eth=DeltaE;
        sprintf(pEtab->procinfo,"impexc_2S1");

        for (Eind=0;Eind<Etab_n;Eind++)
                {
                        Etmp=(double)Eind*Etab_step;
                        x=Etmp/DeltaE;
                        if (x>1)
                                {
                                        Omega=(A1+A2/x+A3/(x*x)+A4/(x*x*x))*(x*x)/(x*x+A5);
                                        csec=PI*A0*A0*Ry/(gl*Etmp)*Omega;
                                }
                        else csec=0;
                        pEtab->csec[Eind]=csec/1E-20;
                }

        // CHECK below  ** Hatem

/* ########## inelastic impact excitation: Spin-forbidden 1S1=>2P3; Etab_list_n = 4 ########## */ // Eq. 4 (Spin-forbidden transitions)
        DeltaE=20.96; 	Ry=13.6;    A0=0.51E-10;
        A1=2.823E-01; A2=2.048; A3=5.287; A4=-7.363; A5=2.728E+1; gl=1;

        pEtab=&(Etab_list[Etab_list_n]);  Etab_list_n++;
        pEtab->proctype=1;
        pEtab->Eth=DeltaE;
        sprintf(pEtab->procinfo,"impexc_2P3");

        for (Eind=0;Eind<Etab_n;Eind++)
                {
                        Etmp=(double)Eind*Etab_step;
                        x=Etmp/DeltaE;
                        if (x>1)
                                {
                                        Omega=(A1+A2/x+A3/(x*x)+A4/(x*x*x))*(1)/(x*x+A5);
                                        csec=PI*A0*A0*Ry/(gl*Etmp)*Omega;
                                }
                        else csec=0;
                        pEtab->csec[Eind]=csec/1E-20;                                              // ADDED-1 ( -- CHECK)
                }

/* ########## inelastic impact excitation: Spin-forbidden 1S1=>2S3; Etab_list_n = 5 ########## */ // Eq. 4 (Spin-forbidden transitions)
        DeltaE=19.82; 	Ry=13.6;    A0=0.51E-10;
        A1=6.888E-01; A2=1.975E-01; A3=7.232; A4=-4.839; A5=5.003E+1; gl=1;

        pEtab=&(Etab_list[Etab_list_n]);  Etab_list_n++;
        pEtab->proctype=1;
        pEtab->Eth=DeltaE;
        sprintf(pEtab->procinfo,"impexc_2S3");

        for (Eind=0;Eind<Etab_n;Eind++)
                {
                        Etmp=(double)Eind*Etab_step;
                        x=Etmp/DeltaE;
                        if (x>1)
                                {
                                        Omega=(A1+A2/x+A3/(x*x)+A4/(x*x*x))*((1)/(x*x+A5));
                                        csec=(PI*A0*A0*Ry/(gl*Etmp))*Omega;
                                }
                        else csec=0;
                        pEtab->csec[Eind]=csec/1E-20;                                              // ADDED-2 ( -- CHECK) - Hatem
                }
/* ########## inelastic impact excitation: dipole allowed 1S1=>3P1; Etab_list_n = 6 ########## */
        DeltaE=23.087; 	Ry=13.6057; A0=0.529E-10;
        A1=1.7E-01; 	A2=2.410E-2; 	A3=-4.709E-1; 	A4=7.690E-1; 	A5=-3.216E-1; 	A6=8.5686E-1; 	gl=1;

        pEtab=&(Etab_list[Etab_list_n]);  Etab_list_n++;
        pEtab->proctype=1;
        pEtab->Eth=DeltaE;
        sprintf(pEtab->procinfo,"impexc_3P1");

        for (Eind=0;Eind<Etab_n;Eind++)
                {
                        Etmp=(double)Eind*Etab_step;
                        x=Etmp/DeltaE;
                        if (x>1)
                                {
                                        Omega=(A1*log(x)+A2+A3/x+A4/(x*x)+A5/(x*x*x))*(x+1)/(x+A6);
                                        csec=PI*A0*A0*Ry/(gl*Etmp)*Omega;
                                }
                        else csec=0;
                        pEtab->csec[Eind]=csec/1E-20;
                }

/* ########## inelastic impact excitation: dipole forbidden 1S1=>3S1; Etab_list_n = 7 ########## */
        DeltaE=22.92; 	Ry=13.6057; A0=0.529E-10;
        A1=4.033E-02; A2=-1.872E-2; A3=2.368; A4=-1.379; A5=1.258E+2; gl=1;

        pEtab=&(Etab_list[Etab_list_n]);  Etab_list_n++;
        pEtab->proctype=1;
        pEtab->Eth=DeltaE;
        sprintf(pEtab->procinfo,"impexc_3S1");

        for (Eind=0;Eind<Etab_n;Eind++)
                {
                        Etmp=(double)Eind*Etab_step;
                        x=Etmp/DeltaE;
                        if (x>1)
                                {
                                        Omega=(A1+A2/x+A3/(x*x)+A4/(x*x*x))*(x*x)/(x*x+A5);
                                        csec=PI*A0*A0*Ry/(gl*Etmp)*Omega;
                                }
                        else csec=0;
                        pEtab->csec[Eind]=csec/1E-20;
                }
                /* ########## inelastic impact excitation: Spin-forbidden 1S1=>3P3; Etab_list_n = 8 ########## */ // Eq. 4 (Spin-forbidden transitions)
        DeltaE=23.007; 	Ry=13.6057; A0=0.529E-10;
        A1=6.730E-02; A2=5.465E-1; A3=-4.434E-1; A4=-1.042E-1; A5=1.140E+1; gl=1;

        pEtab=&(Etab_list[Etab_list_n]);  Etab_list_n++;
        pEtab->proctype=1;
        pEtab->Eth=DeltaE;
        sprintf(pEtab->procinfo,"impexc_3P3");

        for (Eind=0;Eind<Etab_n;Eind++)
                {
                        Etmp=(double)Eind*Etab_step;
                        x=Etmp/DeltaE;
                        if (x>1)
                                {
                                        Omega=(A1+A2/x+A3/(x*x)+A4/(x*x*x))*(1)/(x*x+A5);
                                        csec=PI*A0*A0*Ry/(gl*Etmp)*Omega;
                                }
                        else csec=0;
                        pEtab->csec[Eind]=csec/1E-20;                                              // ADDED-1 ( -- CHECK)
                }
                /* ########## inelastic impact excitation: Spin-forbidden 1S1=>3S3; Etab_list_n = 9 ########## */ // Eq. 4 (Spin-forbidden transitions)
        DeltaE=22.72; 	Ry=13.6057; A0=0.529E-10;
        A1=9.392E-02; A2=-1.641E-01; A3=7.605E-2; A4=-4.536E-3; A5=-9.246E-1; gl=1;

        pEtab=&(Etab_list[Etab_list_n]);  Etab_list_n++;
        pEtab->proctype=1;
        pEtab->Eth=DeltaE;
        sprintf(pEtab->procinfo,"impexc_3S3");

        for (Eind=0;Eind<Etab_n;Eind++)
                {
                        Etmp=(double)Eind*Etab_step;
                        x=Etmp/DeltaE;
                        if (x>1)
                                {
                                        Omega=(A1+A2/x+A3/(x*x)+A4/(x*x*x))*(1)/(x*x+A5);
                                        csec=PI*A0*A0*Ry/(gl*Etmp)*Omega;
                                }
                        else csec=0;
                        pEtab->csec[Eind]=csec/1E-20;                                              // ADDED-2 ( -- CHECK) - Hatem
                }
        /* ############ output all Etabs ############# */
        sprintf(innname, "%s/datafiles/Etabs.dat", directory);
        outdat=fopen(innname,"wt");
        for (Eind=0;Eind<Etab_n;Eind++)
                {
                fprintf(outdat,"%g  ",(double)Eind*Etab_step);
                for (ti=0;ti<Etab_list_n;ti++) fprintf(outdat,"%g ",Etab_list[ti].csec[Eind]);
                fprintf(outdat,"\n ");
                }
        fclose(outdat);
}

// init_p_tab:   initializes look-up table for regularized Coulomb potential
void init_ptab ()	{
        int loop;
        double d;
        double _erf, _exp;

        // first the interaction potential for the MD-propagation
        ptab_rabs_max	 = ptab_cutoff*d_gauss; // absolute lookup cutoff (angstroem)
        ptab_step	 = (double)ptab_cutoff*d_gauss/(ptab_n-1);
        ptab_step_inv = (double)(ptab_n-1.0)/(ptab_cutoff*d_gauss);

        ptab_V[0] = 2.0/sqrt(PI)/d_gauss;
        ptab_F[0] = 0;

        for (loop = 1;loop<ptab_n;loop++)	{
                d = (double)loop*ptab_step;
                _erf = int_erf(d/d_gauss);
                _exp = exp (-d*d/(d_gauss*d_gauss));
                d = (double)loop*ptab_step;
                ptab_V[loop] = _erf/d;
                ptab_F[loop] = 2.0/(sqrt (PI)*d_gauss*d)*_exp-_erf/ (d*d);
        }
}

double sample_theta (double p, struct Etab_csec_type *Etab)	{
        int	ind;
        double gain, theta;
        double *ptmp;

        ind = Etab->E_act*ntab;
        ptmp = & (Etab->ptheta[ind]);

        ind = floor (p*ptheta_tab_step_inv);
        gain = p*ptheta_tab_step_inv-ind;
        theta = ptmp[ind]* (1.0-gain)+ptmp[ind+1]*gain;
        return (theta);
}

// pretty accurate simpson integration for the error function
double int_erf (double x)	{
        int loop, n = 10000; // number of points
        double I, h;
        h = (double)x/ (n-1);
        I = 0;
        I += 3.0/8.0  *h;
        I += 7.0/6.0  *h*exp (-h*h);
        I += 23.0/24.0*h*exp (-4.0*h*h);
        for (loop = 3;loop<n-3;loop++) I += h*exp (- (double)loop*loop*h*h);
        I += 23.0/24.0*h*exp (- (double)loop*loop*h*h);   loop++;
        I += 7.0/6.0*h*exp (- (double)loop*loop*h*h);   loop++;
        I += 3.0/8.0*h*exp (- (double)loop*loop*h*h);
        I *= 2.0/sqrt (PI);
        return (I);
}

double sqvec (double *vec) {
        double sum = 0;
        for (int i  = 0; i < 3; ++i)
                sum += vec[i] * vec[i];
        return sum;
}

double norm (double *vec) {
        return sqrt (sqvec (vec));
}

double distance (double *v1, double *v2) {
        double dist = 0;
        for (int i = 0; i < 3; ++i)
                dist += (v1[i] - v2[i]) * (v1[i] - v2[i]);
        return dist;
}

double inv_vec (double *vec) {
        return 1.0 / norm (vec);
}

void get_random_vector (double *vec, double rabs) {
        double theta, phi;
        double x, y, z;
        phi = 2.0 * PI * genrand64_real2 ();
        theta = PI - acos (2.0 * genrand64_real1 () - 1.0);
        x=rabs*cos (phi)*sin (theta);
        y=rabs*sin (phi)*sin (theta);
        z=rabs*cos (theta);

        vec[0] = x; vec[1] = y; vec[2] = z;
}


void get_scattered_vector (double *vec, double theta) {
        double ecx,ecy,ecz;
        double ap,bp,cp,phi;
        double normv,scale;

        /*
    (1) use input vector z-direction for unit z-vector ec
                ecx=x/|r|;
                ecy=y/|r|;
                ecz=z/|r|;
         (2) form eb unit vector from eb = ez x ec
                ebx=-ecy	    /sqrt (ecx*ecx+ecy*ecy)
                eby= ecx		/sqrt (ecx*ecx+ecy*ecy)
                ebz=0;
         (3) now use ea=eb x ec ; remember that eb and ec have unit length and are perpendiculaer
                eax= ecx*ecz			   /sqrt (ecx*ecx+ecy*ecy)
                eay= ecy*ecz			   /sqrt (ecx*ecx+ecy*ecy)
                eaz=-ecy*ecy-ecx*ecx   /sqrt (ecx*ecx+ecy*ecy)
                */
        normv = norm (vec); // to normalize c vector (=e3)
        ecx=vec[0]/normv; ecy=vec[1]/normv; ecz=vec[2]/normv;
        /* new vector in scattering system */
        phi  =2.0*PI*genrand64_real2 ();
        ap    =normv*cos (phi)*sin (theta);
        bp    =normv*sin (phi)*sin (theta);
        cp    =normv*cos (theta);
        scale=1.0/sqrt (ecx*ecx+ecy*ecy);

        /* now rotate to lab system*/
        vec[0]= (ap*ecx*ecz-bp*ecy)*scale  +cp*ecx;
        vec[1]= (ap*ecy*ecz+bp*ecx)*scale  +cp*ecy;
        vec[2]= ap* (-ecy*ecy-ecx*ecx)*scale+cp*ecz;
}

void init_random_position (double *pos, double Rdrop, double x0, int N) {
        double r, theta, phi, phx, phy, phz, u;
        double x, y, z;
                r = Rdrop;
        for (int i = 0; i < N; ++i) {
                while(1) {
                        while (1) {
                                phi = 2.0 * PI * genrand64_real2();
                                theta = PI-acos(2.0*genrand64_real1()-1.0);

                                phx=r*cos(phi)*sin(theta);
                                phy=r*sin(phi)*sin(theta);
                                phz=r*cos(theta);
                                if (phx > 0) break;
                        }

                        // After photon strike z and y are fixed
                        // and x follow exp(-x/x0) distribution
                        y  = phy;
                        z = phz;

                        u = genrand64_real2();
                        x = phx + x0 * log(1 - u);

                        if (x*x + y*y + z*z < r*r) {
//							printf("%f\t%f\t%f\t%f\t%f\t%f\n",
//									phx, phy, phz, x, phx*phx + phy*phy + phz*phz, x*x + y*y + z*z);
//							printf("Photon strike phx %f y %f z %f r %f x %f x0 %f u %f subpart %f\n",
//									phx, y, z, sqrt(phx*phx + y*y + z*z), x, x0, u, x0*log(1-u));
							*(pos + 3 * i + 0) = x;
							*(pos + 3 * i + 1) = y;
							*(pos + 3 * i + 2) = z;
							break;
						}
					}
        }
}

void init_ion(struct p_ion *ion, double *pos, int N) {
  for (int i = 0; i < N; ++i) {
    for (int j = 0; j < 3; ++j)
      ion[i].pos[j] = pos[3 * i + j];
    ion[i].rabs = norm(ion[i].pos);
  }
}

void init_random_electron (struct electron *p, struct p_ion *ion, double energy, int N) {
        double ran1, ran2;
        double theta, phi;
    double rphi, rtheta;

    double temp[3];

        for (int i = 0; i < N; ++i) {
                // set position
                rphi = 2.0 * PI * genrand64_real2 ();
                rtheta = PI - acos (2.0 * genrand64_real1 () - 1.0);

                temp[0] = ion_offset * cos (rphi) * sin (rtheta);
                temp[1] = ion_offset * sin (rphi) * sin (rtheta);
                temp[2] = ion_offset * cos (rtheta);

                p[i].t = 0;
                p[i].dt = dt_min;
                p[i].q = -1;
                p[i].m = M_EL;

                for (int j = 0; j < 3; ++j)
                        p[i].pos[j] = ion[i].pos[j] + temp[j] * ion_offset;

                p[i].rabs = norm (p[i].pos);

                p[i].rabs_max = p[i].rabs;

                update_force (&p[i], &ion[i]);

                p[i].esp = energy;
                p[i].ek = p[i].esp - p[i].q*p[i].phi;
                p[i].vabs = sqrt (2.0 * p[i].ek * E / p[i].m);
                p[i].v_ini = p[i].vabs;

                // init velocity direction randomly
                while (1) {
                        ran1 = genrand64_real2 ();
                        ran2 = PI * genrand64_real2 ();
                        if (ran1 <= sin(PI * ran2) * cos (PI * ran2) * cos (PI * ran2)) {
                                if ( ran2 > 1) continue;
                                theta = PI * ran2;
                                break;
                        }
                }

                phi = 2.0 * PI * genrand64_real2 ();

                p[i].vel[0] = p[i].vabs*cos (phi)*sin (theta);
                p[i].vel[1] = p[i].vabs*sin (phi)*sin (theta);
                p[i].vel[2] = p[i].vabs*cos (theta);

                p[i].Nscatt_el = 0;
                p[i].Nscatt_inel = 0;
                p[i].Nscatt_ioniz = 0;
                p[i].Nscatt_singlet = 0;
                p[i].Nscatt_triplet = 0;
                p[i].recomb = 0;
                p[i].status = 0;
        }
}

void update_force (struct electron *p, struct p_ion *ion) {
        double dx, dy, dz;
        double d, d_inv;
        double phi_scale, f_scale;
        double qq_temp;
        int base;
        double gain;

    double sume1 = 0, sume2 = 0, sume3 = 0;
    double sumphi = 0;

//	for (int i = 0; i < no_of_ions; ++i) {
// 		dx = ion[i].pos[0] - p->pos[0];
// 		dy = ion[i].pos[1] - p->pos[1];
// 		dz = ion[i].pos[2] - p->pos[2];

	dx = ion->pos[0] - p->pos[0];
	dy = ion->pos[1] - p->pos[1];
	dz = ion->pos[2] - p->pos[2];
//        printf ("In update force dx, dy, dz %e\t%e\t%e\n", dx, dy, dx);
	d = sqrt (dx*dx + dy*dy + dz*dz);
	qq_temp=E/EPS_04PI*1E10;
	if (d<1E-30) d=1E-30; /* just to avoid division by zero */
	d_inv=1.0/d;
	/* calculate forces and interaction energy */
	/* use lookup table for small separation   */
	if (d<ptab_rabs_max)
	{
		base     = (int) (d*ptab_step_inv);     /* index for lookup table   */
		gain     =d*ptab_step_inv- (double)base; /* residual fractional part */
		f_scale  =qq_temp*d_inv* (ptab_F[base]* (1.0-gain)+gain*ptab_F[base+1]); /* simple linear interpolation between next entries */
		phi_scale=qq_temp* (ptab_V[base]* (1.0-gain)+gain*ptab_V[base+1]);       /* simple linear interpolation between next entries */
	}
	/* or just coulomb interaction for large separation */
	else
	{
		phi_scale=qq_temp*d_inv;
		f_scale  =-qq_temp*d_inv*d_inv*d_inv;
	}

//        printf ("In update force phi and f scale %e\t%e\n", phi_scale, f_scale);

	sumphi = phi_scale;

	sume1 = dx * f_scale;
	sume2 = dy * f_scale;
	sume3 = dz * f_scale;
//	 }
//    printf ("Fields inside update force %e\t%e\t%e\t%e\n", sumphi, sume1, sume2, sume3);

    p->phi = sumphi;
    p->Efld[0] = sume1;
    p->Efld[1] = sume2;
    p->Efld[2] = sume3;
}


void init_electron (struct electron *p, struct p_ion *ion, double *pos, double *vel, int no_of_ions) {
        p->t = 0;
        p->dt = dt_min;
        p->q = -1;
        p->m = M_EL;

        for (int i = 0; i < 3; ++i) {
                p->pos[i] = pos[i];
                p->vel[i] = vel[i];
        }

        p->rabs = norm (p->pos);
        p->rabs_max = p->rabs;

        p->vabs = norm (p->vel);
        p->v_ini = p->vabs;
        p->ek = (1.0 / 2) * p->m/E * sqvec (p->vel);

//        update_force (p, ion, 10);

        p->esp = p->ek + p->q*p->phi;

        p->Nscatt_el = 0;
        p->Nscatt_inel = 0;
        p->Nscatt_ioniz = 0;
        p->Nscatt_singlet = 0;
        p->Nscatt_triplet = 0;
    p->recomb = 0;
        p->status = 0;
}

void get_csec_eff (struct electron *p, double *csec_eff, int *scatt_proc, int N) {
        int ti, Ei;
        double probe, cum_probe[10];
        double energy = 0;

        for (int i = 0; i < N; ++i) {
                energy = p[i].ek;
                *(csec_eff + i) = 0;
                /* sum total csec*/
                Ei = floor (energy/Etab_step);
                for (ti = 0;ti<Etab_list_n;ti++)	{
                        *(csec_eff + i) += Etab_list[ti].csec[Ei];
                        cum_probe[ti] = *(csec_eff + i);
                        Etab_list[ti].E_act = Ei;
                }
                /* now sample scatt_process according relative probability*/
                probe = genrand64_real2 ();
                ti = 0;
                while ((ti<Etab_list_n) && (probe>cum_probe[ti]/ *(csec_eff + i))) ti++;
                *(scatt_proc + i) = ti;
        }
}


void propagate_electron (struct electron *p, struct p_ion *ion, double *csec_iso, int N) {
                double r_rel, dr_est;
                double Lmfp, prob, dcoll;
                double dx, dy, dz, r_el_ion, r_el_ion_new;
                double vrscale, fvscale, frscale, ekscale;

//        double temp = 0;

                for (int i = 0; i < N; ++i) {
//        for (int j = 0; j < 3; ++j) printf ("%f\t", p[i].pos[j]);
//        printf ("%f\n", norm (p[i].pos));
                        if (p[i].status != 0) continue;
                        p[i].scatt_flag = 0;
                        // ### (1) ###  find adaptive timestep for MD via scaling for Coulomb potential

                        r_el_ion = 1E30;
//		for (int i = 0; i < no_of_ions; ++i) {
                        dx = ion[i].pos[0] - p[i].pos[0];
                        dy = ion[i].pos[1] - p[i].pos[1];
                        dz = ion[i].pos[2] - p[i].pos[2];

                        //r_el_ion_new = sqrt (dx*dx+dy*dy+dz*dz);
                        r_el_ion = sqrt (dx*dx+dy*dy+dz*dz);
//			if (r_el_ion_new < r_el_ion) r_el_ion = r_el_ion_new;
                        r_rel = r_el_ion/ (2.0*d_gauss);
//		}

                if (r_rel<1) p[i].dt = dt_min;
                else p[i].dt = dt_min*pow (r_rel, 3.0/2.0);
                // now the timestep preferred by MD is set !
                // ### (2) ###	next,
                // estimate travel distance in current step and
                // find scattering distance & probability

                dr_est = p[i].vabs/1.0E5*p[i].dt;
                Lmfp = 1/ (n_He * csec_iso[i]);

                // Monte Carlo sampling of collision distance:
                // P (x) = 1-exp (-x/L);   probability of being scattered
                // x = -log (1-p)*L  x vs propability

                prob = genrand64_real2 ();
//        prob = 0.2;
                dcoll = -log (1.0-prob)*Lmfp;

                // ### (3) ###
                // chose timestep according to scattering distance and set scatt_flag

                if (dcoll<dr_est)	{
                        // if collision distance is shorter than dr_est, rescale dt and do the event after verlet step
                                p[i].scatt_flag = 1;
                                p[i].dt *= dcoll/dr_est;	// adjust timestep to realize the collision distance
                }

                /* some coefficients  */
                vrscale = 1.0E-5*p[i].dt;
                fvscale = p[i].q*0.5*E/p[i].m*p[i].dt*1.0E-5;
                frscale = p[i].q*0.5*E*1.0E-10/p[i].m*p[i].dt*p[i].dt;
                ekscale = 0.5*p[i].m/E;

//        printf ("coefficients %e\t%e\t%e\t%e\n", vrscale, fvscale, frscale, ekscale);

                /* update position */
        for (int j = 0; j < 3; ++j) p[i].pos[j] += p[i].vel[j]*vrscale + frscale*p[i].Efld[j];
                p[i].rabs = norm (p[i].pos);
                if (p[i].rabs > p[i].rabs_max) p[i].rabs_max = p[i].rabs;


//        for (int j = 0; j < 3; ++j) printf ("%f\t", p[i].pos[j]);
//        printf ("%f\n", norm (p[i].pos));

//        for (int j = 0; j < 3; ++j) printf ("%f\t", p[i].vel[j]);
//        printf ("%f\n", norm (p[i].vel));

                /* first 1/2 momentum update  */
//        printf ("First 1/2 momentum update\n Efld \n");
//        for (int i = 0; i < 3; ++i) printf ("%f\t", p->Efld[i]);
//        printf ("%f\n", norm (p->Efld));
        for (int j = 0; j < 3; ++j) {
            //temp = fvscale*p->Efld[i];
//            printf ("%f\t%f\t%f\t%f\t", fvscale, p->Efld[i], temp, p->vel[i]);
            p[i].vel[j] += fvscale*p[i].Efld[j];
            // printf ("%f\n", p->vel[i]);
        }
        // printf ("%f\n", norm (p->vel));


		/* update force */
	update_force (&p[i], &ion[i]);

                /* second 1/2 momentum update  */
        // printf ("Second 1/2 momentum update\n");
//        for (int i = 0; i < 3; ++i) printf ("%f\t", p->Efld[i]);
//        printf ("%f\n", norm (p->Efld));
        for (int j = 0; j < 3; ++j) {
            p[i].vel[j] += fvscale*p[i].Efld[j];
//            printf ("%f\t", p->vel[i]);
        }
//        printf ("%f\n", norm (p->vel));

                p[i].vabs = norm (p[i].vel);
                p[i].ek  = ekscale*sqvec (p[i].vel);

//        if (p->esp > p->ek + p->q * p->phi) printf ("OK\n");

                p[i].esp = p[i].ek + p[i].phi*p[i].q;
                p[i].t += p[i].dt;
        }
}

void final_step(struct electron *p, struct p_ion *ion, int N) {
	double esp, vabs;
	for (int i = 0; i < N; ++i) {
		if (p[i].esp < E_cut_off) continue;
		esp = p[i].esp;
		vabs = p[i].vabs;


		p[i].pos[0] = p[i].pos[0] + 1e10;
		p[i].pos[1] = p[i].pos[1] + 1e10;
		p[i].pos[2] = p[i].pos[2] + 1e10;

		update_force(&p[i], &ion[i]);

		p[i].ek = esp - p[i].q * p[i].phi;
		p[i].vabs = sqrt(2.0 * p[i].ek * E / p[i].m);

		p[i].vel[0] = (p[i].vel[0] / vabs) * p[i].vabs;
		p[i].vel[1] = (p[i].vel[1] / vabs) * p[i].vabs;
		p[i].vel[2] = (p[i].vel[2] / vabs) * p[i].vabs;
	}
}


void scatter_electron(struct electron *p, struct p_ion *ion, int *scatt_proc, int *status, double Rdrop, int N) {
        int st = 1;
        for (int i = 0; i < N; ++ i) {
                if (p[i].status != 1 && p[i].scatt_flag == 1) {
                        if (*(scatt_proc + i) == 0) do_elastic_scattering(&p[i]);
                        else if (*(scatt_proc + i) > 0) do_inelastic_scattering(&p[i], *(scatt_proc + i));
                }

                if (p[i].rabs > Rdrop || p[i].esp < E_cut_off) {
                        p[i].status = 1;
                }
                else p[i].status = 0;

                st = st * p[i].status;
        }
        *status = st;
}

void do_elastic_scattering (struct electron *p)	{
        double u[3];
        double ucm[3], vabs;
        double M = 4.0*amu, Mcm, mu;

        // ### (X) ###  scattering process
        Mcm = m+M;  mu = M*m/ (m+M);
        /* relative velocity is equal to electron velocity, as we assume the atom at rest*/
        for (int j = 0; j < 3; ++j) u[j] = p->vel[j];
        // center of mass & relative velocity
        // cm velocity, note that relative velocity in cm frame is equal to electron velocity !
        for (int j = 0; j < 3; ++j) ucm[j] = m* u[j] / Mcm;
        // absolute relative velocity (ion neglected as initially at rest !!!)
        vabs = norm (u);

        // new random vector for relative velocity, either iso or according to differential xsec
        if   (scatt_mode == 0) get_random_vector (u, vabs);
        else get_scattered_vector (u, sample_theta (genrand64_real3 (), & (Etab_list[0])));

        for (int j = 0; j < 3; ++j) u[j] = p->vel[j] = ucm[j] - mu / m*u[j];
        p->vabs = norm (u);
        p->ek  = 0.5*p->m/E*sqvec (u);
        p->scatt_flag = 0;
        p->Nscatt_el++;
}
void do_inelastic_scattering(struct electron *p, int scatt_proc)	{
        double vscale;
        double u, v, w;

        vscale = sqrt(1.0-Etab_list[scatt_proc].Eth/p->ek);

        // model energy sharing for imapct ioni : this is scatt_proc 1
        if (scatt_proc == 1) vscale *= 1.0+0*sqrt(0.5+0.5*genrand64_real2());

        // energy_share_mode

        u = p->vel[0] *= vscale;
        v = p->vel[1] *= vscale;
        w = p->vel[2] *= vscale;	// center of mass & relative velocity
        p->ek  = 0.5*p->m/E*(u*u+v*v+w*w);
        p->scatt_flag = 0;
        p->Nscatt_inel++;

//	*new_e_vscale = vscale_2;
}
