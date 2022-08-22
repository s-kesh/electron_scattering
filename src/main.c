#include "rand_mt19937-64.h"
#include "constant.h"
#include "config.h"
#include "escatter.h"

#include <stdio.h>
#include <math.h>

int main() {
	double energy = 10;
	double Rdrop = 1700;

	int no_of_ions = 0;
	int no_of_ions_max = 3;

	struct ion *ions; // pointer to ions
	struct electron *p; // pointer to electrons
	
	make_csec_tables();
	init_ptab();

	return 0;
}
