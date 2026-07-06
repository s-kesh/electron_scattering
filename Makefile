BDIR = ./bin
SDIR = ./src
IDIR = ./src
CC=mpiCC
CFLAGS=-I$(IDIR) -Wall -lm -g -O3
 
ODIR = ./src/obj
LDIR =./lib
LIBS = -lm -lhdf5
 
_DEPS = rand_mt19937-64.h constant.h config.h escatter.h
DEPS = $(patsubst %,$(IDIR)/%,$(_DEPS))
 
_OBJ = rand_mt19937-64.o escatter.o main.o
OBJ = $(patsubst %,$(ODIR)/%,$(_OBJ))
 
 
$(ODIR)/%.o: $(SDIR)/%.c $(DEPS)
	$(CC) -c -o $@ $< $(CFLAGS)
 
main: $(OBJ)
	$(CC) -o $@ $^ $(CFLAGS) $(LIBS)

install: main
	mv main $(BDIR)/main

run: $(BDIR)/main
	mpirun -np 8 $(BDIR)/main ${r} ${n} ${hv}
 
.PHONY: clean
 
clean:
	rm -f $(ODIR)/*.o *~ core $(INCDIR)/*~ $(BDIR)/*
