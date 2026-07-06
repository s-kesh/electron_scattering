# Electron Scattering through He droplet

## Dependencies

- A C compiler (GCC)
- OpenMPI
- HDF5

## Compile

Run `make` and you should see compiled binary in `bin` directory.

## Run

`mpirun -n <no_of_cores> ./bin/main <radius_of_droplet> <total_electrons> <photon_energy> <flag_to_save_trajectories>
