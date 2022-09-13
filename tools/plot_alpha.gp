#!/usr/bin/gnuplot

reset
set key autotitle columnhead

set border lw 3
set grid
set key right box width 0.5 height 1 opaque

set term pdfcairo size 10.00cm, 6cm font ',9'
set out sprintf("/var/home/keshav/Phd/new_implementation/out_α.pdf")

set xlabel "Droplet Size (nm)"
set ylabel "α Anisotropy"

plot "/var/home/keshav/Phd/new_implementation/out_44" u 2:8  w lp pt 6 ps 0.5 t "44 eV"



unset out
set out sprintf("/var/home/keshav/Phd/new_implementation/out_recomb.pdf")

set key left box width 0.5 height 1 opaque
set xlabel "Droplet Size (nm)"
set ylabel "Ratio: recombined / total"

plot "/var/home/keshav/Phd/new_implementation/out_44" u 2:5  w lp pt 6 ps 0.5 t "44 eV"


unset out
set out sprintf("/var/home/keshav/Phd/new_implementation/out_ibeta.pdf")

set key right box width 0.5 height 1 opaque
set xlabel "Droplet Size (nm)"
set ylabel "β"

plot "/var/home/keshav/Phd/new_implementation/out_44" u 2:9  w lp pt 6 ps 0.5 t "44 eV"

unset out
set out sprintf("/var/home/keshav/Phd/new_implementation/out_beta.pdf")

set key right box width 0.5 height 1 opaque
set xlabel "Droplet Size (nm)"
set ylabel "β"

plot "/var/home/keshav/Phd/new_implementation/out_44" u 2:10  w lp pt 6 ps 0.5 t "44 eV"
