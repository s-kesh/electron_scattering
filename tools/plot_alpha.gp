#!/usr/bin/gnuplot

hv = ARG1 + 0
dir = ARG2

reset
set key autotitle columnhead

set border lw 3
set grid

set term pdfcairo size 10.00cm, 6cm font ',9'

set out sprintf("%s/out_%.2f_α.pdf", dir, hv)
set key right box width 0.5 height 1 opaque
set xlabel "Droplet Size (nm)"
set ylabel "α Anisotropy"
plot sprintf("%s/out_%.2f", dir, hv) u 2:8  w lp pt 6 ps 0.5 t sprintf("%.2f eV", hv)
unset out

set out sprintf("%s/out_%.2f_recomb.pdf", dir, hv)
set key left box width 0.5 height 1 opaque
set xlabel "Droplet Size (nm)"
set ylabel "Ratio: recombined / total"
plot sprintf("%s/out_%.2f", dir, hv) u 2:5  w lp pt 6 ps 0.5 t sprintf("%.2f eV", hv)
unset out

set out sprintf("%s/out_%.2f_ibeta.pdf", dir, hv)
set key right box width 0.5 height 1 opaque
set xlabel "Droplet Size (nm)"
set ylabel "β"
plot sprintf("%s/out_%.2f", dir, hv) u 2:9  w lp pt 6 ps 0.5 t sprintf("%.2f eV", hv)
unset out

set out sprintf("%s/out_%.2f_fbeta.pdf", dir, hv)
set key right box width 0.5 height 1 opaque
set xlabel "Droplet Size (nm)"
set ylabel "β"
plot sprintf("%s/out_%.2f", dir, hv) u 2:10  w lp pt 6 ps 0.5 t sprintf("%.2f eV", hv)
unset out


set out sprintf("%s/out_%.2f_beta.pdf", dir, hv)
set key right box width 0.5 height 1 opaque
set xlabel "Droplet Size (nm)"
set ylabel "β"
plot sprintf("%s/out_%.2f", dir, hv) u 2:11  w lp pt 6 ps 0.5 t sprintf("%.2f eV", hv)
unset out
