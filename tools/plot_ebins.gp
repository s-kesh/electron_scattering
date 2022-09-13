#!/usr/bin/gnuplot

reset

set term pdfcairo size 10.00cm, 6cm font ',9'
set out sprintf("/var/home/keshav/Phd/new_implementation/results_44/ebins_44.00eV.pdf")

set border lw 3
set grid
set key left box width 0.5 height 1 opaque

set title sprintf("Photoelectron Spectra hv = %.2f", PH)
set xlabel "Electron Energy (eV)"
set ylabel "Counts "

FILES = system("ls -1 results_44/ebins_*.dat")
LABEL = system("ls -1 results_44/ebins_*.dat | awk -F[_.] '{print $5 / 10 }'")

set xrange [19:20]
plot for [i=1:words(FILES)] word(FILES,i) u 1:3 w lp ps 0.1 t word(LABEL,i)
