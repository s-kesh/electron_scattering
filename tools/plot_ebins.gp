#!/usr/bin/gnuplot

reset

set term pdfcairo size 10.00cm, 6cm font ',9'
set out sprintf("/var/home/keshav/Phd/new_implementation/results/ebins_44.00eV.pdf")

set border lw 3
set grid
set key left box width 0.5 height 1 opaque

set title sprintf("Photoelectron Spectra hv = 44 eV")
set xlabel "Electron Energy (eV)"
set ylabel "Counts "

FILES = system("ls -1 results/ebins_44*.dat")
LABEL = system("ls -1 results/ebins_44*.dat | awk -F[_.] '{print $4 / 10 }'")

#set xrange [14:20]
plot for [i=1:words(FILES)] word(FILES,i) u 1:3 w l ls 0.1 lt i t sprintf("%s nm", word(LABEL,i))
#plot for [i=1:11] word(FILES,i) u 1:3 w l ls 0.1 lt i t sprintf("%s nm", word(LABEL,i))
