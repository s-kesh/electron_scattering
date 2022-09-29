#!/bin/bash

dir="$1"
hv=$(printf "%.2f" $2)

touch $dir/out_$hv
for i in $(ls $dir/ipos_$hv*.dat | awk -F [_.] '{print $4/1}'); do
	echo "Doing for $dir $hv $i"
	python tools/analysis.py $i $hv $dir >> $dir/out_$hv;
done

grep -v '[a-z]' $dir/out_$hv > $dir/temp;
sed -i '/^ *$/d' $dir/temp;
mv $dir/temp $dir/out_$hv;
sed -i '1 i hv(eV) radius(nm) TotalElectron Recombined Left Right alpha betaInitial betaRM betaFinal' $dir/out_$hv

gnuplot -c tools/plot_alpha.gp $hv $dir
