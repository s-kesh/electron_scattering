#!/bin/bash

dir="$1"
hv=$(printf "%.2f" $2)
surf=$3

touch $dir/out_$hv
for i in $(ls $dir/fin_$hv*.dat | awk -F [_.] '{print $4/1}'); do
	echo "Doing for $dir $hv $i"
	python tools/analysis2.py $i $hv $dir $surf >> $dir/out_$hv;
done

grep -v '[a-z]' $dir/out_$hv > $dir/temp;
sed -i '/^ *$/d' $dir/temp;
mv $dir/temp $dir/out_$hv;
sed -i '1 i hv(eV) radius(nm) surface(nm) recomb_total recomb_surf alpha alpha_surf beta beta+ beta- beta_sur beta_surd+ beta_surf-' $dir/out_$hv

gnuplot -c tools/plot_alpha2.gp $hv $dir
