#!/bin/bash


for mon in 01 02 03 04 05 06 07 08 09 10 11 12 ; do
	echo ${mon}
	cdo sellonlatbox,-82,-34,-55,18 PM25_global_2020${mon}.nc PM25_SA_2020${mon}_V6.nc
done


