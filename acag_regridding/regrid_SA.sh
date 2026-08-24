#!/bin/bash

for mon in 01 02 03 04 05 06 07 08 09 10 11 12; do
	echo ${mon}
	cdo remapcon,gridspec.txt PM25_NWSA_2019${mon}.nc PM25_NWSA_2019${mon}_regrid.nc  
done
