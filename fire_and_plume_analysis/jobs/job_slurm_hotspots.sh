#!/bin/bash

##SBATCH -A esp
#SBATCH -J Hotspots
## This is the maximum time allowed.
#SBATCH -t 120:00:00
## The partition name
##SBATCH -p long
## Number of processors here
#SBATCH --ntasks=1
##SBATCH -N 1
## Amount of RAM use
#SBATCH --mem=16G
#SBATCH -o output/Hotspots.%j.out
#SBATCH -e output/Hotspots.%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=Alejandro.CasallasGarcia@ist.ac.at

# load required modules
module purge
module load python3
#export OMP_NUM_THREADS=1

# Run script
set -e
{
  #cd /home/tompkins-archive2/acasallas/WRF_chem/Rosario_data/
  cd /nfs/scistore16/mullegrp/acasalla/Scripts/Fires_Amazon/
  #python3 Lorg_TOOCAN_zones.py AMAZON_BRAZIL
  python3 Hotspots_to_netcdf.py
}

