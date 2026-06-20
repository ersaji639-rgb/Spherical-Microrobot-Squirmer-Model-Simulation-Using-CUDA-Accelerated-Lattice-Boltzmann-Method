#!/bin/bash 
#PBS -N testjob
#PBS -l nodes=1:ppn=32
#PBS -l ngpus=2 
#PBS -q qgpu_1day      
##PBS -l mem=90gb
#pbs -l walltime=24:00:00        
#PBS -o outtest.log        
#PBS -e Error.log  
    
module load nvhpc/21.9

cd $PBS_O_WORKDIR
./main

