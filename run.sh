#!/bin/bash
#BSUB -q shared_memory
#BSUB -n 16
#BSUB -R "span[hosts=1]"
#BSUB -W 6:00
#BSUB -J primergen[1-8]
#BSUB -o /share/tuck/dktownse/primer_optimize/primergen/lsf.%J.%I.out
#BSUB -e /share/tuck/dktownse/primer_optimize/primergen/lsf.%J.%I.err

cd /share/tuck/dktownse/primer_optimize/primergen
module load gcc/13.2.0
./primergen -n 100 -c 16
