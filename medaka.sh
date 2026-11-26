#!/bin/bash

set -e

FASTQ=$1
ASSEMBLY=$2
THREADS=$3
BATCH=$4

# set FASTQ and FASTA dirs
RAW_DIR=/home/jbbeh/TRIALS/rmh_ont_assembly
ASM_DIR=/home/jbbeh/TRIALS/rmh_ont_assembly


# derive sample name
sample=$(basename "$FASTQ" .fastq.gz)

mkdir -p "$sample"
cd "$sample"

# polish round 1
medaka_consensus \
-i ${RAW_DIR}/${FASTQ} \
-d ${ASM_DIR}/${ASSEMBLY} \
-o tmp \
-t $THREADS \
-b $BATCH \
--bacteria

# move round 1 assembly
mv tmp/consensus.fasta consensus_1.fasta
rm -r tmp

# polish round 2
medaka_consensus \
-i ${RAW_DIR}/${FASTQ} \
-d consensus_1.fasta \
-o medaka_polish \
-t $THREADS \
-b $BATCH \
--bacteria

mv medaka_polish/consensus.fasta ${FASTQ}_consensus.fasta
rm -r medaka_polish
