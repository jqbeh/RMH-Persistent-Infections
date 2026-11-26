#!/usr/bin/env bash

# Authors: Stefano Giulieri, Liam Sharkey
# Date: February 2021 (last revision: June 2025)

USAGE="$0 [options] <grouped snippy dir>\\n
Positional arguments:\\n
\\tGrouped snippy dir: a directory with:\\n
\\t1) 2 or more snippy runs of related sequences\\n
\\t2) the snippy reference (required format: reference/<reference name>.gbk). It must be one of the snippy isolates (i.e. internal reference)\\n
\\t3) an isolates.txt or isolates.tab file\\n
Optional arguments:\\n
\\t-r (internal reference): ID of the internal reference (mut be in the grouped snippy folder, default: basename of the mapping reference)\\n
\\t-f (force): remove existing directory\\n
Writes in the current directory. The output directory has the same name as the grouped snippy directory\\n
Please run in a conda snippy environment (conda create --name snippy --clone /home/sgiulieri/miniconda3/envs/snippy/)"


if [ $# -eq 0 ]
then
	echo -e $USAGE
	exit 1
fi

echo "This is mask-variants.sh" 
echo "This scripts uses bedtools and Torsten's snippy-vcf_tp_tab script to mask variants from reference reads and variants in regions where reference reads have low coverage" 

# Parse options
FORCE=false
while getopts 'r:f' option
do
	case $option in
		r) REF=$OPTARG ;; 
		f) FORCE=true ;;
	esac
done

# skip over the processed option to pass arguments
shift $((OPTIND-1))

# Get command line argument and set variables
GROUPED_SNIPPY_DIR=$(readlink -e $1) # absolute path of the grouped snippy directory
GROUP_ID=$(basename $GROUPED_SNIPPY_DIR) # id of the snippy group
l="mask-variants.log"

# check that the script is not being run in the parent directory of the grouped snippy directory as this will delete it if the option -f is on! (Thanks Liam for raising this issue)
if [ $(dirname $GROUPED_SNIPPY_DIR) = $(pwd) ]
then
	echo "You are running mask-variants.sh in the parent directory of the grouped snippy directory $GROUPED_SNIPPY_DIR. Exiting"
	exit 1
fi

# check if group directory exists and remove if true
if [ -d $GROUP_ID ]
then
	if $FORCE
	then
		echo "Directory $GROUP_ID exists. Removing"
		rm -r $GROUP_ID
	else
		echo "Directory $GROUP_ID exists. Use -f to remove directory. Exiting"
		exit 1
	fi
 fi

echo "Running mask-variants.sh on snippy group $GROUP_ID" 2>&1 | tee -a $l

mkdir -p $GROUP_ID # create group directory
cd $GROUP_ID

# Check isolates files
if [ -s $GROUPED_SNIPPY_DIR/isolates.txt ]
then 
	cp $GROUPED_SNIPPY_DIR/isolates.txt .
elif [ -s $GROUPED_SNIPPY_DIR/isolates.tab ]
then 
	cut -f1 $GROUPED_SNIPPY_DIR/isolates.tab > isolates.txt
else
	echo "No isolates.txt or isolates.tab file in the snippy output directory. Exit"
	cd ..
	rm -r $GROUP_ID
	exit 1
fi

# copy relevant reference files

# Check if mapping reference exists
if [ ! -s $GROUPED_SNIPPY_DIR/reference/*.gbk ]
then
    echo "No reference in $GROUPED_SNIPPY_DIR. Removing mask-variants.sh output directory and exiting"
    cd ..
    rm -r $GROUP_ID
    exit 1
else
	MAP_REF=$(basename -s .gbk $GROUPED_SNIPPY_DIR/reference/*.gbk)
fi

# Check if reference was indicated as option
if [ ! -z $REF ]
then
	REF=$REF
	echo "The internal reference is $REF"
else
	# check that reference name in gbk format is also the name of one of the snippy directories
	echo $MAP_REF
	if [ ! -d $GROUPED_SNIPPY_DIR/$MAP_REF ]
	then
		echo "No snippy was run on the mapping reference. Consider indicating an internal reference with the option '-r'"
		#exit 1
	else
		REF=$MAP_REF
		echo "The internal reference is $REF"
	fi
fi

echo "Copying reference $REF files snps.bed snps.aligned.fa.bed ref.fa ref.gff" 2>&1 | tee -a $l

 
cp $GROUPED_SNIPPY_DIR/$REF/snps.bed ref.snps.bed
#cp $d/$ref/snps.aligned.fa.bed ref.snps.aligned.fa.bed
perl /home/tseemann/git/snippy/bin/snippy-fasta_to_bed $GROUPED_SNIPPY_DIR/$REF/snps.aligned.fa > ref.snps.aligned.fa.bed 2>>$l

cp $GROUPED_SNIPPY_DIR/reference/*.gbk ref.gbk
if [ -f $GROUPED_SNIPPY_DIR/$REF/reference/ref.fa ]
then
	cp $GROUPED_SNIPPY_DIR/$REF/reference/ref.fa . # shortcut if these files are present
	cp $GROUPED_SNIPPY_DIR/$REF/reference/ref.gff .
else
	any2fasta -u ref.gbk > ref.fa
	genbank2gff.pl ref.gbk > ref.gff
fi

# mask variants
for i in $(cat isolates.txt)
do
	echo "Masking variants for strain $i"
	snippy_d=$(readlink -e $GROUPED_SNIPPY_DIR/$i)
	mkdir -p $i
	cd $i
	cp $snippy_d/snps.vcf .
	cp $snippy_d/snps.tab .
	bedtools subtract -A -a snps.vcf -b ../ref.snps.bed -header > snps.noref.vcf # we need to use the option -A to remove longer mutations (eg complex, indels)
	bedtools subtract -A -a snps.noref.vcf -b ../ref.snps.aligned.fa.bed -header > snps.mask.vcf # we need to use the option -A to remove longer mutations (eg complex, indels)

	snippy-vcf_to_tab --ref ../ref.fa --gff ../ref.gff -vcf snps.noref.vcf > snps.noref.tab	
	snippy-vcf_to_tab --ref ../ref.fa --gff ../ref.gff -vcf snps.mask.vcf > snps.mask.tab

	cd ..
done 2>&1 | tee -a $l

# concatenate variants in the group

HEADER="CHROM\tPOS\tTYPE\tREF\tALT\tEVIDENCE\tFTYPE\tSTRAND\tNT_POS\tAA_POS\tEFFECT\tLOCUS_TAG\tGENE\tPRODUCT"
REFGBK=$MAP_REF.gbk

for FILE in snps.tab snps.noref.tab snps.mask.tab
do
	echo -e "PAIR_ID\tMAP_REFERENCE\tINT_REFERENCE\tISOLATE\t$HEADER" >> all_$FILE
	for ISO in $(cat isolates.txt)
	do
		sed '1d' $ISO/$FILE | sed "s/^/$GROUP_ID\t$REFGBK\t$REF\t$ISO\t/" 
	done >> all_$FILE
done

# trick to add columns using csvtk mutate2
# val=ABC && seq 3 | csvtk mutate2 -H -e " '$val' "
