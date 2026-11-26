# Assess arguments
if [ $# -lt  3 ]
then
	echo "USAGE:"
	echo " $0 [options] <EPISODE ID>"
	echo "OPTIONS:"
	echo " -o: outdir (default: episode id)"
	echo " -f: force"
	echo " -u: update"
	echo " -T: threads (default: 8)"
    echo " -t: path to 3-columns file: episode id, internal reference, list of isolates per episode (if missing: will run on single episode and include all isolates in the isolates.tab file)"
	echo " -r: path to folder with references in gbk format (must be /path/<reference id>/<reference id>.gbk)"
    echo " -R: path to internal reference in gbk format (for single episodes analysis, allows to chose different internal reference)"
	echo " -i: path to the isolates.tab file with the reads paths"
    echo "Please run in conda snippy environment. Output will be written to a directory named after the episode id"
	exit 1
fi

# Parse options
FORCE=false
UPDATE=false
THREADS=8

while getopts 'ofuT:t:r:R:i:' option
do
	case $option in
		o) OUTDIR=$OPTARG ;;
		f) FORCE=true ;;
		u) UPDATE=true ;;
		T) THREADS=$OPTARG ;;
        t) ISOLIST=$OPTARG ;;
		r) REFPATH=$OPTARG ;;
        R) REF=$OPTARG ;;
		i) ISOFILE=$OPTARG ;;
	esac
done

# skip to parse command line arguments
shift $((OPTIND-1))


# Get variables
EPISODE_ID=$1
if [ -z "$OUTDIR" ]; then
	if [ -z "$ISOLIST" ]; then
		OUTDIR="."
	else
		OUTDIR=$EPISODE_ID
	fi
fi

if [ ! -z "$ISOLIST" ]; then
	ISOLIST=$(readlink -e $ISOLIST)
fi
ISOFILE=$(readlink -e $ISOFILE)

# Starting statements
echo "Running $0 on $EPISODE_ID"
if $UPDATE
then
	echo "Running in UPDATE mode: skipping reference step, updating isolates and running snippy"
fi
if [ ! -z "$REFPATH" ]; then
	REFPATH=$(readlink -e $REFPATH)
	echo "The path to reference is $REFPATH"
else
	echo "No folder with assembled references given. Did you provide a single reference in GBK format?"
fi
if [ ! -z "$REF" ]
then
	REF=$(readlink -e $REF)
	echo "The internal reference genbank file is $REF"
else
	echo "No single reference genbank provided. Did you provided a folder with assembled references?"
fi

if $UPDATE
then
	# Update mode: move to existing episode directory
	if [ ! -d "$EPISODE_ID" ]
	then
		echo "UPDATE mode: directory $EPISODE_ID does not exist. Exiting."
		exit 1
	fi
	echo "UPDATE mode: moving to existing directory $EPISODE_ID"
	cd $EPISODE_ID

	# Update list of isolates and isolates.tab
	if [ ! -z "$ISOLIST" ]
	then
		grep $EPISODE_ID $ISOLIST | cut -f3 > isolates.txt
	else
		cut -f1 $ISOFILE > isolates.txt
	fi
	grep -f isolates.txt $ISOFILE > isolates.tab.tmp
	mv isolates.tab.tmp isolates.tab

	# Skip reference part, go straight to snippy
	echo "UPDATE mode: skipping reference step"

else
	# Normal mode: create episode directory or use current directory
	if [ "$OUTDIR" != "." ]; then
		if [ -d "$OUTDIR" ]
		then 
			if $FORCE
			then
				echo "$OUTDIR exists. $0 will remove $OUTDIR"
				rm -r $OUTDIR
			else
				echo "$OUTDIR exists. Use -f to remove directory. Exiting"
				exit 1
			fi
		fi
		mkdir -p $OUTDIR && cd $OUTDIR
	fi

	# Get list of isolates
	if [ ! -z "$ISOLIST" ]
	then
		grep $EPISODE_ID $ISOLIST | cut -f3 > isolates.txt
	else
		cut -f1 $ISOFILE > isolates.txt
	fi
	# Create isolates.tab file
	grep -f isolates.txt $ISOFILE > isolates.tab.tmp
	mv isolates.tab.tmp isolates.tab

	# Copy reference
	mkdir -p reference 
	# Option 1: infer internal reference from the episode file
	if [ -z "$REF" ]
	then
		REF=$(grep $EPISODE_ID $ISOLIST | cut -f2 | sort -u)
		echo "The internal reference is $REF"
		cp $REFPATH/$REF/$REF.gbk reference
	else
	# Option 2: use internal reference provided (single episode)
		REF_ABS=$(readlink -e $REF)
		REF_DIR_ABS=$(readlink -e reference)
		if [ "$REF_ABS" != "$REF_DIR_ABS/$(basename $REF_ABS)" ]; then
			cp $REF_ABS reference
		else
			echo "Reference file is already in the reference directory"
		fi
	fi
fi

# Run snippy. If UPDATE mode, it will skip already existing snippy runs
echo "Now starting snippy:"
cat isolates.tab | while read f1 f2 f3;
	do echo "Running snippy on $f1"
	snippy --cpus $THREADS --ref reference/*.gbk --outdir $f1 --R1 $f2 --R2 $f3
done

if [ "$OUTDIR" != "." ]; then
	cd ..
fi

# Final statements
echo "$0 on $EPISODE_ID completed"
echo "You can run-concatenate-snippy.sh to remove variants from the reference reads"
echo "Or, even better, you can run mask-variants.sh to remove variants from the reference reads and variants in positions where reference reads have low coverage"
echo "This will substantially improve the accuracy of your mutation list!"
