#!/bin/bash -x

set -eo pipefail

###################################################################
####                                                           ####
####   The word "annotated" in the name of the output          ####
####   directory should not change the output directory        ####
####                                                           ####
###################################################################

# The SV of the input VCF is smaller than -SVminSize: it is not annotated, and it is written in the "unannotated" file.
# This "unannotated" file is named from the output file name: it should always be written in the output directory,
# even if the name of this output directory contains the word "annotated".
# (Before the fix: "couldn't open ./output/unannotated_out/test_tcl.annotated.tsv: no such file or directory")

rm -rf ./output
mkdir -p ./output/annotated_out


# 1 - Output file name containing "annotated"
#############################################
"$ANNOTSV"/bin/AnnotSV -SVinputFile "./input/test.vcf" -outputDir "./output/annotated_out" -outputFile "test_tcl.annotated.tsv" &> "./output/test_tcl_1.log" || {
        echo "error 0: AnnotSV failed (last lines of ./output/test_tcl_1.log):"
        tail -n 12 "./output/test_tcl_1.log"
        exit 1
}

if [ ! -s "./output/annotated_out/test_tcl.unannotated.tsv" ]
then
        echo "error 1: \"./output/annotated_out/test_tcl.unannotated.tsv\" has not been created in the output directory"
        exit 1
fi
if [ "$(grep -c "10000_10010_DEL" "./output/annotated_out/test_tcl.unannotated.tsv")" != 1 ]
then
        echo "error 2: the small SV is not reported once in \"./output/annotated_out/test_tcl.unannotated.tsv\""
        exit 1
fi
if [ -e "./output/unannotated_out" ]
then
        echo "error 3: the output directory name has been modified (\"./output/unannotated_out\" exists)"
        exit 1
fi


# 2 - Output file name not containing "annotated"
#################################################
"$ANNOTSV"/bin/AnnotSV -SVinputFile "./input/test.vcf" -outputDir "./output/annotated_out" -outputFile "test_tcl_2.tsv" &> "./output/test_tcl_2.log" || {
        echo "error 4: AnnotSV failed (last lines of ./output/test_tcl_2.log):"
        tail -n 12 "./output/test_tcl_2.log"
        exit 1
}

if [ ! -s "./output/annotated_out/test_tcl_2.unannotated.tsv" ]
then
        echo "error 5: \"./output/annotated_out/test_tcl_2.unannotated.tsv\" has not been created in the output directory"
        exit 1
fi
if [ -e "./output/unannotated_out" ]
then
        echo "error 6: the output directory name has been modified (\"./output/unannotated_out\" exists)"
        exit 1
fi


echo "ok - Finished"

