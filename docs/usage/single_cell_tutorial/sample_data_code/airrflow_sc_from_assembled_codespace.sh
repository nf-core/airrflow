#! /usr/bin/bash

nextflow run nf-core/airrflow -r 5.1.2 \
-profile singularity \
--mode assembled \
--input assembled_samplesheet.tsv \
--lineage_trees \
--outdir sc_from_assembled_results  \
-c resource.config \
-resume
