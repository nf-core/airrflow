#! /usr/bin/bash

nextflow run nf-core/airrflow -r 5.2.0 \
-profile singularity \
--mode assembled \
--input assembled_samplesheet.tsv \
--fetch_germlines airrc-imgt \
--lineage_trees \
--outdir sc_from_assembled_results  \
-c resource.config \
-resume
