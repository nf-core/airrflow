process GET_READS_PER_UMI {
    tag 'pars'
    label 'process_low'

    conda "bioconda::pandas=1.1.5"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pandas:1.1.5' :
        'biocontainers/pandas:1.1.5' }"

    input:
    path("UMI_clusterinfo/*")
    path("UMI_rnaseq/*")
    val library_generation_method

    output:
    path("reads_per_UMI.csv"), emit: readUMI, optional: true
    tuple val("${task.process}"), val('python'), eval('python --version 2>&1 | grep -o "[0-9\\. ]\\+"'), emit: versions_python, topic: versions
    tuple val("${task.process}"), val('pandas'), eval('python -c "import pkg_resources; print(pkg_resources.get_distribution(\'pandas\').version)"'), emit: versions_pandas, topic: versions

    script:
    if (library_generation_method == 'trust4') {
        """
        # No assembled reads: grep would exit 1 and fail the task under pipefail,
        # so leave the sample out. nullglob also covers getting no FASTA at all.
        shopt -s nullglob
        for file in UMI_rnaseq/*assembled_reads.fa; do
            grep -q '^>' "\${file}" || continue
            sample=\${file##*/}
            sample=\${sample%%_assembled_reads.fa}
            grep '^>' "\${file}" | sed 's/.* barcode/barcode/g' | sort | uniq -c | sed 's/^ *//; s/ /,/g' | cut -d"," -f1 | sort | uniq -c | sed 's/^ *//; s/ /,/g' > \${sample}.csv
        done

        reads_per_umi_parser.py -rs
        """
    } else {
        """
        reads_per_umi_parser.py -as
        """
    }
}
