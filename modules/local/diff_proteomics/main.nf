process DIFF_PROTEOMICS {
    tag "${meta.id}"
    label 'process_single', 'process_high_memory'

    container "docker.io/nfdata/orfquant:v2.1.0"

    input:
    tuple val(meta), path(search_folder), path(tmt_annotation_files, arity: '0..*', stageAs: 'tmt_annotations??/*')
    path manifest_file
    path "R-user-lib/*"
    path gtf_Rannot
    path orfquant_results
    val data_type
    val control_label

    output:
    path "*.RData", emit: results
    tuple val(meta),
        path("${search_folder.name}_peptide_results_annotated.RData"),
        path("${search_folder.name}_proteomics_all_intensities.RData"),
        path("${search_folder.name}_proteomics_multiDE.RData"),
        emit: report_results
    path "*_peptide_coords.gtf", emit: peptide_coords_gtf
    path "*_peptide_intensities.tsv", emit: peptide_intensities_tsv
    path "*_peptide_log2FC_*_plus.bw", emit: plus_bw
    path "*_peptide_log2FC_*_minus.bw", emit: minus_bw
    path "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def annotation_files = data_type == 'DDA_TMT' && tmt_annotation_files
        ? "--annotation-files \"${tmt_annotation_files.join(',')}\""
        : ''
    """
    export R_LIBS_USER=\$PWD/R-user-lib

    Rscript --vanilla \"${projectDir}/bin/diff_proteomics.R\" ${args} \
        --data-type \"${data_type}\" \
        --gtf-rannot \"${gtf_Rannot}\" \
        --orfquant-results \"${orfquant_results}\" \
        --search-fold \"${search_folder}\" \
        --manifest \"${manifest_file}\" \
        --baseline \"${control_label}\" \
        ${annotation_files}

    Rscript --vanilla -e '
        library(ORFquant)

        # Writing package versions to versions.yml
        x = sessionInfo()
        versions <- list(
            R = paste0(x\$R.version\$major, ".", x\$R.version\$minor)
        )
        for(i in seq_along(x\$otherPkgs)){
            pkg <- x\$otherPkgs[[i]]
            versions[[pkg\$Package]] <- pkg\$Version
        }
        versions <- list(DIFF_PROTEOMICS = versions)
        # Convert list to yaml and write to file
        yaml::write_yaml(versions, "versions.yml")
    '
    """


    stub:
    """
    touch "${search_folder.name}_peptide_results_annotated.RData" \
        "${search_folder.name}_proteomics_all_intensities.RData" \
        "${search_folder.name}_proteomics_multiDE.RData"

    Rscript --vanilla -e '
        library(ORFquant)

        # Writing package versions to versions.yml
        x = sessionInfo()
        versions <- list(
            R = paste0(x\$R.version\$major, ".", x\$R.version\$minor)
        )
        for(i in seq_along(x\$otherPkgs)){
            pkg <- x\$otherPkgs[[i]]
            versions[[pkg\$Package]] <- pkg\$Version
        }
        versions <- list(DIFF_PROTEOMICS = versions)
        # Convert list to yaml and write to file
        yaml::write_yaml(versions, "versions.yml")
    '
    """

}
