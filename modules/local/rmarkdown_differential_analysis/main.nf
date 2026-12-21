process MARKDOWN_DIFFERENTIAL_ANALYSIS {
    label 'process_single'

    container "docker.io/nfdata/riboseqc:v2.3.0-patched"

    input:
    tuple path(count_matrices, arity: '1..*'),
        path(all_gene_results, arity: '1..*'),
        path(coding_gene_results, arity: '1..*'),
        path(subgene_results, arity: '1..*')
    val sample_metadata
    path gtf_Rannot
    path report_template

    output:
    path "differential_analysis.html", emit: html
    path "versions.yml", emit: versions

    script:
    def report_inputs = groovy.json.JsonOutput.toJson([
        samples: sample_metadata,
        count_matrices: count_matrices*.name,
        all_gene_results: all_gene_results*.name,
        coding_gene_results: coding_gene_results*.name,
        subgene_results: subgene_results*.name
    ])
    """
    cat <<'END_REPORT_INPUTS' > report_inputs.json
    ${report_inputs}
    END_REPORT_INPUTS

    Rscript --vanilla -e '
        args <- commandArgs(trailingOnly = TRUE)
        if (!rmarkdown::pandoc_available()) {
            stop("Pandoc is required to render the differential analysis report.")
        }

        rmarkdown::render(
            input = args[[1]],
            output_format = "html_document",
            output_file = "differential_analysis.html",
            output_dir = getwd(),
            knit_root_dir = getwd(),
            params = list(report_inputs = "report_inputs.json", annotation_file = args[[2]])
        )

        packages <- c("rmarkdown", "knitr", "jsonlite", "RiboseQC", "GenomicRanges",
                      "reshape2", "ggfortify", "ggrepel", "ggplot2", "scales")
        versions <- lapply(setNames(packages, packages), function(pkg) {
            as.character(utils::packageVersion(pkg))
        })
        versions <- c(
            list(R = as.character(getRversion()), pandoc = as.character(rmarkdown::pandoc_version())),
            versions
        )
        yaml::write_yaml(setNames(list(versions), "${task.process}"), "versions.yml")
    ' "${report_template}" "${gtf_Rannot}"
    """

    stub:
    """
    touch differential_analysis.html
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: stub
    END_VERSIONS
    """
}
