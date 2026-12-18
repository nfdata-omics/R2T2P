process MARKDOWN_RF_GO_ANALYSIS {
    label 'process_single'

    container "docker.io/nfdata/riboseqc:v2.2.0-patched"

    input:
    tuple val(contrast_ids), path(result_files, arity: '2..*')
    val sample_metadata
    val go_enabled
    path report_template

    output:
    path "rf_go_analysis.html", emit: html
    path "versions.yml", emit: versions

    script:
    def report_inputs = groovy.json.JsonOutput.toJson([
        samples: sample_metadata,
        contrasts: contrast_ids.collect { id ->
            [
                id: id,
                summary: "${id}_multiDE_results_summary.RData",
                rf: "${id}_multiDE_results_RF.RData",
                go: go_enabled ? "${id}_multiDE_results_summary_GO.RData" : null
            ]
        }
    ])
    """
    cat <<'END_REPORT_INPUTS' > report_inputs.json
    ${report_inputs}
    END_REPORT_INPUTS

    Rscript --vanilla -e '
        args <- commandArgs(trailingOnly = TRUE)
        if (!rmarkdown::pandoc_available()) {
            stop("Pandoc is required to render the RF and GO analysis report.")
        }

        rmarkdown::render(
            input = args[[1]],
            output_format = "html_document",
            output_file = "rf_go_analysis.html",
            output_dir = getwd(),
            knit_root_dir = getwd(),
            params = list(report_inputs = "report_inputs.json")
        )

        packages <- c("rmarkdown", "knitr", "jsonlite", "RiboseQC", "reshape2",
                      "ggrepel", "ggplot2", "scales", "S4Vectors")
        versions <- lapply(setNames(packages, packages), function(pkg) {
            as.character(utils::packageVersion(pkg))
        })
        versions <- c(
            list(R = as.character(getRversion()), pandoc = as.character(rmarkdown::pandoc_version())),
            versions
        )
        yaml::write_yaml(setNames(list(versions), "${task.process}"), "versions.yml")
    ' "${report_template}"
    """

    stub:
    """
    touch rf_go_analysis.html
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: stub
    END_VERSIONS
    """
}
