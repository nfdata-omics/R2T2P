process MARKDOWN_RIBOSEQC_REPORT {
    label 'process_single'

    container "docker.io/nfdata/riboseqc:v2.3.0-patched"

    input:
    tuple val(samples), path(qc_results, arity: '1..*')
    path report_template

    output:
    path "riboseqc_report.html", emit: html
    path "versions.yml", emit: versions

    script:
    def report_inputs = groovy.json.JsonOutput.toJson(samples)
    """
    cat <<'END_REPORT_INPUTS' > report_inputs.json
    ${report_inputs}
    END_REPORT_INPUTS

    Rscript --vanilla -e '
        args <- commandArgs(trailingOnly = TRUE)
        if (!rmarkdown::pandoc_available()) {
            stop("Pandoc is required to render the Ribo-seQC report.")
        }

        samples <- jsonlite::fromJSON("report_inputs.json")
        rmarkdown::render(
            input = args[[1]],
            output_file = "riboseqc_report.html",
            output_dir = getwd(),
            knit_root_dir = getwd(),
            params = list(
                input_files = samples[["file"]],
                input_sample_names = samples[["id"]],
                output_fig_path = paste0(tempdir(), "/riboseqc/")
            )
        )

        packages <- c("rmarkdown", "knitr", "jsonlite", "RiboseQC", "DT", "ggplot2",
                      "reshape2", "gridExtra", "ggpubr", "viridis", "Biostrings")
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
    touch riboseqc_report.html
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: stub
    END_VERSIONS
    """
}
