process MARKDOWN_ORFQUANT_RESULTS {
    tag "${meta.id}"
    label 'process_single'

    container "docker.io/nfdata/riboseqc:v2.3.0-patched"

    input:
    tuple val(meta), path(orfquant_results)
    path report_template

    output:
    tuple val(meta), path("Translation_module_ORFquantResults.html"), emit: html
    path "versions.yml", emit: versions

    script:
    """
    Rscript --vanilla -e '
        args <- commandArgs(trailingOnly = TRUE)
        if (!rmarkdown::pandoc_available()) {
            stop("Pandoc is required to render the ORFquant results report.")
        }

        rmarkdown::render(
            input = args[[1]],
            output_file = "Translation_module_ORFquantResults.html",
            output_dir = getwd(),
            knit_root_dir = getwd(),
            params = list(orfquant_results = args[[2]])
        )

        packages <- c("rmarkdown", "knitr", "cowplot", "reshape2", "ggplot2", "GenomicRanges")
        versions <- lapply(setNames(packages, packages), function(pkg) {
            as.character(utils::packageVersion(pkg))
        })
        versions <- c(
            list(R = as.character(getRversion()), pandoc = as.character(rmarkdown::pandoc_version())),
            versions
        )
        yaml::write_yaml(setNames(list(versions), "${task.process}"), "versions.yml")
    ' "${report_template}" "${orfquant_results}"
    """

    stub:
    """
    touch Translation_module_ORFquantResults.html
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: stub
    END_VERSIONS
    """
}
