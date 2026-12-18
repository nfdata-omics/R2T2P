process MARKDOWN_PROTEIN_IDENTIFICATION {
    label 'process_single'

    container "docker.io/nfdata/riboseqc:rmarkdown-test"

    input:
    tuple path(custom_results), path(reference_results), path(combined_results)
    path report_template

    output:
    path "protein_identification_results.html", emit: html
    path "versions.yml", emit: versions

    script:
    """
    Rscript --vanilla -e '
        args <- commandArgs(trailingOnly = TRUE)
        if (!rmarkdown::pandoc_available()) {
            stop("Pandoc is required to render the protein identification report.")
        }

        rmarkdown::render(
            input = args[[1]],
            output_file = "protein_identification_results.html",
            output_dir = getwd(),
            knit_root_dir = getwd(),
            params = list(
                custom_path = args[[2]],
                ref_path = args[[3]],
                combined_path = args[[4]]
            )
        )

        packages <- c("rmarkdown", "knitr", "ggplot2", "ggVennDiagram", "S4Vectors",
                      "IRanges", "GenomicRanges", "reshape2")
        versions <- lapply(setNames(packages, packages), function(pkg) {
            as.character(utils::packageVersion(pkg))
        })
        versions <- c(
            list(R = as.character(getRversion()), pandoc = as.character(rmarkdown::pandoc_version())),
            versions
        )
        yaml::write_yaml(setNames(list(versions), "${task.process}"), "versions.yml")
    ' "${report_template}" "${custom_results}" "${reference_results}" "${combined_results}"
    """

    stub:
    """
    touch protein_identification_results.html
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: stub
    END_VERSIONS
    """
}
