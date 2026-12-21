process MARKDOWN_PROTEIN_DIFFERENTIAL {
    label 'process_single'

    container "docker.io/nfdata/riboseqc:v2.3.0-patched"

    input:
    tuple path(custom_intensities), path(reference_intensities), path(combined_intensities),
        path(combined_differential), path(combined_peptides)
    path report_template

    output:
    path "protein_differential_analysis.html", emit: html
    path "versions.yml", emit: versions

    script:
    """
    Rscript --vanilla -e '
        args <- commandArgs(trailingOnly = TRUE)
        if (!rmarkdown::pandoc_available()) {
            stop("Pandoc is required to render the differential proteomics report.")
        }

        rmarkdown::render(
            input = args[[1]],
            output_file = "protein_differential_analysis.html",
            output_dir = getwd(),
            knit_root_dir = getwd(),
            params = list(
                intensity_files = args[2:4],
                differential_file = args[[5]],
                peptide_file = args[[6]]
            )
        )

        packages <- c("rmarkdown", "knitr", "ggplot2", "ggrepel", "ggfortify",
                      "GenomicRanges", "ggpubr", "S4Vectors", "scales")
        versions <- lapply(setNames(packages, packages), function(pkg) {
            as.character(utils::packageVersion(pkg))
        })
        versions <- c(
            list(R = as.character(getRversion()), pandoc = as.character(rmarkdown::pandoc_version())),
            versions
        )
        yaml::write_yaml(setNames(list(versions), "${task.process}"), "versions.yml")
    ' "${report_template}" "${custom_intensities}" "${reference_intensities}" "${combined_intensities}" \
        "${combined_differential}" "${combined_peptides}"
    """

    stub:
    """
    touch protein_differential_analysis.html
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: stub
    END_VERSIONS
    """
}
