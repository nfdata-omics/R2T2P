process MARKDOWN_TRANSCRIPTOME_ANNOTATION {
    tag "${gtf_Rannot.name}"
    label 'process_single'

    container "docker.io/nfdata/riboseqc:v2.3.0-patched"

    input:
    path gtf_Rannot
    path report_template

    output:
    path "RNA_module_TranscriptomeAnnotation.html", emit: html
    path "versions.yml", emit: versions

    script:
    """
    Rscript --vanilla -e '
        args <- commandArgs(trailingOnly = TRUE)
        if (!rmarkdown::pandoc_available()) {
            stop("Pandoc is required to render the transcriptome annotation report.")
        }

        rmarkdown::render(
            input = args[[1]],
            output_file = "RNA_module_TranscriptomeAnnotation.html",
            output_dir = getwd(),
            knit_root_dir = getwd(),
            params = list(annotation_file = args[[2]])
        )

        packages <- c("rmarkdown", "knitr", "ggplot2", "GenomicRanges", "reshape2")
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
    touch RNA_module_TranscriptomeAnnotation.html
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: stub
    END_VERSIONS
    """
}
