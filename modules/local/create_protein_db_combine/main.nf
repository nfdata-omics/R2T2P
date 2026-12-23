process CREATE_PROTEIN_DB_COMBINE {
    tag 'user_protein_databases'
    label 'process_single'

    container "docker.io/nfdata/riboseqc:v2.3.0-patched"

    input:
    path reference_protein_fasta, stageAs: 'reference_input.fasta'
    path custom_protein_fasta,   stageAs: 'custom_input.fasta'

    output:
    path "ref_database.fasta",      emit: ref_fasta
    path "custom_database.fasta",   emit: custom_fasta
    path "combined_database.fasta", emit: combined_fasta
    path "versions.yml",            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    cp --reflink=auto -- reference_input.fasta ref_database.fasta
    cp --reflink=auto -- custom_input.fasta custom_database.fasta

    Rscript --vanilla -e '
        suppressMessages(library("Biostrings"))

        read_database <- function(path, label) {
            if (!identical(readBin(path, "raw", 1L), charToRaw(">"))) {
                stop(sprintf("Expected an uncompressed %s protein FASTA starting with > (%s)", label, path))
            }
            proteins <- withCallingHandlers(
                readAAStringSet(path, format="fasta"),
                warning=function(w) stop(sprintf("Invalid %s protein FASTA %s: %s", label, path, conditionMessage(w)))
            )
            if (!length(proteins) || any(width(proteins) == 0L)) {
                stop(sprintf("The %s protein FASTA has missing or empty sequences: %s", label, path))
            }
            if (anyNA(names(proteins)) || any(!nzchar(trimws(names(proteins))))) {
                stop(sprintf("The %s protein FASTA contains an empty entry identifier: %s", label, path))
            }

            proteins
        }

        reference <- read_database("ref_database.fasta", "reference")
        custom <- read_database("custom_database.fasta", "custom")
        combined <- c(reference, custom)
        ids <- sub("[[:space:]].*", "", trimws(names(combined)))
        duplicate_ids <- unique(ids[duplicated(ids)])
        if (length(duplicate_ids)) {
            stop(sprintf("Protein identifiers must be unique within and across both FASTAs. Duplicates: %s",
                         paste(head(duplicate_ids, 10L), collapse=", ")))
        }

        writeXStringSet(combined, filepath="combined_database.fasta", format="fasta")

        versions <- list(R=as.character(getRversion()), Biostrings=as.character(packageVersion("Biostrings")))
        yaml::write_yaml(list("${task.process}"=versions), "versions.yml")
    '
    """

    stub:
    """
    touch ref_database.fasta custom_database.fasta combined_database.fasta
    Rscript --vanilla -e '
        versions <- list(R=as.character(getRversion()), Biostrings=as.character(packageVersion("Biostrings")))
        yaml::write_yaml(list("${task.process}"=versions), "versions.yml")
    '
    """
}
