//
// Create and analyze proteomics database
//

include { CREATE_PROTEIN_DB_WRITE_DB      } from '../../../modules/local/create_protein_db_write_db/main'
include { CREATE_PROTEIN_DB_COMBINE       } from '../../../modules/local/create_protein_db_combine/main'
include { PHILOSOPHER                     } from '../../../modules/local/philosopher/main'
include { CREATE_PROTEIN_DB_REPLACE_NAMES } from '../../../modules/local/create_protein_db_replace_names/main'
include { FRAGPIPE                        } from '../../../modules/local/fragpipe/main'
include { DIFF_PROTEOMICS                 } from '../../../modules/local/diff_proteomics/main'
include { MARKDOWN_PROTEIN_IDENTIFICATION } from '../../../modules/local/rmarkdown_protein_identification/main'
include { MARKDOWN_PROTEIN_DIFFERENTIAL   } from '../../../modules/local/rmarkdown_protein_differential/main'

workflow PROTEOMICS {

    take:
    ch_bsgenome              // channel: bsgenome
    ch_gtf_Rannot            // channel: gtf_Rannot (ref or product of R module, depending)
    ch_orfquant_fasta        // channel: fasta with proteins sequences from ORFquant
    ch_reference_db          // value channel: supplied reference FASTA in proteomics-only mode
    ch_custom_db             // value channel: supplied custom FASTA in proteomics-only mode
    workflow_file            // value channel: path to fragpipe workflow file
    ch_tools_folder          // value channel: folder with the external tools for fragpipe
    ch_diann_folder          // value channel: folder with the diann installation for fragpipe
    ch_manifest              // value channel: path to fragpipe manifest file
    ch_annotation_file       // value channel: path to tmt_annotation file (optional)
    ch_orfquant_results      // value channel: path to ORFquant results (*_final_ORFquant_results)

    main:

    ch_versions = channel.empty()

    // Infer the analysis type only after checking all manifest data_type values.
    ch_manifest
        .splitCsv( header: ["path", "experiment_name", "bioreplicate", "data_type"], sep: '\t' )
        .map { row -> row.data_type?.trim() ?: '' }
        .collect()
        .map { data_types ->
            def manifest_types = data_types.unique()
            if (manifest_types.size() != 1) {
                error("FragPipe manifest must contain the same data_type in every row. Found: ${manifest_types.join(', ')}")
            }
            def manifest_type = manifest_types.first()
            if (!(manifest_type in ['DDA', 'DDA+', 'DIA', 'DIA-Quant', 'DIA-Lib'])) {
                error("Unsupported FragPipe manifest data_type: '${manifest_type}'")
            }
            return manifest_type
        }
        .combine(ch_annotation_file)
        .map { manifest_type, annotation_file ->
            def has_annotation = annotation_file && annotation_file.name != 'NO_FILE'
            return manifest_type in ['DDA', 'DDA+'] ? (has_annotation ? 'DDA_TMT' : 'DDA_LFQ') : 'DIA'
        }
        .first()
        .set { ch_data_type }

    CREATE_PROTEIN_DB_WRITE_DB(ch_bsgenome, ch_gtf_Rannot, ch_orfquant_fasta)
    CREATE_PROTEIN_DB_COMBINE(ch_reference_db, ch_custom_db)
    ch_versions = ch_versions.mix(CREATE_PROTEIN_DB_WRITE_DB.out.versions, CREATE_PROTEIN_DB_COMBINE.out.versions)

    ch_protein_dbs = CREATE_PROTEIN_DB_WRITE_DB.out.annot_prot_fasta
        .mix(
            CREATE_PROTEIN_DB_WRITE_DB.out.orfquant_prot_fasta,
            CREATE_PROTEIN_DB_WRITE_DB.out.annot_and_orfquant_prot_fasta,
            CREATE_PROTEIN_DB_COMBINE.out.ref_fasta,
            CREATE_PROTEIN_DB_COMBINE.out.custom_fasta,
            CREATE_PROTEIN_DB_COMBINE.out.combined_fasta
        )
        .map { fasta -> [[id: fasta.baseName], fasta] }

    PHILOSOPHER (
        ch_protein_dbs
    )
    ch_versions = ch_versions.mix(PHILOSOPHER.out.versions.first())

    ch_protein_dbs
        .join( PHILOSOPHER.out.fasta_with_decoys_and_contam )
        .set { ch_protein_db_and_fasta_with_decoys_and_contam }

    CREATE_PROTEIN_DB_REPLACE_NAMES (
        ch_protein_db_and_fasta_with_decoys_and_contam
    )
    ch_versions = ch_versions.mix(CREATE_PROTEIN_DB_REPLACE_NAMES.out.versions.first())

    ch_manifest
        .splitCsv( header: ["path", "experiment_name", "bioreplicate", "data_type"], sep: '\t' )
        .map { row -> file(row.path) }
        .collect()
        .set { ch_fragpipe_mzml_files }

    FRAGPIPE (
        CREATE_PROTEIN_DB_REPLACE_NAMES.out.fasta_with_decoys_and_contam,
        workflow_file,
        ch_manifest,
        ch_fragpipe_mzml_files,
        ch_annotation_file,
        ch_tools_folder,
        ch_diann_folder
    )
    ch_versions = ch_versions.mix(FRAGPIPE.out.versions.first())

    // An unset control label skips differential analysis while keeping FragPipe searches enabled.
    ch_proteomics_control_label = params.proteomics_control_label ? channel.value(params.proteomics_control_label) : channel.empty()

    DIFF_PROTEOMICS (
        FRAGPIPE.out.fragpipe_results,
        ch_manifest,
        ch_bsgenome,
        ch_gtf_Rannot,
        ch_orfquant_results,
        ch_data_type,
        ch_proteomics_control_label
    )
    ch_versions = ch_versions.mix(DIFF_PROTEOMICS.out.versions.first())

    if ( !params.skip_markdown ) {
        ch_protein_reports = DIFF_PROTEOMICS.out.report_results
            .toList()
            .filter { results -> !results.isEmpty() }
            .map { results ->
                def databases = ['custom_database', 'ref_database', 'combined_database']
                def by_database = results.groupBy { result -> result[0].id }
                if (by_database.keySet() != databases.toSet() || by_database.any { _id, matches -> matches.size() != 1 }) {
                    def observed = results.collect { result -> result[0].id }.join(', ')
                    error("The protein reports require exactly one result per database: ${databases.join(', ')}. Received: ${observed}")
                }
                by_database.collectEntries { id, matches -> [id, matches[0]] }
            }
            .multiMap { results ->
                identification: tuple(results.custom_database[1], results.ref_database[1], results.combined_database[1])
                differential: tuple(results.custom_database[2], results.ref_database[2], results.combined_database[2],
                                    results.combined_database[3], results.combined_database[1])
            }

        MARKDOWN_PROTEIN_IDENTIFICATION(
            ch_protein_reports.identification,
            file("${projectDir}/bin/protein_identification_results.Rmd", checkIfExists: true)
        )
        ch_versions = ch_versions.mix(MARKDOWN_PROTEIN_IDENTIFICATION.out.versions)

        MARKDOWN_PROTEIN_DIFFERENTIAL(
            ch_protein_reports.differential,
            file("${projectDir}/bin/protein_differential_analysis.Rmd", checkIfExists: true)
        )
        ch_versions = ch_versions.mix(MARKDOWN_PROTEIN_DIFFERENTIAL.out.versions)
    }

    emit:
    versions   = ch_versions                              // channel: [ versions.yml ]

}
