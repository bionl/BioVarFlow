nextflow.enable.dsl=2

// ═══════════════════════════════════════════════════════════════════════════
// IMPORTS
// ═══════════════════════════════════════════════════════════════════════════

include { PIPELINE_INITIALISATION; PIPELINE_COMPLETION } \
  from './external/sarek/subworkflows/local/utils_nfcore_sarek_pipeline'

include { NFCORE_SAREK } \
  from './external/sarek/main.nf'

include { POST_SAREK } \
  from './modules/vep.nf'

include { CONSENSUS_CALLING } \
  from './modules/consensus.nf'

include { EXOMISER } \
  from './modules/exomiser.nf'

include { DB_QC_EXPORT } \
  from './modules/db_qc_export.nf'

include { MANIFEST } \
  from './modules/manifest.nf'

include { CNV_CALLING } \
  from './modules/cnv.nf'

// ═══════════════════════════════════════════════════════════════════════════
// PARAMETERS & VALIDATION
// ═══════════════════════════════════════════════════════════════════════════

// Default parameters
params.input                  = params.input ?: params.samplesheet
params.outdir                 = params.outdir ?: params.output
params.bed                    = params.bed ?: "${workflow.projectDir}/data/ACMG_SF_plus_HemOnc_MANE_exons_50bp.refseq.bed"
params.sf_genes               = params.sf_genes ?: "${workflow.projectDir}/data/acmg_sf_gene_list.txt"
params.hemonc_genes           = params.hemonc_genes ?: "${workflow.projectDir}/data/hemonc.txt"
//params.run_variant_calling    = params.run_variant_calling instanceof Boolean ? params.run_variant_calling : true
params.create_consensus       = params.create_consensus instanceof Boolean ? params.create_consensus : true
params.run_db_qc              = params.run_db_qc instanceof Boolean ? params.run_db_qc : true
// Run identifier propagated to the run-output manifest (consumed by the
// downstream DB ingestion pipeline). Falls back to workflow.runName at
// manifest-build time if left null.
params.run_id                 = params.run_id ?: null
// Reference for consensus normalisation. Deliberately NOT defaulted here:
// params.fasta is assigned by external/sarek/main.nf at include time and is not
// reliably populated while this script-level params block runs (and an
// externally-supplied null cannot be overwritten). Resolved instead by
// resolveRefFasta() at the point of use, which errors clearly if unset.
params.ref_fasta              = params.ref_fasta ?: null
//params.vep_fasta              = params.vep_fasta ?: params.vep_fasta

// Validate required parameters
//if (params.run_variant_calling) {
//    if (!params.input)  error "❌ Missing --input (samplesheet CSV) when run_variant_calling=true"
//    if (!params.outdir) error "❌ Missing --outdir when run_variant_calling=true"
//    if (params.create_consensus && !params.ref_fasta) {
//        error "❌ Missing --vep_fasta when create_consensus=true"
//    }
//} else {
//    if (!params.post_samplesheet && !params.variant_calling_outdir)
//        error "❌ When run_variant_calling=false provide either --post_samplesheet or --variant_calling_outdir"
//    
//    if (params.post_samplesheet && params.variant_calling_outdir)
//        error "❌ Cannot provide both --post_samplesheet and --variant_calling_outdir. Choose one."
//}

// ═══════════════════════════════════════════════════════════════════════════
// HELPER FUNCTIONS
// ═══════════════════════════════════════════════════════════════════════════

def isGcsPath(path) {
    return path.toString().startsWith('gs://')
}

// Resolve the reference used for bcftools norm -f in the consensus subworkflow.
// Must be the assembly the BAMs were aligned to (GATK, chr-prefixed contigs) --
// NOT params.vep_fasta, which is the Ensembl build named 1/2/.../MT and fails on
// every record. Called from inside a workflow body so params.fasta is populated.
def resolveRefFasta() {
    // Fallback chain, most-explicit first:
    //   1. --ref_fasta                        explicit override
    //   2. params.fasta                       set by external/sarek/main.nf; not
    //                                         reliably visible from this script's
    //                                         binding, so never relied on alone
    //   3. params.genomes[genome].fasta       the igenomes map, loaded via
    //                                         includeConfig at config-parse time
    //                                         and therefore always available here
    def f = params.ref_fasta ?: params.fasta
    if (!f && params.genomes && params.genome && params.genomes.containsKey(params.genome)) {
        f = params.genomes[params.genome].fasta
    }
    if (!f) {
        error "❌ No reference genome for consensus normalisation.\n" +
              "   Tried --ref_fasta, params.fasta, and params.genomes[${params.genome}].fasta.\n" +
              "   genome=${params.genome}  igenomes_ignore=${params.igenomes_ignore}  " +
              "genomes_loaded=${params.genomes ? params.genomes.size() : 0}\n" +
              "   Set --ref_fasta to the GATK assembly the BAMs were aligned against " +
              "(chr-prefixed contigs)."
    }
    return f
}

def validateBedFile() {
    def bedFile = params.bed ? file(params.bed) : null
    if (!bedFile?.exists()) {
        error "❌ BED file not found: ${params.bed}"
    }
    return bedFile
}

// ═══════════════════════════════════════════════════════════════════════════
// WORKFLOWS
// ═══════════════════════════════════════════════════════════════════════════

workflow COLLECT_VARIANT_CALLING_OUTPUTS {
    take:
        trigger    // Completion signal channel
        outdir     // Output directory to search

    main:
        def isGCS = isGcsPath(outdir)
        
        // Collect DeepVariant VCFs
        dv_vcf_ch = trigger
            .flatMap { 
                file("${outdir}/variant_calling/deepvariant/*/*.vcf.gz", checkIfExists: !isGCS)
            }
            .filter { vcf -> 
                vcf.name.endsWith('.vcf.gz') && 
                !vcf.name.contains('.g.vcf.gz') && 
                !vcf.name.endsWith('.tbi') 
            }
            .map { vcf -> tuple(vcf.parent.name, vcf) }
        
        // Collect HaplotypeCaller VCFs
        hc_vcf_ch = trigger
            .flatMap { 
                file("${outdir}/variant_calling/haplotypecaller/*/*filtered.vcf.gz", checkIfExists: !isGCS)
            }
            .filter { vcf -> 
                vcf.name.endsWith('.vcf.gz') && 
                !vcf.name.contains('.g.vcf.gz') && 
                !vcf.name.endsWith('.tbi') 
            }
            .map { vcf -> tuple(vcf.parent.name, vcf) }

        // Collect BAMs with BAI
        bam_ch = trigger
            .flatMap { 
                file("${outdir}/preprocessing/mapped/*/*.sorted.bam", checkIfExists: !isGCS)
            }
            .map { bam -> 
                def sample = bam.parent.name
                def bamPath = bam.toString()
                def baiPath = "${bamPath}.bai"
                
                def bai
                if (isGCS) {
                    bai = file(baiPath, checkIfExists: false)
                } else {
                    bai = file(baiPath)
                    if (!bai.exists()) {
                        bai = file("${bam.parent}/${bam.baseName}.bai")
                        if (!bai.exists()) {
                            error "❌ BAM index not found for ${bam}"
                        }
                    }
                }
                
                tuple(sample, bam, bai)
            }

        // Collect Sarek QC reports (reused by DB_QC_EXPORT to avoid re-running tools)

        // Alignment QC: prefer samtools stats, fall back to markdup metrics
        samtools_stats_raw = trigger
            .flatMap {
                file("${outdir}/reports/samtools/*/*.md.cram.stats", checkIfExists: !isGCS)
            }
            .map { f -> tuple(f.parent.name, f, 'samtools_stats') }

        markdup_raw = trigger
            .flatMap {
                file("${outdir}/reports/markduplicates/*/*.md.cram.metrics", checkIfExists: !isGCS)
            }
            .map { f -> tuple(f.parent.name, f, 'markdup_metrics') }

        // Merge both sources per sample; prefer samtools stats when available
        alignment_qc_ch = samtools_stats_raw
            .mix(markdup_raw)
            .groupTuple(by: 0)
            .map { sample, files, types ->
                def idx = types.indexOf('samtools_stats')
                if (idx >= 0) {
                    tuple(sample, files[idx], 'samtools_stats')
                } else {
                    tuple(sample, files[0], 'markdup_metrics')
                }
            }

        mosdepth_summary_ch = trigger
            .flatMap {
                file("${outdir}/reports/mosdepth/*/*.md.mosdepth.summary.txt", checkIfExists: !isGCS)
            }
            .map { summary -> tuple(summary.parent.name, summary) }

        mosdepth_dist_ch = trigger
            .flatMap {
                file("${outdir}/reports/mosdepth/*/*.md.mosdepth.global.dist.txt", checkIfExists: !isGCS)
            }
            .map { dist -> tuple(dist.parent.name, dist) }

        // CNVkit coverage. Only the two .cnn files are taken: sarek's own .cnr
        // and .cns are rebuilt in CNVKIT_POSTPROCESS against the real PoN (see
        // modules/cnv.nf). checkIfExists stays false even locally -- the glob is
        // empty whenever cnvkit is not in --tools, which is not an error.
        cnv_coverage_ch = trigger
            .flatMap {
                file("${outdir}/variant_calling/cnvkit/*/*.targetcoverage.cnn", checkIfExists: false)
            }
            .map { target ->
                def sample = target.parent.name
                def dir    = "${outdir}/variant_calling/cnvkit/${sample}"
                def anti   = file("${dir}/${target.name.replace('.targetcoverage.cnn', '.antitargetcoverage.cnn')}", checkIfExists: false)

                // On a capture whose off-target bins carry no reads, cnvkit can
                // leave the antitarget coverage out entirely. That is not fatal:
                // `fix` produces a byte-identical .cnr with a header-only
                // antitarget as with the real 14421-row one, because it drops
                // every zero-read antitarget bin anyway (checked on IQMM against
                // pon.A.cnn). So fall back to the placeholder and let
                // CNVKIT_POSTPROCESS synthesise the empty file, loudly -- on a
                // capture that does have off-target signal the two would differ.
                //
                // Look for any antitargetcoverage.cnn in the directory first, so
                // a real one under an unexpected prefix is used rather than
                // silently discarded.
                // Checked on gs:// too, not just locally: a path handed to a
                // process must exist wherever outdir lives, or staging fails.
                //
                // Both paths are built from `outdir`, never from
                // `target.parent`: stringifying a CloudStoragePath drops
                // `gs://<bucket>`, so "${target.parent}/x" comes back as the
                // local path /processed/.../x, which never exists and fails at
                // staging. `outdir` keeps the scheme.
                if (!anti.exists()) {
                    def found = file("${dir}/*antitargetcoverage.cnn", checkIfExists: false)
                    if (found) {
                        anti = found instanceof List ? found[0] : found
                        System.err.println(
                            "NOTE: ${target.name} has no matching antitargetcoverage.cnn; " +
                            "using ${anti.name} from the same directory.")
                    }
                    else {
                        anti = file("${workflow.projectDir}/assets/NO_FILE", checkIfExists: true)
                        System.err.println(
                            "\nWARNING: no antitargetcoverage.cnn for ${sample} in " +
                            "${dir}.\n" +
                            "         CNVkit wrote none, which happens when the capture's\n" +
                            "         off-target bins have no reads. Calling continues on the\n" +
                            "         target bins only, which is what the KHCC validation did.\n" +
                            "         If this capture is expected to have off-target signal,\n" +
                            "         check cnv_normal's qc/coverage_check.tsv.\n")
                    }
                }
                tuple(sample, target, anti)
            }

    emit:
        dv_vcf           = dv_vcf_ch
        hc_vcf           = hc_vcf_ch
        bam              = bam_ch
        alignment_qc     = alignment_qc_ch       // tuple(sample, file, type)
        mosdepth_summary = mosdepth_summary_ch
        mosdepth_dist    = mosdepth_dist_ch
        cnv_coverage     = cnv_coverage_ch       // tuple(sample, target.cnn, antitarget.cnn)
}

workflow RUN_FROM_VARIANT_CALLING_OUTDIR {
    take:
        variant_calling_outdir
        bed_ch

    main:
        def isGCS = isGcsPath(variant_calling_outdir)
        
        log.info """
        ╔════════════════════════════════════════════════════════════╗
        ║  Using existing variant calling results                    ║
        ║  Location: ${variant_calling_outdir}
        ╚════════════════════════════════════════════════════════════╝
        """.stripIndent()

        // Collect VCFs (use consensus or single caller depending on params)
        if (params.create_consensus) {
            // Collect DeepVariant VCFs
            dv_vcf_ch = Channel
                .fromPath("${variant_calling_outdir}/variant_calling/deepvariant/*/*.vcf.gz", checkIfExists: !isGCS)
                .filter { vcf -> 
                    vcf.name.endsWith('.vcf.gz') && 
                    !vcf.name.contains('.g.vcf.gz') && 
                    !vcf.name.endsWith('.tbi') 
                }
                .map { vcf -> 
                    def sample = vcf.parent.name
                    tuple(sample, vcf) 
                }
            
            // Collect HaplotypeCaller VCFs
            hc_vcf_ch = Channel
                .fromPath("${variant_calling_outdir}/variant_calling/haplotypecaller/*/*.vcf.gz", checkIfExists: !isGCS)
                .filter { vcf -> 
                    vcf.name.endsWith('.vcf.gz') && 
                    !vcf.name.contains('.g.vcf.gz') && 
                    !vcf.name.endsWith('.tbi') 
                }
                .map { vcf -> 
                    def sample = vcf.parent.name
                    tuple(sample, vcf) 
                }
            
            // Create reference channels
            def _refFasta = resolveRefFasta()
            ref_fasta_ch = Channel.value(file(_refFasta))
            ref_fai_ch = Channel.value(file(_refFasta + ".fai"))
            
            // Run consensus calling
            CONSENSUS_CALLING(dv_vcf_ch, hc_vcf_ch, ref_fasta_ch, ref_fai_ch)
            vcf_ch = CONSENSUS_CALLING.out.consensus_vcf
            
        } else {
            // Use single caller VCF (default to DeepVariant or configurable)
            vcf_ch = Channel
                .fromPath("${variant_calling_outdir}/variant_calling/*/*/*.vcf.gz", checkIfExists: !isGCS)
                .filter { vcf -> 
                    vcf.name.endsWith('.vcf.gz') && 
                    !vcf.name.contains('.g.vcf.gz') && 
                    !vcf.name.endsWith('.tbi') &&
                    // This glob spans every caller directory, so it also sees
                    // Manta's structural-variant VCFs. Those carry symbolic
                    // ALTs (<DEL>, <DUP>) and BND breakends -- a separate
                    // output, not a small-variant callset -- and must not
                    // reach the SNV/indel annotation path.
                    !vcf.name.contains('.manta.') 
                }
                .map { vcf -> 
                    def sample = vcf.parent.name
                    tuple(sample, vcf) 
                }
        }

        // Collect BAMs with BAI
        bam_ch = Channel
            .fromPath("${variant_calling_outdir}/preprocessing/mapped/*/*.sorted.bam", checkIfExists: !isGCS)
            .map { bam -> 
                def sample = bam.parent.name
                def bamPath = bam.toString()
                def baiPath = "${bamPath}.bai"
                
                def bai
                if (isGCS) {
                    bai = file(baiPath, checkIfExists: false)
                } else {
                    bai = file(baiPath)
                    if (!bai.exists()) {
                        bai = file("${bam.parent}/${bam.baseName}.bai")
                        if (!bai.exists()) {
                            error "❌ BAM index not found for ${bam}"
                        }
                    }
                }
                
                tuple(sample, bam, bai) 
            }
        
        // Debug output
        vcf_ch.view { s, v -> "📄 VCF -> ${s} :: ${v.name}" }
        bam_ch.view { s, a, i -> "🧬 BAM -> ${s} :: ${a.name}" }
        
        // Safety checks
        vcf_ch
            .count()
            .subscribe { count ->
                if (count == 0) {
                    error "❌ No VCFs found"
                }
                log.info "✓ Found ${count} VCF file(s)"
            }
        
        bam_ch
            .count()
            .subscribe { count ->
                if (count == 0) {
                    error "❌ No BAMs found in ${variant_calling_outdir}/preprocessing/mapped/*/*.sorted.bam"
                }
                log.info "✓ Found ${count} BAM file(s)"
            }

        // Run post-processing. Exomiser needs the consensus callset, which this
        // entry point does not build, so the workbook simply omits its two tabs.
        POST_SAREK(Channel.empty(), Channel.empty(), vcf_ch, bam_ch, bed_ch)
}

workflow RUN_FROM_POST_SAMPLESHEET {
    take:
        post_samplesheet
        bed_ch

    main:
        log.info """
        ╔════════════════════════════════════════════════════════════╗
        ║  Using custom post-samplesheet                             ║
        ║  File: ${post_samplesheet}
        ║  Note: Consensus calling is skipped when using             ║
        ║        post-samplesheet (single VCF per sample expected)   ║
        ╚════════════════════════════════════════════════════════════╝
        """.stripIndent()

        // Parse samplesheet
        Channel
            .fromPath(post_samplesheet, checkIfExists: true)
            .splitCsv(header: true)
            .map { row ->
                def v = file(row.vcf)
                def b = file(row.bam)
                def bi = file(row.bai ?: "${b}.bai")
                
                // Only validate for non-GCS paths
                def isGCS = row.vcf.startsWith('gs://')
                if (!isGCS) {
                    if (!v.exists()) error "❌ VCF not found: ${v}"
                    if (!b.exists()) error "❌ BAM not found: ${b}"
                    if (!bi.exists()) {
                        bi = file("${b.parent}/${b.baseName}.bai")
                        if (!bi.exists()) error "❌ BAI not found for ${b}"
                    }
                }
                
                tuple(row.sample, v, b, bi)
            }
            .multiMap { sample, vcf, bam, bai ->
                vcf: tuple(sample, vcf)
                bam: tuple(sample, bam, bai)
            }
            .set { result }

        vcf_ch = result.vcf
        bam_ch = result.bam
        
        // Debug output
        vcf_ch.view { s, v -> "📄 VCF -> ${s} :: ${v.name}" }
        bam_ch.view { s, a, i -> "🧬 BAM -> ${s} :: ${a.name}" }

        // Run post-processing (no consensus for post-samplesheet, so no Exomiser)
        POST_SAREK(Channel.empty(), Channel.empty(), vcf_ch, bam_ch, bed_ch)
}

workflow RUN_FULL_VARIANT_CALLING {
    take:
        bed_ch

    main:
        if (params.somatic_mode) {
            log.info """
        ╔════════════════════════════════════════════════════════════╗
        ║  Running somatic variant calling pipeline (Sarek/Mutect2)  ║
        ║  Tumor-only and tumor+normal pairs supported               ║
        ╚════════════════════════════════════════════════════════════╝
        """.stripIndent()
        } else {
            log.info """
        ╔════════════════════════════════════════════════════════════╗
        ║  Running full variant calling pipeline (Sarek)             ║
        ║  Consensus calling: ${params.create_consensus ? 'ENABLED' : 'DISABLED'}
        ╚════════════════════════════════════════════════════════════╝
        """.stripIndent()
        }

        PIPELINE_INITIALISATION(
            params.version,
            params.validate_params,
            args,
            params.outdir,
            params.input,
            params.help,
            params.help_full,
            params.show_hidden,
        )

        def assayMap = [:]

        PIPELINE_INITIALISATION.out.samplesheet
            .map { row ->
                def meta = row[0]
                tuple(meta.sample.toString(), (meta.assay ?: 'NA').toString())
            }
            .toList()
            .subscribe { pairs ->
                assayMap = pairs.collectEntries { s, a -> [(s): a] }
                log.info "✓ Loaded assay metadata for ${assayMap.size()} sample(s)"
                assayMap.each { k, v -> log.info "  ${k} -> ${v}" }
            }

        NFCORE_SAREK(PIPELINE_INITIALISATION.out.samplesheet)

        PIPELINE_COMPLETION(
            params.email,
            params.email_on_fail,
            params.plaintext_email,
            params.outdir,
            params.monochrome_logs,
            params.hook_url,
            NFCORE_SAREK.out.multiqc_report
        )

        COLLECT_VARIANT_CALLING_OUTPUTS(
            NFCORE_SAREK.out.multiqc_report,
            params.outdir
        )

        // ── CNV calling ──────────────────────────────────────────────────────
        // Independent of the SNV branches: it consumes sarek's CNVkit coverage
        // and emits its own report, so it runs in germline and somatic mode
        // alike and nothing downstream waits on it.
        if (params.tools && params.tools.split(',').contains('cnvkit')) {
            // CNVkit needs female/male, which only the samplesheet has
            // reliably: with --intervals the antitarget bins are empty and
            // cnvkit's own sex guess gets weak. Carried as a channel and joined
            // onto the coverage files, not looked up in a map -- the assayMap
            // above is filled by a subscribe and is not guaranteed populated
            // when this runs.
            cnv_sex_ch = PIPELINE_INITIALISATION.out.samplesheet
                .map { row ->
                    def meta = row[0]
                    def sx = [XX: 'female', XY: 'male'][meta.sex?.toString()?.toUpperCase()]
                    if (!sx) {
                        error "❌ CNV calling needs the sex of ${meta.sample} in the samplesheet " +
                              "(got '${meta.sex}'). Set it to XX or XY, or drop cnvkit from --tools."
                    }
                    tuple(meta.sample.toString(), sx)
                }
                .unique()

            // One sex table for the whole run, for the filter's expected-log2 logic.
            cnv_sex_tsv_ch = cnv_sex_ch
                .map { sample, sx -> "${sample}\t${sx}" }
                .collectFile(name: 'cnv_sex.tsv', newLine: true, sort: true)

            cnv_coverage_meta_ch = COLLECT_VARIANT_CALLING_OUTPUTS.out.cnv_coverage
                .map { sample, target, anti -> tuple(sample, target, anti) }
                .join(cnv_sex_ch)
                .map { sample, target, anti, sx ->
                    tuple([ sample: sample, assay: assayMap.get(sample, 'NA'),
                            sex: sx == 'female' ? 'XX' : 'XY' ], target, anti)
                }

            // CNVs are scored against the same reportable-gene exon BED the SNV
            // side uses unless --cnv_panel_bed overrides it. Deliberately not
            // --cnv_targets_bed, which is the whole capture kit.
            cnv_panel_bed_ch = Channel.value(
                file(params.cnv_panel_bed ?: params.bed, checkIfExists: true))

            CNV_CALLING(cnv_coverage_meta_ch, cnv_sex_tsv_ch, cnv_panel_bed_ch)
        }

        // Only the consensus branch produces one; declared up front so the
        // somatic and DV-only branches leave a defined value.
        raw_consensus_ch = null

        if (params.somatic_mode) {
            def isGCS = isGcsPath(params.outdir)
            final_vcf_ch = NFCORE_SAREK.out.multiqc_report
                .flatMap {
                    file("${params.outdir}/variant_calling/mutect2/*/*.mutect2.filtered.vcf.gz", checkIfExists: !isGCS)
                }
                .filter { vcf -> vcf.name.endsWith('.vcf.gz') && !vcf.name.endsWith('.tbi') }
                .map { vcf -> tuple(vcf.parent.name, vcf) }
        } else if (params.create_consensus) {
            def _refFasta = resolveRefFasta()
            ref_fasta_ch = Channel.value(file(_refFasta))
            ref_fai_ch   = Channel.value(file(_refFasta + ".fai"))

            CONSENSUS_CALLING(
                COLLECT_VARIANT_CALLING_OUTPUTS.out.dv_vcf,
                COLLECT_VARIANT_CALLING_OUTPUTS.out.hc_vcf,
                ref_fasta_ch,
                ref_fai_ch
            )

            final_vcf_ch = CONSENSUS_CALLING.out.consensus_vcf
            // Exomiser ranks genome-wide, so it takes the UNFILTERED consensus.
            // Everything downstream of here is panel-restricted and would hide
            // exactly the off-panel findings Exomiser is run to surface.
            raw_consensus_ch = CONSENSUS_CALLING.out.consensus_vcf_raw
        } else {
            final_vcf_ch = COLLECT_VARIANT_CALLING_OUTPUTS.out.dv_vcf
        }

        def vcf_with_meta_ch = final_vcf_ch.map { sample, vcf ->
            def meta = [ sample: sample, assay: assayMap.get(sample, 'NA') ]
            tuple(meta, vcf)
        }

        // When starting from BAM files, Sarek writes markdup outputs to
        // preprocessing/markduplicates/ not preprocessing/mapped/, so we read
        // BAMs directly from the input samplesheet instead.
        def bam_with_meta_ch
        if (params.input_bam) {
            bam_with_meta_ch = Channel
                .fromPath(params.input_bam, checkIfExists: true)
                .splitCsv(header: true)
                .map { row ->
                    def meta = [ sample: row.sample, assay: assayMap.get(row.sample, 'NA') ]
                    tuple(meta, file(row.bam), file(row.bai))
                }
        } else {
            bam_with_meta_ch = COLLECT_VARIANT_CALLING_OUTPUTS.out.bam.map { sample, bam, bai ->
                def meta = [ sample: sample, assay: assayMap.get(sample, 'NA') ]
                tuple(meta, bam, bai)
            }
        }

        if (params.run_db_qc) {
            def alignment_qc_meta_ch = COLLECT_VARIANT_CALLING_OUTPUTS.out.alignment_qc
                .map { sample, f, type ->
                    tuple([ sample: sample, assay: assayMap.get(sample, 'NA') ], f, type)
                }
            def mosdepth_summary_meta_ch = COLLECT_VARIANT_CALLING_OUTPUTS.out.mosdepth_summary
                .map { sample, summary ->
                    tuple([ sample: sample, assay: assayMap.get(sample, 'NA') ], summary)
                }
            def mosdepth_dist_meta_ch = COLLECT_VARIANT_CALLING_OUTPUTS.out.mosdepth_dist
                .map { sample, dist ->
                    tuple([ sample: sample, assay: assayMap.get(sample, 'NA') ], dist)
                }

            DB_QC_EXPORT(
                vcf_with_meta_ch,
                alignment_qc_meta_ch,
                mosdepth_summary_meta_ch,
                mosdepth_dist_meta_ch
            )

            MANIFEST(
                vcf_with_meta_ch,
                bam_with_meta_ch,
                DB_QC_EXPORT.out.qc_json
            )
        } else {
            log.warn "params.run_db_qc=false → skipping run_output_manifest.tsv (QC Gate JSON is required to populate qc_status / qc_recommendation)."
        }

        // Exomiser runs BEFORE POST_SAREK so its per-sample TSVs can become the
        // 'Exomiser' and 'Prioritised' tabs of the workbook. EXOMISER_BATCH
        // carries errorStrategy 'ignore', and POST_SAREK substitutes a NO_FILE
        // placeholder for any sample it has no result for, so a failed or
        // skipped Exomiser costs those two tabs and nothing else.
        exomiser_tsv_ch = Channel.empty()
        if (params.run_exomiser) {
            if (raw_consensus_ch == null) {
                error "❌ --run_exomiser needs the consensus callset; run with --create_consensus."
            }
            EXOMISER(
                raw_consensus_ch.map { sample, vcf, tbi ->
                    tuple([ sample: sample, assay: assayMap.get(sample, 'NA') ], vcf, tbi)
                }
            )
            // One batch task emits every sample's files together; key the
            // per-variant TSVs back to their sample by filename.
            exomiser_tsv_ch = EXOMISER.out.reports
                .flatten()
                .filter { f -> f.name.endsWith('_exomiser.variants.tsv') }
                .map    { f -> tuple(f.name.replaceFirst(/_exomiser\.variants\.tsv$/, ''), f) }
        }

        // Strand bias tests off-panel variants too, and needs the unfiltered
        // consensus for their REF/ALT and AD. Keyed by meta to match vcf_ch.
        raw_cons_keyed_ch = raw_consensus_ch == null ? Channel.empty()
            : raw_consensus_ch.map { sample, vcf, tbi ->
                  tuple([ sample: sample, assay: assayMap.get(sample, 'NA') ], vcf, tbi) }

        // POST_SAREK (VEP annotation) is germline-only — skip in somatic mode
        if (!params.somatic_mode) {
            POST_SAREK(exomiser_tsv_ch, raw_cons_keyed_ch, vcf_with_meta_ch, bam_with_meta_ch, bed_ch)
        }
}

// ═══════════════════════════════════════════════════════════════════════════
// MAIN WORKFLOW
// ═══════════════════════════════════════════════════════════════════════════

workflow {
    
    // Validate and load BED file
    def bedFile = validateBedFile()
    bed_ch = Channel.value(bedFile)
    RUN_FULL_VARIANT_CALLING(bed_ch)
    // Route to appropriate sub-workflow
    //if (params.variant_calling_outdir) {
    //    RUN_FROM_VARIANT_CALLING_OUTDIR(params.variant_calling_outdir, bed_ch)
    //} 
    //else if (params.post_samplesheet) {
    //    RUN_FROM_POST_SAMPLESHEET(params.post_samplesheet, bed_ch)
    //} 
}

// ═══════════════════════════════════════════════════════════════════════════
// WORKFLOW COMPLETION
// ═══════════════════════════════════════════════════════════════════════════

workflow.onComplete {
    log.info """
    ╔════════════════════════════════════════════════════════════╗
    ║  Pipeline completed!                                       ║
    ║  Status: ${workflow.success ? '✓ SUCCESS' : '✗ FAILED'}
    ║  Duration: ${workflow.duration}
    ║  Results: ${params.outdir}
    ╚════════════════════════════════════════════════════════════╝
    """.stripIndent()
}

workflow.onError {
    log.error """
    ╔════════════════════════════════════════════════════════════╗
    ║  ✗ Pipeline failed                                         ║
    ║  Error: ${workflow.errorMessage}
    ╚════════════════════════════════════════════════════════════╝
    """.stripIndent()
}
