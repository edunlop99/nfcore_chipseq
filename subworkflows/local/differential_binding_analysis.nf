//
// Differential binding, one contrast at a time.
//
//   Group    = tissue + condition + treatment (e.g. PFC_WT_DMSO)
//   Contrast = two groups of one antibody that differ in exactly one factor.
//              The reference level (params.reference_*) is the denominator / cond1.
//
//   Both groups replicated (>= 2)  -> DiffBind
//   Both groups single-sample      -> MACS3 bdgdiff on the samples' own bedGraphs
//   One of each                    -> skipped with a warning
//

include { DIFFBIND               } from '../../modules/local/diffbind.nf'
include { MACS3_BDGDIFF          } from '../../modules/nf-core/macs3/bdgdiff'
include { HOMER_FINDMOTIFS           } from '../../modules/nf-core/homer/findmotifs'
include { HOMER_ANNOTATEPEAKS    } from '../../modules/nf-core/homer/annotatepeaks'
include { CENTER_ON_SUMMITS      } from '../../modules/local/center_on_summits.nf'

workflow DIFFERENTIAL_BINDING {

    take:
    ch_peaks_bam_bai   // [ meta, peak, [ ip_bam, control_bam ], [ ip_bai, control_bai ] ]  control optional
    ch_bdg             // [ meta, [ *_treat_pileup.bdg, *_control_lambda.bdg ] ]  from MACS3_CALLPEAK, no --SPMR
    ch_xls             // [ meta, *_peaks.xls ]                                   from MACS3_CALLPEAK
    ch_summits         // [ meta, *_summits.bed ]  from MACS3_CALLPEAK
    ch_fasta           // channel: [ fasta ]
    ch_gtf             // channel: [ gtf ]
    is_narrow_peak     // true = narrowPeak, false = broadPeak

    main:
    ch_versions = Channel.empty()

    def factors   = [ 'tissue', 'condition', 'treatment' ]
    def allowed   = params.contrast_factors ? params.contrast_factors.tokenize(',')*.trim() : factors
    def reference = [ tissue: params.reference_tissue, condition: params.reference_condition, treatment: params.reference_treatment ]

    //
    // All files for each sample, grouped per antibody.
    // sample = [ meta, peak, ip_bam, ip_bai, [ctrl_bam] or [], [ctrl_bai] or [], treat_bdg, ctrl_bdg, xls, summits ]
    //
    ch_samples = ch_peaks_bam_bai
        .map  { meta, peak, bams, bais -> [ meta.id, meta, peak, bams, bais ] }
        .join ( ch_bdg.map { meta, bdgs -> [ meta.id, bdgs ] }, failOnMismatch: true )
        .join ( ch_xls.map { meta, xls  -> [ meta.id, xls  ] }, failOnMismatch: true )

    ch_samples = is_narrow_peak
        ? ch_samples.join ( ch_summits.map { meta, s -> [ meta.id, s ] }, failOnMismatch: true ) // should pair per-sample
        : ch_samples.map  { it + [ [] ] }      // placeholder at the summits position for broad peaks

    ch_by_antibody = ch_samples
        .map { id, meta, peak, bams, bais, bdgs, xls, summits ->
            [ meta.antibody, [ meta, peak, bams[0], bais[0], bams.drop(1), bais.drop(1),
                            bdgs.find { it.name.endsWith('_treat_pileup.bdg') },
                            bdgs.find { it.name.endsWith('_control_lambda.bdg') },
                            xls, summits ] ]
        }
        .groupTuple()

    //
    // Every contrast: [ contrast_meta, numerator_samples, denominator_samples ]
    //
    ch_contrasts = ch_by_antibody
        .flatMap { antibody, samples ->
            def by_group = samples.groupBy { s -> factors.collect { s[0][it] }.findAll { it }.join('_') }            
            def names    = by_group.keySet().sort()
            def out      = []
            for (int i = 0; i < names.size(); i++) {
                for (int j = i + 1; j < names.size(); j++) {
                    def a = by_group[names[i]][0][0]
                    def b = by_group[names[j]][0][0]
                    def differ = factors.findAll { a[it] != b[it] }
                    if (differ.size() != 1 || !(differ[0] in allowed)) continue

                    def f = differ[0]
                    def (den, num) = (b[f] == reference[f]) ? [ names[j], names[i] ] : [ names[i], names[j] ]
                    def dm = by_group[den][0][0]
                    def nm = by_group[num][0][0]
                    def fixed = factors.findAll { it != f }.collect { dm[it] }.findAll { it }.join('_') // if any factor is blank, leave out of the name
                    def cmeta = [
                        id          : "${antibody}_${f}_${nm[f]}_vs_${dm[f]}${fixed ? '_in_' + fixed : ''}".toString(),
                        antibody    : antibody,
                        factor      : f,
                        numerator   : num,
                        denominator : den,
                        cond1       : den,     // bdgdiff: *_cond1.bed = higher in reference
                        cond2       : num
                    ]
                    out << [ cmeta, by_group[num], by_group[den] ]
                }
            }
            if (!out) log.warn "[DIFFERENTIAL_BINDING] ${antibody}: no two groups differ in exactly one factor; no differential analysis"
            out
        }
        .branch { cmeta, num, den ->
            diffbind : num.size() >= 2 && den.size() >= 2
            bdgdiff  : num.size() == 1 && den.size() == 1
            skipped  : true
        }

    ch_contrasts.skipped.subscribe { cmeta, num, den ->
        log.warn "[DIFFERENTIAL_BINDING] Skipping ${cmeta.id}: ${num.size()} vs ${den.size()} replicates"
    }

    //
    // DiffBind: [ meta, metas, peaks, ip_bams, ip_bais, control_names, control_bams, control_bais ]
    //
    DIFFBIND (
        ch_contrasts.diffbind.map { cmeta, num, den ->
            def s = num + den
            [ cmeta + [method: 'diffbind'],
              s.collect { it[0] }, s.collect { it[1] }, s.collect { it[2] }, s.collect { it[3] },
              s.collect { it[4] ? it[4][0].name : '' },
              s.collect { it[4] }.flatten().unique(),    // shared controls staged once
              s.collect { it[5] }.flatten().unique() ]
        },
        is_narrow_peak
    )
    ch_versions = ch_versions.mix(DIFFBIND.out.versions.first())

    //
    // bdgdiff: [ meta, t1, c1, xls1, t2, c2, xls2 ]  (1 = reference sample)
    //
    MACS3_BDGDIFF (
        ch_contrasts.bdgdiff.map { cmeta, num, den ->
            [ cmeta + [method: 'bdgdiff'], den[0][6], den[0][7], den[0][8], num[0][6], num[0][7], num[0][8] ]
        }
    )
    ch_versions = ch_versions.mix(MACS3_BDGDIFF.out.versions.first())

    //
    // Homer analysis on differentially bound regions
    //

    ch_db_bg = DIFFBIND.out.background.map { m, b -> [ m.id, b.countLines() >= 200 ? b : [] ] }

    ch_db_targets = DIFFBIND.out.gained.map { m, b -> [ m.id, m + [ method: 'diffbind', direction: 'up'   ], b ] }
        .mix( DIFFBIND.out.lost .map { m, b -> [ m.id, m + [ method: 'diffbind', direction: 'down' ], b ] } )
        .combine( ch_db_bg, by: 0 )
        .map { id, m, b, bg -> [ m, b, bg ] }

    ch_summits_by_contrast = ch_contrasts.bdgdiff.map { cmeta, num, den ->
        [ cmeta.id, den[0][9], num[0][9] ]    // [ id, reference summits, compared summits ]
    }

    // center MACS3_BDGDIFF outputs on summits
    ch_bdg_regions = MACS3_BDGDIFF.out.cond1 .map { m, f -> [ m.id, m + [ direction: 'down'   ], f ] }
        .mix( MACS3_BDGDIFF.out.cond2  .map { m, f -> [ m.id, m + [ direction: 'up'     ], f ] },
            MACS3_BDGDIFF.out.common .map { m, f -> [ m.id, m + [ direction: 'common' ], f ] } )
        .combine( ch_summits_by_contrast, by: 0 )      // adds s_ref, s_cmp
        .map { id, m, f, s_ref, s_cmp ->
            [ m, f, m.direction == 'up' ? s_cmp : s_ref ]   // common uses the reference sample's summits
        }
        .filter { m, f, s -> m.direction == 'common' || f.size() > 0 }   // skip empty target sets

    if (is_narrow_peak) {
        CENTER_ON_SUMMITS ( ch_bdg_regions )
        ch_versions = ch_versions.mix(CENTER_ON_SUMMITS.out.versions.first())
    }

    // narrow: summit-centered regions; broad: raw bdgdiff regions (drop the summits element)
    ch_bdg_final = is_narrow_peak
        ? CENTER_ON_SUMMITS.out.bed
        : ch_bdg_regions.map { m, f, s -> [ m, f ] }

    ch_bdg_bg = ch_bdg_final
        .filter { m, b -> m.direction == 'common' }
        .map    { m, b -> [ m.id, b.countLines() >= 200 ? b : [] ] }

    ch_bdg_targets = ch_bdg_final
        .filter { m, b -> m.direction != 'common' }
        .map    { m, b -> [ m.id, m, b ] }
        .combine( ch_bdg_bg, by: 0 )
        .map    { id, m, b, bg -> [ m, b, bg ] }

    ch_motif_in = ch_db_targets
        .mix(ch_bdg_targets)
        .map { m, b, bg -> [ m, b, (bg && bg.countLines() >= 2 * b.countLines()) ? bg : [] ] } // ensure background has at least twice as many lines as target, otherwise default to empty background
        .filter { m, b, bg -> b.countLines() >= 50 }

    HOMER_FINDMOTIFS (
        ch_motif_in,
        ch_fasta
    )

    HOMER_ANNOTATEPEAKS (
        ch_motif_in.map { m, b, bg -> [ m, b ] },     // background isn't relevant here
        ch_fasta,
        ch_gtf
    )
    ch_versions = ch_versions.mix(HOMER_FINDMOTIFS.out.versions.first(), HOMER_ANNOTATEPEAKS.out.versions.first())

    emit:
    diffbind_sheet   = DIFFBIND.out.samplesheet
    diffbind_results = DIFFBIND.out.results
    diffbind_rds     = DIFFBIND.out.rds
    bdgdiff_cond1    = MACS3_BDGDIFF.out.cond1    // higher in reference group
    bdgdiff_cond2    = MACS3_BDGDIFF.out.cond2    // higher in compared group
    bdgdiff_common   = MACS3_BDGDIFF.out.common
    versions         = ch_versions
}
