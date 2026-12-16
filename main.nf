#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
================================================================================
 KG Vejle — PacBio LRS   DNA (somatic T/N WGS) + RNA (Kinnex Iso-Seq)
 Unified, case-centric pipeline.
--------------------------------------------------------------------------------
 Samplesheet (tab-sep, >=6 cols; header optional):
   caseID  DNAnormalSampleID  DNAtumorSampleID  RNAtumorSampleID  gender  pcgrCode

   --skipRNA disables the RNA arm globally regardless of the samplesheet.

================================================================================
*/

date  = new Date().format('yyMMdd')
date2 = new Date().format('yyMMdd HH:mm:ss')
user  = "$USER"
runID = "${date}.${user}"
 
// -------------------------- naming (single source) ---------------------------
//def samplePrefix = { npn, sampletype -> "${npn}.${sampletype}.${params.genomeVersion}.${params.readSet}" }

def pcgrTag = { pcgr ->
    def code = pcgr?.toString()?.trim()
    (code && !(code.toLowerCase() in ['', 'na', '-', '.', 'null'])) ? ".pcgr_${code}" : ''
}

def samplePrefix = { npn, sampletype, pcgr = null ->
    def tag = (sampletype in ['tumor', 'rna']) ? pcgrTag(pcgr) : ''
    "${npn}.${sampletype}${tag}.${params.genomeVersion}.${params.readSet}"
}

def tnPrefix = { id, pcgr = null ->
    "${id}${pcgrTag(pcgr)}.${params.genomeVersion}.${params.readSet}"
}
// 
def isMissing = { v -> (v == null) || (v.toString().trim().toLowerCase() in ['', 'na', '-', '.', 'null']) }

// Wakhan second pass (params.cnaWakhanPass2): purity/ploidy ranges from the cna_fit box, padded by
// params.cnaWakhanPass2PurityPad (absolute) and params.cnaWakhanPass2PloidyPad (fraction). null = no pass 2:
// no box (fit not confident), or a pass-1 Wakhan solution already sits at the chosen fit (cell purity within
// 0.10 and ploidy within 10 %, the cna_consensus 2.0.7 match limits), so cna_consensus can compare against it.
def wakhanPass2Ranges(fitJson, ranksTsv) {
    def f = new groovy.json.JsonSlurper().parse(fitJson.toFile())
    def b = f?.box
    if (!b || b.min_purity == null || b.max_purity == null || b.min_ploidy == null || b.max_ploidy == null) return null
    def c = f?.chosen
    if (c?.purity != null && c?.ploidy != null && ranksTsv) {
        def lines = ranksTsv.toFile().readLines().findAll { ln -> ln.trim() }
        def h  = lines ? (lines[0].split('\t') as List) : []
        def ip = h.indexOf('cell_purity')
        def iy = h.indexOf('ploidy')
        if (ip >= 0 && iy >= 0) {
            def atFit = lines.drop(1).any { l ->
                def x = l.split('\t')
                (x.size() > Math.max(ip, iy)) && x[ip].isNumber() && x[iy].isNumber() &&
                    Math.abs((x[ip] as double) - (c.purity as double)) <= 0.10 &&
                    Math.abs((x[iy] as double) / (c.ploidy as double) - 1.0d) <= 0.10
            }
            if (atFit) return null
        }
    }
    def pp = params.cnaWakhanPass2PurityPad as double
    def yp = params.cnaWakhanPass2PloidyPad as double
    def pLo = Math.max(0.05d, (b.min_purity as double) - pp)
    def pHi = Math.min(1.0d,  (b.max_purity as double) + pp)
    def yLo = Math.max(1.0d,  (b.min_ploidy as double) * (1.0d - yp))
    def yHi = (b.max_ploidy as double) * (1.0d + yp)
    return [String.format(Locale.US, '%.2f-%.2f', pLo, pHi), String.format(Locale.US, '%.2f-%.2f', yLo, yHi)]
}


/*
Deprecated - for now... 
def samplePrefix = { npn, sampletype, pcgr = null ->
    def code    = pcgr?.toString()?.trim()
    def useCode = code && !(code.toLowerCase() in ['', 'na', '-', '.', 'null'])
    def tag     = (sampletype in ['tumor', 'rna'] && useCode) ? ".pcgr_${code}" : ''
    "${npn}.${sampletype}${tag}.${params.genomeVersion}.${params.readSet}"
}

def tnPrefix     = { id  -> "${id}.${params.genomeVersion}.${params.readSet}" }

def rnaPrefix    = { id, npn            -> "${npn}.${params.genomeVersion}.rna" }

def isMissing = { v -> (v == null) || (v.toString().trim().toLowerCase() in ['', 'na', '-', '.', 'null']) }
*/

/* =============================================================================
 *  RAW INPUT GLOBS 
 * ========================================================================== */

// ---- DNA ubams: <archive>/**/<npn>...hifi_reads[.allReads].bam ----
def dnaInputBam
if (params.inputDNA) {
    dnaInputBam = params.allReads ? "${params.inputDNA}/*.bam" : "${params.inputDNA}/*.hifi_reads.*.bam"
} else {
    dnaInputBam = params.allReads ? "${params.dataArchive}/**/*.bam" : "${params.dataArchive}/**/*.hifi_reads.*.bam"
}

// ---- RNA demux ubams: <archive>/<run>/rna_demultiplex/<npn>.*.lima.*.SMfixed.bam ----
def rnaInputBam = params.inputRNA ? "${params.inputRNA}/**/*.lima.*.bam"
                                  : "${params.dataArchiveRNA}/**/*.lima.*.bam"


/* =============================================================================
 *  UBAM CHANNELS 
 * ========================================================================== */

Channel.fromPath(dnaInputBam, followLinks: true)
    | map { bam ->
        def base = bam.baseName
        def (samplenameFull, pacbioID, readset, barcode) = base.tokenize('.')
        def (samplename, material, testlist, gender)      = samplenameFull.tokenize('_')
        def meta = [ npn: samplename, material: material, testlist: testlist, gender: gender, pacbioID: pacbioID ]
        tuple(meta.npn, bam)
    }
    | groupTuple(sort: true)
    | set { dnaUbam_ch }

Channel.fromPath(rnaInputBam, followLinks: true)
    | map { bam -> tuple(bam.baseName, bam) }
    | map { id, bam ->
        // e.g. 113125099265.m84328_..._s4.hifi_reads.lima.IsoSeqX_bc02_5p.SMfixed
        def npn = id.tokenize('.')[0]
        tuple(npn, bam)
    }
    | groupTuple(sort: true)
    | set { rnaUbam_ch }


/* =============================================================================
 *  SAMPLESHEET  
 * ========================================================================== */

if (!params.samplesheet) { exit 1, "ERROR: --samplesheet is required (caseID, DNAnormal, DNAtumor, RNAtumor, gender, pcgr)" }

Channel.fromPath(params.samplesheet)
    | splitCsv(sep: '\t')
    | filter { row -> row && row[0] && !row[0].toString().startsWith('#') && row[0].toString().toLowerCase() != 'caseid' }
    | map { row ->
        def (caseID, npnNormal, npnTumor, npnRNA, gender, pcgr) = row
        def hasRNA = !params.skipRNA && !isMissing(npnRNA)
        def meta = [
            id:        caseID,
            npnNormal: npnNormal,
            npnTumor:  npnTumor,
            npnRNA:    hasRNA ? npnRNA.toString().trim() : null,
            gender:    gender,
            pcgr:      pcgr,
            hasRNA:    hasRNA
        ]
        // attach canonical prefixes once
        meta + [
            prefixNormal: samplePrefix(meta.npnNormal, 'normal'),
            prefixTumor:  samplePrefix(meta.npnTumor,  'tumor',meta.pcgr),
            prefixRNA:    hasRNA ? samplePrefix(meta.npnRNA, 'rna',meta.pcgr) : null,
            prefixTN:     tnPrefix(meta.id,meta.pcgr)
        ]
    }
    | set { cases_ch }


cases_ch | map { meta -> [meta.npnNormal, meta] } | set { ss_normal_ch }
cases_ch | map { meta -> [meta.npnTumor,  meta] } | set { ss_tumor_ch  }

// DNA per-sample channel (normal + tumor rows), joined to ubams
ss_normal_ch.join(dnaUbam_ch)
    | map { npn, meta, bams -> [ meta + [sampletype: 'normal', npn: npn, prefix: samplePrefix(meta.npnNormal, 'normal')], bams ] }
    | set { normal_ch }

ss_tumor_ch.join(dnaUbam_ch)
    | map { npn, meta, bams -> [ meta + [sampletype: 'tumor', npn: npn, prefix: samplePrefix(meta.npnTumor, 'tumor',meta.pcgr)], bams ] }
    | set { tumor_ch }

normal_ch.concat(tumor_ch)
    | set { per_sample_ch }

// RNA per-case channel (only hasRNA cases; empty when --skipRNA)
cases_ch
    | filter { meta -> meta.hasRNA }
    | map    { meta -> [meta.npnRNA, meta] }
    | set    { ss_rna_ch }

ss_rna_ch.join(rnaUbam_ch)
    | map { npn, meta, bams -> [ meta + [sampletype: 'rnaTumor', npn: npn, prefix: samplePrefix(meta.npnRNA, 'rna',meta.pcgr)], bams ] }
    | set { rna_ch }


/* =============================================================================
 *  MODULE IMPORTS  
 * ========================================================================== */
include {
    create_fofn;
    inputFiles_symlinks_ubam;
    pbmm2_align_mergedData;
    mosdepthROI;
    multiQC;
    cramino;
    deepvariant; 
    sawFish2; 
    svdb_SawFish;
    hiPhase;
    pbCPGtools;
    methBat;
    methBatNEW_pileup;
    methBatNEW_profile_single;
    deepSomatic; 
    deepSomatic_edits;
    severus;
    severus_edits;
    cobalt;
    amber;
    purple;
    purple as purple_pass2;
    purple as purple_shadow;
    purple_promote;
    cna_fit;
    owl_msi;
    //chord_hrd;
    hrd_scores;
    scarhrd_purple;
    //scarhrd_wakhan;
    scarhrd_wakhan_bed;
    pcgr_v212_deepSomatic;
    tmb_vep;
    tmb_calc;
    collect_clinical_summary;
    purple_genome_view;
    wakhan;
    wakhan_pass2;
    wakhan_tumorboard;
    alignmentLinks_tumorboard;
    cna_consensus;
    cna_consensus as cna_consensus_shadow;
    somatic_circos;
    methclass;
} from './modules/dnaModules.nf'


include {
    inputFiles_symlinks_ubamRNA;
    merge_ubams;
    isoseq_refine_cluster;
    pbmm2_align_clusteredFLNC;
    pbmm2_align_refinedFLNC;
    isoseq_collapse;
    pigeon_classify;
    sqanti3_QC;
    pbfusion;
    fusion_annotate;
    isocallProfile;
    isocallCall;
    oarFish;
    whatshap_haplotag;
    publish_rna_refined_bam;
    collect_clinical_summaryRNA;
    ase_readcounter;
    expression_outlier;
    splicing_isoformswitch;
    lrs_splice;             
    lrs_splice_report;
    lrs_splice_reads;
} from './modules/rnaModules.nf'


// TO DO:
include {
    methylation_expression;
    fusion_sv_concordance;
} from './modules/integrationModules_v1.nf'


/* =============================================================================
 *  DNA SUBWORKFLOWS
 * ========================================================================== */

workflow DNA_PREPROCESS {
    take: per_sample_ch
    main:
        inputFiles_symlinks_ubam(per_sample_ch)
        create_fofn(per_sample_ch)
        pbmm2_align_mergedData(create_fofn.out)

        pbmm2_align_mergedData.out.bam
            | map { meta, bam, bai -> tuple(meta, [bam, bai]) }
            | set { aligned_ch }

        pbmm2_align_mergedData.out.bam
            | map { meta, bam, bai -> [meta.id, meta, bam, bai] }
            | groupTuple(by: 0)
            | map { id, metas, bams, bais ->
                def n = metas.findIndexOf { it.sampletype == 'normal' }
                def t = metas.findIndexOf { it.sampletype == 'tumor'  }
                def meta = [
                    id: id,
                    npnNormal: metas[n].npn,
                    npnTumor:  metas[t].npn,
                    gender:    metas[n].gender,
                    pcgr:      metas[n].pcgr,
                    npnRNA:    metas[n].npnRNA,      // carried through for RNA integration
                    hasRNA:    metas[n].hasRNA
                ]
                meta = meta + [
                    prefixNormal: samplePrefix(meta.npnNormal, 'normal'),
                    prefixTumor:  samplePrefix(meta.npnTumor,  'tumor',meta.pcgr),
                ]
                def data = [ bamNormal: bams[n], baiNormal: bais[n], bamTumor: bams[t], baiTumor: bais[t] ]
                tuple(meta, data)
            }
            | set { tn_aligned_ch }
    emit:
        aligned              = pbmm2_align_mergedData.out.bam
        aligned_per_sample   = aligned_ch
        aligned_tn_paired    = tn_aligned_ch
}

workflow DNA_PREPHASE {
    take: tn_aligned_ch
    main:
        deepvariant(tn_aligned_ch)
        sawFish2(tn_aligned_ch)

        deepvariant.out.dv_vcf | map { meta, vcf, idx -> tuple(meta, [vcf, idx]) } | set { dv_vcf_ch }
        sawFish2.out.sv_vcf    | map { meta, vcf, idx -> tuple(meta, [vcf, idx]) } | set { sawfish_vcf_ch }

        tn_aligned_ch.join(dv_vcf_ch).join(sawfish_vcf_ch) | set { hiphase_input_ch }
    emit:
        dv_vcf                   = dv_vcf_ch
        dv_gvcf                  = deepvariant.out.dv_gvcf
        sawfish_vcf              = sawfish_vcf_ch
        hiphaseInput             = hiphase_input_ch
        sawfish_supporting_reads = sawFish2.out.sv_supporting_reads
}

workflow DNA_PHASE {
    take:
        hiphase_input_ch
        sawfish_supporting_reads
    main:
        hiPhase(hiphase_input_ch)

        hiPhase.out.hiphase_bam_normal
            .join(hiPhase.out.hiphase_bam_tumor)
            .join(hiPhase.out.hiphase_dv_vcf)
            .join(hiPhase.out.hiphase_sv_vcf)
            .join(sawfish_supporting_reads)
            | map { meta, bamN, baiN, bamT, baiT, dv_vcf, dv_idx, sv_vcf, sv_idx, sv_jsonReads ->
                tuple(
                    meta + [
                        prefixNormal: samplePrefix(meta.npnNormal, 'normal'),
                        prefixTumor:  samplePrefix(meta.npnTumor,  'tumor',meta.pcgr),
                        prefixTN:     tnPrefix(meta.id,meta.pcgr)
                    ],
                    [
                        bamNormal: bamN, baiNormal: baiN,
                        bamTumor:  bamT, baiTumor:  baiT,
                        dv_vcf:    dv_vcf, dv_idx: dv_idx,
                        sawfish_vcf: sv_vcf, sawfish_idx: sv_idx,
                        sawfish_reads: sv_jsonReads
                    ]
                )
            }
            | set { phasedAll_ch }

         hiPhase.out.hiphase_bam_normal
         |mix(hiPhase.out.hiphase_bam_tumor)
         | map { meta, bam, bai -> [meta, bam.name, bai.name] }
         | set { align_links_ch }

    alignmentLinks_tumorboard(align_links_ch)

    emit:
        phasedAll = phasedAll_ch
}

workflow DNA_SOMATIC {
    take: phasedAll
    main:
        // per-sample fan-out (normal + tumor) from the paired map
        phasedAll
            | flatMap { meta, data ->
                [
                    [ meta + [sampletype: 'normal', npn: meta.npnNormal, prefix: samplePrefix(meta.npnNormal, 'normal')],
                      [bam: data.bamNormal, bai: data.baiNormal, dv_vcf: data.dv_vcf, dv_idx: data.dv_idx] ],
                    [ meta + [sampletype: 'tumor',  npn: meta.npnTumor,  prefix: samplePrefix(meta.npnTumor,  'tumor',meta.pcgr)],
                      [bam: data.bamTumor,  bai: data.baiTumor,  dv_vcf: data.dv_vcf, dv_idx: data.dv_idx] ]
                ]
            }
            | set { phasedPerSample }

        svdb_SawFish(phasedAll)
        pbCPGtools(phasedPerSample)
        methBat(pbCPGtools.out)

        methBatNEW_pileup(phasedPerSample)
        methBatNEW_profile_single(methBatNEW_pileup.out.met5mC)

        // methylation tumor-type classification (TEST PHASE): tumor 5mC pileup only, case meta from phasedAll (prefixTN, pcgr)
        methclass_json_ch = Channel.empty()
        if (!params.skipMethclass) {
            methBatNEW_pileup.out.met5mC
                | filter { meta, bed, tbi -> meta.sampletype == 'tumor' }
                | map    { meta, bed, tbi -> [meta.id, bed] }
                | join( phasedAll | map { meta, data -> [meta.id, meta] } )
                | map    { id, bed, meta -> tuple(meta, [met5mC: bed]) }
                | set { methclass_input_ch }

            methclass(methclass_input_ch)
            methclass_json_ch = methclass.out.json
        }

        // per-case T/N combined bedMethyl (for INTEGRATION methylation x expression)
        pbCPGtools.out
            | map { meta, files ->
                def fl  = (files instanceof List) ? files : [files]
                def bed = fl.find { it.name.contains('combined.bed') }
                [meta.id, meta.sampletype, bed]
            }
            | filter { it[2] != null }
            | groupTuple(by: 0)
            | map { id, sts, beds -> [id, beds[sts.indexOf('normal')], beds[sts.indexOf('tumor')]] }
            | set { methyl_bed_by_case }
        cramino(phasedPerSample)
        mosdepthROI(phasedPerSample)

        deepSomatic(phasedAll)
        deepSomatic_edits(deepSomatic.out.vcf)
        owl_msi(phasedPerSample)
        cobalt(phasedAll)
        amber(phasedAll)
        severus(phasedAll)
        severus_edits(severus.out.vcf)

        amber.out.amberDir.join(cobalt.out).join(severus_edits.out.vcf).join(deepSomatic_edits.out.vcf)
            | set { purple_pass_input }

        phasedAll.join(severus_edits.out.vcf)
            | map { meta, data, severusVCF -> tuple(meta, data + [severusVCF: severusVCF]) }
            | set { phasedAll_with_severusVCF }



        wakhan(phasedAll_with_severusVCF)

        // ---------------- PURPLE + cna_consensus 2.0 fitter ----------------
        // PURPLE pass 1 -> cna_fit (purity/ploidy fit + box). With params.cnaSecondPass (default false, test
        // phase) PURPLE is rerun inside the box when its pass-1 fit lies outside it (purple_pass2), otherwise
        // pass 1 is promoted; every PURPLE consumer below reads the purple_final_* channels.
        purple(purple_pass_input | map { it + ['', params.cnaSecondPass ? 'pass1' : 'final'] })

        purple.out.purpleDir                    | map { meta, dir -> [meta.id, meta, dir] }
            | join( deepSomatic_edits.out.vcf   | map { meta, vcf -> [meta.id, vcf] } )
            | join( methBat.out.for_yaml_summary | filter { meta, j -> meta.sampletype == 'tumor' } | map { meta, j -> [meta.id, j] } )
            | join( phasedAll                   | map { meta, data -> [meta.id, data.bamTumor] } )
            | map { id, meta, dir, vcf, metT, bamT ->
                tuple(meta, [purpleDir: dir, vcf: vcf, metTumor: metT, bamTumor: bamT]) }
            | set { cna_fit_input_ch }
        cna_fit(cna_fit_input_ch)

        if (params.cnaSecondPass) {
            cna_fit.out.purple_args                 | map { meta, f -> [meta.id, f.text.trim()] }
                | join( purple_pass_input           | map { meta, amb, cob, sv, sm -> [meta.id, meta, amb, cob, sv, sm] } )
                | branch {
                    pass2: it[1] && it[1] != 'NONE'
                    keep:  true
                }
                | set { purple_route }

            purple_pass2(purple_route.pass2 | map { id, args, meta, amb, cob, sv, sm -> tuple(meta, amb, cob, sv, sm, args, 'final') })

            purple_route.keep                       | map { it -> [it[0]] }
                | join( purple.out.for_promote      | map { meta, dir, fp -> [meta.id, meta, dir, fp] } )
                | map { id, meta, dir, fp -> tuple(meta, dir, fp) }
                | set { purple_promote_input }
            purple_promote(purple_promote_input)

            purple_final_dir  = purple_pass2.out.purpleDir.mix(purple_promote.out.purpleDir)
            purple_final_hrd  = purple_pass2.out.purple_pass_for_hrd.mix(purple_promote.out.purple_pass_for_hrd)
            purple_final_pcgr = purple_pass2.out.cna_for_pcgr.mix(purple_promote.out.cna_for_pcgr)
            purple_final_yaml = purple_pass2.out.for_yaml_summary.mix(purple_promote.out.for_yaml_summary)
            purple_pass_no    = purple_pass2.out.purpleDir.map { meta, d -> [meta.id, 2] }
                                    .mix(purple_promote.out.purpleDir.map { meta, d -> [meta.id, 1] })
        } else {
            purple_final_dir  = purple.out.purpleDir
            purple_final_hrd  = purple.out.purple_pass_for_hrd
            purple_final_pcgr = purple.out.cna_for_pcgr
            purple_final_yaml = purple.out.for_yaml_summary
            purple_pass_no    = purple.out.purpleDir.map { meta, d -> [meta.id, 1] }

            // Shadow second pass (test phase, params.cnaShadowPass): when cna_fit does not accept PURPLE's
            // pass-1 fit, PURPLE is still rerun inside the box, but only for comparison. Its outputs go to
            // hmftools/purple_shadow_pass2/ and cnaConsensus/shadow_pass2/; no report, summary or tumorboard
            // file reads them (every consumer stays on the purple_final_* channels = pass 1).
            if (params.cnaShadowPass) {
                cna_fit.out.purple_args             | map { meta, f -> [meta.id, f.text.trim()] }
                    | filter { id, args -> args && args != 'NONE' }
                    | join( purple_pass_input       | map { meta, amb, cob, sv, sm -> [meta.id, meta, amb, cob, sv, sm] } )
                    | map { id, args, meta, amb, cob, sv, sm -> tuple(meta, amb, cob, sv, sm, args, 'shadow') }
                    | set { purple_shadow_input }
                purple_shadow(purple_shadow_input)
            }
        }

        // Wakhan second pass inside the cna_fit box (params.cnaWakhanPass2, cna_consensus >= 2.0.7): gives
        // cna_consensus a Wakhan solution at the chosen fit for its agreement columns when pass 1 has none.
        // scarHRD and the summary keep reading pass 1; wakhan_tumorboard uses pass 2 when cna_consensus compared against it.
        if (params.cnaWakhanPass2) {
            cna_fit.out.json                        | map { meta, j -> [meta.id, j] }
                | join( wakhan.out.wakhanTSV        | map { meta, t -> [meta.id, t] } )
                | map { id, j, tsv -> [id, wakhanPass2Ranges(j, tsv)] }
                | filter { _id, r -> r != null }
                | join( phasedAll_with_severusVCF   | map { meta, data -> [meta.id, meta, data] } )
                | map { _id, r, meta, data -> tuple(meta, data, r[0], r[1]) }
                | set { wakhan_pass2_input }
            wakhan_pass2(wakhan_pass2_input)
            wakhan_pass2_dir = wakhan_pass2.out.wakhanDir | map { meta, d -> [meta.id, d] }
        } else {
            wakhan_pass2_dir = Channel.empty()
        }

        // HRD
        
        deepSomatic_edits.out.vcf.join(severus_edits.out.vcf)
            | map { meta, dsVCF, svVCF -> tuple(meta, [dsVCF, svVCF]) }
            | set { chord_input }
        //chord_hrd(chord_input)

        deepSomatic_edits.out.vcf.join(severus_edits.out.vcf).join(purple_final_hrd)
            | map { meta, dsVCF, svVCF, purpleCNV -> tuple(meta, [dsVCF, svVCF, purpleCNV]) }
            | set { hrd_input }
        hrd_scores(hrd_input)


        wakhan.out.cnBed
        | map { meta, hp1, hp2 ->
            // <genome_name>_<ploidy>_<purity>_<conf>_copynumbers_segments_HP_1.bed
            def m = (hp1.name =~ /_([\d.]+)_([\d.]+)_([\d.]+)_copynumbers_segments_HP_1\.bed$/)
            return tuple(meta + [wakhanPloidy: m ? m[0][1] : null,
                                 wakhanPurity: m ? m[0][2] : null,
                                 wakhanConf:   m ? m[0][3] : null], hp1, hp2)
        }
        | set { wakhan_bed_for_scarHRD }


        scarhrd_purple(purple_final_hrd)

       // scarhrd_wakhan(wakhan_for_scarHRD)
        
        scarhrd_wakhan_bed(wakhan_bed_for_scarHRD)

        // PCGR
        deepSomatic.out.pcgr_vcf.join(purple_final_pcgr)
            | map { meta, pcgr_vcf, pcgr_idx, cna -> tuple(meta, [pcgr_vcf, pcgr_idx, cna]) }
            | set { pcgr_input }
        pcgr_v212_deepSomatic(pcgr_input)

        // TMB without PCGR, in parallel for comparison (TEST PHASE): same PASS VCF, PCGR's TMB sheet for the diff
        if (params.tmbParallel) {
            tmb_vep(deepSomatic.out.pcgr_vcf)
            tmb_vep.out.vcf
                | map { meta, v -> [meta.id, meta, v] }
                | join( pcgr_v212_deepSomatic.out.for_yaml_summary | map { meta, x -> [meta.id, x] } )
                | map { id, meta, v, x -> tuple(meta, v, x) }
                | tmb_calc
        }

        // ---------------- summary assembly (unchanged logic) ----------------
        cramino.out.for_yaml_summary
            | map { meta, txt -> [meta.id, meta.sampletype, txt] } | groupTuple(by: 0)
            | map { id, st, txts -> [id, txts[st.indexOf('normal')], txts[st.indexOf('tumor')]] }
            | set { cramino_for_yaml_ch }

        owl_msi.out.for_yaml_summary
            | map { meta, txt -> [meta.id, meta.sampletype, txt] } | groupTuple(by: 0)
            | map { id, st, txts -> [id, txts[st.indexOf('normal')], txts[st.indexOf('tumor')]] }
            | set { owl_for_yaml_ch }

        methBat.out.for_yaml_summary
            | map { meta, j -> [meta.id, meta.sampletype, j] } | groupTuple(by: 0)
            | map { id, st, js -> [id, js[st.indexOf('normal')], js[st.indexOf('tumor')]] }
            | set { methbat_for_yaml_ch }


        purple_final_dir                        | map { meta, dir  -> [meta.id, meta, dir] }
            | join( wakhan.out.wakhanDir        | map { meta, dir  -> [meta.id, dir] } )
            | join( deepSomatic_edits.out.vcf   | map { meta, vcf  -> [meta.id, vcf] } )
            | join( methbat_for_yaml_ch )                                   // (id, normalJson, tumorJson)
            | join( phasedAll                   | map { meta, data -> [meta.id, data.bamTumor] } )
            | join( cna_fit.out.json            | map { meta, j    -> [meta.id, j] } )
            | join( purple_pass_no )
            | join( cna_fit.out.phased          | map { meta, t    -> [meta.id, t] }, remainder: true )
            | filter { it[1] != null }                                       // remainder: no fit phased cache -> null
            | join( wakhan_pass2_dir, remainder: true )                      // no Wakhan pass 2 -> null
            | filter { row -> row[1] != null }
            | map { id, meta, purpleDir, wakhanDir, vcf, metN, metT, bamT, fitJson, passNo, phasedTsv, wakhan2Dir ->
                tuple(meta, [
                    purpleDir:  purpleDir,
                    wakhanDir:  wakhanDir,
                    vcf:        vcf,
                    metNormal:  metN,
                    metTumor:   metT,
                    bamTumor:   bamT,
                    fitJson:    fitJson,
                    purplePass: passNo,
                    phasedTsv:  phasedTsv,
                    wakhanPass2Dir: wakhan2Dir
                ])
            }
            | set { cna_consensus_input_ch }

        cna_consensus(cna_consensus_input_ch)

        // Tumorboard Wakhan VCF (bgzip + tabix -> varSeqImport) and CN plot, from the Wakhan solution cna_consensus
        // compared against (pass 1 or pass 2); pass-1 rank 1 when there is none.
        cna_consensus.out.json                  | map { meta, j -> [meta.id, meta, j] }
            | join( wakhan.out.wakhanDir        | map { meta, dir -> [meta.id, dir] } )
            | join( wakhan_pass2_dir, remainder: true )                      // no Wakhan pass 2 -> null
            | filter { row -> row[1] != null }
            | map { id, meta, j, dir, dir2 -> tuple(meta, [cnaJson: j, wakhanDir: dir, wakhanPass2Dir: dir2]) }
            | set { wakhan_tumorboard_input_ch }
        wakhan_tumorboard(wakhan_tumorboard_input_ch)

        // shadow cna_consensus on the shadow PURPLE pass 2 (same inputs, PURPLE folder swapped, --purple-pass 2)
        if (!params.cnaSecondPass && params.cnaShadowPass) {
            cna_consensus_input_ch                  | map { meta, d -> [meta.id, meta, d] }
                | join( purple_shadow.out.purpleDir | map { meta, dir -> [meta.id, dir] } )
                | map { id, meta, d, dir -> tuple(meta + [cnaShadow: true], d + [purpleDir: dir, purplePass: 2]) }
                | set { cna_shadow_input_ch }
            cna_consensus_shadow(cna_shadow_input_ch)
        }

        // somatic genome overview circos (TEST PHASE): interactive HTML (+ PNG/SVG) per case
        if (!params.skipSomaticCircos) {
            cna_consensus.out.json                  | map { meta, j -> [meta.id, meta, j] }
                | join( cna_consensus.out.tables    | map { meta, seg, genes -> [meta.id, seg, genes] } )
                | join( purple_final_dir            | map { meta, dir -> [meta.id, dir] } )
                | join( wakhan.out.wakhanDir        | map { meta, dir -> [meta.id, dir] } )
                | join( amber.out.for_yaml_summary  | map { meta, qc, baf -> [meta.id, baf] } )
                | join( deepSomatic_edits.out.vcf   | map { meta, vcf -> [meta.id, vcf] } )
                | join( severus_edits.out.vcf       | map { meta, vcf -> [meta.id, vcf] } )
                | join( wakhan_pass2_dir, remainder: true )
                | filter { row -> row[1] != null }
                | map { id, meta, cnaJson, seg, genes, purpleDir, wakhanDir, amberBAF, vcf, svVcf, wakhan2Dir ->
                    tuple(meta, [
                        cnaJson:     cnaJson,
                        cnaSegments: seg,
                        cnaGenes:    genes,
                        purpleDir:   purpleDir,
                        wakhanDir:   wakhanDir,
                        amberBAF:    amberBAF,
                        vcf:         vcf,
                        svVcf:       svVcf,
                        wakhanPass2Dir: wakhan2Dir
                    ])
                }
                | set { somatic_circos_input_ch }

            somatic_circos(somatic_circos_input_ch)
        }


        amber.out.for_yaml_summary
            | map { meta, amberQC, amberBAF -> [meta.id, meta, amberQC, amberBAF] }
            | join( purple_final_yaml           | map { meta, pur, dr, cnv -> [meta.id, pur, dr, cnv] } )
            | join( scarhrd_purple.out.for_yaml_summary | map { meta, f -> [meta.id, f] } )
           // | join( scarhrd_wakhan.out.for_yaml_summary | map { meta, f -> [meta.id, f] } )
            | join( scarhrd_wakhan_bed.out.for_yaml_summary | map { meta, txt, json -> [meta.id, txt, json] } )
            | join( pcgr_v212_deepSomatic.out.for_yaml_summary | map { meta, f -> [meta.id, f] } )
            | join( wakhan.out.wakhanTSV | map { meta, f -> [meta.id, f] } )
            | join( methbat_for_yaml_ch )
            | join( owl_for_yaml_ch )
            | join( cramino_for_yaml_ch )
            | map { id, meta, amberQC, amberBAF, pur, driver, cnv, scar_purple,scarhrd_wakhan_txt,scarhrd_wakhan_json, pcgr, wak, mb_n, mb_t, owl_n, owl_t, cr_n, cr_t ->
                tuple(meta, [
                    amberQC: amberQC,
                    amberBAF: amberBAF,
                    purple_purity: pur,
                    purple_driver: driver,
                    purple_cnv: cnv,
                    scarhrd: scar_purple,
                    scarhrd_wakhan_txt:scarhrd_wakhan_txt,scarhrd_wakhan_json:scarhrd_wakhan_json,
                    pcgr: pcgr,
                    wakhan: wak,
                    methbat_n: mb_n,
                    methbat_t: mb_t,
                    owl_n: owl_n,
                    owl_t: owl_t,
                    cramino_n: cr_n,
                    cramino_t: cr_t
                ])
            }
            | set { for_summary_final_ch }


        purple_genome_view(for_summary_final_ch)

        for_summary_final_ch
            .join(purple_genome_view.out.png)
            .join(hrd_scores.out.hrdetect_json)
            .join(hrd_scores.out.chord_json)
            .join(hrd_scores.out.snv2020_json)
            .join(hrd_scores.out.snv2015_json)
            .join(hrd_scores.out.indel_json)
            .join(hrd_scores.out.dbs_json)
            | map { meta, data, cnv_plot, hrdetect, chord, snv2020,snv2015,indel,dbs->
                tuple(meta, data + [cnv_plot: cnv_plot, hrdetectJson: hrdetect, chordJson: chord,snv2020Json:snv2020,snv2015Json:snv2015,indelJson:indel,dbsJson:dbs])
            }
            // cna_consensus verdict (purity/ploidy gate) and methclass (section 07 panel B; absent with --skipMethclass)
            | map { meta, data -> [meta.id, meta, data] }
            | join( cna_consensus.out.json  | map { meta, j -> [meta.id, j] } )
            | join( methclass_json_ch       | map { meta, j -> [meta.id, j] }, remainder: true )
            | filter { it[1] != null }
            | map { id, meta, data, cnaJson, mcJson -> tuple(meta, data + [cnaJson: cnaJson, methclassJson: mcJson]) }
            | set { for_summary_final_with_cnv_plot_ch }

        collect_clinical_summary(for_summary_final_with_cnv_plot_ch)





    emit:
        phasedAll        = phasedAll
        somaticVcfPass   = deepSomatic.out.pcgr_vcf     // (meta, PASS vcf, idx) — tumour-only, for RNA ASE
        methylBedByCase  = methyl_bed_by_case           // (caseID, normalBed, tumorBed) — for INTEGRATION
        severusSV        = severus_edits.out.vcf         // (meta, somatic SV vcf) — for fusion x SV
        clinicalSummary  = collect_clinical_summary.out.json
        cnaConsensus     = cna_consensus.out.json            // (meta, json)
}


/* =============================================================================
 *  DNA ARM overall: 
 * ========================================================================== */
workflow DNA_ARM {
    take: per_sample_ch
    main:
        DNA_PREPROCESS(per_sample_ch)
        DNA_PREPHASE(DNA_PREPROCESS.out.aligned_tn_paired)
        DNA_PHASE(DNA_PREPHASE.out.hiphaseInput, DNA_PREPHASE.out.sawfish_supporting_reads)
        DNA_SOMATIC(DNA_PHASE.out.phasedAll)
    emit:
        phasedAll       = DNA_PHASE.out.phasedAll
        somaticVcfPass  = DNA_SOMATIC.out.somaticVcfPass
        methylBedByCase = DNA_SOMATIC.out.methylBedByCase
        severusSV       = DNA_SOMATIC.out.severusSV
}


/* =============================================================================
 *  RNA SUBWORKFLOWS  (Kinnex Iso-Seq)
 * ========================================================================== */

workflow RNA_PREPROCESS {
    take: rna_ch                         
    main:
        rna_ch
            | branch { meta, bams ->
                multi:  (bams instanceof List) && (bams.size() > 1)
                single: true
              }
            | set { rna_branched }

        merge_ubams(rna_branched.multi)

        rna_branched.single
            | map { meta, bams -> tuple(meta, (bams instanceof List) ? bams[0] : bams) }
            | mix(merge_ubams.out)
            | set { ubam_final }         // (meta, singleBam)

        isoseq_refine_cluster(ubam_final)

        pbmm2_align_refinedFLNC(isoseq_refine_cluster.out.isoseq_flnc_refined)
        pbmm2_align_clusteredFLNC(isoseq_refine_cluster.out.isoseq_flnc_clustered)
     
        isocallProfile(pbmm2_align_refinedFLNC.out.bam)


        // ---- base map:  ------------------
        isoseq_refine_cluster.out.isoseq_flnc_refined
            .join(isoseq_refine_cluster.out.isoseq_flnc_clustered)
            .join(isoseq_refine_cluster.out.refine_report_json)
            .join(pbmm2_align_clusteredFLNC.out.bam)
            .join(pbmm2_align_refinedFLNC.out.bam)
            | map { meta, refinedFLNC, refinedFLNCPbi, clusteredFLNC, clusteredFLNCPbi,refine_json, clusteredBam,clusteredBai, refinedBAM,refinedBAI -> 
                    tuple(meta, [
                        refinedFLNC:        refinedFLNC,
                        refinedFLNCPbi:     refinedFLNCPbi,
                        clusteredFLNC:      clusteredFLNC,
                        clusteredFLNCPbi:   clusteredFLNCPbi,
                        refineReportJSON:   refine_json,
                        clusteredBAM:       clusteredBam,
                        clusteredBAI:       clusteredBai,
                        refinedBAM:         refinedBAM, 
                        refinedBAI:         refinedBAI
                         ])
                    }
            | set { isoseq_pbmm2_joined }

        isoseq_collapse(isoseq_pbmm2_joined)
        
        // ---- Extend base map - still as metaMap for data------------------
        isoseq_pbmm2_joined
            .join(isoseq_collapse.out.collapsed_list)
            .join(isoseq_collapse.out.read_stat)
            .map { meta, base, gff, counts, abund,readStat ->
                tuple(meta, base + [
                    collapsedGFF:   gff, 
                    flncCounts:     counts,
                    flncAbundance:  abund,
                    readStat:       readStat
                ])
            }
            .set { preprocess_all_joined }
   
    emit:
        preprocessFullOutput = preprocess_all_joined
        isoseqForSummary     = isoseq_refine_cluster.out.refine_report_json
        readStat             = isoseq_collapse.out.read_stat
        refinedAlignedBam    = pbmm2_align_refinedFLNC.out.bam
        

}

workflow RNA_TRANSCRIPTOME {
    take: preprocessFullOutput
    main:
        pigeon_classify(preprocessFullOutput)
        //sqanti3_QC(preprocessFullOutput)
        //oarFish(preprocessFullOutput)

    emit:
        classification      = pigeon_classify.out.classification_unfiltered
        classification_lite = pigeon_classify.out.classification   // filtered_lite classification
        sortedGFF           = pigeon_classify.out.sortedGFF        // for ISA importGTF (splicing)
        pigeon              = pigeon_classify.out.pigeon
        //sqanti3             = sqanti3_QC.out.sqanti3QC
        pigeonForSummary    = pigeon_classify.out.pigeon_reports_json
}

workflow RNA_FUSION {
    take: preprocessFullOutput
    main:
        pbfusion(preprocessFullOutput)

        // fusion annotation -- TEST PHASE: annotates every pbfusion call
        // (panel membership is a tag, not a filter); nothing reads the JSON yet
        fusionAnnot = Channel.empty()
        if (!params.skipFusionAnnotate) {
            fusion_annotate(
                pbfusion.out.bedpe,
                file(params.fusionAnnotation, checkIfExists: true),
                file(params.fusionDomains,    checkIfExists: true),
                file(params.fusionGeneList,  checkIfExists: true)
            )
            fusionAnnot = fusion_annotate.out.json
        }
    emit:
        fusion           = pbfusion.out.fusion
        fusionForSummary = pbfusion.out.inhouse_fusion
        fusionAnnot      = fusionAnnot      // (meta, *.fusion_annot.json)
}
workflow RNA_SPLICING {
    take:
        rna_bam            // (meta, bam, bai)   haplotagged if available
        somatic_by_case    // (caseID, vcf)      DeepSomatic PASS; may be empty

    main:
        rna_bam
            | map { meta, bam, bai -> [meta.id, meta, bam, bai] }
            | join(somatic_by_case, remainder: true)     // + sVcf (null if absent)
            | filter { it[1] != null && it[2] != null }  // drop somatic-only rows
            | map { id, meta, bam, bai, sVcf ->
                tuple(meta, [
                    bam:        bam,
                    bai:        bai,
                    somaticVcf: (sVcf ?: [])             // [] -> linking skipped
                ])
            }
            | set { splice_in }

        // optional inputs: a real path, or [] (Nextflow stages nothing). Passed as
        // path inputs, not strings, so -resume reruns when the store is updated.
        def recDb     = params.spliceRecurrenceDb     ? file(params.spliceRecurrenceDb, checkIfExists: true)     : []
        def recExempt = params.spliceRecurrenceExempt ? file(params.spliceRecurrenceExempt, checkIfExists: true) : []
        lrs_splice(splice_in, recDb, recExempt)

        lrs_splice.out.json
            | map { meta, json -> tuple(meta, [json: json]) }
            | set { splice_report_in }

        lrs_splice_report(splice_report_in)

        // read-support figures for the RNA clinical summary: same BAM as lrs_splice
        def reads_json = Channel.empty()
        if (params.spliceReadFigures) {
            splice_in
                | map { meta, data -> [meta.id, meta, data] }
                | join(lrs_splice.out.json | map { meta, json -> [meta.id, json] })
                | map { id, meta, data, json -> tuple(meta, [bam: data.bam, bai: data.bai, json: json]) }
                | lrs_splice_reads
            reads_json = lrs_splice_reads.out.json
        }

    emit:
        events  = lrs_splice.out.events                  // (meta, full TSV)
        panel   = lrs_splice.out.panel                   // (meta, PASS-only TSV)
        json    = lrs_splice.out.json
        section = lrs_splice_report.out.section          // -> clinical_summaryRNA
        html    = lrs_splice_report.out.html
        reads   = reads_json                             // (meta, reads JSON); empty when off
}
/*
workflow RNA_SUMMARY {
    take:
        isoseqForSummary
        pigeonForSummary
        fusionForSummary
    main:
        isoseqForSummary.join(pigeonForSummary).join(fusionForSummary)
            | map { meta, refine_json, pigeonFiltered_json, pigeonRaw_json, fusions ->  
                tuple(meta, [
                    refineReportJSON: refine_json,
                    pigeonFilteredJSON: pigeonFiltered_json,
                    pigeonRawJSON: pigeonRaw_json,
                    fusionInhouse: fusions
                ])
            }
            | set { rna_summary_joined }
        collect_clinical_summaryRNA(rna_summary_joined)


}
*/
workflow RNA_SUMMARY {
    take:
        isoseqForSummary
        pigeonForSummary
        fusionForSummary
        spliceForSummary
        fusionAnnotForSummary   // (meta, *.fusion_annot.json); Channel.empty() when not run
        spliceReadsForSummary   // (meta, *.aberrantSplicing.reads.json); Channel.empty() when not run
    main:
        spliceForSummary
            | map { meta, json, html -> [meta.id, [json: json, html: html]] }
            | set { splice_by_case }
        fusionAnnotForSummary
            | map { meta, json -> [meta.id, json] }
            | set { annot_by_case }
        spliceReadsForSummary
            | map { meta, json -> [meta.id, json] }
            | set { reads_by_case }

        isoseqForSummary.join(pigeonForSummary).join(fusionForSummary)
            | map { meta, refine_json, pigeonFiltered_json, pigeonRaw_json, fusions ->
                [meta.id, meta, refine_json, pigeonFiltered_json, pigeonRaw_json, fusions]
            }
            | join(splice_by_case, remainder: true)
            | filter { it[1] != null }
            | join(annot_by_case, remainder: true)
            | filter { it[1] != null }
            | join(reads_by_case, remainder: true)
            | filter { it[1] != null }
            | map { id, meta, refine_json, pigeonFiltered_json, pigeonRaw_json, fusions, splice, annot, reads ->
                tuple(meta, [
                    refineReportJSON: refine_json,
                    pigeonFilteredJSON: pigeonFiltered_json,
                    pigeonRawJSON: pigeonRaw_json,
                    fusionInhouse: fusions,
                    fusionAnnot:  (annot ?: []),
                    spliceJSON:   (splice ? splice.json : []),
                    spliceReport: (splice ? splice.html.name : null),
                    spliceReads:  (reads ?: [])
                ])
            }
            | set { rna_summary_joined }
        collect_clinical_summaryRNA(rna_summary_joined)
}

/* =============================================================================
 *  RNA ARM overall: 
 * ========================================================================== */

/*
workflow RNA_ARM {
    take: rna_ch
    main:
        RNA_PREPROCESS(rna_ch)
        RNA_TRANSCRIPTOME(RNA_PREPROCESS.out.preprocessFullOutput)
        RNA_FUSION(RNA_PREPROCESS.out.preprocessFullOutput)
        RNA_SUMMARY(
            RNA_PREPROCESS.out.isoseqForSummary,
            RNA_TRANSCRIPTOME.out.pigeonForSummary,
            RNA_FUSION.out.fusionForSummary
        )
    emit:
        preprocessFullOutput = RNA_PREPROCESS.out.preprocessFullOutput
        refinedAlignedBam    = RNA_PREPROCESS.out.refinedAlignedBam   // -> RNA_HAPLOTAG (next)
        classification       = RNA_TRANSCRIPTOME.out.classification
        sortedGFF            = RNA_TRANSCRIPTOME.out.sortedGFF
        fusion               = RNA_FUSION.out.fusion
}
*/

workflow RNA_ARM {
    take: rna_ch
    main:
        RNA_PREPROCESS(rna_ch)
        RNA_TRANSCRIPTOME(RNA_PREPROCESS.out.preprocessFullOutput)
        RNA_FUSION(RNA_PREPROCESS.out.preprocessFullOutput)
        // RNA_SUMMARY is called by the entry workflows, after RNA_SPLICING
        // (which needs the DNA arm), so the summary can include section 04.
    emit:
        isoseqForSummary     = RNA_PREPROCESS.out.isoseqForSummary
        pigeonForSummary     = RNA_TRANSCRIPTOME.out.pigeonForSummary
        fusionForSummary     = RNA_FUSION.out.fusionForSummary
        preprocessFullOutput = RNA_PREPROCESS.out.preprocessFullOutput
        refinedAlignedBam    = RNA_PREPROCESS.out.refinedAlignedBam   // -> RNA_HAPLOTAG (next)
        classification       = RNA_TRANSCRIPTOME.out.classification
        sortedGFF            = RNA_TRANSCRIPTOME.out.sortedGFF
        fusion               = RNA_FUSION.out.fusion
        fusionAnnot          = RNA_FUSION.out.fusionAnnot
}

/* =============================================================================
 *  CROSS-ARM SUBWORKFLOWS 1 (join key = caseID)
 * ========================================================================== */

workflow RNA_HAPLOTAG {
    take:
        rna_refined_bam       // (meta, bam, bai)     meta.id = caseID
        germline_by_case      // (caseID, phasedVcf)  hiPhase-phased NORMAL DeepVariant
    main:
        rna_refined_bam
            | map { meta, bam, bai -> [meta.id, meta, bam] }
            | join(germline_by_case)                       // [caseID, meta, bam, phasedVcf]
            | map { id, meta, bam, vcf -> tuple(meta, [bam: bam, phasedVcf: vcf]) }
            | set { haplotag_in }
        whatshap_haplotag(haplotag_in)
    emit:
        haplotaggedBam = whatshap_haplotag.out.bam            // (meta, bam, bai)
        haplotagList   = whatshap_haplotag.out.haplotag_list
}

workflow RNA_SOMATIC {
    take:
        rna_refined_bam       // (meta, bam, bai)   ASE runs on the pre-haplotag refined BAM
        germline_by_case      // (caseID, vcf)      NORMAL phased DeepVariant
        somatic_by_case       // (caseID, vcf)      DeepSomatic PASS (tumour-only)
        preprocessFullOutput  // (meta, dataMap)    -> flncAbundance
        classification        // (meta, filtered_lite_classification.txt)
        sortedGFF             // (meta, collapsed.sorted.gff)
    main:
        // ---- ASE: bam + germline (required) + somatic (attach if present) ----
        rna_refined_bam
            | map { meta, bam, bai -> [meta.id, meta, bam] }
            | join(germline_by_case)                          // [caseID, meta, bam, gVcf]
            | join(somatic_by_case, remainder: true)          // + sVcf (null if absent)
            | filter { it[1] != null }                        // drop somatic-only rows
            | map { id, meta, bam, gVcf, sVcf ->
                tuple(meta, [ bam: bam, germlineVcf: gVcf, somaticVcf: (sVcf ?: []) ])
            }
            | set { ase_in }
        ase_readcounter(ase_in)

        // abundance (isoseq collapse *.abundance.txt) keyed by caseID
        preprocessFullOutput
            | map { meta, d -> [meta.id, d.flncAbundance] }
            | set { abundance_by_case }

        // ---- expression outliers: classification + abundance ----
        classification
            | map { meta, cls -> [meta.id, meta, cls] }
            | join(abundance_by_case)                         // + abundance
            | map { id, meta, cls, ab -> tuple(meta, [classification: cls, abundance: ab]) }
            | set { expr_in }
        expression_outlier(expr_in)

        // ---- splicing / exon-skipping: gff + abundance + classification ----
        classification
            | map { meta, cls -> [meta.id, meta, cls] }
            | join( sortedGFF | map { meta, gff -> [meta.id, gff] } )
            | join(abundance_by_case)                         // + abundance
            | map { id, meta, cls, gff, ab -> tuple(meta, [classification: cls, gff: gff, abundance: ab]) }
            | set { splice_in }
        splicing_isoformswitch(splice_in)
    emit:
        germlineAse = ase_readcounter.out.germline_ase
        somaticAse  = ase_readcounter.out.somatic_ase
        geneCounts  = expression_outlier.out.geneCounts       // -> INTEGRATION (methylation x expression)
        outliers    = expression_outlier.out.outliers
        splicing    = splicing_isoformswitch.out.panel
        //asEvents    = splicing_isoformswitch.out.as_events    // carries NMD column (NMD x ASE, later)
}


/* =============================================================================
 *  INTEGRATION  (Still needs work... TO DO; join key = caseID)
 * ========================================================================== */
workflow INTEGRATION {
    take:
        methyl_bed_by_case    // (caseID, normalBed, tumorBed)  pb-CpG-tools combined bedMethyl
        geneCounts            // (meta, geneCounts.tsv)         RNA gene FL counts
        fusion_out            // (meta, [fusion files])         pbfusion_v2 outputs
        severus_sv            // (meta, severus somatic SV vcf)
    main:
        // ---- methylation x expression ----
        geneCounts
            | map { meta, gc -> [meta.id, meta, gc] }
            | join(methyl_bed_by_case)                        // [caseID, meta, gc, nBed, tBed]
            | map { id, meta, gc, nBed, tBed ->
                tuple(meta, [geneCounts: gc, normalBed: nBed, tumorBed: tBed])
            }
            | set { methExpr_in }
        methylation_expression(methExpr_in)

        // ---- fusion x SV (extract the pbfusion breakpoints bed from the fusion outputs) ----
        fusion_out
            | map { meta, files ->
                def fl  = (files instanceof List) ? files : [files]
                def bed = fl.find { it.name.endsWith('.groups.bed') } ?: fl.find { it.name.contains('breakpoints') && it.name.endsWith('.bed') }
                [meta.id, meta, bed]
            }
            | filter { it[2] != null }
            | join( severus_sv | map { meta, vcf -> [meta.id, vcf] } )
            | map { id, meta, bed, vcf -> tuple(meta, [fusionBed: bed, sv: vcf]) }
            | set { fusSv_in }
        fusion_sv_concordance(fusSv_in)
    emit:
        methylExpr = methylation_expression.out.table
        fusionSV   = fusion_sv_concordance.out.table
}


/* =============================================================================
 *  BANNER
 * ========================================================================== */
log.info """\
======================================================
KG Vejle: PacBio LRS  DNA(T-N somatic) + RNA(Kinnex)  v2
======================================================
Genome        : ${params.genome}
Genome FASTA  : ${params.genomeFasta}
Genome ver.   : ${params.genomeVersion}
ROI           : ${params.roiBed}
GATK image    : ${params.gatkImage}
skipRNA       : ${params.skipRNA}
Samplesheet   : ${params.samplesheet}
RunID         : ${runID}
workDir       : ${workflow.workDir}
error mode    : ${params.errorMode}
lrsShared     : ${params.lrsSharedDir}
lrsCustomTools: ${params.lrsCustomToolsBase}
"""


/* =============================================================================
 *  ENTRY POINTS
 * ========================================================================== */

// default = FULL
workflow {
    DNA_ARM(per_sample_ch)

    if (!params.skipRNA) {
        RNA_ARM(rna_ch)

        // ---- cross-arm keyed channels (join key = caseID) ----
        DNA_ARM.out.phasedAll
            | map { meta, data -> [meta.id, data.dv_vcf] }        // NORMAL phased DeepVariant
            | set { germline_by_case }

        DNA_ARM.out.somaticVcfPass
            | map { meta, vcf, idx -> [meta.id, vcf] }            // DeepSomatic PASS (tumour-only)
            | set { somatic_by_case }

        RNA_HAPLOTAG(RNA_ARM.out.refinedAlignedBam, germline_by_case)

        // alignments/ holds the haplotagged RNA BAM; the refined BAM only where haplotagging did not run
        RNA_ARM.out.refinedAlignedBam           | map { meta, bam, bai -> [meta.id, meta, bam, bai] }
            | join( RNA_HAPLOTAG.out.haplotaggedBam | map { meta, bam, bai -> [meta.id, true] }, remainder: true )
            | filter { row -> row[1] != null && row[4] == null }
            | map { id, meta, bam, bai, tagged -> tuple(meta, bam, bai) }
            | publish_rna_refined_bam

        RNA_SPLICING(RNA_HAPLOTAG.out.haplotaggedBam, somatic_by_case)

        RNA_SPLICING.out.json
            | join(RNA_SPLICING.out.html)                         // (meta, json, report.html)
            | set { splice_for_summary }

        RNA_SUMMARY(
            RNA_ARM.out.isoseqForSummary,
            RNA_ARM.out.pigeonForSummary,
            RNA_ARM.out.fusionForSummary,
            splice_for_summary,
            RNA_ARM.out.fusionAnnot,
            RNA_SPLICING.out.reads
        )

        if (params.somaticRNA) {

        RNA_SOMATIC(
            RNA_ARM.out.refinedAlignedBam,
            germline_by_case,
            somatic_by_case,
            RNA_ARM.out.preprocessFullOutput,
            RNA_ARM.out.classification,
            RNA_ARM.out.sortedGFF
        )

        // ---- cross-arm integration (methylation x expression, fusion x SV) ----
        INTEGRATION(
            DNA_ARM.out.methylBedByCase,
            RNA_SOMATIC.out.geneCounts,
            RNA_ARM.out.fusion,
            DNA_ARM.out.severusSV
        )
        }
    }
}

// DNA-only
workflow DNA {
    DNA_ARM(per_sample_ch)
}

// RNA-only
workflow RNA {
    if (params.skipRNA) { exit 1, "RNA entry called with --skipRNA set." }
    RNA_ARM(rna_ch)
    publish_rna_refined_bam(RNA_ARM.out.refinedAlignedBam)      // no haplotagging in the RNA-only entry
}


/* =============================================================================
 *  COMPLETION
 * ========================================================================== */
workflow.onComplete {

    // ---- failure manifest (same as germline and PTCP) -----------------------
    // errorMode = 'cohort' (the somatic default) lets a failed task be ignored
    // so the rest of the run finishes. That is only acceptable if the skip is
    // recorded somewhere a human will see it.
    def failed = (workflow.stats.failedCount ?: 0) + (workflow.stats.ignoredCount ?: 0)

    if (failed > 0) {
        try {
            def f = file("${params.outputDirBase}/runInfo/${params.dateStamp}_${params.ssBase}/FAILED_TASKS.somatic.txt")
            f.parent.mkdirs()
            f.text = """\
                Run          : ${workflow.runName}
                Completed    : ${workflow.complete}
                Succeeded    : ${workflow.stats.succeedCount}
                Failed       : ${workflow.stats.failedCount}
                Ignored      : ${workflow.stats.ignoredCount}
                Error mode   : ${params.errorMode}
                Launch dir   : ${workflow.launchDir}

                Per-task detail is in the trace file under NextflowReports/.
                Output for the affected samples is INCOMPLETE and must not be
                reported without review.
                """.stripIndent()
            log.warn "*** ${failed} task(s) failed or were ignored — see ${f} ***"
        }
        catch (Exception e) {
            log.warn "Could not write FAILED_TASKS.somatic.txt: ${e.message}"
        }
    }
}
