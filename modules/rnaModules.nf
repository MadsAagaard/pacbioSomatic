#!/usr/bin/env nextflow
nextflow.enable.dsl = 2


date=new Date().format( 'yyMMdd' )
date2=new Date().format( 'yyMMdd HH:mm:ss' )
user="$USER"
runID="${date}.${user}"


////////////////////////////////////////////
/////// ------- PREPROCESS + ALN ------- ///
////////////////////////////////////////////

process inputFiles_symlinks_ubamRNA {
    label "low"
    publishDir {"${params.outBase(meta)}/documents/inputSymlinks/"}, mode: 'symlink', pattern: '*.{bam,pbi}'
    
    input:
    tuple val(meta), path(data)   

    output:
    tuple val(meta), path(data)
 
    script:
    """
    """

}

process merge_ubams {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.isoseqPbtk}"

    publishDir {"${params.outBase(meta)}/inputSymlinks/merged_ubam/"}, mode: 'copy', pattern: '*.bam'

    input:
    tuple val(meta), path(bams)

    output:
    tuple val(meta), path("${meta.id}.${meta.npnRNA}.merged.bam")

    script:
    if (bams instanceof List && bams.size() > 1)
        """
        samtools merge -f -@ ${task.cpus} ${meta.id}.${meta.npnRNA}.merged.bam ${bams.join(' ')}
        """
    else
        """
        cp ${bams} ${meta.id}.${meta.npnRNA}.merged.bam
        """
}


process isoseq_refine_cluster {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.isoseqPbtk}"
    
    //publishDir {"${meta.id}/toolsOutputRNA/isoseq/refine_cluster/"}, mode: 'copy', pattern: '*.bam'

    input:
    tuple val(meta), path(data)
    
    output:
    tuple val(meta),
        path("${meta.id}.${meta.npnRNA}.flnc.clustered.bam"),
        path("${meta.id}.${meta.npnRNA}.flnc.clustered.bam.pbi"),  emit: isoseq_flnc_clustered
    
    tuple val(meta), 
        path("${meta.id}.${meta.npnRNA}.flnc.clustered.bam"),       emit: bam_for_fofn
    
    tuple val(meta), 
        path("${meta.id}.${meta.npnRNA}.flnc.refined.bam"),
        path("${meta.id}.${meta.npnRNA}.flnc.refined.bam.pbi"),     emit: isoseq_flnc_refined

    tuple val(meta), 
        path("${meta.id}.${meta.npnRNA}.flnc.refined.*.report.json"), emit: refine_report_json

    script:
    // --require-polya: keep FL reads with a >= 20 nt poly(A) tail and trim the tail.
    // Without it the tail stays on the read, pbmm2 soft-clips it, and isoseq collapse
    // (--min-aln-coverage 0.99) drops ~80% of reads, all short ones (e.g. globin).
    def polyA = params.refineRequirePolyA ? '--require-polya' : ''
    """
    isoseq refine \
    ${polyA} \
    ${data[0]} \
    ${params.kinnexBarcodes12plex} \
    ${meta.id}.${meta.npnRNA}.flnc.refined.bam

    isoseq cluster2 \
    ${meta.id}.${meta.npnRNA}.flnc.refined.bam \
    ${meta.id}.${meta.npnRNA}.flnc.clustered.bam

    pbindex ${meta.id}.${meta.npnRNA}.flnc.clustered.bam
    pbindex ${meta.id}.${meta.npnRNA}.flnc.refined.bam 
    """
}

process pbmm2_align_clusteredFLNC {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.pbmm2}"

    publishDir {"${params.outBase(meta)}/alignments/"}, mode: 'copy', pattern: '*.pbmm2.*'
    //publishDir {"${meta.id}/RNA/pbmm2/clustered/"}, mode: 'copy', pattern: '*.pbmm2.*'
    input:
    tuple val(meta), path(bam), path(pbi)
    
    output:
    tuple val(meta), 
        path("${meta.prefixRNA}.clustered.pbmm2.bam"),
        path("${meta.prefixRNA}.clustered.pbmm2*bai"),  emit: bam
 
    script:
    """
    pbmm2 align \
    --preset ISOSEQ \
    --sort \
    --num-threads ${task.cpus} \
    --bam-index BAI \
    --sample ${meta.npn} \
    ${params.genomeMmi} \
    ${bam} \
    ${meta.prefixRNA}.clustered.pbmm2.bam
    """
}

process pbmm2_align_refinedFLNC {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.pbmm2}"

    // Not published here: alignments/ gets the whatshap haplotagged BAM; the refined BAM only through
    // publish_rna_refined_bam, for cases where haplotagging did not run.
    
    input:
    tuple val(meta), path(bam), path(pbi)
    
    output:
    tuple val(meta), 
        path("${meta.prefixRNA}.refined.pbmm2.bam"), 
        path("${meta.prefixRNA}.refined.pbmm2*bai"),  emit: bam
 
    script:
    """
    pbmm2 align \
    --preset ISOSEQ \
    --sort \
    --num-threads ${task.cpus} \
    --bam-index BAI \
    --sample ${meta.npn} \
    ${params.genomeMmi} \
    ${bam} \
    ${meta.prefixRNA}.refined.pbmm2.bam
    """
}


process isoseq_collapse {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.isoseqPbtk}"
    
    publishDir {"${params.outBase(meta)}/toolsOutputRNA/isoseq/collapsed"}, mode: 'copy'

    input:
    tuple val(meta), val(data)
    
    output:
    tuple val(meta), path("*.collapsed.*"), emit: all
    
    tuple val(meta),
        path("${meta.prefixRNA}.refinedFLNC.collapsed.gff"),
        path("${meta.prefixRNA}.refinedFLNC.collapsed.flnc_count.txt"),
        path("${meta.prefixRNA}.refinedFLNC.collapsed.abundance.txt"), emit: collapsed_list
    
    tuple val(meta),
        path("${meta.prefixRNA}.refinedFLNC.collapsed.read_stat.txt"), emit: read_stat


    script:
    """
    isoseq collapse \
    --do-not-collapse-extra-5exons \
    ${data.refinedBAM} \
    ${data.refinedFLNC}\
    ${meta.prefixRNA}.refinedFLNC.collapsed.gff
    """
}

process pigeon_classify {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.pigeon}"

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/isoseq/pigeon"}, mode: 'copy'
    
    input:
    tuple val(meta), val(data)
    
    output:
    tuple val(meta), 
        path("*.pigeon*"),                           emit: pigeon
    
    tuple val(meta), 
        path("*.filtered_lite_classification.txt"),  emit: classification

    tuple val(meta), 
        path("*.pigeon_classification.txt"),         emit: classification_unfiltered

    tuple val(meta),
        path("*.collapsed.sorted.gff"),              emit: sortedGFF

    tuple val(meta),
        path("*.collapsed.sorted.filtered_lite.gff"), emit: filteredGFF   // isoforms kept by pigeon filter
    
    tuple val(meta),
        path("*.filtered.report.json"),
        path("*.pigeon.report.json"),                emit: pigeon_reports_json
   
    script:
    """
    cp ${data.collapsedGFF} ${meta.prefixRNA}.pbmm2.collapsed.gff 
    pigeon prepare ${meta.prefixRNA}.pbmm2.collapsed.gff

    pigeon classify \
    ${meta.prefixRNA}.pbmm2.collapsed.sorted.gff \
    ${params.gencodeV49SortedGtf} \
    ${params.genomeFasta} \
    --fl ${data.flncCounts} \
    --cage-peak ${params.pigeonRefTSS} \
    --poly-a ${params.pigeonPolyA} \
    -o ${meta.prefixRNA}.pigeon

    pigeon filter \
    ${meta.prefixRNA}.pigeon_classification.txt \
    -i ${meta.prefixRNA}.pbmm2.collapsed.sorted.gff

    pigeon report \
    --exclude-singletons \
    ${meta.prefixRNA}.pigeon_classification.filtered_lite_classification.txt \
    ${meta.prefixRNA}.pigeon.report.txt

    """
}

process sqanti3_QC {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.sqanti3}"

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/sqanti3/"}, mode: 'copy'
    
    input:
    tuple val(meta), val(data)
    
    output:
    tuple val(meta), path("sqanti3_results/*"),  emit: sqanti3QC
 
    script:
   // def (refined_bam,refined_pbi,pbmm2_bam,pbmm2_bai, collapsed_gff,flnccounts,abundance) = data
    """
    singularity run -B ${params.sBind} ${params.simgPath}/sqanti3.sif sqanti3_qc.py \
    --isoforms ${data.collapsedGFF} \
    --refGTF ${params.gencodeV49Gtf} \
    --refFasta ${params.genomeFasta} \
    --CAGE_peak ${params.pigeonRefTSS} \
    --polyA_motif_list ${params.pigeonPolyA} \
    --fl_count ${data.flncAbundance} \
    --saturation \
    --tusco human \
    -d sqanti3_results \
    -n 4
    """
}


process pbfusion {
    label "medium"
    tag "$meta.id"
    conda "${params.condaEnvs.pbfusion}"

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/pbfusion"}, mode: 'copy'
   // publishDir {"${meta.id}/TUMORBOARDFILES/"}, mode: 'copy',pattern: "*.INHOUSE.*"
   

    input:
    tuple val(meta), val(data)
    
    output:
    tuple val(meta), path("*.{pdf,bed,txt,vcf,idx}"),  emit: fusion
    
    tuple val(meta), path("${meta.prefixRNA}.refinedBAM.PBfusion.INHOUSE.txt"),  emit: inhouse_fusion 

    tuple val(meta), path("${meta.prefixRNA}.refinedBAM.fusion.breakpoints.groups.bed"), emit: bedpe  
  
    script:
    //def (refined_bam,refined_pbi,pbmm2_bam,pbmm2_bai) = data
    // thresholds: lrsShared v2 (pbfusionMin*), the same values as pacbioGermline rna.nf; filter downstream
    """
    pbfusion discover \
    -b ${data.refinedBAM} \
    --threads ${task.cpus} \
    --gtf ${params.gencodeV49Gtf} \
    --min-coverage ${params.pbfusionMinCoverage} \
    --min-fusion-fraction ${params.pbfusionMinFusionFraction} \
    --min-fusion-quality ${params.pbfusionMinFusionQuality} \
    -o ${meta.prefixRNA}.refinedBAM.fusion

    # gene-list view; exit 1 (no match) is a valid empty result, exit 2 (error) still fails
    grep -w -f ${params.inhouseFusionGenelist} \
        ${meta.prefixRNA}.refinedBAM.fusion.breakpoints.groups.bed \
        > ${meta.prefixRNA}.refinedBAM.PBfusion.INHOUSE.txt || [ \$? -eq 1 ]
    """
}

process fusion_annotate {
    label 'low'
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"            // any python3; the tool is stdlib-only

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/fusion_annotate/"}, mode: 'copy'

    input:
    tuple val(meta), path(bedpe)    // pbfusion *.breakpoints.groups.bed
    path annotation                 // MANE Select genePred asset
    path domains                    // reconciled domain table (*.mane.tsv)
    path geneList                   // panel, current HGNC symbols -- tags in_panel, filters nothing

    output:
    tuple val(meta), path("${meta.prefixRNA}.fusion_annot.json"),         emit: json
    tuple val(meta), path("${meta.prefixRNA}.fusion_annot.txt"),          emit: report
    tuple val(meta), path("${meta.prefixRNA}.fusion_annot*.svg"),         emit: svg,     optional: true
    tuple val(meta), path("${meta.prefixRNA}.fusion_annot.chimera.fa"),   emit: protein, optional: true
    tuple val(meta), path("${meta.prefixRNA}.fusion_annot.versions.yml"), emit: versions

    script:
    def out = "${meta.prefixRNA}.fusion_annot"
    """
    set -euo pipefail

    python3 ${params.fusionAnnotatePy} \\
        --bedpe          ${bedpe} \\
        --annotation     ${annotation} \\
        --domains        ${domains} \\
        --gene-list      ${geneList} \\
        --fasta          ${params.genomeFasta} \\
        --min-confidence ${params.fusionMinConfidence} \\
        --json           ${out}.json \\
        --report         ${out}.txt \\
        --svg            ${out}.svg \\
        --protein-fasta  ${out}.chimera.fa

    # contract check: every pbfusion call is annotated or listed as skipped
    python3 -c "import json,sys; d=json.load(open('${out}.json')); sys.exit(0 if d['schema_version'] >= 2 and d['n_calls_in'] == len(d['fusions']) + len(d['skipped']) else 'fusion_annotate: JSON contract check failed')"

    cat <<-END_VERSIONS > ${out}.versions.yml
    "${task.process}":
        fusion_annotate: \$(python3 ${params.fusionAnnotatePy} --version | cut -d' ' -f2)
        annotation: "${annotation.name} \$(sha256sum ${annotation} | cut -c1-64)"
        domains: "${domains.name} \$(sha256sum ${domains} | cut -c1-64)"
        gene_list: "${geneList.name} \$(sha256sum ${geneList} | cut -c1-64)"
        fasta: "${params.genomeFasta}"
    END_VERSIONS
    """
}


process isocallProfile {

    label "medium"
    tag "$meta.id"

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/isoCall/profile/"}, mode: 'copy'
    publishDir {"${params.lrsStorage}/RNA/isoCallProfiles/"}, mode: 'copy'
    input:
    tuple val(meta), path(bam),path(bai)
    
    output:
    tuple val(meta), path("${meta.prefixRNA}.isoCallProfile.gz"),  emit: profile
 
    script:
    //def (refined_bam,refined_pbi,pbmm2_bam,pbmm2_bai) = data
    """
    ${params.isocallBin} profile \
    --reads ${bam} \
    --output ${meta.prefixRNA}.isoCallProfile.gz
    """

}

process isocallMerge {

    label "medium"
    tag "$meta.id"

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/isoCall/"}, mode: 'copy'
    
    input:
    tuple val(meta), path(bam),path(bai)
    
    output:
    tuple val(meta), path("*.{pdf,bed,txt,vcf,idx}"),  emit: fusion
 
    script:
    //def (refined_bam,refined_pbi,pbmm2_bam,pbmm2_bai) = data
    """
    ${params.isocallBin} merge \
    --reads ${bam} \
    -o TODO
    """

}

process isocallCall {

    label "medium"
    tag "$meta.id"

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/isoCall/"}, mode: 'copy'
    
    input:
    tuple val(meta), path(profile)
    
    output:
    tuple val(meta), path("*.{gz,txt}"),  emit: fusion
 
    script:
    //def (refined_bam,refined_pbi,pbmm2_bam,pbmm2_bai) = data
    """
    ${params.isocallBin} call \
    --merged-profile ${profile} \
    --known-isoforms ${params.gencodeV49IsocallGtf} \
    --reference ${params.genomeFasta} \
    --output-prefix ${meta.prefixRNA}.isoCall  
    """

}

// --------------- RNA EXPRESSION ONLY -------------------

process oarFish {
    label "medium"
    tag "$meta.id"
    conda "${params.condaEnvs.oarfish}"

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/oarFish/"}, mode: 'copy', pattern: '*.oarFish.*'

    input:
    tuple val(meta), val(data)
   //     tuple val(meta), path(bam),path(bai)
    output:
    tuple val(meta), path("${meta.prefixRNA}.oarFish.quant"),path("${meta.prefixRNA}.oarFish.ambig_info.tsv"),  emit: quant
    tuple val(meta), path("${meta.prefixRNA}.oarFish.meta_info.json"), emit: meta_json

    script:
    """
    samtools collate -@ ${task.cpus} ${data.refinedPbmm2BAM} -o ${meta.prefixRNA}.oarFish.collated.bam
    
    oarfish \
        --genome-alignments ${meta.prefixRNA}.oarFish.collated.bam \
        --genome-fasta ${params.genomeFasta} \
        --annotation ${params.gencodeV49ChrGtf} \
        --threads ${task.cpus} \
        --output ${meta.prefixRNA}.oarFish
    """
}


// -------------- INTEGRATION PROCESSES ------------------ 
// Publishes the refined (not haplotagged) RNA BAM to alignments/, only for cases without a haplotagged BAM
// (-entry RNA, or no matching DNA case). Input files are re-emitted (includeInputs) so publishDir copies them.
process publish_rna_refined_bam {
    label 'low'
    tag "$meta.id"
    publishDir {"${params.outBase(meta)}/alignments/"}, mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*.refined.pbmm2.ba*", includeInputs: true)

    script:
    """
    echo "publishing ${bam} (no haplotagged BAM for this case)"
    """
}

process whatshap_haplotag {
    label 'medium'
    tag "$meta.id"
    conda "${params.condaEnvs.whatshap}"                    // NB: env must also provide samtools

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/haplotag/"},    mode: 'copy', pattern: "*.haplotag.tsv"
    publishDir {"${params.outBase(meta)}/alignments/"},  mode: 'copy', pattern: "*.haplotagged.ba*"

    input:
    tuple val(meta), val(data)   // data: bam, phasedVcf   (phasedVcf .tbi sits beside it)

    output:
    tuple val(meta), path("${meta.prefixRNA}.refined.pbmm2.haplotagged.bam"),
                     path("${meta.prefixRNA}.refined.pbmm2.haplotagged.bam.bai"), emit: bam
    tuple val(meta), path("${meta.prefixRNA}.refined.pbmm2.haplotag.tsv"),        emit: haplotag_list

    script:
    """
    whatshap haplotag \
        --reference ${params.genomeFasta} \
        --ignore-read-groups \
        --output-haplotag-list ${meta.prefixRNA}.refined.pbmm2.haplotag.tsv \
        --output ${meta.prefixRNA}.refined.pbmm2.haplotagged.bam \
        ${data.phasedVcf} \
        ${data.bam}

    samtools index ${meta.prefixRNA}.refined.pbmm2.haplotagged.bam
    """

}

/*
process collect_clinical_summaryRNA {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"  // needs pyyaml, pandas, python-calamine

    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/"}, mode: 'copy', pattern: "*.clinical_summaryRNA.html"
    publishDir {"${params.outBase(meta)}/summaryFiles/"}, mode: 'copy', pattern: "*.clinical_summaryRNA.*"
   
    publishDir "${params.lrsStorage}/clinicalSummaries/rna/json/", mode: 'copy', pattern: "*.clinical_summaryRNA.json"
    publishDir "${params.lrsStorage}/clinicalSummaries/rna/yaml/", mode: 'copy', pattern: "*.clinical_summaryRNA.yaml"

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.prefixTN}.clinical_summaryRNA.yaml"), emit: yaml
    tuple val(meta), path("${meta.prefixTN}.clinical_summaryRNA.json"), emit: json
    tuple val(meta), path("${meta.prefixTN}.clinical_summaryRNA.html"), emit: html
    script:
    """
    python3 ${params.somaticRnaSummaryPy} \
        --case-id            ${meta.id} \
        --npn-rna            ${meta.npn} \
        --genome-version     ${params.genomeVersion} \
        --refine-json        ${data.refineReportJSON} \
        --pigeon-raw         ${data.pigeonRawJSON} \
        --pigeon-filtered    ${data.pigeonFilteredJSON} \
        --pbfusion           ${data.fusionInhouse} \
        --html-template      ${params.somaticRnaSummaryHtml} \
        --output             ${meta.prefixTN}.clinical_summaryRNA
    """
}
*/

process collect_clinical_summaryRNA {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"  // needs pyyaml, pandas, python-calamine

    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/"}, mode: 'copy', pattern: "*.clinical_summaryRNA.html"
    publishDir {"${params.outBase(meta)}/summaryFiles/"}, mode: 'copy', pattern: "*.clinical_summaryRNA.*"
   
    publishDir "${params.lrsStorage}/clinicalSummaries/rna/json/", mode: 'copy', pattern: "*.clinical_summaryRNA.json"
    publishDir "${params.lrsStorage}/clinicalSummaries/rna/yaml/", mode: 'copy', pattern: "*.clinical_summaryRNA.yaml"

    input:
    tuple val(meta), val(data)
    // data: refineReportJSON, pigeonRawJSON, pigeonFilteredJSON, fusionInhouse
    //       spliceJSON    lrs_splice JSON, or [] when splicing was not run
    //       spliceReport  file name of the standalone lrs_splice report, or null
    //       spliceReads   lrs_splice_reads JSON (read-support figures), or [] when not run

    output:
    tuple val(meta), path("${meta.prefixTN}.clinical_summaryRNA.yaml"), emit: yaml
    tuple val(meta), path("${meta.prefixTN}.clinical_summaryRNA.json"), emit: json
    tuple val(meta), path("${meta.prefixTN}.clinical_summaryRNA.html"), emit: html
    script:
    def spliceJson = (data.spliceJSON == null || data.spliceJSON instanceof List) ? '' : "--splice-json ${data.spliceJSON}"
    // The link is relative to where the summary HTML is published (TUMORBOARDFILES/);
    // lrs_splice_report publishes the standalone report to TUMORBOARDFILES/RNA/.
    def spliceHref = data.spliceReport ? "--splice-report-href RNA/${data.spliceReport}" : ''
    def fusionAnnot = (data.fusionAnnot == null || data.fusionAnnot instanceof List) ? '' : "--fusion-annot ${data.fusionAnnot}"
    def spliceReads = (data.spliceReads == null || data.spliceReads instanceof List) ? '' : "--splice-reads ${data.spliceReads}"
    
    """
    python3 ${params.somaticRnaSummaryPy} \
        --case-id            ${meta.id} \
        --npn-rna            ${meta.npn} \
        --genome-version     ${params.genomeVersion} \
        --refine-json        ${data.refineReportJSON} \
        --pigeon-raw         ${data.pigeonRawJSON} \
        --pigeon-filtered    ${data.pigeonFilteredJSON} \
        --pbfusion           ${data.fusionInhouse} \
        ${fusionAnnot} \
        ${spliceJson} \
        ${spliceHref} \
        ${spliceReads} \
        --html-template      ${params.somaticRnaSummaryHtml} \
        --output             ${meta.prefixTN}.clinical_summaryRNA
    """
}


process ase_readcounter {
    label 'medium'
    tag "$meta.id"
    conda "${params.condaEnvs.aseGatk}"                  // gatk4 + bcftools + htslib(tabix)

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/ASE/"}, mode: 'copy', pattern: "*.ASE.*.tsv"

    input:
    tuple val(meta), val(data)
    // data: bam, germlineVcf, somaticVcf  (somaticVcf may be an empty list -> skipped)

    output:
    tuple val(meta), path("${meta.prefixRNA}.ASE.germlineHet.tsv"), emit: germline_ase
    tuple val(meta), path("${meta.prefixRNA}.ASE.somatic.tsv"),     emit: somatic_ase, optional: true

    script:
    def somaticVcf = (data.somaticVcf instanceof List) ? '' : "${data.somaticVcf}"
    """
    # --- germline biallelic het SNPs from the NORMAL ---
    bcftools view -f PASS -m2 -M2 -v snps -g het \
        ${data.germlineVcf} -Oz -o germline.hets.vcf.gz
    tabix -p vcf germline.hets.vcf.gz

    gatk ASEReadCounter \
        -R ${params.genomeFasta} \
        -I ${data.bam} \
        -V germline.hets.vcf.gz \
        --min-mapping-quality ${params.aseMinMapQ} \
        --min-base-quality ${params.aseMinBaseQ} \
        -O ${meta.prefixRNA}.ASE.germlineHet.tsv

    # --- somatic SNVs (tumour-only PASS) ---
    if [ -n "${somaticVcf}" ] && [ -s "${somaticVcf}" ]; then
        bcftools view -m2 -M2 -v snps \
            ${somaticVcf} -Oz -o somatic.snvs.vcf.gz
        tabix -p vcf somatic.snvs.vcf.gz

        gatk ASEReadCounter \
            -R ${params.genomeFasta} \
            -I ${data.bam} \
            -V somatic.snvs.vcf.gz \
            --min-mapping-quality ${params.aseMinMapQ} \
            --min-base-quality ${params.aseMinBaseQ} \
            -O ${meta.prefixRNA}.ASE.somatic.tsv || true
    fi
    """
}


/* ----------------------------------------------------------------------------
 * -------------------------------------------------------------------------- */
process expression_outlier {
    label 'low'
    tag "$meta.id"
    conda "${params.condaEnvs.rnaOutrider}"                        // R: OUTRIDER (+ deps)

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/expression/"},              mode: 'copy', pattern: "*.outliers.tsv"
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/RNA/"},         mode: 'copy', pattern: "*.outliers.tsv"
    publishDir "${params.exprCohortDir}/",                mode: 'copy', pattern: "*.geneCounts.tsv"

    input:
    tuple val(meta), val(data)         // pigeon filtered_lite_classification.txt

    output:
    tuple val(meta), path("${meta.prefixRNA}.outliers.tsv"),   emit: outliers,   optional: true
    tuple val(meta), path("${meta.prefixRNA}.geneCounts.tsv"), emit: geneCounts, optional: true

    script:
    """
    Rscript ${params.expressionOutlierR} \
    --sample         ${meta.prefixRNA} \
    --classification ${data.classification} \
    --abundance      ${data.abundance} \
    --background     ${params.exprBackground} \
    --min-cohort     ${params.exprMinCohort} \
    --out            ${meta.prefixRNA}
    """
}


/* ----------------------------------------------------------------------------

 * -------------------------------------------------------------------------- */
process splicing_isoformswitch {
    label 'medium'
    tag "$meta.id"
    conda "${params.condaEnvs.rnaIso}"                        // R: IsoformSwitchAnalyzeR (+ BSgenome.Hsapiens.UCSC.hg38)

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/splicing/"},        mode: 'copy'
    //publishDir "${meta.id}/TUMORBOARDFILES/RNA/", mode: 'copy', pattern: "*.exonSkipping.panel.tsv"

    input:
    tuple val(meta), val(data)                    // data: gff (pigeon sorted), classification

    output:
    tuple val(meta), path("${meta.prefixRNA}.exonSkipping.panel.tsv"), emit: panel, optional: true
    tuple val(meta), path("${meta.prefixRNA}.splicing*"),              emit: all,   optional: true

    script:
    """
    Rscript ${params.isoformSwitchR} \
        --sample         ${meta.prefixRNA} \
        --gff            ${data.gff} \
        --abundance      ${data.abundance} \
        --classification ${data.classification} \
        --gtf            ${params.gencodeV49SortedGtf} \
        --genelist       ${params.inhouseSplicingGenelist} \
        --min-if         ${params.isoformSwitchMinIF} \
        --out            ${meta.prefixRNA}
    """
}
/*
process lrs_splice {
    label 'medium'
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"                // python3 + pysam (nothing else)

    //    publishDir "${meta.id}/toolsOutputRNA/splicing/aberrantSplicing/", mode: 'copy', pattern: "*.aberrantSplicing.*"
    publishDir {"${params.outBase(meta)}/toolsOutputRNA/splicing/aberrantSplicing/"}, mode: 'copy', pattern: "*.aberrantSplicing.*"

    publishDir "${params.lrsStorage}/splicing/json/", mode: 'copy', pattern: "*.aberrantSplicing.json"

    input:
    tuple val(meta), val(data)
    // data: bam                (haplotagged, or plain refined pbmm2 BAM)
    //       bai                (index; sits beside bam on the shared FS)
    //       somaticVcf         optional — DeepSomatic PASS, ideally Pangolin-annotated.
    //                          Pass [] to skip variant linking. .tbi must sit beside it.

    output:
    tuple val(meta), path("${meta.prefixRNA}.aberrantSplicing.tsv"),        emit: events
    tuple val(meta), path("${meta.prefixRNA}.aberrantSplicing.json"),       emit: json
    tuple val(meta), path("${meta.prefixRNA}.aberrantSplicing.panel.tsv"),  emit: panel, optional: true

    script:
    def somaticVcf = (data.somaticVcf == null || data.somaticVcf instanceof List) ? '' : "--somatic-vcf ${data.somaticVcf}"
    def genelist2   = params.inhouseSplicingGenelist ? "--genes ${params.inhouseSplicingGenelist}" : ''
    def aliases    = params.spliceGeneAliases ? "--gene-aliases ${params.spliceGeneAliases}" : ''
    """
    python3 ${params.lrsSplicePy} \
        --bam                 ${data.bam} \
        --gtf                 ${params.gencodeV49Gtf} \
        --fasta               ${params.genomeFasta} \
        ${genelist2} \
        ${aliases} \
        ${somaticVcf} \
        --sample              ${meta.prefixRNA} \
        --min-reads           ${params.spliceMinReads} \
        --min-usage           ${params.spliceMinUsage} \
        --min-anchor          ${params.spliceMinAnchor} \
        --min-cluster-depth   ${params.spliceMinDepth} \
        --max-fdr             ${params.spliceMaxFDR} \
        --high-min-reads      ${params.spliceHighMinReads} \
        --tandem-max-shift    ${params.spliceTandemMaxShift} \
        --annotated-cap       ${params.spliceAnnotatedCap} \
        --ir-min-frac         ${params.spliceIrMinFrac} \
        --variant-window      ${params.spliceVariantWindow} \
        --out-tsv             ${meta.prefixRNA}.aberrantSplicing.tsv \
        --out-json            ${meta.prefixRNA}.aberrantSplicing.json

    # tumorboard view: PASS events only (column looked up by header name, not index)
    awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if(\$i=="filter") c=i; print; next} c && \$c=="PASS"' \\
        ${meta.prefixRNA}.aberrantSplicing.tsv > ${meta.prefixRNA}.aberrantSplicing.panel.tsv

    # drop a header-only panel file so the optional output stays truly optional
    if [ \$(wc -l < ${meta.prefixRNA}.aberrantSplicing.panel.tsv) -le 1 ]; then
        rm -f ${meta.prefixRNA}.aberrantSplicing.panel.tsv
    fi
    """
}
*/

process lrs_splice {
    label 'medium'
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"                // python3 + pysam (nothing else)

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/splicing/aberrantSplicing/"}, mode: 'copy', pattern: "*.aberrantSplicing.*"

    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/RNA/"},                      mode: 'copy', pattern: "*.aberrantSplicing.panel.tsv"
    // central collection point for building the cohort recurrence store
    publishDir "${params.lrsStorage}/splicing/json/",              mode: 'copy', pattern: "*.aberrantSplicing.json"

    input:
    tuple val(meta), val(data)
    path recurrenceDb       // cohort recurrence store (tsv.gz), or [] when not used
    path recurrenceExempt   // known pathogenic junctions (tsv), or [] when not used

    output:
    tuple val(meta), path("${meta.prefixRNA}.aberrantSplicing.tsv"),        emit: events
    tuple val(meta), path("${meta.prefixRNA}.aberrantSplicing.json"),       emit: json
    tuple val(meta), path("${meta.prefixRNA}.aberrantSplicing.panel.tsv"),  emit: panel, optional: true

    script:
    def somaticVcf = (data.somaticVcf == null || data.somaticVcf instanceof List) ? '' : "--somatic-vcf ${data.somaticVcf}"
    def genelist2   = params.inhouseSplicingGenelist ? "--genes ${params.inhouseSplicingGenelist}" : ''
    def aliases    = params.spliceGeneAliases ? "--gene-aliases ${params.spliceGeneAliases}" : ''
    // patient key: must equal the patient column used when adding samples to the store
    def patient    = "--patient ${meta.id}"
    def tumourType = meta.pcgr ? "--tumour-type ${meta.pcgr}" : ''
    def recurrence = recurrenceDb     ? "--recurrence-db ${recurrenceDb} --recurrence-mode ${params.spliceRecurrenceMode}" : ''
    def exempt     = recurrenceExempt ? "--recurrence-exempt ${recurrenceExempt}" : ''
    """
    python3 ${params.lrsSplicePy} \
        --bam                 ${data.bam} \
        --gtf                 ${params.gencodeV49Gtf} \
        --fasta               ${params.genomeFasta} \
        ${genelist2} \
        ${aliases} \
        ${somaticVcf} \
        --sample              ${meta.prefixRNA} \
        ${patient} \
        ${tumourType} \
        ${recurrence} \
        ${exempt} \
        --high-min-reads      ${params.spliceHighMinReads} \
        --tandem-max-shift    ${params.spliceTandemMaxShift} \
        --annotated-cap       ${params.spliceAnnotatedCap} \
        --min-reads           ${params.spliceMinReads} \
        --min-usage           ${params.spliceMinUsage} \
        --min-anchor          ${params.spliceMinAnchor} \
        --min-cluster-depth   ${params.spliceMinDepth} \
        --max-fdr             ${params.spliceMaxFDR} \
        --ir-min-frac         ${params.spliceIrMinFrac} \
        --variant-window      ${params.spliceVariantWindow} \
        --out-tsv             ${meta.prefixRNA}.aberrantSplicing.tsv \
        --out-json            ${meta.prefixRNA}.aberrantSplicing.json

    # tumorboard view: PASS events only (column looked up by header name, not index)
    awk -F'\\t' 'NR==1{for(i=1;i<=NF;i++) if(\$i=="filter") c=i; print; next} c && \$c=="PASS"' \\
        ${meta.prefixRNA}.aberrantSplicing.tsv > ${meta.prefixRNA}.aberrantSplicing.panel.tsv

    # drop a header-only panel file so the optional output stays truly optional
    if [ \$(wc -l < ${meta.prefixRNA}.aberrantSplicing.panel.tsv) -le 1 ]; then
        rm -f ${meta.prefixRNA}.aberrantSplicing.panel.tsv
    fi
    """
}

process lrs_splice_reads {
    label 'low'
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"                // python3 + pysam, as lrs_splice

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/splicing/aberrantSplicing/"}, mode: 'copy', pattern: "*.aberrantSplicing.reads.json"

    input:
    tuple val(meta), val(data)                    // data: bam, bai, json (lrs_splice)

    output:
    tuple val(meta), path("${meta.prefixRNA}.aberrantSplicing.reads.json"), emit: json

    script:
    // same BAM and GTF as lrs_splice, so the reads match its spanning-read counts
    """
    python3 ${params.lrsSpliceReadsPy} \
        --json      ${data.json} \
        --bam       ${data.bam} \
        --gtf       ${params.gencodeV49Gtf} \
        --tiers     ${params.spliceReadsTiers} \
        --n-reads   ${params.spliceReadsN} \
        --out-json  ${meta.prefixRNA}.aberrantSplicing.reads.json
    """
}

process lrs_splice_report {
    label 'low'
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"                // stdlib only, but keep one env

    publishDir {"${params.outBase(meta)}/toolsOutputRNA/splicing/aberrantSplicing/"}, mode: 'copy', pattern: "*.aberrantSplicing*.html"
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/RNA/"},                      mode: 'copy', pattern: "*.aberrantSplicing.report.html"

    input:
    tuple val(meta), val(data)                    // data: json

    output:
    tuple val(meta), path("${meta.prefixRNA}.aberrantSplicing.section.html"), emit: section
    tuple val(meta), path("${meta.prefixRNA}.aberrantSplicing.report.html"),  emit: html

    script:
    """
    # embeddable fragment -> concatenated into clinical_summaryRNA
    python3 ${params.lrsSpliceReportPy} \
        --json  ${data.json} \
        --out   ${meta.prefixRNA}.aberrantSplicing.section.html \
        --mode  fragment

    # standalone, for review / QC outside the summary
    python3 ${params.lrsSpliceReportPy} \
        --json  ${data.json} \
        --out   ${meta.prefixRNA}.aberrantSplicing.report.html \
        --mode  standalone
    """
}

