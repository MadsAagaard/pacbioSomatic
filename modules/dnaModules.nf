#!/usr/bin/env nextflow
nextflow.enable.dsl = 2


date=new Date().format( 'yyMMdd' )
date2=new Date().format( 'yyMMdd HH:mm:ss' )
user="$USER"
runID="${date}.${user}"


//////////////////////////// SWITCHES ///////////////////////////////// 

/* --------------------------------- NAMING --------------------------------- 

single sample (preprocess, deepvariant, sawfish, hiphase, QC):

${meta.npn}.${meta.sampletype}.${params.genomeVersion}.{toolname}.{filetype}

metadata: [id, npnNormal, npnTumor, pcgr, type, npn]

T-N analysis (all somatic analysis requiring both T and N sample):
${meta.prefixTN}.{toolname}.{filetype}

Metadata: [id, npn, npnNormal, npnTumor, pcgr]
metamap can (should!) be used for joining
*/


///////////////////////////////////////////////////////////////////
////////////// --- Preprocessing --- /////////////////////////
///////////////////////////////////////////////////////////////////


process create_fofn {
    publishDir {"${params.outBase(meta)}/documents/"}, mode: 'copy',pattern: '*.fofn'
    input:
    tuple val(meta), path(data) //ubam

    output:
    tuple val(meta), path("${meta.npn}.${meta.sampletype}.fofn")
    script:
    """
    `realpath ${data} > ${meta.npn}.${meta.sampletype}.fofn`
    """
} 

process inputFiles_symlinks_ubam{
    errorStrategy 'ignore'
    publishDir {"${params.outBase(meta)}/inputSymlinks/"}, mode: 'link', pattern: '*.{bam,pbi}'

    input:

    tuple val(meta), path(data)   
    //data (default): 0:ubam, 1:ubam pbi
    output:
    tuple val(meta), path(data)
    script:
    """
    """
}


process pbmm2_align_mergedData {
    label "veryHigh"
    tag "$meta.npn"
    conda "${params.condaEnvs.pbmm2}"


    publishDir {"${params.outBase(meta)}/documents/"}, mode: 'copy',pattern: '*.fofn'


    input:
    tuple val(meta), path(fofn)
    
    output:
    tuple val(meta), path("${meta.prefix}.pbmm2.bam"), path("${meta.prefix}.pbmm2*bai"),  emit: bam
    
    script:
    // pbbam (inside pbmm2) cannot merge BAM headers whose @HD sort orders differ. Revio ICS 13.3 writes
    // SO:coordinate on unaligned HiFi BAMs, ICS 13.5 writes SO:unsorted, so a fofn that mixes runs from
    // both fails with "Could not open or determine read input type(s)". The inputs are grouped by their
    // @HD line: one group = the plain pbmm2 call as before; several groups = one pbmm2 per group (same
    // --sample) + samtools merge. The @HD line is read with gzip (BAM = BGZF), so grouping needs no samtools.
    // set -eo pipefail: the slurm profile runs bash -l without -e, so a crashed pbmm2 was skipped and the task
    // ended with exit 0. Now it ends with the failing command's exit code, so lrsErrorStrategy can retry it.
    """
    set -eo pipefail

    while read -r f; do
        [ -n "\$f" ] || continue
        hd=\$( { gzip -dc "\$f" 2>/dev/null || true; } | head -c 65536 | tr '\\t' ' ' | grep -ao '@HD[ -~]*' | head -1 || true )
        printf '%s\\t%s\\n' "\${hd:-NO_HD}" "\$f"
    done < ${fofn} > hd_groups.tsv
    cut -f1 hd_groups.tsv | sort -u > hd_list.txt
    ngroups=\$(wc -l < hd_list.txt)

    if [ "\$ngroups" -le 1 ]; then
        pbmm2 align \
        --preset HIFI \
        --sort \
        --num-threads ${task.cpus} \
        --bam-index BAI \
        --sample ${meta.npn} \
        ${params.genomeMmi} \
        ${fofn} \
        ${meta.prefix}.pbmm2.bam
    else
        echo "pbmm2_align_mergedData: \$ngroups different @HD lines in ${fofn}, aligning per group:" >&2
        cat hd_list.txt >&2
        command -v samtools >/dev/null || { echo "samtools not on PATH (needed to merge the @HD groups)" >&2; exit 1; }
        parts=()
        i=0
        while read -r hd; do
            i=\$((i + 1))
            awk -F'\\t' -v h="\$hd" '\$1 == h { print \$2 }' hd_groups.tsv > hdgroup\$i.fofn
            pbmm2 align \
            --preset HIFI \
            --sort \
            --num-threads ${task.cpus} \
            --sample ${meta.npn} \
            ${params.genomeMmi} \
            hdgroup\$i.fofn \
            hdgroup\$i.pbmm2.bam < /dev/null
            parts+=("hdgroup\$i.pbmm2.bam")
        done < hd_list.txt
        samtools merge -@ ${task.cpus} -c -p -o ${meta.prefix}.pbmm2.bam "\${parts[@]}"
        samtools index -@ ${task.cpus} ${meta.prefix}.pbmm2.bam
        rm -f hdgroup*.pbmm2.bam hdgroup*.pbmm2.bam.bai
    fi
    """
}

/*
    samtools view \
    -T ${params.genomeFasta} \
    -C \
    -o ${meta.prefix}.pbmm2.cram ${meta.prefix}.pbmm2.bam

    samtools index ${meta.prefix}.pbmm2.cram
    */

///////////////////////////////////////////////////////////////////
////////////// --- Per sample processes --- /////////////////////////
///////////////////////////////////////////////////////////////////
process deepvariant{
    tag "$meta.id"
    label "veryHigh"

    input:
    tuple val(meta), val(data) // data from joined ch: [bamN:bamNormal,baiN:baiNormal,bamT:bamTumor,baiT:baiTumor] access as e.g. "data.bamN" 

    output:
    tuple val(meta), path("${meta.prefixNormal}.deepVariant.vcf.gz"), path("${meta.prefixNormal}.deepVariant.vcf.gz.tbi"), emit: dv_vcf
    //tuple val(meta), path("${meta.prefixTumor}.deepVariant.FAKE.vcf.gz"), path("${meta.prefixTumor}.deepVariant.FAKE.vcf.gz.tbi"), emit: dvTumorFAKE_vcf

    tuple val(meta), path("${meta.prefixNormal}.deepVariant.g.vcf.gz"), emit: dv_gvcf    
    //path("${meta.npn}.deepvariant.vcf_stats_report.txt")
    """
    singularity run -B ${params.sBind} ${params.simgPath}/${params.deepvariantImage} /opt/deepvariant/bin/run_deepvariant \
    --model_type=PACBIO \
    --ref=${params.genomeFasta} \
    --reads=${data.bamNormal}  \
    --output_vcf=${meta.prefixNormal}.deepVariant.vcf.gz \
    --output_gvcf=${meta.prefixNormal}.deepVariant.g.vcf.gz \
    --num_shards=${task.cpus}

    """    
}


process sawFish2{
    tag "$meta.npnNormal"
    label "high"
    conda "${params.condaEnvs.sawfish2}"

    //publishDir "${params.lrsStorage}/sawfish/", mode: 'copy', pattern:"*.sawfishSV.vcf.*"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/sawFish/sawfish_supporting_data/"}, mode: 'copy', pattern: "*.sawfishSV.*"

    input:
    tuple val(meta), val(data)
    
    output:
    //tuple val(meta), path("*.sawfishSV.*"),emit: all_sawfish_output

    tuple val(meta), path("${meta.prefixNormal}.sawfishSV.vcf.gz"), path("${meta.prefixNormal}.sawfishSV.vcf.gz.tbi"), emit:sv_vcf

    tuple val(meta), path("${meta.prefixNormal}.sawfishSV.supporting_reads.json.gz"), emit: sv_supporting_reads

    script:
    def sex = meta.gender=="M"? "--expected-cn ${params.sawfishExpectedCnXY}" : "--expected-cn ${params.sawfishExpectedCnXX}"

    """
    sawfish discover \
    --threads ${task.cpus} \
    --ref ${params.genomeFasta} \
    --bam ${data.bamNormal} \
    --cnv-excluded-regions ${params.sawfishExcludeRegions} \
    $sex \
    --output-dir ${meta.npnNormal}.normal.sawfishDiscover 

    sawfish joint-call \
    --threads ${task.cpus} \
    --report-supporting-reads \
    --sample ${meta.npnNormal}.normal.sawfishDiscover \
    --output-dir ${meta.npnNormal}.normal.sawfishSV 
    
    mv ${meta.npnNormal}.normal.sawfishSV/genotyped.sv.vcf.gz ${meta.prefixNormal}.sawfishSV.vcf.gz

    mv ${meta.npnNormal}.normal.sawfishSV/genotyped.sv.vcf.gz.tbi ${meta.prefixNormal}.sawfishSV.vcf.gz.tbi

   mv ${meta.npnNormal}.normal.sawfishSV/supporting_reads.json.gz ${meta.prefixNormal}.sawfishSV.supporting_reads.json.gz

    mv ${meta.npnNormal}.normal.sawfishSV/samples/*/gc_bias_corrected_depth.bw ${meta.prefixNormal}.sawfishSV.gc_bias_corrected_depth.bw

    mv ${meta.npnNormal}.normal.sawfishSV/samples/*/depth.bw ${meta.prefixNormal}.sawfishSV.depth.bw

    mv ${meta.npnNormal}.normal.sawfishSV/samples/*/copynum.bedgraph ${meta.prefixNormal}.sawfishSV.copynum.bedgraph

    mv ${meta.npnNormal}.normal.sawfishSV/samples/*/copynum.summary.json ${meta.prefixNormal}.sawfishSV.copynum.summary.json

    """
}

process svdb_SawFish {
    tag "$meta.id"
    label "low"
    conda "${params.condaEnvs.svdb}"

    publishDir "${params.lrsStorage}/sawfish/", mode: 'copy',pattern: "*.sawfishSV.hiphase.svdb.vcf*"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/sawFish/"}, mode: 'copy', pattern: "*.sawfishSV.hiphase.svdb.*"
   // publishDir "${meta.id}/TUMORBOARDFILES/DNA/", mode: 'copy', pattern: '*.sawfishSV.hiphase.svdb.vcf*'
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/varSeqImport/germline/"}, mode: 'copy', pattern: '*.sawfishSV.hiphase.svdb.vcf*'

    input:
    tuple val(meta), val(data)
    
    output:
    tuple val(meta), path("*.sawfishSV.hiphase.svdb.*")
    tuple val(meta), path("${meta.prefixNormal}.sawfishSV.hiphase.svdb.AF_below10pct.vcf.gz"),path("${meta.prefixNormal}.sawfishSV.hiphase.svdb.AF_below10pct.vcf.gz.tbi"), emit: sawfishAF10
    script:
    """
    svdb --query \
    --query_vcf ${data.sawfish_vcf} \
    --sqdb ${params.sawfishSvdb} > ${meta.prefixNormal}.sawfishSV.hiphase.svdb.vcf
    
    bgzip ${meta.prefixNormal}.sawfishSV.hiphase.svdb.vcf
    
    bcftools index -t ${meta.prefixNormal}.sawfishSV.hiphase.svdb.vcf.gz

    bcftools view -e 'INFO/FRQ>0.1' ${meta.prefixNormal}.sawfishSV.hiphase.svdb.vcf.gz -Oz -o ${meta.prefixNormal}.sawfishSV.hiphase.svdb.AF_below10pct.vcf.gz

    bcftools index -t ${meta.prefixNormal}.sawfishSV.hiphase.svdb.AF_below10pct.vcf.gz

    """
}

process hiPhase {
    tag "$meta.id"
    label "intermediate"
    conda "${params.condaEnvs.hiphase}"

    publishDir {"${params.outBase(meta)}/alignments/"}, mode: 'copy', pattern: "*.hiphase.ba*"
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/deepVariant/"}, mode: 'copy', pattern: "*.hiphase.deepvariant.*"
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/varSeqImport/germline/"}, mode: 'copy', pattern: '*.hiphase.deepvariant.*'
    //publishDir "${meta.id}/toolsOutputDNA/sawfish_supporting_data/", mode: 'copy', pattern: "*.hiphase.sawfishSV.*"

    input:
    tuple val(meta), val(data), path(vcf), path(sv)
    
    output:
    tuple val(meta), path("${meta.prefixNormal}.hiphase.bam"), path("${meta.prefixNormal}.hiphase.bam.bai"), emit: hiphase_bam_normal                                                

    tuple val(meta), path("${meta.prefixTumor}.hiphase.bam"), path("${meta.prefixTumor}.hiphase.bam.bai"), emit: hiphase_bam_tumor       

    tuple val(meta), path("${meta.prefixNormal}.hiphase.deepvariant.vcf.gz"), path("${meta.prefixNormal}.hiphase.deepvariant.vcf.gz.tbi"), emit: hiphase_dv_vcf

    tuple val(meta), path("${meta.prefixNormal}.hiphase.deepvariant.WES_ROI.vcf.gz"), path("${meta.prefixNormal}.hiphase.deepvariant.WES_ROI.vcf.gz.tbi"), emit: hiphase_dv_roi_vcf

    tuple val(meta), path("${meta.prefixNormal}.hiphase.sawfishSV.vcf.gz"), path("${meta.prefixNormal}.hiphase.sawfishSV.vcf.gz.tbi"), emit: hiphase_sv_vcf
  

    script:
    """
    hiphase \
    --vcf ${vcf[0]} \
    --output-vcf ${meta.prefixNormal}.hiphase.deepvariant.vcf.gz \
    --vcf ${sv[0]} \
    --output-vcf ${meta.prefixNormal}.hiphase.sawfishSV.vcf.gz \
    --bam ${data.bamNormal} \
    --output-bam ${meta.prefixNormal}.hiphase.bam \
    --bam ${data.bamTumor} \
    --output-bam ${meta.prefixTumor}.hiphase.bam \
    --reference ${params.genomeFasta} \
    --threads ${task.cpus} \
    --ignore-read-groups \
    --io-threads ${task.cpus}

    bcftools index -t -f ${meta.prefixNormal}.hiphase.deepvariant.vcf.gz 

    ${params.gatkExec} SelectVariants \
    -R ${params.genomeFasta} \
    -V  ${meta.prefixNormal}.hiphase.deepvariant.vcf.gz \
    -L ${params.roiBed} \
    -O  ${meta.prefixNormal}.hiphase.deepvariant.WES_ROI.vcf.gz

    """
}

process pbCPGtools{
    tag "$meta.prefix"
    label "medium"
    conda "${params.condaEnvs.pbCPGtools}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/methylation/pbCPGtools/"}, mode: 'copy', pattern: "*.methylation.{hap1,hap2,combined}.*"
    //publishDir "${params.lrsStorage}/methylation/2025/${meta.id}/", mode: 'copy', pattern:"*.bed.*"


    input:
    tuple val(meta), val(data)
    
    output:
    tuple val(meta), path("${meta.prefix}.hiphase.methylation*")
    
    script:
    """
    aligned_bam_to_cpg_scores \
    --bam ${data.bam} \
    --output-prefix ${meta.prefix}.hiphase.methylation
    """
}

process methBat{
    tag "$meta.prefix"
    label "medium"
    conda "${params.condaEnvs.methbat}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/methylation/methBatOLD/"}, mode: 'copy'

    input:
    tuple val(meta), path(data)
    
    output:
    tuple val(meta), path("${meta.prefix}.met.*")
    tuple val(meta), path("${meta.prefix}.met.CelltypeEstimate.json"), emit: for_yaml_summary
    script:
    """
    methbat segment \
    --input-prefix ${meta.prefix}.hiphase.methylation \
    --output-prefix ${meta.prefix}.methBatSegments

    methbat profile \
    --input-prefix ${meta.prefix}.hiphase.methylation \
    --input-regions ${params.methBackground} \
    --output-region-profile ${meta.prefix}.met.profile

    methbat deconvolve \
    --input-prefix ${meta.prefix}.hiphase.methylation \
    --atlas-regions ${params.methbatAtlas} \
    --output-estimate ${meta.prefix}.met.CelltypeEstimate.json  
    
    
    """

}

//// WORKINPROGRESS


process methBatNEW_pileup{
    tag "$meta.id"
    label "intermediateCPU"
    conda "${params.condaEnvs.methbatV1}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/methylation/5mC_pileup/"},   mode: 'copy',   pattern: "*.5mC.bed.*"
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/methylation/5mC_bedgraphs/"},   mode: 'copy',   pattern: "*.5mC.bedgraph.*"

    publishDir "${params.lrsStorage}/methylationNEW/5mC_pileup/",   mode: 'copy',   pattern: "*.5mC.bed.*"

  //  publishDir {"${params.outBase(meta)}/specialAnalysis/methylation/5hmC/"},  mode: 'copy',   pattern: "*.5hmC.bed.*"
   // publishDir {"${params.outBase(meta)}/specialAnalysis/methylation/6mA/"},   mode: 'copy',   pattern: "*.6mA.bed.*"

    input:
    tuple val(meta), val(data)
    
    output:
    tuple val(meta), path("*.met.*"), path("*.5mC.bedgraph.*")
    tuple val(meta), path("*.5mC.bed.gz"),  path("*.5mC.bed.gz.tbi"),   emit: met5mC
    tuple val(meta), path("*.5hmC.bed.gz"), path("*.5hmC.bed.gz.tbi"),  emit: met5hmC
    tuple val(meta), path("*.6mA.bed.gz"),  path("*.6mA.bed.gz.tbi"),   emit: met6mA
   
    script:
    """
    methbat pileup \
    --threads ${task.cpus} \
    --input-bam ${data.bam} \
    --output-prefix ${meta.prefix}.met.pileup

    zgrep "Total" ${meta.prefix}.met.pileup.5mC.bed.gz | \
    cut -f 1-3,7 | \
    bgzip > ${meta.prefix}.5mC.bedgraph.gz

    tabix -p bed ${meta.prefix}.5mC.bedgraph.gz

    """
}

process methBatNEW_profile_single {
    tag "$meta.prefix"
    label "low"
    conda "${params.condaEnvs.methbatV1}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/methylation/5mC_profile/"},   mode: 'copy',   pattern: "*.5mC.cpgIslands.profile.tsv"
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/methylation/5mC_CGI_profiles/"}, mode: 'copy', pattern:"*.profile.tsv"
    publishDir "${params.lrsStorage}/methylationNEW/5mC_CGI_profiles/", mode: 'copy', pattern:"*.profile.tsv"
    
    input:
    tuple val(meta), path(data), path(tbi)
    
    output:
    tuple val(meta), path("*.5mC.cpgIslands.profile.tsv")

    script:
    """
    methbat profile \
    --input-regions ${params.methCpGRegions} \
    --input-pileup ${data} \
    --output-region-profile ${meta.prefix}.met.5mC.cpgIslands.profile.tsv
    
    methbat deconvolve \
    --input-pileup ${data} \
    --atlas-regions ${params.methbatAtlas} \
    --output-estimate ${meta.prefix}.met.CelltypeEstimate.json  
        
    
    
    """
}

///////////////////////////////////////////////////////////////////
/////////////////// --- QC processes --- //////////////////////////
///////////////////////////////////////////////////////////////////


process mosdepthROI {
    tag "$meta.prefix"
    label "low"
    conda "${params.condaEnvs.mosdepth}"

    publishDir {"${params.outBase(meta)}/QC/mosdepth/"}, mode: 'copy'

    input: 
    tuple val(meta), val(data)  

    output:
    tuple val(meta), path("${meta.prefix}_roi.*"),emit: mosdepth_roi
    tuple val(meta), path("*.region.dist.txt"), emit:multiqc
    script:
    def callable=params.genome=="hg38" ? "--by ${params.callableRoiBed}" : "--by 1000"
    """
    mosdepth \
    -t ${task.cpus} \
    $callable \
    ${meta.prefix}_roi \
    ${data.bam}
    """
}

process cramino {
    tag "$meta.prefix"
    label "low"
    conda "${params.condaEnvs.cramino}"

    publishDir {"${params.outBase(meta)}/QC/cramino/"}, mode: 'copy'

    input: 
    tuple val(meta), val(data)  // meta: [npn,datatype,sampletype,id], data: [cram,crai]

    output:
    tuple val(meta), path("${meta.prefix}.craminoQC.txt"), emit: for_yaml_summary

    script:
    """
    cramino \
    -t ${task.cpus} \
    --karyotype \
    --phased \
    ${data.bam} > ${meta.prefix}.craminoQC.txt
    """
}




// TO DO MULTIQC
process multiQC {
    
    label "low"
    publishDir {"${params.outBase(meta)}/QC/"}, mode: 'copy'


    conda "${params.condaEnvs.multiqc}"

    input:
    //path(inputfiles)
    tuple val(meta),  path(data)  
    //   path("_fastqc.*").collect().ifEmpty([])
    // path("${meta.prefixTN}.samtools.sample.stats.txt").collect().ifEmpty([])
    // path("bamQC/*").collect().ifEmpty([]) 
    //path("${meta.prefixTN}.picardWGSmetrics.txt").collect().ifEmpty([]) 

    output:
    path ("*MultiQC*.html")

    script:
    """
    multiqc \
    -c ${params.multiqcConfig} \
    -f -q ${launchDir}/${params.outBase(meta)}/ \
    -n ${meta.prefixTN}.MultiQC.DNA.html
    """
}





///////////////////////////////////////////////////////////////////
/////////////////// --- Paired T-N analyses --- ///////////////////
///////////////////////////////////////////////////////////////////




process deepSomatic {
    label "high"
    tag "$meta.id"
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/deepSomatic/"}, mode: 'copy'


    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.prefixTN}.deepSomatic.vcf.gz"), path("${meta.prefixTN}.deepSomatic.vcf.gz.tbi"), emit: vcf_idx

    tuple val(meta), path("${meta.prefixTN}.deepSomatic.vcf.gz"), emit: vcf

    tuple val(meta), path("${meta.prefixTN}.deepSomatic.PASS.vcf.gz"),path("${meta.prefixTN}.deepSomatic.PASS.vcf.gz.tbi"), emit: pcgr_vcf
    
    script:
    """
    singularity run -B ${params.sBind} ${params.simgPath}/${params.deepsomaticImage} run_deepsomatic \
    --model_type=PACBIO \
    --ref=${params.genomeFasta} \
    --reads_normal=${data.bamNormal} \
    --reads_tumor=${data.bamTumor} \
    --sample_name_normal=${meta.npnNormal} \
    --sample_name_tumor=${meta.npnTumor} \
    --output_vcf=${meta.prefixTN}.deepSomatic.vcf.gz \
    --output_gvcf=${meta.prefixTN}.deepSomatic.g.vcf.gz \
    --num_shards=${task.cpus} \
     --logging_dir .

    bcftools view -f PASS ${meta.prefixTN}.deepSomatic.vcf.gz -Oz -o ${meta.prefixTN}.deepSomatic.PASS.vcf.gz
    bcftools index -t ${meta.prefixTN}.deepSomatic.PASS.vcf.gz
    """
}
 //  ##--regions ${params.roiBed} \
process deepSomatic_edits {
    label "low"
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/deepSomatic/"}, mode: 'copy'
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/varSeqImport/"}, mode: 'copy', pattern: '*.normalAdded.*'
    input:
    tuple val(meta), val(data)
    
    output:
    tuple val(meta), path("${meta.prefixTN}.deepSomatic.PASS.normalAdded.vcf.gz"), emit: vcf
    tuple val(meta), path("${meta.prefixTN}.deepSomatic.PASS.normalAdded.vcf.gz"), path("${meta.prefixTN}.deepSomatic.PASS.normalAdded.vcf.gz.tbi"), emit:vcf_idx
    
    script:
    """
    bcftools view -h -f PASS "${data}" > header.tmp

    awk 'BEGIN{OFS="\\t"}
        /^#CHROM/ {print \$0 "\\t${meta.npnNormal}"; next}
        /^[^#]/ {next}
        {print}
    ' header.tmp > header.modified.tmp


    bcftools view -H -f PASS "${data}" | \
    awk 'BEGIN{OFS="\\t"}
        {
            split(\$9, fmt_fields, ":")
            fake_normal=""
            for(i=1; i<=length(fmt_fields); i++) {
                if(fmt_fields[i]=="GT") fake_normal = fake_normal "0/0"
                else if(fmt_fields[i]=="GQ") fake_normal = fake_normal "."
                else if(fmt_fields[i]=="DP") fake_normal = fake_normal "0"
                else if(fmt_fields[i]=="AD") fake_normal = fake_normal "0,0"
                else if(fmt_fields[i]=="VAF") fake_normal = fake_normal "."
                else if(fmt_fields[i]=="PL") fake_normal = fake_normal "."
                else fake_normal = fake_normal "."
                if(i < length(fmt_fields)) fake_normal = fake_normal ":"
            }
            print \$0 "\\t" fake_normal
        }
    ' > variants.modified.tmp
    cat header.modified.tmp variants.modified.tmp | bgzip -c > ${meta.prefixTN}.deepSomatic.PASS.normalAdded.vcf.gz
    tabix -p vcf ${meta.prefixTN}.deepSomatic.PASS.normalAdded.vcf.gz
    """
}


/* 

IF EOF BGZF ERROR FROM HIPHASE:
samtools reheader -P <(samtools view -H file.bam) file.bam > fixed.bam

*/

process severus {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.severus}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/severus_somaticSV/"}, mode: 'copy'

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.prefixTN}.severus/"), emit: severusDir
    tuple val(meta),path("${meta.prefixTN}.severusSomaticSV.vcf"),emit:vcf

    script:
    """
    severus \
    --target-bam ${data.bamTumor} \
    --target-sample ${meta.npnTumor} \
    --control-bam ${data.bamNormal} \
    --control-sample ${meta.npnNormal} \
    --vntr-bed ${params.severusVntrBed} \
    --phasing-vcf ${data.dv_vcf} \
    --threads ${task.cpus} \
    --use-supplementary-tag \
    --out-dir ${meta.prefixTN}.severus

    mv ${meta.prefixTN}.severus/somatic_SVs/severus_somatic.vcf ${meta.prefixTN}.severusSomaticSV.vcf    
    """

}

process severus_edits {
    label "low"
    tag "$meta.id"
    
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/severus_somaticSV/"}, mode: 'copy'
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/varSeqImport/"}, mode: 'copy', pattern: '*.normalAdded.*'
    
    input:
    tuple val(meta), path(data) // severus output vcf

    output:
    tuple val(meta), path("${meta.prefixTN}.severusSomaticSV.normalAdded.vcf.gz"),emit:vcf

    tuple val(meta), path("${meta.prefixTN}.severusSomaticSV.normalAdded.vcf.gz"),path("${meta.prefixTN}.severusSomaticSV.normalAdded.vcf.gz.tbi"),emit:vcf_idx
    //tuple val(meta), path("${meta.prefixTN}.severusSomaticSV.BEDPE.bed"), emit:bedpe

    script:
    """
    bcftools view -h "${data}" \
    | awk 'BEGIN{OFS="\\t"} /^#CHROM/{\$0=\$0 "\\t${meta.npnNormal}"} {print}' > header_with_normal.txt
    
     bcftools view -H "${data}" \
      | awk 'BEGIN{OFS="\\t"}
        {
          split(\$9,fmt,":");
          fake="";
          for(i=1;i<=length(fmt);i++){
            if(fmt[i]=="GT")  fake=fake "0/0";
            else if(fmt[i]=="AD") fake=fake "0,0";
            else if(fmt[i]=="DP") fake=fake "0";
            else fake=fake ".";
            if(i<length(fmt)) fake=fake ":";
          }
          print \$0 "\\t" fake;
        }' > body_with_normal.txt

    cat header_with_normal.txt body_with_normal.txt > ${meta.prefixTN}.severusSomaticSV.normalAdded.vcf

    cat header_with_normal.txt body_with_normal.txt | bgzip -c > ${meta.prefixTN}.severusSomaticSV.normalAdded.vcf.gz
    tabix -p vcf ${meta.prefixTN}.severusSomaticSV.normalAdded.vcf.gz
    """
    
}
//    bash ${params.hrdetect_bedpe_script}/ ${meta.prefixTN}.severusSomaticSV.normalAdded.vcf.gz > ${meta.prefixTN}.severusSomaticSV.BEDPE.bed
process cobalt {
    // COBALT 3.0 (cobalt_30, --latestVersions) needs -ref_genome_version; COBALT 1.16 (hmftools/) does not take it.
    // Make the flag unconditional when cobalt_30 becomes the production env.
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.cobalt}"
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/hmftools/"}, mode: 'copy'
  
    input: 
    tuple val(meta), val(data)

    output: 
    tuple val(meta), path("cobalt/"), emit: cobaltDir
    
    script:
    """
    cobalt "-Xmx16G" \
    -reference ${meta.npnNormal} \
    -reference_bam ${data.bamNormal} \
    -tumor ${meta.npnTumor} \
    -tumor_bam ${data.bamTumor} \
    -ref_genome ${params.genomeFasta} \
    -output_dir cobalt \
    -threads ${task.cpus} \
    -gc_profile ${params.hmftoolsDataDir}/copy_number/GC_profile.1000bp.38.cnp${params.latestVersions ? ' -ref_genome_version 38' : ''}

    """
}
//    mv cobalt/${meta.npnTumor}.cobalt.gc.median.tsv cobalt/${meta.prefixTN}.cobalt.gc.median.tsv

process amber {
    label "medium"
    tag "$meta.id"
    conda "${params.condaEnvs.amber}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/hmftools/"}, mode: 'copy'

    input: 
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("amber/"), emit: amberDir
    tuple val(meta), path("amber/*.qc"), path("amber/*.baf.tsv.gz"),emit: for_yaml_summary   
    script:
    """
    amber "-Xmx16G" \
    -reference ${meta.npnNormal} \
    -reference_bam ${data.bamNormal} \
    -tumor ${meta.npnTumor} \
    -tumor_bam ${data.bamTumor} \
    -ref_genome ${params.genomeFasta} \
    -output_dir amber \
    -threads ${task.cpus} \
    -ref_genome_version 38 \
    -loci ${params.hmftoolsDataDir}/copy_number/GermlineHetPon.38.vcf.gz
    """
}
//    #mv amber/${meta.npnTumor}.amber.qc  amber/${meta.prefixTN}.amber.qc

// PURPLE. purpleArgs: extra arguments (cna_fit box for the constrained second pass, "" otherwise).
// passTag: 'final' = the run the pipeline uses (published as before, incl. TUMORBOARDFILES);
//          'pass1' = first pass when params.cnaSecondPass is on (published to hmftools/purple_pass1/ only);
//          'shadow' = boxed rerun for comparison when params.cnaShadowPass is on and cnaSecondPass off
//                     (published to hmftools/purple_shadow_pass2/ only, read by no other process).
process purple {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.purple}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/hmftools/${passTag == 'pass1' ? 'purple_pass1/' : passTag == 'shadow' ? 'purple_shadow_pass2/' : ''}"}, mode: 'copy'
    //publishDir "${meta.id}/TUMORBOARDFILES/DNA/", mode: 'copy', pattern: "*.purity.tsv"
    //publishDir "${meta.id}/TUMORBOARDFILES/varSeqImport/", mode: 'copy', pattern: "*.segment.tsv"
    publishDir {"${params.outBase(meta)}/${passTag == 'pass1' ? 'toolsOutputDNA/hmftools/purple_pass1/tumorboard' : passTag == 'shadow' ? 'toolsOutputDNA/hmftools/purple_shadow_pass2/tumorboard' : 'TUMORBOARDFILES'}/varSeqImport/"}, mode: 'copy', pattern: "*.cnv.somatic.tsv"
    publishDir {"${params.outBase(meta)}/${passTag == 'pass1' ? 'toolsOutputDNA/hmftools/purple_pass1/tumorboard' : passTag == 'shadow' ? 'toolsOutputDNA/hmftools/purple_shadow_pass2/tumorboard' : 'TUMORBOARDFILES'}/plots/"}, mode: 'copy', pattern: "*.{html,png}"
    //publishDir "${outputDir}/${meta.id}/TUMORBOARDFILES/DNA/", mode: 'copy', pattern: "*.circos.png"
    //publishDir "${meta.id}/TUMORBOARDFILES/DNA/", mode: 'copy', pattern: "*.driver.catalog.somatic.tsv"


    input:
    tuple val(meta), path(amber), path(cobalt), path(somatic_sv), path(somatic_smallvar), val(purpleArgs), val(passTag)

    output:
    tuple val(meta), path("purple/"), emit: purpleDir
    tuple val(meta), path("purple/${meta.prefixTN}.purple.cnv.somatic.tsv"), emit: purple_pass_for_hrd
    path("${meta.prefixTN}.*")
    tuple val(meta), path("${meta.prefixTN}.purple.cnv.somatic.forPCGR.txt"), emit:cna_for_pcgr
    tuple val(meta), path("purple/${meta.prefixTN}.purple.purity.tsv"), path("purple/${meta.prefixTN}.purple.driver.catalog.somatic.tsv"), path("purple/${meta.prefixTN}.purple.cnv.somatic.tsv"), emit: for_yaml_summary
    tuple val(meta), path("purple/"), path("${meta.prefixTN}.purple.cnv.somatic.forPCGR.txt"), emit: for_promote
    script:
    """
    purple "-Xmx16G" \
    -reference ${meta.npnNormal} \
    -tumor ${meta.npnTumor} \
    -ref_genome ${params.genomeFasta} \
    -output_dir purple \
    -threads ${task.cpus} \
    -ref_genome_version 38 \
    -somatic_sv_vcf ${somatic_sv} \
    -somatic_vcf ${somatic_smallvar} \
    -gc_profile ${params.hmftoolsDataDir}/copy_number/GC_profile.1000bp.38.cnp \
    -ensembl_data_dir ${params.hmftoolsDataDir}/common/ensembl_data/ \
    -amber ${amber} \
    -cobalt ${cobalt} \
    -driver_gene_panel ${params.hmftoolsDataDir}/common/DriverGenePanel.38.tsv \
    -somatic_hotspots ${params.hmftoolsDataDir}/variants/KnownHotspots.somatic.38.vcf.gz \
    -circos ${params.condaEnvs.purple}bin/circos ${purpleArgs}


    mv purple/${meta.npnTumor}.purple.cnv.somatic.tsv purple/${meta.prefixTN}.purple.cnv.somatic.tsv
    mv purple/${meta.npnTumor}.purple.qc purple/${meta.prefixTN}.purple.qc
    mv purple/${meta.npnTumor}.purple.purity.tsv purple/${meta.prefixTN}.purple.purity.tsv
    mv purple/plot/${meta.npnTumor}.circos.png purple/${meta.prefixTN}.purple.PASS.circos.png

    mv purple/${meta.npnTumor}.purple.sv.vcf.gz purple/${meta.prefixTN}.purple.sv.vcf.gz
    mv purple/${meta.npnTumor}.purple.sv.vcf.gz.tbi purple/${meta.prefixTN}.purple.sv.vcf.gz.tbi

    mv purple/${meta.npnTumor}.purple.somatic.vcf.gz purple/${meta.prefixTN}.purple.somatic.vcf.gz
    mv purple/${meta.npnTumor}.purple.somatic.vcf.gz.tbi purple/${meta.prefixTN}.purple.somatic.vcf.gz.tbi
    
    mv purple/${meta.npnTumor}.purple.driver.catalog.somatic.tsv purple/${meta.prefixTN}.purple.driver.catalog.somatic.tsv

    mv purple/${meta.npnTumor}.purple.segment.tsv purple/${meta.prefixTN}.purple.segment.tsv

    cp purple/${meta.prefixTN}.* .

    cut -f 1,2,3,15,16 ${meta.prefixTN}.purple.cnv.somatic.tsv > ${meta.prefixTN}.purple.cnv.somatic.forPCGR.txt
    sed -i "1 s/majorAlleleCopyNumber/nMajor/;s/minorAlleleCopyNumber/nMinor/;s/chromosome/Chromosome/;s/start/Start/;s/end/End/" ${meta.prefixTN}.purple.cnv.somatic.forPCGR.txt
    """

}

process owl_msi {
    label "low"
    tag "$meta.id"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/owl_MSI/"}, mode: 'copy'

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("*.txt"), emit: owl_msi
    tuple val(meta), path("*.owl-scores.txt"), emit: for_yaml_summary
    script:
    """
    ${params.owlBin} profile \
    --bam ${data.bam} \
    --regions ${params.owlMarkers} \
    --sample ${meta.npn} > ${meta.prefix}.owlMSI.txt

    ${params.owlBin} score \
    --file ${meta.prefix}.owlMSI.txt \
    --prefix ${meta.prefix}_MSI
    """
}

process hrd_scores {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.sigrap02}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/hrd_scores_sigrap/"}, mode: 'copy'

    input:
    tuple val(meta), path(data)
    // data.deepSomaticVCF  : deepSomatic PASS VCF (from deepSomatic_edits)
    // data.severusVCF      : severus somatic SV VCF (from severus_edits)

    output:
    tuple val(meta), path("${meta.prefixTN}.HRdetect.sigrap.json.gz"),        emit: hrdetect_json
    tuple val(meta), path("${meta.prefixTN}.CHORD.sigrap.json.gz"),           emit: chord_json

    tuple val(meta), path("${meta.prefixTN}.mutationalPattern/"),             emit: mutpat_dir
    tuple val(meta), path("${meta.prefixTN}_snv2020.json.gz"),                emit: snv2020_json
    tuple val(meta), path("${meta.prefixTN}_snv2015.json.gz"),                emit: snv2015_json
    tuple val(meta), path("${meta.prefixTN}_indel.json.gz"),                  emit: indel_json
    tuple val(meta), path("${meta.prefixTN}_dbs.json.gz"),                    emit: dbs_json



    script:
    def (deepSomaticVCF, severusVCF,purpleCNV) = data

    """

    sigrap.R hrdetect \
    --sample ${meta.prefixTN} \
    --snv $deepSomaticVCF \
    --sv $severusVCF \
    --cnv $purpleCNV \
    --out ${meta.prefixTN}.HRdetect.sigrap.json.gz

    sigrap.R chord \
    --sample ${meta.prefixTN} \
    --snv $deepSomaticVCF \
    --sv $severusVCF \
    --out ${meta.prefixTN}.CHORD.sigrap.json.gz

    sigrap.R mutpat \
    --sample ${meta.prefixTN} \
    --snv $deepSomaticVCF \
    --out ${meta.prefixTN}.mutationalPattern

    mv ${meta.prefixTN}.mutationalPattern/sigs/snv2020.json.gz ${meta.prefixTN}_snv2020.json.gz
    mv ${meta.prefixTN}.mutationalPattern/sigs/snv2015.json.gz ${meta.prefixTN}_snv2015.json.gz
    mv ${meta.prefixTN}.mutationalPattern/sigs/indel.json.gz ${meta.prefixTN}_indel.json.gz
    mv ${meta.prefixTN}.mutationalPattern/sigs/dbs.json.gz ${meta.prefixTN}_dbs.json.gz
    """
}

process scarhrd_purple {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.scarhrd}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/scarHRD/"}, mode: 'copy'

    input:
    tuple val(meta), path(purpleCNV)
    // purpleCNV: purple *.purple.cnv.somatic.tsv (from purple.out.purple_pass_for_hrd)

    output:
    tuple val(meta), path("${meta.prefixTN}.purple.scarHRD.txt"),         emit: scarhrd_full
    tuple val(meta), path("${meta.prefixTN}.purple.scarHRD.summary.txt"), emit: for_yaml_summary

    script:
    """
    Rscript ${params.scarhrdR} \
        --input  $purpleCNV \
        --sample ${meta.npnTumor} \
        --out    ${meta.prefixTN}.purple
    """
}

/*
process scarhrd_wakhan {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.scarhrd}"
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/scarHRD/"}, mode: 'copy'

    input:
    tuple val(meta), path(wakhanVCF)

    output:
    tuple val(meta), path("${meta.prefixTN}.wakhan.scarHRD.txt"),         emit: scarhrd_full
    tuple val(meta), path("${meta.prefixTN}.wakhan.scarHRD.summary.txt"), emit: for_yaml_summary

    script:
    def wakhanPloidy = meta.wakhanPloidy ?: 'NA'
    def mincnq = params.scarhrdWakhanMinCNQ ? "--min-cnq ${params.scarhrdWakhanMinCNQ}" : ""
    """
    python3 ${params.wakhanScarhrdPy} \
        --vcf ${wakhanVCF} \
        --sample ${meta.npnTumor} \
        --out ${meta.prefixTN}.wakhan.scarHRD_input.tsv \
        ${mincnq}

    Rscript ${params.scarhrdR} \
        --input  ${meta.prefixTN}.wakhan.scarHRD_input.tsv \
        --sample ${meta.npnTumor} \
        --out    ${meta.prefixTN}.wakhan \
        --source table \
        --ploidy ${wakhanPloidy}
    """
}
*/

/* scarHRD on the Wakhan haplotype BEDs (v2 converter).
   Runs alongside scarhrd_wakhan (v1, integers VCF) — different input
   segmentation, so the two are NOT expected to agree. */
process scarhrd_wakhan_bed {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.scarhrd}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/scarHRD/"}, mode: 'copy'

    input:
    tuple val(meta), path(bedHP1), path(bedHP2)

    output:
    tuple val(meta), path("${meta.prefixTN}.wakhanBED.scarHRD.txt"),
                     path("${meta.prefixTN}.wakhanBED.segmentationReport.json"), emit: for_yaml_summary
    tuple val(meta), path("${meta.prefixTN}.wakhanBED.scarHRD_input.tsv"),   emit: seg_table
    tuple val(meta), path("${meta.prefixTN}.wakhanBED.scarHRD_filters.txt"), emit: filter_report
    tuple val(meta), path("${meta.prefixTN}.wakhanBED.dropped.bed"),         emit: dropped_bed
    tuple val(meta), path("${meta.prefixTN}.wakhanBED.segmentationReport.json"), emit: summary_json
    script:
    def wakhanPloidy = meta.wakhanPloidy ?: 'NA'
    def mincnq = params.scarhrdWakhanBedMinCNQ     != null ? "--min-cnq ${params.scarhrdWakhanBedMinCNQ}"          : ""
    def mincov = params.scarhrdWakhanBedMinCovFrac != null ? "--min-cov-frac ${params.scarhrdWakhanBedMinCovFrac}" : ""
    def minlen = params.scarhrdWakhanBedMinSegLen  != null ? "--min-length ${params.scarhrdWakhanBedMinSegLen}"    : ""
    def excl   = (params.scarhrdWakhanBedExcludeBeds ?: []).collect { return "--exclude-bed ${it}" }.join(' ')
    """
    python3 ${params.wakhanScarhrdBedPy} \
        --bed-hp1     ${bedHP1} \
        --bed-hp2     ${bedHP2} \
        --sample      ${meta.npnTumor} \
        --out         ${meta.prefixTN}.wakhanBED.scarHRD_input.tsv \
        --report      ${meta.prefixTN}.wakhanBED.scarHRD_filters.txt \
        --dropped-bed ${meta.prefixTN}.wakhanBED.dropped.bed \
        --report-json ${meta.prefixTN}.wakhanBED.segmentationReport.json \
        ${excl} ${mincnq} ${mincov} ${minlen}

    Rscript ${params.scarhrdR} \
        --input  ${meta.prefixTN}.wakhanBED.scarHRD_input.tsv \
        --sample ${meta.npnTumor} \
        --out    ${meta.prefixTN}.wakhanBED \
        --source table \
        --ploidy ${wakhanPloidy}
    """
}



process pcgr_v212_deepSomatic {
    tag "$meta.id"
    label 'medium'
    conda "${params.condaEnvs.pcgr212}"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/PCGR212/"}, mode: 'copy', pattern: "*.pcgr.*"
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/"},mode: 'copy', pattern:"*.html"

    input:
    tuple val(meta),  path(data)        //meta, data: [vcf,idx,cna],

    output:
    path("*.pcgr.*")
    tuple val(meta), path("${meta.id}_pcgr212.pcgr.*.xlsx"), emit: for_yaml_summary
    script:

    //def rnaexp=!params.skipRNA       ? "--input_rna_expression ${data[2]}" : ""
    """

    pcgr \
    --input_vcf ${data[0]} \
    --refdata_dir ${params.pcgrDataDir} \
    --output_dir . \
    --vep_dir ${params.pcgrVepDir} \
    --genome_assembly ${params.pcgrAssembly} \
    --sample_id ${meta.id}_pcgr212 \
    --min_mutations_signatures 100 \
    --all_reference_signatures \
    --estimate_tmb \
    --tmb_display coding_non_silent \
    --estimate_msi \
    --exclude_dbsnp_nonsomatic \
    --assay WGS \
    --input_cna ${data[2]} \
    --pcgrr_conda ${params.condaEnvs.pcgrr212} \
    --estimate_signatures \
    --tumor_site ${meta.pcgr}
    """
}

// TMB without PCGR (TEST PHASE, params.tmbParallel): VEP with PCGR 2.1.2's cache and pick settings, then tmb.py
// counts TMB the way PCGR does (picked consequence, coding non-silent, 34 Mb). Runs next to PCGR for comparison.
process tmb_vep {
    label "medium"
    tag "$meta.id"
    conda "${params.condaEnvs.pcgr212}"     // PCGR 2.1.2 env: ensembl-vep 112

    input:
    tuple val(meta), path(vcf), path(idx)

    output:
    tuple val(meta), path("${meta.prefixTN}.tmb.vep.vcf.gz"), emit: vcf

    script:
    // the flags that decide PCGR's picked consequence (pcgr/vep.py 2.1.2); annotation-only flags left out
    """
    vep --offline --cache --dir ${params.pcgrVepDir} --cache_version 112 --assembly GRCh38 \
        --fasta ${params.tmbVepFasta ?: params.genomeFasta} --check_ref \
        --format vcf --vcf --compress_output bgzip --no_stats --fork ${params.tmbVepForks} --buffer_size 500 \
        --symbol --mane --canonical --appris --biotype --tsl --ccds --failed 1 --dont_skip --allele_number \
        --flag_pick_allele_gene --pick_order mane_select,mane_plus_clinical,canonical,biotype,ccds,rank,tsl,appris,length \
        --species homo_sapiens --force_overwrite --quiet \
        --input_file ${vcf} --output_file ${meta.prefixTN}.tmb.vep.vcf.gz
    """
}

process tmb_calc {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"   // python3 + pandas + python-calamine (PCGR xlsx comparison)

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/tmb/"}, mode: 'copy'

    input:
    tuple val(meta), path(vepVcf), path(pcgrXlsx)

    output:
    tuple val(meta), path("${meta.prefixTN}.tmb.json"),         emit: json
    tuple val(meta), path("${meta.prefixTN}.tmb.variants.tsv"), emit: tsv

    script:
    """
    python3 ${params.tmbPy} \
        --vcf        ${vepVcf} \
        --sample     ${meta.prefixTN} \
        --out        ${meta.prefixTN}.tmb \
        --pcgr-xlsx  ${pcgrXlsx}
    """
}

process collect_clinical_summary {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"  // needs pyyaml, pandas, python-calamine

    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/"}, mode: 'copy', pattern: "*.clinical_summaryDNA.html"
    publishDir {"${params.outBase(meta)}/summaryFiles/"}, mode: 'copy', pattern: "*.clinical_summaryDNA.*"
   
    publishDir "${params.lrsStorage}/clinicalSummaries/dna/json/", mode: 'copy', pattern: "*.clinical_summaryDNA.json"
    publishDir "${params.lrsStorage}/clinicalSummaries/dna/yaml/", mode: 'copy', pattern: "*.clinical_summaryDNA.yaml"

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.prefixTN}.clinical_summaryDNA.yaml"), emit: yaml
    tuple val(meta), path("${meta.prefixTN}.clinical_summaryDNA.json"), emit: json
    tuple val(meta), path("${meta.prefixTN}.clinical_summaryDNA.html"), emit: html
    script:
    def cnaJ = data.cnaJson       ? "--cna-consensus-json ${data.cnaJson}"   : ""
    def mcJ  = data.methclassJson ? "--methclass-json ${data.methclassJson}" : ""
    """
    python3 ${params.somaticDnaSummaryPy} \
        --pcgr-code          ${meta.pcgr} \
        --case-id            ${meta.id} \
        --npn-tumor          ${meta.npnTumor} \
        --npn-normal         ${meta.npnNormal} \
        --gender             ${meta.gender} \
        --genome-version     ${params.genomeVersion} \
        --amber              ${data.amberQC} \
        --cramino-tumor      ${data.cramino_t} \
        --cramino-normal     ${data.cramino_n} \
        --owl-tumor          ${data.owl_t} \
        --owl-normal         ${data.owl_n} \
        --purple-drivers     ${data.purple_driver} \
        --purple-purity      ${data.purple_purity} \
        --cnv-plot-png       ${data.cnv_plot} \
        --pcgr-xlsx          ${data.pcgr} \
        --met-tumor          ${data.methbat_t} \
        --met-normal         ${data.methbat_n} \
        --wakhan             ${data.wakhan} \
        --hrdetect-json      ${data.hrdetectJson} \
        --chord-json         ${data.chordJson} \
        --scarhrd-purple     ${data.scarhrd} \
        --scarhrd-wakhan     ${data.scarhrd_wakhan_txt} \
        --scarhrd-wakhan-report-json ${data.scarhrd_wakhan_json} \
        --mutpattern-snv2020 ${data.snv2020Json} \
        --mutpattern-snv2015 ${data.snv2015Json} \
        --mutpattern-indel   ${data.indelJson} \
        --mutpattern-dbs     ${data.dbsJson} \
        --cosmic-groups      ${params.cosmicGroups} \
        --html-template      ${params.somaticDnaSummaryHtml} \
        ${cnaJ} ${mcJ} \
        --output             ${meta.prefixTN}.clinical_summaryDNA
    """
}
//  --chord              ${data.chord} \
process purple_genome_view {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.somaticSummaryEnv}"  // needs pyyaml, pandas, python-calamine
   
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/plots/"}, mode: 'copy'

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("${meta.prefixTN}.purple_genome_view.html"), emit: html
    tuple val(meta), path("${meta.prefixTN}.purple_genome_view.png"),  emit: png

    script:
    """
    python3 ${params.somaticScripts}/purple_genome_view_v1.py \
        --cnv   ${data.purple_cnv} \
        --amber ${data.amberBAF} \
        --out   ${meta.prefixTN}.purple_genome_view.html \
        --png   ${meta.prefixTN}.purple_genome_view.png \
        --title "${meta.id} · ${params.genomeVersion}" \
        --dpi 180
    """
}

// Wakhan 0.5 (params.condaEnvs.wakhan). Output: solution_<ploidy>_<purity>_<conf>/integer_profile.{bed,vcf,html}
// per solution, solution_rank_N links, solutions_ranks.tsv. 0.5 writes both haplotypes into one boundary-aligned
// integer_profile.bed; every row keeps its parent segment's values, so the per-haplotype BEDs of Wakhan <= 0.4.4
// (<genome-name>_<ploidy>_<purity>_<conf>_copynumbers_segments_HP_1/2.bed) are rebuilt losslessly next to it.
// cna_consensus, somatic_circos and the scarHRD converter keep reading those. On HCC1395, COLO829 and HG008,
// 0.5 and 0.4.4 gave identical solutions and segments (2026-12-16).
def wakhanSplitHP(outDir, genomeName) {
    """
    find ${outDir} -name integer_profile.bed -path '*/solution_[0-9]*' | while read -r bed; do
        d=\$(dirname "\$bed")
        tag=\$(basename "\$d"); tag=\${tag#solution_}
        awk -F'\\t' -v OFS='\\t' \\
            -v o1="\$d/${genomeName}_\${tag}_copynumbers_segments_HP_1.bed" \\
            -v o2="\$d/${genomeName}_\${tag}_copynumbers_segments_HP_2.bed" '
            BEGIN { h = "#chr\\tstart\\tend\\tcoverage\\tcopynumber_state\\tconfidence\\tsvs_breakpoints_ids"; print h > o1; print h > o2 }
            /^#/  { next }
                  { print \$1, \$2, \$3, \$4, \$5, \$6, \$10 > o1; print \$1, \$2, \$3, \$7, \$8, \$9, \$10 > o2 }' "\$bed"
    done
    """
}

process wakhan {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.wakhan}"  // Wakhan 0.5; needs pyyaml, pandas, python-calamine, bgzip/tabix
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/"}, mode: 'copy'

    input:
    tuple val(meta), val(data)

    output:
    tuple val(meta), path("wakhan/"), emit: wakhanDir
    tuple val(meta), path("wakhan/${meta.prefixTN}.wakhan.solutions_ranks.tsv"), emit: wakhanTSV
    tuple val(meta),
          path("${meta.prefixTN}.wakhan_*_copynumbers_segments_HP_1.bed"),
          path("${meta.prefixTN}.wakhan_*_copynumbers_segments_HP_2.bed"), emit: cnBed     // rank 1 (scarHRD)

    script:
    """
    wakhan all \
    --target-bam ${data.bamTumor} \
    --reference ${params.genomeFasta} \
    --threads ${task.cpus} \
    --normal-phased-vcf ${data.dv_vcf} \
    --breakpoints ${data.severusVCF} \
    --use-sv-haplotypes \
    --pdf-enable \
    --ploidy-range ${params.wakhanPloidyRange} \
    --purity-range ${params.wakhanPurityRange} \
    --genome-name ${meta.prefixTN}.wakhan \
    --out-dir-plots wakhan

    mv wakhan/solutions_ranks.tsv wakhan/${meta.prefixTN}.wakhan.solutions_ranks.tsv
    ${wakhanSplitHP('wakhan', "${meta.prefixTN}.wakhan")}
    cp wakhan/solution_rank_1/*_copynumbers_segments_HP_[12].bed .
    """
}

// Wakhan second pass (cna_consensus >= 2.0.7, params.cnaWakhanPass2): Wakhan rerun with its purity/ploidy search
// limited to the cna_fit box (padded). For cna_consensus' agreement columns, the circos Wakhan track and, when
// cna_consensus compared against it, the tumorboard VCF/plot (wakhan_tumorboard). scarHRD and the summary keep
// reading pass 1.
process wakhan_pass2 {
    label "high"
    tag "$meta.id"
    conda "${params.condaEnvs.wakhan}"
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/"}, mode: 'copy'

    input:
    tuple val(meta), val(data), val(purityRange), val(ploidyRange)

    output:
    tuple val(meta), path("wakhan_pass2/"), emit: wakhanDir

    script:
    """
    wakhan all \
    --target-bam ${data.bamTumor} \
    --reference ${params.genomeFasta} \
    --threads ${task.cpus} \
    --normal-phased-vcf ${data.dv_vcf} \
    --breakpoints ${data.severusVCF} \
    --use-sv-haplotypes \
    --ploidy-range ${ploidyRange} \
    --purity-range ${purityRange} \
    --genome-name ${meta.prefixTN}.wakhan_pass2 \
    --out-dir-plots wakhan_pass2

    mv wakhan_pass2/solutions_ranks.tsv wakhan_pass2/${meta.prefixTN}.wakhan_pass2.solutions_ranks.tsv
    echo -e "purity_range\t${purityRange}\nploidy_range\t${ploidyRange}" > wakhan_pass2/${meta.prefixTN}.wakhan_pass2.ranges.tsv
    ${wakhanSplitHP('wakhan_pass2', "${meta.prefixTN}.wakhan_pass2")}
    """
}

// Tumorboard Wakhan files: the integer-CN VCF (bgzipped + tabix) for VarSeq and the solution's CN plot. Taken from
// the Wakhan solution cna_consensus compared against (pass 1, or the constrained pass 2 when that is the one at the
// chosen fit); without one (older JSON, no solution at the fit), pass-1 rank 1. The file name carries
// <ploidy>_<purity>_<conf> and pass1/pass2. When cna_consensus matched the solution as the same profile in the other
// doubling state (scale != 1), its copy numbers are Wakhan's own, i.e. x scale off the chosen fit: noted in the
// VCF header.
process wakhan_tumorboard {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.wakhan}"   // python3 + bgzip/tabix
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/varSeqImport/"}, mode: 'copy', pattern: "*.integer.vcf.gz*"
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/plots/"},        mode: 'copy', pattern: "*.integer_profile.{html,pdf}"

    input:
    tuple val(meta), val(data)          // data: cnaJson, wakhanDir, wakhanPass2Dir (null without pass 2)

    output:
    tuple val(meta), path("${meta.prefixTN}.wakhan.*.integer.vcf.gz"), path("${meta.prefixTN}.wakhan.*.integer.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.prefixTN}.wakhan.*.integer_profile.*"), emit: plots, optional: true

    script:
    """
    export CNA_JSON='${data.cnaJson}' WK1='${data.wakhanDir}' WK2='${data.wakhanPass2Dir ?: ''}'
    mapfile -t S < <(python3 - <<'PY'
import glob, json, os
wc = json.load(open(os.environ["CNA_JSON"])).get("wakhan_comparison") or {}
roots = {1: os.environ["WK1"], 2: os.environ.get("WK2", "")}
src = None
if wc.get("repo"):
    root = roots.get(int(wc.get("pass") or 1), "")
    name = os.path.basename(str(wc["repo"]).rstrip("/"))
    name = name if name.startswith("solution_") else "solution_" + name
    hits = glob.glob(os.path.join(root, "**", name, "integer_profile.vcf"), recursive=True) if root else []
    if hits:
        src = sorted(hits, key=len)[0]
        p, scale = int(wc.get("pass") or 1), wc.get("scale")
        note = "pass=%d,rank=%s,scale=%s,how=%s" % (p, wc.get("rank"), scale, wc.get("how"))
if src is None:
    src = os.path.join(roots[1], "solution_rank_1", "integer_profile.vcf")
    p, scale, note = 1, 1.0, "pass=1,rank=1,fallback=no cna_consensus Wakhan comparison solution"
tag = os.path.basename(os.path.dirname(os.path.realpath(src)))
print(src)
print("pass%d" % p)
print(tag[len("solution_"):] if tag.startswith("solution_") else tag)
print(note)
print("" if scale in (None, 1, 1.0) else "%g" % float(scale))
PY
    )
    [ -s "\${S[0]:-}" ] || { echo "Wakhan integer_profile.vcf not found: \${S[0]:-none}" >&2; exit 1; }
    out=${meta.prefixTN}.wakhan.\${S[2]}.\${S[1]}
    # Wakhan writes POS 0 for segments starting at a chromosome start: set to 1 (VCF is 1-based; tabix warns)
    awk -F'\t' -v OFS='\t' -v l1="##cnaConsensus_wakhanSolution=\${S[3]}" -v sc="\${S[4]}" '
        !/^#/ && \$2 == 0 { \$2 = 1 }
        /^#CHROM/ { print l1
                    if (sc != "") print "##cnaConsensus_wakhanNote=Copy numbers are Wakhan own; cna_consensus matched this solution as the same profile in the other doubling state (x" sc " vs the chosen fit)" }
                  { print }' "\${S[0]}" > \$out.integer.vcf
    bgzip \$out.integer.vcf
    tabix -p vcf \$out.integer.vcf.gz

    d=\$(dirname "\${S[0]}")
    for ext in html pdf; do
        [ -e "\$d/integer_profile.\$ext" ] && cp "\$d/integer_profile.\$ext" \$out.integer_profile.\$ext || true
    done
    """
}


process alignmentLinks_tumorboard {
    label 'low'
    tag  "$meta.id"

    input:
    tuple val(meta), val(bamName), val(baiName)

    output:
    tuple val(meta), val(bamName), emit: linked   // token; keeps it in the DAG

    script:
    def realDir = "${launchDir}/${params.outBase(meta)}/alignments"
    def tbDir   = "${launchDir}/${params.outBase(meta)}/${params.tumorboardAlignSubdir}"
    """
    mkdir -p '${tbDir}'
    for f in '${bamName}' '${baiName}'; do
        rel=\$(realpath -ms --relative-to='${tbDir}' "${realDir}/\$f")
        ln -sf "\$rel" "${tbDir}/\$f"
    done
    """
}

// cnaSecondPass on, cna_fit says no second pass needed: pass 1 is the final PURPLE run. Re-emit its outputs
// under the 'final' publish locations (identical files, same names and channel shapes as process purple).
process purple_promote {
    label "low"
    tag "$meta.id"

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/hmftools/"}, mode: 'copy'
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/varSeqImport/"}, mode: 'copy', pattern: "*.cnv.somatic.tsv"
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/plots/"}, mode: 'copy', pattern: "*.{html,png}"

    input:
    tuple val(meta), path(pass1Dir, stageAs: 'pass1'), path(forPcgr, stageAs: 'pass1_forPCGR.txt')

    output:
    tuple val(meta), path("purple/"), emit: purpleDir
    tuple val(meta), path("purple/${meta.prefixTN}.purple.cnv.somatic.tsv"), emit: purple_pass_for_hrd
    path("${meta.prefixTN}.*")
    tuple val(meta), path("${meta.prefixTN}.purple.cnv.somatic.forPCGR.txt"), emit: cna_for_pcgr
    tuple val(meta), path("purple/${meta.prefixTN}.purple.purity.tsv"), path("purple/${meta.prefixTN}.purple.driver.catalog.somatic.tsv"), path("purple/${meta.prefixTN}.purple.cnv.somatic.tsv"), emit: for_yaml_summary
    script:
    """
    cp -rL pass1 purple
    cp purple/${meta.prefixTN}.* .
    cp -L pass1_forPCGR.txt ${meta.prefixTN}.purple.cnv.somatic.forPCGR.txt
    """
}

// cna_consensus 2.0 fitter on PURPLE's first pass: fit JSON, the box for a constrained second pass
// (purple_args.txt: PURPLE arguments or NONE), and the BAM-derived evidence caches reused by cna_consensus.
process cna_fit {
    label "medium"
    tag "$meta.id"
    conda "${params.condaEnvs.integration}"     // somaticSummaryEnv: python3 + numpy + scipy + matplotlib + pysam

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/cnaConsensus/"}, mode: 'copy'

    input:
    tuple val(meta), val(data)      // data: purpleDir, vcf, metTumor, bamTumor

    output:
    tuple val(meta), path("${meta.prefixTN}.cnaFit.fit.json"),          emit: json
    tuple val(meta), path("${meta.prefixTN}.cnaFit.purple_args.txt"),   emit: purple_args
    tuple val(meta), path("${meta.prefixTN}.cnaFit.phased_snvs.tsv"),   emit: phased, optional: true
    tuple val(meta), path("${meta.prefixTN}.cnaFit.hapblocks.tsv"),     emit: hapblocks, optional: true

    script:
    def bam  = (params.cnaUseTumorBam && data.bamTumor) ? "--tumor-bam ${data.bamTumor}" : ""
    def metT = data.metTumor ? "--met-tumor ${data.metTumor}" : ""
    """
    python3 ${params.cnaConsensusPy} fit \
        --sample      ${meta.prefixTN} \
        --out         ${meta.prefixTN}.cnaFit \
        --purple-dir  ${data.purpleDir} \
        --vcf         ${data.vcf} \
        ${bam} ${metT} ${params.cnaFitArgs ?: ''}
    """
}

process cna_consensus {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.integration}"     // somaticSummaryEnv: python3 + numpy + matplotlib (+ pysam for the BAM)

    // meta.cnaShadow (cnaShadowPass, comparison only): everything under cnaConsensus/shadow_pass2/, nothing in TUMORBOARDFILES
    publishDir {"${params.outBase(meta)}/toolsOutputDNA/cnaConsensus/${meta.cnaShadow ? 'shadow_pass2/' : ''}"}, mode: 'copy'
    publishDir {"${params.outBase(meta)}/${meta.cnaShadow ? 'toolsOutputDNA/cnaConsensus/shadow_pass2/tumorboard' : 'TUMORBOARDFILES/cna'}/"}, mode: 'copy', pattern: "*.cnaConsensus.{html,json,genes.tsv}"

    input:
    tuple val(meta), val(data)      // data: purpleDir, wakhanDir, vcf, metNormal, metTumor, bamTumor, fitJson, phasedTsv, purplePass, wakhanPass2Dir

    output:
    tuple val(meta), path("${meta.prefixTN}.cnaConsensus.json"),                                                  emit: json
    tuple val(meta), path("${meta.prefixTN}.cnaConsensus.segments.tsv"), path("${meta.prefixTN}.cnaConsensus.genes.tsv"), emit: tables
    tuple val(meta), path("${meta.prefixTN}.cnaConsensus.html"),                                                  emit: html
    tuple val(meta), path("${meta.prefixTN}.cnaConsensus.phased_snvs.tsv"),                                       emit: phased, optional: true

    script:
    def metT   = data.metTumor  ? "--met-tumor ${data.metTumor}"   : ""
    def metN   = data.metNormal ? "--met-normal ${data.metNormal}" : ""
    // phased SNV counts: from cna_fit's cache when it wrote one (the BAM is read once), else from the BAM
    def bam    = data.phasedTsv ? "--phased-tsv ${data.phasedTsv}"
               : ((params.cnaUseTumorBam && data.bamTumor) ? "--tumor-bam ${data.bamTumor}" : "")
    def scoreP = params.cnaScorePhased ? "--score-phased" : ""
    def fit    = data.fitJson ? "--fit-json ${data.fitJson} --purple-pass ${data.purplePass ?: 1}" : ""
    def wak2   = data.wakhanPass2Dir ? "--wakhan-pass2-dir ${data.wakhanPass2Dir}" : ""     // cna_consensus >= 2.0.7
    """
    python3 ${params.cnaConsensusPy} run \\
        --sample      ${meta.prefixTN} \\
        --out         ${meta.prefixTN}.cnaConsensus \\
        --sex         ${meta.gender} \\
        --pcgr-code   ${meta.pcgr} \\
        --purple-dir  ${data.purpleDir} \\
        --wakhan-dir  ${data.wakhanDir} \\
        --vcf         ${data.vcf} \\
        --genelist    ${params.cnaGenelist} \\
        --rules       ${params.cnaRulesTsv} \\
        ${metT} ${metN} ${bam} ${scoreP} ${fit} ${wak2}
    """
}

process somatic_circos {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.circos}"      // python3 (+ playwright/chromium for PNG/SVG)

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/somaticCircos/"}, mode: 'copy'
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/plots/"},        mode: 'copy', pattern: "*.somaticCircos.{html,png}"

    input:
    tuple val(meta), val(data)      // data: cnaJson, cnaSegments, cnaGenes, purpleDir, wakhanDir, amberBAF, vcf, svVcf, wakhanPass2Dir

    output:
    tuple val(meta), path("${meta.prefixTN}.somaticCircos.html"), emit: html
    tuple val(meta), path("${meta.prefixTN}.somaticCircos.json"), emit: json
    tuple val(meta), path("${meta.prefixTN}.somaticCircos.png"),  emit: png, optional: true
    tuple val(meta), path("${meta.prefixTN}.somaticCircos.svg"),  emit: svg, optional: true

    script:
    def wak2 = data.wakhanPass2Dir ? "--wakhan-pass2-dir ${data.wakhanPass2Dir}" : ""     // somatic_circos >= 0.1.7
    """
    # Chromium for the PNG/SVG is installed inside circosEnv (playwright install chromium)
    export PLAYWRIGHT_BROWSERS_PATH=\${PLAYWRIGHT_BROWSERS_PATH:-\$CONDA_PREFIX/ms-playwright}

    python3 ${params.somaticCircosPy} \\
        --sample       ${meta.prefixTN} \\
        --out          ${meta.prefixTN}.somaticCircos \\
        --sex          ${meta.gender} \\
        --cna-json     ${data.cnaJson} \\
        --cna-segments ${data.cnaSegments} \\
        --cna-genes    ${data.cnaGenes} \\
        --genelist     ${params.cnaGenelist} \\
        --purple-dir   ${data.purpleDir} \\
        --wakhan-dir   ${data.wakhanDir} \\
        --amber-baf    ${data.amberBAF} \\
        --vcf          ${data.vcf} \\
        --sv-vcf       ${data.svVcf} \\
        --static       ${params.somaticCircosStatic} ${wak2}
    """
}

process methclass {
    label "low"
    tag "$meta.id"
    conda "${params.condaEnvs.integration}"     // somaticSummaryEnv: python3 + numpy (+ pysam: tabix block fetch)

    publishDir {"${params.outBase(meta)}/toolsOutputDNA/methClass/"},    mode: 'copy'
    publishDir {"${params.outBase(meta)}/TUMORBOARDFILES/methclass/"},   mode: 'copy', pattern: "*.methclass.{html,json}"

    input:
    tuple val(meta), val(data)      // data: met5mC (tumor 5mC pileup bed.gz; its .tbi sits next to it)

    output:
    tuple val(meta), path("${meta.prefixTN}.methclass.json"), emit: json
    tuple val(meta), path("${meta.prefixTN}.methclass.tsv"),  emit: tsv
    tuple val(meta), path("${meta.prefixTN}.methclass.html"), emit: html

    script:
    // TEST PHASE: methylation tumor-type classification against TCGA 450K profiles (lrsCustomTools methclass).
    // The corrected run gives the primary call; the raw run is shown for comparison. Not in the clinical summary.
    def code = meta.pcgr?.toString()?.trim()
    def pcgr = (code ==~ /\d+/) ? "--pcgr-code ${code}" : ""      // no code (NA, empty): ranking without the site rank
    """
    python3 ${params.methclassPy} classify \\
        --reference    ${params.methclassReference} \\
        --build-report ${params.methclassBuildReport} \\
        --thresholds   ${params.methclassThresholds} \\
        --pileup       ${data.met5mC} \\
        --sample-id    ${meta.prefixTN} \\
        --prefix       ${meta.prefixTN} \\
        ${pcgr}
    """
}































































/*
process pbmm2_align {
    errorStrategy 'ignore'
    tag "$meta.id"
   // publishDir "${meta.id}/alignments/", mode: 'copy',pattern: '*.{bam,bai}'
    //publishDir "${params.outdir}/${runfolder_basename}/fastq_symlinks/", mode: 'link', pattern:'*.{fastq,fq}.gz'
    cpus 24
    maxForks 8
    conda "${params.condaEnvs.pbmm2}"

    input:
    tuple val(meta), path(data)
    
    output:
    tuple val(meta), path("${meta.prefix}.pbmm2.bam"), path("${meta.prefix}.pbmm2*bai"),  emit: bam
    
    script:
    """
    pbmm2 align \
    --preset HIFI \
    --sort \
    --num-threads ${task.cpus} \
    --bam-index BAI \
    --sample ${meta.npn} \
    ${params.genomeMmi} \
    ${data[0]} \
    ${meta.prefix}.pbmm2.bam
    """
}




## Working with val(data) setup

process deepvariant{
    errorStrategy 'ignore'
    tag "$meta.id"
    publishDir {"${params.outBase(meta)}/deepVariant/"}, mode: 'copy'
    //publishDir "${params.lrsStorage}/variants/2025/deepVariant/gvcf", mode: 'copy', pattern: "*.deepVariant.g.vcf.*"    
    cpus 32
    maxForks 5

    input:
    tuple val(meta), val(data) // data from joined ch: [bamN:bamNormal,baiN:baiNormal,bamT:bamTumor,baiT:baiTumor] access as e.g. "data.bamN" 

    output:
    tuple val(meta), path("${meta.npnNormal}.${params.genomeVersion}.deepVariant.vcf.gz"),path("${meta.npnNormal}.${params.genomeVersion}.deepVariant.vcf.gz.tbi"), emit: dv_vcf
    tuple val(meta), path("${meta.npnNormal}.${params.genomeVersion}.deepVariant.g.vcf.gz"), emit: dv_gvcf    
    //path("${meta.npnNormal}.deepvariant.vcf_stats_report.txt")
    """
    singularity run -B ${params.sBind} ${params.simgPath}/deepvariant180.sif /opt/deepvariant/bin/run_deepvariant \
    --model_type=PACBIO \
    --ref=${params.genomeFasta} \
    --reads=${data.bamN} \
    --output_vcf=${meta.npnNormal}.${params.genomeVersion}.deepVariant.vcf.gz \
    --output_gvcf=${meta.npnNormal}.${params.genomeVersion}.deepVariant.g.vcf.gz \
    --num_shards=${task.cpus}
    """    
}


process sawFish2{
    tag "$meta.id"
    errorStrategy 'ignore'
    cpus 16
    maxForks 5
    //publishDir "${params.lrsStorage}/structuralVariants/2025/sawfish/", mode: 'copy', pattern:"*.sawfishSV.vcf.*"

    publishDir {"${params.outBase(meta)}/CNV_and_SV/sawfish/"}, mode: 'copy', pattern: "*.sawfishSV.*"


    conda '/lnx01_data3/shared/programmer/miniconda3/envs/sawfish2/'

    input:
    tuple val(meta), val(data)
    
    output:
    tuple val(meta), path("*.sawfishSV.*")

    tuple val(meta), path("${meta.prefixNormal}.sawfishSV.vcf.gz"), path("${meta.prefixNormal}.sawfishSV.vcf.gz.tbi"), emit:sv_vcf

    script:
    """
    sawfish discover \
    --threads ${task.cpus} \
    --ref ${params.genomeFasta} \
    --bam ${data.bamN} \
    --cnv-excluded-regions ${params.sawfishExcludeRegions} \
    --output-dir ${meta.id}.sawfishDiscover 

    sawfish joint-call \
    --threads ${task.cpus} \
    --sample ${meta.id}.sawfishDiscover \
    --output-dir ${meta.id}.germline.sawfishSV 
    
    mv ${meta.id}.germline.sawfishSV/genotyped.sv.vcf.gz ${meta.prefixNormal}.sawfishSV.vcf.gz

    mv ${meta.id}.germline.sawfishSV/genotyped.sv.vcf.gz.tbi ${meta.prefixNormal}.sawfishSV.vcf.gz.tbi
    """
}





*/
