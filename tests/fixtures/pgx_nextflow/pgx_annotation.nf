/*
 * Test fixture for scripts/pgx_compare/rerun_pgx_nextflow.py.
 * PGX_GVCF and the PGX_ANNOTATE workflow are copied from the production
 * modules/pgx_annotation.nf (2026-12-11); the other processes keep their
 * names, inputs, outputs and publishDir but run stub commands.
 */

process PGX_STELLARPGX {
    label 'process_medium'
    container "${params.sif_dir}/stellarpgx_graphtyper2.5.1.sif"
    containerOptions "${params.apptainer_base_opts}"
    publishDir "${params.out_dir}/${sample_id}/07_pgx", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id),
          path("${sample_id}.stellarpgx.tsv"),
          emit: stellarpgx_ch

    script:
    """
    printf "GENE\\tDIPLOTYPE\\nCYP2D6\\t*1/*10\\n" > ${sample_id}.stellarpgx.tsv
    """
}

process PGX_HLA_EXTRACT {
    label 'process_high'
    container "${params.sif_dir}/samtools_1.23.1.sif"
    containerOptions "${params.apptainer_base_opts}"

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id),
          path("${sample_id}.hla_reads.fastq"),
          emit: hla_fastq_ch

    script:
    """
    echo "@r1" > ${sample_id}.hla_reads.fastq
    """
}

// ──────────────────────────────────────────────────────────────
// Process 3a：GATK HaplotypeCaller（BAM → PGx 位點 gVCF）
// ──────────────────────────────────────────────────────────────
//   - -ip 20 = PharmCAT 官方建議 padding；--max-mnp-distance 1 避免相鄰 SNP 合併成 MNP

process PGX_GVCF {

    label 'process_medium'

    container "${params.sif_dir}/gatk_4.6.2.0.sif"

    containerOptions "${params.apptainer_base_opts}"

    input:
    tuple val(sample_id), val(pipeline_type), path(snv_vcf), path(snv_tbi), path(bam), path(bai)

    output:
    tuple val(sample_id), val(pipeline_type),
          path("${sample_id}.pharmcat.vcf.gz"),
          path("${sample_id}.pharmcat.vcf.gz.tbi"),
          emit: gvcf_ch

    script:
    """
    echo "[PGX_GVCF] ${sample_id}：GATK HaplotypeCaller（PharmCAT PGx 位點）" >&2

    gatk --java-options "-Xmx${task.memory.toGiga()}g" HaplotypeCaller \
        -R ${params.ref_fasta} \
        -I ${bam} \
        -O ${sample_id}.raw.vcf.gz \
        -L ${params.pharmcat_positions} \
        --alleles ${params.pharmcat_positions} \
        -ip 20 \
        --max-mnp-distance 1 \
        --output-mode EMIT_ALL_ACTIVE_SITES \
        --sample-name ${sample_id}

    # QUAL="inf" → "99"（PharmCAT VCF parser 不接受 inf）
    bcftools view ${sample_id}.raw.vcf.gz \
        | awk -F'\t' 'BEGIN{OFS="\t"} /^#/{print; next} \$6=="inf"{\$6="99"; print} \$6!="inf"{print}' \
        | bgzip -c > ${sample_id}.pharmcat.vcf.gz

    tabix -p vcf ${sample_id}.pharmcat.vcf.gz

    COUNT=\$(bcftools view -H ${sample_id}.pharmcat.vcf.gz | wc -l)
    echo "[PGX_GVCF] ${sample_id} 完成（\$COUNT 位點）" >&2
    """
}


process PGX_OPTITYPE {
    label 'process_medium'
    container "${params.sif_dir}/optitype_1.3.5.sif"
    containerOptions "${params.apptainer_base_opts} --no-home --home /tmp"
    publishDir "${params.out_dir}/${sample_id}/07_pgx", mode: 'copy'

    input:
    tuple val(sample_id), path(hla_fastq)

    output:
    tuple val(sample_id),
          path("${sample_id}.optitype.tsv"),
          emit: optitype_ch

    script:
    """
    printf "GENE\\tALLELE_1\\tALLELE_2\\tSOURCE\\nHLA-A\\t*11:01\\t*11:01\\tOptiType\\n" > ${sample_id}.optitype.tsv
    """
}

process PGX_PHARMCAT {
    label 'process_medium'
    container "${params.sif_dir}/pharmcat_3.2.0.sif"
    containerOptions "${params.apptainer_base_opts}"
    publishDir "${params.out_dir}/${sample_id}/07_pgx", mode: 'copy'

    input:
    tuple val(sample_id),
          path(snv_vcf), path(snv_tbi),
          val(stellarpgx_path),
          val(optitype_path)

    output:
    tuple val(sample_id),
          path("${sample_id}.pharmcat.report.json"),
          path("${sample_id}.outside_calls.tsv"),
          emit: pharmcat_ch

    script:
    """
    printf "CYP2D6\\t*1/*10\\n" > ${sample_id}.outside_calls.tsv
    fake_pharmcat ${snv_vcf} > ${sample_id}.pharmcat.report.json
    """
}

process PGX_MTRN1 {
    label 'process_low'
    container "${params.sif_dir}/tertiary_python_1.0.0.sif"
    containerOptions "${params.apptainer_base_opts}"

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id),
          path("${sample_id}.mtrn1.vcf.gz"),
          path("${sample_id}.mtrn1.vcf.gz.tbi"),
          emit: mtrn1_vcf_ch

    script:
    """
    touch ${sample_id}.mtrn1.vcf.gz ${sample_id}.mtrn1.vcf.gz.tbi
    """
}

process PGX_PARSE {
    label 'process_low'
    container "${params.sif_dir}/tertiary_python_1.0.0.sif"
    containerOptions "${params.apptainer_base_opts}"
    publishDir "${params.out_dir}/${sample_id}/07_pgx", mode: 'copy'

    input:
    tuple val(sample_id), val(pipeline_type),
          path(pharmcat_json),
          path(outside_calls_tsv),
          path(mito_tsv, stageAs: "mito_input.tsv"),
          path(mtrn1_vcf, stageAs: "mtrn1_input.vcf.gz"),
          path(mtrn1_tbi, stageAs: "mtrn1_input.vcf.gz.tbi")

    output:
    tuple val(sample_id),
          path("${sample_id}.pgx.tsv"),
          emit: pgx_tsv_ch

    script:
    """
    fake_parse ${pharmcat_json} mito_input.tsv > ${sample_id}.pgx.tsv
    """
}

// ──────────────────────────────────────────────────────────────
// 組合 workflow（供 main_tertiary.nf 呼叫）
// ──────────────────────────────────────────────────────────────

workflow PGX_ANNOTATE {

    take:
    pgx_wgs_vcf_ch  // tuple(sample_id, pipeline_type, snv_vcf, snv_tbi, bam, bai)  ← WGS 樣本
    pgx_wes_vcf_ch  // WES 有 BAM：tuple(sid, ptype, vcf, tbi, bam, bai)
                    // WES 無 BAM：tuple(sid, ptype, vcf, tbi)
    mito_tsv_ch     // tuple(sample_id, mito_tsv)                                    ← 全樣本
    dragen_targeted_ch  // tuple(sid, targeted.json)：DRAGEN 原生 PGx 判讀；非 DRAGEN 傳 Channel.empty()

    main:

    def no_file = file("NO_FILE")

    wes_with_bam_ch = pgx_wes_vcf_ch.filter { vals -> vals.size() == 6 }
    all_bam_ch = pgx_wgs_vcf_ch.mix(wes_with_bam_ch)
    PGX_GVCF(all_bam_ch)

    mtrn1_bam_ch = all_bam_ch
        .map { sid, ptype, vcf, tbi, bam, bai -> tuple(sid, bam, bai) }
    PGX_MTRN1(mtrn1_bam_ch)

    if (params.run_pgx_cyp2d6) {
        bam_only_ch = pgx_wgs_vcf_ch
            .map { sid, ptype, vcf, tbi, bam, bai -> tuple(sid, bam, bai) }
        PGX_STELLARPGX(bam_only_ch)
        stellarpgx_out_ch = PGX_STELLARPGX.out.stellarpgx_ch
    } else {
        stellarpgx_out_ch = pgx_wgs_vcf_ch
            .map { sid, ptype, vcf, tbi, bam, bai -> tuple(sid, no_file) }
    }

    if (params.run_pgx_hla) {
        bam_hla_ch = pgx_wgs_vcf_ch
            .map { sid, ptype, vcf, tbi, bam, bai -> tuple(sid, bam, bai) }
        PGX_HLA_EXTRACT(bam_hla_ch)
        PGX_OPTITYPE(PGX_HLA_EXTRACT.out.hla_fastq_ch)
        optitype_out_ch = PGX_OPTITYPE.out.optitype_ch
    } else {
        optitype_out_ch = pgx_wgs_vcf_ch
            .map { sid, ptype, vcf, tbi, bam, bai -> tuple(sid, no_file) }
    }

    wgs_pharmcat_ch = PGX_GVCF.out.gvcf_ch
        .join(pgx_wgs_vcf_ch.map { sid, ptype, vcf, tbi, bam, bai -> tuple(sid, "wgs_marker") })
        .map { sid, ptype, gvcf, tbi, marker -> tuple(sid, gvcf, tbi) }
        .join(stellarpgx_out_ch)
        .join(optitype_out_ch)
        .map { sid, vcf, tbi, spgx, opty -> tuple(sid, vcf, tbi, spgx, opty) }

    wes_bam_pharmcat_ch = PGX_GVCF.out.gvcf_ch
        .join(wes_with_bam_ch.map { sid, ptype, vcf, tbi, bam, bai -> tuple(sid, "wes_marker") })
        .map { sid, ptype, gvcf, tbi, marker -> tuple(sid, gvcf, tbi, no_file, no_file) }

    wes_noBAM_pharmcat_ch = pgx_wes_vcf_ch
        .filter { vals -> vals.size() == 4 }
        .map { sid, ptype, vcf, tbi -> tuple(sid, vcf, tbi, no_file, no_file) }

    PGX_PHARMCAT(
        wgs_pharmcat_ch
            .mix(wes_bam_pharmcat_ch)
            .mix(wes_noBAM_pharmcat_ch)
    )

    all_ptype_ch = pgx_wgs_vcf_ch
        .map { sid, ptype, vcf, tbi, bam, bai -> tuple(sid, ptype) }
        .mix(pgx_wes_vcf_ch.map { vals -> tuple(vals[0], vals[1]) })

    parse_input_ch = all_ptype_ch
        .join(PGX_PHARMCAT.out.pharmcat_ch)
        .join(mito_tsv_ch.ifEmpty(Channel.empty()), remainder: true)
        .join(PGX_MTRN1.out.mtrn1_vcf_ch)
        .map { vals ->
            def sid      = vals[0]
            def ptype    = vals[1]
            def json     = vals[2]
            def ocall    = vals[3]
            def mito     = (vals.size() > 4 && vals[4] != null) ? vals[4] : no_file
            def mtrn1vcf = vals[5]
            def mtrn1tbi = vals[6]
            tuple(sid, ptype, json, ocall, mito, mtrn1vcf, mtrn1tbi)
        }

    PGX_PARSE(parse_input_ch)

    ch_cmp_py = file("${params.scripts_dir}/compare_dragen_pgx.py")
    PGX_DRAGEN_CONCORDANCE(
        PGX_PARSE.out.pgx_tsv_ch.join(dragen_targeted_ch),
        ch_cmp_py
    )
    ch_pgx_final = PGX_PARSE.out.pgx_tsv_ch
        .join(PGX_DRAGEN_CONCORDANCE.out.pgx_tsv_ch, remainder: true)
        .map { vals -> tuple(vals[0], (vals.size() > 2 && vals[2]) ? vals[2] : vals[1]) }

    emit:
    pgx_tsv_ch = ch_pgx_final
}

process PGX_DRAGEN_CONCORDANCE {
    label 'process_low'
    container "${params.sif_dir}/tertiary_python_1.0.0.sif"
    containerOptions "${params.apptainer_base_opts}"
    publishDir "${params.out_dir}/${sample_id}/07_pgx", mode: 'copy'

    input:
    tuple val(sample_id), path(pgx_in, stageAs: "input.pgx.tsv"), path(targeted_json)
    path cmp_py

    output:
    tuple val(sample_id), path("${sample_id}.pgx.tsv"), emit: pgx_tsv_ch

    script:
    """
    cp input.pgx.tsv ${sample_id}.pgx.tsv
    """
}
