include { VCFANNO            } from '../../../modules/nf-core/vcfanno/main'

workflow VCF_DBSNP_VCFANNO {
    take:
        ch_input             // channel: [mandatory] [ val(meta), path(vcf), path(tbi), ] => VCF files to be annotated
        ch_dbsnp             // channel: [optional]  [ val(meta), path(vcf) ] => the dbnsp vcf file
        ch_dbsnp_tbi         // channel: [optional]  [ val(meta), path(tbi) ] => the dbsnp vcf index file

    main:
    def ch_vcfanno_toml = ch_dbsnp
        .map { _meta, dbsnp -> file("${projectDir}/assets/dbsnp.toml").text.replace("DBSNP_FILE", dbsnp.name) }
        .collectFile(name: 'dbsnp.toml')
        .first()

    def ch_vcfanno_resources = ch_dbsnp.map { _meta, dbsnp -> dbsnp }
        .combine(ch_dbsnp_tbi.map { _meta, tbi -> tbi })
        .collect()

    VCFANNO(
        ch_input.map { meta, vcf, tbi -> [ meta, vcf, tbi, [] ] },
        ch_vcfanno_toml,
        [],
        ch_vcfanno_resources
    )

    def ch_vcfs = VCFANNO.out.vcf
        .join(VCFANNO.out.tbi, failOnDuplicate:true, failOnMismatch:true)

    emit:
    vcfs = ch_vcfs          // channel: [ val(meta), path(vcf), path(tbi) ]
}
