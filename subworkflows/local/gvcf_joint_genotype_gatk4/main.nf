//
// GENOTYPE
//

include { MERGE_BEDS             } from '../../../modules/local/merge_beds'
include { SPLIT_BED_INTERVALS    } from '../../../modules/local/split_bed_intervals'

include { GATK4_GENOMICSDBIMPORT } from '../../../modules/nf-core/gatk4/genomicsdbimport/main'
include { GATK4_GENOTYPEGVCFS    } from '../../../modules/nf-core/gatk4/genotypegvcfs/main'
include { BCFTOOLS_QUERY         } from '../../../modules/nf-core/bcftools/query/main'

include { VCF_CONCAT_BCFTOOLS    } from '../vcf_concat_bcftools/main'

workflow GVCF_JOINT_GENOTYPE_GATK4 {
    take:
        ch_gvcfs        // channel: [mandatory] [ val(meta), path(gvcf), path(tbi) ] => The GVCFs
        ch_fasta        // channel: [mandatory] [ path(fasta) ] => fasta reference
        ch_fai          // channel: [mandatory] [ path(fai) ] => fasta reference index
        ch_dict         // channel: [mandatory] [ path(dict) ] => sequence dictionary
        ch_dbsnp        // channel: [optional]  [ path(dbsnp) ] => The VCF containing the dbsnp variants
        ch_dbsnp_tbi    // channel: [optional]  [ path(dbsnp_tbi) ] => The index of the dbsnp VCF
        only_merge      // boolean: Only run until the merging of the VCFs
        scatter_count   // integer: The amount of times each file should be scattered

    main:

    def ch_vcfs = channel.empty()

    //
    // Discover called intervals per family and split into single-interval shards
    //

    BCFTOOLS_QUERY(
        ch_gvcfs,
        [],
        [],
        []
    )

    def ch_merge_beds_input = BCFTOOLS_QUERY.out.output
        .map { meta, bed ->
            def new_meta = meta.subMap(["family", "family_samples", "caller"]) + [id: meta.family]
            [ groupKey(new_meta, meta.family_samples.tokenize(",").size()), bed ]
        }
        .groupTuple()
        .map { meta, beds -> [ meta.getGroupTarget(), beds ] }

    MERGE_BEDS(
        ch_merge_beds_input,
        ch_fai
    )
    def ch_beds = MERGE_BEDS.out.bed

    SPLIT_BED_INTERVALS(
        ch_beds.map { meta, bed -> [ meta, bed, scatter_count ] },
        ch_fai
    )

    //
    // Group GVCFs per family and build a GATK --sample-name-map per family
    //

    def ch_family_gvcfs = ch_gvcfs
        .map { meta, gvcf, tbi ->
            def new_meta = meta.subMap(["family", "family_samples", "caller"]) + [id: meta.family]
            [ groupKey(new_meta, meta.family_samples.tokenize(",").size()), meta.sample, gvcf, tbi ]
        }
        .groupTuple()
        .map { meta, samples, gvcfs, tbis ->
            def family_meta = meta.getGroupTarget()
            def key = "${family_meta.family}.${family_meta.caller}" as String
            [ key, family_meta, samples, gvcfs, tbis ]
        }

    def ch_sample_maps = ch_family_gvcfs
        .map { key, _meta, samples, gvcfs, _tbis ->
            def lines = [samples, gvcfs].transpose()
                .collect { sample, gvcf -> "${sample}\t${gvcf.name}" }
                .join("\n")
            [ "${key}.sample_map.tsv", lines ]
        }
        .collectFile(newLine: true)
        .map { sample_map ->
            def key = sample_map.name.replaceFirst(/\.sample_map\.tsv$/, '')
            [ key, sample_map ]
        }

    //
    // Create one GenomicsDB workspace per single-interval shard
    //

    def ch_sharded_inputs = ch_family_gvcfs
        .join(ch_sample_maps, failOnDuplicate: true, failOnMismatch: true)
        .map { _key, family_meta, _samples, gvcfs, tbis, sample_map ->
            [ family_meta, [sample_map] + gvcfs, tbis ]
        }
        .join(SPLIT_BED_INTERVALS.out.beds, failOnDuplicate: true, failOnMismatch: true)
        .map { meta, gvcfs_with_map, tbis, beds ->
            def bed_list = beds instanceof List ? beds : [beds]
            def new_meta = meta + [split_count: bed_list.size()]
            [ new_meta, gvcfs_with_map, tbis, bed_list ]
        }
        .transpose(by: 3)
        .multiMap { meta, gvcfs_with_map, tbis, bed ->
            def shard_meta = meta + [
                id: bed.baseName,
                multi_contig: bed.name.endsWith('.multi.bed')
            ]
            genomicsdb: [ shard_meta, gvcfs_with_map, tbis, bed, [], [] ]
            bed:        [ shard_meta, bed ]
        }

    GATK4_GENOMICSDBIMPORT(
        ch_sharded_inputs.genomicsdb,
        false,
        false,
        true
    )

    if (!only_merge) {

        //
        // Genotype each sharded GenomicsDB 1:1 with its interval BED
        //

        def ch_genotypegvcfs_input = GATK4_GENOMICSDBIMPORT.out.genomicsdb
            .join(ch_sharded_inputs.bed, failOnDuplicate: true, failOnMismatch: true)
            .map { meta, genomicsdb, bed ->
                [ meta, genomicsdb, [], bed, [] ]
            }

        GATK4_GENOTYPEGVCFS(
            ch_genotypegvcfs_input,
            ch_fasta,
            ch_fai,
            ch_dict,
            ch_dbsnp,
            ch_dbsnp_tbi
        )

        def ch_gather_inputs = GATK4_GENOTYPEGVCFS.out.vcf
            .join(GATK4_GENOTYPEGVCFS.out.tbi, failOnDuplicate: true, failOnMismatch: true)
            .map { meta, vcf, tbi ->
                def clean_meta = meta - meta.subMap(["multi_contig"])
                [ clean_meta, vcf, tbi ]
            }

        //
        // Combine the genotyped VCFs from each family back together
        //

        VCF_CONCAT_BCFTOOLS(
            ch_gather_inputs
        )
        ch_vcfs = VCF_CONCAT_BCFTOOLS.out.vcfs
    }

    def ch_genomicsdb = GATK4_GENOMICSDBIMPORT.out.genomicsdb
        .map { meta, genomicsdb ->
            def clean_meta = meta - meta.subMap(["multi_contig", "split_count"])
            [ clean_meta, genomicsdb ]
        }

    emit:
    vcfs       = ch_vcfs       // [ val(meta), path(vcf), path(tbi) ]
    genomicsdb = ch_genomicsdb // [ val(meta), path(genomicsdb) ]
    beds       = ch_beds       // [ val(meta), path(bed) ]
}
