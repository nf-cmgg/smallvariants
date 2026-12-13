process MERGE_BEDS {
    tag "$meta.id"
    label 'process_medium'

    conda "bioconda::bedtools=2.31.1"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7df273d12f0c4d8539440b68876edf39b739cb78bb806418c5b5d057fe11bdbd/data' :
        'community.wave.seqera.io/library/bedtools:2.31.1--7c4ce4cb07c09ee4' }"

    input:
    tuple val(meta), path(bed, stageAs: "?/*")
    tuple val(meta2), path(fai)

    output:
    tuple val(meta), path("${prefix}.bed"), emit: bed
    tuple val("${task.process}"), val('bedtools'), eval("bedtools --version | sed -e 's/bedtools v//g'"), emit: versions_bedtools, topic: versions
    tuple val("${task.process}"), val('sort'), eval("sort --version |& sed -n '1s/sort (GNU coreutils) //p'"), emit: versions_sort, topic: versions

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def sort_mem = task.memory ? "${Math.max(128, (task.memory.mega * 0.5).intValue())}M" : "2G"
    """
    find -L . -mindepth 2 -maxdepth 2 -type f | while IFS= read -r FILE; do
        gzip -cdf "\$FILE"
    done \\
    | awk -v fai="${fai}" '
        BEGIN {
            OFS = "\\t"
            while ((getline line < fai) > 0) {
                split(line, f, "\\t")
                if (f[1] != "") rank[f[1]] = ++n
            }
            close(fai)
        }
        !/^(#|track|browser|[[:space:]]*\$)/ {
            r = (\$1 in rank) ? rank[\$1] : n + 1
            print r, \$1, \$2, \$3
        }
    ' \\
    | LC_ALL=C sort -k1,1n -k2,2 -k3,3n -T . -S ${sort_mem} --parallel=${task.cpus} \\
    | cut -f2-4 \\
    | bedtools merge ${args} \\
    > ${prefix}.bed
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bed
    """
}
