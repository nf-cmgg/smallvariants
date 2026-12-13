process SPLIT_BED_INTERVALS {
    tag "${meta.id}"
    label 'process_single'

    conda "bioconda::bedtools=2.31.1"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7d/7df273d12f0c4d8539440b68876edf39b739cb78bb806418c5b5d057fe11bdbd/data'
        : 'community.wave.seqera.io/library/bedtools:2.31.1--7c4ce4cb07c09ee4'}"

    input:
    tuple val(meta), path(bed), val(count)
    tuple val(meta2), path(fai)

    output:
    tuple val(meta), path("${prefix}.*.bed"), emit: beds
    tuple val("${task.process}"), val('awk'), eval("awk --version 2>&1 | sed -n '1s/^[^0-9]*\\([0-9][0-9.]*\\).*/\\1/p'"), emit: versions_awk, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    awk -v fai="${fai}" -v target="${count}" -v prefix="${prefix}" '
        BEGIN {
            OFS = "\\t"
            if (target < 1) target = 1
            while ((getline line < fai) > 0) {
                split(line, f, "\\t")
                if (f[1] != "") {
                    fai_len[f[1]] = f[2] + 0
                    if (first_contig == "") first_contig = f[1]
                }
            }
            close(fai)
        }
        !/^(#|track|browser|[[:space:]]*\$)/ && NF >= 3 {
            c = \$1
            s = \$2 + 0
            e = \$3 + 0
            if (e <= s) next
            if (!(c in seen)) {
                seen[c] = 1
                contig_order[++num_contigs] = c
            }
            idx = ++n_int[c]
            iv_s[c, idx] = s
            iv_e[c, idx] = e
            contig_bp[c] += (e - s)
        }
        function ceil_div(a, b) {
            return (a <= 0 || b <= 0) ? 1 : int((a + b - 1) / b)
        }
        function emit_shard(contig, s, e,    fname) {
            file_idx++
            fname = sprintf("%s.%04d.bed", prefix, file_idx)
            print contig, s, e > fname
            close(fname)
        }
        END {
            if (num_contigs == 0) {
                if (first_contig != "") {
                    emit_shard(first_contig, 0, 1)
                }
                exit 0
            }

            use_multi = (num_contigs > target) ? 1 : 0
            slots = use_multi ? (target - 1) : (target - num_contigs)
            for (i = 1; i <= num_contigs; i++) {
                shards[contig_order[i]] = use_multi ? 0 : 1
            }
            for (slot = 1; slot <= slots; slot++) {
                best = ""
                best_score = -1
                for (i = 1; i <= num_contigs; i++) {
                    c = contig_order[i]
                    if (contig_bp[c] > shards[c]) {
                        score = contig_bp[c] / (shards[c] + 1)
                        if (score > best_score) {
                            best_score = score
                            best = c
                        }
                    }
                }
                if (best == "") break
                shards[best]++
            }

            file_idx = 0
            for (i = 1; i <= num_contigs; i++) {
                c = contig_order[i]
                k = shards[c]
                if (k == 0) continue

                m = n_int[c]
                if (k == 1) {
                    emit_shard(c, iv_s[c, 1], iv_e[c, m])
                    continue
                }

                rem_bp = contig_bp[c]
                rem_shards = k
                shard_s = -1
                shard_e = -1
                acc_bp = 0
                target_bp = ceil_div(rem_bp, rem_shards)

                for (j = 1; j <= m; j++) {
                    cur_s = iv_s[c, j]
                    cur_e = iv_e[c, j]

                    while (cur_s < cur_e) {
                        if (rem_shards == 1) {
                            if (shard_s == -1) shard_s = cur_s
                            shard_e = cur_e
                            acc_bp += (cur_e - cur_s)
                            rem_bp -= (cur_e - cur_s)
                            cur_s = cur_e
                            break
                        }

                        need = target_bp - acc_bp
                        seg_len = cur_e - cur_s

                        if (seg_len < need) {
                            if (shard_s == -1) shard_s = cur_s
                            shard_e = cur_e
                            acc_bp += seg_len
                            rem_bp -= seg_len
                            cur_s = cur_e
                        } else if (acc_bp > 0 && acc_bp >= target_bp / 2 && seg_len > need) {
                            emit_shard(c, shard_s, shard_e)
                            rem_shards--
                            shard_s = -1
                            shard_e = -1
                            acc_bp = 0
                            target_bp = ceil_div(rem_bp, rem_shards)
                        } else {
                            cut = cur_s + need
                            if (cut > cur_e) cut = cur_e
                            if (shard_s == -1) shard_s = cur_s
                            shard_e = cut
                            emit_shard(c, shard_s, shard_e)
                            rem_bp -= (cut - cur_s)
                            rem_shards--
                            cur_s = cut
                            shard_s = -1
                            shard_e = -1
                            acc_bp = 0
                            target_bp = ceil_div(rem_bp, rem_shards)
                        }
                    }
                }
                if (shard_s != -1) {
                    emit_shard(c, shard_s, shard_e)
                }
            }

            if (use_multi) {
                multi_count = 0
                for (i = 1; i <= num_contigs; i++) {
                    if (shards[contig_order[i]] == 0) multi_count++
                }
                if (multi_count > 0) {
                    file_idx++
                    fname = sprintf("%s.%04d.multi.bed", prefix, file_idx)
                    for (i = 1; i <= num_contigs; i++) {
                        c = contig_order[i]
                        if (shards[c] != 0) continue
                        if (c in fai_len && fai_len[c] > 0) {
                            print c, 0, fai_len[c] > fname
                        } else {
                            print c, iv_s[c, 1], iv_e[c, n_int[c]] > fname
                        }
                    }
                    close(fname)
                }
            }
        }
    ' "${bed}"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def create_beds = (1..Math.max(1, count as int))
        .collect { number ->
            def numberString = String.format('%04d', number)
            "    touch ${prefix}.${numberString}.bed"
        }
        .join("\n")
    """
    ${create_beds}
    """
}
