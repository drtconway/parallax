#!/usr/bin/env nextflow

// Truth-free comparison of parallax and minimap2 alignments.
//
// Each read set is aligned by each aligner to each reference (hg38, CHM13),
// along with its reverse complement and fixed-length tiles of it.  Metrics:
//   - per-alignment / per-read statistics (scripts/eval/alignment_stats.py)
//   - invariance under reverse complement and fragmentation (scripts/eval/invariance.py)
//   - pileup allele fractions, depth and candidate false hets (parallax eval-pileup)
// all gathered into one report (scripts/eval/report.py).  Each merged BAM is
// also variant called with Clair3 (nf-core module), giving one VCF per
// sample/reference/aligner in ${outdir}/vcf, plus a copy normalised with
// bcftools norm (left-aligned indels, multiallelics split) for comparisons.
// Structural variants are called with Sniffles2 (nf-core module) into ${outdir}/sv.
// For each sample/reference the calls made only from minimap2's alignments, only
// from parallax's, and from both are written to ${outdir}/vcf_diff (Clair3, exact
// match by bcftools isec) and ${outdir}/sv_diff (Sniffles2, matched by truvari bench).
//
//   nextflow run evaluate.nf -profile slurm,singularity --samplesheet reads.csv \
//       --hg38 hg38.fa --chm13 chm13v2.fa [--hg38_index dir] [--chm13_index dir] \
//       [--tandem_hg38 trf.bed] [--tandem_chm13 trf.bed]
//
// Samplesheet columns: sample,reads,platform[,parallax_config][,clair3_model]
// (the reads column may also be called fastq).  reads is a FASTQ (plain, gzip
// or BGZF) or a BAM/CRAM.  Alignment jobs read their chunks as byte ranges of an
// indexed BGZF FASTQ: a FASTQ with a .gzi index beside it is used in place;
// anything else is first converted into ${params.reads_store} (see PREPARE_READS).
// platform is HIFI, ONT or ONT_HQ (selects the minimap2 preset and Clair3
// platform).  clair3_model overrides the platform's default model; it is the
// name of a model packaged in the Clair3 container (/opt/models/<name>) or a
// path to a model directory.  Packaged models need a container profile
// (docker/singularity); without one, give model directories instead.

nextflow.enable.dsl = 2

include { CLAIR3 } from './modules/nf-core/clair3/main'
include { BCFTOOLS_NORM } from './modules/nf-core/bcftools/norm/main'
include { SNIFFLES } from './modules/nf-core/sniffles/main'
include { TRUVARI_BENCH } from './modules/nf-core/truvari/bench/main'

// ─── Parameters ────────────────────────────────────────────────────────────
params.samplesheet      = null
params.hg38             = null        // uncompressed FASTA (.fai made if missing)
params.hg38_index       = null        // prebuilt parallax index (built if absent)
params.strat_hg38       = null        // TSV of name<TAB>bed (absolute paths)
params.chm13            = null        // FASTA, uncompressed or bgzipped (.fai/.gzi made if missing)
params.chm13_index      = null
params.strat_chm13      = null
params.index_store      = "${projectDir}/eval_indexes"  // where built indexes are kept
params.reads_store      = "${projectDir}/eval_reads"    // where converted reads are kept
params.subsample        = 0           // use only the first N reads of each set (0 = all)
params.chunk_size       = 100000      // reads per alignment job
params.fragment_lengths = '1000,3000,10000'  // '' to skip fragment invariance
params.rc               = true        // reverse-complement invariance
params.parallax         = "${projectDir}/target/release/parallax"
params.parallax_config  = null
params.parallax_args    = ''
params.minimap2_args    = '--eqx -Y --secondary=yes'
params.pileup_chroms    = '^(chr)?([0-9]+|X|Y|M)$'  // chromosomes to pile up
params.min_mapq         = 20
params.publish_bams     = true
params.slow_read_fraction = 0.01      // fraction of parallax reads, slowest per base, kept as FASTQ
params.clair3           = true       // variant call each merged BAM with Clair3
// params.clair3_args (extra run_clair3.sh arguments) is declared in nextflow.config,
// as is params.clair3_supplementary (let Clair3 use supplementary alignments)
// Default Clair3 model per platform: PLATFORM:model,...  (packaged name or directory)
params.clair3_models    = 'HIFI:hifi_revio,ONT:r1041_e82_400bps_sup_v500,ONT_HQ:r1041_e82_400bps_sup_v500'
params.sniffles         = true        // structural variant call each merged BAM with Sniffles2
// params.sniffles_args (extra sniffles arguments) is declared in nextflow.config
// Tandem repeat BED per reference for Sniffles (--tandem-repeats); strongly
// recommended, see github.com/fritzsedlazeck/Sniffles/tree/master/annotations
params.tandem_hg38      = null
params.tandem_chm13     = null

// minimap2 preset for each samplesheet platform
def mm2Presets() {
    [HIFI: 'map-hifi', ONT: 'map-ont', ONT_HQ: 'lr:hq']
}

// A boolean param: on the command line `--flag false` arrives as the string
// "false", which Groovy treats as true.  Use for every boolean param.
def isTrue(v) {
    v.toString().toLowerCase() in [ 'true', 'yes', '1' ]
}

// Clair3 --platform for each samplesheet platform
def clair3Platforms() {
    [HIFI: 'hifi', ONT: 'ont', ONT_HQ: 'ont']
}

// Clair3 model for a sample, as [packaged_model, user_model]: exactly one is
// set.  A value naming an existing directory is a user model; anything else is
// the name of a model packaged in the container.
def clair3Model(meta) {
    def defaults = params.clair3_models.toString().tokenize(',').collectEntries { entry ->
        def kv = entry.tokenize(':')
        [ (kv[0].trim().toUpperCase()): kv[1].trim() ]
    }
    def model = meta.clair3_model ?: defaults[meta.platform]
    if (!model) error "No Clair3 model for platform ${meta.platform} (${meta.id}); set --clair3_models or the clair3_model column"
    def dir = file(model)
    dir.isDirectory() ? [ '', dir ] : [ model, [] ]
}

// ─── Index helpers (as in compare.nf) ─────────────────────────────────────
def indexExists(index_path) {
    if (!index_path) return false
    def idx_dir = file(index_path)
    if (idx_dir.isDirectory() && file("${index_path}/chrom_info.json").exists()) return true
    if (idx_dir.isDirectory() && file("${index_path}/index/chrom_info.json").exists()) return true
    return false
}

def resolveIndexDir(index_path) {
    if (file("${index_path}/chrom_info.json").exists()) return index_path
    if (file("${index_path}/index/chrom_info.json").exists()) return "${index_path}/index"
    return index_path
}

// FASTA index files to stage with a reference: the .fai, plus the .gzi of a
// bgzipped FASTA, without which its .fai offsets cannot be resolved
def faidxFiles(fa) {
    def gzi = file("${fa}.gzi")
    gzi.exists() ? [ file("${fa}.fai"), gzi ] : [ file("${fa}.fai") ]
}

def stem(meta) {
    "${meta.id}.${meta.ref}.${meta.aligner}"
}

def chunkKey(meta) {
    [ meta.id, meta.ref, meta.aligner, meta.chunk ]
}

// How a task reads its reads, as [pipe, input]: run "${pipe} tool ${input}".
// An original-read chunk (meta.slice = [offset, length]) is its byte range of
// the staged BGZF FASTQ, decompressed into the tool's stdin (reads is then
// [fastq, gzi]); a variant read set is its own file.
def readsInput(meta, reads) {
    if (!meta.slice) return [ '', "${reads}" ]
    def (offset, length) = meta.slice
    def fastq = [ reads ].flatten()[0]
    [ "bgzip -c -b ${offset} -s ${length} ${fastq} |", '/dev/stdin' ]
}

// ─── Processes ────────────────────────────────────────────────────────────

process SETUP_PYTHON {
    input:
    val project_dir

    output:
    env 'PYTHON3', emit: python3

    script:
    """
    VENV="${project_dir}/.venv"
    # Resolve the correct Python interpreter, honouring .python-version via pyenv
    if command -v pyenv >/dev/null 2>&1 && [ -f "${project_dir}/.python-version" ]; then
        WANT_VER=\$(cat "${project_dir}/.python-version")
        PYTHON_BIN=\$(PYENV_VERSION=\$WANT_VER pyenv which python3 2>/dev/null || which python3)
    else
        PYTHON_BIN=\$(which python3)
    fi
    # Recreate the venv if it doesn't exist or was built with a different Python
    GOT_VER=\$("\$VENV/bin/python3" --version 2>/dev/null | cut -d' ' -f2 || echo none)
    EXP_VER=\$("\$PYTHON_BIN" --version | cut -d' ' -f2)
    if [ "\$GOT_VER" != "\$EXP_VER" ]; then
        rm -rf "\$VENV"
        "\$PYTHON_BIN" -m venv "\$VENV"
    fi
    PYTHON3="\$VENV/bin/python3"
    \$PYTHON3 -c "import pysam, pandas, matplotlib" 2>/dev/null \\
        || \$PYTHON3 -m pip install --quiet pysam pandas matplotlib
    """

    stub:
    """
    PYTHON3=python3
    """
}

process FAIDX {
    tag "${ref_id}"
    label 'small'

    input:
    tuple val(ref_id), path(fasta)

    output:
    tuple val(ref_id), path(fasta), path("${fasta}.{fai,gzi}"), emit: ref

    script:
    """
    samtools faidx ${fasta}
    """

    stub:
    """
    printf 'chr1\\t1000\\t6\\t60\\t61\\n' > ${fasta}.fai
    """
}

process BUILD_INDEX {
    tag "${ref_id}"
    label 'index'
    storeDir "${params.index_store}/${ref_id}"

    input:
    tuple val(ref_id), path(fasta)

    output:
    tuple val(ref_id), path("index", type: 'dir'), emit: index

    script:
    """
    ${params.parallax} index ${fasta} -o index -p -t ${task.cpus}
    """

    stub:
    """
    mkdir index
    """
}

process MM2_INDEX {
    tag "${ref_id}_${preset}"
    label 'index'
    storeDir "${params.index_store}/${ref_id}"

    input:
    tuple val(ref_id), val(preset), path(fasta)

    output:
    tuple val(ref_id), val(preset), path("${ref_id}.${preset.replace(':', '_')}.mmi"), emit: mmi

    script:
    """
    minimap2 -x ${preset} -t ${task.cpus} -d ${ref_id}.${preset.replace(':', '_')}.mmi ${fasta}
    """

    stub:
    """
    touch ${ref_id}.${preset.replace(':', '_')}.mmi
    """
}

// An indexed BGZF FASTQ of a sample's reads, from a BAM/CRAM or from a FASTQ
// that has no .gzi index.  From a BAM/CRAM each read is taken once, from its
// primary record (secondary and supplementary records are dropped; samtools
// reverse-complements reverse-strand records back to the read as sequenced) or
// as an unmapped record.  A CRAM must be decodable without a --reference
// argument (e.g. via REF_PATH/REF_CACHE or its embedded reference).
// storeDir keeps the result out of work/ (safe from nextflow clean) and reuses
// it whenever it exists: delete ${params.reads_store}/<sample>.* if the input
// changes.
process PREPARE_READS {
    tag "${meta.id}"
    label 'prepare'
    storeDir "${params.reads_store}"

    input:
    // Staged in a subdirectory: the staged input is a symlink to the original,
    // so if it shared the output's name (sample X given as X.fastq.gz) the
    // output redirect would truncate the original through it.
    tuple val(meta), path(reads, stageAs: 'input/*')

    output:
    tuple val(meta), path("${meta.id}.fastq.gz"), path("${meta.id}.fastq.gz.gzi"), emit: fastq

    script:
    def name = reads.name.toLowerCase()
    def source = name.endsWith('.bam') || name.endsWith('.cram')
        ? "samtools fastq -@ ${task.cpus} -F 0x900 ${reads}"
        : "gzip -cdf ${reads}"
    """
    set -o pipefail
    ${source} \\
        | bgzip -@ ${task.cpus} -l 9 -i -I tmp.fastq.gz.gzi > tmp.fastq.gz
    mv tmp.fastq.gz.gzi ${meta.id}.fastq.gz.gzi
    mv tmp.fastq.gz ${meta.id}.fastq.gz
    """

    stub:
    """
    echo -n | bgzip > ${meta.id}.fastq.gz
    touch ${meta.id}.fastq.gz.gzi
    """
}

// Chunks of params.chunk_size reads (of the first params.subsample reads, if
// set) as byte ranges of the decompressed FASTQ: one line per chunk,
// <chunk number><TAB><offset><TAB><length>.  Each task that reads a chunk
// decompresses only its range from the BGZF FASTQ (see readsInput), so the reads
// are never copied.  Assumes four-line records with LF line endings.
process READ_CHUNKS {
    tag "${meta.id}"
    label 'small'

    input:
    tuple val(meta), path(fastq)

    output:
    tuple val(meta), path("${meta.id}.chunks.tsv"), emit: chunks

    script:
    """
    set -o pipefail
    # awk stops reading early when subsampling, so allow bgzip to die of SIGPIPE
    { bgzip -@ ${task.cpus} -dc ${fastq} || [ \$? -eq 141 ]; } \\
        | LC_ALL=C awk -v n=${params.chunk_size} -v max=${params.subsample} '
            BEGIN { start = 0 }
            NR % 4 == 1 {
                if (max > 0 && r == max) exit
                if (r > 0 && r % n == 0) { printf "%04d\\t%d\\t%d\\n", c++, start, b - start; start = b }
                r++
            }
            { b += length(\$0) + 1 }
            END { if (b > start) printf "%04d\\t%d\\t%d\\n", c, start, b - start }' \\
        > ${meta.id}.chunks.tsv
    """

    stub:
    """
    printf '0000\\t0\\t100\\n0001\\t100\\t100\\n' > ${meta.id}.chunks.tsv
    """
}

process MAKE_VARIANTS {
    tag "${meta.id}_${meta.chunk}"
    label 'small'

    input:
    tuple val(meta), path(reads)
    val python3
    path scripts, stageAs: 'eval_scripts/*'

    output:
    tuple val(meta), path("variants/*.fq.gz"), emit: variants

    script:
    def rc_flag = isTrue(params.rc) ? "--rc variants/rc.fq.gz" : ''
    def frag_flags = fragmentLengths().collect { "--frag ${it}:variants/frag${it}.fq.gz" }.join(' ')
    def (pipe, input) = readsInput(meta, reads)
    """
    set -o pipefail
    mkdir variants
    ${pipe} ${python3} eval_scripts/make_variants.py ${input} ${rc_flag} ${frag_flags}
    """

    stub:
    """
    mkdir variants
    ${isTrue(params.rc) ? 'touch variants/rc.fq.gz' : ''}
    ${fragmentLengths().collect { "touch variants/frag${it}.fq.gz" }.join('\n')}
    """
}

process ALIGN_PARALLAX {
    tag "${stem(meta)}.${meta.chunk}.${meta.variant}"
    label 'align'

    input:
    // config is staged (not passed by path) so that editing it reruns the task
    tuple val(meta), path(reads), path(fasta), path(fai), path(index_dir), path(config, stageAs: 'config/*')
    path parallax, stageAs: 'bin/parallax'

    output:
    tuple val(meta), path("${stem(meta)}.${meta.chunk}.${meta.variant}.bam"), emit: bam

    script:
    def config_flag = config ? "-c ${config}" : ''
    def (pipe, input) = readsInput(meta, reads)
    """
    set -o pipefail
    ${pipe} ${parallax} align2 \\
        ${fasta} \\
        ${input} \\
        -x ${index_dir} \\
        -p \\
        ${config_flag} \\
        -t ${task.cpus} \\
        ${params.parallax_args} \\
        | samtools view -b -o ${stem(meta)}.${meta.chunk}.${meta.variant}.bam -
    """

    stub:
    """
    touch ${stem(meta)}.${meta.chunk}.${meta.variant}.bam
    """
}

process ALIGN_MINIMAP2 {
    tag "${stem(meta)}.${meta.chunk}.${meta.variant}"
    label 'align'

    input:
    tuple val(meta), path(reads), path(mmi)

    output:
    tuple val(meta), path("${stem(meta)}.${meta.chunk}.${meta.variant}.bam"), emit: bam

    script:
    def (pipe, input) = readsInput(meta, reads)
    """
    set -o pipefail
    ${pipe} minimap2 -a -x ${meta.preset} ${params.minimap2_args} -t ${task.cpus} ${mmi} ${input} \\
        | samtools view -b -o ${stem(meta)}.${meta.chunk}.${meta.variant}.bam -
    """

    stub:
    """
    touch ${stem(meta)}.${meta.chunk}.${meta.variant}.bam
    """
}

process ALIGNMENT_STATS {
    tag "${stem(meta)}.${meta.chunk}"
    label 'metrics'
    publishDir "${params.outdir}/metrics/alignments", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(fasta), path(fai), val(strata)
    val python3
    path scripts, stageAs: 'eval_scripts/*'

    output:
    path "${stem(meta)}.${meta.chunk}.*", emit: files

    script:
    def p = "${stem(meta)}.${meta.chunk}"
    def strata_flag = strata ? "--strata ${strata}" : ''
    """
    samtools sort -n -@ ${task.cpus} -o ns.bam ${bam}
    ${python3} eval_scripts/alignment_stats.py ns.bam \\
        --prefix ${p} --reference ${fasta} ${strata_flag}
    rm ns.bam
    """

    stub:
    def p = "${stem(meta)}.${meta.chunk}"
    """
    touch ${p}.alignments.tsv.gz ${p}.reads.tsv.gz ${p}.indels.tsv ${p}.errpos.tsv ${p}.outliers.tsv.gz
    """
}

process INVARIANCE {
    tag "${stem(meta)}.${meta.chunk}.${meta.variant}"
    label 'metrics'
    publishDir "${params.outdir}/metrics/invariance", mode: 'copy'

    input:
    tuple val(meta), path(orig_bam), path(variant_bam), val(strata)
    val python3
    path scripts, stageAs: 'eval_scripts/*'

    output:
    path "${stem(meta)}.${meta.chunk}.${meta.variant}.invariance.tsv.gz", emit: files

    script:
    def kind = meta.variant == 'rc' ? 'rc' : 'frag'
    def strata_flag = strata ? "--strata ${strata}" : ''
    """
    samtools sort -n -@ ${task.cpus} -o orig.ns.bam ${orig_bam}
    samtools sort -n -@ ${task.cpus} -o variant.ns.bam ${variant_bam}
    ${python3} eval_scripts/invariance.py orig.ns.bam variant.ns.bam \\
        --kind ${kind} --min-mapq ${params.min_mapq} ${strata_flag} \\
        --out ${stem(meta)}.${meta.chunk}.${meta.variant}.invariance.tsv.gz
    rm orig.ns.bam variant.ns.bam
    """

    stub:
    """
    touch ${stem(meta)}.${meta.chunk}.${meta.variant}.invariance.tsv.gz
    """
}

// Merge the original-read chunks of one sample/ref/aligner; coordinate sort.
process MERGE_SORT {
    tag "${stem(meta)}"
    label 'sort'
    publishDir "${params.outdir}/bam", mode: 'copy',
        enabled: params.publish_bams.toString().toLowerCase() in [ 'true', 'yes', '1' ]  // as isTrue(), which a directive cannot call

    input:
    tuple val(meta), path(bams)

    output:
    tuple val(meta), path("${stem(meta)}.bam"), path("${stem(meta)}.bam.bai"), emit: bam

    script:
    """
    samtools cat -o - ${bams} \\
        | samtools sort -@ ${task.cpus} -m 2G -o ${stem(meta)}.bam -
    samtools index ${stem(meta)}.bam
    """

    stub:
    """
    touch ${stem(meta)}.bam ${stem(meta)}.bam.bai
    """
}

// Per-read alignment times from parallax's XT:f tags (written when the parallax
// config sets [seeding] debug_read_time_tag = true), and the slowest reads per
// base as FASTQ.  Without XT tags the outputs are empty.
process READ_TIMES {
    tag "${stem(meta)}"
    label 'metrics'
    publishDir "${params.outdir}/read_times", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    val python3
    path scripts, stageAs: 'eval_scripts/*'

    output:
    tuple val(meta), path("${stem(meta)}.read_times.tsv.gz"), path("${stem(meta)}.slow_reads.fq.gz"), emit: files

    script:
    """
    ${python3} eval_scripts/read_times.py ${bam} --prefix ${stem(meta)} \\
        --top-fraction ${params.slow_read_fraction}
    """

    stub:
    """
    echo "read\tread_len\tmapped\ttime_s\ttime_per_base_s" | gzip > ${stem(meta)}.read_times.tsv.gz
    echo -n | gzip > ${stem(meta)}.slow_reads.fq.gz
    """
}

process PILEUP {
    tag "${stem(meta)}.${chrom}"
    label 'pileup'
    publishDir "${params.outdir}/metrics/pileup", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai), val(chrom), path(fasta), path(fai), val(strata)
    path parallax, stageAs: 'bin/parallax'

    output:
    path "${stem(meta)}.${chrom}.*", emit: files

    script:
    def strata_flag = strata ? "--strata ${strata}" : ''
    """
    ${parallax} eval-pileup ${bam} -r ${fasta} --chrom ${chrom} \\
        --min-mapq ${params.min_mapq} ${strata_flag} -o ${stem(meta)}.${chrom}
    """

    stub:
    def p = "${stem(meta)}.${chrom}"
    """
    touch ${p}.hist.tsv ${p}.totals.tsv ${p}.windows.tsv ${p}.sites.bed
    """
}

// Small variants called from only one aligner's alignments, and those called
// from both: the normalised Clair3 PASS calls matched exactly on position, REF
// and ALT (genotypes are not compared).  shared.minimap2 and shared.parallax
// hold the shared calls as each VCF records them.
process VCF_DIFF {
    tag "${meta.id}.${meta.ref}"
    label 'small'
    // The bcftools image of the nf-core bcftools/norm module
    container "${workflow.containerEngine in ['singularity', 'apptainer']
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/91/914b9b38bbfa22c458ceee6c578fd3d70ee1bffc33d3a064b0663ed4944e7872/data'
        : 'community.wave.seqera.io/library/bcftools_htslib:1.25--130aa7603bf3bf5c'}"
    publishDir "${params.outdir}/vcf_diff", mode: 'copy'

    input:
    tuple val(meta), path(mm2_vcf), path(mm2_tbi), path(plx_vcf), path(plx_tbi)

    output:
    tuple val(meta), path("${prefix}.*.vcf.gz"), path("${prefix}.*.vcf.gz.tbi"), emit: vcfs

    script:
    prefix = "${meta.id}.${meta.ref}${isTrue(params.clair3_supplementary) ? '.supp' : ''}"
    """
    bcftools isec -f PASS -O z -W=tbi -p isec ${mm2_vcf} ${plx_vcf}
    for pair in 0000:minimap2_only 0001:parallax_only 0002:shared.minimap2 0003:shared.parallax; do
        mv isec/\${pair%%:*}.vcf.gz     ${prefix}.\${pair#*:}.vcf.gz
        mv isec/\${pair%%:*}.vcf.gz.tbi ${prefix}.\${pair#*:}.vcf.gz.tbi
    done
    """

    stub:
    prefix = "${meta.id}.${meta.ref}${isTrue(params.clair3_supplementary) ? '.supp' : ''}"
    """
    for name in minimap2_only parallax_only shared.minimap2 shared.parallax; do
        echo -n | gzip > ${prefix}.\${name}.vcf.gz
        touch ${prefix}.\${name}.vcf.gz.tbi
    done
    """
}

process REPORT {
    label 'metrics'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path inputs, stageAs: 'inputs/*'
    val python3
    path scripts, stageAs: 'eval_scripts/*'

    output:
    path "report", emit: report

    script:
    """
    ${python3} eval_scripts/report.py inputs --out report
    """

    stub:
    """
    mkdir report
    touch report/summary.tsv report/report.html
    """
}

// ─── Input helpers ────────────────────────────────────────────────────────

// On the command line `--fragment_lengths ''` arrives as boolean true (a flag
// given without a value), so true/false mean "none" too
def fragmentLengths() {
    def spec = params.fragment_lengths?.toString() ?: ''
    if (spec.toLowerCase() in [ 'true', 'false' ]) spec = ''
    return spec.tokenize(',').collect { len -> len.trim() }.findAll { len -> len }.collect { len -> len as int }
}

def parseSamplesheet(csv) {
    return channel
        .fromPath(csv, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (!row.sample || row.sample.contains('.')) error "Sample name must be non-empty with no '.': '${row.sample}'"
            def platform = (row.platform ?: '').toUpperCase()
            if (!mm2Presets().containsKey(platform)) error "Unknown platform '${row.platform}' for ${row.sample}; use one of ${mm2Presets().keySet()}"
            def meta = [
                id: row.sample,
                platform: platform,
                preset: mm2Presets()[platform],
                parallax_config: row.parallax_config ?: null,
                clair3_model: row.clair3_model ?: null,
            ]
            def path = row.reads ?: row.fastq
            if (!path) error "No reads for ${row.sample}: give a reads (or fastq) column"
            def reads = file(path, checkIfExists: true)
            // An indexed BGZF FASTQ is used in place; anything else is converted
            def gzi = file("${path}.gzi")
            def ready = gzi.exists() && !(reads.name.toLowerCase() ==~ /.*\.(bam|cram)$/)
            [ meta, reads, ready ? gzi : null ]
        }
}

// ─── Workflow ─────────────────────────────────────────────────────────────
workflow {
    if (!params.samplesheet) error "Please specify --samplesheet"
    def refs = []
    if (params.hg38)  refs << [ 'hg38',  params.hg38,  params.hg38_index,  params.strat_hg38 ]
    if (params.chm13) refs << [ 'chm13', params.chm13, params.chm13_index, params.strat_chm13 ]
    def tandem_beds = [ hg38: params.tandem_hg38, chm13: params.tandem_chm13 ]
    if (!refs) error "Please specify --hg38 and/or --chm13"

    SETUP_PYTHON(projectDir)
    python3 = SETUP_PYTHON.out.python3
    // Staged as inputs so that editing a script invalidates cached results
    // (read_times.py is staged only for READ_TIMES: adding a script to this set
    // would rerun every task that stages it)
    eval_scripts = channel.fromPath("${projectDir}/scripts/eval/*.py")
        .filter { script -> script.name != 'read_times.py' }
        .collect()
    read_times_scripts = channel.fromPath("${projectDir}/scripts/eval/{read_times,common}.py").collect()
    // Likewise the parallax binary, so that rebuilding it reruns the tasks that use it
    parallax_bin = channel.value(file(params.parallax, checkIfExists: true))

    // References: [ref_id, fasta, fai (with .gzi if bgzipped)]
    ref_in = channel.fromList(refs).map { id, fa, _idx, _strat -> [ id, file(fa, checkIfExists: true) ] }
        .branch { id, fa ->
            indexed: file("${fa}.fai").exists()
            unindexed: true
        }
    FAIDX(ref_in.unindexed)
    ref_ch = ref_in.indexed.map { id, fa -> [ id, fa, faidxFiles(fa) ] }.mix(FAIDX.out.ref)

    // Strata TSV path (or '') per reference: [ref_id, strata]
    strata_ch = channel.fromList(refs.collect { id, _fa, _idx, strat ->
        [ id, strat ? file(strat, checkIfExists: true).toString() : '' ] })

    // Parallax indexes: [ref_id, index_dir]
    idx_in = channel.fromList(refs).map { id, fa, idx, _strat -> [ id, file(fa), idx ] }
        .branch { _id, _fa, idx ->
            prebuilt: indexExists(idx)
            build: true
        }
    BUILD_INDEX(idx_in.build.map { id, fa, _idx -> [ id, fa ] })
    plx_index_ch = idx_in.prebuilt
        .map { id, _fa, idx -> [ id, file(resolveIndexDir(idx), type: 'dir') ] }
        .mix(BUILD_INDEX.out.index)

    // Reads, chunked: [meta + chunk + variant (+ slice), reads], where the reads
    // of an original chunk are the whole [fastq, gzi] and meta.slice its byte range
    samples = parseSamplesheet(params.samplesheet)
    reads_in = samples.branch { _meta, _reads, gzi ->
        ready: gzi
        convert: true
    }
    PREPARE_READS(reads_in.convert.map { meta, reads, _gzi ->
        // storeDir would move the converted file over the input itself
        def target = file("${params.reads_store}/${meta.id}.fastq.gz")
        if (target.exists() && reads.toRealPath() == target.toRealPath())
            error "Reads for ${meta.id} (${reads}) are where PREPARE_READS would write its output; " +
                  "move them, or set --reads_store to another directory"
        [ meta, reads ]
    })
    fastqs = reads_in.ready.mix(PREPARE_READS.out.fastq)   // [meta, fastq, gzi]
    READ_CHUNKS(fastqs.map { meta, fq, _gzi -> [ meta, fq ] })
    chunks = READ_CHUNKS.out.chunks
        .splitCsv(sep: '\t', elem: 1)
        .map { meta, row ->
            [ meta.id, meta + [ chunk: "chunk${row[0]}", variant: 'orig', slice: [ row[1] as long, row[2] as long ] ] ]
        }
        .combine(fastqs.map { meta, fq, gzi -> [ meta.id, [ fq, gzi ] ] }, by: 0)
        .map { _id, meta, reads -> [ meta, reads ] }

    if (isTrue(params.rc) || fragmentLengths()) {
        MAKE_VARIANTS(chunks, python3, eval_scripts)
        variant_reads = MAKE_VARIANTS.out.variants
            .transpose()
            .map { meta, fq -> [ meta + [ variant: fq.name.tokenize('.')[0], slice: null ], fq ] }
    } else {
        variant_reads = channel.empty()
    }
    all_reads = chunks.mix(variant_reads)

    // minimap2 indexes, one per reference x preset in use
    presets = samples.map { meta, _fq, _gzi -> meta.preset }.unique()
    MM2_INDEX(ref_ch.map { id, fa, _fai -> [ id, fa ] }.combine(presets).map { id, fa, preset -> [ id, preset, fa ] })

    // ── Alignment ──
    plx_in = all_reads
        .combine(ref_ch)
        .map { meta, fq, ref_id, fa, fai -> [ ref_id, meta + [ ref: ref_id, aligner: 'parallax' ], fq, fa, fai ] }
        .combine(plx_index_ch, by: 0)
        .map { _ref_id, meta, fq, fa, fai, idx ->
            def cfg = meta.parallax_config ?: params.parallax_config
            [ meta, fq, fa, fai, idx, cfg ? file(cfg, checkIfExists: true) : [] ]
        }
    ALIGN_PARALLAX(plx_in, parallax_bin)

    mm2_in = all_reads
        .combine(ref_ch.map { id, _fa, _fai -> id })
        .map { meta, fq, ref_id -> [ [ ref_id, meta.preset ], meta + [ ref: ref_id, aligner: 'minimap2' ], fq ] }
        .combine(MM2_INDEX.out.mmi.map { id, preset, mmi -> [ [ id, preset ], mmi ] }, by: 0)
        .map { _key, meta, fq, mmi -> [ meta, fq, mmi ] }
    ALIGN_MINIMAP2(mm2_in)

    aligned = ALIGN_PARALLAX.out.bam.mix(ALIGN_MINIMAP2.out.bam)
        .branch { meta, _bam ->
            orig: meta.variant == 'orig'
            variant: true
        }
    ref_files = ref_ch.join(strata_ch)   // [ref_id, fasta, fai, strata]

    // ── Per-alignment statistics (original reads) ──
    ALIGNMENT_STATS(
        aligned.orig
            .map { meta, bam -> [ meta.ref, meta, bam ] }
            .combine(ref_files, by: 0)
            .map { _ref_id, meta, bam, fa, fai, strata -> [ meta, bam, fa, fai, strata ] },
        python3, eval_scripts)

    // ── Invariance (variants vs originals, same aligner/ref/chunk) ──
    INVARIANCE(
        aligned.orig.map { meta, bam -> [ chunkKey(meta), bam ] }
            .combine(aligned.variant.map { meta, bam -> [ chunkKey(meta), meta, bam ] }, by: 0)
            .map { _key, orig_bam, meta, var_bam -> [ meta.ref, meta, orig_bam, var_bam ] }
            .combine(strata_ch, by: 0)
            .map { _ref_id, meta, orig_bam, var_bam, strata -> [ meta, orig_bam, var_bam, strata ] },
        python3, eval_scripts)

    // ── Pileup over merged, sorted original-read alignments ──
    MERGE_SORT(
        aligned.orig
            .map { meta, bam -> [ [ meta.id, meta.ref, meta.aligner ], meta.subMap('id', 'platform', 'preset', 'clair3_model', 'ref', 'aligner'), bam ] }
            .groupTuple(by: 0)
            .map { _key, metas, bams -> [ metas[0], bams.sort { it.name } ] })

    chroms = ref_ch.flatMap { id, _fa, fai ->
        [ fai ].flatten().find { it.name.endsWith('.fai') }.readLines()
            .collect { it.tokenize('\t')[0] }
            .findAll { it ==~ params.pileup_chroms }
            .collect { [ id, it ] }
    }
    PILEUP(
        MERGE_SORT.out.bam
            .map { meta, bam, bai -> [ meta.ref, meta, bam, bai ] }
            .combine(chroms, by: 0)
            .combine(ref_files, by: 0)
            .map { _ref_id, meta, bam, bai, chrom, fa, fai, strata -> [ meta, bam, bai, chrom, fa, fai, strata ] },
        parallax_bin)

    // ── Per-read alignment times (parallax only: minimap2 writes no XT) ──
    READ_TIMES(
        MERGE_SORT.out.bam.filter { meta, _bam, _bai -> meta.aligner == 'parallax' },
        python3, read_times_scripts)

    // ── Variant calling (Clair3) over merged, sorted original-read alignments ──
    if (isTrue(params.clair3)) {
        clair3_in = MERGE_SORT.out.bam
            .map { meta, bam, bai -> [ meta.ref, meta, bam, bai ] }
            .combine(ref_ch, by: 0)
            .map { ref_id, meta, bam, bai, fa, fai -> [ ref_id, meta, bam, bai, clair3Model(meta), fa, fai ] }
            .multiMap { ref_id, meta, bam, bai, model, fa, fai ->
                bam: [ meta, bam, bai, model[0], model[1], clair3Platforms()[meta.platform] ]
                fasta: [ [ id: ref_id ], fa ]
                fai: [ [ id: ref_id ], fai ]
            }
        CLAIR3(clair3_in.bam, clair3_in.fasta, clair3_in.fai)

        // Normalise the calls, so differences between VCFs reflect the
        // alignments rather than how Clair3 chose to represent an indel
        norm_in = CLAIR3.out.vcf.join(CLAIR3.out.tbi)
            .map { meta, vcf, tbi -> [ meta.ref, meta, vcf, tbi ] }
            .combine(ref_ch.map { id, fa, _fai -> [ id, fa ] }, by: 0)
            .multiMap { ref_id, meta, vcf, tbi, fa ->
                vcf: [ meta, vcf, tbi ]
                fasta: [ [ id: ref_id ], fa ]
            }
        BCFTOOLS_NORM(norm_in.vcf, norm_in.fasta)

        // Calls made from only one aligner's alignments, per sample/reference
        norm_by_aligner = BCFTOOLS_NORM.out.vcf.join(BCFTOOLS_NORM.out.index)
            .map { meta, vcf, tbi -> [ [ meta.id, meta.ref ], meta, vcf, tbi ] }
            .branch { _key, meta, _vcf, _tbi ->
                minimap2: meta.aligner == 'minimap2'
                parallax: meta.aligner == 'parallax'
            }
        VCF_DIFF(
            norm_by_aligner.minimap2.join(norm_by_aligner.parallax)
                .map { _key, meta, mm2_vcf, mm2_tbi, _plx_meta, plx_vcf, plx_tbi ->
                    [ meta.subMap('id', 'ref'), mm2_vcf, mm2_tbi, plx_vcf, plx_tbi ]
                })
    }

    // ── Structural variant calling (Sniffles2), which unlike Clair3 uses the
    //    supplementary alignments of split reads (via their SA tags) ──
    if (isTrue(params.sniffles)) {
        sniffles_in = MERGE_SORT.out.bam
            .map { meta, bam, bai -> [ meta.ref, meta, bam, bai ] }
            .combine(ref_ch, by: 0)
            .map { ref_id, meta, bam, bai, fa, _fai ->
                def bed = tandem_beds[ref_id]
                [ ref_id, meta, bam, bai, fa, bed ? file(bed, checkIfExists: true) : [] ]
            }
            .multiMap { ref_id, meta, bam, bai, fa, bed ->
                bam: [ meta, bam, bai, [], [] ]   // no genotyping VCF, no regions
                fasta: [ [ id: ref_id ], fa ]
                tandem: [ [ id: ref_id ], bed ]
            }
        SNIFFLES(sniffles_in.bam, sniffles_in.fasta, sniffles_in.tandem, true, false)

        // SVs called from only one aligner's alignments, per sample/reference.
        // minimap2's calls are truvari's base and parallax's its comparison, so
        // its false negatives are minimap2-only calls and false positives
        // parallax-only (renamed so on publishing).
        sv_by_aligner = SNIFFLES.out.vcf.join(SNIFFLES.out.tbi)
            .map { meta, vcf, tbi -> [ [ meta.id, meta.ref ], meta, vcf, tbi ] }
            .branch { _key, meta, _vcf, _tbi ->
                minimap2: meta.aligner == 'minimap2'
                parallax: meta.aligner == 'parallax'
            }
        truvari_in = sv_by_aligner.minimap2.join(sv_by_aligner.parallax)
            .map { _key, meta, mm2_vcf, mm2_tbi, _plx_meta, plx_vcf, plx_tbi ->
                [ meta.ref, meta.subMap('id', 'ref'), plx_vcf, plx_tbi, mm2_vcf, mm2_tbi ]
            }
            .combine(ref_ch, by: 0)
            .multiMap { ref_id, meta, plx_vcf, plx_tbi, mm2_vcf, mm2_tbi, fa, fai ->
                vcf: [ meta, plx_vcf, plx_tbi, mm2_vcf, mm2_tbi, [] ]   // no region BED
                fasta: [ [ id: ref_id ], fa ]
                fai: [ [ id: ref_id ], fai ]
            }
        TRUVARI_BENCH(truvari_in.vcf, truvari_in.fasta, truvari_in.fai)
    }

    // ── Report ──
    REPORT(
        ALIGNMENT_STATS.out.files.flatten()
            .mix(INVARIANCE.out.files.flatten(), PILEUP.out.files.flatten())
            .collect(),
        python3, eval_scripts)
}
