#!/usr/bin/env nextflow
nextflow.enable.dsl=2

params.files      = params.files ?: "${projectDir}/../files.txt"
params.outdir     = params.outdir ?: "ldsc/files"
params.numChunks  = params.numChunks ?: 2000
params.chunks_tsv = "${projectDir}/chunks.tsv"
params.logs_dir   = "${projectDir}/logs"

// 1) Generate chunks
process GENERATE_CHUNKS {
    tag "generate_chunks"
    cpus 1
    memory "2 GB"
    time "1h"
    publishDir "${projectDir}", mode: 'copy'

    output:
    path "chunks.tsv"

    script:
    """
    python3 ${projectDir}/generate_chunks.py \
        --files "${params.files}" \
        --numChunks ${params.numChunks} \
        --out chunks.tsv

    cp chunks.tsv "${params.chunks_tsv}"
    """
}


// 2) Run LDSC per chunk
process RUN_CHUNK {
    tag { "chunk:${chunk_id}" }
    cpus 1
    memory "12 GB"
    time "100d"
    errorStrategy 'retry'
    maxRetries 2
    publishDir "${params.outdir}", mode: 'copy', overwrite: false

    input:
    tuple val(chunk_id), val(start), val(end)

    output:
    stdout

    script:
    """
    mkdir -p ${params.logs_dir}
    echo "Running chunk ${chunk_id} start=${start} end=${end}"
    python3 ${projectDir}/run_chunk.py \
        --files "${params.files}" \
        --start ${start} --end ${end} \
        --outdir "${params.outdir}" \
        --task-id ${chunk_id}
    """
}


// 3) Workflow definition
workflow {

    // Step 1: generate chunks
    chunks_file = GENERATE_CHUNKS()

    // Step 2: convert chunks.tsv to channel of tuples
    chunks_ch = chunks_file
        .flatMap { file ->
            file.readLines().collect { line ->
                def parts = line.tokenize('\t')
                def cid = parts[0].toInteger()
                def s   = parts[1].toInteger()
                def e   = parts[2].toInteger()
                return tuple(cid, s, e)
            }
        }

    // Step 3: run LDSC per chunk
    RUN_CHUNK(chunks_ch)
}