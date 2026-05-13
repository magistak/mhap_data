./Bismark/bismark_methylation_extractor_cms \
    ./sra/bismark_out_SRR9190429/align/SRR9190429_1_val_1_bismark_bt2_pe.bam \
    -p --no_overlap --CX --bedGraph --cytosine_report \
    --genome_folder ./genome/hg19/ \
    -o ./sra/bismark_out_SRR9190429/methylation_calls/ \
    --dup_sqrt_cms \
    --multicore 5