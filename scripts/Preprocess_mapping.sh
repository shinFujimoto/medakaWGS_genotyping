# --------------------------------------------------
# Preprocess_mapping
# 
# Mapping process using by bwa-mem2
# Date: 2025/04/03
# Author: Shingo Fujimoto
# --------------------------------------------------
# set the working directory
workDIR="medakaWGS_genotyping/genotyping_refHdrR"
library="medakaWGS_genotyping/genotyping_refHdrR/bin" # directory of the software resouces
refDIR="medakaWGS_genotyping/genotyping_refHdrR/genome/refHdrR/GCF_002234675.1"
referenceIndex="GCF_002234675.1_ASM223467v1_HdrR_dmy_000829F.fna" # prefix of the reference genome
fastq="medakaWGS_genotyping/genotyping_refHdrR/read"
log="medakaWGS_genotyping/genotyping_refHdrR/log"

cd $workDIR
# mkdir $log/fastp
# mkdir $log/bamStat
# mkdir $log/gatk
# mkdir $log/vcf

# ---------------------------------------------------------------------
# 1. Read group information obtained from fastq and converted BAM format
#     fastp -> bwa-mem2 -> samtools sort, output file is BAM format
#     fastp excluded the low quality bases and truncated reads (<50)
# ---------------------------------------------------------------------
cd $workDIR

# Temporally file directory
mkdir $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane

awk '!/^#/' read/mappingSampleList_JN00038177_Olat.txt | while read -a line; do

 # file names in fastq
 readDIR=${line[0]} # fastq, directory
 sequence_R1_filename=${line[1]} # read1 sequence file name
 sequence_R2_filename=${line[2]} # read2 sequence file name
 sample_name=${line[3]} # sample name suffix
 library_name=${line[3]} # sequence library identifier

 # read group information for gatk
 fastq_header=() # Declared as an array
 fastq_header=($(gzip -cd $fastq/$readDIR/${sequence_R1_filename} | \
         head -n 1 | \
         tr ':' ' ' | \
         tr '+' '_'))
 RG_ID=${fastq_header[2]}.${fastq_header[3]}.${fastq_header[10]}
 RG_PU=${fastq_header[2]}.${fastq_header[3]}

 # fastq -> sam -> sorted bam
 # Mapping on the reference genome and format conversion from sam to sorted bam
 fastp --in1 ${fastq}/${readDIR}/${sequence_R1_filename} \
      --in2 ${fastq}/${readDIR}/${sequence_R2_filename} \
      --detect_adapter_for_pe \
      --cut_front \
      --cut_tail \
      --cut_mean_quality=20 \
      --length_required=50 \
      --overrepresentation_analysis \
      --json=${log}/fastp/${sample_name}.json \
      --html=${log}/fastp/${sample_name}.html \
      --report_title="fastp report for ${sample_name}" \
      --thread=4 \
      --stdout | \
 $library/bwa-mem2 mem -t 64 \
       -p \
       $refDIR/${referenceIndex} - | \
 samtools sort -@ 32 > $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted.bam

 # Confirm the mapped read summary in raw reads
 samtools flagstat -@ 32 $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted.bam > $log/bamStat/${sample_name}_sorted_flagstat.txt &
done

# ---------------------------------------------------------------------
# 2. Mark the PCR duplicate, Add the Read Group,
#    raw variant calling for each BAM files,
#    and apply the Base Quality Score Recalibration
# ---------------------------------------------------------------------
awk '!/^#/' read/mappingSampleList_JN00038177_Olat.txt | while read -a line; do
 # file names in fastq
 readDIR=${line[0]} # fastq, directory
 sequence_R1_filename=${line[1]} # read1 sequence file name
 sequence_R2_filename=${line[2]} # read2 sequence file name
 sample_name=${line[3]} # sample name suffix
 library_name=${line[3]} # sequence library identifier

 # read group information for gatk
 fastq_header=() # Declared as an array
 fastq_header=($(gzip -cd $fastq/$readDIR/${sequence_R1_filename} | \
         head -n 1 | \
         tr ':' ' ' | \
         tr '+' '_'))
 RG_ID=${fastq_header[2]}.${fastq_header[3]}.${fastq_header[10]}
 RG_PU=${fastq_header[2]}.${fastq_header[3]}

 # Add the read group information
 $library/gatk AddOrReplaceReadGroups \
       -I $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted.bam \
       -O $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted_RG.bam \
       -RGID ${RG_ID} \
       -RGLB ${library_name} \
       -RGPL ILLUMINA \
       -RGPU ${RG_PU} \
       -RGSM ${sample_name}

 # Check the duplicate reads
 $library/gatk MarkDuplicates -I $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted_RG.bam \
                      -O $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted_markdup.bam \
                      -M $log/gatk/${sample_name}_markdup_metrics.txt

 # Calculate the alignment metrics in the BAM files
 $library/gatk CollectAlignmentSummaryMetrics \
        -I $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted_markdup.bam \
        -R $refDIR/${referenceIndex} \
        -O $log/gatk/${sample_name}_alignment_metrics.txt &

 # Call variants
 samtools index $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted_markdup.bam # Require to calculate the pararell process
 ls -1 $refDIR/reference_interval_list_48 | xargs -n 1 -P 48 -I {} $library/gatk HaplotypeCaller \
        -R $refDIR/${referenceIndex} \
        -I $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted_markdup.bam \
        -L $refDIR/reference_interval_list_48/{} \
        -O $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/tmp_{}_raw_variants.vcf
 
 # Concatinate VCF files
 ls $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/tmp_*_raw_variants.vcf | sort > $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/vcf_list.txt
 $library/gatk GatherVcfs \
    $(cat $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/vcf_list.txt | sed 's/^/-I /') \
    -O $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_raw_variants.vcf

 # Extract SNPs & Indels
 $library/gatk SelectVariants \
        -R $refDIR/${referenceIndex} \
        -V $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_raw_variants.vcf \
        -select-type SNP \
        -O $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/raw_snps.vcf
 $library/gatk SelectVariants \
        -R $refDIR/${referenceIndex} \
        -V $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_raw_variants.vcf \
        -select-type INDEL \
        -O $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/raw_indels.vcf

 # Filter SNPs
 $library/gatk VariantFiltration \
        -R $refDIR/${referenceIndex} \
        -V $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/raw_snps.vcf \
        -O $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/filtered_snps.vcf \
        -filter-name "QD_filter" -filter "QD < 2.0" \
        -filter-name "FS_filter" -filter "FS > 60.0" \
        -filter-name "MQ_filter" -filter "MQ < 40.0" \
        -filter-name "SOR_filter" -filter "SOR > 4.0" \
        -filter-name "MQRankSum_filter" -filter "MQRankSum < -12.5" \
        -filter-name "ReadPosRankSum_filter" -filter "ReadPosRankSum < -8.0"
 # Filter InDELs
 $library/gatk VariantFiltration \
        -R $refDIR/${referenceIndex} \
        -V $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/raw_indels.vcf \
        -O $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/filtered_indels.vcf \
        -filter-name "QD_filter" -filter "QD < 2.0" \
        -filter-name "FS_filter" -filter "FS > 200.0" \
        -filter-name "SOR_filter" -filter "SOR > 10.0"

 # Exclude Filtered Variants
 $library/gatk SelectVariants \
          --exclude-filtered \
          -V $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/filtered_snps.vcf \
        -O $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/bqsr_snps.vcf
 $library/gatk SelectVariants \
         --exclude-filtered \
         -V $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/filtered_indels.vcf \
         -O $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/bqsr_indels.vcf

 # Base Quality Score Recalibration (BQSR) 
 $library/gatk BaseRecalibrator \
        -R $refDIR/${referenceIndex} \
        -I $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted_markdup.bam \
        --known-sites $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/bqsr_snps.vcf \
        --known-sites $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/bqsr_indels.vcf \
        -O $workDIR/log/gatk/${sample_name}_recal_data.table

 # Apply BQSR
 $library/gatk ApplyBQSR \
        -R $refDIR/${referenceIndex} \
        -I $workDIR/tmp/Olat_Okinawa_Nagasaki_Shimane/${sample_name}_sorted_markdup.bam \
        -bqsr $workDIR/log/gatk/${sample_name}_recal_data.table \
        -O $workDIR/mapping/${sample_name}_recal.bam &
done

# ---------------------------------------------------------------------
# 3. Caluclate the average sequence depth in each cromosome
# ---------------------------------------------------------------------
# raw fastq read number
awk '!/^#/' read/mappingSampleList_JN00038177_Olat.txt | while read -a line; do
 # file names in fastq
 readDIR=${line[0]}
 sequence_R1_filename=${line[1]} # R1 file name
 sample_name=${line[3]} # sample name suffix
 fastq_rowNum=($(zcat $fastq/$readDIR/${sequence_R1_filename} | wc -l))
 fastq_readNum=$((fastq_rowNum / 4))
 echo $sample_name $fastq_rowNum $fastq_readNum >> $log/bamStat/raw_fastq_read_medakaWGS_genotyping_Osak_20251014.txt
done

# sequence coverage calculation
awk '!/^#/' read/mappingSampleList_JN00038177_Olat.txt | awk '{print $4}' | xargs -n1 -P8 -I{} sh -c \
 "samtools coverage ./mapping/{}_recal.bam -o ./log/bamStat/{}_bqsr_coverage.txt"

