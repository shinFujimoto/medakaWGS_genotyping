This directory contains intermediate files used when genotypes are estimated using BWA-GATK.

-------------------------------------------
scripts: Shell script command for genotyping calculation using BWA-mem2 and GATK
read: Raw read data of fastq format files  
tmp: temporally intermediate files  
mapping: BAM format file with each read mapped onto a reference sequence using BWA-mem2.  
gvcf: Individual genotype estimated files of GVCF format  
log: Sample list to make the jointgenotyping VCF files, Summary statistics (BAM, VCF)  
