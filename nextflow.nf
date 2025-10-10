$HOSTNAME = ""
params.outdir = 'results'  

def pathChecker(input, path, type){
	def cmd = "mkdir -p check && mv ${input} check/. "
	if (!input || input.empty()){
		input = file(path).getName().toString()
		cmd = "mkdir -p check && cd check && ln -s ${path} ${input} && cd .."
		if (path.indexOf('s3:') > -1 || path.indexOf('S3:') >-1){
			def recursive = (type == "folder") ? "--recursive" : ""
			cmd = "mkdir -p check && cd check && aws s3 cp ${recursive} ${path} ${workDir}/${input} && ln -s ${workDir}/${input} . && cd .."
		} else if (path.indexOf('gs:') > -1 || path.indexOf('GS:') >-1){
			if (type == "folder"){
				cmd = "mkdir -p check ${workDir}/${input} && cd check && gsutil rsync -r ${path} ${workDir}/${input} && cp -R ${workDir}/${input} . && cd .."
			} else {
				cmd = "mkdir -p check && cd check && gsutil cp ${path} ${workDir}/${input} && cp -R ${workDir}/${input} . && cd .."
			}
		} else if (path.indexOf('/') == -1){
			cmd = ""
		}
}
	return [cmd,input]
}
if (!params.reads){params.reads = ""} 
if (!params.mate){params.mate = ""} 
if (!params.firstRound){params.firstRound = ""} 
if (!params.secondRound){params.secondRound = ""} 
if (!params.suffix){params.suffix = ""} 
if (!params.prefix){params.prefix = ""} 
if (!params.genome){params.genome = ""} 
if (!params.comparefile){params.comparefile = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)

if (params.reads){
Channel
	.fromFilePairs( params.reads,checkExists:true , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 ) 
	.set{g_1_0_g_0}
  } else {  
	g_1_0_g_0 = Channel.empty()
 }

Channel.value(params.mate).set{g_2_1_g_0}
Channel.value(params.firstRound).set{g_7_2_g_56}
Channel.value(params.secondRound).set{g_21_2_g_57}
Channel.value(params.suffix).set{g_41_1_g_38}
Channel.value(params.prefix).set{g_42_2_g_38}
g_48_0_g_46 = file(params.genome, type: 'any')
g_48_0_g_55 = file(params.genome, type: 'any')
g_50_3_g_38 = params.comparefile && file(params.comparefile, type: 'any').exists() ? file(params.comparefile, type: 'any') : ch_empty_file_1

build_BWA_index = params.Check_Build_BWA.build_BWA_index
//* params.bwa_index =  ""  //* @input

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 50
}
//* platform
//* platform
//* autofill

process Check_Build_BWA {

input:
 path genome

output:
 path "$index"  ,emit:g_46_bwaindex00_g_49 

stageInMode 'copy'

when:
build_BWA_index == true && ((params.run_BWA && (params.run_BWA == "yes")) || !params.run_BWA)

script:

bwa_build_parameters = params.Check_Build_BWA.bwa_build_parameters
basename = genome.baseName
index = "BWAIndex" 


"""
mkdir -p $index && mv $genome $index/. && cd $index
bwa index ${bwa_build_parameters} ${genome} 
samtools faidx ${genome} 
gatk CreateSequenceDictionary -R ${genome} 
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 4
}
//* platform
//* platform
//* autofill

process check_BWA_files {

input:
 path bwa

output:
 path "*/${bwa2}" ,optional:true  ,emit:g_49_bwaindex02_g_0 

container 'quay.io/viascientific/pipeline_base_image:1.0'
stageInMode 'copy'

when:
(params.run_BWA && (params.run_BWA == "yes")) || !params.run_BWA

script:
(cmd, bwa2) = pathChecker(bwa, params.bwa_index, "folder")
"""
$cmd
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 8
    $MEMORY = 32
}
//* platform
//* platform
//* autofill

process align {

input:
 tuple val(name),file(reads)
 val mate
 path ref

output:
 tuple val(name), file("${name}_aligned_reads.bam")  ,emit:g_0_bam_file00_g_35 

script:

readGroup = "@RG\\tID:${name}\\tLB:${name}\\tPL:${params.pl}\\tPM:${params.pm}\\tSM:${name}"
bwa_mem_align_parameters = params.align.bwa_mem_align_parameters

"""
indexname=\$(ls ${ref}/*.fa )
ls $ref
bwa mem -t ${task.cpus} ${bwa_mem_align_parameters} \
	-R '${readGroup}' \
	-P \${indexname}  \
	${reads} \
	| samtools view -bh - | samtools sort - -o ${name}_aligned_reads.bam
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 2
    $MEMORY = 64
}
//* platform
//* platform
//* autofill

process markDuplicatesSpark {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_dedup_metrics.txt$/) "metrics/$filename"}
input:
 tuple val(name), file(reads)

output:
 tuple val(name), file("${name}_sorted_dedup.bam")  ,emit:g_35_mapped_reads00_g_4 
 path "${name}_dedup_metrics.txt"  ,emit:g_35_txtFile11 

container 'quay.io/biocontainers/gatk4:4.5.0.0--py36hdfd78af_0'

script:
	
"""
mkdir -p tmp/${name}
gatk --java-options '-Djava.io.tmpdir=tmp/${name}' \
 MarkDuplicates \
-I ${reads} \
-M ${name}_dedup_metrics.txt \
-O ${name}_sorted_dedup.bam 
rm -r tmp/${name}
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 50
}
//* platform
//* platform
//* autofill

process build_gatk4_genome_dictionary {

input:
 path genome

output:
 path "genomeDict"  ,emit:g_55_genomeDict01_g_4 

container 'quay.io/viascientific/gatk:1.0.0'
stageInMode 'copy'

script:

basename = genome.baseName

"""
mkdir -p genomeDict && mv ${genome} genomeDict/ && cd genomeDict
samtools faidx ${genome}
gatk CreateSequenceDictionary -R ${genome} 
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 2
}
//* platform
//* platform
//* autofill

process getMetrics {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_alignment_metrics.txt$/) "metrics/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_insert_metrics.txt$/) "metrics/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_insert_size_histogram.pdf$/) "report/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_depth_out.txt$/) "metrics/$filename"}
input:
 tuple val(name),file(sorted_dedup_reads)
 path ref

output:
 path "${name}_alignment_metrics.txt"  ,emit:g_4_txtFile00 
 path "${name}_insert_metrics.txt" ,optional:true  ,emit:g_4_txtFile11 
 path "${name}_insert_size_histogram.pdf" ,optional:true  ,emit:g_4_outputFilePdf22 
 path "${name}_depth_out.txt"  ,emit:g_4_txtFile33 

container 'quay.io/viascientific/variant_calling:1.0'

errorStrategy 'retry'
maxRetries 1

when:
(params.run_Metrics && (params.run_Metrics == "yes")) || !params.run_Metrics

script:
"""
indexname=\$(ls ${ref}/*.fa )
    picard \
       CollectAlignmentSummaryMetrics \
	   R=\$indexname \
       I=${sorted_dedup_reads} \
	   O=${name}_alignment_metrics.txt
    picard \
        CollectInsertSizeMetrics \
        INPUT=${sorted_dedup_reads} \
	    OUTPUT=${name}_insert_metrics.txt \
        HISTOGRAM_FILE=${name}_insert_size_histogram.pdf 
    samtools depth -a ${sorted_dedup_reads} > ${name}_depth_out.txt
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 2
    $MEMORY = 8
}
//* platform
//* platform
//* autofill

process HaplotypeCaller {

input:
 tuple val(name), file(input_bam)
 path ref
 val round

output:
 tuple val(name), val(round), file("${input_bam}"), file("${name}_raw_variants_${round}.vcf")  ,emit:g_56_VCFset00_g_8 

container 'quay.io/viascientific/gatk:1.0.0'

script:

"""
samtools index $input_bam
indexname=\$(ls ${ref}/*.fa )
 gatk HaplotypeCaller \
	-R \${indexname} \
	-I $input_bam \
	-O ${name}_raw_variants_${round}.vcf
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 2
    $MEMORY = 4
}
//* platform
//* platform
//* autofill

process selectVariants {

input:
 tuple val(name), val(round),  file(inputbam), file(variants)
 path ref

output:
 tuple val(name), val(round),  file("${inputbam}"), file("${name}_raw_*_${round}.vcf*")  ,emit:g_8_VCFset00_g_9 

container 'quay.io/biocontainers/gatk4:4.5.0.0--py36hdfd78af_0'

script:
	
"""
indexname=\$(ls ${ref}/*.fa )
gatk SelectVariants \
	-R \${indexname} \
	-V ${variants} \
	-select-type SNP \
	-O ${name}_raw_snps_${round}.vcf
gatk SelectVariants \
	-R \${indexname} \
	-V ${variants} \
	-select-type INDEL \
	-O ${name}_raw_indels_${round}.vcf
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 2
    $MEMORY = 4
}
//* platform
//* platform
//* autofill

process VariantFiltration {

input:
 tuple val(name), val(round), file(inputbam), file(variants)
 path ref

output:
 tuple val(name), val(round), file("${inputbam}"),  file("${name}_filtered_*_${round}.vcf*")  ,emit:g_9_VCFset00_g_14 
 tuple val(name), file("${name}_filtered_*_${round}.vcf*")  ,emit:g_9_VCFset11 

container 'quay.io/biocontainers/gatk4:4.5.0.0--py36hdfd78af_0'

script:
	
"""
#FOR SNPS
indexname=\$(ls ${ref}/*.fa )
gatk VariantFiltration \
	-R \${indexname} \
	-V ${name}_raw_snps_${round}.vcf \
	-O ${name}_filtered_snps_${round}.vcf \
	-filter-name "QD_filter" -filter "QD < 2.0" \
	-filter-name "FS_filter" -filter "FS > 60.0" \
	-filter-name "MQ_filter" -filter "MQ < 40.0" \
	-filter-name "SOR_filter" -filter "SOR > 4.0" \
	-filter-name "MQRankSum_filter" -filter "MQRankSum < -12.5" \
	-filter-name "ReadPosRankSum_filter" -filter "ReadPosRankSum < -8.0"
#FOR INDELS
gatk VariantFiltration \
        -R \${indexname} \
        -V ${name}_raw_indels_${round}.vcf \
        -O ${name}_filtered_indels_${round}.vcf \
	-filter-name "QD_filter" -filter "QD < 2.0" \
	-filter-name "FS_filter" -filter "FS > 200.0" \
	-filter-name "SOR_filter" -filter "SOR > 10.0"

"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 2
}
//* platform
//* platform
//* autofill

process BaseRecalibrator {

input:
 tuple val(name), val(round), file(input_bam), file(filtered_variants)
 path ref

output:
 tuple val(name), file("${input_bam}"), file("${name}_bqsr_*.vcf*"), file("${name}_recal_data.table")  ,emit:g_14_VCFset00_g_16 
 val basecal_parameters  ,emit:g_14_run_parameters12_g_16 

container 'quay.io/biocontainers/gatk4:4.5.0.0--py36hdfd78af_0'

script:
basecal_parameters = params.BaseRecalibrator.basecal_parameters


"""
indexname=\$(ls ${ref}/*.fa )
gatk SelectVariants \
	--exclude-filtered \
	-V ${name}_filtered_snps_${round}.vcf \
	-O ${name}_bqsr_snps.vcf

gatk SelectVariants \
	--exclude-filtered \
	-V ${name}_filtered_indels_${round}.vcf \
	-O ${name}_bqsr_indels.vcf
	
gatk BaseRecalibrator \
	-R \${indexname}  ${basecal_parameters} \
	-I ${input_bam} \
	--known-sites ${name}_bqsr_snps.vcf \
    --known-sites ${name}_bqsr_indels.vcf \
	-O ${name}_recal_data.table

"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 5
}
//* platform
//* platform
//* autofill

process applyBSQRS {

input:
 tuple val(name), file(input_bam), file(variants), file(recal_table)
 path ref
 val basecal_parameters

output:
 tuple val(name),  file("${name}_recal_data.table"),  file("${name}_post_recal_data.table")  ,emit:g_16_outputFileTab00_g_17 
 tuple val(name), file("${name}_recal.bam")  ,emit:g_16_mapped_reads10_g_57 

container 'quay.io/biocontainers/gatk4:4.5.0.0--py36hdfd78af_0'

script:
"""
indexname=\$(ls ${ref}/*.fa )
	gatk ApplyBQSR \
        -R \$indexname \
        -I $input_bam \
        -bqsr ${name}_recal_data.table \
        -O ${name}_recal.bam
    gatk BaseRecalibrator \
	    -R \$indexname ${basecal_parameters} \
		-I ${name}_recal.bam \
	    --known-sites ${name}_bqsr_snps.vcf\
		--known-sites ${name}_bqsr_indels.vcf \
		-O ${name}_post_recal_data.table
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 4
    $MEMORY = 4
}
//* platform
//* platform
//* autofill

process AnalyzeCovariates {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_recalibration_plots.pdf$/) "AnalyzeCovarage/$filename"}
input:
 tuple val(name),file(recal_table), file(post_recal_table)

output:
 path "${name}_recalibration_plots.pdf"  ,emit:g_17_outputFilePdf00 

container 'quay.io/viascientific/variant_calling:1.0'

errorStrategy 'retry'
maxRetries 1

when:
(params.run_AnalyzeCoverage && (params.run_AnalyzeCoverage == "yes")) || !params.run_AnalyzeCoverage
script:

"""
gatk AnalyzeCovariates \
	-before $recal_table \
	-after $post_recal_table \
	-plots ${name}_recalibration_plots.pdf
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 2
    $MEMORY = 8
}
//* platform
//* platform
//* autofill

process CalibHaplotypeCaller {

input:
 tuple val(name), file(input_bam)
 path ref
 val round

output:
 tuple val(name), val(round), file("${input_bam}"), file("${name}_raw_variants_${round}.vcf")  ,emit:g_57_VCFset00_g_22 

container 'quay.io/viascientific/gatk:1.0.0'

script:

"""
samtools index $input_bam
indexname=\$(ls ${ref}/*.fa )
 gatk HaplotypeCaller \
	-R \${indexname} \
	-I $input_bam \
	-O ${name}_raw_variants_${round}.vcf
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 2
    $MEMORY = 4
}
//* platform
//* platform
//* autofill

process selectPostSNPs {

input:
 tuple val(name), val(round),  file(inputbam), file(variants)
 path ref

output:
 tuple val(name), val(round),  file("${inputbam}"), file("${name}_raw_*_${round}.vcf*")  ,emit:g_22_VCFset00_g_24 

container 'quay.io/biocontainers/gatk4:4.5.0.0--py36hdfd78af_0'

script:
	
"""
indexname=\$(ls ${ref}/*.fa )
gatk SelectVariants \
	-R \${indexname} \
	-V ${variants} \
	-select-type SNP \
	-O ${name}_raw_snps_${round}.vcf
gatk SelectVariants \
	-R \${indexname} \
	-V ${variants} \
	-select-type INDEL \
	-O ${name}_raw_indels_${round}.vcf
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 2
    $MEMORY = 4
}
//* platform
//* platform
//* autofill

process SNPPostFIltration {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_filtered_.*_${round}.vcf.*$/) "filtered_snps/$filename"}
input:
 tuple val(name), val(round), file(inputbam), file(variants)
 path ref

output:
 tuple val(name), val(round), file("${inputbam}"),  file("${name}_filtered_*_${round}.vcf*")  ,emit:g_24_VCFset00_g_26 
 tuple val(name), file("${name}_filtered_*_${round}.vcf*")  ,emit:g_24_VCFset11 

container 'quay.io/biocontainers/gatk4:4.5.0.0--py36hdfd78af_0'

script:
	
"""
#FOR SNPS
indexname=\$(ls ${ref}/*.fa )
gatk VariantFiltration \
	-R \${indexname} \
	-V ${name}_raw_snps_${round}.vcf \
	-O ${name}_filtered_snps_${round}.vcf \
	-filter-name "QD_filter" -filter "QD < 2.0" \
	-filter-name "FS_filter" -filter "FS > 60.0" \
	-filter-name "MQ_filter" -filter "MQ < 40.0" \
	-filter-name "SOR_filter" -filter "SOR > 4.0" \
	-filter-name "MQRankSum_filter" -filter "MQRankSum < -12.5" \
	-filter-name "ReadPosRankSum_filter" -filter "ReadPosRankSum < -8.0"
#FOR INDELS
gatk VariantFiltration \
        -R \${indexname} \
        -V ${name}_raw_indels_${round}.vcf \
        -O ${name}_filtered_indels_${round}.vcf \
	-filter-name "QD_filter" -filter "QD < 2.0" \
	-filter-name "FS_filter" -filter "FS > 200.0" \
	-filter-name "SOR_filter" -filter "SOR > 10.0"

"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 2
    $MEMORY = 64
}
//* platform
//* platform
//* autofill

process SnpEff {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_filtered_snps.ann.vcf$/) "snp_vcfout/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_snpEff_summary.html$/) "SnpEff_report/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_snpEff_genes.txt$/) "SnpEff/$filename"}
input:
 tuple val(name), val(round), file(inputbam), file(filtered_snps)

output:
 path "${name}_filtered_snps.ann.vcf"  ,emit:g_26_outputFileVCF00_g_38 
 path "${name}_snpEff_summary.html"  ,emit:g_26_outputHTML11 
 path "${name}_snpEff_genes.txt"  ,emit:g_26_txtFile22 

errorStrategy 'retry'
maxRetries 1

when:
(params.run_snpEff && (params.run_snpEff == "yes")) || !params.run_snpEff
script:
dataDir = ""
configFile = ""
if (params.dataDir && params.dataDir != ""){
     dataDir = params.dataDir
     configFile = "-c snpEff.config"
} 
else {
	dataDir = "/tmp/datasnp"
}
    
"""
# R64-1-1.99 Saccharomyces_cerevisiae
# GRCh38.p7.RefSeq Homo_sapiens
# GRCm38.75 Mus_musculus

export JAVA_HOME=/opt/conda/envs/via/bin/

if [ "${dataDir}" != "/tmp/datasnp" ]; then
    echo "${params.snpeff_db}.genome : ${params.snpeff_db}" > snpEff.config
fi

snpEff -Xmx64g -v ${configFile} \
	-dataDir ${dataDir} \
	${params.snpeff_db} \
	${name}_filtered_snps_${round}.vcf > ${name}_filtered_snps.ann.vcf
	mv snpEff_summary.html ${name}_snpEff_summary.html
	sed -i 's/snpEff_genes.txt/${name}_snpEff_genes.txt/g' ${name}_snpEff_summary.html
	sed -i -e '1d' snpEff_genes.txt 
	mv snpEff_genes.txt ${name}_snpEff_genes.txt
"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 2
}
//* platform
//* platform
//* autofill

process vcfcomparison {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /results\/${prefix}.*.vcf$/) "snp_vcfout/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /results\/${prefix}.*.tsv$/) "Tables/$filename"}
input:
 path snp_variants
 val suffix
 val prefix
 path comparefile

output:
 path "results/${prefix}*.vcf"  ,emit:g_38_vfcFile00 
 path "results/${prefix}*.tsv"  ,emit:g_38_outFileTSV11 

when:
((params.run_snpEff && (params.run_snpEff == "yes")) || !params.run_snpEff) && params.run_Comparison == 'yes'

script:
"""
#!/usr/bin/env perl
my \$compfile = "${comparefile}";
my \$suffix = "${params.suffix}";
my \$prefix ="${params.prefix}";
open(FH, '<', \$compfile) or die \$!;
runCommand("rm -rf results && mkdir -p results");

my %isec = ();
my %gcount = ();
my \$i=0;
while(<FH>){
   if (\$i>0){
      my @groups = split(/[;\\s\\t,]/,\$_);
      if (exists \$isec{\$groups[1]}) { \$isec{\$groups[1]} .= " results/".\$groups[0].\$suffix.".gz"; } else {  \$isec{\$groups[1]} = "results/".\$groups[0].\$suffix.".gz"; }
      if (exists \$gcount{\$groups[1]}) { \$gcount{\$groups[1]}++;} else { \$gcount{\$groups[1]} = 1;}
      runCommand("cp ".\$groups[0].\$suffix." results/".\$groups[0].\$suffix );
      runCommand("sed -e \\"s/INFO' /INFO'/\\" ".\$groups[0].\$suffix." > results/".\$groups[0].\$suffix );
      runCommand("bgzip results/".\$groups[0].\$suffix." && tabix -f -p vcf results/".\$groups[0].\$suffix.".gz");
   }
   \$i++;
}
close(FH);
foreach my \$group (keys %isec)
{
   if  (\$gcount{\$group} > 1 ) {
        #run intersect for the snps if they are in the same group
        runCommand("vcf-isec -f ".\$isec{\$group}." > results/".\$group.".vcf");
        runCommand("bgzip results/".\$group.".vcf && tabix -f -p vcf results/".\$group.".vcf.gz");
   }
   else {
        #if there is only one file in the group. move the file as group
        runCommand("mv ".\$isec{\$group}." results/".\$group.".vcf.gz");
        runCommand("mv ".\$isec{\$group}.".tbi results/".\$group.".vcf.gz.tbi");
   }
}
foreach my \$group (keys %isec)
{
   foreach my \$group2 (keys %isec)
   {
      if (\$group ne \$group2){
           runCommand("vcf-isec -f -c results/".\$group.".vcf.gz results/".\$group2.".vcf.gz > results/".\$prefix."present_".\$group."_absent_".\$group2.".vcf");
           runCommand("grep -v \\\"##\\\" results/".\$prefix."present_".\$group."_absent_".\$group2.".vcf > results/".\$prefix."present_".\$group."_absent_".\$group2.".tsv");
      }
   }
}


sub runCommand {
    my (\$com) = @_;
    if (\$com eq ""){
        return "";
    }
    my \$error = system(@_);
    if   (\$error) { die "Command failed: \$error \$com\n"; }
    else          { print "Command successful: \$com\n"; }
}

"""
}


workflow {


Check_Build_BWA(g_48_0_g_46)
g_46_bwaindex00_g_49 = Check_Build_BWA.out.g_46_bwaindex00_g_49

g_46_bwaindex00_g_49= g_46_bwaindex00_g_49.ifEmpty(ch_empty_file_1) 


if (!((params.run_BWA && (params.run_BWA == "yes")) || !params.run_BWA)){
g_46_bwaindex00_g_49.set{g_49_bwaindex02_g_0}
} else {

check_BWA_files(g_46_bwaindex00_g_49)
g_49_bwaindex02_g_0 = check_BWA_files.out.g_49_bwaindex02_g_0
}


align(g_1_0_g_0,g_2_1_g_0,g_49_bwaindex02_g_0)
g_0_bam_file00_g_35 = align.out.g_0_bam_file00_g_35


markDuplicatesSpark(g_0_bam_file00_g_35)
g_35_mapped_reads00_g_4 = markDuplicatesSpark.out.g_35_mapped_reads00_g_4
(g_35_mapped_reads00_g_56) = [g_35_mapped_reads00_g_4]
g_35_txtFile11 = markDuplicatesSpark.out.g_35_txtFile11


build_gatk4_genome_dictionary(g_48_0_g_55)
g_55_genomeDict01_g_4 = build_gatk4_genome_dictionary.out.g_55_genomeDict01_g_4
(g_55_genomeDict01_g_8,g_55_genomeDict01_g_9,g_55_genomeDict01_g_14,g_55_genomeDict01_g_16,g_55_genomeDict01_g_56,g_55_genomeDict01_g_57,g_55_genomeDict01_g_24,g_55_genomeDict01_g_22) = [g_55_genomeDict01_g_4,g_55_genomeDict01_g_4,g_55_genomeDict01_g_4,g_55_genomeDict01_g_4,g_55_genomeDict01_g_4,g_55_genomeDict01_g_4,g_55_genomeDict01_g_4,g_55_genomeDict01_g_4]


getMetrics(g_35_mapped_reads00_g_4,g_55_genomeDict01_g_4)
g_4_txtFile00 = getMetrics.out.g_4_txtFile00
g_4_txtFile11 = getMetrics.out.g_4_txtFile11
g_4_outputFilePdf22 = getMetrics.out.g_4_outputFilePdf22
g_4_txtFile33 = getMetrics.out.g_4_txtFile33


HaplotypeCaller(g_35_mapped_reads00_g_56,g_55_genomeDict01_g_56,g_7_2_g_56)
g_56_VCFset00_g_8 = HaplotypeCaller.out.g_56_VCFset00_g_8


selectVariants(g_56_VCFset00_g_8,g_55_genomeDict01_g_8)
g_8_VCFset00_g_9 = selectVariants.out.g_8_VCFset00_g_9


VariantFiltration(g_8_VCFset00_g_9,g_55_genomeDict01_g_9)
g_9_VCFset00_g_14 = VariantFiltration.out.g_9_VCFset00_g_14
g_9_VCFset11 = VariantFiltration.out.g_9_VCFset11


BaseRecalibrator(g_9_VCFset00_g_14,g_55_genomeDict01_g_14)
g_14_VCFset00_g_16 = BaseRecalibrator.out.g_14_VCFset00_g_16
g_14_run_parameters12_g_16 = BaseRecalibrator.out.g_14_run_parameters12_g_16


applyBSQRS(g_14_VCFset00_g_16,g_55_genomeDict01_g_16,g_14_run_parameters12_g_16)
g_16_outputFileTab00_g_17 = applyBSQRS.out.g_16_outputFileTab00_g_17
g_16_mapped_reads10_g_57 = applyBSQRS.out.g_16_mapped_reads10_g_57


AnalyzeCovariates(g_16_outputFileTab00_g_17)
g_17_outputFilePdf00 = AnalyzeCovariates.out.g_17_outputFilePdf00


CalibHaplotypeCaller(g_16_mapped_reads10_g_57,g_55_genomeDict01_g_57,g_21_2_g_57)
g_57_VCFset00_g_22 = CalibHaplotypeCaller.out.g_57_VCFset00_g_22


selectPostSNPs(g_57_VCFset00_g_22,g_55_genomeDict01_g_22)
g_22_VCFset00_g_24 = selectPostSNPs.out.g_22_VCFset00_g_24


SNPPostFIltration(g_22_VCFset00_g_24,g_55_genomeDict01_g_24)
g_24_VCFset00_g_26 = SNPPostFIltration.out.g_24_VCFset00_g_26
g_24_VCFset11 = SNPPostFIltration.out.g_24_VCFset11


SnpEff(g_24_VCFset00_g_26)
g_26_outputFileVCF00_g_38 = SnpEff.out.g_26_outputFileVCF00_g_38
g_26_outputHTML11 = SnpEff.out.g_26_outputHTML11
g_26_txtFile22 = SnpEff.out.g_26_txtFile22



vcfcomparison(g_26_outputFileVCF00_g_38.collect(),g_41_1_g_38,g_42_2_g_38,g_50_3_g_38)
g_38_vfcFile00 = vcfcomparison.out.g_38_vfcFile00
g_38_outFileTSV11 = vcfcomparison.out.g_38_outFileTSV11


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
