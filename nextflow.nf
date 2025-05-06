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
if (!params.genome){params.genome = ""} 
// Stage empty file to be used as an optional input where required
ch_empty_file_1 = file("$baseDir/.emptyfiles/NO_FILE_1", hidden:true)

if (params.reads){
Channel
	.fromFilePairs( params.reads,checkExists:true , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 ) 
	.set{g_1_1_g_63}
  } else {  
	g_1_1_g_63 = Channel.empty()
 }

Channel.value(params.mate).set{g_2_1_g_59}
(g_2_0_g_63) = [g_2_1_g_59]
Channel.value(params.firstRound).set{g_7_2_g_56}
g_48_0_g_55 = file(params.genome, type: 'any')
g_48_0_g_58 = file(params.genome, type: 'any')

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
 path "genomeDict"  ,emit:g_55_genomeDict01_g_56 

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

build_BWA_index = params.Check_Build_BWAMEM2.build_BWA_index
//* params.bwa_index =  ""  //* @input

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 100
}
//* platform
//* platform
//* autofill

process Check_Build_BWAMEM2 {

input:
 path genome

output:
 path "$index"  ,emit:g_58_bwaindex00_g_49 

container = 'quay.io/kyle92/bwamem2-gatk4:1.0.1'
stageInMode 'copy'

when:
build_BWA_index == true && ((params.run_BWA && (params.run_BWA == "yes")) || !params.run_BWA)

script:

bwa_build_parameters = params.Check_Build_BWAMEM2.bwa_build_parameters
basename = genome.baseName
index = "BWAIndex" 


"""
mkdir -p $index && mv $genome $index/. && cd $index
bwa-mem2 index ${bwa_build_parameters} ${genome} 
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
 path "*/${bwa2}" ,optional:true  ,emit:g_49_bwaindex02_g_59 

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



process FastQC {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*.(html|zip)$/) "outputFastQC/$filename"}
input:
 val mate
 tuple val(name), file(reads)

output:
 path '*.{html,zip}'  ,emit:g_63_FastQCout00 
 tuple val(name), file("reads/*")  ,emit:g_63_reads10_g_59 

when:
(params.run_FastQC && (params.run_FastQC == "yes"))

script:
"""
fastqc ${reads} 
mkdir reads
mv ${reads} reads/.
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

process bwa_mem2_align {

input:
 tuple val(name),file(reads)
 val mate
 path ref

output:
 tuple val(name), file("${name}_aligned_reads.bam")  ,emit:g_59_bam_file00_g_35 

container = 'quay.io/kyle92/bwamem2-gatk4:1.0.1'

script:

readGroup = "@RG\\tID:${name}\\tLB:${name}\\tPL:${params.pl}\\tPM:${params.pm}\\tSM:${name}"
bwamem2_align_parameters = params.bwa_mem2_align.bwamem2_align_parameters

"""
indexname=\$(ls ${ref}/*.fa )
ls $ref
bwa-mem2 mem -t ${task.cpus} ${bwamem2_align_parameters} \
	-R '${readGroup}' \
	\${indexname}  \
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

process markDuplicates {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_dedup_metrics.txt$/) "output_dedup_metrics/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_pre_dedup_coverage.tsv$/) "outputPreDedupCoverage/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_coverage.tsv$/) "outputCoverage/$filename"}
input:
 tuple val(name), file(reads)

output:
 tuple val(name), file("${name}_sorted_dedup.bam")  ,emit:g_35_mapped_reads00_g_56 
 path "${name}_dedup_metrics.txt"  ,emit:g_35_txtFile11 
 path "${name}_pre_dedup_coverage.tsv"  ,emit:g_35_outputFileTSV22 
 path "${name}_coverage.tsv"  ,emit:g_35_outputFileTSV33 

container 'quay.io/kyle92/bwamem2-gatk4:1.0.1'

script:
	
"""
# run samtools coverage before marking duplications
samtools coverage -o ${name}_pre_dedup_coverage.tsv ${reads}

mkdir -p tmp/${name}
gatk --java-options '-Djava.io.tmpdir=tmp/${name}' \
 MarkDuplicates \
-I ${reads} \
-M ${name}_dedup_metrics.txt \
-O ${name}_sorted_dedup.bam

# run samtools coverage again
samtools coverage -o ${name}_coverage.tsv ${name}_sorted_dedup.bam

rm -r tmp/${name}
"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 10
    $MEMORY = 40
}
//* platform
//* platform
//* autofill

process HaplotypeCaller {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /(${input_bam}|${name}_raw_variants_${round}.vcf)$/) "outputvcf/$filename"}
input:
 tuple val(name), file(input_bam)
 path ref
 val round

output:
 tuple val(name), val(round), file("${input_bam}"), file("${name}_raw_variants_${round}.vcf")  ,emit:g_56_VCFset00 

container 'quay.io/kyle92/bwamem2-gatk4:1.0.1'

script:
def avail_mem = (task.memory.mega*0.8).intValue()
def avail_threads = (task.cpus*0.8).intValue()

"""
samtools index $input_bam
indexname=\$(ls ${ref}/*.fa )
gatk --java-options "-Xmx${avail_mem}M -XX:+UseG1GC -Dsamjdk.use_async_io=true -Dsamjdk.buffer_size=131072" \\
	HaplotypeCaller \\
    --native-pair-hmm-threads ${avail_threads} \\
	-R \${indexname} \\
	-I $input_bam \\
	-O ${name}_raw_variants_${round}.vcf
"""
}


workflow {


build_gatk4_genome_dictionary(g_48_0_g_55)
g_55_genomeDict01_g_56 = build_gatk4_genome_dictionary.out.g_55_genomeDict01_g_56


Check_Build_BWAMEM2(g_48_0_g_58)
g_58_bwaindex00_g_49 = Check_Build_BWAMEM2.out.g_58_bwaindex00_g_49

g_58_bwaindex00_g_49= g_58_bwaindex00_g_49.ifEmpty(ch_empty_file_1) 


if (!((params.run_BWA && (params.run_BWA == "yes")) || !params.run_BWA)){
g_58_bwaindex00_g_49.set{g_49_bwaindex02_g_59}
} else {

check_BWA_files(g_58_bwaindex00_g_49)
g_49_bwaindex02_g_59 = check_BWA_files.out.g_49_bwaindex02_g_59
}


if (!((params.run_FastQC && (params.run_FastQC == "yes")))){
g_1_1_g_63.set{g_63_reads10_g_59}
g_63_FastQCout00 = Channel.empty()
} else {

FastQC(g_2_0_g_63,g_1_1_g_63)
g_63_FastQCout00 = FastQC.out.g_63_FastQCout00
g_63_reads10_g_59 = FastQC.out.g_63_reads10_g_59
}


bwa_mem2_align(g_63_reads10_g_59,g_2_1_g_59,g_49_bwaindex02_g_59)
g_59_bam_file00_g_35 = bwa_mem2_align.out.g_59_bam_file00_g_35


markDuplicates(g_59_bam_file00_g_35)
g_35_mapped_reads00_g_56 = markDuplicates.out.g_35_mapped_reads00_g_56
g_35_txtFile11 = markDuplicates.out.g_35_txtFile11
g_35_outputFileTSV22 = markDuplicates.out.g_35_outputFileTSV22
g_35_outputFileTSV33 = markDuplicates.out.g_35_outputFileTSV33


HaplotypeCaller(g_35_mapped_reads00_g_56,g_55_genomeDict01_g_56,g_7_2_g_56)
g_56_VCFset00 = HaplotypeCaller.out.g_56_VCFset00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
