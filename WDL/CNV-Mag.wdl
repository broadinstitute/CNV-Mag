version 1.0

struct RuntimeAttributes {
    Int disk_size_gb
    Int cpu
    Int mem_gb
    Int maxRetries
    Int preemptible
}

workflow CNV_Mag {
    input{
        String sampleName
        String dockerImage = "us.gcr.io/tag-public/cnv-mag:v0.6"
        File cramOrBamFile
        File cramOrBamIndexFile
        # Reference FASTA (+ .fai) the sample was aligned to; needed to decode CRAM
        File refFasta
        File refFastaIndex
        String refGenome = "hg38"
        File? cnvBedFile
        Array[String]? cnvIntervals
        File hardFilteredVcfFile
        Boolean skipCnvMag = false
    }

    if (defined(cnvIntervals)) {
        call CreateBedFromIntervals {
            input:
                cnvIntervals = cnvIntervals,
                dockerImage = dockerImage
        }
    }

    File cnvBedFile = select_first([cnvBedFile, CreateBedFromIntervals.output_bed])

    call GetPaddedCnvBed {
        input:
            cnvBedFile = cnvBedFile,
            refGenome = refGenome,
            dockerImage = dockerImage
    }

    call SamtoolsDepth {
        input:
            sampleName = sampleName,
            alignedBam = cramOrBamFile,
            alignedBai = cramOrBamIndexFile,
            refFasta = refFasta,
            refFastaIndex = refFastaIndex,
            target_bed = GetPaddedCnvBed.paddedCnvBed
    }

    if (skipCnvMag == false) {
        call MagDepth {
            input:
                sampleName = sampleName,
                dockerImage = dockerImage,
                mapq20_depth_profile = SamtoolsDepth.mapq20_depth_profile,
                mapq0_depth_profile = SamtoolsDepth.mapq0_depth_profile,
                refGenome = refGenome,
                cnvBedFile = cnvBedFile,
                PaddedcnvBedFile = GetPaddedCnvBed.paddedCnvBed
        }
    }

    call MagSNP {
        input:
            sampleName = sampleName,
            hardFilteredVcfFile = hardFilteredVcfFile,
            cnvBedFile = cnvBedFile,
            dockerImage = dockerImage
    }

    call samplot {
        input:
            sampleName = sampleName,
            refGenome = refGenome,
            cnvBedFile = cnvBedFile,
            subset_case_bam = SamtoolsDepth.subset_case_bam,
            subset_case_bai = SamtoolsDepth.subset_case_bai,
            subset_HG001_bam = SamtoolsDepth.subset_HG001_bam,
            subset_HG001_bai = SamtoolsDepth.subset_HG001_bai,
            subset_HG002_bam = SamtoolsDepth.subset_HG002_bam,
            subset_HG002_bai = SamtoolsDepth.subset_HG002_bai,
            dockerImage = dockerImage
    }

    output {
    File mapq0_depth_profile = SamtoolsDepth.mapq0_depth_profile
    File mapq20_depth_profile = SamtoolsDepth.mapq20_depth_profile
    Array[File]? magDepthPlots = MagDepth.magDepthPlots
    Array[File] magSNPPlots = MagSNP.magSNPPlots
    Array[File] samplotPlots = samplot.samplotPlots
    }
    meta {
        description: "CNV-Mag: A Tool to Visualize CNV Events in WGS Data"
        author: "Yueyao Gao"
        email: "gaoyueya@broadinstitute.org"
        }
}


task CreateBedFromIntervals {
    input {
        Array[String]? cnvIntervals
        String dockerImage
        RuntimeAttributes runtimeAttributes = {"disk_size_gb": 10, "cpu": 1, "mem_gb": 4, "maxRetries": 0, "preemptible": 0}
    }
    command <<<
        # Write the CNV intervals to a file
        cnvIntervals=(~{sep=" " cnvIntervals})
        for interval in "${cnvIntervals[@]}"; do
            echo $interval >> cnv_intervals.txt
        done

        # Create a bed file from the CNV intervals
        eval "$(micromamba shell hook --shell bash)"
        micromamba activate CNV-Mag
        python3 <<CODE

        with open('cnv_intervals.txt', 'r') as f:
                cnvIntervals = [line.strip() for line in f if line.strip()]

        with open('cnv_intervals.bed', 'a') as f:
            for i, interval in enumerate(cnvIntervals):
                chr = interval.split(':')[0]
                start = interval.split(':')[1].split('-')[0]
                end = interval.split(':')[1].split('-')[1]
                # Write without a newline for the last item
                if i == len(cnvIntervals) - 1:
                    f.write(f"{chr}\t{start}\t{end}")
                else:
                    f.write(f"{chr}\t{start}\t{end}\n")
        CODE
    >>>
    runtime {
        docker: dockerImage
        cpu: runtimeAttributes.cpu
        memory: runtimeAttributes.mem_gb + " GB"
        disks: "local-disk " + runtimeAttributes.disk_size_gb + " HDD"
    }
    output {
        File output_bed = "cnv_intervals.bed"
    }
}

task GetPaddedCnvBed {
    input {
        File cnvBedFile
        String refGenome
        String dockerImage
        Int padpct = 2 # Percentage to pad the CNV regions
        RuntimeAttributes runtimeAttributes = {"disk_size_gb": 10, "cpu": 1, "mem_gb": 4, "maxRetries": 0, "preemptible": 0}
    }

    command <<<
        # Enable micromamba and activate the environment with bedtools installed
        eval "$(micromamba shell hook --shell bash)"
        micromamba activate CNV-Mag

        if [[ ~{refGenome} == "hg19" ]]; then
            genomeBoundaryFile="/BaseImage/MagRef/Homo_sapiens_assembly19.genome"
        elif [[ ~{refGenome} == "hg19_nochr" ]]; then
            genomeBoundaryFile="/BaseImage/MagRef/Homo_sapiens_assembly19_nochr.genome"
        elif [[ ~{refGenome} == "hg38" ]]; then
            genomeBoundaryFile="/BaseImage/MagRef/Homo_sapiens_assembly38.genome"
        else
            echo "Reference genome $refGenome not supported"
            exit 1
        fi

        # Create a padded CNV bed file
        # Extend the CNV regions by 200% of the interval size on each side
        bedtools slop -i ~{cnvBedFile} -g ${genomeBoundaryFile} -b ~{padpct} -pct > padded_cnv.bed
    >>>
    runtime {
        docker: dockerImage
        cpu: runtimeAttributes.cpu
        memory: runtimeAttributes.mem_gb + " GB"
        disks: "local-disk " + runtimeAttributes.disk_size_gb + " HDD"
    }
    output {
        File paddedCnvBed = "padded_cnv.bed"
    }
}

task SamtoolsDepth {
        input {
            String sampleName
            File alignedBam
            File alignedBai
            File refFasta
            File refFastaIndex # .fai, localized next to refFasta
            File target_bed
            File HG001Bam = "gs://fc-a76d0374-93e7-4c1a-8302-2a88079b480d/DRAGEN_4.3.6_CNV_Mag_resource/HG001.bam"
            File HG001Bai = "gs://fc-a76d0374-93e7-4c1a-8302-2a88079b480d/DRAGEN_4.3.6_CNV_Mag_resource/HG001.bai"
            File HG002Bam = "gs://fc-a76d0374-93e7-4c1a-8302-2a88079b480d/DRAGEN_4.3.6_CNV_Mag_resource/HG002.bam"
            File HG002Bai = "gs://fc-a76d0374-93e7-4c1a-8302-2a88079b480d/DRAGEN_4.3.6_CNV_Mag_resource/HG002.bai"
            Int minBQ = 20
            Boolean use_ssd = true
            RuntimeAttributes runtimeAttributes = {"disk_size_gb": 500, "cpu": 8, "mem_gb": 64, "maxRetries": 0, "preemptible": 0}
            String samtoolsDocker = "euformatics/samtools:1.20"
    }
    command <<<
        set -euo pipefail

        # Create output directory
        mkdir output

        # Move the bai file to the same directory as the bam file
        # As TDR delivers the index file to a different path
        BAMDIR=$(dirname ~{alignedBam})
        if [[ "$(dirname ~{alignedBai})" != "${BAMDIR}" ]]; then
            mv ~{alignedBai} ${BAMDIR}
        fi

        for bam in case:~{alignedBam} HG001:~{HG001Bam} HG002:~{HG002Bam}; do
            sample=${bam%%:*}
            path=${bam#*:}
            samtools view -@ ~{runtimeAttributes.cpu} -h -b -T ~{refFasta} --region-file ~{target_bed} ${path} -o ${sample}_aligned_region.bam
            samtools index -@ ~{runtimeAttributes.cpu} ${sample}_aligned_region.bam
        done


        # Run samtools depth to get MAPQ20 depth & MAPQ0 depth
        # Counting fragments instead of reads using -s option
        for mq in 0 20; do
            samtools depth \
            -@ ~{runtimeAttributes.cpu} \
            -b ~{target_bed} \
            --min-BQ ~{minBQ} \
            --min-MQ ${mq} \
            -s \
            case_aligned_region.bam \
            HG001_aligned_region.bam \
            HG002_aligned_region.bam \
            -o output/~{sampleName}_MAPQ${mq}_samtools.depth;
        done

    >>>
    output {
        File mapq0_depth_profile = "output/~{sampleName}_MAPQ0_samtools.depth"
        File mapq20_depth_profile = "output/~{sampleName}_MAPQ20_samtools.depth"
        File subset_case_bam = "case_aligned_region.bam"
        File subset_case_bai = "case_aligned_region.bam.bai"
        File subset_HG001_bam = "HG001_aligned_region.bam"
        File subset_HG001_bai = "HG001_aligned_region.bam.bai"
        File subset_HG002_bam = "HG002_aligned_region.bam"
        File subset_HG002_bai = "HG002_aligned_region.bam.bai"
    }
    runtime {
        memory: runtimeAttributes.mem_gb * 1000 + " MB"
        cpu: runtimeAttributes.cpu
        docker: samtoolsDocker
        disks: "local-disk " + runtimeAttributes.disk_size_gb + if use_ssd then " SSD" else " HDD"
        preemptible: runtimeAttributes.preemptible
        maxRetries: runtimeAttributes.maxRetries
    }
}

task MagDepth{
    input {
            String sampleName
            String dockerImage
            File mapq0_depth_profile
            File mapq20_depth_profile
            File cnvBedFile
            File PaddedcnvBedFile
            String refGenome
            Boolean use_ssd = true
            RuntimeAttributes runtimeAttributes = {"disk_size_gb": 500, "cpu": 8, "mem_gb": 64, "maxRetries": 0, "preemptible": 0}
        }
        command <<<
            set -e
            mkdir output
            eval "$(micromamba shell hook --shell bash)"
            # Run the MagDepth script
            micromamba run -n CNV-Mag \
            python3 /BaseImage/CNV-Mag/MagDepth.py \
            --maq20 ~{mapq20_depth_profile} \
            --maq0 ~{mapq0_depth_profile} \
            --bed ~{cnvBedFile} \
            --padded_bed ~{PaddedcnvBedFile} \
            --ref_genome ~{refGenome} \
            -o output

        >>>
        output {
            Array[File] magDepthPlots = glob("output/*png")
        }
        runtime {
            memory: runtimeAttributes.mem_gb + " GB"
            cpu: runtimeAttributes.cpu
            docker: dockerImage
            disks: "local-disk " + runtimeAttributes.disk_size_gb + if use_ssd then " SSD" else " HDD"
            preemptible: runtimeAttributes.preemptible
            maxRetries: runtimeAttributes.maxRetries
        }
}

task MagSNP{
    input {
        String sampleName
        String dockerImage
        File hardFilteredVcfFile
        File HG001FilteredVcfFile = "gs://fc-a76d0374-93e7-4c1a-8302-2a88079b480d/DRAGEN_4.3.6_NIST_default/NA12878_HG001_1000ng_3_NVX/NA12878_HG001_1000ng_3_NVX.hard-filtered.vcf.gz"
        File HG002FilteredVcfFile = "gs://fc-a76d0374-93e7-4c1a-8302-2a88079b480d/DRAGEN_4.3.6_NIST_default/NA24385_HG002_1_NVX/NA24385_HG002_1_NVX.hard-filtered.vcf.gz"
        File cnvBedFile
        RuntimeAttributes runtimeAttributes = {"disk_size_gb": 500, "cpu": 8, "mem_gb": 64, "maxRetries": 0, "preemptible": 0}
        String args = "--pass_only" # Pass "--pass_only" to include only PASS SNPs; pass "" to include all SNPs
        Boolean use_ssd = true
    }
    command <<<
        set -e
        eval "$(micromamba shell hook --shell bash)"
        micromamba activate CNV-Mag
        mkdir output
        mkdir input

        cp ~{hardFilteredVcfFile} input/
        cp ~{HG001FilteredVcfFile} input/
        cp ~{HG002FilteredVcfFile} input/
        
        echo "Input VCF files copied to local directory:"

        bcftools index -t input/$(basename ~{hardFilteredVcfFile})
        bcftools index -t input/$(basename ~{HG001FilteredVcfFile})
        bcftools index -t input/$(basename ~{HG002FilteredVcfFile})
        echo "VCF files indexed."

        # Debugging: Print the command that will be executed
        echo "PASS only option set to: ~{args}"
        echo "python3 /BaseImage/CNV-Mag/MagSNP.py -v1 input/$(basename ~{hardFilteredVcfFile}) -v2 input/$(basename ~{HG001FilteredVcfFile}) -v3 input/$(basename ~{HG002FilteredVcfFile}) -b ~{cnvBedFile} -n1 ~{sampleName} -n2 HG001 -n3 HG002 ~{args} -o output"

        # Run the coverage profile visualization script
        micromamba run -n CNV-Mag \
        python3 /BaseImage/CNV-Mag/MagSNP.py \
        -v1 input/$(basename ~{hardFilteredVcfFile}) \
        -v2 input/$(basename ~{HG001FilteredVcfFile}) \
        -v3 input/$(basename ~{HG002FilteredVcfFile}) \
        -b ~{cnvBedFile} \
        -n1 ~{sampleName} \
        -n2 HG001 \
        -n3 HG002  \
        -o output \
        ~{args}

    >>>
    output {
        Array[File] magSNPPlots = glob("output/*png")
    }
    runtime {
        memory: runtimeAttributes.mem_gb + " GB"
        cpu: runtimeAttributes.cpu
        docker: dockerImage
        disks: "local-disk " + runtimeAttributes.disk_size_gb + if use_ssd then " SSD" else " HDD"
        preemptible: runtimeAttributes.preemptible
        maxRetries: runtimeAttributes.maxRetries
    }
}


task samplot{
    input {
        String sampleName
        String refGenome
        File cnvBedFile
        File subset_case_bam
        File subset_case_bai
        File subset_HG001_bam
        File subset_HG001_bai
        File subset_HG002_bam
        File subset_HG002_bai
        String dockerImage
        RuntimeAttributes runtimeAttributes = {"disk_size_gb": 500, "cpu": 4, "mem_gb": 32, "maxRetries": 0, "preemptible": 0}
        Boolean use_ssd = true
        Int MaxCoverage = 100
        String additional_options = "--coverage_only"
    }
    command <<<
        eval "$(micromamba shell hook --shell bash)"
        micromamba activate CNV-Mag

        mkdir output

        if [[ ~{refGenome} == "hg19" ]]; then
            ANNO="/BaseImage/MagRef/DRAGEN.GRCh37.cnv.excluded_intervals.bed.gz"
        elif [[ ~{refGenome} == "hg19_nochr" ]]; then
            ANNO="/BaseImage/MagRef/GRCh37_nonunique_l250_m0_e0.bed.gz"
        elif [[ ~{refGenome} == "hg38" ]]; then
            ANNO="/BaseImage/MagRef/DRAGEN.GRCh38.cnv.excluded_intervals.bed.gz"
        else
            echo "Annotation for reference genome $refGenome not supported"
        fi

        # Note: This is not the best practice. However, while IFS for some reasons doesn't work in the WDL
        # I wasn't able to replicate this issue in the docker container locally.

        IFS=$'\n'
        for line in $(cat ~{cnvBedFile}); do
            chrom=$(echo $line | cut -f1)
            start=$(echo $line | cut -f2)
            end=$(echo $line | cut -f3)
            echo "Processing CNV interval: ${chrom}:${start}-${end}"
            samplot plot \
                -n ~{sampleName} HG001 HG002 \
                -b ~{subset_case_bam} ~{subset_HG001_bam} ~{subset_HG002_bam} \
                -o output/~{sampleName}_${chrom}_${start}_${end}.png \
                -c ${chrom} \
                -s ${start} \
                -e ${end} \
                -t Event_of_Interest \
                --include_mqual 0 \
                --separate_mqual 1 \
                -A ${ANNO} \
                --hide_annotation_labels \
                --zoom 10000000 \
                --max_coverage ~{MaxCoverage} \
                ~{additional_options}
        done

    >>>
    output {
        Array[File] samplotPlots = glob("output/*png")
    }
    runtime {
        memory: runtimeAttributes.mem_gb + " GB"
        cpu: runtimeAttributes.cpu
        docker: dockerImage
        disks: "local-disk " + runtimeAttributes.disk_size_gb + if use_ssd then " SSD" else " HDD"
        preemptible: runtimeAttributes.preemptible
        maxRetries: runtimeAttributes.maxRetries
    }
}




