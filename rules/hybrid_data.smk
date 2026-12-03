include: "common.smk"

import os
data_dir = config["outdir"]
current_directory = os.getcwd()
db_dir = config["path_to_db_dir"]
tools_dir = config["path_to_tools_dir"]

rule FastQC_pretrim:
    input:  
        r1=get_r1,
        r2=get_r2,

    output:
        directory(os.path.join(data_dir, "{sample}/00_fastqc_pretrim")),
    params:
        options=config["parameters"]["fastqc"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/fastqc_pretrim.log"),
    threads:
        config["parameters"]["fastqc"]["threads"]
    shell:
        """
        set -euo pipefail
        mkdir -p {output}
        fastqc -o {output} --noextract -f fastq {input.r1} {input.r2} {params.options} -t {threads} &> {log}
        """

rule Trimmomatic:
    input:
        valid_taxa=os.path.join(data_dir, "{sample}/logs/{sample}_validate_taxa.done"),
        r1 = get_r1,
        r2 = get_r2
    output:
        fwd_paired   = os.path.join(data_dir, "{sample}", "01_trimmed_reads", "forward_paired.fastq.gz"),
        fwd_unpaired = os.path.join(data_dir, "{sample}", "01_trimmed_reads", "forward_unpaired.fastq.gz"),
        rev_paired   = os.path.join(data_dir, "{sample}", "01_trimmed_reads", "reverse_paired.fastq.gz"),
        rev_unpaired = os.path.join(data_dir, "{sample}", "01_trimmed_reads", "reverse_unpaired.fastq.gz")
    threads: config["parameters"]["Trimmomatic"]["threads"]
    resources:
        mem_mb = config["parameters"]["Trimmomatic"]["mem_mb"]
    params:
        extra = config["parameters"]["Trimmomatic"]["options"],
        xmx   = "-Xmx" + config["parameters"]["Trimmomatic"]["memory"]
    log:
        os.path.join(data_dir, "{sample}", "logs", "trimmomatic.log"),
    conda:
        "../envs/trimmomatic.yaml"
    shell:
        r"""
        set -euo pipefail
        echo ">>> Running Trimmomatic with {params.xmx}" > {log}
        echo ">>> Active conda env: $CONDA_PREFIX" >> {log}
        JAR=$(find $CONDA_PREFIX/share -name "trimmomatic.jar" | head -n1)
        if [ ! -s "$JAR" ]; then
            echo "ERROR: Could not find Trimmomatic jar in $CONDA_PREFIX/share" >> {log}
            exit 1
        fi
        java {params.xmx} -jar $JAR PE \
            -threads {threads} -phred33 \
            {input.r1} {input.r2} \
            {output.fwd_paired} {output.fwd_unpaired} \
            {output.rev_paired} {output.rev_unpaired} \
            {params.extra} \
            &>> {log}
        """ 

rule FastQC_posttrim:
    input:  
        r1=os.path.join(data_dir, "{sample}/01_trimmed_reads/forward_paired.fastq.gz"),
        r2=os.path.join(data_dir, "{sample}/01_trimmed_reads/reverse_paired.fastq.gz"),
    output:
        directory(os.path.join(data_dir, "{sample}/00_fastqc_posttrim")),
    params:
        options=config["parameters"]["fastqc"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/fastqc.log"),
    threads:        
        config["parameters"]["fastqc"]["threads"]
    shell:
        """
        set -euo pipefail
        mkdir -p {output}
        fastqc -o {output} --noextract -f fastq {input.r1} {input.r2} {params.options} -t {threads} &> {log}
        """

rule Chopper:
    input:
        raw_reads=lambda wildcards: config["samples"][wildcards.sample]["L1"],
    output:
        filtered=os.path.join(data_dir, "{sample}/01_chopper/filtered.fastq"),
    params:
        quality=config["parameters"]["Chopper"]["quality"],
        min_length=config["parameters"]["Chopper"]["min_length"],
        outdir=lambda wc, output: os.path.dirname(output.filtered),
    log:
        os.path.join(data_dir,"{sample}/logs/chopper.log"),
    threads:
        config["parameters"]["Chopper"]["threads"],
    conda:
        "../envs/chopper.yaml"
    shell:
        """
        set -euo pipefail
        chopper -t {threads} --quality {params.quality} --minlength {params.min_length} -i {input.raw_reads} > {output} 2> {log}
        """

rule Referencereformat:
    input:
        reference=get_ref,
    output:
        os.path.join(data_dir,"{sample}/01_trimmed_reads/modified_reference.fasta"),
    params:
        temp_fasta=os.path.join(data_dir,"{sample}/01_trimmed_reads/temp_reference.fasta"),
    log:
        os.path.join(data_dir,"{sample}/logs/reference_reformat.log")
    shell:
        """
        (
        set -euo pipefail
        sed  's/|/_/g' {input.reference} > {params.temp_fasta}
        count=0

        
        
            while IFS= read -r line
            do
                if [[ $line == ">"* ]]; then
                    count=$((count + 1))
                    echo "> contig_$count" >> {output}
                else
                    echo "$line" >> {output}
                fi
            done < {params.temp_fasta}
        ) 2> {log}
        """

rule Flye:
    input:
        filtered_reads= os.path.join(data_dir, "{sample}/01_chopper/filtered.fastq"),
    output:
        assembly=os.path.join(data_dir, "{sample}/02_flye/assembly.fasta"),
    params:
        outdir=lambda  wc, output: os.path.dirname(output.assembly),
        sequencing_type= config["parameters"]["Flye"]["sequencing_type"], # type: ignore
        options=config["parameters"]["Flye"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/flye.log"),
    threads:
        config["parameters"]["Flye"]["threads"],
    conda:
        "../envs/flye.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir}
        flye {params.sequencing_type} {input.filtered_reads} --out-dir {params.outdir} {params.options} -t {threads} --scaffold 2> {log}
        """

rule BWA_Samtools:
    input:
        r1=os.path.join(data_dir, "{sample}/01_trimmed_reads/forward_paired.fastq.gz"),
        r2=os.path.join(data_dir, "{sample}/01_trimmed_reads/reverse_paired.fastq.gz"),
        flye_assembly=os.path.join(data_dir, "{sample}/02_flye/assembly.fasta"),
    output:
        bwa_bam=os.path.join(data_dir, "{sample}/03_bwa/{sample}.bam")
    params:
        outdir=lambda wc, output: os.path.dirname(output.bwa_bam),
    log:
       index=os.path.join(data_dir,"{sample}/logs/bwa_index.log"),
       mem=os.path.join(data_dir,"{sample}/logs/bwa_mem.log"),
       samtools=os.path.join(data_dir,"{sample}/logs/bwa_samtools.log"),
    threads:
        config["parameters"]["BWA"]["threads"],
    shell:
       """
        set -euo pipefail
        bwa index {input.flye_assembly} &> {log.index}
        bwa mem -t {threads} {input.flye_assembly} {input.r1} {input.r2}| samtools view -@ {threads} -b - | samtools sort -@ {threads} -o {output.bwa_bam} - &> {log.mem}
        samtools index {output.bwa_bam} &> {log.samtools}
        """

rule Pilon:
    input:
        bwa_bam=os.path.join(data_dir, "{sample}/03_bwa/{sample}.bam"),
        flye_assembly=os.path.join(data_dir, "{sample}/02_flye/assembly.fasta"),
        qc_quast  =os.path.join(data_dir, "{sample}/logs/qc_quast_post_assembly.done"),
        qc_checkm =os.path.join(data_dir, "{sample}/logs/qc_checkm_post_assembly.done"),
        qc_fastani=os.path.join(data_dir, "{sample}/logs/qc_fastani_post_assembly.done"),
    output:
        directory(os.path.join(data_dir, "{sample}/04_pilon")),
        assembly=os.path.join(data_dir, "{sample}/04_pilon/{sample}.fasta"),
        final=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
        mobile_fasta=os.path.join(data_dir, "{sample}/13_mobileog/{sample}_final.fasta"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.assembly),
        name="{sample}",
        memory=lambda wildcards:config["parameters"]["Pilon"]["memory"],
        temp_fasta=os.path.join(data_dir, "{sample}/04_pilon/temp.fasta"),
        options=lambda wildcards:config["parameters"]["Pilon"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/pilon.log"),
    threads:
        config["parameters"]["Pilon"]["threads"],
    resources:
        mem_mb = config["parameters"]["Pilon"]["mem_mb"]
    shell:
        """
        set -euo pipefail
        pilon --threads {threads} --genome {input.flye_assembly} --frags {input.bwa_bam} --outdir {params.outdir} --output {params.name} -Xmx{params.memory} &> {log}
        grep -q "^>" {output.assembly} || (echo "Invalid FASTA" >> {log} && exit 1)
        sed 's/|/_/g' {output.assembly} > {output.final}
        count=0
        
        while IFS= read -r line
        do
            if [[ $line == ">"* ]]; then
                count=$((count + 1))
                echo ">contig_$count" >> {params.temp_fasta}
            else
                echo "$line" >> {params.temp_fasta}
            fi
        done < {output.final}
        rm {output.final}
        mv {params.temp_fasta} {output.final}
        cp {output.final} {output.mobile_fasta}
        """

rule validate_taxa:
    input:
        tsv_file=os.path.join(current_directory, "scripts/valid_taxa.tsv")
    output:
        touch(os.path.join(data_dir, "{sample}/logs/{sample}_validate_taxa.done"))
    params:
        genus=get_genus,
        species=get_species,
    log:
        os.path.join(data_dir,"{sample}/logs/validate_taxa.log"),
    shell:
        """
        set -euo pipefail
        if grep -Fxq "{params.genus}\t{params.species}" {input.tsv_file}; then
            echo "✅ Valid genus/species: {params.genus} {params.species}";
            touch {output};
        else
            echo "❌ ERROR: Invalid genus/species '{params.genus} {params.species}' not found. May be a spelling error!" >&2;
            exit 1;
        fi
        echo "Checked {params.genus} {params.species} against valid taxa list." > {log}
        """         

rule CheckM_post_assembly:
    input:
        assembly=os.path.join(data_dir, "{sample}/02_flye/assembly.fasta"),
    	flag=os.path.join(current_directory, "flags/checkm2.done")
    output:
        summary=os.path.join(data_dir,"{sample}/05_checkm/post_assembly/quality_report.tsv"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.summary),
        options=config["parameters"]["checkm"]["options"],
        checkm2_db_dir=os.path.join(db_dir,"ganga_databases/checkm2"),
        current_directory=lambda wc: current_directory
    log:
        os.path.join(data_dir,"{sample}/logs/checkm_post_assembly.log"),
    threads:
        config["parameters"]["checkm"]["threads"],
    conda:
        "../envs/checkm2.yaml"
    shell:
        """
        set -euo pipefail
        cd {params.checkm2_db_dir}
        bin/checkm2 predict --threads {threads} --input {input.assembly} -x .fasta --output-directory {params.outdir} --database_path CheckM2_database/uniref100.KO.1.dmnd {params.options} &> {log}
        cd {current_directory}
        """

rule CheckM_post_polish:
    input:
        assembly=os.path.join(data_dir, "{sample}/04_pilon"),
    	flag=os.path.join(current_directory, "flags/checkm2.done")
    output:
        summary=os.path.join(data_dir,"{sample}/05_checkm/post_polish/quality_report.tsv"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.summary),
        options=config["parameters"]["checkm"]["options"],
        checkm2_db_dir=os.path.join(db_dir,"ganga_databases/checkm2"),
        current_directory=lambda wc: current_directory
    log:
        os.path.join(data_dir,"{sample}/logs/checkm_post_polish.log"),
    threads:
        config["parameters"]["checkm"]["threads"],
    conda:
        "../envs/checkm2.yaml"
    shell:
        """
        set -euo pipefail
        cd {params.checkm2_db_dir}
        bin/checkm2 predict --threads {threads} --input {input.assembly} -x .fasta --output-directory {params.outdir} --database_path CheckM2_database/uniref100.KO.1.dmnd {params.options} &> {log}
        cd {params.current_directory}
        """

rule Quast_post_assembly:
    input:
        assembly=os.path.join(data_dir, "{sample}/02_flye/assembly.fasta"),
        reference=get_ref,
    output:
        tsv=os.path.join(data_dir, "{sample}/05_quast/post_assembly/report.tsv"),
        html=os.path.join(data_dir, "{sample}/05_quast/post_assembly/report.html"),
        log=os.path.join(data_dir, "{sample}/05_quast/post_assembly/quast.log"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.tsv),
        options=config["parameters"]["quast"]["options"],
    log:
        os.path.join(data_dir, "{sample}/logs/quast_post_assembly.log"),
    threads:
        config["parameters"]["quast"]["threads"],
    shell:
        """
        set -euo pipefail
        quast.py -o {params.outdir} -r {input.reference} --circos {input.assembly} --threads {threads} > {log} 2>&1
        """

rule Quast_post_polish:
    input:
        assembly=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
        reference=get_ref,
    output:
        tsv=os.path.join(data_dir, "{sample}/05_quast/post_polish/report.tsv"),
        html=os.path.join(data_dir, "{sample}/05_quast/post_polish/report.html"),
        log=os.path.join(data_dir, "{sample}/05_quast/post_polish/quast.log")
    params:
        outdir=lambda wc, output: os.path.dirname(output.tsv),
        options=config["parameters"]["quast"]["options"],
    log:
        os.path.join(data_dir, "{sample}/logs/quast_post_polish.log")
    threads:
        config["parameters"]["quast"]["threads"],
    shell:
        """
        set -euo pipefail
        quast.py -o {params.outdir} -r {input.reference} --circos {input.assembly} --threads {threads} 
        """

rule FastANI_post_assembly:
    input:
        assembly=os.path.join(data_dir, "{sample}/02_flye/assembly.fasta"),
        reference=get_ref
    output:
        txt=os.path.join(data_dir,"{sample}/06_fastANI/06_fastANI_post_assembly.txt"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.txt),
        options=config["parameters"]["fastANI"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/fastani_post_assembly.log"),
    threads:
        config["parameters"]["fastANI"]["threads"],
    conda:
        "../envs/fastani.yaml"
    shell:
        """
        set -euo pipefail
        if [ ! -d {params.outdir} ]; then
            mkdir -p {params.outdir}
        fi
        
        fastANI -q {input.assembly} -r {input.reference} -o {output} {params.options} -t {threads} &> {log}
        
        """

rule FastANI_post_polish:
    input:
        assembly=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
        reference=get_ref
    output:
        txt=os.path.join(data_dir,"{sample}/06_fastANI/06_fastANI_post_polish.txt"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.txt),
        options=config["parameters"]["fastANI"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/fastani_post_polish.log"),
    threads:
        config["parameters"]["fastANI"]["threads"],
    conda:
        "../envs/fastani.yaml"
    shell:
        """
        set -euo pipefail
        if [ ! -d {params.outdir} ]; then
            mkdir -p {params.outdir}
        fi
        
        fastANI -q {input.assembly} -r {input.reference} -o {output} {params.options} -t {threads} &> {log}
        """

rule Bakta:
    input:
        pilon_assembly=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
        flag=os.path.join(current_directory, "flags/bakta_db.done"),
        qc_quast  =os.path.join(data_dir, "{sample}/logs/qc_quast_post_polish.done"),
        qc_checkm =os.path.join(data_dir, "{sample}/logs/qc_checkm_post_polish.done"),
        qc_fastani=os.path.join(data_dir, "{sample}/logs/qc_fastani_post_polish.done"),
        qc_pocp   =os.path.join(data_dir, "{sample}/logs/qc_pocp.done"),
        qc_ezaai  =os.path.join(data_dir, "{sample}/logs/qc_ezaai.done"),
    output:
        faa=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.faa"),
        ffn=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.ffn"),
        fna=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.fna"),
        gbff=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.gbff"),
        gff3=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.gff3"),
        #png=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.png"),
        #svg=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.svg"),
        tsv=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.tsv"),
        txt=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.txt"),
    params:
        prefix="{sample}_bakta",
        genus=get_genus,
        species=get_species,
        outdir=lambda wc, output: os.path.dirname(output.faa),
        db_path=os.path.join(db_dir,"ganga_databases","bakta_db/db"),
        options=config["parameters"]["Bakta"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/bakta.log"),
    threads:
        config["parameters"]["Bakta"]["threads"],
    conda:
        "../envs/bakta.yaml"
    shell:
        """
        set -euo pipefail
        bakta {input.pilon_assembly} --db {params.db_path} --prefix {params.prefix} --genus {params.genus} --species {params.species} --output {params.outdir} {params.options} -t {threads} &> {log}

        """

rule Barrnap:
    input:
        os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
    output:
        os.path.join(data_dir, "{sample}/10_barrnap/{sample}_rrna.fa"),
    params:
        options=config["parameters"]["Barrnap"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/barrnap.log"),
    threads:
        config["parameters"]["Barrnap"]["threads"],
    shell:
        """
        set -euo pipefail
        barrnap -o {output} <{input} {params.options} --threads {threads} &> {log}
        """


rule RGI:
    input:
        pilon_assembly=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
        flag=os.path.join(current_directory, "flags/rgi.done")
    output:
        txt=os.path.join(data_dir, "{sample}/11_rgi/{sample}_rgi.txt"),
        json=os.path.join(data_dir, "{sample}/11_rgi/{sample}_rgi.json"),
        tsv=os.path.join(data_dir, "{sample}/11_rgi/{sample}_rgi.tsv"),
    params:
        prefix=os.path.join(data_dir, "{sample}/11_rgi/{sample}_rgi"),
        options=config["parameters"]["RGI"]["options"],
        tools_dir=os.path.join(tools_dir, "ganga_tools"),
        cd=lambda wc: current_directory,
    log:
        os.path.join(data_dir,"{sample}/logs/rgi.log"),
    threads:
        config["parameters"]["RGI"]["threads"],
    conda:
        "../envs/probiopred.yaml"
    shell:
        """
        set -euo pipefail
	    cd {params.tools_dir}
        rgi main -i {input.pilon_assembly} -o {params.prefix} {params.options} -n {threads} &> {log}
        sed 's/\t\t/\tn\/a\t/g' {output.txt} > {output.tsv}
       
        sed -i 's/#/;/g' {output.tsv}
	    cd {params.cd}
        """
    
rule Phigaro:
    input:
        assembly=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
        flag=os.path.join(current_directory, "flags/phigaro.done"),
    output:
        touch(
            os.path.join(data_dir, "{sample}/12_phigaro/rule.done")
        ),
        tsv=os.path.join(data_dir, "{sample}/12_phigaro/{sample}_final.phigaro.tsv")
    conda:
        "../envs/phigaro.yaml"
    params:
        outdir=lambda wc, output: os.path.dirname(output.tsv),
        options=lambda wildcards:config["parameters"]["Phigaro"]["options"],
        config=os.path.join(db_dir,"ganga_databases/phigaro/config.yml"),
        phigaro_db=os.path.join(db_dir,"ganga_databases/phigaro"),
        current_directory=lambda wc: current_directory
    log:
        os.path.join(data_dir,"{sample}/logs/phigaro.log")
    threads:
        config["parameters"]["Phigaro"]["threads"],
    shell:
        """     
        set -euo pipefail
        cd {params.phigaro_db}
        phigaro -o {params.outdir} -c {params.config} -f {input.assembly} {params.options} -e tsv html --not-open -t {threads} &> {log}
        cd {params.current_directory}
	    """

rule EzAAI:
    input:
        pilon_assembly=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
        reference=os.path.join(data_dir,"{sample}/01_trimmed_reads/modified_reference.fasta"),
    output:
        tsv=os.path.join(data_dir, "{sample}/07_ezaai/{sample}_aai.tsv"),

    params:
        directory=directory(os.path.join(data_dir, "{sample}/07_ezaai/")),
        temp_directory=directory(os.path.join(data_dir,"{sample}/07_ezaai/tmp/")),
        sample_name="{sample}" ,
        output_file_name=lambda wc, output: os.path.splitext(output.tsv)[0],
    log:
        sample=os.path.join(data_dir,"{sample}/logs/ezaai_sample_extract.log"),
        ref=os.path.join(data_dir,"{sample}/logs/ezaai_ref_extract.log"),
        calculate=os.path.join(data_dir,"{sample}/logs/ezaai_calculate.log"),
    conda:
        "../envs/phigaro.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {params.temp_directory}
        
        ezaai extract -i {input.pilon_assembly} -o {params.temp_directory}{params.sample_name}_ezaai.db &> {log.sample}
        ezaai extract -i {input.reference} -o {params.temp_directory}ref_ezaai.db &> {log.ref}
        ezaai calculate -i {params.temp_directory}/{params.sample_name}_ezaai.db -j {params.temp_directory}/ref_ezaai.db -o {params.output_file_name} &> {log.calculate}
        mv {params.output_file_name} {output}
        rm -r {params.temp_directory}
        """


rule mobileOG_db:
    input:
        flag=os.path.join(current_directory, "flags/mobileogdb.done"),
        assembly=os.path.join(data_dir, "{sample}/13_mobileog/{sample}_final.fasta"),
    output:
        alignment_out_csv=os.path.join(data_dir,"{sample}/13_mobileog/{sample}_final.fasta.mobileOG.Alignment.Out.csv"),
        summary_csv=os.path.join(data_dir,"{sample}/13_mobileog/{sample}_final.fasta.summary.csv"),
        tsv=os.path.join(data_dir,"{sample}/13_mobileog/{sample}_final.fasta.tsv"),
    params:
        options=config["parameters"]["mobileog"]["options"],
        mobileog_dmnd=os.path.join(tools_dir,"ganga_tools/mobileOg/mobileOG-db-main/mobileog_db.dmnd"),
        mobileog_csv=os.path.join(tools_dir,"ganga_tools/mobileOg/mobileOG-db-main/mobileog_db.csv"),
        shellscript=os.path.join(tools_dir,"ganga_tools/mobileOg/mobileOG-db-main/mobileOG-pl/mobileOGs-pl-kyanite.sh"),
        outdir=lambda wc, output: os.path.dirname(output.tsv),
        cd=lambda wc: current_directory,
        tools_dir=lambda wc: tools_dir,
    conda:
        "../envs/mobileOg.yaml"
    log:
        os.path.join(data_dir,"{sample}/logs/mobileog.log")
    shell:
        """
        set -euo pipefail
        if [ ! -d "{params.outdir}" ]; then 
        mkdir {params.outdir}
        fi
        cd {params.tools_dir}/ganga_tools
        cd mobileOg/mobileOG-db-main/mobileOG-pl
        bash {params.shellscript} -i {input.assembly} -d {params.mobileog_dmnd} -m {params.mobileog_csv} {params.options} &> {log}
        cd {params.cd}
        """


rule pocp:
    input:
        genomes=os.path.join(data_dir,"{sample}/01_trimmed_reads/modified_reference.fasta"),
        #genomes=lambda wildcards:config["samples"][wildcards.sample]["reference_fasta"],
        genome=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
    output:
        tsv=os.path.join(data_dir, "{sample}/07_pocp/pocp-matrix.tsv"),
    resources:
        pocp=1
    params:
        pipeline="hoelzer/pocp",
        revision="2.3.0",
        profile=["local", "conda"],
        output=lambda wc, output: os.path.dirname(output.tsv),
        cd=lambda wc: current_directory,
        tools_dir=lambda wc: tools_dir,
    log:
        os.path.join(data_dir,"{sample}/logs/pocp.log")
    conda:
        "../envs/pocp.yaml"
    shell:
        """
        set -euo pipefail
        cd {params.tools_dir}/ganga_tools/pocp
        nextflow run hoelzer/pocp -r 2.3.0 --genomes {input.genomes} --genome {input.genome} -profile local,conda --output {params.output} 2> {log}
        cd {params.cd}
        """
       

rule GenoVI:
    input:
        bakta=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.gbff"),
        pilon=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
    output:
        done=touch(
        os.path.join(data_dir, "{sample}/17_genovi/rule.done")
        ),
        png=os.path.join(data_dir, "{sample}/17_genovi/genovi.png"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.png),
        COGs=config["parameters"]["genovi"]["COGs"],
        options=config["parameters"]["genovi"]["options"],
        sample_name = lambda wildcards: wildcards.sample
    log:
        os.path.join(data_dir,"{sample}/logs/genovi.log"),
    threads:
        30
    conda:
        "../envs/genovi.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir}
        cd {params.outdir}
        contig_count=$(grep -c '^>' {input.pilon})
        if [ "$contig_count" -le 250 ]; then
        genovi -i {input.bakta} -o genovi -s draft --title {params.sample_name} --cogs {params.COGs} {params.options} &> {log}
        mv genovi/* {params.outdir}
        else
        touch {output} 
        echo "Skipping GenoVI for {params.sample_name} due to too many contigs ($contig_count)." &> {log} 
        fi
        """



rule mlst_folder:
    input:

    output:
        touch(temp(os.path.join(data_dir, "{sample}/14_mlst/directory.made")))
    params:
        os.path.join(data_dir, "{sample}/14_mlst/"),
    log:
        os.path.join(data_dir,"{sample}/logs/mlst_folder.log"),
    threads:
        1
    shell:
        """
        set -euo pipefail
        if [ ! -d {params} ]; then    
            mkdir -p {params}
        fi
        """



rule mlst:
    input:
        assembly=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
        flag=os.path.join(data_dir, "{sample}/14_mlst/directory.made"),
    output:
        mlst=os.path.join(data_dir, "{sample}/14_mlst/{sample}_mlst.csv"),
    params:
        extra="--minscore 90"
    log:
        os.path.join(data_dir,"{sample}/logs/{sample}_mlst.log"),
    conda:
        "../envs/mlst.yaml"
    shell:
        """
        set -euo pipefail
        mlst {params.extra} {input.assembly} > {output}
        """


rule Macsyfinder:
    input:
        faa=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.faa"),
        flag=os.path.join(current_directory, "flags/macsyfinder.done"),  
    output:
        best_cripsr=os.path.join(data_dir,"{sample}/15_macsyfinder/crispr/best_solution.tsv"),
        summary_crispr=os.path.join(data_dir,"{sample}/15_macsyfinder/crispr/best_solution_summary.tsv"),
        best_sec_sys=os.path.join(data_dir,"{sample}/15_macsyfinder/secretion_systems/best_solution.tsv"),
        summary_sec_sys=os.path.join(data_dir,"{sample}/15_macsyfinder/secretion_systems/best_solution_summary.tsv"),
    params:
        cd=lambda wc: current_directory,
        tools_dir=lambda wc: tools_dir,
        options=lambda wildcards:config["parameters"]["Macsyfinder"]["options"],
        crispr_output_dir=lambda wc, output: os.path.dirname(output.best_cripsr),
        sec_sys_output_dir=lambda wc, output: os.path.dirname(output.best_sec_sys),
    log:
        crispr_log=os.path.join(data_dir,"{sample}/logs/{sample}_macsyfinder_crispr.log"),
        sec_sys_log=os.path.join(data_dir,"{sample}/logs/{sample}_macsyfinder_sec_sys.log"),
    threads:
        config["parameters"]["Macsyfinder"]["threads"],
    conda:
        "../envs/macsyfinder.yaml"
    shell:
        """
        set -euo pipefail
        macsyfinder --db-type ordered_replicon --models-dir {params.tools_dir}/ganga_tools/macsyfinder --models CasFinder all --sequence-db {input.faa} --out-dir {params.crispr_output_dir} -v -w {threads} > {log.crispr_log} 2>&1
        macsyfinder --db-type ordered_replicon --models-dir {params.tools_dir}/ganga_tools/macsyfinder --models TXSScan all --sequence-db {input.faa} --out-dir {params.sec_sys_output_dir} -v -w {threads} > {log.sec_sys_log} 2>&1
        """
        
rule Panvita:
    input:
        flag=os.path.join(current_directory, "flags/panvita.done"),
        annotated_file=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.gbff"),
    output:
        vfdb=directory(os.path.join(data_dir,"{sample}/16_panvita/Results_vfdb")),        
    params:
        outdir_path=lambda wc, output: os.path.dirname(output.vfdb),
        cd=lambda wc: current_directory,
        panvita_db=os.path.join(db_dir, "ganga_databases", "panvita"),
        panvita_path=os.path.join(db_dir, "ganga_databases", "panvita/panvita.py")
    log:
        os.path.join(data_dir,"{sample}/logs/{sample}_panvita.log"),
    conda:
        "../envs/panvita.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir_path}
        #cd {params.panvita_db}
        cd {params.outdir_path}
        python3 {params.panvita_path} -vfdb {input.annotated_file} &> {log}
        mv Results_vfdb* {output.vfdb}
        cd {output.vfdb}
        sed -i 's/;/,/g' vfdb_mechanisms.csv
        sed -i 's/;/,/g' matriz_vfdb.csv
        cd {params.cd}
        """


rule Antismash:
    input:
        bakta_gbff=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.gbff"),
        flag=os.path.join(current_directory, "flags/antismash_db.done")
    output:
        html=os.path.join(data_dir, "{sample}/18_antismash/index.html"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.html),
        sample_name="{sample}",
        antismash_db_path=os.path.join(db_dir,"ganga_databases","antismash"),
        options=config["parameters"]["antismash"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/antismash.log")
    threads:
        config["parameters"]["antismash"]["threads"]
    conda:
        "../envs/antismash.yaml"
    shell:
        """
        set -euo pipefail
        antismash -t bacteria -c {threads} --databases {params.antismash_db_path} --output-dir {params.outdir} --output-basename {params.sample_name} --genefinding-tool none {input.bakta_gbff} {params.options} &> {log}
        """

rule create_absolute_paths:
    input:
        fastqc_dir_pretrim=os.path.join(data_dir, "{sample}/00_fastqc_pretrim"),
        fastqc_dir_posttrim=os.path.join(data_dir, "{sample}/00_fastqc_posttrim"),
        flye_dir=os.path.join(data_dir, "{sample}/02_flye/assembly.fasta"),   
        pilon_output=os.path.join(data_dir, "{sample}/04_pilon/{sample}_final.fasta"),
        post_assembly_checkm_table=os.path.join(data_dir,"{sample}/05_checkm/post_assembly/quality_report.tsv"),
        post_polish_checkm_table=os.path.join(data_dir,"{sample}/05_checkm/post_polish/quality_report.tsv"),
        post_assembly_quast_tsv=os.path.join(data_dir, "{sample}/05_quast/post_assembly/report.tsv"),
        post_polish_quast_tsv=os.path.join(data_dir, "{sample}/05_quast/post_polish/report.tsv"),
        fastANI_post_assembly=os.path.join(data_dir,"{sample}/06_fastANI/06_fastANI_post_assembly.txt"),
        fastANI_post_polish=os.path.join(data_dir,"{sample}/06_fastANI/06_fastANI_post_polish.txt"),
        aai_tsv=os.path.join(data_dir, "{sample}/07_ezaai/{sample}_aai.tsv"),
        pocp_tsv=os.path.join(data_dir, "{sample}/07_pocp/pocp-matrix.tsv"),
        bakta_tsv=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.tsv"),
        bakta_summary=os.path.join(data_dir, "{sample}/09_bakta/{sample}_bakta.txt"),
        barrnap_file=os.path.join(data_dir, "{sample}/10_barrnap/{sample}_rrna.fa"),
        rgi_tsv=os.path.join(data_dir, "{sample}/11_rgi/{sample}_rgi.tsv"),
        rgi_json=os.path.join(data_dir, "{sample}/11_rgi/{sample}_rgi.json"),
        phigaro_tsv=os.path.join(data_dir, "{sample}/12_phigaro/{sample}_final.phigaro.tsv"),
        mobileog_summary=os.path.join(data_dir,"{sample}/13_mobileog/{sample}_final.fasta.summary.csv"),
        mobileog_detailed=os.path.join(data_dir,"{sample}/13_mobileog/{sample}_final.fasta.mobileOG.Alignment.Out.csv"),
        crispr_result=os.path.join(data_dir,"{sample}/15_macsyfinder/crispr/best_solution.tsv"),
        genovi_png=os.path.join(data_dir,"{sample}/17_genovi/genovi.png"),
        antismash=os.path.join(data_dir, "{sample}/18_antismash/index.html"),
    output:
        os.path.join(data_dir, "{sample}/19_report/{sample}_absolute_paths.txt")
    params:
        post_assembly_quast_dir=os.path.join(data_dir, "{sample}/05_quast/post_assembly"),
        post_polish_quast_dir=os.path.join(data_dir, "{sample}/05_quast/post_polish"),
        post_assembly_checkm_dir=os.path.join(data_dir,"{sample}/05_checkm/post_assembly"),
        post_polish_checkm_dir=os.path.join(data_dir,"{sample}/05_checkm/post_polish"),
        phigaro_html=os.path.join(data_dir, "{sample}/12_phigaro/{sample}_final.phigaro.html"),
        mlst_dir=os.path.join(data_dir, "{sample}/14_mlst/{sample}_mlst.csv"),
        crispr_dir=lambda wc, input: os.path.dirname(input.crispr_result),
        vfdb_dir=os.path.join(data_dir,"{sample}/16_panvita/Results_vfdb/vfdb_mechanisms.csv"),
        panvita_dir=os.path.join(data_dir,"{sample}/16_panvita/Results_vfdb/matriz_vfdb.csv"),
        genovi_dir=os.path.join(data_dir,"{sample}/17_genovi"),
        genovi_stats=os.path.join(data_dir,"{sample}/17_genovi/genovi_Gral_Stats.csv"),
        genovi_cogs=os.path.join(data_dir,"{sample}/17_genovi/genovi_COG_Classification_percentages.csv"),
        outdir=data_dir,
        cd=current_directory,
        sample_dir=os.path.join(data_dir, "{sample}"),
        sample_name="{sample}",
        chopper_file=os.path.join(data_dir, "{sample}/00_chopper/filtered.fastq"),
        contigs_stats=os.path.join(data_dir, "{sample}/02_flye/assembly_info.txt"),
        sec_sys=os.path.join(data_dir,"{sample}/15_macsyfinder/secretion_systems/best_solution.tsv"),
    log:
        os.path.join(data_dir,"{sample}/logs/create_absolute_paths.log")
    shell:
        """
        set -euo pipefail
        for file in {input}; do
            echo "$file" >> {output}
        done
        for file in {params}; do
            echo "$file" >> {output}
        done
        echo "Created {output}" > {log}
        """

rule Quarto_report:
    input:
        absolute_paths=os.path.join(data_dir, "{sample}/19_report/{sample}_absolute_paths.txt")
    output:
        html_report=os.path.join(data_dir,"{sample}/19_report/{sample}_report.html"),
    params:
        output_dir=os.path.join(data_dir,"{sample}/19_report"),
        sample="{sample}",
        cd=current_directory
    log:
        os.path.join(data_dir,"{sample}/logs/report.log")
    shell:
        """
        set -euo pipefail
        export R_LIBS_USER=""
        export R_LIBS_SITE=""
        export R_PROFILE_USER=""
        export R_PROFILE_SITE=""

        # Optional: debug (logged once)
        Rscript -e 'cat("R lib paths:\n"); print(.libPaths())'

        cp -r hybrid_quarto_scripts/ {params.output_dir}
        cd {params.output_dir}/hybrid_quarto_scripts/
        cp {input.absolute_paths} ./
        mv {params.sample}_absolute_paths.txt absolute_paths.txt
        quarto render
        cp -r report_files/* {params.output_dir}
        rm -rf report_files/*
        cd {params.output_dir}
        cp index.html {params.sample}_report.html
        rm -rf hybrid_quarto_scripts/
        cd {params.cd}
        """
