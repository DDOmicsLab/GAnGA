include: "common.smk"

import os
data_dir = config["outdir"]
current_directory = os.getcwd()
db_dir = config["path_to_db_dir"]
tools_dir = config["path_to_tools_dir"]

rule Chopper:
    input:
        raw_reads=get_l1,
        valid_taxa=os.path.join(data_dir, "{sample}/logs/{sample}_validate_taxa.done"),
    output:
        filtered=os.path.join(data_dir, "{sample}/00_chopper/filtered.fastq"),
    params:
        quality=config["parameters"]["Chopper"]["quality"],
        min_length=config["parameters"]["Chopper"]["min_length"],
        outdir=lambda wc, output: os.path.dirname(output.filtered),
    log:
        os.path.join(data_dir,"{sample}/logs/chopper.log"),
    threads: config["parameters"]["Chopper"]["threads"]
    conda:
        "../envs/chopper.yaml"
    shell:
        """
        set -euo pipefail
        chopper -t {threads} --quality {params.quality} --minlength {params.min_length} -i {input.raw_reads} > {output} 2> {log}
        """


rule Flye:
    input:
        trimmed_reads= os.path.join(data_dir, "{sample}/00_chopper/filtered.fastq"),
    output:
        directory=directory(os.path.join(data_dir, "{sample}/01_flye")),
        assembly=os.path.join(data_dir, "{sample}/01_flye/assembly.fasta"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.assembly),
        sequencing_type= config["parameters"]["Flye"]["sequencing_type"], # type: ignore
        options=config["parameters"]["Flye"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/flye.log"),
    threads: config["parameters"]["Flye"]["threads"]
    conda:
        "../envs/flye.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir}
        flye {params.sequencing_type} {input.trimmed_reads} --out-dir {params.outdir} {params.options} -t {threads} --scaffold 2> {log}
        """


rule Minimap2:
    input:
        assembly= os.path.join(data_dir, "{sample}/01_flye/assembly.fasta"),
        raw_reads=get_l1,
    output:
        sam=os.path.join(data_dir, "{sample}/02_minimap2/aln.sam"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.sam),
        ax= config["parameters"]["Minimap2"]["ax"],
        options=config["parameters"]["Minimap2"]["options"],
        cd=lambda wc: current_directory,
    log:
        os.path.join(data_dir,"{sample}/logs/minimap2.log"),
    threads: config["parameters"]["Minimap2"]["threads"]
    shell:
        """
        set -euo pipefail
        minimap2 -ax {params.ax} {input.assembly} {input.raw_reads} {params.options} -t {threads} > {output} 2> {log}
        """

rule Racon:
    input:
        raw_reads=get_l1,
        overlaps= os.path.join(data_dir, "{sample}/02_minimap2/aln.sam"),
        assembly= os.path.join(data_dir, "{sample}/01_flye/assembly.fasta"),
        qc_quast  =os.path.join(data_dir, "{sample}/logs/qc_quast_post_assembly.done"),
        qc_checkm =os.path.join(data_dir, "{sample}/logs/qc_checkm_post_assembly.done"),
        qc_fastani=os.path.join(data_dir, "{sample}/logs/qc_fastani_post_assembly.done"),
    output:
        directory(os.path.join(data_dir, "{sample}/03_racon")),
        assembly=os.path.join(data_dir, "{sample}/03_racon/polish.fasta"),
        final=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
        mobile_fasta=os.path.join(data_dir, "{sample}/13_mobileog/{sample}_final.fasta"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.assembly),
        options=config["parameters"]["Racon"]["options"],
        temp_fasta=os.path.join(data_dir, "{sample}/03_racon/temp.fasta"),
    log:
        os.path.join(data_dir,"{sample}/logs/racon.log"),
    threads: config["parameters"]["Racon"]["threads"]
    conda:
        "../envs/racon.yaml"
    shell:
        """
        set -euo pipefail
        racon {input.raw_reads} {input.overlaps} {input.assembly} {params.options} -t {threads} > {output.assembly} 2> {log}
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
        assembly=os.path.join(data_dir, "{sample}/01_flye"),
        flag=os.path.join(current_directory, "flags/checkm2.done")
    output:
        ssu=os.path.join(data_dir,"{sample}/04_checkm/post_assembly/quality_report.tsv"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.ssu),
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
        cd {params.current_directory}
        """

rule CheckM_post_polish:
    input:
        assembly=os.path.join(data_dir, "{sample}/03_racon"),
        flag=os.path.join(current_directory, "flags/checkm2.done")
    output:
        ssu=os.path.join(data_dir,"{sample}/04_checkm/post_polish/quality_report.tsv"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.ssu),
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
        cd {params.current_directory}
        """

rule Quast_post_assembly:
    input:
        assembly=os.path.join(data_dir, "{sample}/01_flye/assembly.fasta"),
        reference=get_ref,
    output:
        tsv=os.path.join(data_dir, "{sample}/04_quast/post_assembly/report.tsv"),
        html=os.path.join(data_dir, "{sample}/04_quast/post_assembly/report.html"),
        log=os.path.join(data_dir, "{sample}/04_quast/post_assembly/quast.log"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.tsv),
        options=config["parameters"]["quast"]["options"],
    log:
        os.path.join(data_dir, "{sample}/logs/quast_post_assembly.log"),
    threads:
        config["parameters"]["quast"]["threads"]
    shell:
        """
        set -euo pipefail
        quast.py -o {params.outdir} -r {input.reference} --circos {input.assembly} --threads {threads} 
        """

rule Quast_post_polish:
    input:
        assembly=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
        reference=lambda wildcards:config["samples"][wildcards.sample]["reference_fasta"]
    output:
        tsv=os.path.join(data_dir, "{sample}/04_quast/post_polish/report.tsv"),
        html=os.path.join(data_dir, "{sample}/04_quast/post_polish/report.html"),
        log=os.path.join(data_dir, "{sample}/04_quast/post_polish/quast.log")
    params:
        outdir=lambda wc, output: os.path.dirname(output.tsv),
        options=config["parameters"]["quast"]["options"],
    log:
        os.path.join(data_dir, "{sample}/logs/quast_post_polish.log"),
    threads:
        config["parameters"]["quast"]["threads"]
    shell:
        """
        set -euo pipefail
        quast.py -o {params.outdir} -r {input.reference} --circos {input.assembly} --threads {threads} 
        """

rule FastANI_post_assembly:
    input:
        assembly=os.path.join(data_dir, "{sample}/01_flye/assembly.fasta"),
        reference=get_ref,
    output:
        txt=os.path.join(data_dir,"{sample}/05_fastANI/05_fastANI_post_assembly.txt"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.txt),
        options=config["parameters"]["fastANI"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/fastani_post_assembly.log"),
    threads:
        config["parameters"]["fastANI"]["threads"]
    conda:
        "../envs/fastani.yaml"
    shell:
        """
        set -euo pipefail
        if [ ! -d {params.outdir} ]; then
            mkdir -p {params.outdir}
        fi
        
        fastANI -q {input.assembly} -r {input.reference} -o {output} {params.options} -t {threads} > {log} 2>&1
        """

rule FastANI_post_polish:
    input:
        assembly=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
        reference=get_ref
    output:
        txt=os.path.join(data_dir,"{sample}/05_fastANI/05_fastANI_post_polish.txt"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.txt),
        options=config["parameters"]["fastANI"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/fastani_post_polish.log"),
    threads:
        config["parameters"]["fastANI"]["threads"]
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
        pilon_assembly=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
        flag=os.path.join(current_directory, "flags/bakta_db.done"),
        qc_quast  =os.path.join(data_dir, "{sample}/logs/qc_quast_post_polish.done"),
        qc_checkm =os.path.join(data_dir, "{sample}/logs/qc_checkm_post_polish.done"),
        qc_fastani=os.path.join(data_dir, "{sample}/logs/qc_fastani_post_polish.done"),
        qc_pocp   =os.path.join(data_dir, "{sample}/logs/qc_pocp.done"),
        qc_ezaai  =os.path.join(data_dir, "{sample}/logs/qc_ezaai.done"),
    output:
        faa=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.faa"),
        ffn=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.ffn"),
        fna=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.fna"),
        gbff=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.gbff"),
        gff3=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.gff3"),
        #png=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.png"),
        #svg=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.svg"),
        tsv=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.tsv"),
        txt=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.txt"),
    params:
        prefix="{sample}_bakta",
        genus=get_genus,
        species=get_species,
        outdir=lambda wc, output: os.path.dirname(output.faa),
        db_path=os.path.join(db_dir,"ganga_databases","bakta_db/db"),
        options=config["parameters"]["Bakta"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/bakta.log")
    threads:
        config["parameters"]["Bakta"]["threads"]
    conda:
        "../envs/bakta.yaml"
    shell:
        """
        set -euo pipefail
        bakta {input.pilon_assembly} --db {params.db_path} --prefix {params.prefix} --genus {params.genus} --species {params.species} --output {params.outdir} {params.options} -t {threads} &> {log}

        """

rule Barrnap:
    input:
        os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
    output:
        os.path.join(data_dir, "{sample}/09_barrnap/{sample}_rrna.fa"),
    params:
        options=config["parameters"]["Barrnap"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/barrnap.log"),
    threads:
        config["parameters"]["Barrnap"]["threads"]
    shell:
        """
        set -euo pipefail
        barrnap -o {output} <{input} {params.options} --threads {threads} &> {log}
        """


rule RGI:
    input:
        pilon_assembly=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
        flag=os.path.join(current_directory, "flags/rgi.done")
    output:
        txt=os.path.join(data_dir, "{sample}/10_rgi/{sample}_rgi.txt"),
        json=os.path.join(data_dir, "{sample}/10_rgi/{sample}_rgi.json"),
        tsv=os.path.join(data_dir, "{sample}/10_rgi/{sample}_rgi.tsv"),
    params:
        prefix=lambda wc, output: os.path.splitext(output.txt)[0],
        options=lambda wildcards:config["parameters"]["RGI"]["options"],
        tools_dir=os.path.join(tools_dir, "ganga_tools"),
        current_directory=lambda wc: current_directory,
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
        cd {params.current_directory}

        """
    
rule Phigaro:
    input:
        assembly=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
        flag=os.path.join(current_directory, "flags/phigaro.done"),
    output:
        done=touch(
            os.path.join(data_dir, "{sample}/11_phigaro/rule.done")
        ),
        tsv=os.path.join(data_dir, "{sample}/11_phigaro/{sample}_final.phigaro.tsv")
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
        pilon_assembly=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
        reference=os.path.join(data_dir,"{sample}/00_chopper/modified_reference.fasta")
    output:
        tsv=os.path.join(data_dir, "{sample}/06_ezaai/{sample}_aai.tsv"),

    params:
        directory=lambda wc, output: os.path.dirname(output.tsv),
        temp_directory=directory(os.path.join(data_dir,"{sample}/06_ezaai/tmp/")),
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
        outdir=lambda wc, output: os.path.dirname(output.alignment_out_csv),
        cd=lambda wc: current_directory,
        tools_dir=lambda wc: tools_dir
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

rule Referencereformat:
    input:
        reference=get_ref,
    output:
        os.path.join(data_dir,"{sample}/00_chopper/modified_reference.fasta"),
    params:
        temp_fasta=os.path.join(data_dir,"{sample}/00_chopper/temp_reference.fasta"),
    log:
        os.path.join(data_dir,"{sample}/logs/reference_reformat.log")
    shell:
        """
        set -euo pipefail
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



rule pocp:
    input:
        genomes=os.path.join(data_dir,"{sample}/00_chopper/modified_reference.fasta"),
        #genomes=lambda wildcards:config["samples"][wildcards.sample]["reference_fasta"],
        genome=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
    output:
        tsv=os.path.join(data_dir, "{sample}/06_pocp/pocp-matrix.tsv"),
    resources:
        pocp=1
    params:
        pipeline="hoelzer/pocp",
        revision="2.3.0",
        profile=["local", "conda"],
        output=lambda wc, output: os.path.dirname(output.tsv),
        cd=current_directory,
        tools_dir=tools_dir,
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
        bakta=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.gbff"),
        racon=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
    output:
        touch(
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
    conda:
        "../envs/genovi.yaml"
    shell:
        """
        set -euo pipefail
        mkdir -p {params.outdir}
        cd {params.outdir}
        contig_count=$(grep -c '^>' {input.racon})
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
        touch(temp(os.path.join(data_dir, "{sample}/12_mlst/directory.made")))

    params:
        os.path.join(data_dir, "{sample}/12_mlst/"),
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
        echo "Directory {params} created or already exists." > {log}
        """



rule mlst:
    input:
        assembly=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
        flag=os.path.join(data_dir, "{sample}/12_mlst/directory.made"),
    output:
        mlst=os.path.join(data_dir, "{sample}/12_mlst/{sample}_mlst.csv"),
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
        faa=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.faa"),
        flag=os.path.join(current_directory, "flags/macsyfinder.done"),  
    output:
        best_cripsr=os.path.join(data_dir,"{sample}/14_macsyfinder/crispr/best_solution.tsv"),
        best_sec_sys=os.path.join(data_dir,"{sample}/14_macsyfinder/secretion_systems/best_solution.tsv"),
    params:
        cd=lambda wc: current_directory,
        tools_dir=lambda wc: tools_dir,
        options=config["parameters"]["Macsyfinder"]["options"],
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
        macsyfinder --db-type ordered_replicon --models-dir {params.tools_dir}/ganga_tools/macsyfinder --models CasFinder all --sequence-db {input.faa} --out-dir {params.crispr_output_dir} -v -w {threads} 2> {log.crispr_log} 
        macsyfinder --db-type ordered_replicon --models-dir {params.tools_dir}/ganga_tools/macsyfinder --models TXSScan all --sequence-db {input.faa} --out-dir {params.sec_sys_output_dir} -v -w {threads} 2> {log.sec_sys_log}
        """

rule Panvita:
    input:
        flag=os.path.join(current_directory, "flags/panvita.done"),
        annotated_file=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.gbff"),
    output:
        vfdb=directory(os.path.join(data_dir,"{sample}/15_panvita/Results_vfdb")),        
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
        bakta_gbff=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.gbff"),
        flag=os.path.join(current_directory, "flags/antismash_db.done")
    output:
        html=os.path.join(data_dir, "{sample}/16_antismash/index.html"),
    params:
        outdir=lambda wc, output: os.path.dirname(output.html),
        sample_name="{sample}",
        antismash_db_path=os.path.join(db_dir,"ganga_databases","antismash"),
        options=lambda wildcards:config["parameters"]["antismash"]["options"],
    log:
        os.path.join(data_dir,"{sample}/logs/antismash.log")
    threads:
        config["parameters"]["antismash"]["threads"]
    conda:
        "../envs/antismash.yaml"
    shell:
        """
        set -euo pipefail
        if [ -f "{params.outdir}/{params.sample_name}.json" ] && [ ! -f "{output.html}" ]; then
            echo "Reusing antiSMASH JSON file..."
            antismash --reuse-results {params.outdir}/{params.sample_name}.json --databases {params.antismash_db_path} --output-dir {params.outdir} --output-basename {params.sample_name} --genefinding-tool none {params.options} &> {log}
        else
            rm -rf "{params.outdir}"
            antismash -t bacteria -c {threads} --databases {params.antismash_db_path} --output-dir {params.outdir} --output-basename {params.sample_name} --genefinding-tool none {input.bakta_gbff} {params.options} &> {log}
        fi
        """

rule create_absolute_paths:
    input:
        flye_dir=os.path.join(data_dir, "{sample}/01_flye/assembly.fasta"),   
        racon_output=os.path.join(data_dir, "{sample}/03_racon/{sample}_final.fasta"),
        post_assembly_checkm_table=os.path.join(data_dir,"{sample}/04_checkm/post_assembly/quality_report.tsv"),
        post_polish_checkm_table=os.path.join(data_dir,"{sample}/04_checkm/post_polish/quality_report.tsv"),
        post_assembly_quast_tsv=os.path.join(data_dir, "{sample}/04_quast/post_assembly/report.tsv"),
        post_polish_quast_tsv=os.path.join(data_dir, "{sample}/04_quast/post_polish/report.tsv"),
        fastANI_post_assembly=os.path.join(data_dir,"{sample}/05_fastANI/05_fastANI_post_assembly.txt"),
        fastANI_post_polish=os.path.join(data_dir,"{sample}/05_fastANI/05_fastANI_post_polish.txt"),
        aai_tsv=os.path.join(data_dir, "{sample}/06_ezaai/{sample}_aai.tsv"),
        pocp_tsv=os.path.join(data_dir, "{sample}/06_pocp/pocp-matrix.tsv"),
        bakta_tsv=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.tsv"),
        bakta_summary=os.path.join(data_dir, "{sample}/08_bakta/{sample}_bakta.txt"),
        barrnap_file=os.path.join(data_dir, "{sample}/09_barrnap/{sample}_rrna.fa"),
        rgi_tsv=os.path.join(data_dir, "{sample}/10_rgi/{sample}_rgi.tsv"),
        rgi_json=os.path.join(data_dir, "{sample}/10_rgi/{sample}_rgi.json"),
        phigaro_tsv=os.path.join(data_dir, "{sample}/11_phigaro/{sample}_final.phigaro.tsv"),
        mobileog_summary=os.path.join(data_dir,"{sample}/13_mobileog/{sample}_final.fasta.summary.csv"),
        mobileog_detailed=os.path.join(data_dir,"{sample}/13_mobileog/{sample}_final.fasta.mobileOG.Alignment.Out.csv"),
        crispr_result=os.path.join(data_dir,"{sample}/14_macsyfinder/crispr/best_solution.tsv"),
        genovi_png=os.path.join(data_dir,"{sample}/17_genovi/genovi.png"),
        antismash=os.path.join(data_dir, "{sample}/16_antismash/index.html"),
    output:
        os.path.join(data_dir, "{sample}/18_report/{sample}_absolute_paths.txt")
    params:
        post_assembly_quast_dir=lambda wc, input: os.path.dirname(input.post_assembly_quast_tsv),
        post_polish_quast_dir=lambda wc, input: os.path.dirname(input.post_polish_quast_tsv),
        post_assembly_checkm_dir=lambda wc, input: os.path.dirname(input.post_assembly_checkm_table),
        post_polish_checkm_dir=lambda wc, input: os.path.dirname(input.post_polish_checkm_table),
        phigaro_html=os.path.join(data_dir, "{sample}/11_phigaro/{sample}_final.phigaro.html"),
        mlst_dir=os.path.join(data_dir, "{sample}/12_mlst/{sample}_mlst.csv"),
        crispr_dir=lambda wc, input: os.path.dirname(input.crispr_result),
        vfdb_dir=os.path.join(data_dir,"{sample}/15_panvita/Results_vfdb/vfdb_mechanisms.csv"),
        panvita_dir=os.path.join(data_dir,"{sample}/15_panvita/Results_vfdb/matriz_vfdb.csv"),
        genovi_dir=lambda wc, input: os.path.dirname(input.genovi_png),
        genovi_stats=os.path.join(data_dir,"{sample}/17_genovi/genovi_Gral_Stats.csv"),
        genovi_cogs=os.path.join(data_dir,"{sample}/17_genovi/genovi_COG_Classification_percentages.csv"),
        outdir=lambda wc: data_dir,
        cd=current_directory,
        sample_dir=lambda wc: os.path.join(data_dir, "{sample}"),
        sample_name="{sample}",
        chopper_file=os.path.join(data_dir, "{sample}/00_chopper/filtered.fastq"),
        contigs_stats=os.path.join(data_dir, "{sample}/01_flye/assembly_info.txt"),
        sec_sys=os.path.join(data_dir,"{sample}/14_macsyfinder/secretion_systems/best_solution.tsv"),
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
        absolute_paths=os.path.join(data_dir, "{sample}/18_report/{sample}_absolute_paths.txt")
    output:
        html_report=os.path.join(data_dir,"{sample}/18_report/{sample}_report.html"),
    params:
        output_dir=lambda wc, output: os.path.dirname(output.html_report),
        sample="{sample}",
        cd=current_directory
    log:
        os.path.join(data_dir,"{sample}/logs/report.log")
    threads:
        30
    shell:
        """
        set -euo pipefail
        export R_LIBS_USER=""
        export R_LIBS_SITE=""
        export R_PROFILE_USER=""
        export R_PROFILE_SITE=""

        # Optional: debug (logged once)
        Rscript -e 'cat("R lib paths:\n"); print(.libPaths())' 

        mkdir -p {params.output_dir}
        cp -r long_quarto_scripts/ {params.output_dir}
        cd {params.output_dir}/long_quarto_scripts/
        cp {input.absolute_paths} ./
        mv {params.sample}_absolute_paths.txt absolute_paths.txt
        quarto render
        cp -r report_files/* {params.output_dir}
        rm -rf report_files/*
        cd {params.output_dir}
        cp index.html {params.sample}_report.html
        rm -rf long_quarto_scripts/
        cd {params.cd}
        """
