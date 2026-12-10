rule opal:
    input:
        biobox = "<bench_dir>/{tool_output}/biobox/{sample}.biobox"
    params:
        output_dir = "<bench_dir>/{tool_output}",
        output_opal_dir = "<bench_dir>/{tool_output}/opal/{sample}.opal_output_directory",
        truth = "<bench_dir>/truths/{sample}.condensed.biobox",
    output:
        report="<bench_dir>/{tool_output}/opal/{sample}.opal_report",
        done=touch("<bench_dir>/{tool_output}/opal/{sample}.opal_report.done")
    shell:
        "pixi run -e opal " \
        "opal.py -g {params.truth} -o {params.output_opal_dir} {input.biobox} || echo 'expected opal non-zero exit status'; mv {params.output_opal_dir}/results.tsv {output.report} && rm -rf {params.output_opal_dir}"

rule truth_condensed_to_biobox:
    input:
        condensed = "<bench_dir>/truths/{sample}.condensed"
    output:
        biobox = "<bench_dir>/truths/{sample}.condensed.biobox"
    shell:
        "pixi run -e singlem " \
        "python3 " + workflow.source_path("../bin/condensed_profile_to_biobox.py") + " " \
        "--input-condensed-table {input.condensed} " \
        "--output-biobox {output.biobox}"
