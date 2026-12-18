from os.path import dirname

rule opal:
    input:
        biobox = "<bench_dir>/{tool_output}/biobox/{sample}.biobox",
        truth = "<bench_dir>/truths/{sample}.condensed.biobox"
    params:
        output_dir = lambda wildcards, input, output: dirname(dirname(output.report)),
        output_opal_dir = lambda wildcards, input, output: join(dirname(output.report), f"{wildcards.sample}.opal_output_directory"),
    output:
        report="<bench_dir>/{tool_output}/opal/{sample}.opal_report",
        done=touch("<bench_dir>/{tool_output}/opal/{sample}.opal_report.done")
    shell:
        "pixi run -e opal " \
        "opal.py -g {input.truth} -o {params.output_opal_dir} {input.biobox} || echo 'expected opal non-zero exit status'; mv {params.output_opal_dir}/results.tsv {output.report} && rm -rf {params.output_opal_dir}"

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
