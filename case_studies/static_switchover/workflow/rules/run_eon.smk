# -*- mode:snakemake; -*-


rule do_minimization:
    input:
        config="resources/config_minim.ini",
        endpoint=f"{config['paths']['endpoints']}/{{system}}/{{endpoint}}_pre_aligned.con",
        model=expand(
            f"{config['paths']['models']}/pet-mad-{{version}}.pt",
            version=config["pet_mad"]["version"],
        ),
    output:
        endpoint=f"{config['paths']['endpoints']}/{{system}}/{{endpoint}}_minimized.con",
    shadow:
        "minimal"
    shell:
        """
        cp -f {input.config} config.ini
        cp -f {input.endpoint} pos.con
        cp -f {input.model} .
        eonclient
        cp -f min.con {output.endpoint}
        """


rule do_neb:
    input:
        # Select config based on the {method} wildcard
        config=lambda wildcards: config["methods"][wildcards.method]["neb"],
        reactant=f"{config['paths']['endpoints']}/{{system}}/reactant.con",
        product=f"{config['paths']['endpoints']}/{{system}}/product.con",
        # Use a lambda to access 'wildcards.system'
        path_images=lambda w: expand(
            f"{config['paths']['idpp']}/{w.system}/path/{{num:02d}}.con",
            num=range(config["common"]["number_of_intermediate_imgs"] + 2),
        ),
        model=expand(
            f"{config['paths']['models']}/pet-mad-{{version}}.pt",
            version=config["pet_mad"]["version"],
        ),
    output:
        results_dat=f"{config['paths']['neb']}/{{system}}/{{method}}/results.dat",
        neb_con=f"{config['paths']['neb']}/{{system}}/{{method}}/neb.con",
        neb_dat=f"{config['paths']['neb']}/{{system}}/{{method}}/neb.dat",
    params:
        opath=f"{config['paths']['neb']}/{{system}}/{{method}}",
    shell:
        """
        python ../../scripts/run_static_handover.py neb \
            --reactant {input.reactant} --product {input.product} \
            --config {input.config} --model {input.model} \
            --output-dir {params.opath}
        """


rule do_dimer:
    input:
        config=lambda w: config["methods"][w.method]["mmf"],
        # Depend on NEB completion
        neb_result=f"{config['paths']['neb']}/{{system}}/{{method}}/results.dat",
        model=expand(
            f"{config['paths']['models']}/pet-mad-{{version}}.pt",
            version=config["pet_mad"]["version"],
        ),
    output:
        results_dat=f"{config['paths']['mmf']}/{{system}}/{{method}}/results.dat",
        saddle_con=f"{config['paths']['mmf']}/{{system}}/{{method}}/saddle.con",
    params:
        opath=f"{config['paths']['mmf']}/{{system}}/{{method}}",
        nebroot=f"{config['paths']['neb']}/{{system}}/{{method}}",
        # Without a peak in the configuration the dimer starts at the highest one
        peak=lambda w: (
            f"--peak {config['methods'][w.method]['peak']}"
            if "peak" in config["methods"][w.method]
            else ""
        ),
    shell:
        """
        python ../../scripts/run_static_handover.py dimer \
            --neb-dir {params.nebroot} {params.peak} \
            --config {input.config} --model {input.model} \
            --output-dir {params.opath}
        """
