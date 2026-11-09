version 1.0

workflow notebook_or_calculations {

    meta {
        description: "Run the OR calculations notebook with papermill on merged VRS variant data"
    }

    parameter_meta {
        merged_variants_file: "Output of merge_clinical_functional_data_vrs_offline (CSV)"
        control: "Total control count in the observational data. Required by the notebook"
        case: "Total case count in the observational data. Required by the notebook"
        d0: "Optional population frequency of disease. Default: 0.12"
        oddsrat: "Optional odds ratio threshold. Default: 5"
        loss_of_function_threshold: "Optional functional score at or below which a variant is loss of function. Default: -1.328"
        functional_threshold: "Optional functional score at or above which a variant is functional. Default: -0.748"
    }

    input {
        File merged_variants_file
        Int? control
        Int? case
        Float? d0
        Float? oddsrat
        Float? loss_of_function_threshold
        Float? functional_threshold
    }

    call run_notebook {
        input:
            merged_variants_file = merged_variants_file,
            control = control,
            case = case,
            d0 = d0,
            oddsrat = oddsrat,
            loss_of_function_threshold = loss_of_function_threshold,
            functional_threshold = functional_threshold
    }

    output {
        File executed_notebook = run_notebook.executed_notebook
        File variant_odds_ratios = run_notebook.variant_odds_ratios
    }
}


task run_notebook {
    input {
        File merged_variants_file
        Int? control
        Int? case
        Float? d0
        Float? oddsrat
        Float? loss_of_function_threshold
        Float? functional_threshold
        Int mem_gb = 8
        Int cpu = 2
    }

    command <<<
        set -euo pipefail
        cp ~{merged_variants_file} input.csv
        papermill /opt/cerfac/notebook_or_calculations.ipynb executed_notebook.ipynb \
            -k ir \
            -p input_file input.csv \
            -p output_file variant_odds_ratios.csv \
            ~{if defined(control) then "-p control " + select_first([control]) else ""} \
            ~{if defined(case) then "-p case " + select_first([case]) else ""} \
            ~{if defined(d0) then "-p d0 " + select_first([d0]) else ""} \
            ~{if defined(oddsrat) then "-p oddsrat " + select_first([oddsrat]) else ""} \
            ~{if defined(loss_of_function_threshold) then "-p loss_of_function_threshold " + select_first([loss_of_function_threshold]) else ""} \
            ~{if defined(functional_threshold) then "-p functional_threshold " + select_first([functional_threshold]) else ""}
    >>>

    output {
        File executed_notebook = "executed_notebook.ipynb"
        File variant_odds_ratios = "variant_odds_ratios.csv"
    }

    runtime {
        docker: "brcachallenge/cerfac@sha256:3817d0fd94ca21f1f192790bdd50ee16fe423f47ac60263b4611cfbc65780235"
        memory: mem_gb + " GB"
        cpu: cpu
    }
}
