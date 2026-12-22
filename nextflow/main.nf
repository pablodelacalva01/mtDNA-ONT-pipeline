nextflow.enable.dsl=2

process QC {

    tag 'QC'
    container 'pablodelacalva01/ont-qc:0.1.0'
    cache false

    output:
    path 'qc.done'

    script:
    """
    set -euo pipefail
    bash /pipeline/Code/qc_script.sh
    touch qc.done
    """
}

process ALIGNMENT {

    tag 'ALIGNMENT'
    container 'pablodelacalva01/ont-align:0.1.0'
    cache false

    input:
    path qc_done

    output:
    path 'alignment.done'

    script:
    """
    set -euo pipefail
    bash /pipeline/Code/alignment_script.sh
    touch alignment.done
    """
}

process VC {

    tag 'VARIANT CALLING'
    container 'pablodelacalva01/ont-vc:0.1.0'
    cache false

    input:
    path alignment_done

    output:
    path 'vc.done'

    script:
    """
    set -euo pipefail
    bash /pipeline/Code/vc_script.sh
    touch vc.done
    """
}

process ANNOTATION {

    tag 'ANNOTATION'
    container 'pablodelacalva01/ont-annot:0.1.0'
    cache false

    input:
    path vc_done

    output:
    path 'annotation.done'

    script:
    """
    set -euo pipefail
    bash /pipeline/Code/annot_script.sh
    touch annotation.done
    """
}

workflow {

    qc = QC()
    alignment = ALIGNMENT(qc.out)
    vc = VC(alignment.out)
    ANNOTATION(vc.out)
}
