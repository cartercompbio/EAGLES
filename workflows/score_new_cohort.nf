
include { GATHERSNPNAMES; RENAMEVARIANTS; SNPSLICE; PREPROCESSEXPR } from '../modules/preprocessing'
include { MULTISCORE } from '../modules/modeling'
workflow {
    model_ch = Channel
        .fromPath("${params.modelfolder}/*.pkl")
        .map { model_file ->
                def filename = model_file.getBaseName()
                def parts = filename.split('_')
                def ensg = parts[-1]
                def tis = parts[0..-2].join('_') 
                [tis, ensg, model_file]
        }

    snp_ch = GATHERSNPNAMES(model_ch.map { tis, ensg, model_file -> model_file })
        .collectFile(newLine: true, name: 'all_snps.txt', storeDir: "${params.outdir}/snplist")

    pfile_renamed = RENAMEVARIANTS(params.pfile)

    pfile_sliced = SNPSLICE(pfile_renamed, snp_ch)

    if (params.expr) {
        genes_ch = model_ch
            .map { tis, ensg, model_file -> ensg }
            .unique()
            .collectFile(newLine: true, name: 'model_genes.txt')

        expr_ch = PREPROCESSEXPR(pfile_renamed, file(params.expr), genes_ch)[0]
    } else {
        expr_ch = Channel.value([])
    }

    scores = MULTISCORE(pfile_sliced, expr_ch)

}