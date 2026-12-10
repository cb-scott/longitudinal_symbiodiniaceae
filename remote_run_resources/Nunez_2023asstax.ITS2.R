library(dada2)
setwd("/work/users/c/a/cabscott/long_coral/SymPortal_framework/Nunez2003/fastqs/")

# CSV data exports (repository-relative):
#   remote_run_resources/Nunez_OTUtable.ITS2_csv/seqtab.nochim.csv
load("Nunez_OTUtable.ITS2.Rdata")

get.taxa = assignTaxonomy(colnames(seqtab.nochim), refFasta = "/work/users/c/a/cabscott/long_coral/SymportalDADA2_RefDB.fasta", multithread = 12)
save(get.taxa, file = "get.taxa.nunez.Rdata")
