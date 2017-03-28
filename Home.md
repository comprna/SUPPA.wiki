
# SUPPA tutorial

In this section we are gonna explain the usual steps for analyzing the PSI changes between 2 conditions in an available and public dataset. We hope that this tutorial will give some kind of advice to users at the time of analyzing alternative splicing (AS) on their own datasets.

We are going to use the data included in [Best et al, 2015](http://www.nature.com/articles/ncomms5760). In this work they analyze RNA-seq data for the knockdown of Tra2α and Tra2β in MDA-MB-231 cells and controls with 3 replicates per condition ([GSE59335](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59335)). These two RNA binding proteins have both been implicated in the regulation of AS. In this tutorial, we will show how to to study the impact on the transcriptome using SUPPA. 


## Transcript quantification

SUPPA obtains the inclusion levels of alternative splicing (AS) events exploiting transcript quantification. There are different measures for isoform quantification (counts, TMM, FPKM...). We strongly recommend the use of TPM (Transcripts Per Million), because is normalized and allows you to direct compare between samples (check the following [video](https://www.youtube.com/watch?v=TTUrtCY2k-w) if you want to know more).

There are several tools for transcript quantification (this is an interesting [review](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-016-0881-8) on this matter). Each one has different pros and cons and the user is free to use the one that fits better to his requirements. We recommend to use [Salmon](https://combine-lab.github.io/salmon/), because is one of the fastest methods for quantification without compromising accuracy and it also offers some other interesting options like GC bias correction or bootstrapping among others. The commands indicated here are oriented for using this tools.

### Index

Like many tools for alignment of mapping, Salmon needs to generate first an index with the transcript annotation (IMPORTANT: the index has to be created on the transcriptome, not on the genome. If you see that the index creation is taking too much time or memory, maybe you are using a genome instead). Again, there are different annotations (UCSC, Gencode, RefSeq...)  and different versions. The user should think which one fits better for his analysis. In this example, we are going to use [Ensembl hg19](https://github.com/comprna/SUPPA_supplementary_data/blob/master/annotation/hg19_EnsenmblGenes_sequence_ensenmbl.fasta.gz). Once it is downloaded and unzipped, we can now generate the index with Salmon:

```
# Sometimes is necessary to explicitly export the libraries to LD_LIBRARY_PATH
export LD_LIBRARY_PATH=~/salmon/lib:$LD_LIBRARY_PATH
~/salmon/bin/salmon index -t hg19_EnsenmblGenes_sequence_ensenmbl.fasta -i Ensembl_hg19_salmon_index
```

### Quantification

Once it has finished, we are ready to run the quantification. Since our reads are in FASTQ files, we are going to make use of the [quasi-mapping-based mode](http://salmon.readthedocs.io/en/latest/salmon.html#quasi-mapping-based-mode-including-lightweight-alignment). In order to get details about the different parameters, you have an extended [tutorial](http://salmon.readthedocs.io/en/latest/salmon.html#quasi-mapping-based-mode-including-lightweight-alignment) about Salmon.

```
# Example for SRR1513329
~/salmon/bin/salmon quant -i Ensembl_hg19_salmon_index -l ISF --gcBias -1 SRR1513329_1.fastq -2 SRR1513329_1.fastq -p 4 -o SRR1513329
```

As we said at the beginning, we want the TPM values of the isoforms. SUPPA includes a script for the extraction of this column of the Salmon output (4th columns from quant.sf files)


```
# It requires python 2 and pandas library (pip install pandas)
# -k indicates the row used as index
# -f indicates the column to be extracted from the Salmon output
python2 ~/SUPPA/multipleFieldSelection.py -i ~/Salmon_output/*/quant.sf -k 1 -f 4 -o iso_tpm.txt
```

For the calculation of the events, SUPPA requires a GTF file. Here we provide one from [Ensembl](https://github.com/comprna/SUPPA_supplementary_data/blob/master/annotation/Homo_sapiens.GRCh37.75.formatted.gtf.gz). The transcripts ids in our iso_tpm file should be equal as the ids in the GTF. We have a small script in R for formatting this ids

```
~/Rscript ~/scripts/format_Ensembl_ids.R iso_tpm.txt
```

[Here](https://github.com/comprna/SUPPA_supplementary_data/blob/master/additional_files/iso_tpm_formatted.txt.gz) we provide the file already formatted with the TPM of the isoforms.


## Event calculation

Before performing the PSI calculation of the events, we need to extract from the annotation the coordinates of the events. SUPPA generates the different AS events reading transcript and gene information from the "exon" lines. It then generates the events and outputs an ioe file.

In this analysis, we are interested in testing all the different types of events:

```
#Generate the ioe files: 
python ~/SUPPA/suppa.py generateEvents -i annotation/Homo_sapiens.GRCh37.75.formatted.gtf -o ensembl_hg19.events -e SE SS MX RI FL
#Put all the ioe events in the same file:
awk '
    FNR==1 && NR!=1 { while (/^<header>/) getline; }
    1 {print}
' *.ioe > ensembl_hg19.events.ioe
```

IMPORTANT: In this ocassion we have used Ensembl. If the user decide to use RefSeq annotation, we suggest to use the --pooled-genes option. RefSeq genes are labeled according to the mRNA sequences they contain, not by the gene locus. This could cause that the same id is mapped to two different places in the genome. Also, sometimes two overlapping isoforms that share some exon or splice-sites are labelled as different genes. The pooled-genes option redefines a gene as a locus with transcripts on the same strand that overlap each other in genome extent and share at least one splice-site pairwise. This would not merge intronic genes with their hosts, nested genes, or overlapping genes in opposite strands. These issues are a big deal to calculate events and estimate PSIs, since you would be assigning wrong contributions to the events because those transcripts should be considered together as part of the same gene. There are also cases like that in Gencode and Ensembl annotation, although it is less severe.










