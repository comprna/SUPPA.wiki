
# SUPPA tutorial

In this section we are gonna explain the usual steps for analyzing the PSI changes between 2 conditions in an available and public dataset. We hope that this tutorial will give some kind of advice to users at the time of analyzing alternative splicing (AS) on their own datasets.

We are going to use the data included in [Best et al, 2015](http://www.nature.com/articles/ncomms5760)¹. In this work they analyze RNA-seq data for the knockdown of Tra2α and Tra2β in MDA-MB-231 cells and controls with 3 replicates per condition ([GSE59335](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59335)). These two RNA binding proteins have both been implicated in the regulation of AS. In this tutorial, we will show how to to study the impact on the transcriptome associated to the depletion of TRA2 using SUPPA. 


## Transcript quantification

SUPPA obtains the inclusion levels of AS events exploiting transcript quantification. There are different measures for isoform quantification (counts, TMM, FPKM...). We strongly recommend the use of TPM (Transcripts Per Million), because is normalized for gene length first, and then for sequencing depth. This allows direct comparison between samples (check the following [video](https://www.youtube.com/watch?v=TTUrtCY2k-w) if you want to know more).

There are several tools for transcript quantification (this is an interesting [review](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-016-0881-8)² on this matter). Each one has different pros and cons and the user is free to use the one that fits better to his requirements. We recommend to use [Salmon](https://combine-lab.github.io/salmon/)³, because is one of the fastest methods for quantification without compromising accuracy and it also offers some other interesting options like GC bias correction or bootstrapping among others. The commands indicated here are oriented for using this tools.

### Index

Like many tools for alignment or mapping, Salmon needs to generate first an index with the transcript annotation (IMPORTANT: the index has to be created on the transcriptome, not on the genome. If you see that the index creation is taking too much time or memory, maybe you are using a genome instead). Again, there are different annotations (UCSC, Gencode, RefSeq...)  and different versions. The user should think which one fits better for his analysis. In this example, we are going to use [Ensembl hg19](https://github.com/comprna/SUPPA_supplementary_data/blob/master/annotation/hg19_EnsenmblGenes_sequence_ensenmbl.fasta.gz). Once it is downloaded and unzipped, we can now generate the index with Salmon:

```
# Sometimes is necessary to explicitly export the libraries to LD_LIBRARY_PATH
export LD_LIBRARY_PATH=~/salmon/lib:$LD_LIBRARY_PATH
~/salmon/bin/salmon index -t hg19_EnsenmblGenes_sequence_ensenmbl.fasta -i Ensembl_hg19_salmon_index
```

### Quantification

Once it has finished, we are ready to run the quantification. Since our reads are in FASTQ files, we are going to make use of the [quasi-mapping-based mode](http://salmon.readthedocs.io/en/latest/salmon.html#quasi-mapping-based-mode-including-lightweight-alignment). In order to get details about the different parameters, you have an extended [tutorial](http://salmon.readthedocs.io/en/latest/salmon.html#quasi-mapping-based-mode-including-lightweight-alignment) about Salmon usage.

```
# Example for SRR1513329
~/salmon/bin/salmon quant -i Ensembl_hg19_salmon_index -l ISF --gcBias -1 SRR1513329_1.fastq -2 SRR1513329_1.fastq -p 4 -o SRR1513329
```

As we mentioned at the beginning, we want the TPM values of the isoforms. SUPPA includes a script for the extraction of this column of the Salmon output (4th columns from quant.sf files)

```
# It requires python3 and pandas library (pip install pandas)
# -k indicates the row used as index
# -f indicates the column to be extracted from the Salmon output
python ~/SUPPA/multipleFieldSelection.py -i ~/Salmon_output/*/quant.sf -k 1 -f 4 -o iso_tpm.txt
```

For the calculation of the events, SUPPA requires a GTF file. Here we provide one from [Ensembl](https://github.com/comprna/SUPPA_supplementary_data/blob/master/annotation/Homo_sapiens.GRCh37.75.formatted.gtf.gz). The transcripts ids in our iso_tpm file should be equal as the ids in the GTF. We have a small script in R for formatting this ids

```
~/Rscript ~/scripts/format_Ensembl_ids.R iso_tpm.txt
```

[Here](https://github.com/comprna/SUPPA_supplementary_data/blob/master/additional_files/iso_tpm_formatted.txt.gz) is  the file already formatted with the TPM of the isoforms.


## Event calculation

Before performing the PSI calculation of the events, we need to extract from the annotation the event coordinates . SUPPA generates the different AS events reading transcript and gene information from the "exon" lines and creates an ioe file.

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

IMPORTANT: In this ocassion we have used Ensembl. If the user decide to use RefSeq annotation, we suggest to use the --pooled-genes option. RefSeq genes are labeled according to the mRNA sequences they contain, not by the gene locus. This could cause that the same id is mapped to two different places in the genome. Also, sometimes two overlapping isoforms that share some exon or splice-sites are labelled as different genes. The pooled-genes option redefines a gene as a locus with transcripts on the same strand that overlap each other in genome extent and share at least one splice-site pairwise. These issues are a big deal to calculate events and estimate PSIs, since you would be assigning wrong contributions to the events because those transcripts should be considered together as part of the same gene. There are also cases like that in Gencode and Ensembl annotation, although it is less severe.

With the ioe file generated with the event cordinates, we are ready to obtain their PSI values:

```
python ~/SUPPA/suppa.py psiPerEvent -i ensembl_hg19.events.ioe -e iso_tpm_formatted.txt -o TRA2_events
```

The generated file (TRA2_events.psi) contains the PSI values per event and sample. In Best et al, they identify and validated [53 human splicing factors](http://www.nature.com/article-assets/npg/ncomms/2014/140911/ncomms5760/extref/ncomms5760-s3.xlsx) which AS has been after Tra2 protein depletion. Let's choose one of them: CHEK1 (ENSG00000149554), which encodes a key DNA damage response protein. They describe a decrease in the inclusion of exon chr11:125497502-125497725 of this gene. 

![53 splicing factors](https://cloud.githubusercontent.com/assets/23315833/24449710/7f48fcc0-1478-11e7-8add-9bc946329244.png)

Taking into account that SRR1513329,SRR1513330 and SRR1513331 are negative controls (NC) and SRR1513332,SRR1513333 and SRR1513334 are the ones with the depletion of TRA2 proteins (KD), we look for the SE event associated to this exon in our file:

```
Event_ID	SRR1513329	SRR1513330	SRR1513331	SRR1513332	SRR1513333	SRR1513334
ENSG00000149554;SE:chr11:125496728-125497502:125497725-125499127:+	0.7471194793	0.7892328982	0.781078454	0.4554597402	0.4493233894	0.4237912839
```

We provide and auxiliary script to generate boxplots with the PSI values of an event (the user should indicate which samples belong to one condition or another):

```
python ~/scripts/generate_boxplot_event.py -i events.psi -e "ENSG00000149554;SE:chr11:125496728-125497502:125497725-125499127:+" -g 1-3,4-6 -c NC,KD -o /home/juanluis/Desktop/Work/Master_class/
```
![CHEK1 Boxplot PSI](https://cloud.githubusercontent.com/assets/23315833/24456791/6a4f2724-1494-11e7-8703-06d35a3309ea.png)

Indeed, we see that this decrease is also occurring in our PSI values generated with SUPPA.

## Differential splicing



SUPPA provides another tool for performing a differential splicing analysis between multiple conditions. With our PSI file, we just need to provide the TPM and the PSI of our samples in separate files according to the condition. The user can easily perform this with the following:

```
# Split the PSI and TPM files between the 2 conditions:
~/scripts/split_file.R iso_tpm_formatted.txt SRR1513329,SRR1513330,SRR1513331 SRR1513332,SRR1513333,SRR1513334 TRA2_NC_iso.tpm TRA2_KD_iso.tpm -i
~/scripts/split_file.R events.psi SRR1513329,SRR1513330,SRR1513331 SRR1513332,SRR1513333,SRR1513334 TRA2_NC_events.psi TRA2_KD_events.psi -e
```

This creates a separate file (PSI and TPM per condition). Now, we are ready to perform the differential splicing analysis:

```
python ~/SUPPA/suppa.py diffSplice -m empirical -gc -i ./annotation/ensembl_hg19.events.ioe -p TRA2_KD_events.psi TRA2_NC_events.psi -e TRA2_KD_iso.tpm TRA2_NC_iso.tpm -o TRA2_diffSplice
```

Two files will be created: TRA2_diffSplice.dpsi and TRA2_diffSplice.psivec. The former gives the DeltaPSI as the difference of the mean PSI between conditions, and the p_value of this difference. The latter is for the clustering analysis. We can check how is the distribution of the PSI along the expression of the events:

![MA_plot](https://cloud.githubusercontent.com/assets/23315833/24729445/81aeae92-1a5e-11e7-9432-a0e7433547a7.jpeg)

We observe that the smaller the expression, the greater the DeltaPSI has to be in order to be detected as significant. Our event of CHEK1 is included in our cloud of significant blue dots. We can check his value on TRA2_diffSplice.dpsi:

```
Event_ID	TRA2_KD_events-TRA2_NC_events_dPSI	TRA2_KD_events-TRA2_NC_events_p-val
ENSG00000149554;SE:chr11:125496728-125497502:125497725-125499127:+	0.32961880600000004	0.0
```

We see the dPSI change and a really low p value, close to zero. So, we can conclude that this events is differentially spliced between this conditions.




## References

1. "Human Tra2 proteins jointly control a CHEK1 splicing switch among alternative and constitutive target exons", Best et al, Nature Communications, 2014.
2. "A survey of best practices for RNA-seq data analysis", Conesa et al, Genome Biology, 2016.
3. "Salmon provides fast and bias-aware quantification of transcript expression", Patro et al, Nature Methods, 2017.












