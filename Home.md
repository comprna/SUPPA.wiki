
# SUPPA tutorial

In this section we are gonna explain the usual steps for analyzing the PSI changes between 2 conditions in an available and public dataset. We hope that this tutorial will give some kind of advice to users at the time of analyzing their own datasets using SUPPA.

We are going to use the data included in [Best et al, 2015](http://www.nature.com/articles/ncomms5760). In this work they analyze RNA-seq data for the knockdown of Tra2α and Tra2β in MDA-MB-231 cells and controls with 3 replicates per condition ([GSE59335](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59335)). These two RNA binding proteins have both been implicated in the regulation of alternative splicing (AS). In this tutorial, we propose the use of SUPPA in order to study the transcriptomic changes. 


## Transcript quantification

SUPPA obtains the inclusion levels of alternative splicing (AS) events exploiting transcript quantification. There are different measures for isoform quantification (counts, TMM, FPKM...). We strongly recommend the use of TPM (Transcripts Per Million), because is normalized and allows you to direct compare between samples (check the following [video](https://www.youtube.com/watch?v=TTUrtCY2k-w) if you want to know more).

There are several tools for transcript quantification (this is an interesting [review](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-016-0881-8) on this matter). Each one has different pros and cons and the user is free to use the one that fits better to his requirements. We recommend to use [Salmon](https://combine-lab.github.io/salmon/), because is one of the fastest methods for quantification without compromising accuracy and it also offers some other interesting options like GC bias correction or bootstrapping among others. The commands indicated here are oriented for using this tools.

### Index

Like many tools for alignment of mapping, Salmon needs to generate first an index with the transcript annotation (IMPORTANT: the index has to be created on the transcriptome, not on the genome. If you see that the index creation is taking too much time or memory, maybe you are using a genome instead). Again, there are different annotations (UCSC, Gencode, RefSeq...)  and different versions. The user should think which one fits better for his analysis. In this example, we are going to use [Ensembl hg19](ftp://ftp.ensembl.org/pub/release-75/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh37.75.cdna.all.fa.gz). Once it is downloaded and unzipped, we can now generate the index with Salmon:

```
#Sometimes is necessary to explicitly export the libraries to LD_LIBRARY_PATH
export LD_LIBRARY_PATH=~/salmon/lib:$LD_LIBRARY_PATH
~/salmon/bin/salmon index -t Homo_sapiens.GRCh37.75.cdna.all.fa -i Ensembl_hg19_salmon_index
```

### Quantification

Once it has finished, we are ready to run the quantification. Since our reads are in FASTQ files, we are going to make use of the [quasi-mapping-based mode](http://salmon.readthedocs.io/en/latest/salmon.html#quasi-mapping-based-mode-including-lightweight-alignment)

/soft/bio/sequence/salmon-0.6.0/bin/salmon quant -i /genomics/users/jcarlos/SUPPA2/general_files/indexes_for_quantification/refseq_mm10_salmon_index -l ISF -1 /projects_rg/SUPPA2/mouse/fastqs/$(echo $cellLine)_1.fastq -2 /projects_rg/SUPPA2/mouse/fastqs/$(echo $cellLine)_2.fastq -p 4 -o /data/users/juanluis/SUPPA2_benchmark/mouse/$(echo $cellLine) &> /data/users/juanluis/SUPPA2_benchmark/mouse/$(echo $cellLine)_quant.log

```
#Sometimes is necessary to explicitly export the libraries to LD_LIBRARY_PATH
export LD_LIBRARY_PATH=~/salmon/lib:$LD_LIBRARY_PATH
~/salmon/bin/salmon index -t Homo_sapiens.GRCh37.75.cdna.all.fa -i Ensembl_hg19_salmon_index
```













