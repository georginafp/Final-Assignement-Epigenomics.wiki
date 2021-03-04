# **FIRST BLOCK: EN-TEx ATAC-seq data: _Downstream analysis_**

## 1. Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. Make sure the files are organized in a consistent way as done for ChIP-seq. 


### 1.1. Run the docker 

``` javascript
sudo docker run -v $PWD:$PWD -w $PWD --rm -it dgarrimar/epigenomics_course
```

### 1.2. Clone the epigenomics repository and move to different directories inside the docker 

``` javascript
git clone https://github.com/bborsari/epigenomics_uvic
cd epigenomics_uvic
cd ATAC-seq ls
```

### 1.3. Go to ENCODE (ENTEX) to look for our donant information and retrive the metadata. Specifically, all the experiments regarding DNA accessibility for sigmoid colon and stomach, and once downloaded we need to move the file to our docker. 

``` javascript
cp /home/me/Downloads/files.txt /home/me/epigenomics_uvic/ATAC-seq/files.txt
```

### 1.4. Move to folder ATAC-seq, and create folders to store bigBed data files and peaks #analyses files. Make sure the files are organized in a consistent way as done for ChIP-seq. Moreover, using the first line (link directs us to our experiment) we download the files from the experiment. Finally, we subset the fields in which we are interested in (from our metadata file) 

``` javascript
./bin/download.metadata.sh "https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assay_slims=DNA+accessibility&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assembly=GRCh38&assay_title=ATAC-seq" 

head -1 metadata.tsv | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}'
```

### 1.5 Organize a few the things
``` javascript
mkdir analyses
cd analyses
mkdir data
mkdir data/bigBed.files data/bigWig.files
ls # check that everything has been created
```

### 1.6. Now that things are organized one can download the BigBed and bigWig files. The thing is that one wants the peaks from ATAC-seq experiments, so there is the need to extract the necessary information

``` javascript
awk '$8 == "ATAC-seq"' metadata.tsv |grep -F "bigBed_narrowPeak" |grep -F "pseudoreplicated_peaks" |grep -F "GRCh38" |awk 'BEGIN{FS=OFS="\t"}{print $1, $10, $22}' |sort -k2,2 -k1,1r | sort -k2,2 -u > bigBedATAC_peaks.txt
``` 

### 1.7. Move and download them

``` javascript
mv bigBedATAC_peaks.txt /home/me/epigenomics_uvic/ATAC-seq/analyses/data/bigBed.files

cut -f1 analyses/data/bigBed.files/bigBedATAC_peaks.txt | while read filename; do   wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"; done
``` 

### 1.8. Check the integrity of the downloaded files in order to verify their MD5 hash, whose is a kind of digital fingerprint of the file. When no output is generated after the next command, means that they coincide so everything is fine. 

``` javascript
for file_type in bigBed; do   ../bin/selectRows.sh <(cut -f1 analyses/"$file_type"ATAC*.txt) metadata.tsv | cut -f1,45 > data/"$file_type".files/md5sum.txt;    cat data/"$file_type".files/md5sum.txt |  while read filename original_md5sum; do      md5sum data/"$file_type".files/"$filename"."$file_type" |    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' ;   done > tmp ;   mv tmp data/"$file_type".files/md5sum.txt;    awk '$2!=$3' data/"$file_type".files/md5sum.txt;  done
```

### 1.9. Convert bigBed files of H3K4me3 peaks to BED files with the bigBedToBed command:
``` javascript
cut -f1 analyses/bigBedATAC_peaks.txt |while read filename; do   bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed; done
```

### 1.10 Create an annotation folder for further steps and download from a link the list of promoters ([-2 kb, +2 Kb] from TSS) of protein-coding genes. Store this file inside the annotation folder (called gencode.v24.protein.coding.non.redundant.TSS.bed)
``` javascript
mkdir annotation
mv /home/me/Downloads/gencode.v24.protein.coding.non.redundant.TSS.bed /home/me/epigenomics_uvic/ATAC-seq/
mv gencode.v24.protein.coding.non.redundant.TSS.bed /home/me/epigenomics_uvic/ATAC-seq/annotation
```

## 2. Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. Hint: have a look at what we did here. Make sure your md5sum values coincide with the ones provided by ENCODE.


## 3. For each tissue, run an intersection analysis using BEDTools: report 1) the number of peaks that intersect promoter regions, 2) the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions). Hint: have a look at what we did here and here.
