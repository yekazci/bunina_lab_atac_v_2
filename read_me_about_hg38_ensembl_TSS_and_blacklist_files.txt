# blacklist file was downloaded from this source:

https://github.com/Boyle-Lab/Blacklist/blob/master/lists/hg38-blacklist.v2.bed.gz

# To create the TSS bed file, the ensembl human genome annotation file was used with the following commands: 

# First, create a link to the annotation file:

ln -s /fast/AG_Bunina/annotations/ensembl/hg38/Homo_sapiens.GRCh38.107.chr.gtf Homo_sapiens.GRCh38.107.chr.gtf

# Then, retrieve the TSS info as bed file:

awk 'BEGIN{OFS="\t"} 
    $3 == "gene" {
        chr="chr"$1;
        start=($7 == "+") ? $4 - 1 : $5 - 1;
        end=start + 1;
        match($0, /gene_id "([^"]+)"/, arr);
        gene_id=arr[1];
        print chr, start, end, gene_id, ".", $7;
    }' Homo_sapiens.GRCh38.107.chr.gtf > ensembl_tss_GRCh38.107.chr_prefixed.bed

# sort by chromosome:

sort -k1,1 -k2,2n ensembl_tss_GRCh38.107.chr_prefixed.bed > ensembl_tss_GRCh38.107.chr_prefixed.sorted.bed

# rename it:

mv ensembl_tss_GRCh38.107.chr_prefixed.sorted.bed ensembl_tss_GRCh38.107.bed
