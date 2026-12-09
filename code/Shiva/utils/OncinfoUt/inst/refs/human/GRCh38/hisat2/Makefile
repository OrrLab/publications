## Downloads required (RNA, DNA,...) index files of GRCh38 to use with hisat2

GENOME_SNP_INDEX := grch38_snp
NAAS_INDEX := NAAS

all: $(GENOME_SNP_INDEX)/genome_snp.8.ht2 $(NAAS_INDEX)/GCA_000001405.15_GRCh38_no_alt_analysis_set.8.ht2

$(GENOME_SNP_INDEX)/genome_snp.8.ht2:
	wget -O $(GENOME_SNP_INDEX).tar.gz "https://genome-idx.s3.amazonaws.com/hisat/$(GENOME_SNP_INDEX).tar.gz"
	tar -xf $(GENOME_SNP_INDEX).tar.gz
	rm $(GENOME_SNP_INDEX).tar.gz

$(NAAS_INDEX)/GCA_000001405.15_GRCh38_no_alt_analysis_set.8.ht2:
	wget -O $(NAAS_INDEX).tar.gz https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.hisat2_index.tar.gz
	tar -xf $(NAAS_INDEX).tar.gz
	rm $(NAAS_INDEX).tar.gz

clean:
	rm -rf $(GENOME_SNP_INDEX) $(GENOME_SNP_INDEX).tar.gz
	rm -rf $(NAAS_INDEX) $(NAAS_INDEX).tar.gz
