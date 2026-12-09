## Downloads required (RNA, DNA,...) index files of GRCh38 to use with hisat2

GENOME_SNP_INDEX := grch37_snp
TRANSCRIPTOME_SNP_INDEX := grch37_snp_tran

all: $(GENOME_SNP_INDEX)/genome_snp.8.ht2 $(TRANSCRIPTOME_SNP_INDEX)/genome_snp_tran.8.ht2

$(GENOME_SNP_INDEX)/genome_snp.8.ht2:
	wget -O $(GENOME_SNP_INDEX).tar.gz "https://genome-idx.s3.amazonaws.com/hisat/$(GENOME_SNP_INDEX).tar.gz"
	tar -xf $(GENOME_SNP_INDEX).tar.gz
	rm $(GENOME_SNP_INDEX).tar.gz

$(TRANSCRIPTOME_SNP_INDEX)/genome_snp_tran.8.ht2:
	## Note that the url file name is different from the target directory
	wget -O $(TRANSCRIPTOME_SNP_INDEX).tar.gz "https://genome-idx.s3.amazonaws.com/hisat/grch37_snptran.tar.gz"
	tar -xf $(TRANSCRIPTOME_SNP_INDEX).tar.gz
	rm $(TRANSCRIPTOME_SNP_INDEX).tar.gz

clean:
	rm -rf \
		$(GENOME_SNP_INDEX) $(GENOME_SNP_INDEX).tar.gz \
		$(TRANSCRIPTOME_SNP_INDEX) $(TRANSCRIPTOME_SNP_INDEX).tar.gz
