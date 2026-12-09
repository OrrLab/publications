## Downloads DNA fasta file of GRCh37 and index it

FASTA_FILE := hg19

all: $(FASTA_FILE).fa $(FASTA_FILE).fa.fai $(FASTA_FILE).dict

$(FASTA_FILE).fa:
	wget -O $(FASTA_FILE).gz "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/$(FASTA_FILE).fa.gz"
	gzip -c -d $(FASTA_FILE).gz > $(FASTA_FILE).fa

$(FASTA_FILE).fa.fai: $(FASTA_FILE).fa
	samtools faidx $<

$(FASTA_FILE).dict: $(FASTA_FILE).fa
	gatk CreateSequenceDictionary -R $<

clean:
	rm -f $(FASTA_FILE).*
