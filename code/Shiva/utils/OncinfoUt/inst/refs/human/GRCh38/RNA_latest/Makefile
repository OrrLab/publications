## Downloads latest RNA fasta file of GRCh38 and index it

FASTA_FILE := GRCh38_latest_rna.fna
SALMON_INDEX := salmon/info.json

all: $(FASTA_FILE).gz $(SALMON_INDEX)

$(FASTA_FILE).gz:
	wget -O $(FASTA_FILE).gz https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh38_latest/refseq_identifiers/$(FASTA_FILE).gz

$(SALMON_INDEX): $(FASTA_FILE).gz
	mkdir -p salmon
	salmon index -p $(TOOL_THREADS) -t $< -i ./salmon/

clean:
	rm -rf salmon
	rm -f $(FASTA_FILE).gz
