## Downloads latest RNA fasta file of GRCh38 and index it

FASTA_FILE := Homo_sapiens.GRCh38.cdna.all.fa
SALMON_INDEX := salmon/info.json

all: $(FASTA_FILE).gz $(SALMON_INDEX)

$(FASTA_FILE).gz:
	wget -O $(FASTA_FILE).gz ftp.ensembl.org/pub/release-110/fasta/homo_sapiens/cdna/$(FASTA_FILE).gz

$(SALMON_INDEX): $(FASTA_FILE).gz
	mkdir -p salmon
	salmon index -p $(TOOL_THREADS) -t $< -i ./salmon/

clean:
	rm -rf salmon
	rm -f $(FASTA_FILE).gz
