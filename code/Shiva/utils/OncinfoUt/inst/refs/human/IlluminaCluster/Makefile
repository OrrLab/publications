## Downloads all Illumina cluster files (to use in conversion of idat files to gtc and vcf)

ILLUMINA_GSA_24v3 := GSA-24v3-0_A1_ClusterFile.egt
ILLUMINA_GSA_24v3_zip := GSA-24v3-0-A1-cluster-file.zip

all: $(ILLUMINA_GSA_24v3)

$(ILLUMINA_GSA_24v3):
	wget -O $(ILLUMINA_GSA_24v3_zip) https://support.illumina.com/content/dam/illumina-support/documents/downloads/productfiles/global-screening-array-24/v3-0/$(ILLUMINA_GSA_24v3_zip)
	unzip $(ILLUMINA_GSA_24v3_zip)
	rm $(ILLUMINA_GSA_24v3_zip)

clean:
	rm -f $(ILLUMINA_GSA_24v3)
