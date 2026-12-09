## Required files of 'gct2vcf' tool

ILLUMINA_GSA_24v3 := GSA-24v3-0_A2
ILLUMINA_GSA_24v3_zip := GSA-24v3-0-A2-manifest-file-bpm.zip

all: $(ILLUMINA_GSA_24v3).bpm

$(ILLUMINA_GSA_24v3).bpm:
	wget -O $(ILLUMINA_GSA_24v3_zip) https://support.illumina.com/content/dam/illumina-support/documents/downloads/productfiles/global-screening-array-24/v3-0/$(ILLUMINA_GSA_24v3_zip)
	unzip $(ILLUMINA_GSA_24v3_zip)
	rm $(ILLUMINA_GSA_24v3_zip)
	rm $(ILLUMINA_GSA_24v3).csv

clean:
	rm -f $(ILLUMINA_GSA_24v3).* $(ILLUMINA_GSA_24v3_zip)
