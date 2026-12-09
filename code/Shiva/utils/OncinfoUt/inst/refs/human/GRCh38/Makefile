## Prepares all required references, indices, etc for GRCh38

SUB_DIRS = NAAS CDNA_110 RNA_latest gtc2vcf hisat2 annovar

$(SUB_DIRS)::
	$(MAKE) -C $@ $(MAKECMDGOALS)

all clean: $(SUB_DIRS)
