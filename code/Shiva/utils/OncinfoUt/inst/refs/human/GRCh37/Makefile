## Prepares all required references, indices, etc for GRCh38

SUB_DIRS = DNA hisat2

$(SUB_DIRS)::
	$(MAKE) -C $@ $(MAKECMDGOALS)

all clean: $(SUB_DIRS)
